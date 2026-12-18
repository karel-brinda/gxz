// SPDX-License-Identifier: MIT
//
// gxz - output files that cannot destroy an input (port of gxz_out.c).
//
// Every input path is registered before the first output is opened. An
// output that is the same file as an input (same device and inode: the
// same path spelled differently, a symbolic link or a hard link) is
// refused before anything is truncated. A regular-file output is written
// to a temporary file next to its destination and published after a
// successful close, so that an existing file is replaced only by a
// complete archive; the temporary file is removed when the program stops
// for any reason before that (an atexit handler, as in C: gxz_api's die!
// ends the process with exit(3), which runs it). A destination that is a
// symbolic link is resolved first, so the same holds for its target. If
// the temporary file cannot be created the run fails; nothing is ever
// written in place over a regular file.
//
// Differences from the stdio-based C version that do not change any
// output: standard output and devices are written through (no user-space
// buffer, so whatever was written before an error is out, as when the C
// library flushes stdio at exit); a temporary file is buffered.

use crate::ffi;
use crate::input::bpath;
use crate::util::{cat, die_cat};
use std::ffi::{c_char, CString};
use std::fs::{File, OpenOptions};
use std::io::Write;
use std::os::unix::ffi::OsStrExt;
use std::os::unix::fs::{MetadataExt, OpenOptionsExt, PermissionsExt};
use std::os::unix::io::{AsRawFd, FromRawFd};
use std::sync::atomic::{AtomicBool, AtomicPtr, Ordering};
use std::sync::Mutex;

struct InId {
    dev: u64,
    ino: u64,
    path: Vec<u8>,
}

static INS: Mutex<Vec<InId>> = Mutex::new(Vec::new());
// Destination of the open index (the stdout check of open_output).
static INDEX_DEST: Mutex<Option<Vec<u8>>> = Mutex::new(None);
// Which of the two outputs (archive, index) are open.
static OPEN: [AtomicBool; 2] = [AtomicBool::new(false), AtomicBool::new(false)];
// Temporary files to remove at exit (leaked CStrings; null = none).
static TMP: [AtomicPtr<c_char>; 2] = [AtomicPtr::new(std::ptr::null_mut()), AtomicPtr::new(std::ptr::null_mut())];
static CLEANUP_SET: AtomicBool = AtomicBool::new(false);

const ARCHIVE: usize = 0;
const INDEX: usize = 1;

extern "C" fn out_cleanup() {
    for t in TMP.iter() {
        let p = t.swap(std::ptr::null_mut(), Ordering::SeqCst);
        if !p.is_null() {
            unsafe { ffi::unlink(p) };
        }
    }
}

fn set_tmp(slot: usize, path: Option<&[u8]>) {
    let new = match path {
        Some(p) => CString::new(p.to_vec()).unwrap().into_raw(),
        None => std::ptr::null_mut(),
    };
    let old = TMP[slot].swap(new, Ordering::SeqCst);
    if !old.is_null() {
        drop(unsafe { CString::from_raw(old) });
    }
}

fn stat(path: &[u8]) -> Option<std::fs::Metadata> {
    std::fs::metadata(bpath(path)).ok()
}

/// Name an input file (gxz_input_register). Call for every input (lists
/// included) before the first open.
pub fn input_register(path: &[u8]) {
    let (md, name): (std::fs::Metadata, &[u8]) = if path == b"-" {
        // Standard input redirected from a regular file counts.
        let f = std::mem::ManuallyDrop::new(unsafe { File::from_raw_fd(0) });
        match f.metadata() {
            Ok(m) if m.file_type().is_file() => (m, b"(standard input)"),
            _ => return,
        }
    } else {
        match stat(path) {
            Some(m) => (m, path),
            None => return, // missing: reported when it is opened
        }
    };
    INS.lock().unwrap().push(InId { dev: md.dev(), ino: md.ino(), path: name.to_vec() });
}

enum Kind {
    /// Standard output (fd 1, never closed).
    Stdout,
    /// A device or FIFO, written in place.
    InPlace,
    /// A regular file, written to tmp and published as dest on close.
    Tmp { tmp: Vec<u8>, force: bool },
}

/// An open output (archive or index): the FILE * of gxz_out.c.
pub struct OutFile {
    file: std::mem::ManuallyDrop<File>,
    kind: Kind,
    slot: usize,
    dest: Vec<u8>,
    buf: Vec<u8>,
    /// The first write error (as the stdio error flag; reported at close).
    err: Option<std::io::Error>,
}

const OUT_BUF: usize = 1 << 16;

impl OutFile {
    pub fn is_stdout(&self) -> bool {
        matches!(self.kind, Kind::Stdout)
    }

    fn fd(&self) -> i32 {
        self.file.as_raw_fd()
    }

    fn write_fd(&mut self, mut data: &[u8]) -> std::io::Result<()> {
        while !data.is_empty() {
            match (&*self.file).write(data) {
                Ok(0) => return Err(std::io::Error::from(std::io::ErrorKind::WriteZero)),
                Ok(n) => data = &data[n..],
                Err(e) if e.kind() == std::io::ErrorKind::Interrupted => continue,
                Err(e) => return Err(e),
            }
        }
        Ok(())
    }

    /// fflush
    pub fn flush_buf(&mut self) -> std::io::Result<()> {
        if self.buf.is_empty() {
            return Ok(());
        }
        let b = std::mem::take(&mut self.buf);
        let r = self.write_fd(&b);
        self.buf = b;
        self.buf.clear();
        r
    }

    /// ftello: the position of the next byte written (None: not seekable).
    pub fn tell(&mut self) -> Option<u64> {
        let p = unsafe { ffi::lseek(self.fd(), 0, ffi::SEEK_CUR) };
        if p < 0 {
            None
        } else {
            Some(p as u64 + self.buf.len() as u64)
        }
    }

    /// fseeko(f, off, whence): flushes first. Returns false on error.
    pub fn seek(&mut self, off: i64, whence: i32) -> bool {
        if self.flush_buf().is_err() {
            return false;
        }
        unsafe { ffi::lseek(self.fd(), off, whence) >= 0 }
    }

    /// ftruncate(fileno(f), len)
    pub fn truncate(&mut self, len: u64) -> bool {
        unsafe { ffi::ftruncate(self.fd(), len as i64) == 0 }
    }
}

impl Write for OutFile {
    fn write(&mut self, data: &[u8]) -> std::io::Result<usize> {
        self.write_all(data)?;
        Ok(data.len())
    }

    fn write_all(&mut self, data: &[u8]) -> std::io::Result<()> {
        let r = if !matches!(self.kind, Kind::Tmp { .. }) {
            self.write_fd(data)
        } else if self.buf.len() + data.len() <= OUT_BUF {
            self.buf.extend_from_slice(data);
            Ok(())
        } else {
            match self.flush_buf() {
                Ok(()) if data.len() >= OUT_BUF => self.write_fd(data),
                Ok(()) => {
                    self.buf.extend_from_slice(data);
                    Ok(())
                }
                Err(e) => Err(e),
            }
        };
        if let Err(e) = &r {
            if self.err.is_none() {
                self.err = Some(std::io::Error::from_raw_os_error(e.raw_os_error().unwrap_or(5)));
            }
        }
        r
    }

    fn flush(&mut self) -> std::io::Result<()> {
        self.flush_buf()
    }
}

fn open_output(slot: usize, path: &[u8], force: bool) -> OutFile {
    if OPEN[slot].load(Ordering::SeqCst) {
        gxz_api::die!("internal error: two outputs open");
    }
    if path == b"-" {
        // Redirection can make stdout the same regular file as the index.
        // Even --force must not replace the resulting archive.
        let so = std::mem::ManuallyDrop::new(unsafe { File::from_raw_fd(1) });
        if OPEN[INDEX].load(Ordering::SeqCst) {
            let idx = INDEX_DEST.lock().unwrap().clone();
            if let (Ok(st), Some(idx)) = (so.metadata(), idx) {
                if let Some(im) = stat(&idx) {
                    if st.dev() == im.dev() && st.ino() == im.ino() {
                        gxz_api::die!("the index and archive cannot share stdout");
                    }
                }
            }
        }
        return OutFile {
            file: so,
            kind: Kind::Stdout,
            slot,
            dest: b"-".to_vec(),
            buf: Vec::new(),
            err: None,
        };
    }

    let st = stat(path);
    let exists = st.is_some();
    if let Some(st) = &st {
        if slot == INDEX && !st.file_type().is_file() {
            die_cat(&[path, b": --index requires a regular file"]);
        }
        for i in INS.lock().unwrap().iter() {
            if i.dev == st.dev() && i.ino == st.ino() {
                die_cat(&[path, b": the output is the input file ", &i.path, b"; nothing was written"]);
            }
        }
        if st.file_type().is_dir() {
            die_cat(&[path, b": is a directory"]);
        }
        if !force && st.file_type().is_file() {
            die_cat(&[path, b": already exists (use --force to replace it)"]);
        }
    }
    // A symbolic link is followed: its target is the destination (and is
    // replaced by rename like any regular file; the link stays).
    let mut dest = path.to_vec();
    if let Ok(l) = std::fs::symlink_metadata(bpath(path)) {
        if l.file_type().is_symlink() {
            match std::fs::canonicalize(bpath(path)) {
                Ok(r) => dest = r.as_os_str().as_bytes().to_vec(),
                Err(e) => die_cat(&[path, b": symbolic link that cannot be resolved: ", &ffi::ioerr(&e)]),
            }
        }
    }
    // Anything that exists and is not a regular file (a device, a FIFO) is
    // written in place.
    if let Some(st) = &st {
        if !st.file_type().is_file() {
            let f = match OpenOptions::new().write(true).create(true).truncate(true).open(bpath(&dest)) {
                Ok(f) => f,
                Err(e) => die_cat(&[path, b": ", &ffi::ioerr(&e)]),
            };
            OPEN[slot].store(true, Ordering::SeqCst);
            return OutFile {
                file: std::mem::ManuallyDrop::new(f),
                kind: Kind::InPlace,
                slot,
                dest,
                buf: Vec::new(),
                err: None,
            };
        }
    }
    let tmp = cat(&[&dest, format!(".gxz-tmp.{}", std::process::id()).as_bytes()]);
    if !CLEANUP_SET.swap(true, Ordering::SeqCst) {
        unsafe { ffi::atexit(out_cleanup) };
    }
    // A replacement never has wider permissions than the file it replaces
    // (a new file gets the usual 0666 under the umask).
    let mode = match &st {
        Some(st) => st.mode() & 0o777,
        None => 0o666,
    };
    let f = match OpenOptions::new().write(true).create_new(true).mode(mode).open(bpath(&tmp)) {
        Ok(f) => f,
        Err(e) => die_cat(&[path, b": cannot create the temporary output file next to it: ", &ffi::ioerr(&e)]),
    };
    set_tmp(slot, Some(&tmp));
    if exists {
        // exactly the old mode, whatever the umask
        let _ = f.set_permissions(std::fs::Permissions::from_mode(mode));
    }
    OPEN[slot].store(true, Ordering::SeqCst);
    OutFile {
        file: std::mem::ManuallyDrop::new(f),
        kind: Kind::Tmp { tmp, force },
        slot,
        dest,
        buf: Vec::with_capacity(OUT_BUF),
        err: None,
    }
}

/// Open an output ("-" = stdout; gxz_out_open). Dies if the path is the
/// same file as a registered input (same device and inode). A regular file
/// is written to a temporary sibling. Only replace an existing file if
/// force is set.
pub fn out_open(path: &[u8], force: bool) -> OutFile {
    open_output(ARCHIVE, path, force)
}

/// Open a separate Phylo index before writing the first archive.
pub fn index_open(path: &[u8], force: bool) -> OutFile {
    if path.is_empty() || path == b"-" {
        gxz_api::die!("--index requires a file name");
    }
    let f = open_output(INDEX, path, force);
    *INDEX_DEST.lock().unwrap() = Some(f.dest.clone());
    // Protect an existing index and the pending file from all batches,
    // including aliases. For two identical new destinations the second
    // exclusive creation of the temporary sibling also fails.
    input_register(path);
    // (an index is always a temporary file: anything else was refused)
    if let Kind::Tmp { tmp, .. } = &f.kind {
        input_register(tmp);
    }
    f
}

/// Close an archive or index and move it to its destination
/// (gxz_out_close).
pub fn out_close(mut f: OutFile) {
    if f.is_stdout() {
        // Written through: what remains is a pending error (fflush).
        if let Some(e) = f.err.take() {
            die_cat(&[b"write error: ", &ffi::ioerr(&e)]);
        }
        return;
    }
    OPEN[f.slot].store(false, Ordering::SeqCst);
    if f.slot == INDEX {
        *INDEX_DEST.lock().unwrap() = None;
    }
    // fclose: flush, then close; the first error is reported.
    let r = f.flush_buf();
    let mut err = f.err.take();
    if err.is_none() {
        if let Err(e) = r {
            err = Some(e);
        }
    }
    let fd = f.fd();
    let file = unsafe { std::mem::ManuallyDrop::take(&mut f.file) };
    std::mem::forget(file);
    if unsafe { close(fd) } != 0 && err.is_none() {
        err = Some(std::io::Error::last_os_error());
    }
    if let Some(e) = err {
        die_cat(&[&f.dest, b": write error: ", &ffi::ioerr(&e)]);
    }
    if let Kind::Tmp { tmp, force } = &f.kind {
        // link() refuses an existing destination atomically, even if
        // another writer created it while we compressed the input.
        if *force {
            if let Err(e) = std::fs::rename(bpath(tmp), bpath(&f.dest)) {
                die_cat(&[&f.dest, b": ", &ffi::ioerr(&e)]);
            }
        } else {
            if let Err(e) = std::fs::hard_link(bpath(tmp), bpath(&f.dest)) {
                die_cat(&[&f.dest, b": ", &ffi::ioerr(&e)]);
            }
            if let Err(e) = std::fs::remove_file(bpath(tmp)) {
                die_cat(&[tmp, b": ", &ffi::ioerr(&e)]);
            }
        }
        set_tmp(f.slot, None);
    }
}

/// Close an output without keeping it (its temporary file is removed;
/// gxz_out_discard). Standard output stays as it is.
pub fn out_discard(f: Option<OutFile>) {
    let mut f = match f {
        Some(f) => f,
        None => return,
    };
    if f.is_stdout() {
        return;
    }
    OPEN[f.slot].store(false, Ordering::SeqCst);
    if f.slot == INDEX {
        *INDEX_DEST.lock().unwrap() = None;
    }
    // fclose (the buffer is written, as stdio does, then removed).
    let _ = f.flush_buf();
    unsafe { std::mem::ManuallyDrop::drop(&mut f.file) };
    if let Kind::Tmp { tmp, .. } = &f.kind {
        let c = CString::new(tmp.clone()).unwrap();
        unsafe { ffi::unlink(c.as_ptr()) };
        set_tmp(f.slot, None);
    }
}

extern "C" {
    fn close(fd: i32) -> i32;
}
