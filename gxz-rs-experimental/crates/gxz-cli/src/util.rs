// SPDX-License-Identifier: MIT
//
// Small helpers: byte-string messages and fread-like input.

use std::io::Read;

/// Concatenate byte strings (messages with file names, which are bytes).
pub fn cat(parts: &[&[u8]]) -> Vec<u8> {
    let mut v = Vec::with_capacity(parts.iter().map(|p| p.len()).sum());
    for p in parts {
        v.extend_from_slice(p);
    }
    v
}

/// gxz_die with a message made of byte strings.
pub fn die_cat(parts: &[&[u8]]) -> ! {
    gxz_api::die_bytes(&cat(parts))
}

/// An input read like a C stdio stream with fread(): every read fills the
/// buffer unless the end of the file or an error comes first; an error is
/// sticky (ferror) until rewind.
pub struct CIn {
    pub file: std::mem::ManuallyDrop<std::fs::File>,
    pub error: bool,
    owned: bool,
}

impl Drop for CIn {
    fn drop(&mut self) {
        if self.owned {
            unsafe { std::mem::ManuallyDrop::drop(&mut self.file) };
        }
    }
}

impl CIn {
    pub fn new(file: std::fs::File) -> Self {
        CIn { file: std::mem::ManuallyDrop::new(file), error: false, owned: true }
    }

    /// Standard input (never closed).
    pub fn stdin() -> Self {
        use std::os::unix::io::FromRawFd;
        CIn { file: std::mem::ManuallyDrop::new(unsafe { std::fs::File::from_raw_fd(0) }), error: false, owned: false }
    }

    /// fread(buf, 1, buf.len(), f)
    pub fn fread(&mut self, buf: &mut [u8]) -> usize {
        if self.error {
            return 0;
        }
        let mut n = 0usize;
        while n < buf.len() {
            match (&*self.file).read(&mut buf[n..]) {
                Ok(0) => break,
                Ok(r) => n += r,
                Err(e) if e.kind() == std::io::ErrorKind::Interrupted => continue,
                Err(_) => {
                    self.error = true;
                    break;
                }
            }
        }
        n
    }

    /// rewind(f): back to the start, error flag cleared.
    pub fn rewind(&mut self) {
        use std::io::Seek;
        let _ = (&*self.file).seek(std::io::SeekFrom::Start(0));
        self.error = false;
    }
}
