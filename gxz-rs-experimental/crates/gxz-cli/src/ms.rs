// SPDX-License-Identifier: MIT
//
// gxz - MS data mode: input adapter and codec routing for the components
// of a BMS (BiGreedy Masked Superstring) archive, and `gxz raw` (port of
// gxz_ms.c).
//
// The components are the plain-text files written by `kmercamel bms`
// (KmerCamel, MIT; src/bms.h) or by `kmercamel ms2mssep`:
//
//   superstring  one DNA line, stored uppercase     -> .xz  (gxz)
//   mask         one line over 01                   -> .bz2 (libbz2)
//   joins        optional: one line over 01         -> .bz2 (libbz2)
//   abundances   optional: one number per line      -> .bz2 (libbz2)
//
// i.e. the streams of `xz -9 -T1 x.superstr` and `bzip2 --best x.mask
// x.joins x.abundances` of the KmerCamel documentation, with the
// superstring coded by the gxz encoder instead of stock xz. They are
// packed, in this order, into one ustar archive whose members are named
// after the input files (x.superstr.xz, x.mask.bz2, ...). Every member is
// a complete standard stream: `tar -xf`, then stock `xz -d` and `bzip2 -d`
// recover the uppercase sequence and the other files exactly.
//
// Split case-encoded input before calling gxz. The 0/1 mask records
// membership. Only the superstring is uppercased, preserving all positions
// and symbols. The other components are coded byte for byte. Three
// consistency checks are made before any output is written: mask and
// joins are one line of digits 0 and 1 each; they have one digit per
// position of the superstring (final line feeds are optional and not
// counted); and, when abundances are given, there are as many of them as
// the mask and the joins encode unitigs.

use crate::bz2::bz2_stream;
use crate::ffi;
use crate::input::{bpath, copy_upper, member_name};
use crate::out::{input_register, out_close, out_open, OutFile};
use crate::util::{die_cat, CIn};
use crate::archive_open;
use gxz_api::{die, tar_header, Opts};
use std::io::{Read, Seek, SeekFrom, Write};
use std::os::unix::fs::MetadataExt;

const MS_IO_CHUNK: usize = 1 << 22;

/// Stream a file into an archive instance as a raw .xz Stream.
fn write_xz_stream(inp: &mut CIn, in_path: &[u8], out: &mut OutFile, opts: &Opts, uppercase: bool) -> u64 {
    let mut o = opts.clone();
    o.raw = true;
    o.dir = None;
    o.batch_bytes = 0;
    o.side_job = None;
    o.pool_threads = o.threads;
    if let Ok(md) = inp.file.metadata() {
        if md.file_type().is_file() {
            o.size_hint = md.size();
        }
    }
    let mut ar = match archive_open(out, &o) {
        Some(a) => a,
        None => die!("cannot initialize encoder"),
    };
    let mut buf = vec![0u8; MS_IO_CHUNK];
    let mut total = 0u64;
    loop {
        let r = inp.fread(&mut buf);
        if r == 0 {
            break;
        }
        total += r as u64;
        if uppercase {
            unsafe { copy_upper(buf.as_mut_ptr(), buf.as_ptr(), r) };
        }
        if ar.add_raw(&buf[..r]) != 0 {
            die!("write error");
        }
    }
    if inp.error {
        die_cat(&[in_path, b": read error"]);
    }
    drop(buf);
    if ar.finish() != 0 {
        die!("write error");
    }
    total
}

/// One file of raw bytes -> one .xz Stream (gxz raw, "-" = stdin/stdout;
/// gxz_raw_main).
pub fn raw_main(opts: &Opts, in_path: &[u8], out_path: &[u8], force: bool) -> i32 {
    let mut inp = if in_path == b"-" {
        CIn::stdin()
    } else {
        match std::fs::File::open(bpath(in_path)) {
            Ok(f) => CIn::new(f),
            Err(e) => die_cat(&[in_path, b": ", &ffi::ioerr(&e)]),
        }
    };
    input_register(in_path);
    let mut out = out_open(out_path, force);
    write_xz_stream(&mut inp, in_path, &mut out, opts, false);
    drop(inp);
    out_close(out);
    0
}

fn ms_now() -> f64 {
    let d = std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).unwrap_or_default();
    // gettimeofday resolution, as in C
    d.as_secs() as f64 + (d.subsec_micros() as f64) * 1e-6
}

/// Checks that a mask or a join vector is one line over the digits 0 and
/// 1, with or without a final line feed, and counts its digits (the
/// positions of the superstring that it describes). Returns None on any
/// other byte. The bytes themselves are stored as they are.
fn ms_check_bits(f: &mut CIn, path: &[u8]) -> Option<u64> {
    let mut b = vec![0u8; MS_IO_CHUNK];
    let mut total = 0u64;
    let mut bad: u32 = 0;
    let mut last: i32 = -1; // the last byte read so far: it may be the line feed
    loop {
        let r = f.fread(&mut b);
        if r == 0 {
            break;
        }
        if last >= 0 {
            bad |= (last as u32) ^ b'0' as u32;
        }
        let mut acc = 0u8;
        for &c in b[..r - 1].iter() {
            acc |= c ^ b'0';
        }
        bad |= acc as u32;
        last = b[r - 1] as i32;
        total += r as u64;
        if bad > 1 {
            break;
        }
    }
    drop(b);
    if f.error {
        die_cat(&[path, b": read error"]);
    }
    f.rewind();
    if bad > 1 {
        return None;
    }
    if last == b'\n' as i32 {
        total -= 1;
    } else if last >= 0 && ((last as u32) ^ b'0' as u32) > 1 {
        return None;
    }
    Some(total)
}

/// Number of positions of the superstring: its bytes without the final
/// line feed, if there is one. The content is not interpreted.
fn ms_superstr_positions(f: &mut CIn, path: &[u8], size: u64) -> u64 {
    if size == 0 {
        return 0;
    }
    if let Err(e) = (&*f.file).seek(SeekFrom::End(-1)) {
        die_cat(&[path, b": ", &ffi::ioerr(&e)]);
    }
    let mut c = [0u8; 1];
    match (&*f.file).read(&mut c) {
        Ok(1) => {}
        _ => die_cat(&[path, b": read error"]),
    }
    f.rewind();
    size - (c[0] == b'\n') as u64
}

/// Number of unitigs encoded by the first `positions` digits of a mask and
/// a join vector, both checked by ms_check_bits() (the rule of the decoder,
/// `kmercamel bms2unitigs`: BMSToUnitigs in src/bms.h): a unitig starts at
/// every one of the mask that is the first of its run or has a one in the
/// joins. Without joins it is the number of runs of ones.
fn ms_count_unitigs(mask: &mut CIn, mut joins: Option<&mut CIn>, mut positions: u64) -> u64 {
    let mut mb = vec![0u8; MS_IO_CHUNK];
    let mut jb = vec![0u8; MS_IO_CHUNK];
    let mut n = 0u64;
    let mut prev = 0u32;
    while positions > 0 {
        let want = if positions < MS_IO_CHUNK as u64 { positions as usize } else { MS_IO_CHUNK };
        if mask.fread(&mut mb[..want]) != want
            || match joins.as_deref_mut() {
                Some(j) => j.fread(&mut jb[..want]) != want,
                None => false,
            }
        {
            die!("read error while counting the unitigs");
        }
        let has_j = joins.is_some();
        for i in 0..want {
            let one = (mb[i] & 1) as u32;
            let j = if has_j { (jb[i] & 1) as u32 } else { 0 };
            n += (one & ((prev ^ 1) | j)) as u64;
            prev = one;
        }
        positions -= want as u64;
    }
    mask.rewind();
    if let Some(j) = joins {
        j.rewind();
    }
    n
}

/// Number of abundances: integers separated by white space, each with an
/// optional minus sign and 1 to 18 digits, as `kmercamel bms2unitigs`
/// reads them (IntegerReader in src/bms.h). Returns (count, ok); ok is
/// false if anything else is in the file.
fn ms_count_integers(f: &mut CIn, path: &[u8]) -> (u64, bool) {
    let mut b = vec![0u8; MS_IO_CHUNK];
    let mut n = 0u64;
    let mut digits: i32 = -1; // -1: between numbers; 0: after a minus sign
    let mut ok = true;
    loop {
        let r = f.fread(&mut b);
        if r == 0 {
            break;
        }
        let mut i = 0;
        while ok && i < r {
            let c = b[i];
            if c.is_ascii_digit() {
                if digits < 0 {
                    digits = 0;
                }
                digits += 1;
                if digits > 18 {
                    ok = false;
                }
            } else if c == b' ' || (b'\t'..=b'\r').contains(&c) {
                if digits == 0 {
                    ok = false; // a minus sign alone
                }
                n += (digits > 0) as u64;
                digits = -1;
            } else if c == b'-' && digits < 0 {
                digits = 0;
            } else {
                ok = false;
            }
            i += 1;
        }
        if !ok {
            break;
        }
    }
    if f.error {
        die_cat(&[path, b": read error"]);
    }
    drop(b);
    f.rewind();
    if digits == 0 {
        ok = false;
    }
    (n + (digits > 0) as u64, ok)
}

const MS_SUPERSTR: usize = 0;
const MS_MASK: usize = 1;
const MS_JOINS: usize = 2;
const MS_ABUND: usize = 3;
const MS_NCOMP: usize = 4;

struct Component {
    role: &'static str,
    cext: &'static [u8],
    bz2: bool,
}

// Role, codec and member suffix of the components, in the order of the
// members. To add a component, add a role above, a row here and an option
// in main.rs.
const MS_COMPONENTS: [Component; MS_NCOMP] = [
    Component { role: "superstring", cext: b".xz", bz2: false },
    Component { role: "mask", cext: b".bz2", bz2: true },
    Component { role: "joins", cext: b".bz2", bz2: true },
    Component { role: "abundances", cext: b".bz2", bz2: true },
];

fn werr() -> ! {
    let e = std::io::Error::last_os_error();
    die_cat(&[b"write error: ", &ffi::ioerr(&e)])
}

fn werr_of(e: &std::io::Error) -> ! {
    die_cat(&[b"write error: ", &ffi::ioerr(e)])
}

/// Pack BMS components into the BMS archive out_path (ustar of one .xz and
/// up to three .bz2 streams; gxz_ms_main). paths: superstring, mask,
/// joins, abundances; the last two may be None. Only the superstring is
/// uppercased. An existing out_path is replaced only with force (never an
/// input).
pub fn ms_main(opts: &Opts, paths: &[Option<Vec<u8>>; 4], out_path: &[u8], force: bool) -> i32 {
    if out_path == b"-" {
        die!("bms cannot write to stdout (the archive is written with seeks)");
    }

    // Open and check all components before any output is created.
    let mut inp: [Option<CIn>; MS_NCOMP] = [None, None, None, None];
    let mut name: [Option<Vec<u8>>; MS_NCOMP] = [None, None, None, None];
    let mut size = [0u64; MS_NCOMP];
    for c in 0..MS_NCOMP {
        let p = match &paths[c] {
            Some(p) => p,
            None => continue,
        };
        input_register(p);
        let f = match std::fs::File::open(bpath(p)) {
            Ok(f) => f,
            Err(e) => die_cat(&[p, b": ", &ffi::ioerr(&e)]),
        };
        match f.metadata() {
            Ok(md) if md.file_type().is_file() => size[c] = md.size(),
            _ => die_cat(&[p, b": not a regular file"]),
        }
        inp[c] = Some(CIn::new(f));
        // Member: [dir/]<file name><.xz|.bz2>
        let mut file = p.clone();
        file.extend_from_slice(MS_COMPONENTS[c].cext);
        let nm = member_name(&file, opts.dir.as_deref(), None);
        if nm.len() > 100 {
            die_cat(&[&nm, b": member name longer than 100 bytes"]);
        }
        for d in 0..c {
            if let Some(nd) = &name[d] {
                if *nd == nm {
                    die_cat(&[
                        paths[d].as_ref().unwrap(),
                        b" and ",
                        p,
                        b" map to the same archive member '",
                        &nm,
                        b"'",
                    ]);
                }
            }
        }
        name[c] = Some(nm);
    }
    let path = |c: usize| -> &[u8] { paths[c].as_deref().unwrap_or(b"") };
    // Superstring, mask and joins describe the same positions: the mask
    // and the joins are digits 0 and 1, one per position of the
    // superstring; a final line feed is not a position. (Test hook:
    // GXZ_TEST_BMS_NOCHECK packs the components as they are, for tests of
    // the bzip2 path with arbitrary bytes.)
    let nocheck = std::env::var_os("GXZ_TEST_BMS_NOCHECK").is_some();
    if nocheck {
        let _ = std::io::stderr()
            .write_all(b"gxz: test hook GXZ_TEST_BMS_NOCHECK: the components are not checked\n");
    }
    let positions = ms_superstr_positions(inp[MS_SUPERSTR].as_mut().unwrap(), path(MS_SUPERSTR), size[MS_SUPERSTR]);
    for c in MS_MASK..=MS_JOINS {
        if nocheck {
            break;
        }
        let f = match inp[c].as_mut() {
            Some(f) => f,
            None => continue,
        };
        let bits = match ms_check_bits(f, path(c)) {
            Some(b) => b,
            None => die_cat(&[
                path(c),
                b": not one line of digits 0 and 1 (the ",
                MS_COMPONENTS[c].role.as_bytes(),
                b" of a BMS archive)",
            ]),
        };
        if bits != positions {
            die_cat(&[
                path(MS_SUPERSTR),
                b" has ",
                positions.to_string().as_bytes(),
                b" positions, but ",
                path(c),
                b" has ",
                bits.to_string().as_bytes(),
                b" digits: not the components of one BMS archive",
            ]);
        }
    }
    // One abundance per unitig.
    if inp[MS_ABUND].is_some() && !nocheck {
        let has_joins = inp[MS_JOINS].is_some();
        let unitigs = {
            let (a, b) = inp.split_at_mut(MS_JOINS);
            ms_count_unitigs(a[MS_MASK].as_mut().unwrap(), b[0].as_mut(), positions)
        };
        let (lines, ok) = ms_count_integers(inp[MS_ABUND].as_mut().unwrap(), path(MS_ABUND));
        if !ok {
            die_cat(&[path(MS_ABUND), b": not a list of integers separated by white space"]);
        }
        if lines != unitigs {
            die_cat(&[
                path(MS_ABUND),
                b" has ",
                lines.to_string().as_bytes(),
                b" abundances, but the mask",
                if has_joins { b" and the joins" } else { b"" },
                b" encode",
                if has_joins { b"" } else { b"s" },
                b" ",
                unitigs.to_string().as_bytes(),
                b" unitigs",
            ]);
        }
    }

    let mut out = out_open(out_path, force);

    static ZEROS: [u8; 1024] = [0u8; 1024];
    let mut hdr = [0u8; 4096];
    let mut tot_in = 0u64;
    let t_all = ms_now();
    for c in 0..MS_NCOMP {
        let mut f = match inp[c].take() {
            Some(f) => f,
            None => continue,
        };
        let nm = name[c].take().unwrap();
        // Header placeholder, stream, padding; then the header with the
        // size of the stream.
        let hpos = match out.tell() {
            Some(p) => p,
            None => werr(),
        };
        if let Err(e) = out.write_all(&ZEROS[..512]) {
            werr_of(&e);
        }
        let t0 = ms_now();
        let mut bzblocks = 0u64;
        let n = if MS_COMPONENTS[c].bz2 {
            let (n, b) = bz2_stream(&mut f, path(c), &mut out, opts.threads);
            bzblocks = b;
            n
        } else {
            write_xz_stream(&mut f, path(c), &mut out, opts, c == MS_SUPERSTR)
        };
        let t1 = ms_now();
        if n != size[c] {
            die_cat(&[path(c), b": changed while being read"]);
        }
        let epos = match out.tell() {
            Some(p) => p,
            None => werr(),
        };
        let csize = epos - hpos - 512;
        let pad = ((512 - (csize & 511)) & 511) as usize;
        if let Err(e) = out.write_all(&ZEROS[..pad]) {
            werr_of(&e);
        }
        if tar_header(&mut hdr, &nm, csize) != 512 {
            die_cat(&[&nm, b": unsupported member name"]);
        }
        if !out.seek(hpos as i64, ffi::SEEK_SET) {
            werr();
        }
        if let Err(e) = out.write_all(&hdr[..512]) {
            werr_of(&e);
        }
        if !out.seek(0, ffi::SEEK_END) {
            werr();
        }
        if opts.verbose != 0 {
            let mut m = Vec::new();
            m.extend_from_slice(b"gxz: bms\t");
            m.extend_from_slice(MS_COMPONENTS[c].role.as_bytes());
            m.push(b'\t');
            m.extend_from_slice(&nm);
            m.extend_from_slice(
                format!(
                    "\t{}\tin={}\tout={}\ttime={:.3} s\tblocks={}{}\n",
                    if MS_COMPONENTS[c].bz2 { "bzip2-9" } else { "xz" },
                    n,
                    csize,
                    t1 - t0,
                    bzblocks,
                    if !MS_COMPONENTS[c].bz2 {
                        " (n/a)"
                    } else if bzblocks > 0 {
                        " (parallel)"
                    } else {
                        " (one stream)"
                    }
                )
                .as_bytes(),
            );
            let _ = std::io::stderr().write_all(&m);
        }
        tot_in += n;
        drop(f);
    }
    if let Err(e) = out.write_all(&ZEROS) {
        werr_of(&e);
    }
    let end = out.tell().map(|p| p as i64).unwrap_or(-1);
    out_close(out);
    if opts.verbose != 0 {
        let _ = std::io::stderr().write_all(
            format!("gxz: bms\ttotal\t-\t-\tin={}\tout={}\ttime={:.3} s\n", tot_in, end, ms_now() - t_all).as_bytes(),
        );
    }
    0
}
