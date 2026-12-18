// SPDX-License-Identifier: MIT
//
// Test harness of gxz-core: drives the genome engine directly, as the C
// CLI does (gxz.c, gxz_ms.c), until gxz-cli is ported.
//
//   gxz-core-harness raw [--phylo|--superstring] [PRESET] [OPTS] IN OUT
//   gxz-core-harness phylo [PRESET] [OPTS] [-d DIR] -l LIST OUT
//   gxz-core-harness phylo [PRESET] [OPTS] [-d DIR] FASTA... OUT
//
// PRESET: --fast or --small. OPTS: -T N, --tune=ARG (repeatable), -v,
// --piece=N (raw: bytes per add_raw call; default 4 MiB as gxz_ms.c),
// --side=auto|none|on (side job: auto = as the C CLI, a no-op job at
// -T>=2 with more than one input; the real read-ahead loader belongs to
// gxz-cli), --no-hint (size_hint 0).
//
// Phylo inputs are fed unchanged (benchmark FASTA files are already
// normalized). Members are named <dir>/<basename> without ".gz".

use gxz_api::{Data, Mode, Opts};
use std::io::{BufWriter, Read, Write};
use std::sync::Arc;

fn die(msg: &str) -> ! {
    eprintln!("gxz-core-harness: {}", msg);
    std::process::exit(2)
}

fn member_name(path: &str, dir: Option<&str>) -> Vec<u8> {
    let base = match path.rfind('/') {
        Some(i) => &path[i + 1..],
        None => path,
    };
    let base = if base.len() > 3 && base.ends_with(".gz") { &base[..base.len() - 3] } else { base };
    let mut out = Vec::new();
    if let Some(d) = dir {
        let d = d.trim_end_matches('/');
        if !d.is_empty() {
            out.extend_from_slice(d.as_bytes());
            out.push(b'/');
        }
    }
    out.extend_from_slice(base.as_bytes());
    out
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    if args.len() < 2 {
        die("usage: gxz-core-harness raw|phylo ...");
    }
    let mut opts = Opts::default();
    opts.threads = 1;
    let raw = match args[1].as_str() {
        "raw" => true,
        "phylo" => false,
        _ => die("command: raw or phylo"),
    };
    opts.raw = raw;
    opts.data = Data::Phylo;
    let mut pos: Vec<String> = Vec::new();
    let mut lists = false;
    let mut dir: Option<String> = None;
    let mut piece = 4usize << 20;
    let mut side = "auto".to_string();
    let mut hint = true;
    let mut i = 2;
    while i < args.len() {
        let a = args[i].as_str();
        match a {
            "--fast" => opts.mode = Mode::Fast,
            "--small" => opts.mode = Mode::Small,
            "--phylo" => opts.data = Data::Phylo,
            "--superstring" => opts.data = Data::Ms,
            "-l" => lists = true,
            "-v" => opts.verbose += 1,
            "--no-hint" => hint = false,
            "-T" => {
                i += 1;
                opts.threads = args[i].parse().unwrap_or_else(|_| die("-T"));
            }
            "-d" => {
                i += 1;
                dir = Some(args[i].clone());
            }
            _ if a.starts_with("-T") => opts.threads = a[2..].parse().unwrap_or_else(|_| die("-T")),
            _ if a.starts_with("--tune=") => {
                if let Err(e) = gxz_tune::gxz_tune_parse(&mut opts, &a[7..]) {
                    die(&e);
                }
            }
            _ if a.starts_with("--piece=") => piece = a[8..].parse().unwrap_or_else(|_| die("--piece")),
            _ if a.starts_with("--side=") => side = a[7..].to_string(),
            _ if a.starts_with('-') && a.len() > 1 => die(&format!("unknown option {}", a)),
            _ => pos.push(a.to_string()),
        }
        i += 1;
    }
    if pos.len() < 2 {
        die("need inputs and an output");
    }
    let out_path = pos.pop().unwrap();
    let file = std::fs::File::create(&out_path).unwrap_or_else(|e| die(&format!("{}: {}", out_path, e)));
    let mut out = BufWriter::with_capacity(1 << 16, file);

    // As gxz.c / gxz_ms.c: the settings are checked before any input.
    {
        let mut s = gxz_api::Settings::default();
        if let Err(e) = gxz_tune::gxz_settings_resolve(&opts, &mut s) {
            die(&e);
        }
    }

    if raw {
        // write_xz_stream of gxz_ms.c
        let in_path = &pos[0];
        let mut f = std::fs::File::open(in_path).unwrap_or_else(|e| die(&format!("{}: {}", in_path, e)));
        opts.pool_threads = opts.threads;
        opts.side_job = None;
        if hint {
            opts.size_hint = f.metadata().map(|m| m.len()).unwrap_or(0);
        }
        let mut ar = gxz_core::genome_open(&mut out, &opts).unwrap_or_else(|| die("cannot initialize encoder"));
        let mut buf = vec![0u8; piece];
        loop {
            let mut r = 0;
            // fread: fill the piece unless at the end of the file
            while r < piece {
                let n = f.read(&mut buf[r..]).unwrap_or_else(|e| die(&format!("read: {}", e)));
                if n == 0 {
                    break;
                }
                r += n;
            }
            if r == 0 {
                break;
            }
            if ar.add_raw(&buf[..r]) != 0 {
                die("write error");
            }
            if r < piece {
                break;
            }
        }
        if ar.finish() != 0 {
            die("write error");
        }
        drop(ar);
    } else {
        let mut inputs: Vec<String> = Vec::new();
        if lists {
            for l in &pos {
                let s = std::fs::read_to_string(l).unwrap_or_else(|e| die(&format!("{}: {}", l, e)));
                for line in s.lines() {
                    let line = line.trim_end_matches('\r');
                    if !line.is_empty() {
                        inputs.push(line.to_string());
                    }
                }
            }
        } else {
            inputs = pos.clone();
        }
        let mut h = 1024u64;
        for p in &inputs {
            match std::fs::metadata(p) {
                Ok(m) => {
                    let gz = p.len() > 3 && p.ends_with(".gz");
                    h += m.len() * if gz { 8 } else { 1 } + 2048;
                }
                Err(_) => {
                    h = 0;
                    break;
                }
            }
        }
        opts.size_hint = if hint { h } else { 0 };
        opts.pool_threads = opts.threads;
        let use_loader = match side.as_str() {
            "auto" => opts.threads >= 2 && inputs.len() > 1,
            "on" => true,
            _ => false,
        };
        if use_loader {
            opts.side_job = Some(Arc::new(|| {}));
            opts.side_jobs = if opts.threads >= 4 { 2 } else { 1 };
        }
        let dir = dir.filter(|d| !d.is_empty());
        let mut ar = gxz_core::genome_open(&mut out, &opts).unwrap_or_else(|| die("cannot initialize encoder"));
        for p in &inputs {
            let data = std::fs::read(p).unwrap_or_else(|e| die(&format!("{}: {}", p, e)));
            let name = member_name(p, dir.as_deref());
            if ar.add(&name, &data) != 0 {
                die("write error");
            }
        }
        if ar.finish() != 0 {
            die("write error");
        }
        drop(ar);
    }
    out.flush().unwrap_or_else(|e| die(&format!("write: {}", e)));
}
