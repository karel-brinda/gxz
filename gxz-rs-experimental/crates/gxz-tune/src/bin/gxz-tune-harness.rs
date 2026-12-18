// SPDX-License-Identifier: MIT
//
// Test harness of gxz-tune: the part of the gxz command line (main() of
// gxz.c) that fills the options and resolves and prints the settings, for
// byte-for-byte comparison of --show-settings[=json] and --help=tune with
// the C binary (tests/compare_settings.sh). It reads no input: a command
// without --show-settings or --help ends with status 0 after the checks.

use gxz_api::{die, Data, Engine, Mode, Opts, Settings};
use gxz_tune::{gxz_settings_print, gxz_settings_resolve, gxz_tune_help, gxz_tune_parse};
use std::io::Write;

#[derive(PartialEq, Clone, Copy)]
enum Cli {
    Phylo,
    Raw,
    Bms,
}

fn parse_threads(s: &str) -> i32 {
    if s.is_empty() || s.len() > 4 {
        die!("invalid thread count: '{}'", s);
    }
    let mut v = 0i32;
    for c in s.bytes() {
        if !c.is_ascii_digit() {
            die!("invalid thread count: '{}'", s);
        }
        v = v * 10 + (c - b'0') as i32;
    }
    v
}

/// long_opt of gxz.c: Some(None) for "--name", Some(Some(v)) for "--name=v".
fn long_opt<'a>(arg: &'a str, name: &str) -> Option<Option<&'a str>> {
    let rest = arg.strip_prefix(name)?;
    if rest.is_empty() {
        Some(None)
    } else {
        rest.strip_prefix('=').map(Some)
    }
}

fn opt_arg(argv: &[String], i: &mut usize, inl: Option<&str>) -> String {
    if let Some(v) = inl {
        return v.to_string();
    }
    if *i + 1 >= argv.len() {
        die!("option {} requires an argument", argv[*i]);
    }
    *i += 1;
    argv[*i].clone()
}

fn main() {
    let argv: Vec<String> = std::env::args().collect();
    let argc = argv.len();
    let mut opts = Opts::default();
    opts.threads = 1;
    opts.engine = Engine::Genome;
    let mut command = Cli::Phylo;
    let mut lists = false;
    let mut stdin_name = false;
    let mut policy_set = false;
    let mut no_more_opts = false;
    let mut have_tune = false;
    let mut show_settings = false;
    let mut show_json = false;
    let mut index_set = false;

    let mut first = 1;
    opts.data = Data::Phylo;
    if argc > 1 && argv[1] == "phylo" {
        first = 2;
    } else if argc > 1 && argv[1] == "raw" {
        command = Cli::Raw;
        opts.raw = true;
        first = 2;
    } else if argc > 1 && argv[1] == "bms" {
        command = Cli::Bms;
        opts.data = Data::Ms;
        first = 2;
    } else if argc < 2 || argv[1] == "-h" || argv[1] == "--help" {
        die!("harness: usage text not emulated");
    } else if argv[1] == "-V" || argv[1] == "--version" {
        die!("harness: --version not emulated");
    }

    let mut i = first;
    while i < argc {
        let a = argv[i].clone();
        let ab = a.as_bytes();
        if no_more_opts || ab.is_empty() || ab[0] != b'-' || ab.len() == 1 {
            i += 1;
            continue;
        }
        if ab[1] == b'-' {
            if ab.len() == 2 {
                no_more_opts = true;
            } else if let Some(inl) = long_opt(&a, "--threads") {
                opts.threads = parse_threads(&opt_arg(&argv, &mut i, inl));
            } else if let Some(inl) = long_opt(&a, "--dir").or_else(|| long_opt(&a, "--prefix")) {
                opts.dir = Some(opt_arg(&argv, &mut i, inl).into_bytes());
            } else if let Some(inl) =
                long_opt(&a, "--batch-size").or_else(|| long_opt(&a, "--max-size"))
            {
                if command != Cli::Phylo {
                    die!("--batch-size requires gxz phylo");
                }
                let _ = opt_arg(&argv, &mut i, inl);
                die!("harness: --batch-size not emulated");
            } else if a == "--small" {
                if opts.mode == Mode::Fast {
                    die!("--fast and --small are mutually exclusive");
                }
                opts.mode = Mode::Small;
            } else if a == "--fast" {
                if opts.mode == Mode::Small {
                    die!("--fast and --small are mutually exclusive");
                }
                opts.mode = Mode::Fast;
            } else if let (true, Some(inl)) = (command == Cli::Bms, long_opt(&a, "--joins")) {
                let _ = opt_arg(&argv, &mut i, inl);
            } else if let (true, Some(inl)) = (command == Cli::Bms, long_opt(&a, "--abundances")) {
                let _ = opt_arg(&argv, &mut i, inl);
            } else if a == "--list" {
                lists = true;
            } else if a == "--force" {
            } else if let Some(inl) = long_opt(&a, "--index") {
                if command != Cli::Phylo || index_set {
                    die!("--index is allowed once with gxz phylo");
                }
                let _ = opt_arg(&argv, &mut i, inl);
                index_set = true;
            } else if let Some(inl) = long_opt(&a, "--name") {
                let _ = opt_arg(&argv, &mut i, inl);
                stdin_name = true;
            } else if command == Cli::Raw && (a == "--phylo" || a == "--superstring") {
                let policy = if a == "--phylo" { Data::Phylo } else { Data::Ms };
                if policy_set && policy != opts.data {
                    die!("--phylo and --superstring are mutually exclusive");
                }
                opts.data = policy;
                policy_set = true;
            } else if a == "--raw" {
                die!(
                    "use 'gxz raw{}' instead of --raw",
                    if command == Cli::Bms { " --superstring" } else { "" }
                );
            } else if a == "--stock" {
                opts.engine = Engine::Stock;
            } else if a == "--verbose" {
                opts.verbose += 1;
            } else if let Some(inl) = long_opt(&a, "--tune") {
                let v = opt_arg(&argv, &mut i, inl);
                if let Err(e) = gxz_tune_parse(&mut opts, &v) {
                    die!("{}", e);
                }
                have_tune = true;
            } else if let Some(inl) = long_opt(&a, "--show-settings") {
                show_settings = true;
                match inl {
                    Some("json") => show_json = true,
                    Some("text") | None => {}
                    Some(x) => die!("--show-settings={}: text or json", x),
                }
            } else if let Some(inl) = long_opt(&a, "--help") {
                match inl {
                    None => die!("harness: usage text not emulated"),
                    Some("tune") => {
                        let stdout = std::io::stdout();
                        let mut h = stdout.lock();
                        gxz_tune_help(&mut h);
                        let _ = h.flush();
                    }
                    Some(x) => die!("--help={}: unknown topic (try --help=tune)", x),
                }
                std::process::exit(0);
            } else {
                die!("unknown option: {} (try --help)", a);
            }
            i += 1;
            continue;
        }

        // Short options (possibly clustered).
        let mut k = 1;
        while k < ab.len() {
            let c = ab[k];
            let rest = if k + 1 < ab.len() { a.get(k + 1..) } else { None };
            if c == b'v' {
                opts.verbose += 1;
            } else if c == b'h' {
                die!("harness: usage text not emulated");
            } else if command == Cli::Bms && (c == b'j' || c == b'a') {
                let _ = opt_arg(&argv, &mut i, rest);
                break;
            } else if c == b'l' {
                lists = true;
            } else if c == b'f' {
            } else if c == b'T' || c == b'd' {
                let val = opt_arg(&argv, &mut i, rest);
                if c == b'T' {
                    opts.threads = parse_threads(&val);
                } else {
                    opts.dir = Some(val.into_bytes());
                }
                break;
            } else {
                // a is UTF-8; print the character as C would print the byte.
                let ch = a[k..].chars().next().unwrap();
                die!("unknown option: -{} (try --help)", ch);
            }
            k += 1;
        }
        i += 1;
    }

    if command != Cli::Phylo && (lists || stdin_name) {
        die!("--list and --name require gxz phylo");
    }
    if command == Cli::Raw && opts.dir.is_some() {
        die!("gxz raw does not take a directory prefix");
    }
    if opts.threads < 0 {
        die!("invalid thread count");
    }
    if opts.threads == 0 {
        let nc = gxz_tune::host_nprocessors_onln();
        opts.threads = if nc > 1 { (nc / 2) as i32 } else { 1 };
    }
    if opts.threads > 64 {
        opts.threads = 64;
    }
    if opts.data == Data::Ms
        && opts.threads != 1
        && opts.mode != Mode::Fast
        && opts.engine == Engine::Genome
    {
        die!(
            "{}: multiple threads require --fast",
            if opts.raw { "raw --superstring" } else { "bms" }
        );
    }
    if opts.engine != Engine::Genome {
        if have_tune || show_settings {
            die!("--tune and --show-settings belong to the gxz encoder: not available with --stock");
        }
    } else {
        let mut st = Settings::default();
        if let Err(e) = gxz_settings_resolve(&opts, &mut st) {
            die!("{}", e);
        }
        if show_settings {
            let stdout = std::io::stdout();
            let mut h = stdout.lock();
            gxz_settings_print(&mut h, &opts, &st, show_json);
            let _ = h.flush();
            std::process::exit(0);
        }
    }
}
