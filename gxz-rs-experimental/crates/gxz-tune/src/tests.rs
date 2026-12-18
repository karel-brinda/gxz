// Unit tests of the resolver (values reasoned from gxz_tune.c).

use super::*;

const MIB: u64 = 1 << 20;

fn opts(data: Data, mode: Mode, threads: i32) -> Opts {
    let mut o = Opts::default();
    o.threads = threads;
    o.data = data;
    o.mode = mode;
    o
}

fn tuned(mut o: Opts, arg: &str) -> Opts {
    gxz_tune_parse(&mut o, arg).unwrap();
    o
}

#[test]
fn dict_encoded() {
    assert_eq!(gxz_dict_encoded(0), 4096);
    assert_eq!(gxz_dict_encoded(4096), 4096);
    assert_eq!(gxz_dict_encoded(4097), 6144);
    assert_eq!(gxz_dict_encoded(64 * MIB), 64 * MIB);
    assert_eq!(gxz_dict_encoded(64 * MIB + 1), 96 * MIB);
    assert_eq!(gxz_dict_encoded(1500 * MIB), 1536 * MIB);
    assert_eq!(gxz_dict_encoded(3 << 30), 3 << 30);
    assert_eq!(gxz_dict_encoded((3 << 30) + 1), u32::MAX as u64);
}

#[test]
fn host_limit_rule() {
    assert_eq!(hist_limit_for_ram(None), 1500 * MIB);
    // 16 GiB: (16384/3 MiB - 1400 MiB) / 5 * 4 > 1500 MiB? 5461.33 - 1400
    // = 4061.33 MiB, * 0.8 = 3249 MiB: capped at 1500 MiB.
    assert_eq!(hist_limit_for_ram(Some(16 << 30)), 1500 * MIB);
    // 8 GiB: ram/3 = 2863311530; - 1468006400 = 1395305130; /5*4 = 1116244104.
    assert_eq!(hist_limit_for_ram(Some(8 << 30)), 1116244104);
    // 4 GiB: ram/3 < 1400 MiB: no room.
    assert_eq!(hist_limit_for_ram(Some(4 << 30)), 0);
}

#[test]
fn small_auto_history_follows_size_hint() {
    let limit = 1500 * MIB;
    let mut s = Settings::default();
    let mut o = opts(Data::Phylo, Mode::Small, 1);

    // Unknown size: the host limit.
    resolve_with_limit(&o, &mut s, limit).unwrap();
    assert!(s.hist_auto && !s.hist_fixed && s.optimal);
    assert_eq!(s.hist, limit);
    assert_eq!(s.hist_limit, limit);

    // 300 MiB input: 300 MiB.
    o.size_hint = 300 * MIB;
    resolve_with_limit(&o, &mut s, limit).unwrap();
    assert_eq!(s.hist, 300 * MIB);

    // Small input: at least 64 MiB.
    o.size_hint = 1000;
    resolve_with_limit(&o, &mut s, limit).unwrap();
    assert_eq!(s.hist, 64 * MIB);

    // Larger than the limit: the limit.
    o.size_hint = 5000 * MIB;
    resolve_with_limit(&o, &mut s, limit).unwrap();
    assert_eq!(s.hist, limit);

    // Host without room: the limit is raised to 64 MiB.
    o.size_hint = 300 * MIB;
    resolve_with_limit(&o, &mut s, 0).unwrap();
    assert_eq!(s.hist_limit, 64 * MIB);
    assert_eq!(s.hist, 64 * MIB);

    // Smaller host limit than the hint.
    resolve_with_limit(&o, &mut s, 200 * MIB).unwrap();
    assert_eq!(s.hist, 200 * MIB);
}

#[test]
fn size_hint_ignored_when_history_fixed() {
    let mut s = Settings::default();
    let mut o = tuned(opts(Data::Phylo, Mode::Small, 1), "dict=256MiB");
    o.size_hint = 10 * MIB;
    resolve_with_limit(&o, &mut s, 1500 * MIB).unwrap();
    assert!(s.hist_fixed);
    assert_eq!(s.hist, 256 * MIB);

    // Wave parser (default preset at -T4: switched): 64 MiB whatever the hint.
    let mut o = opts(Data::Phylo, Mode::Small, 4);
    o.size_hint = 900 * MIB;
    // dict=auto stays auto, but the wave parser has 64 MiB fixed.
    resolve_with_limit(&o, &mut s, 1500 * MIB).unwrap();
    assert!(s.parser_switched && !s.optimal && s.hist_fixed && s.hist_auto);
    assert_eq!(s.hist, 64 * MIB);

    // pool_threads takes precedence over threads.
    let mut o = opts(Data::Phylo, Mode::Small, 4);
    o.pool_threads = 1;
    o.size_hint = 900 * MIB;
    resolve_with_limit(&o, &mut s, 1500 * MIB).unwrap();
    assert!(s.optimal && !s.hist_fixed);
    assert_eq!(s.hist, 900 * MIB);
    assert_eq!(s.v[7], 4);
}

#[test]
fn errors() {
    let mut s = Settings::default();
    let o = tuned(opts(Data::Phylo, Mode::Default, 2), "parser=optimal");
    assert_eq!(
        resolve_with_limit(&o, &mut s, 1500 * MIB).unwrap_err(),
        "parser=optimal needs -T1 (2 threads requested)"
    );
    let mut o = Opts::default();
    assert_eq!(gxz_tune_parse(&mut o, "").unwrap_err(), "--tune: empty");
    assert_eq!(
        gxz_tune_parse(&mut o, "seed=8,").unwrap_err(),
        "--tune: trailing comma in 'seed=8,'"
    );
    let long = format!("{}", "x".repeat(300));
    let e = gxz_tune_parse(&mut o, &long).unwrap_err();
    assert_eq!(e.len(), 255);
}
