#!/usr/bin/env python3
"""Synthetic edge-case suite for `gxz phylo`.

Builds small FASTA inputs covering gzip/raw mixes, CRLF multi-line records,
mixed case, IUPAC codes, N runs, arbitrary ASCII headers, empty sequences,
header-less and empty files, tiny lists, duplicate member names and
--batch-size, runs gxz at several thread counts and presets, and compares
the stock `xz -dc` output byte-for-byte with an independent Python model of
the normalization and ustar framing. Also extracts to disk with `tar -xf`.

Usage:
    edge_suite.py <gxz> <stock xz> <workdir> [threads ...]
Exit status 0 iff every check passes.
"""

import gzip
import hashlib
import os
import random
import re
import shutil
import subprocess
import sys
import tarfile
import tempfile

GXZ, XZ, WORK = sys.argv[1], sys.argv[2], sys.argv[3]
THREADS = [int(t) for t in sys.argv[4:]] or [1, 4, 8]
MODES = [[], ["--fast"], ["--small"]]
failures = []
checks = 0


def normalize(data):
    out = bytearray()
    st = 0
    for line in data.split(b"\n"):
        if line.endswith(b"\r"):
            line = line[:-1]
        if not line:
            continue
        if line[:1] == b">":
            if st != 0:
                out += b"\n"
            out += line + b"\n"
            st = 1
        else:
            out += line.upper()
            st = 2
    if st != 0:
        out += b"\n"
    return bytes(out)


def member_name(path, prefix):
    base = os.path.basename(path)
    if base.endswith(".gz"):
        base = base[:-3]
    return f"{prefix}/{base}" if prefix else base


INDEX_HEADER = "archive\tmember\tuncompressed_bytes\tsequence_count\ttotal_sequence_length\tmember_crc64\tseqkit_sum\n"


def crc64_entry(x):
    for _ in range(8):
        x = (x >> 1) ^ (0xC96C5795D7870F42 if x & 1 else 0)
    return x


CRC64_TABLE = [crc64_entry(x) for x in range(256)]


def crc64(data):
    crc = 0xFFFFFFFFFFFFFFFF
    for b in data:
        crc = CRC64_TABLE[(crc ^ b) & 255] ^ (crc >> 8)
    return crc ^ 0xFFFFFFFFFFFFFFFF


def index_row(archive, member, payload):
    """Pattern for a full row. Fixed SeqKit vectors below also test the hash values."""
    lines = payload.split(b"\n")
    nseq = sum(line.startswith(b">") for line in lines)
    if payload and not payload.startswith(b">"):
        nseq += 1
    length = sum(len(b"".join(line.split())) for line in lines if not line.startswith(b">"))
    prefix = f"{archive}\t{member}\t{len(payload)}\t{nseq}\t{length}\t{crc64(payload):016x}\t"
    fingerprint = r"seqkit\.v0\.1_DLS_k0_[0-9a-f]{32}"
    if not payload:
        fingerprint = r"seqkit\.v0\.1_LS_k0_56fc8fa222734a7d4b9ddedcca604bbf"
    elif not payload.startswith(b">"):
        fingerprint = "-"
    return re.escape(prefix) + fingerprint + "\n"


def check_fingerprints():
    # Generated with SeqKit v2.14.0, seqkit sum -t dna on extracted members.
    # No SeqKit installation is required to run the regression suite.
    cases = [
        (b">a\nAc\r\nTG\n", "ebbf2222271114c348d63ba64f486e9e"),
        (b">contig_2\nctttt\n>contig_1\nacgt\n", "59d17218e8444f1f37a020f03e97b3d3"),
        (b">a\nACGT\n>b\nCtTTT\n", "59d17218e8444f1f37a020f03e97b3d3"),
        (b">a\nACGT\n>b\nACGT\n", "52a9ec7fdac24e2927e6ddc7b858acdc"),
        (b">a\nACGT\n", "4430231c72102e113b94e0d31495f260"),
        (b">a\nAC\n>b\nGT\n", "4af939d78d2a8f8fd708f1d9060baf5d"),
        (b">a\nAGTC\n", "45cd6f47ab1d663b12042ff3dbe1a15d"),
        (b">a\nGACT\n", "2176a789ac5f8295d91c723c54223451"),
        (b">only\n\n", "9a42bd357aca0733222857822d017fda"),
        (b">a\nACGT\n>b\nN n\tR\n>empty\n\n", "39e6ada7a1d2a6a724e5d675cc2eacc2"),
        (b">a\n" + b"aCgTNRYSwkmbdhv-" * 17 + b"Z\n", "ceca4c0cbe9ce88bb5134a6340b70646"),
    ]
    paths = [write(f"sum{i}.fa.gz", gzip.compress(data)) for i, (data, _) in enumerate(cases)]
    index = os.path.join(WORK, "sums.tsv")
    r = run(["phylo", "--index", index, "-T4"] + paths + ["-"])
    check(r.returncode == 0, "SeqKit index: exit")
    if r.returncode == 0:
        with open(index) as f:
            actual = [row.rstrip("\n").split("\t")[-1] for row in f.readlines()[1:]]
        check(actual == ["seqkit.v0.1_DLS_k0_" + h for _, h in cases],
              "SeqKit v2.14.0 sum -t dna: order, case, duplicates, boundaries, strand, empty records")


def ustar(members):
    out = bytearray()
    for name, data in members:
        info = tarfile.TarInfo(name=name)
        info.size = len(data)
        info.mode = 0o644
        info.uid = info.gid = 0
        info.uname = info.gname = ""
        info.mtime = 0
        info.type = tarfile.REGTYPE
        out += info.tobuf(format=tarfile.USTAR_FORMAT)
        out += data
        out += b"\0" * (-len(data) % 512)
    out += b"\0" * 1024
    return bytes(out)


def read_raw(path):
    data = open(path, "rb").read()
    return gzip.decompress(data) if data[:2] == b"\x1f\x8b" else data


def check(cond, what):
    global checks
    checks += 1
    if not cond:
        failures.append(what)
        print("FAIL:", what)


def xz_dc(path):
    return subprocess.run([XZ, "-dc", path], capture_output=True, check=True).stdout


def blocks(path):
    out = subprocess.run([XZ, "--list", "--verbose", path],
                         capture_output=True, text=True, check=True).stdout
    s = b = None
    for line in out.splitlines():
        f = line.split()
        if len(f) == 2 and f[0] == "Streams:" and s is None:
            s = f[1]
        if len(f) == 2 and f[0] == "Blocks:" and b is None:
            b = f[1]
    return s, b


def run(args, data=b""):
    return subprocess.run([GXZ] + args, input=data, capture_output=True)


def write(name, data):
    path = os.path.join(WORK, "in", name)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "wb") as fh:
        fh.write(data)
    return path


def mutate(rng, seq, rate):
    b = bytearray(seq)
    for i in range(len(b)):
        if rng.random() < rate:
            b[i] = rng.choice(b"ACGT")
    return bytes(b)


def wrap(seq, width, eol=b"\n"):
    return eol.join(seq[i:i + width] for i in range(0, len(seq), width)) + eol


def main():
    # A fresh directory inside the caller's work directory, which is
    # never deleted itself.
    global WORK
    os.makedirs(WORK, exist_ok=True)
    WORK = tempfile.mkdtemp(prefix="edge.", dir=WORK)
    os.makedirs(os.path.join(WORK, "in"))
    rng = random.Random(20261129)
    genome = bytes(rng.choice(b"ACGT") for _ in range(180000))

    inputs = []
    # 1. CRLF, multi-line, mixed case, IUPAC (both cases), blank lines
    inputs.append(write("crlf_mixed.fa",
        b">Seq1 MiXeD Case header \t with tab\r\n" + wrap(b"acgtnACGTN" * 40, 60, b"\r\n")
        + b"\r\n>seq2 iupac\r\nRYSWKMBDHVryswkmbdhv\r\nNNNNnnnn\r\n\r\n"))
    # 2. gzip input (suffix must be stripped)
    inputs.append(write("zipped.fa.gz", gzip.compress(
        b">gz1 some description\n" + wrap(genome[:70000].lower(), 80)
        + b">gz2\n" + wrap(genome[70000:90000], 70))))
    # 3. N homopolymers and long runs
    inputs.append(write("nruns.fa",
        b">n1\n" + b"N" * 5000 + b"\n>n2\n" + genome[:300] + b"N" * 777 + genome[300:900]
        + b"\n>n3\n" + b"A" * 3000 + b"T" * 12 + b"\n"))
    # 4. arbitrary ASCII headers, '>' alone, header-only records (empty sequences)
    inputs.append(write("headers.fasta",
        b">\n" + b">!\"#$%&'()*+,-./:;<=>?@[\\]^_`{|}~ 0123456789\n" + b"ACGT\n"
        + b">empty1\n>empty2\n\n>last has no sequence\n"))
    # 5. no trailing newline, sequence before any header
    inputs.append(write("noeol.fna", b"ACGTACGTAC\nGGGG\n>h\nacgt"))
    # 6. empty file and header-only file
    inputs.append(write("empty.fa", b""))
    inputs.append(write("onlyheader.fa", b">only"))
    # 7. multi-member gzip
    inputs.append(write("multi.fna.gz",
        gzip.compress(b">m1\nACGTTGCA\n") + gzip.compress(b">m2\nacgtacgt\ntt\n")))
    # 8. related genomes: exercises anchors, SNP bridging, contig headers
    for g in range(6):
        seq = mutate(rng, genome, 0.002 * g)
        rec = bytearray()
        pos = 0
        ci = 1
        while pos < len(seq):
            ln = rng.randint(2000, 60000)
            rec += b">S%04d.contig%05d len=%d cov=%.1f\n" % (g, ci, min(ln, len(seq) - pos),
                                                           rng.uniform(10, 60))
            rec += wrap(seq[pos:pos + ln], 60 if g % 2 else 10 ** 9)
            pos += ln
            ci += 1
        inputs.append(write("rel%d.fa" % g, bytes(rec)))
    # 9. unexpected characters in sequence lines (kept, ASCII lowercase uppercased)
    inputs.append(write("odd.fa", b">odd\nAC-GT*acgu.xyz\n>odd2\n1234 acgt\n"))

    raw = {p: read_raw(p) for p in inputs}

    def expect(paths, prefix):
        return ustar([(member_name(p, prefix), normalize(raw[p])) for p in paths])

    listfile = os.path.join(WORK, "all.list")
    with open(listfile, "wb") as fh:
        fh.write(b"\n".join(p.encode() for p in inputs[:3]) + b"\r\n\n"
                 + b"\n".join(p.encode() for p in inputs[3:]) + b"\n")

    for t in THREADS:
        for mode in MODES:
            tagm = (mode[0] if mode else "default") + " -T%d" % t
            # FOFN, with and without -d
            for prefix in ("", "my_dir__01"):
                out = os.path.join(WORK, "o.tar.xz")
                args = mode + ["-T", str(t)] + (["-d", prefix + "/"] if prefix else []) + ["-fl", listfile, out]
                r = run(args)
                check(r.returncode == 0, f"{tagm} list prefix='{prefix}': exit {r.returncode} {r.stderr[-200:]}")
                if r.returncode == 0:
                    check(xz_dc(out) == expect(inputs, prefix), f"{tagm} list prefix='{prefix}': content")
                    check(blocks(out) == ("1", "1"), f"{tagm} list prefix='{prefix}': streams/blocks")
            # Positional genomes; --threads= and --dir= spellings
            out = os.path.join(WORK, "o2.tar.xz")
            r = run(mode + ["--threads=%d" % t, "--dir=px", "-f"] + inputs[:5] + [out])
            check(r.returncode == 0 and xz_dc(out) == expect(inputs[:5], "px"), f"{tagm} positional")
            # Single genome (tiny list: 1 genome under -T<N>)
            for p in (inputs[0], inputs[5], inputs[8]):
                r = run(mode + ["-T%d" % t, "--force", p, out])
                check(r.returncode == 0 and xz_dc(out) == expect([p], ""), f"{tagm} single {os.path.basename(p)}")
            # two genomes (fewer than N)
            r = run(mode + ["-T%d" % t, "-f", inputs[8], inputs[9], out])
            check(r.returncode == 0 and xz_dc(out) == expect(inputs[8:10], ""), f"{tagm} two genomes")
            # stdout
            r = run(mode + ["-T%d" % t, "-d", "s", "-l", listfile, "-"])
            got = subprocess.run([XZ, "-dc"], input=r.stdout, capture_output=True).stdout
            check(r.returncode == 0 and got == expect(inputs, "s"), f"{tagm} stdout")

        # batching: soft limit, numbered archives, per-batch directory prefix
        for limit in ("0.02M", "20K", "1"):
            bdir = os.path.join(WORK, "batch")
            shutil.rmtree(bdir, ignore_errors=True)
            os.makedirs(bdir)
            index = os.path.join(WORK, "members.tsv")
            r = run(["-T%d" % t, "--index", index, "--batch-size", limit, "-d", "bd",
                     "-l", listfile, os.path.join(bdir, "set.tar.xz")])
            check(r.returncode == 0, f"-T{t} batch {limit}: exit")
            names = sorted(os.listdir(bdir))
            check(names == ["set__%04d.tar.xz" % (i + 1) for i in range(len(names))] and names,
                  f"-T{t} batch {limit}: names {names[:3]}")
            payload = bytearray()
            members = []
            rows = [INDEX_HEADER]
            for i, n in enumerate(names):
                path = os.path.join(bdir, n)
                check(blocks(path) == ("1", "1"), f"-T{t} batch {limit}: {n} streams/blocks")
                with tarfile.open(fileobj=__import__("io").BytesIO(xz_dc(path))) as tf:
                    for m in tf.getmembers():
                        check(m.name.startswith("bd__%04d/" % (i + 1)), f"-T{t} batch {limit}: member dir {m.name}")
                        members.append(m.name.split("/", 1)[1])
                        data = tf.extractfile(m).read()
                        rows.append(index_row(n, m.name, data))
                        payload += data
                if limit != "1":
                    check(i == len(names) - 1 or os.path.getsize(path) >= 20000,
                          f"-T{t} batch {limit}: {n} below the soft limit")
            with open(index) as f:
                check(re.fullmatch("".join(rows), f.read()), f"-T{t} batch {limit}: index matches every extracted member")
            os.unlink(index)
            check(members == [member_name(p, "") for p in inputs], f"-T{t} batch {limit}: member order")
            check(bytes(payload) == b"".join(normalize(raw[p]) for p in inputs), f"-T{t} batch {limit}: payload")
            if limit == "1":
                check(len(names) == 1, f"-T{t} batch 1M: single archive")
            else:
                check(len(names) > 1, f"-T{t} batch {limit}: several archives")

    check(crc64(b"123456789") == 0x995DC9BBDF1939FA, "CRC-64/XZ check value")
    check_fingerprints()
    # The optional index describes normalized tar members regardless of the
    # input encoding. It must not change the archive itself.
    index = os.path.join(WORK, "index.tsv")
    out = os.path.join(WORK, "sample.tar.xz")
    data = b">first header\r\nAc\ngt\n>empty\n>last\nN n\tR\n"
    r = run(["phylo", "--index=" + index, "--name", "named.fa", out], gzip.compress(data))
    check(r.returncode == 0 and re.fullmatch(INDEX_HEADER
          + index_row("sample.tar.xz", "named.fa", normalize(data)), open(index).read()), "index: stdin with empty record")
    ref = run(["phylo", "--name", "named.fa", "-"], data)
    check(ref.returncode == 0 and open(out, "rb").read() == ref.stdout, "index: identical archive")
    r = run(["phylo", "-f", "--index", index, "--stock", inputs[1], "-"])
    check(r.returncode == 0 and re.fullmatch(INDEX_HEADER
          + index_row("-", member_name(inputs[1], ""), normalize(raw[inputs[1]])), open(index).read()), "index: stdout")
    r = run(["phylo", "-fl", "--index", index, out])
    check(r.returncode == 0 and open(index).read() == INDEX_HEADER, "index: empty list")

    # Identical member order and normalization regardless of input source.
    out = os.path.join(WORK, "source.tar.xz")
    first = write("first list", (inputs[2] + "\r\n\n").encode())
    second = write("second list", (inputs[0] + "\n").encode())
    ordered = [inputs[2], inputs[0]]
    paths = "\n".join(ordered).encode()
    data = b">MiXeD\r\nacg\ntn\n"
    for label, args, stdin, expected in [
        ("ordered lists", ["--list", first, second], b"", expect(ordered, "")),
        ("implicit stdin list", ["-l"], paths, expect(ordered, "")),
        ("mixed lists", ["-l", first, "-"], inputs[0].encode(), expect(ordered, "")),
        ("empty list", ["-l"], b"", ustar([])),
        ("stdin FASTA", [], data, ustar([("stdin.fa", normalize(data))])),
        ("gzip stdin", ["--name=sample.fa", "-d", "run", "-"], gzip.compress(data),
         ustar([("run/sample.fa", normalize(data))])),
        ("mixed inputs", ["-T4", "--fast", "--name", "mid.fa", inputs[2], "-", inputs[0]], data,
         ustar([(member_name(inputs[2], ""), normalize(raw[inputs[2]])),
                ("mid.fa", normalize(data)), (member_name(inputs[0], ""), normalize(raw[inputs[0]]))])),
    ]:
        r = run(["phylo"] + args + [out], stdin)
        check(r.returncode == 0 and xz_dc(out) == expected, label)
        if os.path.exists(out):
            os.unlink(out)
    for args, stdin, expected in [(["-"], data, ustar([("stdin.fa", normalize(data))])),
                                  (["-l", "-"], paths, expect(ordered, ""))]:
        r = run(["phylo"] + args, stdin)
        decoded = subprocess.run([XZ, "-dc"], input=r.stdout, capture_output=True)
        check(r.returncode == decoded.returncode == 0 and decoded.stdout == expected,
              "stdin to stdout " + str(args))

    for args in [["-i", inputs[0]], ["-o", inputs[0]], ["-", "-"], ["-l", "-", "-"],
                 ["-l", first, first], ["--name=bad/path"], ["--name=.."], ["--name="],
                 ["--name=x", inputs[0]], ["-l", "--name=x", first],
                 ["--name=crlf_mixed.fa", inputs[0], "-"], ["--raw", "-l", first]]:
        r = run(["phylo"] + args + [out])
        check(r.returncode != 0 and not os.path.exists(out), "reject " + str(args))
    check(run(["phylo"]).returncode != 0, "output is required")
    check(run(["phylo", "--batch-size=1", "-"]).returncode != 0, "no batches on stdout")

    # duplicate member names must fail before any output is written
    dup = write("sub/crlf_mixed.fa.gz", gzip.compress(b">x\nAC\n"))
    out = os.path.join(WORK, "dup.tar.xz")
    r = run([inputs[0], dup, out])
    check(r.returncode != 0 and not os.path.exists(out), "duplicate member names rejected without output")
    r = run(["--batch-size", "1", inputs[0], dup, os.path.join(WORK, "dupb.tar.xz")])
    check(r.returncode != 0 and not os.path.exists(os.path.join(WORK, "dupb__0001.tar.xz")),
          "duplicate member names rejected (batch mode)")
    # missing input: non-zero exit, no truncated archive left
    out = os.path.join(WORK, "missing.tar.xz")
    r = run([inputs[0], os.path.join(WORK, "does-not-exist.fa"), out])
    check(r.returncode != 0 and not os.path.exists(out), "missing input fails without output")
    # gzip: zero padding after the last member is accepted, any other
    # trailing byte (such as the first byte of a cut second member) is not
    gz = gzip.compress(b">g\n" + genome[:5000] + b"\n")
    for label, tail, ok in (("zero padding", b"\0" * 512, True),
                            ("first byte of a second member", b"\x1f", False),
                            ("trailing text", b"x", False),
                            ("second member", gzip.compress(b">h\nACGT\n"), True)):
        p = os.path.join(WORK, "in", "tail.fa.gz")
        open(p, "wb").write(gz + tail)
        out = os.path.join(WORK, "tail.tar.xz")
        if os.path.exists(out):
            os.remove(out)
        r = run([p, out])
        check((r.returncode == 0 and os.path.exists(out)) if ok
              else (r.returncode != 0 and not os.path.exists(out)),
              f"gzip followed by {label}: {'accepted' if ok else 'rejected without output'}")

    # full disk extraction with tar -xf
    out = os.path.join(WORK, "disk.tar.xz")
    r = run(["-T%d" % THREADS[-1], "-d", "ex", "-l", listfile, out])
    xdir = os.path.join(WORK, "extract")
    os.makedirs(xdir)
    subprocess.run(["tar", "-xf", out, "-C", xdir], check=True)
    for p in inputs:
        got = open(os.path.join(xdir, member_name(p, "ex")), "rb").read()
        check(got == normalize(raw[p]), f"tar -xf {os.path.basename(p)}")
    check(len(os.listdir(os.path.join(xdir, "ex"))) == len(inputs), "tar -xf member count")

    digest = hashlib.sha256(expect(inputs, "")).hexdigest()[:16]
    print(f"edge suite: {checks - len(failures)}/{checks} checks passed "
          f"(threads {THREADS}, reference tar sha256 {digest})")
    shutil.rmtree(WORK, ignore_errors=True)
    sys.exit(1 if failures else 0)


if __name__ == "__main__":
    main()
