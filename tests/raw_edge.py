# SPDX-License-Identifier: MIT
"""Byte-exact CLI tests for gxz raw, including builds without libbz2."""

import gzip
import json
from pathlib import Path
import subprocess
import sys
import tempfile

GXZ, XZ = sys.argv[1:]


def raw(*args, data=b"", fail=False):
    r = subprocess.run([GXZ, "raw", *args], input=data, capture_output=True)
    if fail:
        assert r.returncode != 0 and not r.stdout, (args, r.stderr)
    else:
        assert r.returncode == 0, (args, r.stderr)
    return r.stdout


def decode(stream):
    return subprocess.run([XZ, "-dc"], input=stream, capture_output=True, check=True).stdout


def main():
    fasta = b">MiXeD header\r\nacGT\n\ntTa\r\n"
    binary = bytes(range(256)) * 100
    with tempfile.TemporaryDirectory() as tmp:
        src = Path(tmp) / "input.fa.gz"
        out = Path(tmp) / "output.xz"
        src.write_bytes(gzip.compress(fasta))
        for flag in ("--phylo", "--superstring"):
            settings = json.loads(raw(flag, "--show-settings=json"))
            assert settings["command"] == "raw" and settings["policy"] == flag[2:]
            for data in (b"", fasta, binary, src.read_bytes()):
                assert decode(raw(flag, "-", data=data)) == data
            assert decode(raw(flag, "--stock", "-", "-", data=binary)) == binary
            assert decode(raw(flag, "--small", src, "-")) == src.read_bytes()
            # More than one input buffer, including a partial final read.
            large = binary * 165 + b"\x00last"
            assert decode(raw(flag, "--fast", "-T2", "-v", "-", data=large)) == large

        assert raw(src, "-") == raw("--phylo", src, "-")
        assert json.loads(raw("--show-settings=json"))["policy"] == "phylo"
        raw(out, data=fasta)
        assert decode(out.read_bytes()) == fasta
        raw(src, out, fail=True)
        assert decode(out.read_bytes()) == fasta
        raw("-f", src, out)
        assert decode(out.read_bytes()) == src.read_bytes()
        raw("--force", "-", out, data=binary)
        assert decode(out.read_bytes()) == binary

        out.unlink()
        raw(fail=True)
        for args in [(src, src), ("--phylo", "--superstring"), ("--superstring", "--phylo"),
                     ("--superstring", "-T2"), ("-l",), ("--name=x",), ("-d", "dir"),
                     ("--batch-size=1",), ("--superstring", "--joins", src), ("--raw",),
                     ("-9",), (Path(tmp) / "absent",)]:
            raw(*args, out, fail=True)
            assert not out.exists(), args
        assert not list(Path(tmp).glob("*.gxz-tmp.*"))


if __name__ == "__main__":
    main()
