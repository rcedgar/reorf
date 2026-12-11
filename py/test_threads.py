#!/usr/bin/env python3
"""Time reorf with several thread counts and check that output does not change.

Run from bash/ (see bash/test_threads.bash):
    python3 ../py/test_threads.py [--mb 400] [--reps 3] [--dir DIR]

Each case writes random DNA, then runs the program `reps` times per thread count and
keeps the fastest. Two times are measured:
  compute   output goes to the null device. The minimum speedups apply to this.
  files     output goes to real files. One thread writes them, in order, so this
            levels off when the file system is the limit, whatever the program does.
Use a local disk for --dir: under WSL, /mnt/c is too slow and would be measured
instead of the program. Exit code 1 if the output differs between thread counts or if
a compute speedup is below the minimum.
"""

import argparse
import hashlib
import os
import random
import subprocess
import sys
import tempfile
import time

MIN_SPEEDUP = {4: 3.0, 16: 8.0}
BASES = bytes(b"ACGT"[i & 3] for i in range(256))


def write_fasta(path, rng, megabases, length):
    n = max(1, megabases * 1000000 // length)
    with open(path, "wb") as f:
        for i in range(n):
            f.write(b">s%d\n" % i)
            f.write(rng.randbytes(length).translate(BASES))
            f.write(b"\n")


def digest(path):
    h = hashlib.md5()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--bin", default="../bin/reorf" + (".exe" if os.name == "nt" else ""))
    ap.add_argument("--mb", type=int, default=400, help="megabases per case")
    ap.add_argument("--reps", type=int, default=3)
    ap.add_argument("--threads", default="1,4,16", help="comma-separated, first is the baseline")
    ap.add_argument("--dir", default=None, help="folder for temporary files")
    args = ap.parse_args()
    exe = os.path.abspath(args.bin)
    counts = [int(x) for x in args.threads.split(",")]
    cases = [
        ("getorfs, 1 kb sequences", 1000, ["-getorfs"], ["-output", "-ntout"]),
        ("getorfs, 100 kb sequences", 100000, ["-getorfs"], ["-output", "-ntout"]),
        ("getorfs -circular -orfstyle 7, 1 kb", 1000, ["-getorfs", "-circular", "-orfstyle", "7"],
         ["-output", "-fevout"]),
        ("translate, 1 kb sequences", 1000, ["-translate"], ["-output"]),
    ]
    cpus = os.cpu_count() or 1
    ok = True
    with tempfile.TemporaryDirectory(prefix="test_threads_", dir=args.dir) as d:
        made = {}
        for title, length, cmd, outs in cases:
            if length not in made:
                made[length] = os.path.join(d, "in%d.fa" % length)
                write_fasta(made[length], random.Random(length), args.mb, length)
            print("\n%s, %d Mb\n            compute                        files\n"
                  "threads   seconds  speedup  efficiency   seconds  speedup" % (title, args.mb))
            base = ref = None
            files = [os.path.join(d, "out" + o) for o in outs]
            for t in counts:
                best = []
                for targets in ([os.devnull] * len(outs), files):
                    argv = [exe, cmd[0], made[length]] + cmd[1:] + ["-threads", str(t), "-quiet"]
                    for o, p in zip(outs, targets):
                        argv += [o, p]
                    secs = []
                    for _ in range(args.reps):
                        t0 = time.perf_counter()
                        subprocess.run(argv, check=True)
                        secs.append(time.perf_counter() - t0)
                    best.append(min(secs))
                sums = [digest(p) for p in files]
                if base is None:
                    base, ref = best, sums
                speed = base[0] / best[0]
                note = ""
                if sums != ref:
                    ok = False
                    note += "  OUTPUT DIFFERS"
                need = MIN_SPEEDUP.get(t) if counts[0] == 1 else None
                if need and cpus >= t and speed < need:
                    ok = False
                    note += "  below %.1fx" % need
                print("%7d %9.2f %7.1fx %10.0f%% %9.2f %7.1fx%s" % (
                    t, best[0], speed, 100 * speed * counts[0] / t, best[1], base[1] / best[1], note), flush=True)
    print("\n" + ("ok" if ok else "FAILED"))
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
