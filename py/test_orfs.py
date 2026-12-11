#!/usr/bin/env python3
"""Correctness tests for reorf -getorfs and -translate.

Run from bash/ (see bash/test_orfs.bash):
    python3 ../py/test_orfs.py [--bin ../bin/reorf] [--seed N] [--rounds N] [--only TEXT]

Where the right answers come from:
  regress_*   written out by hand
  planted_*   known by construction (orf_synth.planted), no ORF search involved
  self_*      properties of the program's own output, no ORF search involved
  getorf_*    EMBOSS getorf, an unrelated ORF finder (skipped if not installed)
  oracle_*    orf_oracle.py, written from doc/orf_spec.md by an author who had not
              seen the C++. If it disagrees with the program, settle it from the
              spec; do not edit the oracle to match the program.
"""

import argparse
import concurrent.futures
import itertools
import os
import random
import re
import shutil
import subprocess
import sys
import tempfile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import orf_oracle as oracle     # noqa: E402
import orf_synth as synth       # noqa: E402

OUTS = ("output", "ntout", "fevout", "alnout")
CODES = [1, 2, 3, 4, 5, 6, 9, 10, 11, 12, 13, 14, 16, 21, 22, 23, 24, 25, 26, 27, 28, 29, 30, 31, 33]
FRAMES = (1, 2, 3, -1, -2, -3)
ARGS = None
WORK = None


class Fail(Exception):
    pass


class Skip(Exception):
    pass


def check(ok, msg):
    if not ok:
        raise Fail(msg)


def fasta(records, width=0, eol="\n"):
    s = ""
    for label, seq in records:
        s += ">" + label + eol
        w = width or max(1, len(seq))
        for i in range(0, len(seq), w):
            s += seq[i:i + w] + eol
    return s


class Result:
    def __init__(self, rc, err, outs, cmd):
        self.rc = rc
        self.err = err
        self.outs = outs
        self.cmd = cmd


def run(text, args, outs=("output",), cmd="getorfs", timeout=60, threads=2):
    """Run reorf on FASTA text (str or bytes). outs = output options to set."""
    if isinstance(text, str):
        text = text.encode("latin-1")
    d = tempfile.mkdtemp(dir=WORK)
    try:
        fa = os.path.join(d, "in.fa")
        with open(fa, "wb") as f:
            f.write(text)
        argv = [ARGS.bin, "-" + cmd, fa] + [str(a) for a in args] + ["-quiet"]
        if threads:
            argv += ["-threads", str(threads)]
        for o in outs:
            argv += ["-" + o, os.path.join(d, o)]
        with open(os.path.join(d, "stderr"), "wb") as fe:
            p = subprocess.Popen(argv, stdout=subprocess.DEVNULL, stderr=fe)
            try:
                rc = p.wait(timeout)
            except subprocess.TimeoutExpired:
                p.kill()
                p.wait()
                rc = "timeout"
        with open(os.path.join(d, "stderr"), "rb") as fe:
            err = fe.read(100000).decode("latin-1")
        got = {}
        for o in outs:
            path = os.path.join(d, o)
            got[o] = open(path, "rb").read().decode("latin-1") if os.path.exists(path) else None
        return Result(rc, err, got, "reorf -%s in.fa %s" % (cmd, " ".join(map(str, args))))
    finally:
        shutil.rmtree(d, ignore_errors=True)


def good(text, args, outs=("output",), **kw):
    r = run(text, args, outs, **kw)
    check(r.rc == 0, "%s\nexit code %s\n%s" % (r.cmd, r.rc, r.err[-600:]))
    return r


def parse(text):
    recs = []
    for line in text.split("\n"):
        if line.startswith(">"):
            recs.append([line[1:], ""])
        elif line:
            recs[-1][1] += line
    return [tuple(r) for r in recs]


def same(got, want, what):
    if got != want:
        raise Fail("%s\n--- got\n%s\n--- expected\n%s" % (what, str(got)[:1500], str(want)[:1500]))


# ----------------------------------------------------------------- regressions
# Expected text here was worked out by hand.

ORF10 = "ATG" + "GCC" * 9 + "TAA"
S45 = "CCCCC" + ORF10 + "CCCCCCC"       # M at base 6, last codon ends at 35, L = 45


def only_labels(r, out="output"):
    return [x[0] for x in parse(r.outs[out])]


def regress_minus_coordinates():
    """Finding 1: minus frames run from high to low and stay within 1..L."""
    r = good(fasta([("m", synth.rc(S45))]), ["-mincodons", 5, "-frame", "-3"])
    same(r.outs["output"], ">m orf1 code1 40-11/45(-3)\nMAAAAAAAAA\n", r.cmd)


def regress_circular_coordinates():
    """Finding 2: positions wrap at L, on both strands."""
    w = S45[20:] + S45[:20]
    r = good(fasta([("w", w)]), ["-mincodons", 5, "-circular", "-frame", 1])
    same(r.outs["output"], ">w orf1 code1 31-15/45(+1)\nMAAAAAAAAA\n", r.cmd)
    r = good(fasta([("w", synth.rc(w))]), ["-mincodons", 5, "-circular", "-frame", -1])
    same(r.outs["output"], ">w orf1 code1 15-31/45(-1)\nMAAAAAAAAA\n", r.cmd)
    # Endless, L%3 == 0 then 1. Both end at the base before the start.
    r = good(">e\nGCCATGGCC\n", ["-mincodons", 1, "-circular", "-frame", 1])
    same(r.outs["output"], ">e orf1 code1 4-3/9(+1)Ce\nMAA\n", r.cmd)
    r = good(">e\nCATGCCC\n", ["-mincodons", 1, "-circular", "-frame", 1])
    # Codons from base 1: CAT GCC CCA TGC CCC ATG CCC -> H A P C P M P, M is codon 5, base 16 = 2.
    same(r.outs["output"], ">e orf1 code1 2-1/7(+1)Co\nMPHAPCP\n", r.cmd)


def regress_style2_duplicate():
    """Finding 3: one ORF per stop when the last codon is a stop."""
    h = "GCC" * 3 + "ATG" + "GCC" * 6 + "TAA" + "GCC" * 4 + "TAA"
    r = good(fasta([("h", h)]), ["-mincodons", 2, "-circular", "-orfstyle", 2, "-frame", 1])
    same(r.outs["output"], ">h orf1 code1 1-30/48(+1)\nAAAMAAAAAA\n"
         ">h orf2 code1 34-45/48(+1)\nAAAA\n", r.cmd)


def regress_lowercase_u():
    """Finding 4: complement of u."""
    dna = synth.rc(S45)
    for s in (dna, dna.lower(), dna.replace("T", "U"), dna.lower().replace("t", "u")):
        r = good(fasta([("u", s)]), ["-frame", -3], cmd="translate")
        same(r.outs["output"], ">u frame-3\nPMAAAAAAAAA*PP\n", r.cmd + " " + s)


def regress_fev_no_codons():
    """Finding 5: a frame with no codons is not endless."""
    r = good(">a\nAC\n>b\nGCCC\n", ["-mincodons", 1], ["fevout"])
    # b: frames +1, +2, -1, -2 have one codon and no stop or M; +3 and -3 have none.
    same(r.outs["fevout"], "b\tmaxorf=endless-startless/2/2\n", r.cmd)


def regress_header_at_eof():
    """Finding 6: a header at end of file with no newline."""
    for s in (">foo", ">a\n>foo", ">foo\n", ">a\nACGT\n>foo", "", "\n"):
        r = good(s, [], timeout=10)
        same(r.outs["output"], "", repr(s))


def regress_leading_blank_line():
    """Finding 7."""
    for blank in ("\n", "\n\n\n", "\r\n"):
        r = good(blank + fasta([("p", S45)]), ["-mincodons", 5, "-frame", 3])
        same(r.outs["output"], ">p orf1 code1 6-35/45(+3)\nMAAAAAAAAA\n", repr(blank))


def regress_long_lines():
    """Finding 9: line lengths around the reader's 64 kb buffer step. The overflow
    itself is only visible in an AddressSanitizer build."""
    for n in (65535, 65536, 65537, 131072, 131073):
        seq = "GCC" * (n // 3 - 11) + ORF10
        seq = "C" * (n - len(seq)) + seq
        start = n - 33 + 1
        r = good(fasta([("x", seq)]), ["-mincodons", 10, "-frame", (start - 1) % 3 + 1])
        same(r.outs["output"], ">x orf1 code1 %d-%d/%d(%+d)\nMAAAAAAAAA\n" %
             (start, n - 3, n, (start - 1) % 3 + 1), "line length %d" % n)


def regress_fev_rounding():
    """31.25 is an exact tie, printed as 31.2 by %.1f, whatever the output mode."""
    seq = "ATG" + "GCC" * 14 + "TAA"       # 15 codons, 48 nt
    for a, want in (([], "maxorf=15/31.2"), (["-longest_orf"], "maxorf=15/31.2"),
                    (["-longest_orf_per_strand"], "maxorf_plus=15/31.2")):
        r = good(fasta([("f", seq)]), ["-mincodons", 5, "-frame", 1] + a, ["fevout"])
        same(r.outs["fevout"], "f\t%s\n" % want, r.cmd)


def regress_npct_exact_limit():
    """An ORF with exactly P% N is kept for every P from 1 to 99."""
    recs = {}
    for p in range(1, 100):
        for codons in (25, 50, 75, 100, 700):      # 3*codons*p/100 is an integer for some
            if 3 * codons * p % 100 == 0 and 3 * codons * p // 100 <= 3 * codons - 3:
                n = 3 * codons * p // 100
                recs.setdefault(p, []).append("ATG" + "N" * n + "C" * (3 * codons - 3 - n) + "TAA")
    for p, seqs in recs.items():
        text = fasta([("c%d" % i, s) for i, s in enumerate(seqs)])
        for limit, want in ((p, len(seqs)), (p - 0.01, 0)):
            r = good(text, ["-mincodons", 5, "-frame", 1, "-maxorfnpct", limit])
            same(len(parse(r.outs["output"])), want, r.cmd)


def regress_style9_stop_only():
    """Found by the oracle: codon 0 is a stop but is not a whole ORF, because the codons
    at the end of the circular frame come before it."""
    a = ["-mincodons", 1, "-frame", 1, "-orfstyle", 9]
    same(good(">a\nTAAGCC\n", a + ["-circular"]).outs["output"], "", "circular")
    same(good(">a\nTAAGCC\n", a).outs["output"], ">a orf1 code1 1-3/6(+1)\n*\n", "linear")


def regress_empty_sequence_warning():
    """Line numbers in the warning, with the sequences spread over many chunks."""
    recs = []
    want = []
    for i in range(3000):
        if i % 500 == 7:
            want.append("Empty sequence at line %d in" % (2 * i + 1))
            recs.append(">e%d\n\n" % i)
        else:
            recs.append(">s%d\n%s\n" % (i, "ACGT" * 100))
    r = good("".join(recs), [], threads=8)
    same(re.findall(r"Empty sequence at line \d+ in", r.err), want, "warnings")


def regress_chunk_boundaries():
    """The reader cuts the file where '>' starts a line, working in 256 kb blocks. Put
    record starts at every position near a block boundary, and '>' inside labels."""
    block = 256 * 1024
    for eol in ("\n", "\r\n"):
        for at in list(range(block - 3, block + 4)) + [2 * block, 3 * block + 1]:
            n = at - len(">a") - 2 * len(eol)       # second record starts at byte `at`
            recs = [("a", "C" * n), ("b > c>d", "GCCATG"), ("e", "ATGGCC")]
            r = good(fasta(recs, 0, eol), ["-frame", 1], cmd="translate", threads=4)
            same([(l, len(s), s[-2:]) for l, s in parse(r.outs["output"])],
                 [("a frame+1", n // 3, "PP"), ("b > c>d frame+1", 2, "AM"), ("e frame+1", 2, "MA")],
                 "second record at byte %d" % at)
    recs = [("r%d>x >y>%d" % (i, i), "ATGGCCTAA") for i in range(60000)]
    r = good(fasta(recs), ["-mincodons", 1, "-frame", 1], threads=8)
    want = "".join(">%s orf1 code1 1-6/9(+1)\nMA\n" % l for l, _ in recs)
    check(r.outs["output"] == want, "labels containing '>'")


def regress_bad_options():
    """Findings 8 and 10, and incompatible options: exit non-zero with a message."""
    g = "getorfs"
    t = "translate"
    bad = [(g, ["-frame", x]) for x in ("0", "4", "7", "-4", "foo", "1x", "+", "")]
    bad += [(t, ["-frame", x]) for x in ("0", "7", "foo", "1x")]
    bad += [(g, a) for a in (
        ["-mincodons", 0], ["-mincodons", 0, "-orfstyle", 1], ["-mincodons", "x"],
        ["-maxorfnpct", 101], ["-maxorfnpct", -1], ["-orfstyle", 16], ["-code", 7],
        ["-circular", "-linear"], ["-linear", "-single_endless"],
        ["-linear", "-double_endless"], ["-single_endless", "-double_endless"],
        ["-longest_orf", "-longest_orf_per_strand"], ["-nosuchoption"],
        ["-nosuchoption", 1], ["-mincodons"])]
    bad += [(t, ["-single_endless", "-double_endless"]), (t, ["-code", 7])]
    for cmd, a in bad:
        r = run(fasta([("p", S45)]), a, cmd=cmd, timeout=10, threads=0)
        check(r.rc not in (0, "timeout") and r.rc > 0, "%s: exit code %s" % (r.cmd, r.rc))
        check("assert" not in r.err, "%s: assertion instead of a message\n%s" % (r.cmd, r.err[-300:]))
        check(len(r.err.strip()) > 10, "%s: no message" % r.cmd)
    for x in ("1", "+1", "-1", "+3", "-3"):
        good(fasta([("p", S45)]), ["-frame", x])


def regress_bad_fasta():
    for s in ("hello\nACGT\n", "ACGT", "@q\nACGT\n+\nIIII\n"):
        r = run(s, [], timeout=10)
        check(r.rc not in (0, "timeout") and r.rc > 0, "%r: exit code %s" % (s, r.rc))


def regress_translate_unused_options():
    """Finding 11, and options that -translate documents as ignored."""
    s = fasta([("p", S45)])
    plain = good(s, [], cmd="translate").outs["output"]
    for a in (["-linear"], ["-plus_only"], ["-minus_only"], ["-mincodons", 100]):
        r = good(s, a, cmd="translate")
        same(r.outs["output"], plain, r.cmd)
        check("not used" in r.err, "%s: no warning" % r.cmd)
    r = good(s, [], ["ntout"], cmd="translate")
    check(r.outs["ntout"] is None, "-translate created an empty -ntout file")
    check("not used" in r.err, "-translate -ntout: no warning")


def regress_input_formats():
    """CRLF, wrapped lines, gaps, digits, spaces and label text."""
    want = ">p q|1 x orf1 code1 6-35/45(+3)\nMAAAAAAAAA\n"
    a = ["-mincodons", 5, "-frame", 3]
    spaced = S45[:10] + " " + S45[10:20] + "--." + S45[20:30] + "123*" + S45[30:]
    for s in (fasta([("p q|1 x", S45)]), fasta([("p q|1 x", S45)], 7),
              fasta([("p q|1 x", S45)], 7, "\r\n"), fasta([("p q|1 x", spaced)]),
              fasta([("p q|1 x", S45)]).rstrip("\n"), fasta([("p q|1 x", S45)], 7).replace("\nC", "\n\nC", 1)):
        same(good(s, a).outs["output"], want, repr(s))
    r = good(fasta([("p q|1 x", S45)]), a + ["-trunclabels"])
    same(r.outs["output"], want.replace("p q|1 x", "p"), r.cmd)


# --------------------------------------------------------------------- planted


def planted_set(rng, n, circular):
    out = []
    for i in range(n):
        lengths = [rng.randint(2, 40) for _ in range(rng.randint(1, 6))]
        seq, orfs = synth.planted(rng, lengths, circular=circular,
                                  rotate=rng.randrange(1, 2000) if circular else 0,
                                  residue=i % 3,
                                  edge=not circular and len(lengths) > 1 and rng.random() < 0.4)
        out.append(("s%d" % i, seq, orfs))
    return out


def check_planted(recs, circular, args, keep=lambda o, f: True, pick=lambda rows: rows, sep=" "):
    aa = nt = ""
    for label, seq, orfs in recs:
        for lab, a, n, f in pick(synth.planted_records(label, seq, orfs, circular, sep, keep)):
            aa += ">%s\n%s\n" % (lab, a)
            nt += ">%s\n%s\n" % (lab, n)
    r = good(fasta([(l, s) for l, s, _ in recs], 60),
             args + ["-fasta_cols", 0] + (["-circular"] if circular else []), ["output", "ntout"])
    same(r.outs["output"], aa, r.cmd)
    same(r.outs["ntout"], nt, r.cmd)


def pick_longest(rows):
    best = sorted(rows, key=lambda r: (-len(r[1]), r[3] < 0, int(re.search(r"orf(\d+) ", r[0]).group(1))))
    return best[:1]


def pick_per_strand(rows):
    return pick_longest([r for r in rows if r[3] > 0]) + pick_longest([r for r in rows if r[3] < 0])


def planted_all_options(rng):
    for circular in (False, True):
        recs = planted_set(rng, 60, circular)
        check_planted(recs, circular, ["-mincodons", 1])
        check_planted(recs, circular, [], lambda o, f: len(o.aa) >= 30)     # default mincodons
        for m in (2, 10, 25, 40, 41):
            check_planted(recs, circular, ["-mincodons", m], lambda o, f: len(o.aa) >= m)
        for fr in FRAMES:
            check_planted(recs, circular, ["-mincodons", 1, "-frame", "%+d" % fr], lambda o, f: f == fr)
        check_planted(recs, circular, ["-mincodons", 1, "-plus_only"], lambda o, f: f > 0)
        check_planted(recs, circular, ["-mincodons", 1, "-minus_only"], lambda o, f: f < 0)
        check_planted(recs, circular, ["-mincodons", 1, "-plus_only", "-minus_only"], lambda o, f: False)
        check_planted(recs, circular, ["-mincodons", 1, "-longest_orf"], pick=pick_longest)
        check_planted(recs, circular, ["-mincodons", 1, "-longest_orf_per_strand"], pick=pick_per_strand)
        check_planted(recs, circular, ["-mincodons", 1, "-sep", "|"], sep="|")


def planted_mincodons_edge(rng):
    """length-1, length, length+1; with bit 8 the stop counts."""
    for n in (2, 9, 30, 31):
        seq, orfs = synth.planted(rng, [n])
        for style, length in (([], n), (["-orfstyle", 0], n), (["-orfstyle", 8], n + 1)):
            for m in (length - 1, length, length + 1):
                r = good(fasta([("a", seq)]), ["-mincodons", m] + style)
                same(len(parse(r.outs["output"])), int(length >= m), "ORF length %d, %s" % (length, r.cmd))


def planted_ties(rng):
    """Equal lengths: plus strand wins, then frame order, then order in the frame."""
    for circular in (False, True):
        recs = []
        for i in range(40):
            k = rng.randint(2, 5)
            seq, orfs = synth.planted(rng, [12] * k + [5], circular=circular, residue=i % 3)
            recs.append(("t%d" % i, seq, orfs))
        check_planted(recs, circular, ["-mincodons", 1, "-longest_orf"], pick=pick_longest)
        check_planted(recs, circular, ["-mincodons", 1, "-longest_orf_per_strand"], pick=pick_per_strand)


def planted_npct(rng):
    """Replace bases inside a 20-codon ORF (60 nt) with N: 15 N = 25% exactly."""
    while True:
        seq, orfs = synth.planted(rng, [20], strands=[1])
        s = orfs[0].start - 1
        # N must not remove the only stop of another frame, or hit the M or the stop.
        if synth.all_frames_have_stop(seq[:s + 3] + "N" * 57 + seq[s + 60:], False):
            break
    for n, pct, ok in ((15, None, 1), (16, None, 0), (15, 25, 1), (15, 24.9, 0), (0, 0, 1), (1, 0, 0),
                       (30, 50, 1), (31, 50, 0), (57, 100, 1), (57, 95, 1), (57, 94, 0), (12, 20, 1), (13, 20, 0)):
        for letter in "Nn":
            q = seq[:s + 3] + letter * n + seq[s + 3 + n:]
            for strand_seq in (q, q[::-1].translate(str.maketrans("ACGTNn", "TGCANn"))):
                a = ["-mincodons", 1] + ([] if pct is None else ["-maxorfnpct", pct])
                r = good(fasta([("a", strand_seq)]), a)
                same(len(parse(r.outs["output"])), ok, "%d of 60 N, %s" % (n, r.cmd))
    # The stop counts toward the percentage only with bit 8: 15/60 = 25%, 15/63 < 24%.
    q = seq[:s + 3] + "N" * 15 + seq[s + 18:]
    for style, ok in ((0, 0), (8, 1)):
        r = good(fasta([("a", q)]), ["-mincodons", 1, "-maxorfnpct", 24, "-orfstyle", style])
        same(len(parse(r.outs["output"])), ok, r.cmd)


# ------------------------------------------------------------- self-consistency

LABEL = re.compile(r"^(\S+) orf(\d+) code1 (\d+)-(\d+)/(\d+)\(([+-]\d)\)(C[eo])?(m)?$")
COMP_ANY = str.maketrans("ACGTN", "TGCAN")


def slice_by_label(seq, label, nt_len):
    """Bases from start, nt_len of them, in reading direction, and the end position."""
    L = len(seq)
    m = LABEL.match(label)
    check(m, "label format: " + label)
    start, end, ll, frame = int(m[3]), int(m[4]), int(m[5]), int(m[6])
    check(ll == L and 1 <= start <= L and 1 <= end <= L, "coordinates out of range: " + label)
    step = 1 if frame > 0 else -1
    pos = [(start - 1 + step * i) % L for i in range(nt_len)]
    check(pos[-1] + 1 == end, "end coordinate: " + label)
    s = "".join(seq[p] for p in pos)
    return (s if frame > 0 else s.translate(COMP_ANY)), start, end, frame


def self_consistency(rng):
    """-ntout equals the input sliced by the label; translating it gives -output; reverse
    complement swaps strands; rotation of a circular sequence keeps the ORFs."""
    recs = [("r%d" % i, synth.random_uniform(rng, rng.randint(1500, 4000)))
            for i in range(40)]
    seqs = dict(recs)
    for circular in (False, True):
        for style in (None, 0, 5, 7, 8, 15):
            a = ["-mincodons", 8] + (["-circular"] if circular else [])
            a += [] if style is None else ["-orfstyle", style]

            def orfs(rs):
                r = good(fasta(rs, 80), a, ["output", "ntout"])
                aa, nt = parse(r.outs["output"]), parse(r.outs["ntout"])
                same([x[0] for x in aa], [x[0] for x in nt], r.cmd)
                return aa, nt
            aa, nt = orfs(recs)
            check(len(aa) > 100, "too few ORFs to be a useful test")
            fwd = set()
            for (lab, p), (_, n) in zip(aa, nt):
                name = lab.split()[0]
                s, start, end, frame = slice_by_label(seqs[name], lab, len(n))
                same(n, s, "nucleotides of " + lab)
                fwd.add((name, start, end, frame > 0, n))
            # Translate the nucleotides as separate sequences.
            t = good(fasta([(str(i), n) for i, (_, n) in enumerate(nt)], 80), ["-frame", 1], cmd="translate")
            same([p for _, p in parse(t.outs["output"])], [p for _, p in aa], "translation of -ntout")
            # Reverse complement.
            rev = set()
            for lab, n in orfs([(l, synth.rc(s)) for l, s in recs])[1]:
                m = LABEL.match(lab)
                L = int(m[5])
                rev.add((m[1], L + 1 - int(m[3]), L + 1 - int(m[4]), int(m[6]) < 0, n))
            same(sorted(rev), sorted(fwd), "reverse complement, %s" % a)
            # Rotation. Bit 1 depends on where codon 0 is, so it is left out. Stop-free
            # frames are left out because the first M depends on the origin.
            if circular and not (style or 0) & 1:
                rot = set()
                for lab, n in orfs([(l, s[700:] + s[:700]) for l, s in recs])[1]:
                    m = LABEL.match(lab)
                    L = int(m[5])
                    if not m[7]:
                        rot.add((m[1], (int(m[3]) - 1 + 700) % L + 1, (int(m[4]) - 1 + 700) % L + 1,
                                 int(m[6]) > 0, n))
                endless = {l.split()[0] + n for l, n in nt if LABEL.match(l)[7]}
                same(sorted(rot), sorted(x for x in fwd if x[0] + x[4] not in endless), "rotation, %s" % a)


def self_case_and_rna(rng):
    """Lower case and U do not change -output, -fevout or labels."""
    recs = [("r%d" % i, synth.random_tokens(rng, rng.randint(3, 300))) for i in range(300)]
    for a in ([], ["-circular"], ["-circular", "-orfstyle", 3], ["-orfstyle", 15]):
        a = a + ["-mincodons", 2]
        base = good(fasta(recs), a, ["output", "fevout"]).outs
        for f in (str.lower, lambda s: s.replace("T", "U"), lambda s: s.lower().replace("t", "u")):
            same(good(fasta([(l, f(s)) for l, s in recs]), a, ["output", "fevout"]).outs, base, str(a))


def self_threads(rng):
    """Same bytes for any number of threads, across several batches."""
    recs = [("r%d" % i, synth.random_tokens(rng, rng.choice((20, 200, 2000)))) for i in range(5000)]
    s = fasta(recs, 80)
    base = good(s, ["-mincodons", 5], OUTS, threads=1).outs
    for t in (2, 4, 16, 0):
        same(good(s, ["-mincodons", 5], OUTS, threads=t).outs == base, True, "threads %d" % t)
    base = good(s, [], cmd="translate", threads=1).outs
    for t in (4, 16):
        same(good(s, [], cmd="translate", threads=t).outs == base, True, "translate, threads %d" % t)


# ---------------------------------------------------------------------- getorf


def getorf_linear(rng):
    """All M-to-stop ORFs in all six frames of linear sequences, planted and random.
    getorf also reports ORFs that run off the end, which the default definition here
    does not, so each getorf ORF is kept only if a stop codon follows it."""
    exe = shutil.which("getorf") or os.path.expanduser("~/miniconda3/bin/getorf")
    if not os.path.exists(exe):
        raise Skip("EMBOSS getorf is not installed")
    recs = [(l, s) for l, s, _ in planted_set(rng, 200, False)]
    recs += [("u%d" % i, synth.random_uniform(rng, rng.randint(60, 4000))) for i in range(200)]
    recs += [("k%d" % i, synth.random_tokens(rng, rng.randint(30, 900))) for i in range(300)]
    recs += [("g%d" % i, synth.random_few_stops(rng, rng.randint(30, 2000))) for i in range(200)]
    seqs = dict(recs)
    mincodons = 3
    fa = os.path.join(WORK, "getorf.fa")
    out = os.path.join(WORK, "getorf.out")
    with open(fa, "w") as f:
        f.write(fasta(recs, 60))
    subprocess.run([exe, "-sequence", fa, "-outseq", out, "-find", "1", "-table", "0", "-minsize",
                    str(3 * mincodons), "-maxsize", "1000000", "-auto"], check=True)
    theirs = set()
    for lab, aa in parse(open(out).read()):
        m = re.match(r"^(\S+)_\d+ \[(\d+) - (\d+)\]", lab)
        name, start, end = m[1], int(m[2]), int(m[3])
        s = seqs[name]
        stop = s[end:end + 3] if start < end else synth.rc(s[max(0, end - 4):end - 1])
        if aa.startswith("M") and stop in synth.STOPS:
            theirs.add((name, start, end, aa))
    ours = set()
    r = good(fasta(recs, 60), ["-mincodons", mincodons, "-orfstyle", 0])
    for lab, aa in parse(r.outs["output"]):
        m = LABEL.match(lab)
        ours.add((m[1], int(m[3]), int(m[4]), aa))
    mine = {(l, o.start, o.end, o.aa) for l, s in recs for o in
            oracle.find_orfs(s, orfstyle=0, mincodons=mincodons)}
    check(len(theirs) > 2000, "too few ORFs to be a useful test")
    for name, other in (("reorf", ours), ("oracle", mine)):
        diff = sorted(other ^ theirs)
        check(not diff, "%s and getorf differ on %d ORFs, for example %s (%s has it: %s)\n%s" % (
            name, len(diff), diff[:1], name, diff[:1] and diff[0] in other, diff and seqs[diff[0][0]]))


# ---------------------------------------------------------------------- oracle

def opts_to_args(o):
    a = []
    for k, v in o.items():
        if k == "longest":
            a += {None: [], "orf": ["-longest_orf"], "strand": ["-longest_orf_per_strand"]}[v]
        elif v is True:
            a.append("-" + k)
        elif v is not False and v is not None:
            a += ["-" + k, "%+d" % v if k == "frame" else v]
    return a


def oracle_text(cmd, recs, o):
    if cmd == "translate":
        return {"output": oracle.translate_output(recs, **o)}
    return oracle.getorfs_output(recs, **o)


def oracle_bad(cmd, recs, o):
    outs = ("output",) if cmd == "translate" else OUTS
    r = run(fasta(recs), opts_to_args(o), outs, cmd=cmd)
    want = oracle_text(cmd, recs, o)
    if r.rc != 0:
        return "exit code %s\n%s" % (r.rc, r.err[-400:])
    for k in outs:
        if r.outs[k] != want[k]:
            return "-%s\n--- got\n%s\n--- expected\n%s" % (k, r.outs[k][:1200], want[k][:1200])
    return None


def oracle_case(job):
    """One command line on many records. On a difference, reduce to a small example."""
    cmd, recs, o = job
    if not oracle_bad(cmd, recs, o):
        return None
    while len(recs) > 1:
        half = len(recs) // 2
        for part in (recs[:half], recs[half:]):
            if oracle_bad(cmd, part, o):
                recs = part
                break
        else:
            break
    if len(recs) == 1:
        label, s = recs[0]
        n = max(1, len(s) // 2)
        while n:
            i = 0
            while i + n <= len(s) and len(s) > n:
                t = s[:i] + s[i + n:]
                if oracle_bad(cmd, [(label, t)], o):
                    s = t
                else:
                    i += n
            n //= 2
        recs = [(label, s)]
    return "reorf -%s in.fa %s\n%s\n%s" % (cmd, " ".join(map(str, opts_to_args(o))), fasta(recs)[:2000],
                                           oracle_bad(cmd, recs, o))


def oracle_jobs(jobs):
    # Threads are enough for the program; the oracle itself is Python, so use processes.
    with concurrent.futures.ProcessPoolExecutor(ARGS.jobs, initializer=init_worker,
                                                initargs=(ARGS, WORK)) as ex:
        bad = [x for x in ex.map(oracle_case, jobs, chunksize=4) if x]
    if bad:
        raise Fail("%d of %d command lines differ. Smallest example:\n%s" % (len(bad), len(jobs), min(bad, key=len)))
    return "%d command lines" % len(jobs)


def init_worker(args, work):
    global ARGS, WORK
    ARGS, WORK = args, work


def short_set(rng):
    """Every length 1..12 several times, then longer mixtures."""
    recs = []
    for n in range(1, 13):
        for k in range(6):
            recs.append(("n%d.%d" % (n, k), synth.random_mix(rng, n)))
    for i in range(60):
        recs.append(("x%d" % i, synth.random_mix(rng, rng.randint(13, 120))))
    return recs


def oracle_all_combinations(rng):
    """topology x orfstyle x frame/strand x longest, on shared short sequences."""
    recs = short_set(rng)
    sel = [{}] + [{"frame": f} for f in FRAMES] + [{"plus_only": True}, {"minus_only": True}]
    jobs = []
    for circ, style, s, lo in itertools.product((False, True), [None] + list(range(16)), sel,
                                                (None, "orf", "strand")):
        jobs.append(("getorfs", recs, dict(s, circular=circ, orfstyle=style, longest=lo, mincodons=rng.choice((1, 1, 2, 3)))))
    return oracle_jobs(jobs)


def oracle_random_combinations(rng):
    jobs = []
    for _ in range(600):
        o = {"mincodons": rng.choice((1, 2, 5, 10, 30)), "code": rng.choice([1] + CODES),
             "maxorfnpct": rng.choice((0, 5, 12.5, 25, 50, 100)),
             "orfstyle": rng.choice([None, 5, 7, 13] + list(range(16))),
             "longest": rng.choice((None, None, "orf", "strand"))}
        if rng.random() < 0.3:
            o["frame"] = rng.choice(FRAMES)
        if rng.random() < 0.2:
            o[rng.choice(("plus_only", "minus_only"))] = True
        top = rng.choice(("", "", "circular", "circular", "single_endless", "double_endless"))
        if top:
            o[top] = True
        if rng.random() < 0.4:
            o["fasta_cols"] = rng.choice((0, 1, 7, 60, 100, 1000))
        if rng.random() < 0.2:
            o["sep"] = rng.choice(("|", ";", "__"))
        recs = [("r%d some text" % i, synth.random_mix(rng, rng.randint(1, 500))) for i in range(40)]
        jobs.append(("getorfs", recs, o))
    return oracle_jobs(jobs)


def oracle_long_sequences(rng):
    recs = [("L%d" % i, f(rng, rng.randint(3000, 9000))) for i, f in
            enumerate([synth.random_uniform, synth.random_tokens, synth.random_few_stops, synth.random_messy] * 2)]
    return oracle_jobs([("getorfs", [r], dict(circular=c, orfstyle=s, mincodons=m)) for r in recs
                        for c in (False, True) for s in (None, 5, 15) for m in (10, 30)])


def oracle_codes(rng):
    """Every genetic code, all 64 codons in every frame."""
    codons = ["".join(c) for c in itertools.product("TCAG", repeat=3)]
    recs = []
    for i in range(12):
        rng.shuffle(codons)
        recs.append(("c%d" % i, "".join(codons)))
    jobs = [("translate", recs, {"code": c, "circular": k}) for c in CODES for k in (False, True)]
    jobs += [("getorfs", recs, {"code": c, "circular": k, "mincodons": 1}) for c in CODES for k in (False, True)]
    return oracle_jobs(jobs)


def oracle_translate(rng):
    recs = short_set(rng) + [("y%d" % i, synth.random_mix(rng, rng.randint(50, 400))) for i in range(60)]
    jobs = []
    for top, fr, cols in itertools.product(({}, {"circular": True}, {"single_endless": True},
                                            {"double_endless": True}), (None,) + FRAMES, (None, 0, 1, 33)):
        jobs.append(("translate", recs, dict(top, frame=fr, fasta_cols=cols, code=rng.choice([1] + CODES))))
    return oracle_jobs(jobs)


# ------------------------------------------------------------------------ main

def main():
    global ARGS, WORK
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    exe = ".exe" if os.name == "nt" else ""
    ap.add_argument("--bin", default="../bin/reorf" + exe)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--rounds", type=int, default=1, help="repeat random tests with seed, seed+1, ...")
    ap.add_argument("--only", default="", help="run tests whose name contains this text")
    ap.add_argument("--jobs", type=int, default=max(1, min(16, (os.cpu_count() or 1) // 4)),
                    help="command lines to run at once (2 threads each)")
    ap.add_argument("--faildir", default="../tmp", help="failure details are written here")
    ARGS = ap.parse_args()
    ARGS.bin = os.path.abspath(ARGS.bin)
    if not os.path.exists(ARGS.bin):
        sys.exit("No such program: " + ARGS.bin)
    prefixes = ("regress_", "planted_", "self_", "getorf_", "oracle_")
    helpers = {"planted_set", "oracle_text", "oracle_bad", "oracle_case", "oracle_jobs"}
    tests = [(n, f) for n, f in globals().items()
             if n.startswith(prefixes) and callable(f) and n not in helpers and ARGS.only in n]
    failed = []
    with tempfile.TemporaryDirectory(prefix="test_orfs_") as WORK:
        for seed in range(ARGS.seed, ARGS.seed + ARGS.rounds):
            for name, f in tests:
                needs_rng = f.__code__.co_argcount == 1
                if not needs_rng and seed != ARGS.seed:
                    continue
                note = ""
                try:
                    note = (f(random.Random("%s %d" % (name, seed))) if needs_rng else f()) or ""
                    status = "ok"
                except Skip as e:
                    status, note = "SKIP", str(e)
                except Fail as e:
                    status, note = "FAIL", str(e)
                print("%-5s%s%s%s" % (status, name, " seed %d" % seed if needs_rng else "",
                                      ": " + (note if status != "FAIL" else note[:700]) if note else ""), flush=True)
                if status == "FAIL":
                    failed.append(name)
                    os.makedirs(ARGS.faildir, exist_ok=True)
                    with open(os.path.join(ARGS.faildir, "fail_%s_%d.txt" % (name, seed)), "w") as out:
                        out.write(note + "\n")
    print("\n%d failed%s" % (len(failed), ": " + ", ".join(failed) if failed else ""))
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
