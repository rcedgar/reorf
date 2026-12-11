"""Synthetic sequences for testing reorf.

Two kinds:
  planted()    the complete correct output is known by construction. Nothing here
               searches for ORFs: the only ATG on either strand are the planted
               starts (checked by plain substring search), so with the default ORF
               definition there can be no other ORF. Every frame is also checked to
               contain a stop, so there are no stop-free frames.
  random_*()   unconstrained sequences, for comparison with the oracle and getorf.

All functions take a random.Random so that results depend only on the seed.
"""

STOPS = ("TAA", "TAG", "TGA")
COMP = str.maketrans("ACGT", "TGCA")


def rc(s):
    return s[::-1].translate(COMP)


class Planted:
    """One ORF written down by the generator. Positions are 1-based, plus strand."""

    def __init__(self, strand, start, end, aa, nt, stop):
        self.strand = strand    # +1 or -1
        self.start = start      # first base of the M codon
        self.end = end          # last base of the last codon before the stop
        self.aa = aa
        self.nt = nt
        self.stop = stop


# Amino acids of the codons used inside planted ORFs, written out by hand.
CODON_AA = {
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A", "TGT": "C", "TGC": "C",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E", "TTT": "F", "TTC": "F",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G", "CAC": "H", "ATT": "I",
    "ATC": "I", "ATA": "I", "AAA": "K", "AAG": "K", "CTT": "L", "CTC": "L",
    "CTG": "L", "TTG": "L", "AAT": "N", "AAC": "N", "CCT": "P", "CCC": "P",
    "CCA": "P", "CCG": "P", "CAA": "Q", "CAG": "Q", "CGT": "R", "CGC": "R",
    "CGA": "R", "CGG": "R", "AGA": "R", "AGG": "R", "TCT": "S", "TCC": "S",
    "AGT": "S", "AGC": "S", "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V", "TGG": "W", "TAT": "Y",
    "TAC": "Y",
}
CODONS = sorted(CODON_AA)


def has_m(s):
    """True if ATG occurs on either strand at any offset."""
    return "ATG" in s or "CAT" in s


def spacer(rng, n):
    s = ""
    while len(s) < n:
        c = rng.choice("ACGT")
        if not has_m((s[-2:] + c)):
            s += c
    return s


def orf_body(rng, codons):
    """ATG + (codons-1) sense codons + stop, with no other ATG or CAT inside."""
    while True:
        s = "ATG"
        aa = "M"
        while len(aa) < codons:
            c = rng.choice(CODONS)
            if not has_m(s[-2:] + c):
                s += c
                aa += CODON_AA[c]
        stop = rng.choice(STOPS)
        if not has_m(s[-2:] + stop):
            return s, aa, stop


def positions(s, words):
    out = set()
    for w in words:
        i = s.find(w)
        while i >= 0:
            out.add(i)
            i = s.find(w, i + 1)
    return out


def all_frames_have_stop(seq, circular):
    L = len(seq)
    t = seq + seq[:2] if circular else seq
    for s in (t, rc(t)):
        # Which frame is which does not matter, only that all three residues occur.
        if circular and L % 3 != 0:
            if not positions(s, STOPS):
                return False
        elif len({i % 3 for i in positions(s, STOPS)}) < 3:
            return False
    return True


def planted(rng, lengths, *, circular=False, rotate=0, residue=None,
            min_spacer=20, max_spacer=80, strands=None, edge=False):
    """Returns (seq, [Planted]). lengths are amino-acid lengths, in plus-strand
    order. rotate moves the first `rotate` bases to the end (circular only).
    residue forces len(seq)%3. edge puts ORFs flush with both ends (linear)."""
    if edge and len(lengths) < 2:
        raise ValueError("edge needs at least two ORFs, or residue and stops may be impossible")
    for _ in range(100000):
        seq = "" if edge else spacer(rng, rng.randint(min_spacer, max_spacer))
        orfs = []
        for k, n in enumerate(lengths):
            body, aa, stop = orf_body(rng, n)
            strand = strands[k] if strands else rng.choice((1, -1))
            at = len(seq)
            if strand > 0:
                seq += body + stop
                orfs.append(Planted(1, at + 1, at + 3 * n, aa, body, stop))
            else:
                seq += rc(body + stop)
                orfs.append(Planted(-1, at + 3 + 3 * n, at + 4, aa, body, stop))
            if not (edge and k + 1 == len(lengths)):
                seq += spacer(rng, rng.randint(min_spacer, max_spacer))
        if residue is not None and len(seq) % 3 != residue:
            continue
        # Exactly one ATG per planted ORF, including across the origin.
        t = seq + seq[:2] if circular else seq
        plus = positions(t, ["ATG"])
        minus = positions(t, ["CAT"])
        if plus != {o.start - 1 for o in orfs if o.strand > 0}:
            continue
        if minus != {o.start - 3 for o in orfs if o.strand < 0}:
            continue
        if not all_frames_have_stop(seq, circular):
            continue
        break
    else:
        raise RuntimeError("planted() cannot satisfy these arguments")
    if rotate:
        assert circular
        L = len(seq)
        r = rotate % L
        seq = seq[r:] + seq[:r]
        for o in orfs:
            o.start = (o.start - 1 - r) % L + 1
            o.end = (o.end - 1 - r) % L + 1
    return seq, orfs


def frame_and_codon(o, L, circular):
    """Frame number and codon number of a planted start."""
    off = o.start - 1 if o.strand > 0 else L - o.start
    if circular and L % 3 != 0:
        return o.strand, next(i for i in range(L) if 3 * i % L == off)
    return o.strand * (off % 3 + 1), off // 3


FRAME_ORDER = {f: i for i, f in enumerate((1, 2, 3, -1, -2, -3))}


def planted_records(label, seq, orfs, circular, sep=" ", keep=lambda o, f: True):
    """[(label, aa, nt, frame)] in output order for the default ORF definition."""
    L = len(seq)
    rows = []
    for o in orfs:
        f, c = frame_and_codon(o, L, circular)
        if keep(o, f):
            rows.append((FRAME_ORDER[f], c, f, o))
    rows.sort(key=lambda r: r[:2])
    out = []
    for i, (_, _, f, o) in enumerate(rows):
        lab = sep.join([label, "orf%d" % (i + 1), "code1",
                        "%d-%d/%d(%+d)" % (o.start, o.end, L, f)])
        out.append((lab, o.aa, o.nt, f))
    return out


def random_uniform(rng, n):
    return "".join(rng.choice("ACGT") for _ in range(n))


TOKENS = ["ATG", "CAT", "TAA", "TAG", "TGA", "TTA", "CTA", "TCA", "GCC", "GGC", "A", "C", "G", "T"]


def random_tokens(rng, n, extra=()):
    """Dense in starts and stops on both strands."""
    s = ""
    toks = TOKENS + list(extra)
    while len(s) < n:
        s += rng.choice(toks)
    return s[:n]


def random_few_stops(rng, n):
    """Few A/T, so long and endless ORFs are common; a few starts are added."""
    s = [rng.choice("CCCCGGGGAT") for _ in range(n)]
    for _ in range(rng.randint(0, 3)):
        if n >= 3:
            i = rng.randrange(n - 2)
            s[i:i + 3] = rng.choice(("ATG", "CAT", "TAA", "TTA"))
    return "".join(s)


def random_stopfree(rng, n):
    """No T or A except in ATG/CAT, so no frame has a stop."""
    s = "".join(rng.choice("CG") for _ in range(n))
    if n >= 7 and rng.random() < 0.7:
        i = rng.randrange(2, n - 4)
        s = s[:i] + rng.choice(("ATG", "CAT")) + s[i + 3:]
    return s


def random_messy(rng, n):
    """Ambiguity codes, runs of N, mixed case and U."""
    s = random_tokens(rng, n, extra=["N", "NNN", "NNNNNN", "R", "Y", "K", "M", "S", "W", "B", "D", "H", "V", "X"])
    s = "".join(c.lower() if rng.random() < 0.3 else c for c in s)
    if rng.random() < 0.3:
        s = s.replace("T", "U").replace("t", "u")
    return s


def random_mix(rng, n):
    return rng.choice((random_uniform, random_tokens, random_tokens, random_few_stops,
                       random_stopfree, random_messy))(rng, n)
