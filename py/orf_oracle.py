"""Reference implementation ("oracle") of ORF finding, written only from orf_spec.md.

Slow, declarative and independent of the program it tests. Section numbers in
comments ("4.1") refer to orf_spec.md. Readings of unclear points are marked "SPEC?".

Internal conventions:
  * A minus frame is handled as a plus frame of the reverse-complemented string
    (the "oriented" string). Positions in it are 0-based, and are converted to
    1-based plus-strand positions only when an Orf is built.
  * An ORF is first of all an explicit list of codon numbers in reading order.
"""

from dataclasses import dataclass
from fractions import Fraction
from typing import List, Optional

# NCBI genetic codes: code -> (ncbieaa, sncbieaa), transcribed by script from gc.prt.
# Codon order is TCAG, first base slowest. Raw lines: the Starts '*' rule of
# section 3 is applied in codon_table(), not here.
CODES = {
    1: ("FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        "---M------**--*----M---------------M----------------------------"),
    2: ("FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSS**VVVVAAAADDEEGGGG",
        "----------**--------------------MMMM----------**---M------------"),
    3: ("FFLLSSSSYY**CCWWTTTTPPPPHHQQRRRRIIMMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        "----------**----------------------MM---------------M------------"),
    4: ("FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        "--MM------**-------M------------MMMM---------------M------------"),
    5: ("FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSSSSVVVVAAAADDEEGGGG",
        "---M------**--------------------MMMM---------------M------------"),
    6: ("FFLLSSSSYYQQCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        "--------------*--------------------M----------------------------"),
    9: ("FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNNKSSSSVVVVAAAADDEEGGGG",
        "----------**-----------------------M---------------M------------"),
    10: ("FFLLSSSSYY**CCCWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
         "----------**-----------------------M----------------------------"),
    11: ("FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
         "---M------**--*----M------------MMMM---------------M------------"),
    12: ("FFLLSSSSYY**CC*WLLLSPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
         "----------**--*----M---------------M----------------------------"),
    13: ("FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSSGGVVVVAAAADDEEGGGG",
         "---M------**----------------------MM---------------M------------"),
    14: ("FFLLSSSSYYY*CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNNKSSSSVVVVAAAADDEEGGGG",
         "-----------*-----------------------M----------------------------"),
    15: ("FFLLSSSSYY*QCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
         "----------*---*--------------------M----------------------------"),
    16: ("FFLLSSSSYY*LCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
         "----------*---*--------------------M----------------------------"),
    21: ("FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNNKSSSSVVVVAAAADDEEGGGG",
         "----------**-----------------------M---------------M------------"),
    22: ("FFLLSS*SYY*LCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
         "------*---*---*--------------------M----------------------------"),
    23: ("FF*LSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
         "--*-------**--*-----------------M--M---------------M------------"),
    24: ("FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSSKVVVVAAAADDEEGGGG",
         "---M------**-------M---------------M---------------M------------"),
    25: ("FFLLSSSSYY**CCGWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
         "---M------**-----------------------M---------------M------------"),
    26: ("FFLLSSSSYY**CC*WLLLAPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
         "----------**--*----M---------------M----------------------------"),
    27: ("FFLLSSSSYYQQCCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
         "--------------*--------------------M----------------------------"),
    28: ("FFLLSSSSYYQQCCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
         "----------**--*--------------------M----------------------------"),
    29: ("FFLLSSSSYYYYCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
         "--------------*--------------------M----------------------------"),
    30: ("FFLLSSSSYYEECC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
         "--------------*--------------------M----------------------------"),
    31: ("FFLLSSSSYYEECCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
         "----------**-----------------------M----------------------------"),
    32: ("FFLLSSSSYY*WCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
         "---M------*---*----M------------MMMM---------------M------------"),
    33: ("FFLLSSSSYYY*CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSSKVVVVAAAADDEEGGGG",
         "---M-------*-------M---------------M---------------M------------"),
}

FRAME_ORDER = (1, 2, 3, -1, -2, -3)

# -orfstyle bits
BIT_CODON0 = 1
BIT_AFTER_STOP = 2
BIT_OPEN_END = 4
BIT_ADD_STOP = 8

DEFAULT_FASTA_COLS = 80
DEFAULT_ALN_COLS = 100


# ---------------------------------------------------------------- 2. strands

_PAIRS = {"A": "T", "C": "G", "G": "C", "T": "A", "U": "A",
          "R": "Y", "Y": "R", "K": "M", "M": "K",
          "B": "V", "V": "B", "D": "H", "H": "D",
          "S": "S", "W": "W", "N": "N", "X": "X"}
# SPEC? Section 2 gives no complement for the letters E F I J L O P Q Z, although
# section 1 keeps all letters. Reading: they are left unchanged.
_COMPLEMENT = str.maketrans({**_PAIRS, **{a.lower(): b.lower() for a, b in _PAIRS.items()}})


def revcomp(seq):
    return seq.translate(_COMPLEMENT)[::-1]


def frame_is_valid(frame, L, circular):
    """Section 2. A valid frame may still have 0 codons (short linear sequence)."""
    return not circular or L % 3 == 0 or abs(frame) == 1


def codon_indexes(frame, L, circular):
    """Codons of a valid frame as triples of 0-based positions in the oriented string."""
    offset = abs(frame) - 1
    if circular:
        C = L // 3 if L % 3 == 0 else L
        return [tuple((offset + 3 * k + j) % L for j in range(3)) for k in range(C)]
    C = max(0, (L - offset) // 3)
    return [tuple(offset + 3 * k + j for j in range(3)) for k in range(C)]


# ------------------------------------------------------------ 3. translation

def codon_table(code):
    """dict: 64 upper-case TCAG codons -> amino acid, or '*' for a stop."""
    aas, starts = CODES[code]
    codons = [a + b + c for a in "TCAG" for b in "TCAG" for c in "TCAG"]
    return {codon: "*" if start == "*" else aa
            for codon, aa, start in zip(codons, aas, starts)}


def translate_codons(codons, code=1):
    """Translate a list of 3-letter strings. Any letter other than ACGTU gives X."""
    table = codon_table(code)
    return "".join(table.get(c.upper().replace("U", "T"), "X") for c in codons)


# ------------------------------------------------------------------- frames

class Frame:
    """One valid reading frame of one sequence."""

    def __init__(self, seq, frame, circular, code):
        self.frame = frame
        self.L = len(seq)
        self.circular = circular
        oriented = seq if frame > 0 else revcomp(seq)
        self.indexes = codon_indexes(frame, self.L, circular)
        self.codons = ["".join(oriented[i] for i in triple) for triple in self.indexes]
        self.C = len(self.codons)
        self.aa = translate_codons(self.codons, code)
        self.stops = [k for k in range(self.C) if self.aa[k] == "*"]
        self.ms = {k for k in range(self.C) if self.aa[k] == "M"}

    @property
    def stopless(self):
        return self.C > 0 and not self.stops

    def position(self, codon, j):
        """1-based plus-strand position of base j (0, 1, 2) of a codon."""
        i = self.indexes[codon][j]
        return i + 1 if self.frame > 0 else self.L - i


def valid_frames(seq, circular, code):
    return [Frame(seq, f, circular, code)
            for f in FRAME_ORDER if frame_is_valid(f, len(seq), circular)]


def n_content(bases):
    """Exact percentage of N over the bases of whole codons (a non-empty string)."""
    return Fraction(100 * bases.upper().count("N"), len(bases))


# ---------------------------------------------------- 4. ORFs in one frame

@dataclass
class Orf:
    index: int               # orfN
    frame: int               # signed
    first_codon: int         # 0-based codon number in the frame
    length: int              # codons, including the stop only with bit 8
    start: int               # 1-based plus-strand position of the first base
    end: int                 # 1-based plus-strand position of the last base
    aa: str
    nt: str
    endless: bool
    has_met: bool            # the FRAME (not just the ORF) has an M
    ends_at_stop: bool       # terminated by a stop, whether or not bit 8 added it
    stop_mid: Optional[int]  # middle base of the terminating stop, or None
    aa_mids: List[int]       # middle base of each codon of the ORF


def _make_orf(fr, members, stop=None, endless=False):
    return Orf(index=0,
               frame=fr.frame,
               first_codon=members[0],
               length=len(members),
               start=fr.position(members[0], 0),
               end=fr.position(members[-1], 2),
               aa="".join(fr.aa[k] for k in members),
               nt="".join(fr.codons[k] for k in members),
               endless=endless,
               has_met=bool(fr.ms),
               ends_at_stop=stop is not None,
               stop_mid=None if stop is None else fr.position(stop, 1),
               aa_mids=[fr.position(k, 1) for k in members])


def segments(fr):
    """Section 4.1: list of (stop, segment, follows_stop), segment = list of codon numbers."""
    if fr.circular:
        # fr.stops[i - 1] is cyclic: the previous stop of the first is the last, and
        # the previous stop of a single stop is itself.
        return [(stop,
                 [(fr.stops[i - 1] + 1 + d) % fr.C
                  for d in range((stop - fr.stops[i - 1] - 1) % fr.C)],
                 True)
                for i, stop in enumerate(fr.stops)]
    return [(stop, list(range(previous + 1, stop)), previous >= 0)
            for previous, stop in zip([-1] + fr.stops, fr.stops)]


def from_earliest_start(fr, segment, follows_stop, style):
    """The segment from its earliest allowed start on; [] if there is none."""
    allowed = {p for p, k in enumerate(segment) if k in fr.ms}
    if style & BIT_CODON0:
        allowed |= {p for p, k in enumerate(segment) if k == 0}
    if style & BIT_AFTER_STOP and follows_stop and segment:
        allowed |= {0}
    return segment[min(allowed):] if allowed else []


def _orfs_with_stops(fr, style):
    """Section 4.1."""
    orfs = []
    for stop, segment, follows_stop in segments(fr):
        body = from_earliest_start(fr, segment, follows_stop, style)
        stop_only = not segment and ((style & BIT_AFTER_STOP and follows_stop)
                                     or (style & BIT_CODON0 and stop == 0))
        if style & BIT_ADD_STOP and (body or stop_only):
            orfs.append(_make_orf(fr, body + [stop], stop=stop))
        elif body:
            orfs.append(_make_orf(fr, body, stop=stop))
    if not fr.circular and style & BIT_OPEN_END:
        tail = from_earliest_start(fr, list(range(fr.stops[-1] + 1, fr.C)), True, style)
        if tail:
            orfs.append(_make_orf(fr, tail))
    return orfs


def _orfs_without_stop(fr, orfstyle):
    """Section 4.2. Here orfstyle None (omitted) differs from 0."""
    style = orfstyle or 0
    first_m = min(fr.ms, default=None)
    if fr.circular:
        start = 0 if style & BIT_CODON0 or first_m is None else first_m
        return [_make_orf(fr, [(start + d) % fr.C for d in range(fr.C)], endless=True)]
    if orfstyle is None:
        start = 0 if first_m is None else first_m
    elif not style & BIT_OPEN_END:
        start = None
    else:
        start = 0 if style & BIT_CODON0 else first_m
    return [] if start is None else [_make_orf(fr, list(range(start, fr.C)))]


def frame_orfs(fr, orfstyle):
    """All ORFs of a frame before filtering, by increasing first codon."""
    if fr.C == 0:
        return []
    orfs = _orfs_with_stops(fr, orfstyle or 0) if fr.stops else _orfs_without_stop(fr, orfstyle)
    return sorted(orfs, key=lambda orf: orf.first_codon)


# ------------------------------------------------- 5. ORFs in one sequence

def _exact(x):
    # SPEC? The spec does not say how -maxorfnpct is represented. Reading: the decimal
    # number as written, compared exactly (a float stands for its shortest decimal).
    return Fraction(str(x))


def _endless_test_passes(frames, single_endless, double_endless):
    """Section 5.2. frames = all valid frames, whatever was selected."""
    strands = {fr.frame > 0 for fr in frames if fr.stopless}
    # SPEC? Both options together are not covered. Reading: both conditions must hold,
    # which is impossible, so there is no output.
    return ((not single_endless or len(strands) == 1)
            and (not double_endless or len(strands) == 2))


def _select(frames, frame, plus_only=False, minus_only=False):
    """Section 5.1."""
    return [fr for fr in frames
            if (frame is None or fr.frame == frame)
            and not (plus_only and fr.frame < 0)
            and not (minus_only and fr.frame > 0)]


def _check(seq, code, frame):
    if not (seq.isascii() and (seq.isalpha() or seq == "")):
        raise ValueError("sequence must already be cleaned to letters")
    if code not in CODES:
        raise ValueError(f"unknown genetic code {code!r}")
    if frame is not None and frame not in FRAME_ORDER:
        raise ValueError(f"bad frame {frame!r}")


@dataclass
class _Analysis:
    selected: list   # selected Frames
    passing: list    # ORFs of the selected frames that pass 4.3, endless or not
    reported: list   # the numbered ORFs that are output


def _analyze(seq, *, circular=False, code=1, orfstyle=None, mincodons=30, maxorfnpct=25.0,
             frame=None, plus_only=False, minus_only=False,
             single_endless=False, double_endless=False, longest=None):
    """Sections 4 and 5. None if the sequence produces no output in any file."""
    _check(seq, code, frame)
    if orfstyle is not None and orfstyle not in range(16):
        raise ValueError(f"bad orfstyle {orfstyle!r}")
    if longest not in (None, "orf", "strand"):
        raise ValueError(f"bad longest {longest!r}")
    if not seq:
        return None
    endless_only = single_endless or double_endless
    frames = valid_frames(seq, circular or endless_only, code)
    if not _endless_test_passes(frames, single_endless, double_endless):
        return None
    selected = _select(frames, frame, plus_only, minus_only)

    maxpct = _exact(maxorfnpct)
    passing = [orf for fr in selected for orf in frame_orfs(fr, orfstyle)
               if orf.length >= mincodons and n_content(orf.nt) <= maxpct]

    reported = [orf for orf in passing if orf.endless or not endless_only]
    for number, orf in enumerate(reported, 1):
        orf.index = number
    if longest == "orf":
        reported = _longest(reported)
    elif longest == "strand":
        reported = (_longest([orf for orf in reported if orf.frame > 0])
                    + _longest([orf for orf in reported if orf.frame < 0]))
    return _Analysis(selected, passing, reported)


def _longest(orfs):
    """[] or [the longest], ties to plus strand and then to the smallest orfN."""
    return sorted(orfs, key=lambda orf: (-orf.length, orf.frame < 0, orf.index))[:1]


def find_orfs(seq, *, circular=False, code=1, orfstyle=None, mincodons=30, maxorfnpct=25.0,
              frame=None, plus_only=False, minus_only=False,
              single_endless=False, double_endless=False, longest=None):
    """The reported ORFs of one sequence, in output order."""
    analysis = _analyze(seq, circular=circular, code=code, orfstyle=orfstyle,
                        mincodons=mincodons, maxorfnpct=maxorfnpct, frame=frame,
                        plus_only=plus_only, minus_only=minus_only,
                        single_endless=single_endless, double_endless=double_endless,
                        longest=longest)
    return analysis.reported if analysis else []


# ------------------------------------------------------ 6. -getorfs output

def orf_label(label, orf, L, code=1, sep=" "):
    """Section 6.1."""
    tag = ""
    if orf.endless:
        tag = ("Ce" if L % 3 == 0 else "Co") + ("" if orf.has_met else "m")
    return (f"{label}{sep}orf{orf.index}{sep}code{code}{sep}"
            f"{orf.start}-{orf.end}/{L}({orf.frame:+d}){tag}")


def _chunks(length, cols):
    """(begin, end) pairs covering range(length); cols = 0 means one chunk."""
    cols = cols or length
    return [(i, min(i + cols, length)) for i in range(0, length, cols)]


def fasta(label, letters, fasta_cols=None):
    cols = DEFAULT_FASTA_COLS if fasta_cols is None else fasta_cols
    return f">{label}\n" + "".join(letters[i:j] + "\n" for i, j in _chunks(len(letters), cols))


def alignment(label, seq, orfs, code=1, sep=" ", fasta_cols=None):
    """Section 6.3."""
    cols = DEFAULT_ALN_COLS if fasta_cols is None else fasta_cols
    rows = []
    for orf in orfs:
        letter_at = dict(zip(orf.aa_mids, orf.aa))
        if orf.ends_at_stop:
            letter_at[orf.stop_mid] = "*"
        rows.append(("".join(letter_at.get(pos, " ") for pos in range(1, len(seq) + 1)),
                     orf_label(label, orf, len(seq), code, sep)))
    # SPEC? "for each reported ORF, a row": reading: in every block, also in blocks where
    # the row is blank. "Same width": the width of this block, so a short last block has
    # short rows; rows are padded with spaces up to that width.
    return "".join("".join(f"{row[i:j]}  {name}\n" for row, name in [(seq, label)] + rows) + "\n"
                   for i, j in _chunks(len(seq), cols))


def _len_pct(orf, L):
    # SPEC? "C %.1f" does not fix the result at ties such as 0.15, which depend on the
    # binary value. Reading: the double nearest to the exact 100*LEN/L.
    return "%d/%.1f" % (orf.length, 100 * orf.length / L)


def fev_value(analysis, L, maxorfnpct=25.0, longest=None):
    """Section 6.4: the value, or None for no line."""
    if longest == "orf":
        return f"maxorf={_len_pct(analysis.reported[0], L)}" if analysis.reported else None
    if longest == "strand":
        return "\t".join(f"maxorf_{'plus' if orf.frame > 0 else 'minus'}={_len_pct(orf, L)}"
                         for orf in analysis.reported) or None

    endless = [fr for fr in analysis.selected
               if fr.stopless and n_content("".join(fr.codons)) <= _exact(maxorfnpct)]
    if endless:
        with_m = [sum(1 for fr in endless if fr.ms and (fr.frame > 0) == plus)
                  for plus in (True, False)]
        without_m = [sum(1 for fr in endless if not fr.ms and (fr.frame > 0) == plus)
                     for plus in (True, False)]
        value = "maxorf=endless"
        if sum(with_m) == 1:
            value += "-single"
        elif sum(with_m) == 2:
            value += "-double"
        elif sum(with_m) > 2:
            value += f"-multi/{max(with_m)}/{min(with_m)}"
        if sum(without_m) > 0:
            value += f"-startless/{max(without_m)}/{min(without_m)}"
        return value
    if analysis.passing:
        return f"maxorf={_len_pct(max(analysis.passing, key=lambda orf: orf.length), L)}"
    return None


def getorfs_output(records, *, sep=" ", fasta_cols=None, **options):
    """Exact text of the four -getorfs files. options are those of find_orfs."""
    out = {"output": "", "ntout": "", "fevout": "", "alnout": ""}
    code = options.get("code", 1)
    for label, seq in records:
        analysis = _analyze(seq, **options)
        if analysis is None:
            continue
        for orf in analysis.reported:
            name = orf_label(label, orf, len(seq), code, sep)
            out["output"] += fasta(name, orf.aa, fasta_cols)
            out["ntout"] += fasta(name, orf.nt, fasta_cols)
        # SPEC? A sequence whose selected frames are all invalid or removed (e.g. circular
        # L=100 with -frame 2) still gets its bases: "even if it has no ORFs".
        out["alnout"] += alignment(label, seq, analysis.reported, code, sep, fasta_cols)
        value = fev_value(analysis, len(seq), options.get("maxorfnpct", 25.0),
                          options.get("longest"))
        if value is not None:
            out["fevout"] += f"{label}\t{value}\n"
    return out


# ---------------------------------------------------- 7. -translate output

def translate_output(records, *, circular=False, code=1, frame=None,
                     single_endless=False, double_endless=False, fasta_cols=None):
    """Exact text of the -translate FASTA file."""
    out = ""
    for label, seq in records:
        _check(seq, code, frame)
        if not seq:
            continue
        frames = valid_frames(seq, circular or single_endless or double_endless, code)
        if not _endless_test_passes(frames, single_endless, double_endless):
            continue
        for fr in _select(frames, frame):
            if fr.C > 0:
                out += fasta(f"{label} frame{fr.frame:+d}", fr.aa, fasta_cols)
    return out
