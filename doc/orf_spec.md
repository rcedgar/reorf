# ORF specification for `-getorfs` and `-translate`

This file defines the output exactly. The test oracle `py/orf_oracle.py` was written from this file alone.
If the program and this file disagree, one of them has a bug.

## 1. Input

- A record is a label (all text after `>`) and a sequence. Whitespace, gaps (`-`, `.`) and non-letters in the
  sequence are dropped. L is the number of letters left. Records with L = 0 produce no output.
- Lower case is equivalent to upper case. `U` is equivalent to `T`.

## 2. Strands, frames and codons

Base positions are 1..L on the plus strand.

- Complement: A-T, C-G, R-Y, K-M, B-V, D-H; S, W, N and X are their own complement; U becomes A, and A always
  becomes T. Case is kept.
- **Linear.** Frame +1, +2, +3 starts at base 1, 2, 3 and reads to the right. Frame -1, -2, -3 starts at base
  L, L-1, L-2 and reads the complement to the left. A frame contains only whole codons that fit in the sequence, so
  a short sequence can have frames with 0 codons. Those frames are valid but produce nothing.
- **Circular, L divisible by 3.** The same six frames, each with L/3 codons. A codon may cross the origin (base L is
  followed by base 1).
- **Circular, L not divisible by 3.** Only +1 and -1 are valid. Each has L codons: reading goes round the sequence
  three times before it returns to its first base. Frames +2, +3, -2, -3 produce nothing, even if asked for.

Codons are numbered from 0 in reading direction. C is the number of codons in the frame.

## 3. Translation

- Amino acids are upper case, from the NCBI table selected by `-code`. Stop is `*`.
- A codon marked `*` in the NCBI "Starts" line is always a stop, even if the table also gives an amino acid
  (codes 27, 28, 31).
- A codon with any letter other than A, C, G, T, U translates to `X`, even if it is unambiguous. `X` is not a stop
  and not M.
- A start is a codon that translates to `M`. Alternative initiation codons are not used.

## 4. ORFs in one frame

The option `-orfstyle S` is a sum of bits. If the option is omitted, the rules are those of S = 0, except in 4.2.

### 4.1 Frame with at least one stop

Every stop codon ends at most one ORF. The *segment* of a stop is the run of codons after the previous stop, up to
but not including this stop.
- Linear: the segment of the first stop begins at codon 0.
- Circular: the previous stop of the first stop is the last stop, so its segment is the codons after the last stop,
  followed by codons 0, 1, ... up to the first stop. With a single stop the segment is all the other codons.
  A segment never contains a stop and may be empty.

Allowed starts in a segment:
- any codon that is M;
- bit 1: codon 0 of the frame, if it is in the segment;
- bit 2: the first codon of the segment, if the segment follows a stop. (In a circular frame every segment does. In a
  linear frame the segment of the first stop does not.)

The ORF runs from the **earliest** allowed start (in segment order) to the end of the segment. No allowed start means
no ORF. With bit 8 the stop codon is added to the ORF as its last codon.

Empty segment: the ORF would have no codons. Without bit 8 there is no ORF. With bit 8, an ORF consisting of only the
stop codon exists if its position is an allowed start: by bit 2 if the segment follows a stop; by bit 1 if the stop is
codon 0 of the frame.

Linear, after the last stop: the remaining codons form an open tail. Without bit 4, or with `-orfstyle` omitted, it
gives no ORF. With bit 4, the ORF runs from the earliest allowed start (M, or the first codon of the tail with bit 2)
to the last codon of the frame. Nothing is reported if the tail is empty. Bit 8 adds nothing because there is no stop.
Bit 4 has no effect on circular sequences.

### 4.2 Frame with no stop (and at least one codon)

- Linear, `-orfstyle` omitted: one ORF from the first M, or from codon 0 if there is no M, to the last codon.
- Linear, `-orfstyle` given: no ORF without bit 4. With bit 4, one ORF to the last codon, from codon 0 if bit 1 is
  set, otherwise from the first M. No M and no bit 1 means no ORF. Bit 2 has no effect.
- Circular: one *endless* ORF of exactly C codons. It starts at codon 0 if bit 1 is set or the frame has no M,
  otherwise at the first M, and wraps round to the codon before its start.

An ORF is endless only in this last case.

### 4.3 Filters

- Length is the number of codons in the ORF, including the stop only with bit 8. An ORF with length < `-mincodons`
  (default 30, minimum 1) is dropped.
- N content is 100 * (number of `N` or `n` bases) / (3 * length), over the bases of the ORF's codons. (A base read more
  than once counts each time.) An ORF is dropped if this is strictly greater than `-maxorfnpct` (default 25).

## 5. ORFs in one sequence

1. Selected frames are all valid frames, or only `-frame F`; `-plus_only` removes minus frames and `-minus_only`
   removes plus frames. Both together leave nothing.
2. `-single_endless`, `-double_endless`: the sequence is circular. Count the strands with at least one valid frame that
   has no stop. This looks at all valid frames, not just selected ones, and ignores M, length and N content.
   `-single_endless` needs exactly one such strand, `-double_endless` needs both. Otherwise the sequence produces no
   output in any file. If it passes, only endless ORFs are kept in step 3.
3. Take the ORFs that pass the filters, in frame order +1, +2, +3, -1, -2, -3, and within a frame by increasing
   number of the first codon. Number them 1, 2, 3, ... This is `orfN`.
4. `-longest_orf`: keep only the longest. Ties go to the plus strand, then to the smallest `orfN`.
   `-longest_orf_per_strand`: keep the longest on each strand, ties to the smallest `orfN`, plus strand first.
   `orfN` does not change.

## 6. `-getorfs` output

Default topology is linear; `-circular` makes it circular.

### 6.1 Label

`<input label><sep>orfN<sep>codeC<sep>start-end/L(frame)[Ce|Co][m]`

- `sep` is `-sep`, default one space. `frame` always has a sign. C is the NCBI code number.
- `start` is the position of the first base of the first codon. `end` is the position of the last base of the last
  codon. Both are plus-strand positions in 1..L. In a linear sequence, or if the ORF does not cross the origin, a minus
  frame has `start > end` and a plus frame has `start < end`. An endless ORF ends at the base before its start.
- Endless ORFs add `Ce` if L is divisible by 3, else `Co`, and then `m` if the frame has no M.

### 6.2 `-output` and `-ntout`

FASTA with the same records, labels and order. `-output` has the amino acids. `-ntout` has the bases in reading
direction, in the input's case, with complement for minus frames (U stays U on plus frames). Lines have `-fasta_cols`
characters (default 80, 0 = one line).

### 6.3 `-alnout`

For each sequence, even if it has no ORFs: split positions 1..L into blocks of 100 (`-fasta_cols` if given, 0 = one
block). For each block write
- the input bases (plus strand, input case), two spaces, the input label;
- for each reported ORF, a row of the same width, two spaces, the ORF label. Each amino acid is at the position of the
  middle base of its codon, other positions are spaces. If the ORF ends at a stop, the stop is shown as `*` at its
  middle base, whether or not bit 8 is set;
- one empty line.

### 6.4 `-fevout`

At most one line per sequence: input label, tab, value.

Without a longest option. Take the selected frames that have at least one codon and no stop (linear or circular). Drop
those whose N content over all C codons is greater than `-maxorfnpct`. `-mincodons` is not used here. If any are left,
count those with M on each strand (p, m) and those without M on each strand (p0, m0). The value is `maxorf=endless`
followed by
- nothing if p+m = 0; `-single` if p+m = 1; `-double` if p+m = 2; `-multi/a/b` if p+m > 2, a = max(p,m), b = min(p,m);
- then `-startless/a/b` if p0+m0 > 0, a = max(p0,m0), b = min(p0,m0).

If none are left, the value is `maxorf=LEN/PCT`, where LEN is the length of the longest ORF in the selected frames
that passes the filters of 4.3 (endless or not, even with `-single_endless` or `-double_endless`). No ORF, no line.

With `-longest_orf`: `maxorf=LEN/PCT` for the reported ORF. With `-longest_orf_per_strand`: `maxorf_plus=LEN/PCT`, tab,
`maxorf_minus=LEN/PCT`, leaving out (with its tab) a strand that has no ORF. No ORF, no line.

PCT is 100*LEN/L with one decimal (C `%.1f`).

## 7. `-translate` output

FASTA to `-output`. For each selected valid frame with at least one codon, in frame order: label
`<input label> frame+N` or `<input label> frame-N`, and the amino acids of codons 0 to C-1, stops as `*`. Options:
`-frame`, `-circular`, `-single_endless`, `-double_endless` (as in 5.2; all selected frames are written, not only
endless ones), `-code`, `-fasta_cols`. Default topology is linear.
