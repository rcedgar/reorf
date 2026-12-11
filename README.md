# reorf

Fast, multithreaded open reading frame (ORF) finder for linear and circular nucleotide sequences.

## Why reorf?

EMBOSS `getorf` is a widely used ORF finder, and on linear sequences the two programs find the same complete ORFs: on 200 Mb of
random DNA they reported an identical set of more than one million ORFs running from a start (ATG) to a stop.
`reorf` is faster, about 2x on one thread and 20x on 16 threads in that test, and adds features that `getorf` does not
have:

- **Endless ORFs.** A circular sequence can have a reading frame with no stop codon, so that translation never ends.
  `reorf` reports such a frame once, with exactly one full cycle of codons, and tags it in the label. `getorf -circular`
  goes round the sequence three times and does not say that the ORF is endless. `reorf` can also select sequences with an
  endless ORF on one strand or on both (`-single_endless`, `-double_endless`).
- **Circular coordinates** that stay within the sequence. `getorf` reports positions past the end.
- **Filters:** the longest ORF per sequence or per strand, a single frame, and a maximum percentage of Ns.
- **Control of ORF ends** with `-orfstyle`: whether an ORF may start or end at the end of a sequence, start straight
  after a stop, or include the stop.
- **Several outputs in one run:** protein, nucleotide, and an alignment of every ORF to the input.
- **NCBI genetic codes 24 to 31 and 33,** which `getorf` (EMBOSS 6.6.0) does not offer.

`getorf` has some features that `reorf` does not have yet:

- Alternative start codons, such as TTG and CTG, optionally translated as M (`-table`, `-methionine`).
- A maximum ORF length (`-maxsize`).
- Output of the sequence around start and stop codons (`-flanking`).
- Input formats other than FASTA, such as GenBank.

If you need one of these, or anything else, please [open an issue](https://github.com/rcedgar/reorf/issues) and we will
add it.

<sub>Timing: 100 Mb as 1 kb sequences, AMD Threadripper 7980X, ORFs of at least 30 codons, protein output.
`getorf` 2.15 s; `reorf` 1.05 s with 1 thread, 0.29 s with 4, 0.10 s with 16.</sub>

## Install

Download the Linux x86-64 binary from the [latest release](https://github.com/rcedgar/reorf/releases/latest) and make it
executable with `chmod +x reorf`. It has no dependencies.

To build from source on Linux you need `make`, `g++` and Python 3:

```
git clone https://github.com/rcedgar/reorf
cd reorf
make            # creates bin/reorf
```

For Windows there is a Visual Studio solution, `src/reorf.sln`.

## Usage

```
# Proteins and nucleotides of all ORFs with at least 30 codons
reorf -getorfs contigs.fasta -output orfs.faa -ntout orfs.fna

# Circular sequences, at least 100 codons, longest ORF only
reorf -getorfs plasmids.fasta -circular -mincodons 100 -longest_orf -output orfs.faa

# Translate all six frames from end to end, stops shown as *
reorf -translate contigs.fasta -output frames.faa
```

Common `-getorfs` options:

| Option | Effect |
| --- | --- |
| `-output`, `-ntout`, `-alnout` | Protein FASTA, nucleotide FASTA, alignment. Set at least one, or nothing is written. |
| `-circular` | Sequences are circular. The default is linear. |
| `-mincodons N` | Minimum length in codons (default 30). |
| `-frame F` | One frame only: +1, +2, +3, -1, -2 or -3. |
| `-plus_only`, `-minus_only` | One strand only. |
| `-longest_orf`, `-longest_orf_per_strand` | Keep only the longest. |
| `-maxorfnpct P` | Discard an ORF if more than P% of its bases are N (default 25). |
| `-orfstyle N` | Where ORFs may start and end, see below. |
| `-code N` | NCBI genetic code (default 1). |
| `-threads N` | Number of threads (default one per core, at most 10). |

All options are described in [doc/usage.md](doc/usage.md).

## ORFs explained

### Codons, frames and strands

A protein is encoded by consecutive groups of three bases, called codons. Reading can begin at base 1, 2 or 3, which
gives three *reading frames*. A gene can be on either strand of the DNA, and the opposite strand is read in the other
direction, so there are six frames in total: +1, +2, +3 and -1, -2, -3.

In the standard genetic code, the codon ATG (the amino acid methionine, M) marks the usual start of a protein, and TAA,
TAG and TGA are *stop* codons that end it. In random DNA about 1 codon in 21 is a stop, so a long stretch without one
is a hint that the sequence may encode a protein. Such a stretch is an *open reading frame*.

### What reorf reports

By default, an ORF runs from the first M after a stop (or after the start of the sequence) up to the next stop. The stop
is not included. Later Ms inside an ORF do not start another one. For example, with `-mincodons 5` the sequence below
has one ORF, in frame +3, shown as `-alnout` writes it:

```
CCCCCATGGCCGCCGCCGCCTAACCCCCCC  toy
      M  A  A  A  A  *          toy orf1 code1 6-20/30(+3)
```

(This example also uses `-orfstyle 0`. Without it, frames that contain no stop at all are reported too.)

The label reads: sequence `toy`, its first ORF, genetic code 1, bases 6 to 20 of 30, frame +3. Positions always count
from the left end of the input sequence, so an ORF on the minus strand has its start after its end, as in
`40-11/45(-3)`.

### Incomplete ORFs and `-orfstyle`

A contig or read may contain only part of a gene, so an ORF can run off either end. `-orfstyle` is a sum of these
values, and says which ends are allowed in addition to M and stop:

| Value | Meaning |
| --- | --- |
| 1 | An ORF may start at the first codon of the frame. |
| 2 | An ORF may start straight after a stop, without an M. |
| 4 | A linear ORF may end at the last codon of the frame. |
| 8 | Include the stop, written as `*`. |

For example, `-orfstyle 5` (1+4) allows ORFs that are cut off at either end of the sequence, and `-orfstyle 7` gives
every stretch between stops. If the option is omitted, ORFs run from M to a stop, and a linear frame with no stop is
reported to the end of the sequence.

### Circular sequences and endless ORFs

Plasmids, many viral genomes and viroid-like RNAs are circular. With `-circular`, an ORF can cross the point where the
sequence was cut to write it as a line (the *origin*). Its positions wrap: `31-15/45(+1)` starts at base 31, passes base
45 and ends at base 15.

If a circular frame has no stop, a ribosome could in principle go round forever. This is an *endless* ORF. There are two
kinds, shown at the end of the label:

- `Ce`: the length is divisible by 3, so each pass reads the same codons.
- `Co`: the length is not divisible by 3, so each pass shifts to another frame, and it takes three passes to return to
  the first codon. All three frames on that strand are then one long frame, reported as +1 or -1.

An `m` is added if there is no M in the frame.

The exact rules for every case are in [doc/orf_spec.md](doc/orf_spec.md).

## Test suite

The tests answer two questions: are the ORFs right, and does speed increase with the number of threads? They need only
Python 3 and the build tools above, and are run from the `bash` directory:

```
cd bash
./test_orfs.bash                        # correctness, about 30 seconds
./test_orfs.bash --seed 7 --rounds 5    # more random sequences
./test_orfs.bash --only planted         # only tests with this text in their name
./test_threads.bash                     # speed with 1, 4 and 16 threads, a few minutes
```

Each script builds `bin/reorf` first. `test_orfs.bash` prints `ok` or `FAIL` for each test. For a failure it writes the
details to `tmp/`; where possible, the sequence is cut down to a small example.

An ORF finder is hard to test because a mistake in the program is easily repeated in the test. The suite therefore gets
its correct answers from several unrelated sources:

| Test names | Where the correct answer comes from |
| --- | --- |
| `regress_` | Small cases worked out by hand, including one for each bug fixed. |
| `planted_` | Random sequences made so that they have no ATG on either strand, with known ORFs then inserted. These are the only ORFs, so the complete output is known in advance. |
| `self_` | Facts that must hold for any input. For example, the protein must be the translation of the bases at the positions in the label, and reversing the strand of the input must swap the plus and minus ORFs. |
| `getorf_` | EMBOSS `getorf`. The test is skipped if it is not installed. |
| `oracle_` | `py/orf_oracle.py`, a slow and simple ORF finder written from `doc/orf_spec.md` independently of the C++ code. Over 1,800 combinations of options are compared, on sequences with Ns, ambiguous letters, lower case, RNA and lengths from 1 base. |

To check the tests themselves, 28 errors were introduced into the program on purpose, one at a time. The suite detected
27. A test was added for the last one.

If you change the ORF rules, update `doc/orf_spec.md` first. If the oracle and the program then disagree, use the
specification to decide which is wrong.

## Licence

GNU General Public License version 3, see [LICENCE](LICENCE).
