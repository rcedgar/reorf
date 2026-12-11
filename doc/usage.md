# reorf command line

```
reorf -command value [options]
reorf -version
```

The program name is `reorf`. After a default build the binary is `bin/reorf`.

One command is required. A second command is an error. `-version` and `--version` print the version and exit; they take no value.

## Syntax

Options are `-name` or `--name`. A command or option that takes a value uses the next argument. Flags take no value and default to off.

```
reorf -getorfs reads.fasta -output orfs.faa -ntout orfs.fna -mincodons 20
reorf -getorfs_serratus reads.fasta -fevout orfs.tsv -linear
reorf -frame -1
```

`-frame -1` is valid: the token after `-frame` is the value, including a leading minus.

`file: args.txt` inserts extra arguments from a text file. `#` starts a comment and the rest of that line is ignored. Words are split on whitespace.

An unknown option is an error. An option the selected command does not read produces the warning `Option -name not used`.

An output filename that is omitted is not created. Output is not written to the terminal when the filename is left unset, and `-` is treated as a filename.

## Global options

| Option | Default | Effect |
| --- | --- | --- |
| `-log` file | none | Log file. Commands that report through the log write their result only here. |
| `-quiet` | off | Omit the program banner and terminal progress. |
| `-code` N | 1 | NCBI translation table. Unknown numbers are an error. |
| `-fasta_cols` N | 80 | FASTA line length. `0` writes each sequence on one line. |
| `-trunclabels` | off | Keep the full FASTA label. When set, the label ends at the first whitespace. |
| `-keepgaps` | off | Drop `-` and `.` while reading sequences. When set, those characters are kept. |
| `-randseed` N | time × process id | Integer seed for the random number generator. |

Non-letter bytes other than gaps are skipped while reading FASTA. An empty sequence is skipped with a warning.

`-code` selects one of these NCBI tables:

| N | Name |
| --- | --- |
| 1 | Standard Code |
| 2 | Vertebrate Mitochondrial Code |
| 3 | Yeast Mitochondrial Code |
| 4 | Mold, Protozoan, and Coelenterate Mitochondrial Code and the Mycoplasma/Spiroplasma Code |
| 5 | Invertebrate Mitochondrial Code |
| 6 | Ciliate, Dasycladacean and Hexamita Nuclear Code |
| 9 | Echinoderm and Flatworm Mitochondrial Code |
| 10 | Euplotid Nuclear Code |
| 11 | Bacterial, Archaeal and Plant Plastid Code |
| 12 | Alternative Yeast Nuclear Code |
| 13 | Ascidian Mitochondrial Code |
| 14 | Alternative Flatworm Mitochondrial Code |
| 16 | Chlorophycean Mitochondrial Code |
| 21 | Trematode Mitochondrial Code |
| 22 | Scenedesmus obliquus Mitochondrial Code |
| 23 | Thraustochytrium Mitochondrial Code |
| 24 | Rhabdopleuridae Mitochondrial Code |
| 25 | Candidate Division SR1 and Gracilibacteria Code |
| 26 | Pachysolen tannophilus Nuclear Code |
| 27 | Karyorelict Nuclear Code |
| 28 | Condylostoma Nuclear Code |
| 29 | Mesodinium Nuclear Code |
| 30 | Peritrich Nuclear Code |
| 31 | Blastocrithidia Nuclear Code |
| 33 | Cephalodiscidae Mitochondrial UAA-Tyr Code |

## Commands

| Command | Value | Result |
| --- | --- | --- |
| `-getorfs` | nucleotide FASTA | ORFs, linear by default |
| `-getorfs_serratus` | nucleotide FASTA | ORFs, circular by default |
| `-translate` | nucleotide FASTA | full-frame amino-acid translations |
| `-rotate_motif` | nucleotide FASTA | sequences rotated to a motif |
| `-compos` | nucleotide FASTA | base counts |
| `-freq3` | pair TSV | codon-position differences |
| `-freq3afa` | aligned FASTA | codon-position differences |
| `-endless_prob` | ignored | endless-ORF probabilities in `-log` |
| `-evolve_neutral` | nucleotide FASTA | stop probability after neutral mutation, in `-log` |
| `-phasim` | output file | simulated stop frequencies |
| `-wobblesim` | output file | simulated 5-mer counts |
| `-wobblemers` | nucleotide FASTA | 5-mer counts from double-endless ORFs |
| `-mutable` | output file | one-difference codon pairs |
| `-bicodons` | ignored | overlapping-codon mutations in `-log` |
| `-translatede` | nucleotide FASTA | double-endless translations in `-log` |
| `-bipal` | aligned FASTA | codon alignment of the first two sequences, in `-log` |
| `-log_tables` | ignored | every genetic code table, in `-log` |
| `-dsdn` | filename | exits; the command is not implemented |
| `-version` | none | version string, then exit |

### `-getorfs` and `-getorfs_serratus`

Both commands find ORFs and write the same files. The default topology differs so existing command lines keep their results.

| Option | `-getorfs` | `-getorfs_serratus` |
| --- | --- | --- |
| topology | linear | circular |

| Option | Default | Effect |
| --- | --- | --- |
| `-output` file | none | Amino-acid ORF FASTA. The terminal stop is omitted unless `-orfstyle` includes 8. |
| `-ntout` file | none | Nucleotide ORF FASTA, same records and labels as `-output`. |
| `-fevout` file | none | Serratus TSV: input label, tab, `maxorf=...`. |
| `-alnout` file | none | Forward nucleotide row, then one row per reported ORF. |
| `-frame` F | all of `+1 +2 +3 -1 -2 -3` | Report this frame only. |
| `-plus_only` | off | Ignore minus frames. |
| `-minus_only` | off | Ignore plus frames. |
| `-longest_orf` | off | Report only the longest ORF in every output file. |
| `-longest_orf_per_strand` | off | Report the longest plus-strand ORF and the longest minus-strand ORF in every output file. |
| `-mincodons` N | 30 | Minimum ORF length in codons. |
| `-maxorfnpct` P | 25 | Discard an ORF if more than P% of its nucleotides are N. |
| `-orfstyle` N | off | Sum of bits, see below. Leaving it out is not the same as 5 or any other value. |
| `-sep` text | one space | Separator between label fields. |
| `-circular` | off | Force circular topology. |
| `-linear` | off | Force linear topology. |
| `-single_endless` | off | Keep sequences with an endless ORF on exactly one strand. Write only endless ORFs. Forces circular. |
| `-double_endless` | off | Keep sequences with an endless ORF on both strands. Write only endless ORFs. Forces circular. |
| `-code` N | 1 | NCBI genetic code. |
| `-fasta_cols` N | see below | FASTA line length, and alignment block width when set. |
| `-threads` N | one per core, at most 10 | Worker threads. Output is the same for any thread count. |

`-circular` together with `-linear` is an error. `-linear` together with `-single_endless` or `-double_endless` is an error. `-single_endless` and `-double_endless` together is an error. `-longest_orf` and `-longest_orf_per_strand` together is an error. `-plus_only` and `-minus_only` together leave no frame selected. Endless-sequence filtering inspects every valid frame; ORF records are then taken from the selected frames.

### How an ORF is defined

A start is any codon translated as M. The NCBI initiation marks are not used. A codon translated as another amino acid stays that amino acid, including TTG and CTG under the standard code. Every M is a start, including an internal methionine. A later M inside an ORF does not open another ORF.

The starting M is included. The stop codon is excluded. FASTA omits the stop, and `-alnout` shows it as `*`. `-mincodons` is the amino-acid length from the starting M up to the stop (default 30). A shorter ORF is dropped.

A frame with one or more stops:

- An ORF runs from the first M after the previous stop to the next stop. The first ORF in the frame runs from the first M to the following stop. M codons in between stay inside that ORF.
- A stop with no M since the previous stop produces no ORF.
- On a linear sequence, the tail after the last stop produces no ORF, whether or not that tail contains M.
- On a circular sequence, one more ORF can cross the sequence ends when an M occurs after the last stop. That ORF starts at the first such M and runs up to the first stop. The ORF from the first M to the first stop is then not reported, because it is the end part of the crossing ORF.

A frame with no stop:

- Linear: one ORF from the first M through the end of the frame. With no M, it starts at the first codon of the frame. It is not marked endless.
- Circular: one endless ORF of the whole frame. With an M, the reported sequence starts at the first M and wraps, so the codons before that M are at the end. With no M, it starts at the first codon and the label gains `m`.

`-circular` and `-linear` select these rules. `-getorfs` defaults to linear. `-getorfs_serratus` defaults to circular. `-frame`, `-plus_only`, and `-minus_only` select frames and leave the rules unchanged. `-longest_orf` and `-longest_orf_per_strand` run after this selection.

`-single_endless` and `-double_endless` keep a sequence when one strand, or both strands, has a stop-free frame, then write only endless ORFs. A stop-free frame qualifies with or without an M. In `-fevout`, `startless` is a stop-free frame with no M. `single`, `double`, and `multi` count stop-free frames that contain an M.

`-translate` does not use these rules. It writes every codon in the selected frames, with `*` for stop and `M` for methionine.

`-longest_orf` keeps the ORF with the greater codon length. Equal length prefers the plus strand. The same strand keeps the earlier ORF (`+1`, `+2`, `+3`, `-1`, `-2`, `-3`, then the order found in the frame). `orfN` stays the index from the full list.

`-longest_orf_per_strand` keeps the longest ORF on each strand, so at most two per sequence. The plus-strand ORF is written first. A strand with no qualifying ORF contributes nothing. Equal length on one strand keeps the earlier ORF, in the same order as `-longest_orf`. `orfN` stays the index from the full list.

`-fasta_cols` defaults to 80 for FASTA records. Alignment rows are split into blocks of 100 nucleotides. Setting `-fasta_cols` changes both widths, and `0` writes one FASTA line and one alignment block.

Alignment rows place the one-letter amino acid on the middle base of its codon (`*` is stop). The terminal stop is shown in the alignment. Two spaces and a label follow each row: the input FASTA label on the nucleotide row, the ORF label on an ORF row. A blank line separates blocks.

`-fevout` without `-longest_orf` classifies stop-free frames as `maxorf=endless-single`, `maxorf=endless-double`, `maxorf=endless-multi/...`, or with a `-startless/...` suffix. `maxorf=LEN/PCT` is written when no selected frame is endless. `LEN` is the single longest ORF across those frames. `PCT` is `100 * amino-acid length / nucleotide length`. With `-longest_orf` the line is always `maxorf=LEN/PCT` for the one selected ORF, including when a frame is endless. With `-longest_orf_per_strand` the line is `maxorf_plus=LEN/PCT`, tab, `maxorf_minus=LEN/PCT`, and a strand with no ORF is left out. A sequence with nothing to report produces no line.

ORF label:

```
<input><sep>orfN<sep>codeC<sep>start-end/len(+frame)[Ce|Co][m]
```

`start` and `end` are 1-based nucleotide coordinates. `len` is the input nucleotide length. `C` is the NCBI code number. `Ce` is a circular endless ORF whose nucleotide length is divisible by 3. `Co` is a circular endless ORF whose nucleotide length is not divisible by 3. `m` is an endless ORF with no M codon. Start, stop, and wrap rules are in "How an ORF is defined" above.

`start` is the first base of the first codon and `end` is the last base of the last codon, both as plus-strand positions in 1..len. On a minus frame `start` > `end`, for example `40-11/45(-3)`. On a circular sequence an ORF that crosses the origin wraps, for example `31-15/45(+1)`. An endless ORF ends at the base before its start.

#### `-orfstyle`

| Bit | Effect |
| --- | --- |
| 1 | An ORF may start at the first codon of the frame. |
| 2 | An ORF may start on the codon after a stop. |
| 4 | A linear ORF may end on the last codon of the frame. |
| 8 | The terminal stop is part of the ORF. It is written as `*` and counts toward `-mincodons` and `-maxorfnpct`. |

USEARCH's usual value is 5 (1+4). An ORF can always start at M, and it starts at the earliest allowed codon. The value must be in the range 0 to 15. A circular frame with no stop is one endless ORF for any value; bit 1 starts it at the first codon. A linear frame with no stop is reported only if bit 4 is set and a start is allowed.

Exact rules for every case are in [orf_spec.md](orf_spec.md).

### `-translate`

```
reorf -translate reads.fasta -output aa.fasta
```

Writes one amino-acid record per selected frame. The label is the input label, a space, and `frame+N` or `frame-N`.

| Option | Default | Effect |
| --- | --- | --- |
| `-output` file | none | Amino-acid FASTA. |
| `-frame` F | all six frames | Translate this frame only. |
| `-circular` | off | Translate as circular. The default is linear. |
| `-single_endless` | off | Keep sequences with an endless ORF on exactly one strand. Forces circular. |
| `-double_endless` | off | Keep sequences with an endless ORF on both strands. Forces circular. |
| `-code` N | 1 | NCBI genetic code. |
| `-fasta_cols` N | 80 | FASTA line length. `0` writes one line. |
| `-threads` N | one per core, at most 10 | Worker threads. Output is the same for any thread count. |

`-single_endless` and `-double_endless` together is an error. `-linear`, `-plus_only`, `-minus_only`, `-mincodons` and `-ntout` are not used by this command and give a warning.

A codon with a letter other than A, C, G, T or U is translated as `X`, even if it is unambiguous such as GGN. In codes 27, 28 and 31 some codons can be a stop or an amino acid; they are always translated as `*`.

### `-rotate_motif`

```
reorf -rotate_motif reads.fasta -motif MVSLI -aaout rot.faa -ntout rot.fna -tsvout rot.tsv
```

Sequences are treated as circular. Each selected frame is translated, and the sequence is rotated so the best amino-acid motif match starts at the first residue. Ties keep the first frame in `+1 +2 +3 -1 -2 -3` order, then the earlier position in that frame.

| Option | Default | Effect |
| --- | --- | --- |
| `-motif` text | empty | Amino-acid motif. Matching wraps around the translation. |
| `-aaout` file | none | Rotated amino-acid FASTA. |
| `-ntout` file | none | Rotated nucleotide FASTA. |
| `-tsvout` file | none | `label`, frame, amino-acid position, tab-separated. |
| `-frame` F | all six frames | Frames to search. |
| `-code` N | 1 | NCBI genetic code. |
| `-fasta_cols` N | 80 | FASTA line length. |

Output labels are the input label plus ` rotated`.

### `-compos`

```
reorf -compos reads.fasta -output counts.tsv
```

`-output` is required. Each row is the first word of the label, length, `A`, `C`, `G`, `T`. Counting is case-insensitive. Other letters are ignored.

### `-freq3`

```
reorf -freq3 pairs.tsv
```

Reads a tab-separated file. Lines whose first field is `A` must have five fields: `A`, query, target, query nucleotide row, target nucleotide row. The two rows have the same length, and that length is a multiple of 3. A codon that translates to a stop is an error. Codons whose amino acid is a gap are skipped.

| Option | Default | Effect |
| --- | --- | --- |
| `-nogaps` | off | Skip a pair when either nucleotide row contains `-`. |
| `-code` N | 1 | NCBI genetic code. |

The summary is the count and fraction of nucleotide differences at codon positions 0, 1, and 2, then `Jiggle`, printed on the terminal and copied to `-log`. `-quiet` hides the terminal copy.

### `-freq3afa`

```
reorf -freq3afa aligned.fasta
```

Same summary as `-freq3`, over every unordered pair of rows in an aligned FASTA. A codon is skipped when either amino acid is `X`, `*`, or a gap. It is also skipped when the next codon is `X`, `*`, or a gap. `-code` defaults to 1.

### `-endless_prob`

```
reorf -endless_prob . -log endless.tsv -iters 1000
```

The command value is required and ignored. Results are written to `-log`.

| Option | Default | Effect |
| --- | --- | --- |
| `-iters` N | 1000 | Random sequences per length. |
| `-randseed` N | time × process id | Random seed. |

For codes 1 and 2, the table reports the fraction of circular random sequences with an endless ORF on at least one strand, on both strands, and the conditional fraction. Lengths are multiples of 3. The scan starts at 150 and steps by 50 through 500, by 100 through 1000, and by 250 through 1750.

### `-evolve_neutral`

```
reorf -evolve_neutral orfs.fna -log stops.txt -iters 10000
```

Each input sequence must be an endless ORF on the plus strand in frame `+1`. Sequences are treated as circular. At each identity below, random substitutions are applied and the fraction of mutants that gain a stop is written to `-log`.

| Option | Default | Effect |
| --- | --- | --- |
| `-iters` N | 10000 | Mutants per sequence per identity. |
| `-double_endless` | off | A mutant counts as stopped unless both strands remain endless. When off, only frame `+1` is tested. |
| `-code` N | 1 | NCBI genetic code. |
| `-randseed` N | time × process id | Random seed. |

Identities are fixed at 99%, 98%, 95%, 90%, 80%, and 70%.

### `-phasim`

```
reorf -phasim stops.txt
```

The command value is the output filename. Each iteration builds a random circular endless ORF and counts stops on the three minus frames. The run is fixed at 10000 iterations and a codon count drawn uniformly from 150 through 499. `-code` defaults to 1. `-randseed` defaults to time × process id.

### `-wobblesim`

```
reorf -wobblesim kmers.tsv
```

The command value is the output filename. Each iteration builds a random circular endless ORF of 75 through 149 codons. Sequences that are also endless on the minus strand and whose plus/minus phase is 3 contribute 5-mer counts. The run is fixed at 10000000 iterations. `-code` defaults to 1. `-randseed` defaults to time × process id.

The output is one row per 5-mer, including zero counts: `kmer`, count, frequency, tab-separated.

### `-wobblemers`

```
reorf -wobblemers reads.fasta -output kmers.tsv
```

Counts 5-mers from input sequences that are endless on both strands with plus/minus phase 3. Sequences are read as circular. Any other sequence is an error. `-output` has the same columns as `-wobblesim`. `-code` defaults to 1.

### `-mutable`

```
reorf -mutable pairs.tsv
```

The command value is the output filename. Every codon is paired with each one-base variant. Columns are codon, variant, amino acid, variant amino acid, and `SYN` or `NON`. Identical bases are written in lower case. `-code` defaults to 1.

### `-bicodons`

```
reorf -bicodons . -log bicodons.txt
```

The command value is required and ignored. Every 4-mer and 5-mer is written to `-log`, with the effect of mutating the overlapping codon positions. `-code` defaults to 1.

### `-translatede`

```
reorf -translatede reads.fasta -log de.txt
```

Writes plus and minus translations of each sequence to `-log`. `-code` defaults to 1. `-fasta_cols` does not apply; rows are wrapped at 80.

### `-bipal`

```
reorf -bipal aligned.fasta -log codons.txt
```

The input is an aligned nucleotide FASTA. Sequences 0 and 1 are compared. After gaps are stripped, both lengths must be multiples of 3. The codon alignment is written to `-log`. `-code` defaults to 1.

### `-log_tables`

```
reorf -log_tables . -log codes.txt
```

The command value is required and ignored. Every built-in genetic code is written to `-log`, in internal codon order and in NCBI codon order.

### `-dsdn`

The command exits with `TODO -- not working at all :-(` . It takes a filename argument and does not write a result.

### `-version`

```
reorf -version
```

Prints the version and exits. No other arguments are required.
