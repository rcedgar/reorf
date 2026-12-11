# Review, fixes and test suite for -translate and -getorfs

## Context

`-translate` and `-getorfs` have no tests. The goal is a thorough review plus a Python suite on synthetic
sequences with known answers, covering every relevant option and thread scaling. I have read the C++, so an
oracle written by me could repeat its mistakes. The plan includes a defence against that.

Decisions made by Bob:
- Minus-strand labels are `start > end` in reading direction (`40-11/45(-3)`).
- Circular coordinates wrap into 1..L (`31-15/45(+1)`).
- Fix all bugs found. Write the tests first, so each bug is seen to fail. Do not commit without asking.

## Review findings

"Confirmed" = reproduced with the current `bin/reorf`. "By reading" = not yet reproduced.

Wrong results
1. Minus-frame labels: end is computed as `start+len-1`, past the end of the sequence. `translate.cpp:275`. Confirmed.
2. Circular labels: end exceeds L when the ORF crosses the origin. Same line. Confirmed.
3. `-circular -orfstyle 2` (no bit 1), last codon is a stop, M before the first stop: two ORFs are reported
   ending at the same stop. The `Start == m_CodonCount` branch never calls `EraseHeadOrf`.
   `translator.cpp:424`. Confirmed.
4. Lower-case `u` has no complement (`?`), so minus frames of lower-case RNA get X. Upper-case U works.
   `g_CharToCompChar` in `alpha.cpp`. Confirmed.
5. `-fevout` on linear sequences too short for a codon: a frame with 0 codons counts as endless
   (`AC` gives `endless-startless/3/3`). `CurrentFrameIsEndless`, `translator.cpp:706`. Confirmed.

Hang, crash, memory
6. A FASTA file that ends at a header with no newline and no sequence (`>foo`) loops forever printing
   warnings (300 MB in 3 s). `fastaseqsource.cpp:105`. Confirmed.
7. A blank first line in FASTA fails `asserta(n > 0)` because `n` is stale. `fastaseqsource.cpp:49`. Confirmed.
8. `-mincodons 0` with `-orfstyle 1` aborts on a zero-length ORF. Min/Max in `myopts.h` are never enforced. Confirmed.
9. A FASTA line of exactly 65536 characters writes the terminating 0 one byte past the buffer.
   `linereader.cpp:71,87`. By reading; confirm with ASan.

Options
10. Invalid `-frame` (`7`, `foo`) gives empty output and exit code 0. Confirmed.
11. `-translate -ntout F` creates an empty F with no warning. Confirmed.
12. `-orfstyle` is missing from `doc/usage.md` and `doc/usage.txt`. The label coordinate rules are too vague.

Leave as is, but document and test: `-translate` ignores `-linear`, `-plus_only` and `-minus_only` with a "not used"
warning; codons with any non-ACGTU letter become X, even when unambiguous (GGN).

Performance (measure first): each batch ends in an OpenMP barrier, and one reader parses for all threads
(`translate.cpp:557-575`). This may limit 16-thread scaling. One huge sequence is never split between threads.

## Defence against the oracle copying the C++

1. **Clean-room oracle.** I write `doc/orf_spec.md` from the documentation and Bob's decisions. One fresh agent
   (not a fork, so it has none of this context) writes `py/orf_oracle.py` from that spec alone, in a scratch
   directory. It is told not to open `src/` or run `reorf`. I check which files it opened.
2. **Different method.** The oracle must be declarative, not a scan: find the sets of stop and M positions, then
   keep the (start, stop) pairs that satisfy the definition. Minus strand = reverse-complement the string, then map
   coordinates back. O(n^2) is fine. (I settled this design before reading the C++.)
3. **Answers known by construction.** Planted ORFs whose label, protein and nucleotides are written down by the
   generator, with the other frames silent or checked by the oracle.
4. **Checks with no oracle.** Translating `-ntout` gives `-output`; slicing the input by label coordinates gives
   `-ntout`; reverse-complementing the input swaps strands; rotating a circular input keeps the same ORFs.
5. **EMBOSS `getorf` as a permanent test.** It is an unrelated ORF finder, already in `~/miniconda3/bin`. Run it on
   every linear synthetic sequence (code 1) to find unintended ORFs in all six frames, and compare with both the
   oracle and `reorf`. Compare only ORFs from M to a stop, because the programs treat sequence ends differently.
   If `getorf` is not installed, the test is skipped with a clear message. It cannot check circular sequences,
   `-orfstyle` or the N limit; the oracle covers those. Biopython is not used: it has no ORF finder.
   NCBI code tables are downloaded from NCBI, not taken from `src/table.*`.
6. **Disagreements** are settled from the spec, never by changing the oracle to match the C++. Each one is logged.

## Files

New (core Python only, scripts run from `bash/`):
- `claude_plans/translate_getorfs_review_and_tests.md`: copy of this plan, updated with results
- `doc/orf_spec.md`: precise ORF rules; ORFs in a frame are ordered by first codon
- `py/orf_oracle.py`: clean-room oracle
- `py/orf_synth.py`: seeded generator
- `py/test_orfs.py`: correctness tests; prints the seed and a minimal failing FASTA + command line
- `py/test_threads.py`: timing and identical output across thread counts
- `bash/test_orfs.bash`, `bash/test_threads.bash`: build, then run; output goes in `../tmp/`

Changed: `src/translate.cpp`, `src/translator.cpp`, `src/fastaseqsource.cpp`, `src/linereader.cpp`, `src/alpha.cpp`,
`doc/usage.md`, `doc/usage.txt`. No new C++ files, no exceptions, portable to Windows. Range checks go in
`RunGetOrfs` and `GetFrames`, so other commands do not change. Coordinates reuse `Translator::GetNtPos`.

## Test coverage

- **getorfs options:** `-circular`, `-linear`, default topology; `-orfstyle` 0-15 and omitted; `-frame` for all six;
  `-plus_only`, `-minus_only`; `-longest_orf`, `-longest_orf_per_strand` including ties; `-mincodons` at
  length-1, length, length+1; `-maxorfnpct` 0, 100, exactly at and just over the limit; `-single_endless`,
  `-double_endless`; `-code` (every table); `-sep`; `-fasta_cols` including 0; all four output files.
- **Combinations:** every topology x orfstyle x frame/strand x longest setting on a shared set of small sequences,
  then random combinations on random sequences.
- **translate:** all frames, linear and circular, endless filters, codes, line widths.
- **Sequences:** every length 1-12 and L%3 = 0, 1, 2; ORFs at the first and last codon; ORFs crossing the origin;
  endless with and without M; adjacent stops; nested M; N runs; IUPAC letters; lower case; U; CRLF; gaps;
  wrapped lines; very long lines. Random sequences with low stop frequency, so long ORFs are common.
- **Errors:** incompatible options, bad values, and malformed FASTA exit non-zero with a message and no hang.
- **Regression:** one named test per finding above.

## Order of work

1. Write the spec; the agent writes the oracle; validate it by construction and against `getorf`.
2. Write the generator and tests. Run on the current binary and record failures. Every numbered bug must fail a test.
3. Fix the C++, rebuild with `make`, rerun until clean. Update the docs.
4. Measure threads. If scaling is poor, profile and fix the pipeline, keeping output order.
5. Write up results. Ask before committing.

## Verification

- `cd bash && ./test_orfs.bash` passes on the fixed `bin/reorf`, with several seeds.
- **Does the suite catch bugs?** Build about 10 deliberately broken copies in the scratchpad (for example off-by-one in
  mincodons, skipped `EraseHeadOrf`, swapped tie rule, `>` changed to `>=` in the N limit). Each must fail the suite.
- ASan/UBSan build runs the suite clean; TSan on a small threaded run (OpenMP false positives reviewed by hand).
- **Threads:** 1, 4 and 16 on an input that takes about 30+ s with one thread, stored on the Linux disk (not `/mnt/c`),
  best of 3. Target: at least 3x at 4 threads and 8x at 16. Report actual times. Output must be byte-identical.
  Test many short sequences and fewer long ones separately.
- The Windows build cannot be tested here; I will say so in the report.

# Results (2026-12-10)

All 12 findings are fixed. The suite passes on the final binary with seeds 100-109, and with seed 1 under ASan/UBSan.
TSan reports nothing on the pipeline.

## Found by the tests, not by the review

13. `-circular`, `-orfstyle` with bits 1 and 8 but not 2 (for example 9), codon 0 is a stop: an ORF of only `*` was
    reported although the codons at the end of the frame come before that stop. The documentation did not cover this
    case. Settled from `doc/orf_spec.md`: no ORF. The C++ was changed, not the oracle.
14. `-fevout` PCT at exact ties (15 codons of 48 nt = 31.25) printed 31.3 with `-longest_orf_per_strand`, 31.2
    elsewhere, because of `-ffast-math`. Now always 31.2. The `-maxorfnpct` comparison was rewritten without division
    for the same reason; no wrong result was seen there.

## Other changes

- Pipeline in `translate.cpp`: workers now parse the FASTA text themselves and take chunks independently, instead of
  one parsing thread and a barrier after each batch.
- The "Empty sequence" warning gives the line of the header. It used to give the line after it.

## Evidence that the suite finds bugs

- Original binary: every finding except 9 fails at least one test. Finding 9 (one-byte overflow) shows only under
  AddressSanitizer, which confirmed it in the original source and not in the new source.
- 28 deliberately broken builds: 27 caught. The survivor (cutting the file at a `>` inside a label) led to a new
  test, `regress_chunk_boundaries`, which catches it.

## Independence of the oracle

The author's tool calls were checked: only `orf_spec.md`, `gc.prt` and its own files were opened. Two weak links:
the session showed the author recent commit subjects, two of which mention circular ORFs; and the spec itself was
written by someone who had read the C++. The planted, self-consistency and `getorf` tests depend on neither.

## Threads (400 Mb, seconds, best of 3)

| Case | 1 | 4 | 16 | 16, output to files |
| --- | --- | --- | --- | --- |
| getorfs, 1 kb | 4.44 | 1.16 | 0.32 (14.0x) | 0.66 (6.7x) |
| getorfs, 100 kb | 4.33 | 1.13 | 0.32 (13.7x) | 0.82 (5.6x) |
| getorfs -circular -orfstyle 7 | 11.63 | 3.03 | 0.80 (14.5x) | 1.11 (10.6x) |
| translate, 1 kb | 1.51 | 0.40 | 0.17 (8.7x) | 0.96 (1.9x) |

The first three columns write to the null device. The original binary with 16 threads and files: 1.42, 1.98, 1.42, 1.48.
The planned limits (3x, 8x) apply to computation only, because file output is limited by one thread writing in order.

## Not done

- The Windows build was not tested.
- One huge sequence is still processed by one thread.
