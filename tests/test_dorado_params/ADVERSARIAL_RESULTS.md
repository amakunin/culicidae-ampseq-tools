# Expanded Dorado barcode test: 2026-12-08

## Setup

Dorado 0.8.2+6b413c9 tested 60,844 synthetic reads at six settings:
maximum penalty 0, 1 or 2; minimum penalty difference 3 or 5; and
separation-only difference 10. The baseline and two candidates from
[RESULTS.md](RESULTS.md) are compared below. The same setting was used for
F and R; both stages used `--no-trim`. The ONT demultiplexing stage was not
run. For the design and commands see [README.md](README.md).

The FASTQ SHA-256 is
`616da22e8ebf801eac94ede1360e939ee3ba46b194f615b15f61c8ca6eedbba7`;
the truth TSV SHA-256 is
`a1af425d93de0ebf0029b526125dad740c7da0ede0e9d015867658c83b0c3f58`.
`results-adversarial/manifest.json` records the remaining inputs and
`results-adversarial/` contains the grouped and per-read results. These data
and outputs are gitignored.

The set uses one synthetic insert and fixed qualities; many records repeat the
same barcode mutation across different partners or orientations. Counts are
coverage of designed cases, not independent samples or real-read error rates.

## Single-error recovery

Correct calls for the **mutated stage**, with the other barcode present:

| Max / difference / separation | Substitution F / R (9,216 each) | Insertion F / R (13,056 each) | Deletion F / R (3,072 each) |
| --- | ---: | ---: | ---: |
| 0 / 5 / 10 | 0 / 0 | 960 / 960 | 24 / 60 |
| 1 / 5 / 10 | 9,216 / 9,216 | 1,728 / 1,728 | 216 / 252 |
| 2 / 3 / 10 | 9,216 / 9,216 | 13,056 / 13,056 | 3,072 / 3,072 |

No wrong barcode calls occurred for these single-edit cases at any of the
three settings. The 2/3/10 setting also accepted all sampled two-substitution
cases in the [initial test](RESULTS.md); it is not a one-error-only setting.

For baseline 0/5/10, all accepted insertion and deletion cases still contained
the complete original barcode as an exact substring of the altered cassette.
Accepted insertions occurred only at positions 0, 1, 15 or 16; accepted
deletions occurred at positions 0 or 15, with adjacent flank bases completing
the sequence. This demonstrates that introduced construct edits do not
necessarily eliminate an exact barcode substring. It does not by itself prove
which alignment Dorado selected in each case.

## Competitors and flanks

* In the 7,836 same-set directed competitor reads, baseline 0/5/10 had no
  wrong calls. Each candidate made 1,128 wrong calls: 792 F and 336 R. Every
  one of those calls had been deliberately mutated to **one substitution
  away from the competitor** (8-15 introduced substitutions from the source
  barcode). These highly adversarial examples demonstrate the acceptance
  limit but do not estimate how frequently such errors occur in real reads.
* Across the 2,320 foreign, hybrid and damaged-foreign-flank reads, none of
  the three settings called a barcode from the opposite set. Some source-set
  calls were unclassified. These constructs label the original barcode set as
  truth despite their deliberately contradictory flanks; this is a stress
  test, not a proven model of real cross-set errors.
* For all six settings, independent R calls agreed with sequential R calls;
  reads and qualities were preserved.

## Opposite-end interaction

In the baseline and 1/5/10 runs, 128 single-indel records had the untouched
opposite stage unclassified: 70 F-mutated insertions, 14 F-mutated deletions,
and 44 R-mutated insertions. At 2/3/10 there were none among these single-edit
cases. These are counts of designed records, not independent read samples.

For example, `adversarial-00000989` contains intact F barcode 01 and one
insertion in R barcode 02. Under baseline settings, F is unclassified in
F_R orientation but classified as barcode 01 in the reverse-complemented
orientation. Reverting just that R insertion makes the forward read classify
as F barcode 01. A Dorado `-vv` trace of the forward read shows the F01 best
penalty remained 0, while the second-best F penalty changed from 7 to 4
after the insertion; the latter is below the required difference of 5.
This is one traced example, not proof of the cause of every opposite-end loss.

## Next decision

The expanded test supports **2/3/10 as the candidate to validate**, not yet as
a production default. It recovers the single edits in this designed set but
also admits more errors, and the extreme same-set competitor cases show
potential wrong assignments. Compare it with baseline and 1/5/10 on
independently labelled representative reads, including barcode, read length,
quality and orientation strata. Decide an acceptable false-assignment rate
before changing either production TOML.
