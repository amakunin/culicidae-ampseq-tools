# Unlabelled real-read comparison: 2026-12-08

## Setup

The 10,000 reads in `20261127_B1_H1_test/test10k.fastq` were classified
with Dorado 0.8.2+6b413c9. Input SHA-256:
`4672f172a318b10b11a14cc0a5edb78b7275e87aaf43e540f4f7e7dd9bd11949`.
The existing `test_hebert/work` intermediates were used for a historical
comparison, **not as ground truth**. The precise asset and historical input
hashes, logs, arrangements and per-read calls are in the gitignored
`results-real/` directory; see [README.md](README.md) for reproduction.

ONT classification was rerun first: 9,478 reads were assigned to an ONT
barcode and 522 were unclassified. The latter were excluded from the F/R
comparison, matching the demultiplexing script. F and R were run sequentially
with `--no-trim`; Cutadapt trimming was not run. The new 0/5/10 baseline
matched the historical ONT, F and R calls for all 9,478 ONT-classified reads.
Sequential and independent R calls also agreed for all three settings.

## Classification changes

Counts are among the 9,478 ONT-classified reads. They are assignments,
**not** validated correct calls.

| Max / difference / separation | F assigned | R assigned | Both assigned | Additional pairs vs baseline |
| --- | ---: | ---: | ---: | ---: |
| 0 / 5 / 10 | 3,119 | 3,267 | 2,302 | — |
| 1 / 5 / 10 | 3,227 | 3,342 | 2,429 | 127 |
| 2 / 3 / 10 | 3,379 | 3,469 | 2,628 | 326 |

Compared with baseline, 1/5/10 gained 108 F and 75 R assignments; 2/3/10
gained 260 F and 202 R assignments. Neither setting lost a baseline
assignment or changed an already assigned barcode identity. This is a
property of this dataset, not a general guarantee.

The ONT barcode groups 01, 03, 05, 07 and 09 (5,037 reads total) produced
no F or R assignments under any of these settings. The remaining 4,441
ONT-classified reads were in groups 02, 04, 06, 08 and 10. The reason for
this split has not been independently established; it must not be interpreted
as evidence that either the ONT or Hebert calls are correct.

## Interpretation and next step

The 2/3/10 candidate yields 326 additional fully assigned pairs, but these
unlabelled reads cannot reveal their false-assignment rate. The
[adversarial tests](ADVERSARIAL_RESULTS.md) show that it also accepts more
barcode error than 1/5/10. Neither observation justifies changing production
settings by itself.

Inspect the newly assigned reads and their barcode/flank alignments, stratified
by barcode and read quality, and seek an independent validation source before
selecting a setting. In particular, review the 199 additional pairs gained
by 2/3/10 beyond the 127 gained by 1/5/10. The per-read calls allow selection
of these sets; visual inspection can flag suspicious reads but is not
independent ground truth if it uses the same barcode sequences.
