# Dorado barcode penalty sweep: 2026-12-08

## Setup

Dorado 0.8.2+6b413c9 classified 10,752 synthetic reads, covering all 96 F/R
pairs in both orientations. The 36 settings used the same parameters for F
and R: maximum penalty 0-3, minimum penalty difference 3, 5 or 7, and
separation-only difference 6, 10 or 20. Both Hebert stages used `--no-trim`;
the ONT demultiplexing stage was not tested. See [README.md](README.md) for
the read construction, scoring categories and reproduction commands.

The original F and R arrangements had maximum penalty 0, minimum difference 5,
separation-only difference 10, windows 175/175, end proximity 100, and
zero flank padding. The full per-read results and grouped counts are in
`results/`, which is intentionally gitignored.

Inputs (SHA-256):

| Input | SHA-256 |
| --- | --- |
| Synthetic FASTQ | `b87cca86a89170c9fcbde254bd18ca705abb823ecd9bfdddb2f91a06fda64966` |
| Truth TSV | `7f1132b1b72396e185cbf63154bd1ad7dccc0a39da1615d032fce720992f5075` |
| F arrangement | `6d7a2bfd64229c6dbb36b6e014d40dcaeae3f5df5455889afdf8f05ad1b53380` |
| F FASTA | `a7758ebcfb165817fc92ed877c55c484b68495c16cee690ffc03601d3c99c2a5` |
| R arrangement | `1139cc0b435218206d2bc731409a2342ae1355a8f21db19fbccf734b61c660d9` |
| R FASTA | `56933c518890f97b47e1d17c8f58f52aeccc918e6c33cb9d8f970081c985045a` |

The version was recovered from the observed `dorado --version` output: the
original manifest was empty because Dorado wrote its version to stderr. The
manifest and sweep script have been corrected.

## Results

For each mutation case below, the table reports correct calls for the
**mutated stage**, as F/R counts out of 192 each. This is not the fraction of
fully classified pairs. The counts include both orientations; each barcode
is represented across multiple F/R combinations, so reads are not independent
replicates.

| Max / difference / separation | Exact pairs correct | 1 substitution F / R | 1 insertion F / R | 1 deletion F / R | 2 substitutions F / R |
| --- | ---: | ---: | ---: | ---: | ---: |
| **0 / 5 / 10** (current) | 192/192 | 0 / 0 | 12 / 8 | 0 / 5 | 0 / 0 |
| **1 / 5 / 10** | 192/192 | 192 / 192 | 30 / 31 | 16 / 15 | 0 / 0 |
| **2 / 3 / 10** | 192/192 | 192 / 192 | 192 / 192 | 192 / 192 | 192 / 192 |

* With 1/5/10 and one substitution in **both** barcodes, 162/192 reads had
  both calls correct, despite 192/192 correct mutated-stage calls when only
  one barcode was substituted. Both ends can affect classification.
* Even the current 0/5/10 setting accepted some constructs with introduced
  indels. Introduced edit count is not necessarily Dorado's computed penalty:
  the found barcode window and alignment can differ from the labelled construct.
  Do not assume `max_barcode_penalty = 0` guarantees exact sequence matching.
* At 0/5/**6**, 80/192 F and 118/192 R single-substitution cases were
  classified correctly despite the zero maximum penalty. This demonstrates
  the importance of the separate separation-only acceptance route.
* Across all settings, none of the uniquely labelled F or R stages produced a
  wrong barcode call. No false call occurred in the F-only, R-only or
  neither controls. All 192 conflicting-F and all 192 conflicting-R controls
  were unclassified by the corresponding stage. This does **not** establish a
  real-world false-assignment rate or rule out F/R confusion in other layouts.
* For every setting, direct R calls matched R calls after the F stage, and
  every stage preserved each read's sequence and qualities.

## Next parameter adjustment

Keep the current production TOMLs unchanged for now. Compare two provisional
candidates against the baseline:

1. **1/5/10:** a conservative first relaxation that recovers all sampled
   single substitutions, but only a minority of sampled single indels.
2. **2/3/10:** a more permissive candidate that recovers all sampled single
   substitutions and indels, but also all sampled two-substitution cases.

Before choosing either, extend the synthetic test with more mutation
positions and replicates, same-set competitors, and cross-set barcodes placed
in the other set's flanks, including damaged or hybrid flanks. Compare
within-set wrong calls, cross-set false calls and unclassified reads separately.
Inspect cases accepted above the nominal maximum penalty or with unexpected
loss of an intact opposite-end barcode; the alignment/window cause is not
established by these results alone.

Then compare baseline and candidates on representative real reads with
independently validated barcode labels, stratified by barcode, orientation,
read length and quality. Predefine an acceptable false-assignment rate and
evaluate confidence intervals before updating production settings. The
synthetic dataset has uniformly high quality, artificial inserts and only
sampled mutations, so its counts should not be treated as expected real-read
performance.
