# Synthetic reads for Dorado barcode parameter testing

See [RESULTS.md](RESULTS.md) for the initial sweep and proposed next tests.
See [ADVERSARIAL_RESULTS.md](ADVERSARIAL_RESULTS.md) for the expanded test.
See [REAL_READ_RESULTS.md](REAL_READ_RESULTS.md) for the unlabelled real-read
comparison.

`synthetic.fastq` and `truth.tsv` are generated together by `generate_reads.py`.
Regenerate them with Python 3.10 or newer and `tomli`:

```bash
/software/treeoflife/conda/users/envs/team222/am60/anospp-ops/bin/python \
  tests/test_dorado_params/generate_reads.py
```

The generator refuses to overwrite either output. It reads the current Hebert F
and R FASTA and TOML assets and uses a fixed random seed (20261208).

## Read design

Each of the 12 F x 8 R combinations has the same collection of test cases in
both F_R and reverse-complemented R_F orientations. The constructed F_R
sequence is:

```
[optional offset] ONT02 F-mask F-barcode F-flank synthetic-insert
    RC(R-mask R-barcode R-flank) RC(ONT02) [optional offset]
```

ONT02 is the NB02 barcode with its standard flanks; the insert is 420 bases of
random DNA and qualities are uniformly Phred 40. These are controlled synthetic
reads, not a model of ONT error rates or the exact amplicon sequence.

Cases include exact controls; 1-4 substitutions, insertions or deletions in
either barcode; substitutions in both barcodes; substitutions towards the
nearest opposite-set barcode or its reverse complement (nearest by Hamming
distance); two substitutions in an adapter flank; F-only, R-only and neither;
conflicting F/F or R/R barcodes; 80-base end offsets; and 60-base end
truncations. Mutations are deterministic samples, not exhaustive. Only one
representative mutation per barcode pair, case and orientation is generated.

## Truth table

`read_id` matches the FASTQ identifier. `front_type`, `front_barcode`,
`rear_type`, and `rear_barcode` identify the **source cassettes in the F_R
construction**, before orientation or truncation. An empty type and name mean
that cassette was replaced with random DNA. Conflicting-end controls therefore
have two different barcodes of the same type. These fields are physical
ground truth, not a claim that Dorado should assign a particular barcode.

`edits_json` lists zero-based positions in the original barcode or flank, in
its written orientation, plus inserted/deleted/substituted bases. Positions
for insertions are immediately before the indexed base. For the simultaneous
F/R case, each edit also names its component. `mutation_count` is the number of
introduced operations, not necessarily the resulting minimum edit distance.
`competitor` identifies the opposite-set barcode used for targeted cases;
the case name indicates whether its reverse complement was used.

Offsets and truncations are measured from the constructed F_R read ends,
before the optional reverse complement. A truncated case retains the source
cassette label even if part of that cassette has been removed. The truth file
contains no expected Dorado calls: classification depends on the tested scoring
parameters and on whether the other end competes.

## Dorado parameter sweep

Run the sweep with Dorado 0.8.2 and the same Python environment:

```bash
/software/treeoflife/conda/users/envs/team222/am60/anospp-ops/bin/python \
  tests/test_dorado_params/run_sweep.py \
  --dorado /software/sciops/external/ont-dorado/0.8.2/bin/dorado --threads 4
```

By default the sweep tests all 36 combinations of `max_barcode_penalty`
0, 1, 2, 3; `min_barcode_penalty_dist` 3, 5, 7; and
`min_separation_only_dist` 6, 10, 20. Both F and R use the same setting within
each combination; this does not evaluate different F and R settings together.
Use `--max-penalties`, `--min-differences`, or `--separation-only` with
comma-separated integers to select a smaller or different grid. The other
settings are copied from the F and R arrangement files without changing them.

For each setting, Dorado classifies all reads with F, then classifies **all F
outputs, including unclassified reads**, with R, as in `demux_hebert.sh`.
Both stages use `--no-trim`; the ONT stage is not run. An independent R run on
the original input must agree with the sequential R run. The script also
checks that every input read occurs exactly once in each output and that its
sequence and qualities are unchanged.

The script refuses to overwrite an existing output directory. `--outdir`
selects another directory; the default is `results/`, which contains:

* `manifest.json`: executable and version, parameter grid, input SHA-256
  hashes, thread count, and read count.
* `inputs/`: copies of the original barcode FASTA and arrangement files.
* One directory per setting: actual F/R TOML files, Dorado logs, and
  `calls.tsv.gz` with the original truth columns and F, R and pair calls.
* `summary.tsv`: counts grouped by setting, case, orientation, mutated
  component and mutation count. For individual barcode analysis, use the
  per-read calls.

Existing manifests and logs retain paths recorded when the tests were run;
those paths may predate the move into `tests/`.

A stage is `correct`, `wrong`, or `unclassified` when exactly one cassette of
that type is present. If there is no target cassette, a call is a false
positive; `false_positive_other_set_present` means the opposite type was
present, but does **not** prove which sequence caused the false assignment.
Two cassettes of the same type are conflicting controls and are reported
separately, without treating either call as correct. Truncated constructs
retain their original labels.

Pair status is evaluated only for reads with one F and one R cassette. A pair
is `correct` or `wrong` only when both barcodes were assigned; it is
`incomplete` when either was unclassified. Other controls are
`not_applicable`. Inspect stage statuses as well: an incomplete pair can
contain a wrong assignment. These results characterize this synthetic set,
not real-world error rates or the effect of ONT demultiplexing.

## Expanded adversarial set

Generate and run the expanded set separately from the original:

```bash
/software/treeoflife/conda/users/envs/team222/am60/anospp-ops/bin/python \
  tests/test_dorado_params/generate_adversarial_reads.py

/software/treeoflife/conda/users/envs/team222/am60/anospp-ops/bin/python \
  tests/test_dorado_params/run_sweep.py \
  --dorado /software/sciops/external/ont-dorado/0.8.2/bin/dorado \
  --reads tests/test_dorado_params/adversarial.fastq \
  --truth tests/test_dorado_params/adversarial_truth.tsv \
  --outdir tests/test_dorado_params/results-adversarial \
  --max-penalties 0,1,2 --min-differences 3,5 --separation-only 10
```

The generator refuses to overwrite either data file. For every F/R pair and
both orientations, it introduces every possible single-base substitution,
deletion and insertion at each barcode position, including insertions at both
boundaries. It also tests directed paths between every ordered pair of
barcodes within each set: three seeded position orders per pair, with 1-4,
midpoint, midpoint+1 and distance-minus-one substitutions (duplicates removed).
For cross-set controls, each F or R barcode is placed alone in the other set's
flanks and altered towards each opposite-set barcode by 0-4 substitutions.
Additional controls use six source/foreign rear-flank hybrids and four seeded
two-substitution variants of the foreign rear flank per barcode. The two
source rear flanks have different lengths; hybrids use the stated cut position
in each sequence, not a homology alignment.

Every read has the same 420-base random insert, synthetic ONT flanks and
Phred 40 qualities; this design isolates construct differences but does not
sample realistic read contexts. Every case is generated as a pair of reverse
complements. `front_type` and `rear_type` identify the source barcode set
even when it is embedded in foreign or hybrid flanks. Thus a call from the
other set is treated as a cross-set false call for these deliberately
contradictory constructs, not a claim about their biological origin.
`flank_variant` describes the synthetic rear flank, and `flank_edits_json`
records its zero-based edits independently of `edits_json` for the barcode.
`competitor` and `replicate` record the target and position-order replicate.
The data and `results-adversarial/` are gitignored.

## Unlabelled real-read comparison

The following command compares baseline 0/5/10, 1/5/10 and 2/3/10 without
claiming that any calls are correct:

```bash
/software/treeoflife/conda/users/envs/team222/am60/anospp-ops/bin/python \
  tests/test_dorado_params/compare_real_reads.py \
  --reads /path/to/reads.fastq \
  --previous /path/to/previous-demux-output \
  --dorado /software/sciops/external/ont-dorado/0.8.2/bin/dorado
```

`--previous` is optional. When provided, its `work/1_ont`, `work/2_f` and
`work/3_rr` intermediates must contain the same reads and unchanged sequences
and qualities. They are compared as historical calls, **not** as truth. The
script reruns ONT classification, excludes ONT-unclassified reads from the
F/R comparison as the pipeline does, and then runs F and R with `--no-trim`
for each setting. It checks sequential R calls against independent R calls.
It does not run the pipeline's later Cutadapt trimming step.

The default `results-real/` contains input hashes, configuration snapshots,
logs, `calls.tsv.gz`, `summary.tsv`, and, if requested,
`historical_comparison.json`. Summary groups include ONT barcode, read length,
and arithmetic mean Phred+33 quality. Gained/lost/changed calls are relative
to the new 0/5/10 baseline and do not imply correctness. No orientation
classification or independent barcode truth is inferred. Output directories
are not overwritten and are gitignored.
