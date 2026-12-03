# Cutadapt visualisation

`cutadapt_viz.py` runs independent, non-trimming cutadapt searches on the first
100 reads by default and creates a self-contained, interactive HTML report.
It requires Python 3.10+, PyYAML and cutadapt; dnaio (installed with cutadapt)
is used for FASTQ parsing when available.

Run from the repository root:

```sh
python scripts/cutadapt_viz.py -i reads.fastq.gz \
  -a assets/cutadapt_viz/adapters.yml -o cutadapt_results/report.html \
  --cutadapt /path/to/cutadapt -j 1 --max-reads 100
```

Each YAML target has its own `<target>.info.tsv` and `<target>.cutadapt.log`.
By default these are written next to the HTML; `--outdir` selects a different
directory. Existing outputs, including the HTML report, are not overwritten.
Read names in the info files are temporary IDs such as `r00001`, in input order;
the report shows the original IDs and sequences. Open the report locally in a
browser; it needs JavaScript but no network connection. It includes target
summaries, match and overlap highlighting, annotation lanes, filters, sorting,
wrapping and paging. The input's total read count is not calculated.

The report defaults to a paired colourmap: consecutive YAML targets receive
related dark and light colours (blue, orange, green, and so on). Arrange paired
targets consecutively in the YAML. Colours repeat after 20 targets. The report's
colourmap selector also offers the original distinct palette. Explicit YAML
colours take precedence in either palette; they retain their target's position
in the colour sequence.

The YAML accepts a mapping from filename-safe target names to cutadapt argument
strings, or mappings with `args` and an optional hex `color` (e.g. `'#d62728'`).
Arguments are split using shell quoting rules but are not executed by a shell.
The script reserves `--action`, `--info-file`, `-o/--output`,
`-p/--paired-output`, `-j/--cores` and paired-adapter options `-A/-G/-B`.
Other cutadapt options are passed through, except `-u/--cut`,
`-q/--quality-cutoff` and `--nextseq-trim`: trimming before adapter matching
can invalidate coordinates even with `--action=none`. The script also rejects
inconsistent or missing info records instead of displaying unreliable
coordinates.
