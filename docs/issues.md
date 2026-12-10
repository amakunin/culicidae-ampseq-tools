# Issues of culicidae-ampseq-tools

## demux

- dorado demux efficiency needs to be compared against barbell that should have lower error rate and no need for deplexing parameter pre-setting 
- post-demux trimming efficiency has not been fully evaluated, but it does seem suboptimal, with 10-40% reads failing to trim - tweaking cutadapt o/e parameters might help
- illumina and hybrid demux should be transferred to two-sided primer matching with `--no-trim` and post-trimming of appropriate adapters with cutadapt, similarly to demux_hebert
- lack of support of dorado v1 onwards is due to change in output directories layout. It's unclear whether there were demux performance updates since v1 release.

## cutadapt_viz

- improvement needed: find and report adapters in all reads, visualise random subset of 100
- finding more than one match is impossible with current design. Workaround for symmetric barcode search is to use it in `-g` and `-a` mode (latter revcomp'd) as in ont_bc_f/ont_bc_r pair.

## post-processing (TODO)