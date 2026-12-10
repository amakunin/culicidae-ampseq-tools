# Issues of culicidae-ampseq-tools

## demux

- dorado demux efficiency needs to be compared against barbell that should have lower error rate and no need for deplexing parameter pre-setting 
- illumina and hybrid demux should be transferred to two-sided primer matching with `--no-trim` and post-trimming of appropriate adapters with cutadapt, similarly to demux_hebert

## cutadapt_viz

- improvement: find and report adapters in all reads, visualise random subset of 100

## post-processing (TODO)