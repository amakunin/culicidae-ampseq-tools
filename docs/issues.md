# Issues of culicidae-ampseq-tools

## demux

- dorado demux efficiency needs to be compared against barbell that should have lower error rate and no need for deplexing parameter pre-setting 
- illumina and hybrid demux should be transferred to two-sided primer matching with `--no-trim` and post-trimming of appropriate adapters with cutadapt, similarly to demux_hebert
- conda env - shared vs isolated per script family, not dealing with dorado (not available in conda)

## cutadapt_viz

- returning only a single match in sequence does not allow for double match visualisation, e.g. for ONT adapters

## post-processing (TODO)