# Culicidae project assets

## mxampseq - configuration for consensus generation and taxonomic assignment pipeline

- `mxampseq.config` - example resources configuration for pipeline run on Sanger farm
- `mxampseq_pooled.config` - same, but with SAVONT ASV memory and time bumped for pooled inference
- `targets.yaml` - example per-target analysis configuration for standard four-primer Culicidae panel setup. Note that `sintax_ref` should point to FASTA files formatted for vsearch sintax.
- `params.yaml` - command line parameters for the above example analysis configuration.

Given the combination of these files together with samplesheet linking per-sample fastq files to sample IDs, pipeline can be invoked as 

```bash
nextflow run amakunin/mxampseq -r dev -profile mxampseq,sanger -c ../../mxampseq.config -params-file params.yml -resume
```