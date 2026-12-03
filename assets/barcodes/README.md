# Culicidae project assets

## barcodes - Sample barcoding for demux

- `Sanger_custom_barcode_F.{fasta,tmol,tsv}`: 16 `front_barcode` (i5) 8 bp Illumina-scheme
  barcodes, Dorado arrangement and sequence/index/plate mapping. Used only in demux_illumina
- `Sanger_custom_barcode_R.{fasta,tmol,tsv}`: 96 `rear_barcode` (i7) 8 bp Illumina-scheme
  barcodes, arrangement and sequence/index/well mapping. Used in demux_illumina and demux_hybrid.
- [ONT_nb24_barcode.tsv](ONT_nb24_barcode.tsv): `ont_barcode` barcode01-24
  sequence/index/plate mapping used with `SQK-NBD114-24` - reflects barcodes used in demux_hybrid

The hybrid method uses Dorado's built-in ONT kit at the front and the custom R
arrangement for its second demultiplexing round. It does **not** use the custom
F arrangement. The Illumina-style method uses the custom F and R resources;
that method is not implemented in the new scaffold.

The manifest's `ont_barcode` column, not `front_barcode`, identifies the hybrid
forward barcode. Plate labels describe the source mapping and must not override
the sample identity or well recorded in the manifest.


