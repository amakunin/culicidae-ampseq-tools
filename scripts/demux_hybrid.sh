#!/usr/bin/env bash
# Hybrid demultiplexing: ONT kit barcodes (Dorado) followed by Sanger R
# barcodes at either read end. Requires dorado and seqtk.
set -euo pipefail
shopt -s nullglob

usage() {
    echo "Usage: $0 --input FASTQ --output-dir DIR [--dorado PATH] [--threads N] [--keep-intermediates] [--cutadapt-viz]" >&2
    exit 1
}

input="" outdir="" dorado="dorado" threads=16 keep=0
bcdir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)/../assets/barcodes"
while [ $# -gt 0 ]; do
    case "$1" in
        --input) input="$2"; shift 2 ;;
        --output-dir) outdir="$2"; shift 2 ;;
        --dorado) dorado="$2"; shift 2 ;;
        --threads) threads="$2"; shift 2 ;;
        --keep-intermediates) keep=1; shift ;;
        --cutadapt-viz) viz=1; shift ;;
        *) usage ;;
    esac
done
[ -n "$input" ] && [ -n "$outdir" ] || usage

for tool in "$dorado" cutadapt; do
    command -v "$tool" > /dev/null || { echo "Required tool not found: $tool" >&2; exit 1; }
done
version=$("$dorado" -v 2>&1) || { echo "Failed to get Dorado version" >&2; exit 1; }
grep -q '^0' <<< "$version" || { echo "Unsupported Dorado version: $version, only v.0.* is supported" >&2; exit 1; }
[ -f "$input" ] || { echo "Input FASTQ not found: $input" >&2; exit 1; }
for ext in tmol fasta; do
    [ -f "$bcdir/Sanger_custom_barcode_R.$ext" ] \
        || { echo "Barcode file not found: $bcdir/Sanger_custom_barcode_R.$ext" >&2; exit 1; }
done
[ ! -e "$outdir" ] || { echo "Output directory exists, terminating: $outdir" >&2; exit 1; }

if [ "$viz" -eq 1 ]; then
    mkdir -p "$outdir"/cutadapt_info
    mkdir -p "$outdir"/cutadapt_viz
    cat_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)/.."
fi
work="$outdir/work"
mkdir -p "$work"

# Sanger R demux of one FASTQ into a directory
demux_r() {
    "$dorado" demux \
        --emit-fastq \
        --barcode-arrangement "$bcdir/Sanger_custom_barcode_R.tmol" \
        --kit-name SciOps \
        --barcode-sequences "$bcdir/Sanger_custom_barcode_R.fasta" \
        --threads "$threads" \
        --no-trim \
        --output-dir "$2" \
        "$1"
}

###############################################################################
# Stage 1: ONT kit demultiplex
###############################################################################

"$dorado" demux \
    --emit-fastq \
    --kit-name SQK-NBD114-24 \
    --no-trim \
    --threads "$threads" \
    --output-dir "$work/1_ont" \
    "$input"

###############################################################################
# Stage 2: Sanger R barcode at read start (rr), then at read end (rf)
###############################################################################

for file in "$work"/1_ont/*barcode*.fastq; do
    [[ "$file" != *unclassified* ]] || continue
    ont_barcode=${file##*_}
    ont_barcode=${ont_barcode%.fastq}
    rdir="$work/2_r/ont_$ont_barcode"

    demux_r "$file" "$rdir"

    # reads without a start barcode: reverse complement and look again
    # for unclass in "$rdir"/*unclassified.fastq; do
    #     seqtk seq -r "$unclass" > "$rdir/unclassified_rc.fastq"
    #     demux_r "$rdir/unclassified_rc.fastq" "$work/3_rf/$ont_barcode"
    #     rm "$unclass" "$rdir/unclassified_rc.fastq"
    # done
done

###############################################################################
# Stage 3: merge rr and rf into <ont>_<R>.fastq, count, compress
###############################################################################

mkdir -p "$outdir"/fastq


: > "$outdir/fastq/unclassified.fastq"
for file in "$work"/1_ont/*unclassified.fastq; do
    cat "$file" >> "$outdir/fastq/unclassified.fastq"
done
if [[ $(wc -l < "$outdir/fastq/unclassified.fastq") -gt 0 ]]; then
    python "$cat_dir/scripts/cutadapt_viz.py" \
        --reads "$outdir/fastq/unclassified.fastq" --adapters "$cat_dir/assets/cutadapt_viz/adapters.yml" \
        --outdir "$outdir/cutadapt_info/unclassified" \
        --html "$outdir/cutadapt_viz/unclassified.html"
fi

for file in "$work"/2_r/*/*.fastq; do
    ont_barcode=$(basename "$(dirname "$file")")
    r_barcode=${file##*_}
    r_barcode=${r_barcode%.fastq}

    if [ "$viz" -eq 1 ]; then
        # limiting cutadapt_viz to unclassified reads pre-trimming for now 
        if [[ $ont_barcode == *unclassified* ]] || [[ $r_barcode == *unclassified* ]]; then
            if [[ $(wc -l < "$file") -gt 0 ]]; then
                python "$cat_dir/scripts/cutadapt_viz.py" \
                    --reads "$file" --adapters "$cat_dir/assets/cutadapt_viz/adapters.yml" \
                    --outdir "$outdir/cutadapt_info/${ont_barcode}_${r_barcode}" \
                    --html "$outdir/cutadapt_viz/${ont_barcode}_${r_barcode}.html"
            fi
        fi
    fi

    # trim Illumina adapters while flattening the reads
    cutadapt -e 0.1 -O 25 \
        -g 'F_R=ACACTCTTTCCCTACACGACGCTCTTCCGATCT...AGATCGGAAGAGCGGTTCAGCAGGAATGCCGA' \
        --revcomp \
        --untrimmed-output "$outdir/fastq/untrimmed.${ont_barcode}_${r_barcode}.fastq" \
        -o "$outdir/fastq/trimmed.${ont_barcode}_${r_barcode}.fastq" "$file"
done

echo "saving counts to ${outdir}/demux_stats.txt and compressing demultiplexed reads"
: > "$outdir/demux_stats.txt"
for file in "$outdir"/fastq/*.fastq; do
    printf '%s\t%s\n' "$(basename "$file" .fastq)" "$(( $(wc -l < "$file") / 4 ))" \
        >> "$outdir/demux_stats.txt"
    if [[ "$keep" -eq 0 ]]; then
        gzip "$file"
    fi
done

if [ "$keep" -eq 0 ]; then
    rm -r "$work"
fi
