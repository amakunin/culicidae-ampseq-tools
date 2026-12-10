#!/usr/bin/env bash
# Illumina-style demultiplexing: Sanger F barcodes then Sanger R barcodes
# (Dorado). Requires dorado and seqtk.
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
for end in F R; do
    for ext in tmol fasta; do
        [ -f "$bcdir/Sanger_custom_barcode_$end.$ext" ] \
            || { echo "Barcode file not found: $bcdir/Sanger_custom_barcode_$end.$ext" >&2; exit 1; }
    done
done
[ ! -e "$outdir" ] || { echo "Output directory exists, terminating: $outdir" >&2; exit 1; }

if [ "$viz" -eq 1 ]; then
    mkdir -p "$outdir"/cutadapt_info
    mkdir -p "$outdir"/cutadapt_viz
    cat_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)/.."
fi
work="$outdir/work"
mkdir -p "$work"

# Sanger demux of one FASTQ into a directory; $3 is F or R
demux_sanger() {
    "$dorado" demux \
        --emit-fastq \
        --barcode-arrangement "$bcdir/Sanger_custom_barcode_$3.tmol" \
        --kit-name SciOps \
        --barcode-sequences "$bcdir/Sanger_custom_barcode_$3.fasta" \
        --threads "$threads" \
        --no-trim \
        --output-dir "$2" \
        "$1"
}

###############################################################################
# Stage 1: F barcodes (i5, fewer barcodes so faster than R first)
###############################################################################

demux_sanger "$input" "$work/1_f" F

###############################################################################
# Stage 2: R barcodes (i7, 96) for each F barcode separately
###############################################################################

for file in "$work"/1_f/*barcode*.fastq; do
    f_barcode=${file##*_}
    f_barcode=${f_barcode%.fastq}
    rdir="$work/2_r/$f_barcode"
    mkdir -p "$rdir"
    demux_sanger "$file" "$rdir" R
done

###############################################################################
# Stage 3: merge to <F>_<R>.fastq, count, compress
###############################################################################

# several files per barcode pair (read groups) are concatenated
mkdir -p "$outdir/fastq"
: > "$outdir/fastq/unclassified.fastq"
for file in "$work"/1_f/*unclassified.fastq; do
    cat "$file" >> "$outdir/fastq/unclassified.fastq"
    
done
if [[ $(wc -l < "$outdir/fastq/unclassified.fastq") -gt 0 ]]; then
    python "$cat_dir/scripts/cutadapt_viz.py" \
        --reads "$outdir/fastq/unclassified.fastq" --adapters "$cat_dir/assets/cutadapt_viz/adapters.yml" \
        --outdir "$outdir/cutadapt_info/unclassified" \
        --html "$outdir/cutadapt_viz/unclassified.html"
fi


for file in "$work"/2_r/*/*.fastq; do
    f_barcode=$(basename "$(dirname "$file")")
    r_barcode=${file##*_}
    r_barcode=${r_barcode%.fastq}

    if [ "$viz" -eq 1 ]; then
        # limiting cutadapt_viz to unclassified reads pre-trimming for now 
        if [[ $r_barcode == *unclassified* ]]; then
            if [[ $(wc -l < "$file") -gt 0 ]]; then
                python "$cat_dir/scripts/cutadapt_viz.py" \
                    --reads "$file" --adapters "$cat_dir/assets/cutadapt_viz/adapters.yml" \
                    --outdir "$outdir/cutadapt_info/${f_barcode}_${r_barcode}" \
                    --html "$outdir/cutadapt_viz/${f_barcode}_${r_barcode}.html"
            fi
        fi
    fi

    # trim Illumina adapters while flattening the reads
    cutadapt -e 0.1 -O 25 \
        -g 'F_R=ACACTCTTTCCCTACACGACGCTCTTCCGATCT...AGATCGGAAGAGCGGTTCAGCAGGAATGCCGA' \
        --revcomp \
        --untrimmed-output "$outdir/fastq/untrimmed.${f_barcode}_${r_barcode}.fastq" \
        -o "$outdir/fastq/trimmed.${f_barcode}_${r_barcode}.fastq" "$file"

done

echo "saving counts to ${outdir}/demux_stats.txt and compressing demultiplexed reads"
: > "$outdir/demux_stats.txt"
for file in "$outdir"/fastq/*.fastq; do
    printf '%s\t%s\n' "$(basename "$file" .fastq)" "$(( $(wc -l < "$file") / 4 ))" \
        >> "$outdir/demux_stats.txt"
    if [ "$keep" -eq 0 ]; then
        gzip "$file"
    fi
done
LC_ALL=C sort -o "$outdir/demux_stats.txt" "$outdir/demux_stats.txt"

if [ "$keep" -eq 0 ]; then
    rm -r "$work"
fi
