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
for end in F R; do
    for ext in tmol fasta; do
        [ -f "$bcdir/Hebert_min_barcode_$end.$ext" ] \
            || { echo "Barcode file not found: $bcdir/Hebert_min_barcode_$end.$ext" >&2; exit 1; }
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

demux_f() {
    "$dorado" demux \
        --emit-fastq \
        --barcode-arrangement "$bcdir/Hebert_min_barcode_F.tmol" \
        --barcode-sequences "$bcdir/Hebert_min_barcode_F.fasta" \
        --kit-name Hebert \
        --no-trim \
        --threads "$threads" \
        --output-dir "$2" \
        "$1"
}

demux_r() {
    "$dorado" demux \
        --emit-fastq \
        --barcode-arrangement "$bcdir/Hebert_min_barcode_R.tmol" \
        --kit-name Hebert \
        --barcode-sequences "$bcdir/Hebert_min_barcode_R.fasta" \
        --no-trim \
        --threads "$threads" \
        --output-dir "$2" \
        "$1"
}

###############################################################################
# Stage 1: ONT kit demultiplex - plate barcodes
###############################################################################

"$dorado" demux \
    --emit-fastq \
    --kit-name SQK-NBD114-24 \
    --threads "$threads" \
    --no-trim \
    --output-dir "$work/1_ont" \
    "$input"

###############################################################################
# Stage 2: Hebert F barcodes at both ends - col barcodes
###############################################################################

for file in "$work"/1_ont/*barcode*.fastq; do
    # skip ONT unclassified reads
    [[ "$file" != *unclassified* ]] || continue
    ont_barcode=${file##*_}
    ont_barcode=${ont_barcode%.fastq}
    fdir="$work/2_f/ont_$ont_barcode"

    # cutadapt_viz diagnostics for ONT demux results
    # if [ "$viz" -eq 1 ]; then
    #     python "$cat_dir/scripts/cutadapt_viz.py" --reads "$file" \
    #         --adapters "$cat_dir/assets/cutadapt_viz/adapters.yml" \
    #         --outdir "$outdir/cutadapt_info/$ont_barcode" \
    #         --html "$outdir/cutadapt_viz/$ont_barcode.html" 
    # fi

    demux_f "$file" "$fdir"

done

###############################################################################
# Stage 3: Hebert R barcodes at both ends - row barcodes
###############################################################################

for file in "$work"/2_f/*/*.fastq; do
    ## skip Hebert F unclassified reads
    # [[ "$file" != *unclassified* ]] || continue
    ont_barcode=$(basename "$(dirname "$file")")
    f_barcode=${file##*_}
    f_barcode=${f_barcode%.fastq}
    rdir="$work/3_r/${ont_barcode}_${f_barcode}"

    demux_r "$file" "$rdir"

done

###############################################################################
# Stage 4: flatten, count, compress
###############################################################################

mkdir -p "$outdir"/fastq

echo 'concatenating ONT unclassified reads'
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

echo 'flattening and trimming demultiplexed reads'
for file in "$work"/3_r/*/*.fastq; do
    ont_f_barcode=$(basename "$(dirname "$file")")
    r_barcode=${file##*_}
    r_barcode=${r_barcode%.fastq}

    if [ "$viz" -eq 1 ]; then
        # limiting cutadapt_viz to unclassified reads pre-trimming for now 
        if [[ $ont_f_barcode == *unclassified* ]] || [[ $r_barcode == *unclassified* ]]; then
            if [[ $(wc -l < "$file") -gt 0 ]]; then
                python "$cat_dir/scripts/cutadapt_viz.py" \
                    --reads "$file" --adapters "$cat_dir/assets/cutadapt_viz/adapters.yml" \
                    --outdir "$outdir/cutadapt_info/${ont_f_barcode}_${r_barcode}" \
                    --html "$outdir/cutadapt_viz/${ont_f_barcode}_${r_barcode}.html"
            fi
        fi
    fi

    ## old version - no adapter trimming
    # cp "$file" "$outdir/fastq/${ont_f_barcode}_${r_barcode}.fastq"
    
    # trim Hebert adapters while flattening the reads
    cutadapt -e 0.1 -O 25 \
        -g 'F_R=ACACTCTTTCCCTACACGACGCTCTTCCGATCT...AGATCGGAAGAGCGGTTCAGCAGGAATGCCGA' \
        --revcomp \
        --untrimmed-output "$outdir/fastq/untrimmed.${ont_f_barcode}_${r_barcode}.fastq" \
        -o "$outdir/fastq/trimmed.${ont_f_barcode}_${r_barcode}.fastq" "$file"
done

echo "saving counts to ${outdir}/demux_stats.txt and compressing demultiplexed reads"
: > "$outdir/demux_stats.txt"
for file in "$outdir"/fastq/*.fastq; do
    ont_f_r_barcode=$(basename "$file" .fastq)
    printf '%s\t%s\n' "$ont_f_r_barcode" "$(( $(wc -l < "$file") / 4 ))" \
        >> "$outdir/demux_stats.txt"
    # compress the fastq file if not keeping intermediates
    if [[ "$keep" -eq 0 ]]; then
        gzip -v "$file"
    fi
done

if [ "$keep" -eq 0 ]; then
    rm -r "$work"
fi
