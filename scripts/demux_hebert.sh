#!/usr/bin/env bash
# Hybrid demultiplexing: ONT kit barcodes (Dorado) followed by Sanger R
# barcodes at either read end. Requires dorado and seqtk.
set -euo pipefail
shopt -s nullglob

usage() {
    echo "Usage: $0 --input FASTQ --output-dir DIR [--dorado PATH] [--threads N] [--keep-intermediates]" >&2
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
        *) usage ;;
    esac
done
[ -n "$input" ] && [ -n "$outdir" ] || usage

for tool in "$dorado" seqtk; do
    command -v "$tool" > /dev/null || { echo "Required tool not found: $tool" >&2; exit 1; }
done
[ -f "$input" ] || { echo "Input FASTQ not found: $input" >&2; exit 1; }
for end in F R; do
    for ext in tmol fasta; do
        [ -f "$bcdir/Hebert_min_barcode_$end.$ext" ] \
            || { echo "Barcode file not found: $bcdir/Hebert_min_barcode_$end.$ext" >&2; exit 1; }
    done
done
[ ! -e "$outdir" ] || { echo "Output directory exists, terminating: $outdir" >&2; exit 1; }

work="$outdir/work"
mkdir -p "$work"

###############################################################################
# Stage 1: ONT kit demultiplex - plate barcodes
###############################################################################

"$dorado" demux \
    --emit-fastq \
    --kit-name SQK-NBD114-24 \
    --threads "$threads" \
    --output-dir "$work/1_ont" \
    "$input"

###############################################################################
# Stage 2: Hebert R barcodes at read end for two orientations - row barcodes
###############################################################################

# Hebert R demux of one FASTQ into a directory
demux_r() {
    "$dorado" demux \
        --emit-fastq \
        --barcode-arrangement "$bcdir/Hebert_min_barcode_R.tmol" \
        --kit-name Hebert \
        --barcode-sequences "$bcdir/Hebert_min_barcode_R.fasta" \
        --threads "$threads" \
        --output-dir "$2" \
        "$1"
}

for file in "$work"/1_ont/*barcode*.fastq; do
    [[ "$file" != *unclassified* ]] || continue
    barcode=${file##*_}
    barcode=${barcode%.fastq}
    rrdir="$work/2_rr/$barcode"

    demux_r "$file" "$rrdir"

    # reads without a start barcode: reverse complement and look again
    for unclass in "$rrdir"/*unclassified.fastq; do
        seqtk seq -r "$unclass" > "$rrdir/unclassified_rc.fastq"
        demux_r "$rrdir/unclassified_rc.fastq" "$work/3_rf/$barcode"
        rm "$unclass" "$rrdir/unclassified_rc.fastq"
    done
done

###############################################################################
# Stage 3: Hebert F barcodes at read end - col barcodes
# all reads from Stage 2 should have Hebert F at start of read,
# so reverse complement before and after is needed
###############################################################################

# Hebert R demux of one FASTQ into a directory
demux_f() {
    "$dorado" demux \
        --emit-fastq \
        --barcode-arrangement "$bcdir/Hebert_min_barcode_F.tmol" \
        --kit-name Hebert \
        --barcode-sequences "$bcdir/Hebert_min_barcode_F.fasta" \
        --threads "$threads" \
        --output-dir "$2" \
        "$1"
}

# concatenate rr and rf into 4_f directory
mkdir -p "$work/4_f"
for file in "$work"/2_rr/*/*.fastq "$work"/3_rf/*/*.fastq; do
    ont_barcode=$(basename "$(dirname "$file")")
    r_barcode=${file##*_}
    r_barcode=${r_barcode%.fastq}
    cat "$file" >> "$work/4_f/ont_${ont_barcode}_${r_barcode}.fastq"
done

for file in "$work/4_f"/*.fastq; do
    ont_r_barcode=$(basename "$file" .fastq)
    seqtk seq -r "$file" > "$file"_rc.fastq
    demux_f "$file"_rc.fastq "$work/4_f/$ont_r_barcode"
done

###############################################################################
# Stage 4: flatten, count, compress
###############################################################################

echo 'concatenating ONT unclassified reads'
: > "$outdir/unclassified.fastq"
for file in "$work"/1_ont/*unclassified.fastq; do
    cat "$file" >> "$outdir/unclassified.fastq"
done

for file in "$work/4_f"/*/*.fastq; do
    ont_r_barcode=$(basename "$(dirname "$file")")
    f_barcode=${file##*_}
    f_barcode=${f_barcode%.fastq}
    cp -v "$file" "$outdir/${ont_r_barcode}_${f_barcode}.fastq"
done

: > "$outdir/demux_stats.txt"
for file in "$outdir"/*.fastq; do
    printf '%s\t%s\n' "$(basename "$file" .fastq)" "$(( $(wc -l < "$file") / 4 ))" \
        >> "$outdir/demux_stats.txt"
    # gzip -v "$file"
done

if [ "$keep" -eq 0 ]; then
    rm -r "$work"
fi
