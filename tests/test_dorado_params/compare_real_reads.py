#!/usr/bin/env python3
"""Compare barcode parameter settings on real reads without assuming truth labels."""

import argparse
import csv
import gzip
import json
import re
import shutil
import subprocess
import tempfile
from collections import Counter, defaultdict
from pathlib import Path

import run_sweep as sweep


HERE = Path(__file__).resolve().parent
CONFIGS = ((0, 5, 10), (1, 5, 10), (2, 3, 10))
ONT_NAMES = {f"{i:02}": f"barcode{i:02}" for i in range(1, 25)}


def load_fastq(path):
    reads = {}
    for read_id, sequence, quality in sweep.fastq_records(path):
        if read_id in reads:
            raise ValueError(f"Duplicate read ID {read_id} in {path}")
        reads[read_id] = (sequence, quality)
    if not reads:
        raise ValueError(f"No reads in {path}")
    return reads


def collect(directory, expected, names, recursive=False):
    paths = sorted(directory.rglob("*.fastq") if recursive else directory.glob("*.fastq"))
    if not paths:
        raise ValueError(f"No FASTQ files found in {directory}")
    calls = {}
    for path in paths:
        if path.name.endswith("_unclassified.fastq"):
            call = ""
        else:
            match = re.search(r"_barcode(\d+)\.fastq$", path.name)
            if not match or match[1] not in names:
                raise ValueError(f"Unexpected output filename: {path}")
            call = names[match[1]]
        for read_id, sequence, quality in sweep.fastq_records(path):
            if read_id in calls:
                raise ValueError(f"Duplicate output read ID: {read_id}")
            if read_id not in expected or (sequence, quality) != expected[read_id]:
                raise ValueError(f"Unexpected or modified output read {read_id} in {path}")
            calls[read_id] = call
    return calls


def run_ont(executable, reads, output, log, threads):
    output.mkdir()
    command = [executable, "demux", "--emit-fastq", "--kit-name", "SQK-NBD114-24",
               "--no-trim", "--threads", str(threads), "--output-dir", str(output), str(reads)]
    with log.open("w") as handle:
        result = subprocess.run(command, stdout=handle, stderr=subprocess.STDOUT, check=False)
    if result.returncode:
        raise RuntimeError(f"ONT demultiplexing failed with exit {result.returncode}; see {log}")


def transition(before, after):
    if before == after:
        return "unchanged"
    if not before:
        return "gained"
    if not after:
        return "lost"
    return "changed"


def length_group(length):
    if length < 500:
        return "<500"
    if length < 1000:
        return "500-999"
    return ">=1000"


def quality_group(mean):
    if mean < 15:
        return "<15"
    if mean < 20:
        return "15-<20"
    if mean < 25:
        return "20-<25"
    return ">=25"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reads", type=Path, required=True)
    parser.add_argument("--previous", type=Path, help="Previous demux output containing work/")
    parser.add_argument("--dorado", default="dorado")
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--outdir", type=Path, default=HERE / "results-real")
    args = parser.parse_args()
    if args.threads < 1:
        parser.error("--threads must be positive")
    executable = shutil.which(args.dorado)
    if not executable:
        parser.error(f"Dorado executable not found: {args.dorado}")
    reads = load_fastq(args.reads)
    version = sweep.dorado_version(executable)
    previous_dirs = {}
    if args.previous:
        previous_dirs = {kind: args.previous / "work" / stage
                         for kind, stage in (("ont", "1_ont"), ("F", "2_f"), ("R", "3_rr"))}
        for path in previous_dirs.values():
            if not path.is_dir():
                parser.error(f"Previous intermediate directory not found: {path}")

    args.outdir.mkdir(parents=True, exist_ok=False)
    input_dir = args.outdir / "inputs"
    input_dir.mkdir()
    assets = [sweep.ASSETS / f"Hebert_min_barcode_{kind}.{ext}"
              for kind in ("F", "R") for ext in ("tmol", "fasta")]
    for path in assets:
        shutil.copy2(path, input_dir / path.name)
    names = {kind: sweep.barcode_names(input_dir / f"Hebert_min_barcode_{kind}.fasta")
             for kind in ("F", "R")}
    historical = {}
    if previous_dirs:
        for kind, directory in previous_dirs.items():
            historical[kind] = collect(directory, reads, ONT_NAMES if kind == "ont" else names[kind],
                                       recursive=True)
        if historical["ont"].keys() != reads.keys():
            raise ValueError("Historical ONT output does not contain all input reads")
        previous_classified = {read_id for read_id, call in historical["ont"].items() if call}
        if historical["F"].keys() != previous_classified or historical["R"].keys() != previous_classified:
            raise ValueError("Historical F/R output does not match historical ONT-classified reads")
    manifest = {
        "dorado_executable": str(Path(executable).resolve()), "dorado_version": version,
        "threads": args.threads, "input_sha256": {str(path.resolve()): sweep.sha256(path)
                                                 for path in [args.reads, *assets]},
        "configurations": [dict(zip(sweep.SCORE_KEYS, config)) for config in CONFIGS],
        "previous": str(args.previous.resolve()) if args.previous else None,
        "previous_sha256": {str(path.resolve()): sweep.sha256(path)
                            for directory in previous_dirs.values()
                            for path in sorted(directory.rglob("*.fastq"))},
        "input_read_count": len(reads),
    }

    with tempfile.TemporaryDirectory(prefix="dorado_real_") as temporary:
        temp = Path(temporary)
        ont_dir, input_dir_ont = temp / "ont", temp / "ont_classified"
        run_ont(executable, args.reads, ont_dir, args.outdir / "ONT.log", args.threads)
        ont_calls = collect(ont_dir, reads, ONT_NAMES)
        if ont_calls.keys() != reads.keys():
            raise ValueError("ONT output does not contain all input reads")
        classified = {read_id: reads[read_id] for read_id, call in ont_calls.items() if call}
        if not classified:
            raise ValueError("No ONT-classified reads")
        input_dir_ont.mkdir()
        for path in ont_dir.glob("*.fastq"):
            if not path.name.endswith("_unclassified.fastq"):
                (input_dir_ont / path.name).symlink_to(path)
        manifest["ont_classified_read_count"] = len(classified)
        manifest["ont_unclassified_read_count"] = len(reads) - len(classified)
        (args.outdir / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
        all_calls = {}
        for config in CONFIGS:
            name = f"max{config[0]}_diff{config[1]}_sep{config[2]}"
            print(f"Running {name}", flush=True)
            result = args.outdir / name
            result.mkdir()
            for kind in ("F", "R"):
                sweep.write_arrangement(input_dir / f"Hebert_min_barcode_{kind}.tmol",
                                        result / f"{kind}.toml", config)
            f_dir, r_dir, direct_dir = temp / (name + "_F"), temp / (name + "_R"), temp / (name + "_direct")
            sweep.run_dorado(executable, input_dir / "Hebert_min_barcode_F.fasta",
                             result / "F.toml", input_dir_ont, f_dir, result / "F.log", args.threads)
            f_calls = collect(f_dir, classified, names["F"])
            if f_calls.keys() != classified.keys():
                raise ValueError(f"F output missing reads for {name}")
            sweep.run_dorado(executable, input_dir / "Hebert_min_barcode_R.fasta",
                             result / "R.toml", f_dir, r_dir, result / "R_sequential.log", args.threads)
            r_calls = collect(r_dir, classified, names["R"])
            if r_calls.keys() != classified.keys():
                raise ValueError(f"R output missing reads for {name}")
            sweep.run_dorado(executable, input_dir / "Hebert_min_barcode_R.fasta",
                             result / "R.toml", input_dir_ont, direct_dir, result / "R_direct.log", args.threads)
            direct = collect(direct_dir, classified, names["R"])
            if direct != r_calls:
                raise ValueError(f"Direct and sequential R classifications differ for {name}")
            all_calls[name] = (f_calls, r_calls)

    baseline = "max0_diff5_sep10"
    counts = defaultdict(Counter)
    historical_counts = defaultdict(Counter)
    fields = ["read_id", "ont_call", "length", "mean_phred", "length_group", "quality_group"]
    fields += [f"{config}_{kind}" for config in all_calls for kind in ("F", "R")]
    if historical:
        fields += ["previous_ont", "previous_F", "previous_R", "previous_present"]
    with gzip.open(args.outdir / "calls.tsv.gz", "wt", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for read_id, (seq, quality) in classified.items():
            if not quality:
                raise ValueError(f"Cannot calculate mean quality for empty read {read_id}")
            mean = sum(ord(char) - 33 for char in quality) / len(quality)
            row = {"read_id": read_id, "ont_call": ont_calls[read_id], "length": len(seq),
                   "mean_phred": f"{mean:.2f}", "length_group": length_group(len(seq)),
                   "quality_group": quality_group(mean)}
            base_f, base_r = (stage[read_id] for stage in all_calls[baseline])
            groups = (("overall", "all"), ("ont", ont_calls[read_id]),
                      ("length", row["length_group"]), ("quality", row["quality_group"]))
            for config, (f_calls, r_calls) in all_calls.items():
                f_call, r_call = f_calls[read_id], r_calls[read_id]
                row[f"{config}_F"], row[f"{config}_R"] = f_call, r_call
                for group, value in groups:
                    c = counts[(config, group, value)]
                    c["total"] += 1
                    c["F_classified"] += bool(f_call)
                    c["R_classified"] += bool(r_call)
                    c["both_classified"] += bool(f_call and r_call)
                    c["F_" + transition(base_f, f_call)] += 1
                    c["R_" + transition(base_r, r_call)] += 1
            if historical:
                present = read_id in historical["F"]
                row.update({"previous_ont": historical["ont"][read_id],
                            "previous_F": historical["F"].get(read_id, ""),
                            "previous_R": historical["R"].get(read_id, ""),
                            "previous_present": int(present)})
                if present:
                    for kind, before, after in (("ONT", historical["ont"][read_id], ont_calls[read_id]),
                                                ("F", historical["F"][read_id], base_f),
                                                ("R", historical["R"][read_id], base_r)):
                        historical_counts[kind][transition(before, after)] += 1
            writer.writerow(row)
    summary_fields = ["total", "F_classified", "R_classified", "both_classified"]
    summary_fields += [f"{kind}_{status}" for kind in ("F", "R")
                       for status in ("unchanged", "gained", "lost", "changed")]
    with (args.outdir / "summary.tsv").open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["config", "group", "value", *summary_fields])
        for group, values in sorted(counts.items()):
            writer.writerow([*group, *(values[field] for field in summary_fields)])
    if historical:
        comparison = {
            "shared_ont_classified": sum(historical_counts["F"].values()),
            "new_only_ont_classified": len(set(classified) - set(historical["F"])),
            "previous_only_ont_classified": len(set(historical["F"]) - set(classified)),
            "transitions_previous_to_baseline": dict(historical_counts),
        }
        (args.outdir / "historical_comparison.json").write_text(json.dumps(comparison, indent=2) + "\n")
    print(f"Finished {len(classified)} ONT-classified reads; results: {args.outdir}")


if __name__ == "__main__":
    main()
