#!/usr/bin/env python3
"""Evaluate Dorado barcode scoring against the labelled synthetic reads."""

import argparse
import csv
import gzip
import hashlib
import itertools
import json
import re
import shutil
import subprocess
import tempfile
from collections import Counter, defaultdict
from pathlib import Path


HERE = Path(__file__).resolve().parent
ASSETS = HERE.parent.parent / "assets" / "barcodes"
SCORE_KEYS = ("max_barcode_penalty", "min_barcode_penalty_dist", "min_separation_only_dist")
TRUTH_GROUPS = ("case", "orientation", "mutated_component", "mutation_count")


def int_list(value):
    try:
        values = [int(item) for item in value.split(",")]
    except ValueError as exc:
        raise argparse.ArgumentTypeError("Expected comma-separated nonnegative integers") from exc
    if not values or any(item < 0 for item in values) or len(values) != len(set(values)):
        raise argparse.ArgumentTypeError("Expected distinct nonnegative integers")
    return values


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def fastq_records(path):
    with path.open() as handle:
        while header := handle.readline():
            seq, plus, quality = (handle.readline().rstrip("\r\n") for _ in range(3))
            if not header.startswith("@") or not plus.startswith("+") or len(seq) != len(quality):
                raise ValueError(f"Invalid FASTQ record in {path}: {header.strip()}")
            yield header[1:].split()[0], seq, quality


def load_inputs(fastq, truth):
    reads = {}
    for read_id, seq, qual in fastq_records(fastq):
        if read_id in reads:
            raise ValueError(f"Duplicate input read ID: {read_id}")
        reads[read_id] = (seq, qual)
    labels = {}
    with truth.open(newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            read_id = row["read_id"]
            if read_id in labels:
                raise ValueError(f"Duplicate truth read ID: {read_id}")
            labels[read_id] = row
    if not reads or reads.keys() != labels.keys():
        raise ValueError("FASTQ and truth must contain the same nonempty set of read IDs")
    return reads, labels


def barcode_names(path):
    names = {}
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            name = line[1:].strip()
            match = re.fullmatch(r"Hebert_[FR]_bc(\d+)", name)
            if not match or match[1] in names:
                raise ValueError(f"Unexpected or duplicate barcode name {name!r} in {path}")
            names[match[1]] = name
    if not names:
        raise ValueError(f"No barcodes in {path}")
    return names


def write_arrangement(source, dest, params):
    text = source.read_text()
    for key, value in zip(SCORE_KEYS, params):
        text, count = re.subn(rf"(?m)^{key}\s*=.*$", f"{key} = {value}", text)
        if count != 1:
            raise ValueError(f"Expected exactly one {key} in {source}, found {count}")
    dest.write_text(text)


def run_dorado(executable, sequences, arrangement, source, output, log, threads):
    output.mkdir()
    command = [
        executable, "demux", "--emit-fastq", "--barcode-arrangement", str(arrangement),
        "--barcode-sequences", str(sequences),
        "--kit-name", "Hebert", "--no-trim", "--threads", str(threads),
        "--output-dir", str(output), str(source),
    ]
    with log.open("w") as handle:
        result = subprocess.run(command, stdout=handle, stderr=subprocess.STDOUT, check=False)
    if result.returncode:
        raise RuntimeError(f"Dorado exited {result.returncode}; see {log}")


def read_calls(directory, expected_reads, names):
    calls = {}
    paths = sorted(directory.glob("*.fastq"))
    if not paths:
        raise ValueError(f"No FASTQ output in {directory}")
    for path in paths:
        if path.name.endswith("_unclassified.fastq"):
            call = ""
        else:
            match = re.search(r"_barcode(\d+)\.fastq$", path.name)
            if not match or match[1] not in names:
                raise ValueError(f"Unexpected Dorado output filename: {path}")
            call = names[match[1]]
        for read_id, seq, quality in fastq_records(path):
            if read_id in calls:
                raise ValueError(f"Duplicate Dorado output read ID: {read_id}")
            if read_id not in expected_reads or (seq, quality) != expected_reads[read_id]:
                raise ValueError(f"Unexpected or modified output read {read_id} in {path}")
            calls[read_id] = call
    if calls.keys() != expected_reads.keys():
        raise ValueError(f"Dorado output in {directory} does not contain all input reads")
    return calls


def stage_status(row, kind, call):
    targets = [
        row[f"{end}_barcode"] for end in ("front", "rear")
        if row[f"{end}_type"] == kind
    ]
    if len(targets) > 1:
        return "conflicting_classified" if call else "conflicting_unclassified"
    if not targets:
        if not call:
            return "true_negative"
        other = "R" if kind == "F" else "F"
        return "false_positive_other_set_present" if other in (
            row["front_type"], row["rear_type"]
        ) else "false_positive_no_set"
    if not call:
        return "unclassified"
    return "correct" if call == targets[0] else "wrong"


def pair_status(f_status, r_status):
    unique = {"correct", "wrong", "unclassified"}
    if f_status not in unique or r_status not in unique:
        return "not_applicable"
    if "unclassified" in (f_status, r_status):
        return "incomplete"
    if "wrong" in (f_status, r_status):
        return "wrong"
    return "correct"


def dorado_version(executable):
    result = subprocess.run([executable, "--version"], capture_output=True, text=True, check=True)
    match = re.search(r"(?m)^\s*v?(\d+\.\d+\.\d+(?:[.+-][0-9A-Za-z.-]+)?)\s*$",
                      result.stdout + "\n" + result.stderr)
    if not match:
        raise ValueError(f"Could not determine Dorado version from --version output: "
                         f"{result.stdout!r} {result.stderr!r}")
    return match[1]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dorado", default="dorado", help="Dorado executable")
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--reads", type=Path, default=HERE / "synthetic.fastq")
    parser.add_argument("--truth", type=Path, default=HERE / "truth.tsv")
    parser.add_argument("--outdir", type=Path, default=HERE / "results")
    parser.add_argument("--max-penalties", type=int_list, default=[0, 1, 2, 3])
    parser.add_argument("--min-differences", type=int_list, default=[3, 5, 7])
    parser.add_argument("--separation-only", type=int_list, default=[6, 10, 20])
    args = parser.parse_args()
    if args.threads < 1:
        parser.error("--threads must be positive")
    executable = shutil.which(args.dorado)
    if not executable:
        parser.error(f"Dorado executable not found: {args.dorado}")
    reads, labels = load_inputs(args.reads, args.truth)
    files = [args.reads, args.truth] + [
        ASSETS / f"Hebert_min_barcode_{kind}.{ext}"
        for kind in ("F", "R") for ext in ("tmol", "fasta")
    ]
    version = dorado_version(executable)
    args.outdir.mkdir(parents=True, exist_ok=False)
    input_dir = args.outdir / "inputs"
    input_dir.mkdir()
    for path in files[2:]:
        shutil.copy2(path, input_dir / path.name)
    names = {kind: barcode_names(input_dir / f"Hebert_min_barcode_{kind}.fasta")
             for kind in ("F", "R")}
    (args.outdir / "manifest.json").write_text(json.dumps({
        "dorado_executable": str(Path(executable).resolve()),
        "dorado_version": version,
        "threads": args.threads,
        "input_sha256": {str(path.resolve()): sha256(path) for path in files},
        "max_penalties": args.max_penalties,
        "min_differences": args.min_differences,
        "separation_only": args.separation_only,
        "read_count": len(reads),
    }, indent=2) + "\n")
    summary = defaultdict(Counter)
    configs = list(itertools.product(args.max_penalties, args.min_differences, args.separation_only))
    for index, params in enumerate(configs, 1):
        name = f"max{params[0]}_diff{params[1]}_sep{params[2]}"
        result_dir = args.outdir / name
        result_dir.mkdir()
        print(f"[{index}/{len(configs)}] {name}", flush=True)
        for kind in ("F", "R"):
            write_arrangement(input_dir / f"Hebert_min_barcode_{kind}.tmol",
                              result_dir / f"{kind}.toml", params)
        with tempfile.TemporaryDirectory(prefix="dorado_sweep_") as temporary:
            temp = Path(temporary)
            f_dir, r_dir, direct_dir = temp / "F", temp / "R", temp / "R_direct"
            f_sequences = input_dir / "Hebert_min_barcode_F.fasta"
            r_sequences = input_dir / "Hebert_min_barcode_R.fasta"
            run_dorado(executable, f_sequences, result_dir / "F.toml", args.reads, f_dir,
                       result_dir / "F.log", args.threads)
            f_calls = read_calls(f_dir, reads, names["F"])
            run_dorado(executable, r_sequences, result_dir / "R.toml", f_dir, r_dir,
                       result_dir / "R_sequential.log", args.threads)
            r_calls = read_calls(r_dir, reads, names["R"])
            run_dorado(executable, r_sequences, result_dir / "R.toml", args.reads, direct_dir,
                       result_dir / "R_direct.log", args.threads)
            direct_calls = read_calls(direct_dir, reads, names["R"])
            differences = [read_id for read_id in reads if r_calls[read_id] != direct_calls[read_id]]
            if differences:
                raise ValueError(f"Sequential and direct R calls differ for {len(differences)} reads; "
                                 f"first: {differences[0]}")
        with gzip.open(result_dir / "calls.tsv.gz", "wt", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(next(iter(labels.values()))) +
                                    ["f_call", "f_status", "r_call", "r_status", "pair_status"],
                                    delimiter="\t", lineterminator="\n")
            writer.writeheader()
            for read_id, row in labels.items():
                f_call, r_call = f_calls[read_id], r_calls[read_id]
                f_status = stage_status(row, "F", f_call)
                r_status = stage_status(row, "R", r_call)
                pair = pair_status(f_status, r_status)
                writer.writerow({**row, "f_call": f_call, "f_status": f_status,
                                 "r_call": r_call, "r_status": r_status, "pair_status": pair})
                group = (name, *params, *(row[key] for key in TRUTH_GROUPS))
                summary[group]["total"] += 1
                summary[group]["F_" + f_status] += 1
                summary[group]["R_" + r_status] += 1
                summary[group]["pair_" + pair] += 1
    columns = [
        "total",
        *[f"{kind}_{status}" for kind in ("F", "R") for status in (
            "correct", "wrong", "unclassified", "true_negative",
            "false_positive_other_set_present", "false_positive_no_set",
            "conflicting_classified", "conflicting_unclassified",
        )],
        "pair_correct", "pair_wrong", "pair_incomplete", "pair_not_applicable",
    ]
    with (args.outdir / "summary.tsv").open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["config", *SCORE_KEYS, *TRUTH_GROUPS, *columns])
        for group, counts in sorted(summary.items()):
            writer.writerow([*group, *(counts[column] for column in columns)])
    print(f"Completed {len(configs)} configurations; summary: {args.outdir / 'summary.tsv'}")


if __name__ == "__main__":
    main()
