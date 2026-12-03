#!/usr/bin/env python3
"""Visualise independent cutadapt searches on a subset of FASTQ reads."""

import argparse
from collections import deque
from dataclasses import asdict, dataclass
import gzip
import itertools
import json
import os
from pathlib import Path
import re
import shlex
import subprocess
import sys
import tempfile

import yaml

try:
    import dnaio
except ImportError:
    dnaio = None


@dataclass(frozen=True)
class Target:
    name: str
    args: tuple[str, ...]
    color: str | None = None


@dataclass(frozen=True)
class Read:
    idx: int
    clean_id: str
    orig_id: str
    header: str
    seq: str


@dataclass(frozen=True)
class Match:
    clean_id: str
    target: str
    adapter_name: str
    start: int
    end: int
    errors: int
    strand: str
    matched_seq: str


class UniqueKeyLoader(yaml.SafeLoader):
    def construct_mapping(self, node, deep=False):
        self.flatten_mapping(node)
        mapping = {}
        for key_node, value_node in node.value:
            key = self.construct_object(key_node, deep=deep)
            try:
                duplicate = key in mapping
            except TypeError as exc:
                raise ValueError(f"Unhashable YAML key at line {key_node.start_mark.line + 1}") from exc
            if duplicate:
                raise ValueError(f"Duplicate YAML key {key!r} at line {key_node.start_mark.line + 1}")
            mapping[key] = self.construct_object(value_node, deep=deep)
        return mapping


RESERVED_LONG = ("--action", "--info-file", "--output", "--paired-output", "--cores")
RESERVED_SHORT = ("-o", "-p", "-j", "-A", "-G", "-B")
PRETRIM_LONG = ("--cut", "--quality-cutoff", "--nextseq-trim")
PRETRIM_SHORT = ("-u", "-q")


def is_option(arg: str, short_options: tuple[str, ...], long_options: tuple[str, ...]) -> bool:
    if arg == "--":
        return True
    if arg.startswith("--"):
        option = arg.split("=", 1)[0]
        return any(long.startswith(option) for long in long_options)
    if arg.startswith("-"):
        for char in arg[1:]:
            if f"-{char}" in short_options:
                return True
            if char not in "NzZ":
                break
    return False


def load_adapter_config(path: Path) -> list[Target]:
    with path.open(encoding="utf-8") as handle:
        config = yaml.load(handle, Loader=UniqueKeyLoader)
    if not isinstance(config, dict) or not config:
        raise ValueError("Adapter YAML must be a non-empty mapping of target names to arguments")
    targets = []
    for name, entry in config.items():
        if not isinstance(name, str) or not re.fullmatch(r"[A-Za-z0-9_.-]+", name):
            raise ValueError(f"Invalid target name {name!r}; use only letters, digits, _, ., and -")
        color = None
        if isinstance(entry, dict):
            unknown = set(entry) - {"args", "color"}
            if unknown:
                raise ValueError(f"Target {name!r} has unknown fields: {unknown!r}")
            color = entry.get("color")
            if color is not None and (
                not isinstance(color, str) or not re.fullmatch(r"#[0-9a-fA-F]{3}(?:[0-9a-fA-F]{3})?", color)
            ):
                raise ValueError(f"Target {name!r}: color must be a hex color such as #d62728")
            entry = entry.get("args")
        if not isinstance(entry, str) or not entry.strip():
            raise ValueError(f"Target {name!r}: args must be a non-empty string")
        try:
            args = shlex.split(entry)
        except ValueError as exc:
            raise ValueError(f"Target {name!r}: invalid arguments: {exc}") from exc
        for arg in args:
            if is_option(arg, RESERVED_SHORT, RESERVED_LONG):
                raise ValueError(f"Target {name!r}: reserved cutadapt option {arg!r}")
            if is_option(arg, PRETRIM_SHORT, PRETRIM_LONG):
                raise ValueError(f"Target {name!r}: pre-trimming option {arg!r}: "
                                 "read-modifying options are not supported")
        targets.append(Target(name, tuple(args), color))
    return targets


def _fallback_fastq(handle):
    """Read FASTQ records, including wrapped sequence and quality lines."""
    while True:
        header = handle.readline()
        if not header:
            return
        if not header.startswith(b"@"):
            raise ValueError("Invalid FASTQ: expected a header starting with @")
        sequence = bytearray()
        while True:
            line = handle.readline()
            if not line:
                raise ValueError("Invalid FASTQ: missing + line")
            if line.startswith(b"+"):
                break
            sequence.extend(line.rstrip(b"\r\n"))
        quality = bytearray()
        while True:
            line = handle.readline()
            if not line:
                raise ValueError("Invalid FASTQ: truncated qualities")
            quality.extend(line.rstrip(b"\r\n"))
            if len(quality) >= len(sequence):
                break
        if len(quality) != len(sequence):
            raise ValueError("Invalid FASTQ: sequence and quality lengths differ")
        yield header[1:].rstrip(b"\r\n").decode("utf-8"), sequence.decode("ascii"), quality.decode("ascii")


def write_subset_fastq(path: Path, n: int, subset: Path) -> list[Read]:
    reads = []
    with path.open("rb") as raw:
        magic = raw.read(2)
        raw.seek(0)
        with (gzip.GzipFile(fileobj=raw) if magic == b"\x1f\x8b" else raw) as handle:
            if dnaio is not None:
                try:
                    with dnaio.open(handle, fileformat="fastq") as reader:
                        records = ((record.name, record.sequence, record.qualities) for record in reader)
                        _write_records(records, n, subset, reads)
                except dnaio.exceptions.FileFormatError as exc:
                    raise ValueError(f"Invalid FASTQ: {exc}") from exc
            else:
                _write_records(_fallback_fastq(handle), n, subset, reads)
    return reads


def _write_records(records, n: int, subset: Path, reads: list[Read]) -> None:
    with subset.open("w", encoding="ascii", newline="\n") as output:
        for idx, (header, sequence, quality) in enumerate(itertools.islice(records, n), 1):
            if not header.split():
                raise ValueError(f"Invalid FASTQ: read {idx} has an empty name")
            clean_id = f"r{idx:05d}"
            reads.append(Read(idx, clean_id, header.split()[0], header, sequence))
            output.write(f"@{clean_id}\n{sequence}\n+\n{quality}\n")


def run_cutadapt(target: Target, fastq: Path, outdir: Path, threads: int, exe: str) -> Path:
    info = outdir / f"{target.name}.info.tsv"
    log = outdir / f"{target.name}.cutadapt.log"
    command = [exe, *target.args, "--action=none", f"--info-file={info}",
               "-o", os.devnull, "-j", str(threads), str(fastq)]
    with log.open("x", encoding="utf-8") as output:
        result = subprocess.run(command, stdout=output, stderr=subprocess.STDOUT, check=False)
    if result.returncode:
        with log.open(encoding="utf-8", errors="replace") as handle:
            tail = "".join(deque(handle, maxlen=20))
        raise RuntimeError(f"cutadapt failed for {target.name!r} (exit {result.returncode}); "
                           f"log: {log}\n{tail}")
    if not info.is_file():
        raise RuntimeError(f"cutadapt did not create the info file for {target.name!r}: {info}")
    return info


def reverse_complement(sequence: str) -> str:
    return sequence.translate(str.maketrans(
        "ACGTRYMKBDHVSWNacgtrymkbdhvswn",
        "TGCAYRKMVHDBSWNtgcayrkmvhdbswn",
    ))[::-1]


def parse_info_file(path: Path, target: Target, reads_by_id: dict[str, Read]) -> list[Match]:
    matches = []
    seen = set()
    linked_front_ends = set()
    with path.open(encoding="utf-8") as handle:
        for line_num, line in enumerate(handle, 1):
            row = line.rstrip("\r\n").split("\t")
            context = f"{path}:{line_num}"
            if len(row) < 4:
                raise ValueError(f"{context}: malformed cutadapt info row")
            is_rc = row[0].endswith(" rc")
            clean_id = row[0][:-3] if is_rc else row[0]
            if clean_id not in reads_by_id:
                raise ValueError(f"{context}: unknown read name {row[0]!r}; "
                                 "read-renaming options are not supported")
            read = reads_by_id[clean_id]
            seen.add(clean_id)
            try:
                errors = int(row[1])
            except ValueError as exc:
                raise ValueError(f"{context}: invalid error count {row[1]!r}") from exc
            if errors == -1:
                if len(row) != 4 or is_rc or row[2].upper() != read.seq.upper():
                    raise ValueError(f"{context}: unmatched read differs from input")
                continue
            if errors < 0 or len(row) not in (11, 12):
                raise ValueError(f"{context}: malformed matched info row")
            if len(row) == 12 and row[11] not in (("1",) if is_rc else ("", "0")):
                raise ValueError(f"{context}: inconsistent reverse-complement flag")
            if is_rc and len(row) != 12:
                raise ValueError(f"{context}: missing reverse-complement flag")
            try:
                start, end = int(row[2]), int(row[3])
            except ValueError as exc:
                raise ValueError(f"{context}: invalid match coordinates") from exc
            oriented_seq = reverse_complement(read.seq) if is_rc else read.seq
            if not (0 <= start <= end <= len(oriented_seq)):
                raise ValueError(f"{context}: match coordinates outside the input read")
            fragment = row[4] + row[5] + row[6]
            offset = 0
            if fragment.upper() != oriented_seq.upper():
                # Cutadapt reports the second linked adapter relative to the suffix after the first.
                offset = len(oriented_seq) - len(fragment)
                front_name = row[7][:-2] + ";1" if row[7].endswith(";2") else None
                if (offset <= 0 or not oriented_seq.upper().endswith(fragment.upper()) or
                    (clean_id, front_name, is_rc, offset) not in linked_front_ends):
                    raise ValueError(f"{context}: info sequence differs from the input read; "
                                     "read-modifying options are not supported")
            if not (0 <= start <= end <= len(fragment)):
                raise ValueError(f"{context}: match coordinates outside the input read")
            if fragment[start:end].upper() != row[5].upper():
                raise ValueError(f"{context}: info sequence or coordinates differ from the input read; "
                                 "read-modifying options are not supported")
            start += offset
            end += offset
            if row[7].endswith(";1"):
                linked_front_ends.add((clean_id, row[7], is_rc, end))
            if is_rc:
                start, end = len(read.seq) - end, len(read.seq) - start
            matches.append(Match(clean_id, target.name, row[7], start, end, errors,
                                 "-" if is_rc else "+", row[5]))
    missing = set(reads_by_id) - seen
    if missing:
        raise ValueError(f"{path}: missing info rows for {len(missing)} input reads; "
                         "read-filtering options may not be supported")
    return matches


def cutadapt_version(exe: str) -> str:
    result = subprocess.run([exe, "--version"], text=True, capture_output=True, check=False)
    if result.returncode:
        raise RuntimeError(f"Could not determine cutadapt version (exit {result.returncode}): "
                           f"{result.stderr.strip()}")
    version = result.stdout.strip()
    if not version:
        raise RuntimeError("cutadapt --version returned no version")
    return version


def render_html(reads: list[Read], targets: list[Target], matches: list[Match],
                input_path: Path, version: str, out_path: Path) -> None:
    data = {
        "input": str(input_path),
        "version": version,
        "reads": [asdict(read) for read in reads],
        "targets": [{"name": t.name, "args": shlex.join(t.args), "color": t.color} for t in targets],
        "matches": [asdict(match) for match in matches],
    }
    payload = json.dumps(data, ensure_ascii=True).replace("<", "\\u003c").replace(">", "\\u003e").replace("&", "\\u0026")
    template = (Path(__file__).resolve().parent.parent / "assets" / "cutadapt_viz" / "cutadapt_viz.html").read_text(encoding="utf-8")
    with out_path.open("x", encoding="utf-8") as handle:
        handle.write(template.replace("__CUTADAPT_VIZ_DATA__", payload))


def positive_int(value: str) -> int:
    try:
        number = int(value)
        if number > 0:
            return number
    except ValueError:
        pass
    raise argparse.ArgumentTypeError("must be a positive integer")


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("-i", "--reads", type=Path, required=True, help="Input FASTQ (plain or gzip)")
    parser.add_argument("-a", "--adapters", type=Path, required=True, help="Adapter YAML")
    parser.add_argument("-o", "--html", type=Path, required=True, help="Output HTML report")
    parser.add_argument("--max-reads", type=positive_int, default=100, help="First N reads (default: 100)")
    parser.add_argument("--outdir", type=Path, help="Directory for info TSVs and logs (default: HTML directory)")
    parser.add_argument("-j", "--threads", type=positive_int, default=1, help="Cores per cutadapt run")
    parser.add_argument("--cutadapt", default="cutadapt", help="Path to cutadapt executable")
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    try:
        targets = load_adapter_config(args.adapters)
        outdir = args.outdir if args.outdir is not None else args.html.parent
        outdir.mkdir(parents=True, exist_ok=True)
        args.html.parent.mkdir(parents=True, exist_ok=True)
        if args.html.exists() or args.html.is_symlink():
            raise FileExistsError(f"Output already exists: {args.html}")
        for target in targets:
            for suffix in (".info.tsv", ".cutadapt.log"):
                path = outdir / f"{target.name}{suffix}"
                if path.resolve() == args.html.resolve():
                    raise ValueError(f"HTML path conflicts with cutadapt output: {path}")
                if path.exists() or path.is_symlink():
                    raise FileExistsError(f"Output already exists: {path}")
        version = cutadapt_version(args.cutadapt)
        with tempfile.TemporaryDirectory(prefix="cutadapt_viz_") as tempdir:
            subset = Path(tempdir) / "subset.fastq"
            reads = write_subset_fastq(args.reads, args.max_reads, subset)
            if not reads:
                raise ValueError("Input FASTQ contains no reads")
            reads_by_id = {read.clean_id: read for read in reads}
            matches = []
            for target in targets:
                info = run_cutadapt(target, subset, outdir, args.threads, args.cutadapt)
                matches.extend(parse_info_file(info, target, reads_by_id))
                print(f"{target.name}: {info}")
            render_html(reads, targets, matches, args.reads, version, args.html)
        print(f"Processed {len(reads)} reads. Report: {args.html}")
    except (OSError, ValueError, RuntimeError, yaml.YAMLError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
