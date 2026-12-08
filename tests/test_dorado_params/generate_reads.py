#!/usr/bin/env python3
"""Generate labelled synthetic reads for Hebert barcode scoring experiments."""

import csv
import json
import random
from pathlib import Path

import tomli


HERE = Path(__file__).resolve().parent
BARCODES = HERE.parent.parent / "assets" / "barcodes"
BASES = "ACGT"
SEED = 20261208
COMPLEMENT = str.maketrans("ACGT", "TGCA")


def reverse_complement(sequence):
    return sequence.translate(COMPLEMENT)[::-1]


def load_barcodes(kind):
    path = BARCODES / f"Hebert_min_barcode_{kind}.fasta"
    records = {}
    name = None
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            name = line[1:]
            if name in records:
                raise ValueError(f"Duplicate barcode {name} in {path}")
            records[name] = ""
        elif name is None:
            raise ValueError(f"Sequence before FASTA header in {path}")
        else:
            records[name] += line.strip().upper()
    if not records or any(len(seq) != 16 or set(seq) - set(BASES) for seq in records.values()):
        raise ValueError(f"Expected nonempty 16-base ACGT barcodes in {path}")
    return records


def load_flanks(kind):
    path = BARCODES / f"Hebert_min_barcode_{kind}.tmol"
    with path.open("rb") as handle:
        arrangement = tomli.load(handle)["arrangement"]
    if (arrangement["mask1_front"], arrangement["mask1_rear"]) != (
        arrangement["mask2_front"], arrangement["mask2_rear"]
    ):
        raise ValueError(f"Front and rear masks differ in {path}")
    return arrangement["mask1_front"], arrangement["mask1_rear"]


def mutate(sequence, operation, count, rng):
    positions = sorted(rng.sample(range(len(sequence)), count), reverse=True)
    edits = []
    for pos in positions:
        old = sequence[pos]
        if operation == "substitution":
            new = rng.choice(BASES.replace(old, ""))
            sequence = sequence[:pos] + new + sequence[pos + 1:]
        elif operation == "deletion":
            new = ""
            sequence = sequence[:pos] + sequence[pos + 1:]
        elif operation == "insertion":
            old = ""
            new = rng.choice(BASES)
            sequence = sequence[:pos] + new + sequence[pos:]
        else:
            raise ValueError(f"Unknown mutation operation: {operation}")
        edits.append({"operation": operation, "position": pos, "from": old, "to": new})
    return sequence, sorted(edits, key=lambda edit: edit["position"])


def mutate_towards(sequence, competitors, count, reverse):
    candidates = [
        (sum(a != b for a, b in zip(sequence, target)), name, target)
        for name, raw in competitors.items()
        for target in [reverse_complement(raw) if reverse else raw]
    ]
    _, name, target = min(candidates)
    positions = [pos for pos, (a, b) in enumerate(zip(sequence, target)) if a != b]
    if len(positions) < count:
        raise ValueError(f"Competitor {name} is too close for {count} substitutions")
    edits = [
        {"operation": "substitution", "position": pos, "from": sequence[pos], "to": target[pos]}
        for pos in positions[:count]
    ]
    bases = list(sequence)
    for edit in edits:
        bases[edit["position"]] = edit["to"]
    return "".join(bases), name, edits


def cassette(flanks, barcode, rear_flank=None):
    return flanks[0] + barcode + (rear_flank if rear_flank is not None else flanks[1])


def main():
    f_barcodes = load_barcodes("F")
    r_barcodes = load_barcodes("R")
    f_flanks = load_flanks("F")
    r_flanks = load_flanks("R")
    rng = random.Random(SEED)
    ont = "ATTGCTAAGGTTA" + "A" + "ACAGACGACTACAAACGGAATCGA" + "CAGCACCT"
    fastq_path = HERE / "synthetic.fastq"
    truth_path = HERE / "truth.tsv"
    if fastq_path.exists() or truth_path.exists():
        raise FileExistsError("synthetic.fastq or truth.tsv already exists; move them before regenerating")

    fields = [
        "read_id", "case", "orientation", "front_type", "front_barcode",
        "rear_type", "rear_barcode", "mutated_component", "mutation_count",
        "edits_json", "competitor", "front_offset", "rear_offset", "trim_front",
        "trim_rear",
    ]
    count = 0
    with fastq_path.open("x") as fastq, truth_path.open("x", newline="") as truth:
        writer = csv.DictWriter(truth, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for f_name, f_seq in f_barcodes.items():
            for r_name, r_seq in r_barcodes.items():
                insert = "".join(rng.choices(BASES, k=420))
                f_original = cassette(f_flanks, f_seq)
                r_original = cassette(r_flanks, r_seq)

                def emit(case, front=f_original, rear=r_original, front_type="F",
                         front_name=f_name, rear_type="R", rear_name=r_name,
                         component="", edits=None, competitor="", front_offset=0,
                         rear_offset=0, trim_front=0, trim_rear=0):
                    nonlocal count
                    edits = edits or []
                    front_pad = "".join(rng.choices(BASES, k=front_offset))
                    rear_pad = "".join(rng.choices(BASES, k=rear_offset))
                    forward = (front_pad + ont + front + insert +
                               reverse_complement(rear) + reverse_complement(ont) + rear_pad)
                    end = len(forward) - trim_rear if trim_rear else len(forward)
                    forward = forward[trim_front:end]
                    for orientation, seq in (("F_R", forward), ("R_F", reverse_complement(forward))):
                        count += 1
                        read_id = f"synthetic-{count:08d}"
                        fastq.write(f"@{read_id}\n{seq}\n+\n{'I' * len(seq)}\n")
                        writer.writerow({
                            "read_id": read_id, "case": case, "orientation": orientation,
                            "front_type": front_type, "front_barcode": front_name,
                            "rear_type": rear_type, "rear_barcode": rear_name,
                            "mutated_component": component, "mutation_count": len(edits),
                            "edits_json": json.dumps(edits, separators=(",", ":")),
                            "competitor": competitor, "front_offset": front_offset,
                            "rear_offset": rear_offset, "trim_front": trim_front,
                            "trim_rear": trim_rear,
                        })

                emit("exact")
                for component, sequence, flanks in (("F", f_seq, f_flanks), ("R", r_seq, r_flanks)):
                    for operation in ("substitution", "insertion", "deletion"):
                        for n in range(1, 5):
                            altered, edits = mutate(sequence, operation, n, rng)
                            kwargs = {"front": cassette(flanks, altered)} if component == "F" else {
                                "rear": cassette(flanks, altered)
                            }
                            emit(f"barcode_{operation}_{n}", component=component, edits=edits, **kwargs)
                    for reverse in (False, True):
                        other = r_barcodes if component == "F" else f_barcodes
                        for n in range(1, 5):
                            altered, name, edits = mutate_towards(sequence, other, n, reverse)
                            kwargs = {"front": cassette(flanks, altered)} if component == "F" else {
                                "rear": cassette(flanks, altered)
                            }
                            emit("towards_cross_set_rc" if reverse else "towards_cross_set",
                                 component=component, edits=edits, competitor=name, **kwargs)
                    altered_flank, edits = mutate(flanks[1], "substitution", 2, rng)
                    kwargs = {"front": cassette(flanks, sequence, altered_flank)} if component == "F" else {
                        "rear": cassette(flanks, sequence, altered_flank)
                    }
                    emit("flank_substitution_2", component=f"{component}_rear_flank",
                         edits=edits, **kwargs)
                for n in range(1, 5):
                    altered_f, f_edits = mutate(f_seq, "substitution", n, rng)
                    altered_r, r_edits = mutate(r_seq, "substitution", n, rng)
                    edits = [{"component": "F", **edit} for edit in f_edits]
                    edits += [{"component": "R", **edit} for edit in r_edits]
                    emit("both_barcode_substitutions", front=cassette(f_flanks, altered_f),
                         rear=cassette(r_flanks, altered_r), component="F,R", edits=edits)

                empty_f = "".join(rng.choices(BASES, k=len(f_original)))
                empty_r = "".join(rng.choices(BASES, k=len(r_original)))
                emit("F_only", rear=empty_r, rear_type="", rear_name="")
                emit("R_only", front=empty_f, front_type="", front_name="")
                emit("neither", front=empty_f, rear=empty_r, front_type="", front_name="",
                     rear_type="", rear_name="")
                other_f_name = list(f_barcodes)[(list(f_barcodes).index(f_name) + 1) % len(f_barcodes)]
                other_r_name = list(r_barcodes)[(list(r_barcodes).index(r_name) + 1) % len(r_barcodes)]
                emit("conflicting_F_ends", rear=cassette(f_flanks, f_barcodes[other_f_name]),
                     rear_type="F", rear_name=other_f_name)
                emit("conflicting_R_ends", front=cassette(r_flanks, r_barcodes[other_r_name]),
                     front_type="R", front_name=other_r_name)
                emit("offset_front", front_offset=80)
                emit("offset_rear", rear_offset=80)
                emit("truncated_front", trim_front=60)
                emit("truncated_rear", trim_rear=60)
    print(f"Wrote {count} reads to {fastq_path} and {truth_path}")


if __name__ == "__main__":
    main()
