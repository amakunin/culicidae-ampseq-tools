#!/usr/bin/env python3
"""Generate position-wise and adversarial Hebert barcode test reads."""

import csv
import json
import random
from pathlib import Path

from generate_reads import BASES, cassette, load_barcodes, load_flanks, reverse_complement


HERE = Path(__file__).resolve().parent
SEED = 20261209
ONT = "ATTGCTAAGGTTA" + "A" + "ACAGACGACTACAAACGGAATCGA" + "CAGCACCT"
FIELDS = [
    "read_id", "case", "orientation", "front_type", "front_barcode",
    "rear_type", "rear_barcode", "mutated_component", "mutation_count",
    "edits_json", "competitor", "front_offset", "rear_offset", "trim_front",
    "trim_rear", "flank_variant", "flank_edits_json", "replicate",
]


def single_edits(sequence):
    for pos, original in enumerate(sequence):
        for base in BASES.replace(original, ""):
            yield "substitution", sequence[:pos] + base + sequence[pos + 1:], {
                "operation": "substitution", "position": pos, "from": original, "to": base,
            }
        yield "deletion", sequence[:pos] + sequence[pos + 1:], {
            "operation": "deletion", "position": pos, "from": original, "to": "",
        }
    for pos in range(len(sequence) + 1):
        for base in BASES:
            yield "insertion", sequence[:pos] + base + sequence[pos:], {
                "operation": "insertion", "position": pos, "from": "", "to": base,
            }


def towards(source, target, positions, count):
    if count > len(positions):
        raise ValueError("Not enough differing positions for requested substitutions")
    bases = list(source)
    edits = []
    for pos in positions[:count]:
        if source[pos] == target[pos]:
            raise ValueError(f"Target base at {pos} already matches source")
        bases[pos] = target[pos]
        edits.append({"operation": "substitution", "position": pos,
                      "from": source[pos], "to": target[pos]})
    return "".join(bases), sorted(edits, key=lambda edit: edit["position"])


def hybrid_flanks(source, foreign):
    for split in (8, 16, 24):
        yield f"source_foreign_{split}", source[:split] + foreign[split:]
        yield f"foreign_source_{split}", foreign[:split] + source[split:]


def main():
    barcodes = {kind: load_barcodes(kind) for kind in ("F", "R")}
    flanks = {kind: load_flanks(kind) for kind in ("F", "R")}
    rng = random.Random(SEED)
    fastq_path = HERE / "adversarial.fastq"
    truth_path = HERE / "adversarial_truth.tsv"
    if fastq_path.exists() or truth_path.exists():
        raise FileExistsError("Adversarial outputs already exist; move them before regenerating")

    insert = "".join(rng.choices(BASES, k=420))
    empty = "".join(rng.choices(BASES, k=55))
    count = 0
    with fastq_path.open("x") as fastq, truth_path.open("x", newline="") as truth:
        writer = csv.DictWriter(truth, fieldnames=FIELDS, delimiter="\t", lineterminator="\n")
        writer.writeheader()

        def emit(case, f_name="", r_name="", f_construct=empty, r_construct=empty,
                 component="", edits=(), competitor="", flank_variant="native",
                 flank_edits=(), replicate=""):
            nonlocal count
            forward = ONT + f_construct + insert + reverse_complement(r_construct) + reverse_complement(ONT)
            for orientation, seq in (("F_R", forward), ("R_F", reverse_complement(forward))):
                count += 1
                read_id = f"adversarial-{count:08d}"
                fastq.write(f"@{read_id}\n{seq}\n+\n{'I' * len(seq)}\n")
                writer.writerow({
                    "read_id": read_id, "case": case, "orientation": orientation,
                    "front_type": "F" if f_name else "", "front_barcode": f_name,
                    "rear_type": "R" if r_name else "", "rear_barcode": r_name,
                    "mutated_component": component, "mutation_count": len(edits),
                    "edits_json": json.dumps(edits, separators=(",", ":")),
                    "competitor": competitor, "front_offset": 0, "rear_offset": 0,
                    "trim_front": 0, "trim_rear": 0, "flank_variant": flank_variant,
                    "flank_edits_json": json.dumps(flank_edits, separators=(",", ":")),
                    "replicate": replicate,
                })

        # All one-base edits, with every F/R partner represented.
        for f_name, f_seq in barcodes["F"].items():
            for r_name, r_seq in barcodes["R"].items():
                originals = {"F": cassette(flanks["F"], f_seq), "R": cassette(flanks["R"], r_seq)}
                for kind, sequence in (("F", f_seq), ("R", r_seq)):
                    for operation, altered, edit in single_edits(sequence):
                        constructs = dict(originals)
                        constructs[kind] = cassette(flanks[kind], altered)
                        emit("single_" + operation, f_name, r_name, constructs["F"],
                             constructs["R"], component=kind, edits=[edit])

        # Move each source barcode towards every other barcode in its own set.
        for kind in ("F", "R"):
            for name, sequence in barcodes[kind].items():
                for target_name, target in barcodes[kind].items():
                    if name == target_name:
                        continue
                    positions = [pos for pos, (a, b) in enumerate(zip(sequence, target)) if a != b]
                    distance = len(positions)
                    for replicate in range(3):
                        order = rng.sample(positions, distance)
                        counts = sorted(set(range(1, min(4, distance - 1) + 1)) |
                                        {distance // 2, distance // 2 + 1, distance - 1})
                        for n in counts:
                            altered, edits = towards(sequence, target, order, n)
                            construct = cassette(flanks[kind], altered)
                            kwargs = ({"f_name": name, "f_construct": construct} if kind == "F"
                                      else {"r_name": name, "r_construct": construct})
                            emit("same_set_competitor", component=kind, edits=edits,
                                 competitor=target_name, replicate=replicate, **kwargs)

        # A barcode from one set within the other set's flanks, alone in a read.
        for kind, other in (("F", "R"), ("R", "F")):
            for name, sequence in barcodes[kind].items():
                for target_name, target in barcodes[other].items():
                    positions = [pos for pos, (a, b) in enumerate(zip(sequence, target)) if a != b]
                    for n in range(5):
                        altered, edits = towards(sequence, target, positions, n)
                        construct = cassette(flanks[other], altered)
                        kwargs = ({"f_name": name, "f_construct": construct} if kind == "F"
                                  else {"r_name": name, "r_construct": construct})
                        emit("foreign_flanks", component=kind, edits=edits,
                             competitor=target_name, flank_variant="foreign", **kwargs)
                source_flank, foreign_flank = flanks[kind][1], flanks[other][1]
                for variant, hybrid in hybrid_flanks(source_flank, foreign_flank):
                    construct = cassette(flanks[kind], sequence, hybrid)
                    kwargs = ({"f_name": name, "f_construct": construct} if kind == "F"
                              else {"r_name": name, "r_construct": construct})
                    emit("hybrid_flanks", component=kind, flank_variant=variant, **kwargs)
                for replicate in range(4):
                    pos = rng.sample(range(len(foreign_flank)), 2)
                    bases = list(foreign_flank)
                    edits = []
                    for i in sorted(pos):
                        new = rng.choice(BASES.replace(bases[i], ""))
                        edits.append({"operation": "substitution", "position": i,
                                      "from": bases[i], "to": new})
                        bases[i] = new
                    construct = cassette(flanks[other], sequence, "".join(bases))
                    kwargs = ({"f_name": name, "f_construct": construct} if kind == "F"
                              else {"r_name": name, "r_construct": construct})
                    emit("damaged_foreign_flanks", component=kind, flank_variant="foreign",
                         flank_edits=edits, replicate=replicate, **kwargs)
    print(f"Wrote {count} reads to {fastq_path} and {truth_path}")


if __name__ == "__main__":
    main()
