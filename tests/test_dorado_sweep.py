import importlib.util
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest import mock


SCRIPT = Path(__file__).resolve().parent / "test_dorado_params" / "run_sweep.py"
spec = importlib.util.spec_from_file_location("dorado_sweep", SCRIPT)
sweep = importlib.util.module_from_spec(spec)
spec.loader.exec_module(sweep)
sys.path.insert(0, str(SCRIPT.parent))
import generate_adversarial_reads as adversarial
import compare_real_reads as real_reads


class DoradoSweepTests(unittest.TestCase):
    def test_real_call_transitions(self):
        self.assertEqual(real_reads.transition("", ""), "unchanged")
        self.assertEqual(real_reads.transition("", "F01"), "gained")
        self.assertEqual(real_reads.transition("F01", ""), "lost")
        self.assertEqual(real_reads.transition("F01", "F02"), "changed")
        self.assertEqual(real_reads.transition("F01", "F01"), "unchanged")

    def test_single_edits_cover_all_positions_and_bases(self):
        sequence = "ACGT"
        variants = list(adversarial.single_edits(sequence))
        self.assertEqual(len(variants), 4 * 3 + 4 + 5 * 4)
        for operation, altered, edit in variants:
            pos = edit["position"]
            self.assertEqual(altered, sequence[:pos] + edit["to"] +
                             sequence[pos + len(edit["from"]):])
            self.assertEqual(edit["operation"], operation)

    def test_towards_and_different_length_hybrid_flanks(self):
        target, edits = adversarial.towards("AAAA", "CCCC", [3, 0, 2, 1], 2)
        self.assertEqual(target, "CAAC")
        self.assertEqual([edit["position"] for edit in edits], [0, 3])
        with self.assertRaises(ValueError):
            adversarial.towards("AAAA", "CCCC", [0], 2)
        hybrids = list(adversarial.hybrid_flanks("A" * 33, "C" * 32))
        self.assertEqual(len(hybrids), 6)
        self.assertEqual(hybrids[0][1], "A" * 8 + "C" * 24)
        self.assertEqual(hybrids[1][1], "C" * 8 + "A" * 25)

    def test_dorado_version_on_stderr_or_stdout(self):
        for stdout, stderr in (("", '[info] Running: "--version"\n0.8.2+6b413c9\n'),
                               ("0.8.2+6b413c9\n", "")):
            with self.subTest(stdout=stdout), mock.patch.object(
                sweep.subprocess, "run",
                return_value=subprocess.CompletedProcess([], 0, stdout, stderr),
            ):
                self.assertEqual(sweep.dorado_version("dorado"), "0.8.2+6b413c9")
        with mock.patch.object(sweep.subprocess, "run",
                               return_value=subprocess.CompletedProcess([], 0, "", "no version")):
            with self.assertRaisesRegex(ValueError, "Could not determine"):
                sweep.dorado_version("dorado")

    def test_scoring_including_cross_set_and_conflicting_controls(self):
        row = {"front_type": "F", "front_barcode": "F01",
               "rear_type": "R", "rear_barcode": "R01"}
        self.assertEqual(sweep.stage_status(row, "F", "F01"), "correct")
        self.assertEqual(sweep.stage_status(row, "F", "F02"), "wrong")
        self.assertEqual(sweep.stage_status(row, "F", ""), "unclassified")
        row["front_type"], row["front_barcode"] = "", ""
        self.assertEqual(sweep.stage_status(row, "F", "F01"), "false_positive_other_set_present")
        self.assertEqual(sweep.stage_status(row, "F", ""), "true_negative")
        row["front_type"], row["front_barcode"] = "R", "R02"
        self.assertEqual(sweep.stage_status(row, "R", "R01"), "conflicting_classified")
        self.assertEqual(sweep.stage_status(row, "R", ""), "conflicting_unclassified")

    def test_pair_requires_two_assigned_barcodes(self):
        self.assertEqual(sweep.pair_status("correct", "correct"), "correct")
        self.assertEqual(sweep.pair_status("wrong", "correct"), "wrong")
        self.assertEqual(sweep.pair_status("wrong", "unclassified"), "incomplete")
        self.assertEqual(sweep.pair_status("true_negative", "correct"), "not_applicable")

    def test_detects_missing_or_modified_reads(self):
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp) / "run_barcode01.fastq"
            path.write_text("@read\nACGT\n+\nIIII\n")
            reads = {"read": ("ACGT", "IIII")}
            self.assertEqual(sweep.read_calls(path.parent, reads, {"01": "F01"}), {"read": "F01"})
            with self.assertRaisesRegex(ValueError, "modified"):
                sweep.read_calls(path.parent, {"read": ("AAAA", "IIII")}, {"01": "F01"})
            with self.assertRaisesRegex(ValueError, "does not contain all"):
                sweep.read_calls(path.parent, {**reads, "missing": ("A", "!")}, {"01": "F01"})


if __name__ == "__main__":
    unittest.main()
