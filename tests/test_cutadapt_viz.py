import gzip
import importlib.util
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest
from unittest import mock


SCRIPT = Path(__file__).resolve().parents[1] / "scripts" / "cutadapt_viz.py"
spec = importlib.util.spec_from_file_location("cutadapt_viz", SCRIPT)
viz = importlib.util.module_from_spec(spec)
sys.modules[spec.name] = viz
spec.loader.exec_module(viz)


class CutadaptVizTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.dir = Path(self.temp.name)

    def config(self, text):
        path = self.dir / "adapters.yml"
        path.write_text(text, encoding="utf-8")
        return path

    def test_config_forms_and_quoting(self):
        targets = viz.load_adapter_config(self.config(
            "first: '-a named=ACGT -O 4'\n"
            "second:\n  args: '-g ACGT --revcomp'\n  color: '#123456'\n"
        ))
        self.assertEqual(targets[0].args, ("-a", "named=ACGT", "-O", "4"))
        self.assertEqual(targets[1].color, "#123456")

    def test_invalid_configs_and_reserved_options(self):
        for config in (
            "dup: '-a ACGT'\ndup: '-g ACGT'\n",
            "'../bad': '-a ACGT'\n",
            "target: '-a ACGT --action=trim'\n",
            "target: '-a ACGT --info out'\n",
            "target: '-a ACGT -oout.fastq'\n",
            "target: '-a ACGT -zj2'\n",
            "target: '-a ACGT -GACGT'\n",
            "target: '-a ACGT -zq10'\n",
            "target: '-a ACGT --nextseq-trim=10'\n",
            "target: \"-a 'unterminated\"\n",
            "target:\n  args: '-a ACGT'\n  color: 'red; invalid'\n",
        ):
            with self.subTest(config=config), self.assertRaises(ValueError):
                viz.load_adapter_config(self.config(config))

    def test_subset_gzip_magic_names_and_limit(self):
        source = self.dir / "reads.fastq"
        with gzip.open(source, "wt", encoding="ascii") as handle:
            handle.write("@original\ttag:value\nACGT\n+\n!!!!\n@second\nTTTT\n+\n####\n")
        subset = self.dir / "subset.fastq"
        reads = viz.write_subset_fastq(source, 1, subset)
        self.assertEqual(reads[0].header, "original\ttag:value")
        self.assertEqual(reads[0].orig_id, "original")
        self.assertEqual(subset.read_text(), "@r00001\nACGT\n+\n!!!!\n")

    def test_fallback_parser_and_invalid_fastq(self):
        source = self.dir / "reads.fastq"
        source.write_text("@read\tcomment\nAC\nGT\n+\n!!\n!!\n")
        with mock.patch.object(viz, "dnaio", None):
            reads = viz.write_subset_fastq(source, 1, self.dir / "subset.fastq")
            self.assertEqual(reads[0].seq, "ACGT")
            source.write_text("@read\nACGT\n+\n!!!\n")
            with self.assertRaisesRegex(ValueError, "truncated qualities"):
                viz.write_subset_fastq(source, 1, self.dir / "subset.fastq")
            source.write_text("@empty\n\n+\n\n@next\nA\n+\n!\n")
            reads = viz.write_subset_fastq(source, 2, self.dir / "subset.fastq")
            self.assertEqual([read.seq for read in reads], ["", "A"])

    def test_cutadapt_failure_includes_log_tail(self):
        target = viz.Target("bad", ())
        def fail(command, stdout, stderr, check):
            stdout.write("cutadapt error details\n")
            return subprocess.CompletedProcess(command, 7)

        with mock.patch.object(viz.subprocess, "run", side_effect=fail):
            with self.assertRaisesRegex(RuntimeError, r"(?s)exit 7.*cutadapt error details"):
                viz.run_cutadapt(target, self.dir / "reads.fastq", self.dir, 1, "cutadapt")

    def test_invalid_fastq_from_dnaio_is_reported(self):
        if viz.dnaio is None:
            self.skipTest("dnaio is not installed")
        source = self.dir / "invalid.fastq"
        source.write_text("@read\nACGT\n+\n!!!\n")
        with self.assertRaisesRegex(ValueError, "Invalid FASTQ"):
            viz.write_subset_fastq(source, 1, self.dir / "subset.fastq")

    def test_existing_outputs_are_not_overwritten(self):
        source = self.dir / "reads.fastq"
        source.write_text("@read\nACGT\n+\n!!!!\n")
        config = self.config("test: '-a ACGT'\n")
        log = self.dir / "test.cutadapt.log"
        log.write_text("keep")
        result = subprocess.run(
            [sys.executable, str(SCRIPT), "-i", str(source), "-a", str(config),
             "-o", str(self.dir / "report.html"), "--outdir", str(self.dir)],
            text=True, capture_output=True,
        )
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("Output already exists", result.stderr)
        self.assertEqual(log.read_text(), "keep")

    @unittest.skipUnless(shutil.which("cutadapt"), "cutadapt is not on PATH")
    def test_real_cutadapt_runs_each_target(self):
        source = self.dir / "reads.fastq"
        source.write_text("@original\tcomment\nTTCGTTTT\n+\n!!!!!!!!\n@unmatched\nGGGGGGGG\n+\n!!!!!!!!\n")
        config = self.config(
            "forward: '-a CGTTTT -O 6'\n"
            "reverse: '-g ^AAAACG -O 6 --revcomp'\n"
        )
        result = subprocess.run(
            [sys.executable, str(SCRIPT), "-i", str(source), "-a", str(config),
             "-o", str(self.dir / "report.html"), "--outdir", str(self.dir)],
            text=True, capture_output=True,
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        forward = (self.dir / "forward.info.tsv").read_text().splitlines()
        reverse = (self.dir / "reverse.info.tsv").read_text().splitlines()
        self.assertEqual(forward[0].split("\t")[:4], ["r00001", "0", "2", "8"])
        self.assertEqual(forward[1].split("\t")[:2], ["r00002", "-1"])
        self.assertEqual(reverse[0].split("\t")[0], "r00001 rc")
        self.assertEqual(reverse[0].split("\t")[-1], "1")
        self.assertTrue((self.dir / "forward.cutadapt.log").is_file())
        self.assertTrue((self.dir / "reverse.cutadapt.log").is_file())
        report = (self.dir / "report.html").read_text()
        payload = report.split('<script id="report-data" type="application/json">', 1)[1].split("</script>", 1)[0]
        data = json.loads(payload)
        self.assertEqual(data["reads"][0]["header"], "original\tcomment")
        reverse_match = next(match for match in data["matches"] if match["target"] == "reverse")
        self.assertEqual((reverse_match["start"], reverse_match["end"], reverse_match["strand"]), (2, 8, "-"))

    def test_parser_rejects_bad_coordinates_and_missing_reads(self):
        read = viz.Read(1, "r00001", "original", "original", "ACGT")
        target = viz.Target("target", ())
        info = self.dir / "target.info.tsv"
        info.write_text("r00001\t0\t0\t5\t\tACGTA\t\t1\t\t!!!!!\t\n")
        with self.assertRaisesRegex(ValueError, "coordinates outside"):
            viz.parse_info_file(info, target, {read.clean_id: read})
        info.write_text("r00001\t-1\tACG\t!!!\n")
        with self.assertRaisesRegex(ValueError, "differs from input"):
            viz.parse_info_file(info, target, {read.clean_id: read})
        info.write_text("")
        with self.assertRaisesRegex(ValueError, "missing info rows"):
            viz.parse_info_file(info, target, {read.clean_id: read})

    @unittest.skipUnless(shutil.which("cutadapt"), "cutadapt is not on PATH")
    def test_linked_adapter_coordinates(self):
        source = self.dir / "reads.fastq"
        source.write_text("@both\nGGAAAACCCCTTTTGG\n+\n!!!!!!!!!!!!!!!!\n"
                          "@back\nGGCCCCCTTTTGG\n+\n!!!!!!!!!!!!!\n"
                          "@reverse\nCCAAAAGGGGTTTTCC\n+\n!!!!!!!!!!!!!!!!\n")
        config = self.config("linked: '-a AAAA...TTTT'\n"
                             "anchored: '-g ^GGAAAA...TTTTGG$ --revcomp'\n")
        result = subprocess.run(
            [sys.executable, str(SCRIPT), "-i", str(source), "-a", str(config),
             "-o", str(self.dir / "report.html")], text=True, capture_output=True,
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        html = (self.dir / "report.html").read_text()
        payload = html.split('<script id="report-data" type="application/json">', 1)[1].split("</script>", 1)[0]
        matches = json.loads(payload)["matches"]
        self.assertEqual([(m["clean_id"], m["start"], m["end"]) for m in matches
                          if m["target"] == "linked"],
                         [("r00001", 2, 6), ("r00001", 10, 14), ("r00002", 7, 11),
                          ("r00003", 2, 6), ("r00003", 10, 14)])
        self.assertEqual([(m["start"], m["end"], m["strand"]) for m in matches
                          if m["target"] == "anchored" and m["clean_id"] == "r00003"],
                         [(10, 16, "-"), (0, 6, "-")])

    @unittest.skipUnless(shutil.which("cutadapt"), "cutadapt is not on PATH")
    def test_read_modification_is_not_silently_reported(self):
        source = self.dir / "reads.fastq"
        source.write_text("@read\nTACGT\n+\n!!!!!\n")
        config = self.config("target: '-a ACGT -O 4 --cut 1'\n")
        report = self.dir / "report.html"
        result = subprocess.run(
            [sys.executable, str(SCRIPT), "-i", str(source), "-a", str(config), "-o", str(report)],
            text=True, capture_output=True,
        )
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("read-modifying options are not supported", result.stderr)
        self.assertFalse(report.exists())

    def test_parser_treats_quality_quotes_as_literal(self):
        read = viz.Read(1, "r00001", "original", "original", "ACGT")
        info = self.dir / "target.info.tsv"
        info.write_text('r00001\t0\t0\t4\t\tACGT\t\t1\t\t"!!!\t\t\n')
        matches = viz.parse_info_file(info, viz.Target("target", ()), {read.clean_id: read})
        self.assertEqual((matches[0].start, matches[0].end), (0, 4))

    def test_embedded_data_cannot_close_script(self):
        read = viz.Read(1, "r00001", "</script>", "</script>", "ACGT")
        path = self.dir / "report.html"
        viz.render_html([read], [], [], Path("reads.fastq"), "4.9", path)
        html = path.read_text()
        payload = html.split('<script id="report-data" type="application/json">', 1)[1].split("</script>", 1)[0]
        self.assertNotIn("</script>", payload)
        self.assertEqual(json.loads(payload)["reads"][0]["header"], "</script>")


if __name__ == "__main__":
    unittest.main()
