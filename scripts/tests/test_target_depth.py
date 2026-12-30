"""Unit tests for bin/target_depth.py (C14) — spec §2 stage 9b.

Synthetic PAF records, checked base by base. minimap2 is the only
external tool and is replaced at the subprocess boundary.
"""

import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

BIN_DIR = Path(__file__).resolve().parents[2] / "bin"
sys.path.insert(0, str(BIN_DIR))

import target_depth as td  # noqa: E402

FILTERS = {"min_bp": 1000, "min_read_fraction": 0.5, "min_identity": 80.0}


def aln(read="r1", q=(0, 10), t=(0, 10), strand="+", contig="c1", **kwargs):
    record = {
        "read": read, "read_length": 10_000,
        "q_start": q[0], "q_end": q[1], "strand": strand, "contig": contig,
        "t_start": t[0], "t_end": t[1],
        "matches": q[1] - q[0], "block": q[1] - q[0], "primary": True,
    }
    record.update(kwargs)
    return record


def paf_line(
    read, read_len, q, strand, contig, t, matches=None, tag="tp:A:P",
    mapq=60,
):
    block = q[1] - q[0]
    return "\t".join(str(v) for v in (
        read, read_len, *q, strand, contig, 0, *t,
        block if matches is None else matches, block, mapq,
        "NM:i:0", tag)) + "\n"


class TestParseAndFilter(unittest.TestCase):

    def test_parse(self):
        record = td.parse_paf_line(
            paf_line("r1", 5000, (10, 3010), "-", "c1", (5, 3005), 2700))
        self.assertEqual(record, {
            "read": "r1", "read_length": 5000, "q_start": 10, "q_end": 3010,
            "strand": "-", "contig": "c1", "t_start": 5, "t_end": 3005,
            "matches": 2700, "block": 3000, "primary": True})

    def _passes(self, line):
        return td.passes_filters(td.parse_paf_line(line), **FILTERS)

    def test_mapq_zero_is_kept(self):
        self.assertTrue(self._passes(paf_line(
            "r", 9000, (0, 1000), "+", "c", (0, 1000), mapq=0)))

    def test_secondary_dropped(self):
        self.assertFalse(self._passes(paf_line(
            "r", 9000, (0, 5000), "+", "c", (0, 5000), tag="tp:A:S")))

    def test_identity_floor_is_inclusive(self):
        for matches, expected in ((1600, True), (1599, False)):
            self.assertEqual(expected, self._passes(paf_line(
                "r", 9000, (0, 2000), "+", "c", (0, 2000), matches)))

    def test_short_hit_kept_only_when_most_of_its_read(self):
        for read_length, expected in ((9000, False), (1000, True)):
            self.assertEqual(expected, self._passes(paf_line(
                "r", read_length, (0, 500), "+", "c", (0, 500))))


class TestCircularContigs(unittest.TestCase):

    def test_only_target_contigs_marked_circular(self):
        bin_metadata = {"contigs": [
            {"contig_id": "c1", "circular": True,
             "circular_method": "flye_circ"},
            {"contig_id": "c2", "circular": False,
             "circular_method": "none"},
            {"contig_id": "off", "circular": True,
             "circular_method": "flye_circ"},
        ]}
        self.assertEqual(
            td.circular_contig_ids(["c1", "c2"], bin_metadata), {"c1"})

    def test_rebuilt_plastome_is_circular(self):
        self.assertEqual(
            td.circular_contig_ids(["path1"], {
                "plastid_canonicalisation": {"substitution_applied": True}}),
            {"path1"})

    def test_extension_is_at_most_one_copy(self):
        records = [(">c1 x", "ACGT"), (">c2", "ACGT")]
        self.assertEqual(
            td.extend_circular(records, {"c1"}, 2),
            [(">c1 x", "ACGTAC"), (">c2", "ACGT")])
        self.assertEqual(
            td.extend_circular(records, {"c1"}, 99)[0][1], "ACGTACGT")


class TestDepth(unittest.TestCase):

    def test_linear_base_by_base(self):
        spans = td.target_spans([
            aln("r1", q=(0, 4), t=(0, 4)), aln("r2", q=(0, 3), t=(2, 5)),
            aln("r3", q=(0, 2), t=(0, 2), contig="c2")])
        self.assertEqual(
            td.position_depth(spans["c1"], 6, 6), [1, 1, 2, 2, 1, 0])
        self.assertEqual(td.position_depth(spans["c2"], 2, 2), [1, 1])

    def test_no_alignments(self):
        self.assertEqual(td.target_spans([]), {})
        self.assertEqual(td.position_depth([], 3, 3), [0, 0, 0])

    def test_origin_spanning_read_counts_at_both_ends(self):
        self.assertEqual(
            td.position_depth([(4, 8)], 6, 9), [1, 1, 0, 0, 1, 1])

    def test_wrapped_read_counts_each_base_once(self):
        # Contig of 20 with 5 repeated: the read covers 10-19 then 0-9.
        # Its two alignments share read bases 10-15.
        first = aln(q=(0, 15), t=(10, 25))
        second = aln(q=(10, 20), t=(0, 10))
        spans = td.target_spans([second, first])["c1"]
        self.assertEqual(sorted(spans), [(5, 10), (10, 25)])
        self.assertEqual(td.position_depth(spans, 20, 25), [1] * 20)

    def test_clip_follows_strand(self):
        used = [(0, 5)]
        self.assertEqual(
            td.clip_to_unused(aln(q=(2, 10), t=(100, 108)), used),
            (103, 108))
        self.assertEqual(
            td.clip_to_unused(
                aln(q=(2, 10), t=(100, 108), strand="-"), used),
            (100, 105))

    def test_clip_at_read_end(self):
        self.assertEqual(
            td.clip_to_unused(aln(q=(2, 10), t=(100, 108)), [(6, 20)]),
            (100, 104))

    def test_wholly_reused_alignment_is_dropped(self):
        spans = td.target_spans([
            aln(q=(0, 10), t=(0, 10)), aln(q=(2, 8), t=(50, 56))])
        self.assertEqual(spans, {"c1": [(0, 10)]})

    def test_clip_longer_than_target_span_is_dropped(self):
        self.assertIsNone(
            td.clip_to_unused(aln(q=(0, 10), t=(0, 4)), [(0, 5)]))


class TestSummaries(unittest.TestCase):

    def test_window_means(self):
        self.assertEqual(
            td.window_means([1, 2, 3, 4, 10], 3), (2, [1.5, 3.5, 10.0]))

    def test_contig_shorter_than_window_count(self):
        self.assertEqual(td.window_means([4, 6], 100), (1, [4.0, 6.0]))

    def test_percentile_nearest_rank(self):
        values = list(range(1, 101))
        self.assertEqual(td.percentile(values, 5), 5)
        self.assertEqual(td.percentile(values, 95), 95)
        self.assertEqual(td.percentile([7], 5), 7)
        self.assertEqual(td.percentile([1, 2], 0), 1)

    def test_zero_runs(self):
        self.assertEqual(td.zero_runs([1, 2]), [])
        self.assertEqual(td.zero_runs([1, 0, 0, 1]), [[2, 3]])
        self.assertEqual(td.zero_runs([0, 1, 0]), [[1, 1], [3, 3]])

    def test_summarise(self):
        self.assertEqual(
            td.summarise_contig("c1", [0, 10, 9, 21], True, 10, 2), {
                "contig": "c1", "length": 4, "circular": True,
                "median": 9.5, "mean": 10, "p5": 0, "p95": 21,
                "low_depth_fraction": 0.5, "zero_depth_runs": [[1, 1]],
                "window_size": 2, "windows": [5.0, 15.0]})

    def test_gate_ratio(self):
        self.assertEqual(td.gate_ratio(30.0, 20), 1.5)
        self.assertIsNone(td.gate_ratio(None, 20))
        self.assertIsNone(td.gate_ratio(30.0, 0))
        self.assertIsNone(td.gate_ratio(30.0, None))


class TestMain(unittest.TestCase):

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.dir = Path(tmp.name)

    def _run(self, fasta, paf="", coverage=None, bin_metadata=None,
             error=None):
        (self.dir / "t.fasta").write_text(fasta)
        (self.dir / "b.json").write_text(json.dumps(bin_metadata or {}))
        (self.dir / "c.json").write_text(json.dumps(coverage or {}))
        self.reference = None

        def fake_run(cmd, stdout, check, **kwargs):
            self.assertTrue(check)
            self.assertIn("-c", cmd)
            self.reference = Path(cmd[-2]).read_text()
            if error:
                raise error
            stdout.write(paf)

        argv = [
            "target_depth.py", "--reads", "r.fq",
            "--target-fasta", str(self.dir / "t.fasta"),
            "--bin-metadata", str(self.dir / "b.json"),
            "--coverage-json", str(self.dir / "c.json"),
            "--min-aligned-bp", "1000", "--min-read-fraction", "0.5",
            "--min-identity", "80", "--circular-overhang-bp", "4",
            "--low-depth", "2", "--windows", "100",
            "--out-json", str(self.dir / "depth.json"),
        ]
        with mock.patch.object(sys, "argv", argv), \
                mock.patch.object(td.subprocess, "run", fake_run):
            self.assertEqual(td.main(), 0)
        return json.loads((self.dir / "depth.json").read_text())

    def test_end_to_end_circular_and_linear(self):
        paf = (
            paf_line("r1", 4, (0, 4), "+", "c1", (6, 10))
            + paf_line("r2", 8, (0, 8), "+", "c1", (0, 8))
            + paf_line("r3", 4, (0, 4), "+", "c2", (0, 4), tag="tp:A:S"))
        depth = self._run(
            ">c1\nACGTACGT\n>c2\nACGT\n", paf,
            {"post_subsample_cov": 3.0, "fraction": 0.5},
            {"contigs": [{"contig_id": "c1", "circular": True,
                          "circular_method": "flye_circ"}]})
        self.assertEqual(self.reference, ">c1\nACGTACGTACGT\n>c2\nACGT\n")
        self.assertEqual(depth["status"], "ok")
        c1, c2 = depth["contigs"]
        self.assertEqual(c1["windows"], [2, 2, 1, 1, 1, 1, 2, 2])
        self.assertEqual(c2["windows"], [0, 0, 0, 0])
        self.assertEqual(c2["zero_depth_runs"], [[1, 4]])
        # Pooled over the 12 positions of both contigs.
        self.assertEqual(depth["sample_median"], 1)
        self.assertEqual(depth["gate_estimate_ratio"], 3.0)
        self.assertEqual(depth["subsample_fraction"], 0.5)
        self.assertTrue(depth["filters"]["primary_only"])

    def test_no_alignments(self):
        depth = self._run(
            ">c1\nACGT\n", coverage={"post_subsample_cov": 5.0})
        self.assertEqual(depth["sample_median"], 0)
        self.assertIsNone(depth["gate_estimate_ratio"])

    def test_empty_target_skips_minimap2(self):
        depth = self._run("")
        self.assertIsNone(self.reference)
        self.assertEqual(depth["status"], "no_target")
        self.assertEqual(depth["contigs"], [])
        self.assertIsNone(depth["sample_median"])

    def test_minimap2_failure_is_not_swallowed(self):
        error = subprocess.CalledProcessError(
            1, "minimap2", stderr="out of memory\n")
        with self.assertLogs("target_depth", "ERROR") as captured, \
                self.assertRaises(subprocess.CalledProcessError):
            self._run(">c1\nACGT\n", error=error)
        self.assertIn("out of memory", captured.output[0])
        self.assertFalse((self.dir / "depth.json").exists())


if __name__ == "__main__":
    unittest.main()
