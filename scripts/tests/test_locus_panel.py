"""Unit tests for bin/locus_panel.py — the barcode panel reader."""

import contextlib
import copy
import importlib.util
import io
import json
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

REPO = Path(__file__).resolve().parents[2]
_spec = importlib.util.spec_from_file_location(
    "locus_panel", REPO / "bin" / "locus_panel.py")
lp = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(lp)

PRIMER_LOCUS = {
    "gene": "psbA",
    "region": "trnH-psbA spacer",
    "method": "primers",
    "forward": {"name": "F", "seq": "ACGTACGT"},
    "reverse": {"name": "R", "seq": "GGCCTTAA"},
    "max_mismatches": 2,
    "product_length": [100, 2000],
    "source": "citation",
}


FALLBACK = {
    "forward": {"name": "F2", "seq": "ACGTRYKM"},
    "reverse": {"name": "R2", "seq": "GGCCNNWS"},
    "max_mismatches": 1,
    "product_length": [100, 800],
    "source": "citation 2",
}


def locus(**changes):
    entry = copy.deepcopy(PRIMER_LOCUS)
    entry.update(changes)
    return entry


class TestPanel(unittest.TestCase):

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.path = Path(tmp.name) / "loci.json"

    def load(self, panel):
        self.path.write_text(json.dumps(panel))
        return lp.load_panel(self.path)

    def main(self):
        err = io.StringIO()
        with mock.patch.object(sys, "argv", ["x", str(self.path)]), \
                contextlib.redirect_stderr(err):
            return lp.main(), err.getvalue()

    def test_shipped_panel_is_valid_and_psba_is_the_spacer(self):
        panel = lp.load_panel(REPO / "assets" / "loci.json")
        self.assertEqual(
            set(panel), {"animal_mt", "plant_pt", "plant_mt"})
        psba = [x for x in panel["plant_pt"] if x["gene"] == "psbA"]
        self.assertEqual(len(psba), 1)
        self.assertEqual(psba[0]["region"], "trnH-psbA spacer")
        self.assertEqual(psba[0]["method"], lp.METHOD_PRIMERS)

    def test_string_is_cds_and_metadata_skipped(self):
        self.assertEqual(
            self.load({"$schema": "x", "plant_pt": ["rbcL"]}),
            {"plant_pt": [{
                "gene": "rbcL", "region": "CDS",
                "method": "protein_alignment"}]})

    def test_primer_locus_kept_whole(self):
        self.assertEqual(
            self.load({"plant_pt": [PRIMER_LOCUS]}),
            {"plant_pt": [PRIMER_LOCUS]})

    def test_shipped_non_coding_loci(self):
        panel = lp.load_panel(REPO / "assets" / "loci.json")
        self.assertEqual(
            [(target, x["gene"], x.get("annotated_as"))
             for target, loci in panel.items() for x in loci
             if x["method"] == lp.METHOD_PRIMERS],
            [("animal_mt", "12S", "rrnS"), ("animal_mt", "16S", "rrnL"),
             ("plant_pt", "psbA", None), ("plant_pt", "trnL", "trnL-UAA")])

    def test_malformed_entries_rejected(self):
        no_source = locus()
        del no_source["source"]
        bad = {
            "empty gene": "",
            "not a locus": 3,
            "unknown method": locus(method="hmm"),
            "missing key": no_source,
            "unknown key": locus(extra=1),
            "blank region": locus(region=" "),
            "blank annotated_as": locus(annotated_as=""),
            "primer not an object": locus(forward="ACGT"),
            "primer keys": locus(forward={"seq": "ACGT"}),
            "primer name": locus(forward={"name": "", "seq": "ACGT"}),
            "primer empty": locus(reverse={"name": "R", "seq": ""}),
            "primer alphabet": locus(reverse={"name": "R", "seq": "ACGX"}),
            "mismatches text": locus(max_mismatches="TBD"),
            "mismatches bool": locus(max_mismatches=True),
            "mismatches negative": locus(max_mismatches=-1),
            "mismatches whole primer": locus(max_mismatches=8),
            "length text": locus(product_length="TBD"),
            "length one value": locus(product_length=[100]),
            "length not numbers": locus(product_length=["a", "b"]),
            "length zero": locus(product_length=[0, 5]),
            "length reversed": locus(product_length=[200, 100]),
            "fallbacks not a list": locus(fallbacks={}),
            "fallback not an object": locus(fallbacks=["12S"]),
            "fallback missing key": locus(fallbacks=[{}]),
            "fallback with a gene": locus(
                fallbacks=[{**FALLBACK, "gene": "psbA"}]),
            "fallback mismatches": locus(
                fallbacks=[{**FALLBACK, "max_mismatches": 8}]),
            "fallback blank source": locus(
                fallbacks=[{**FALLBACK, "source": ""}]),
        }
        for name, entry in bad.items():
            with self.subTest(name), self.assertRaises(lp.PanelError):
                self.load({"plant_pt": [entry]})

    def test_primer_sets_in_the_order_tried(self):
        [entry] = self.load(
            {"plant_pt": [locus(fallbacks=[FALLBACK])]})["plant_pt"]
        self.assertEqual(lp.primer_sets(entry), [entry, FALLBACK])
        self.assertEqual(lp.primer_sets(PRIMER_LOCUS), [PRIMER_LOCUS])

    def test_shipped_fallbacks(self):
        panel = lp.load_panel(REPO / "assets" / "loci.json")
        self.assertEqual(
            {x["gene"]: [(s["forward"]["name"], s["max_mismatches"])
                         for s in x["fallbacks"]]
             for loci in panel.values() for x in loci if "fallbacks" in x},
            {"12S": [("12S.C345.F", 4), ("12S.C1.F", 4)],
             "16S": [("16S.C345.F", 3), ("16S.C1.F", 4)]})

    def test_bad_structure_rejected(self):
        for panel in ([], {"plant_pt": "rbcL"},
                      {"plant_pt": ["psbA", PRIMER_LOCUS]}):
            with self.subTest(panel=panel), self.assertRaises(lp.PanelError):
                self.load(panel)

    def test_gene_names(self):
        self.assertEqual(
            lp.gene_names(["rbcL", PRIMER_LOCUS]), ["rbcL", "psbA"])
        self.assertEqual(lp.gene_names(None), [])

    def test_annotation_names(self):
        self.assertEqual(
            lp.annotation_names(
                ["rbcL", PRIMER_LOCUS, locus(gene="16S",
                                             annotated_as="rrnL")]),
            ["rbcL", "psbA", "rrnL"])
        self.assertEqual(lp.annotation_names(None), [])

    def test_cli_accepts_good_panel(self):
        self.path.write_text(json.dumps({"plant_pt": [PRIMER_LOCUS]}))
        code, err = self.main()
        self.assertEqual(code, 0)
        self.assertIn("Finished: the panel is valid", err)

    def test_cli_rejects_bad_panel_and_bad_json(self):
        for text in ('{"plant_pt": [{}]}', '{'):
            with self.subTest(text):
                self.path.write_text(text)
                code, err = self.main()
                self.assertEqual(code, 1)
                self.assertIn("ERROR locus_panel [-] Locus panel", err)


if __name__ == "__main__":
    unittest.main()
