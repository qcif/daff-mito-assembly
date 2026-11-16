"""Unit tests for scripts/refdata/build_manifest.py (task 64 §3.1):
the protein panel's `label_check` provenance is folded into the
manifest."""

import importlib.util
import json
import tempfile
import unittest
from pathlib import Path

MODULE_PATH = (
    Path(__file__).resolve().parents[2]
    / "scripts" / "refdata" / "build_manifest.py"
)
_spec = importlib.util.spec_from_file_location("build_manifest", MODULE_PATH)
bm = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(bm)

LABEL_CHECK = {"plant_pt": {
    "method": "m", "iterations": 2, "no_hits": [], "dropped_genes": [],
    "excluded": [{
        "accession": "NC_034951.1", "labelled_gene": "ycf3",
        "best_other_gene": "clpP",
        "own_bitscore": 41.2, "other_bitscore": 389.0}]}}


class TestManifestLabelCheck(unittest.TestCase):

    def test_label_check_folded_into_protein_panel(self):
        with tempfile.TemporaryDirectory() as tmp:
            bundle = Path(tmp) / "v9"
            (bundle / "proteins").mkdir(parents=True)
            (bundle / "proteins" / "provenance.json").write_text(
                json.dumps({"refseq_release": "237",
                            "label_check": LABEL_CHECK}))
            manifest = bm.build_manifest(bundle, "db")
        self.assertEqual(
            manifest["protein_panel"]["label_check"], LABEL_CHECK)
        self.assertNotIn(
            "proteins/provenance.json", manifest["artefacts"])


class TestCarriedOver(unittest.TestCase):

    def test_carried_over_recorded(self):
        with tempfile.TemporaryDirectory() as tmp:
            bundle = Path(tmp) / "v9"
            bundle.mkdir()
            carried = bm.parse_carried_over(
                ["recruit=v8", "validate=v8"])
            manifest = bm.build_manifest(bundle, "db", carried)
            plain = bm.build_manifest(bundle, "db")
        self.assertEqual(
            manifest["carried_over"], {"recruit": "v8", "validate": "v8"})
        self.assertNotIn("carried_over", plain)

    def test_unknown_component_rejected(self):
        for bad in ("bogus=v8", "recruit=", "recruit"):
            with self.assertRaises(ValueError):
                bm.parse_carried_over([bad])


if __name__ == "__main__":
    unittest.main()
