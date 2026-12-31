"""Unit tests for the report renderer (task 43a) — `bin/report/` (the
Jinja machinery, `render()`, `key_findings()`, `build_warnings()`) and
the `read_qc` / recruitment plumbing added to `bin/collate.py`.

Real templates and a real Jinja render, not mocks (task 27 §6's
boundary-mocking rule only bites at an external tool call, and this
module has none) — fixtures are metadata.json-shaped dicts mirroring
the real schema, rendered through the actual `scripts/report/`
templates/static tree.

Cases (task 43a §9, numbered to match):
  1. All five sample_status values render without raising, each
     producing a Key findings block naming its own state.
  2. no_assembly and no_barcode produce different text.
  3. low_coverage Key findings does not use failure wording and is
     distinguishable from ok.
  4. Self-containment: no src="http, href="http or url(http outside
     the one deliberate informational link (the repo subtitle).
  5. read_qc parsing: well-formed, malformed and absent NanoStats.txt;
     filter_yield maths including the zero-reads edge case.
  6. Missing optional artefacts (zero-byte SVG, absent PNG, absent
     GFF, absent read_qc) render without raising.
  7. Render failure produces the fallback report and collate.py still
     exits 0.
  8. Emitted metadata.json still validates against the extended
     schema with read_qc/recruitment populated.
"""

import importlib.util
import html as html_mod
import json
import re
import sys
import tempfile
import unittest
from html.parser import HTMLParser
from pathlib import Path
from unittest import mock

from jinja2 import Environment, FileSystemLoader

BIN_DIR = Path(__file__).resolve().parents[2] / "bin"
REPO_ROOT = BIN_DIR.parent
TEMPLATE_DIR = REPO_ROOT / "scripts" / "report" / "templates"
STATIC_DIR = REPO_ROOT / "scripts" / "report" / "static"

sys.path.insert(0, str(BIN_DIR))

import report.confidence as confidence  # noqa: E402
import report.report as report_mod  # noqa: E402
from report.utils import format_bytes  # noqa: E402

SCHEMA = json.loads(
    (REPO_ROOT / "assets" / "sample_metadata.schema.json").read_text())

_spec = importlib.util.spec_from_file_location(
    "collate", BIN_DIR / "collate.py")
collate = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(collate)


def base_metadata(status: str, **overrides) -> dict:
    metadata = {
        "$schema": "wf5/sample-metadata/v1",
        "sample_id": "TESTSAMPLE01",
        "assembly_target": "animal_mt",
        "kingdom": "animal",
        "organelle": "mt",
        "sample_info": "",
        "sample_type": "",
        "sample_receipt_date": "",
        "storage_location": "",
        "sample_status": status,
        "sample_status_reason": "unit test reason",
        "bundle": "full" if status != "fail" else "minimal",
        "coverage": {
            "gate": {
                "estimated_cov": 42.0,
                "status": "ok",
                "coverage_basis": "target_assigned",
            },
            "estimate": {"post_subsample_cov": 42.0},
            "recruitment": {"reads_aligned": 100, "reads_recruited": 90},
        },
        "assembly": {
            "contig_count": 1, "n50": 16000, "total_bp": 16000,
            "contigs": [], "bin_metadata": None,
        },
        "homology": {
            "top_hits": [{
                "qaccver": "contig_1", "saccver": "NC_000001",
                "pident": 98.4, "length": 16000, "qcovs": 99.0,
                "evalue": 0.0, "bitscore": 5000.0,
                "stitle": "Test species mitochondrion",
            }],
        },
        "barcodes": {
            "loci": [{
                "gene": "COX1", "status": "pass", "reason": "",
                "seqid": "contig_1", "start": "1", "end": "600",
                "strand": "+", "identity": "0.95", "genetic_code": "5",
                "length_nt": "600",
            }],
            "n_passed": 1,
        },
        "annotation": {
            "status": "ok",
            "feature_counts": {"gene": 37, "CDS": 13, "tRNA": 22, "rRNA": 2},
            "genetic_code_agreement": True,
            "cds_crosscheck": {"agreed": [], "annotator_only": []},
        },
        "read_qc": None,
        "intake": {"files": [
            {"name": "reads.fastq.gz", "records": 1242, "bytes": 7541164,
             "error": None},
        ]},
        "provenance": {
            "pipeline_commit": "abc1234",
            "reference_bundle_version": "v2026.08_1",
            "reference_bundle_generated_at": "2026-08-01T00:00:00Z",
            "tool_versions": {"flye": "2.9.6"},
            "genetic_code": {"table": 5},
        },
    }
    metadata.update(overrides)
    return metadata


class TestKeyFindingsAllStatuses(unittest.TestCase):

    def test_all_five_statuses_render_and_produce_findings(self):
        for status in (
            "ok", "low_coverage", "no_assembly", "no_barcode", "fail",
        ):
            metadata = base_metadata(status)
            findings = report_mod.key_findings(metadata)
            self.assertTrue(findings, msg=status)
            for f in findings:
                self.assertIn("text", f)
                self.assertIn("class", f)

    def test_no_assembly_and_no_barcode_produce_different_text(self):
        no_assembly = report_mod.key_findings(base_metadata("no_assembly"))
        no_barcode = report_mod.key_findings(base_metadata("no_barcode"))
        self.assertNotEqual(
            [f["text"] for f in no_assembly],
            [f["text"] for f in no_barcode],
        )
        # no_assembly must not claim an assembly outcome/annotation —
        # just the Outcome and Input file size, unlike no_barcode's
        # several.
        self.assertEqual(len(no_assembly), 2)
        self.assertGreater(len(no_barcode), 1)

    def test_low_coverage_is_not_framed_as_failure(self):
        low_coverage = report_mod.key_findings(base_metadata("low_coverage"))
        ok = report_mod.key_findings(base_metadata("ok"))
        low_text = " ".join(f["text"] for f in low_coverage).lower()
        low_classes = {f["class"] for f in low_coverage}
        self.assertNotIn("danger", low_classes)
        self.assertNotIn("no organelle was assembled", low_text)
        self.assertIn("partial result", low_text)
        self.assertNotEqual(
            [f["text"] for f in low_coverage], [f["text"] for f in ok],
        )

    def test_fail_and_no_assembly_are_danger_class(self):
        for status in ("fail", "no_assembly"):
            findings = report_mod.key_findings(base_metadata(status))
            self.assertEqual(findings[0]["class"], "danger")


class TestFormatBytes(unittest.TestCase):

    def test_table_cases(self):
        for n, expected in (
            (0, "0 B"),
            (512, "512 B"),
            (7_541_164, "7.54 MB"),
            (112_400_000, "112 MB"),
            (1_452_000_000, "1.45 GB"),
            (12_300_000_000, "12.3 GB"),
        ):
            self.assertEqual(format_bytes(n), expected, msg=n)

    def test_rounding_edge_promotes_unit(self):
        self.assertEqual(format_bytes(999_950_000), "1.00 GB")
        self.assertEqual(format_bytes(999_950), "1.00 MB")


class TestInputSizeFinding(unittest.TestCase):

    def _meta(self, status="ok", intake=None):
        return base_metadata(status, intake=intake)

    def test_one_file_shows_size_only(self):
        finding = report_mod._input_size_finding(base_metadata("ok"))
        self.assertEqual(finding["label"], "Input file size")
        self.assertEqual(finding["text"], "7.54 MB")
        self.assertEqual(finding["class"], "secondary")

    def test_several_files_sum_and_count(self):
        intake = {"files": [
            {"name": "a.fastq.gz", "bytes": 1_000_000_000},
            {"name": "b.fastq.gz", "bytes": 452_000_000},
        ]}
        finding = report_mod._input_size_finding(self._meta(intake=intake))
        self.assertEqual(finding["text"], "1.45 GB (2 files)")

    def test_missing_data_renders_dash(self):
        for intake in (
            None, {}, {"files": []}, {"files": [{"name": "a"}]},
            {"files": [{"name": "a", "bytes": None}]},
        ):
            finding = report_mod._input_size_finding(
                self._meta(intake=intake))
            self.assertEqual(finding["text"], "-", msg=intake)
            self.assertEqual(finding["class"], "secondary")

    def test_leads_on_assembled_statuses(self):
        for status in ("ok", "low_coverage", "no_barcode"):
            findings = report_mod.key_findings(base_metadata(status))
            self.assertEqual(
                findings[0]["label"], "Input file size", msg=status)

    def test_follows_danger_outcome_on_terminal_statuses(self):
        for status in ("invalid_input", "fail", "no_assembly"):
            findings = report_mod.key_findings(base_metadata(status))
            self.assertEqual(findings[0]["label"], "Outcome", msg=status)
            self.assertEqual(findings[0]["class"], "danger", msg=status)
            self.assertEqual(
                findings[1]["label"], "Input file size", msg=status)

    def test_rendered_in_key_findings_block(self):
        html = _render(base_metadata("ok"))
        start = html.index('id="key-findings"')
        block = html[start:html.index('</table>', start)]
        self.assertIn("Input file size", block)
        self.assertIn("7.54 MB", block)


class TestBuildWarnings(unittest.TestCase):

    def test_ok_sample_has_no_warnings(self):
        self.assertEqual(report_mod.build_warnings(base_metadata("ok")), [])

    def test_low_coverage_warns_on_its_own_tab(self):
        warnings = report_mod.build_warnings(base_metadata("low_coverage"))
        self.assertTrue(
            any(w["tab"] == "Validation" for w in warnings)
        )

    def test_annotator_failed_warns(self):
        metadata = base_metadata("ok", annotation={
            "status": "annotator_failed",
            "reason": "mitos2 exited 1",
            "feature_counts": {"gene": 13},
        })
        warnings = report_mod.build_warnings(metadata)
        self.assertTrue(any(w["severity"] == "danger" for w in warnings))

    def test_genetic_code_disagreement_warns(self):
        metadata = base_metadata("ok")
        metadata["annotation"]["genetic_code_agreement"] = False
        warnings = report_mod.build_warnings(metadata)
        self.assertTrue(
            any("genetic-code" in w["text"] for w in warnings)
        )

    def test_total_recruited_basis_warns(self):
        metadata = base_metadata("ok")
        metadata["coverage"]["gate"]["coverage_basis"] = "total_recruited"
        warnings = report_mod.build_warnings(metadata)
        self.assertTrue(
            any(w["tab"] == "Validation" for w in warnings)
        )

    def test_cds_crosscheck_disagreement_warns(self):
        metadata = base_metadata("ok")
        metadata["annotation"]["cds_crosscheck"] = {
            "annotator_only": [{"gene": "nad1", "reason": "no miniprot hit"}],
        }
        warnings = report_mod.build_warnings(metadata)
        self.assertTrue(any("disagree" in w["text"] for w in warnings))

    def test_no_barcode_warns_on_its_own_tab(self):
        warnings = report_mod.build_warnings(base_metadata("no_barcode"))
        self.assertTrue(
            any(w["tab"] == "Barcodes" for w in warnings)
        )


class TestKeyFindingsSparseMetadata(unittest.TestCase):
    """Every helper's "no data available" branch — a sample that
    cleared the gate but carries none of the optional detail yet
    (assembly/homology/annotation/barcodes all null or empty)."""

    def _sparse(self, status):
        return {
            "sample_id": "SPARSE01",
            "sample_status": status,
            "sample_status_reason": "reason",
            "coverage": {"gate": {}, "estimate": {}},
            "assembly": {},
            "homology": {},
            "barcodes": {},
            "annotation": {},
        }

    def test_ok_with_no_optional_data(self):
        findings = report_mod.key_findings(self._sparse("ok"))
        by_label = {f["label"]: f["text"] for f in findings}
        self.assertEqual(by_label["Assembled contigs"], "-")
        self.assertEqual(by_label["Assembly size (all contigs)"], "-")
        self.assertEqual(by_label["Estimated coverage"], "-")
        self.assertEqual(by_label["Annotated genes"], "-")
        self.assertEqual(by_label["Barcode loci passed"], "-")
        self.assertFalse(
            any(label.startswith("Top BLAST hit") for label in by_label)
        )

    def test_low_coverage_with_no_optional_data(self):
        findings = report_mod.key_findings(self._sparse("low_coverage"))
        self.assertTrue(findings)

    def test_no_barcode_with_no_optional_data(self):
        findings = report_mod.key_findings(self._sparse("no_barcode"))
        self.assertTrue(findings)


class TestKeyFindingSeverityThresholds(unittest.TestCase):
    """`_severity_above`/`_severity_below`'s three bands, direct and
    via the finding functions that use them."""

    def test_severity_above_bands(self):
        self.assertEqual(report_mod._severity_above(None, 2, 5), "secondary")
        self.assertEqual(report_mod._severity_above(1, 2, 5), "success")
        self.assertEqual(report_mod._severity_above(3, 2, 5), "warning")
        self.assertEqual(report_mod._severity_above(6, 2, 5), "danger")

    def test_severity_below_bands(self):
        below = report_mod._severity_below
        self.assertEqual(below(None, 0.5, 0.0), "secondary")
        self.assertEqual(below(1.0, 0.5, 0.0), "success")
        self.assertEqual(below(0.3, 0.5, 0.0), "warning")
        self.assertEqual(below(0.0, 0.5, 0.0), "danger")

    def test_contig_count_warning_band_hits_assembled_contigs_finding(self):
        findings = report_mod._assembly_outcome_finding(
            {"assembly": {"contig_count": 3, "total_bp": 100}})
        contigs = next(
            f for f in findings if f["label"] == "Assembled contigs")
        self.assertEqual(contigs["class"], "warning")

    def test_severity_warn_above_bands(self):
        warn_above = report_mod._severity_warn_above
        self.assertEqual(warn_above(None, 2), "secondary")
        self.assertEqual(warn_above(1, 2), "success")
        self.assertEqual(warn_above(3, 2), "warning")

    def test_highly_fragmented_contig_count_is_warning_not_danger(self):
        # A fragmented assembly is a real, usable result, not a
        # failure — it must never render the danger/error icon
        # (CONSTITUTION principle 7).
        findings = report_mod._assembly_outcome_finding(
            {"assembly": {"contig_count": 10, "total_bp": 100}})
        contigs = next(
            f for f in findings if f["label"] == "Assembled contigs")
        self.assertEqual(contigs["class"], "warning")

    def test_barcode_pass_fraction_danger_band(self):
        finding = report_mod._barcode_count_finding({
            "barcodes": {"loci": [{"gene": "COX1"}], "n_passed": 0},
        })
        self.assertEqual(finding["class"], "danger")

    def test_barcode_count_finding_text_names_partials_separately(self):
        finding = report_mod._barcode_count_finding({
            "barcodes": {
                "loci": [{"gene": g} for g in "ABCDEF"],
                "n_passed": 5, "n_partial": 1,
            },
        })
        self.assertEqual(finding["text"], "5/6 (+1 partial)")
        # Severity tracks the full-pass fraction only (5/6 = 0.83,
        # inside the warning band), not the partial-inclusive count
        # (§3.5) — a partial must not read as a full pass.
        self.assertEqual(finding["class"], "warning")

    def test_top_hit_identity_danger_band(self):
        finding = report_mod._top_blast_hit_finding({
            "homology": {"top_hits": [{
                "stitle": "Distant species", "pident": 60.0,
                "bitscore": 100.0,
            }]},
        })
        self.assertEqual(finding["class"], "danger")

    def test_coverage_finding_severity_follows_gate_status(self):
        for status, expected in (
            ("fail", "danger"), ("low_coverage", "warning"),
            ("ok", "success"), (None, "secondary"),
        ):
            finding = report_mod._coverage_finding({
                "coverage": {"gate": {"estimated_cov": 10, "status": status}},
            })
            self.assertEqual(finding["class"], expected, msg=status)

    def test_annotation_finding_severity_follows_annotation_status(self):
        for status, expected in (
            ("annotator_failed", "danger"), ("no_features", "danger"),
            ("ok_cds_only", "warning"), ("ok", "success"),
            (None, "secondary"),
        ):
            finding = report_mod._annotation_finding({
                "annotation": {
                    "status": status, "feature_counts": {"gene": 5},
                },
            })
            self.assertEqual(finding["class"], expected, msg=status)


class TestRenderSelfContainment(unittest.TestCase):

    # The repo's own subtitle link, plus a "Produced with Plotly" link
    # baked as a literal string into the vendored, inert plotly-basic
    # JS source (not a network fetch — no chart calls it at render
    # time yet). Neither is something this task's edits could add or
    # remove; both predate it.
    ALLOWED_EXTERNAL = (
        "github.com/qcif/daff-biosecurity-wf5",
        "https://plotly.com/",
    )

    def _render(self, metadata, **kwargs):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "report.html"
            report_mod.render(
                metadata, TEMPLATE_DIR, STATIC_DIR, out, **kwargs)
            return out.read_text()

    def test_self_contained_for_every_status(self):
        pattern = re.compile(r'(?:src|href)="http[^"]*"|url\(http[^)]*\)')
        for status in (
            "ok", "low_coverage", "no_assembly", "no_barcode", "fail",
        ):
            html = self._render(base_metadata(status))
            externals = [
                m for m in pattern.findall(html)
                if not any(allowed in m for allowed in self.ALLOWED_EXTERNAL)
            ]
            self.assertEqual(externals, [], msg=status)

    def test_sample_id_and_status_appear(self):
        html = self._render(base_metadata("ok"))
        self.assertIn("TESTSAMPLE01", html)

    def test_file_src_helpers_handle_absence_and_zero_byte(self):
        with tempfile.TemporaryDirectory() as tmp:
            zero = Path(tmp) / "zero.png"
            zero.write_bytes(b"")
            self.assertIsNone(report_mod._file_src(None, "image/png"))
            self.assertIsNone(report_mod._file_src(zero, "image/png"))
            self.assertIsNone(
                report_mod._file_src(Path(tmp) / "absent.png", "image/png"))

            nanoplot_dir = Path(tmp) / "np"
            nanoplot_dir.mkdir()
            self.assertIsNone(report_mod._nanoplot_report_src(None))
            self.assertIsNone(
                report_mod._nanoplot_report_src(nanoplot_dir))
            (nanoplot_dir / "NanoPlot-report.html").write_bytes(b"")
            self.assertIsNone(
                report_mod._nanoplot_report_src(nanoplot_dir))

            png = Path(tmp) / "some.png"
            png.write_bytes(b"\x89PNG\r\n")
            self.assertTrue(
                report_mod._file_src(png, "image/png")
                .startswith("data:image/png;base64,"))

    def test_missing_optional_artefacts_do_not_raise(self):
        with tempfile.TemporaryDirectory() as tmp:
            zero_svg = Path(tmp) / "map.svg"
            zero_svg.write_bytes(b"")
            html = self._render(
                base_metadata("ok"),
                organelle_map_svg=zero_svg,
                graph_svg=Path(tmp) / "absent.svg",
                annotation_gff=Path(tmp) / "absent.gff",
                nanoplot_raw_dir=None,
                nanoplot_clean_dir=None,
            )
            self.assertIn("TESTSAMPLE01", html)

    def test_organelle_map_svg_wired_into_context(self):
        # 43a wires the artefact into the render context (§4.3); 43b
        # is what puts it on a tab pane. Assert on the context, not on
        # visible HTML output that doesn't exist yet.
        with tempfile.TemporaryDirectory() as tmp:
            svg = Path(tmp) / "map.svg"
            svg.write_text('<svg><circle id="gene1"/></svg>')
            context = report_mod.build_context(
                base_metadata("ok"), params={},
                nanoplot_raw_dir=None, nanoplot_clean_dir=None,
                organelle_map_svg=svg, graph_svg=None, annotation_gff=None,
                barcodes_fasta=None, workflow_start=None,
            )
            self.assertEqual(
                context["organelle_map_svg"],
                '<svg><circle id="gene1"/></svg>',
            )

    def test_graph_svg_wired_into_context(self):
        # task 47 §5.2 — graph_svg is read the same way as
        # organelle_map_svg above (inlined, not a data: URI).
        with tempfile.TemporaryDirectory() as tmp:
            svg = Path(tmp) / "graph.svg"
            svg.write_text('<svg><g data-node="edge_1"/></svg>')
            context = report_mod.build_context(
                base_metadata("ok"), params={},
                nanoplot_raw_dir=None, nanoplot_clean_dir=None,
                organelle_map_svg=None, graph_svg=svg, annotation_gff=None,
                barcodes_fasta=None, workflow_start=None,
            )
            self.assertEqual(
                context["graph_svg"],
                '<svg><g data-node="edge_1"/></svg>',
            )

    def test_graph_svg_missing_renders_as_none(self):
        with tempfile.TemporaryDirectory() as tmp:
            context = report_mod.build_context(
                base_metadata("ok"), params={},
                nanoplot_raw_dir=None, nanoplot_clean_dir=None,
                organelle_map_svg=None,
                graph_svg=Path(tmp) / "absent.svg",
                annotation_gff=None, barcodes_fasta=None,
                workflow_start=None,
            )
            self.assertIsNone(context["graph_svg"])

    def test_graph_svg_zero_byte_renders_as_none(self):
        with tempfile.TemporaryDirectory() as tmp:
            zero_svg = Path(tmp) / "graph.svg"
            zero_svg.write_bytes(b"")
            context = report_mod.build_context(
                base_metadata("ok"), params={},
                nanoplot_raw_dir=None, nanoplot_clean_dir=None,
                organelle_map_svg=None, graph_svg=zero_svg,
                annotation_gff=None, barcodes_fasta=None,
                workflow_start=None,
            )
            self.assertIsNone(context["graph_svg"])

    def test_graph_tooltip_js_called_when_graph_present(self):
        # task 53 §5.2 — the client-side tooltip conversion is wired up
        # whenever a graph is rendered.
        with tempfile.TemporaryDirectory() as tmp:
            svg = Path(tmp) / "graph.svg"
            svg.write_text(
                '<svg><g data-node="edge_1"><title>e1</title></g></svg>')
            html = self._render(base_metadata("ok"), graph_svg=svg)
        self.assertIn("function promoteSvgTitleTooltips", html)
        self.assertIn(
            "promoteSvgTitleTooltips('assembly-graph', 'g[data-node]')",
            html)

    def test_graph_tooltip_js_not_called_when_graph_absent(self):
        with tempfile.TemporaryDirectory() as tmp:
            html = self._render(
                base_metadata("ok"), graph_svg=Path(tmp) / "absent.svg")
        self.assertNotIn("promoteSvgTitleTooltips('assembly-graph'", html)

    def test_graph_svg_title_children_survive_server_render(self):
        # The conversion to Bootstrap tooltips happens client-side
        # (§3.1/§3.2) — the server-rendered markup must still carry
        # task 47's plain <title> children unchanged.
        with tempfile.TemporaryDirectory() as tmp:
            svg = Path(tmp) / "graph.svg"
            svg.write_text(
                '<svg><g data-node="edge_1"><title>edge_1</title>'
                '</g></svg>')
            html = self._render(base_metadata("ok"), graph_svg=svg)
        self.assertIn(
            "<g data-node=\"edge_1\"><title>edge_1</title></g>", html)

    def test_nanoplot_report_wired_as_data_uri_in_context(self):
        with tempfile.TemporaryDirectory() as tmp:
            nanoplot_dir = Path(tmp) / "nanoplot_raw"
            nanoplot_dir.mkdir()
            (nanoplot_dir / "NanoPlot-report.html").write_text("<html></html>")
            context = report_mod.build_context(
                base_metadata("ok"), params={},
                nanoplot_raw_dir=nanoplot_dir, nanoplot_clean_dir=None,
                organelle_map_svg=None, graph_svg=None, annotation_gff=None,
                barcodes_fasta=None, workflow_start=None,
            )
            self.assertTrue(
                context["nanoplot_raw_src"].startswith(
                    "data:text/html;base64,"))


class TestReadQCParsing(unittest.TestCase):

    NANOSTATS = (
        "number_of_reads\t1242\n"
        "number_of_bases\t7900845.0\n"
        "median_read_length\t3374.0\n"
        "mean_read_length\t6361.4\n"
        "read_length_stdev\t7065.2\n"
        "n50\t13081.0\n"
        "mean_qual\t11.0\n"
        "median_qual\t11.5\n"
        "Reads >Q10:\t1002 (80.7%) 6.1Mb\n"
    )

    def test_well_formed_stats(self):
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            (d / "NanoStats.txt").write_text(self.NANOSTATS)
            stats = collate.parse_nanostats(d)
            self.assertEqual(stats["number_of_reads"], 1242)
            self.assertAlmostEqual(stats["n50"], 13081.0)
            self.assertNotIn("Reads >Q10", stats)

    def test_missing_directory(self):
        self.assertIsNone(collate.parse_nanostats(None))

    def test_missing_file(self):
        with tempfile.TemporaryDirectory() as tmp:
            self.assertIsNone(collate.parse_nanostats(Path(tmp)))

    def test_empty_file(self):
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            (d / "NanoStats.txt").touch()
            self.assertIsNone(collate.parse_nanostats(d))

    def test_malformed_file(self):
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            (d / "NanoStats.txt").write_text(
                "number_of_reads\tnot-a-number\ngarbage line with no tab\n"
            )
            self.assertIsNone(collate.parse_nanostats(d))

    def test_filter_yield_maths(self):
        raw = {"number_of_reads": 1000, "number_of_bases": 5_000_000}
        clean = {"number_of_reads": 800, "number_of_bases": 4_000_000}
        yield_ = collate.filter_yield(raw, clean)
        self.assertEqual(yield_["reads_retained"], 800)
        self.assertEqual(yield_["reads_retained_pct"], 80.0)
        self.assertEqual(yield_["bases_retained_pct"], 80.0)

    def test_filter_yield_zero_reads_edge_case(self):
        raw = {"number_of_reads": 0, "number_of_bases": 0}
        clean = {"number_of_reads": 0, "number_of_bases": 0}
        yield_ = collate.filter_yield(raw, clean)
        self.assertIsNone(yield_["reads_retained_pct"])
        self.assertIsNone(yield_["bases_retained_pct"])

    def test_filter_yield_missing_side_returns_none(self):
        self.assertIsNone(collate.filter_yield(None, {"number_of_reads": 1}))
        self.assertIsNone(collate.filter_yield({"number_of_reads": 1}, None))

    def test_read_qc_section_absent_both(self):
        section = collate.read_qc_section(None, None)
        self.assertIsNone(section["raw"])
        self.assertIsNone(section["clean"])
        self.assertIn("unavailable", section["unavailable_reason"])

    def test_read_qc_section_present(self):
        with tempfile.TemporaryDirectory() as tmp:
            raw_dir = Path(tmp) / "raw"
            clean_dir = Path(tmp) / "clean"
            raw_dir.mkdir()
            clean_dir.mkdir()
            (raw_dir / "NanoStats.txt").write_text(self.NANOSTATS)
            (clean_dir / "NanoStats.txt").write_text(self.NANOSTATS)
            section = collate.read_qc_section(raw_dir, clean_dir)
            self.assertIsNotNone(section["raw"])
            self.assertIsNotNone(section["clean"])
            self.assertIsNotNone(section["filter_yield"])


class TestIntakeFailureAndQcUnavailable(unittest.TestCase):
    """Task 61 §3.1 — the intake-failure page and the QC-unavailable
    state render, and `invalid_input` is a terminal, distinct status."""

    INTAKE = {"status": "invalid", "total_records": 5, "files": [
        {"name": "bad_sample.fastq.gz", "records": 5, "error": {
            "kind": "gzip_stream", "record": 6, "detail": "after 1 MB"}},
        {"name": "good.fastq.gz", "records": 9, "error": None},
    ]}

    def _invalid(self):
        return base_metadata(
            "invalid_input",
            sample_status_reason=(
                "bad_sample.fastq.gz is corrupt: the gzip stream breaks "
                "after read 5. Re-export or re-upload the file."),
            bundle="minimal", assembly=None, homology=None, barcodes=None,
            annotation=None, read_qc=None, intake=self.INTAKE,
            coverage={"gate": None, "estimate": None, "recruitment": None})

    def test_invalid_input_key_finding_is_distinct(self):
        findings = report_mod.key_findings(self._invalid())
        self.assertEqual(len(findings), 2)
        self.assertEqual(findings[0]["class"], "danger")
        self.assertIn("integrity check", findings[0]["text"])
        self.assertIn("bad_sample.fastq.gz", findings[0]["text"])

    def test_intake_failure_page_renders(self):
        page = _render(self._invalid())
        self.assertIn('id="intake-failure"', page)
        self.assertIn("Input reads failed the integrity check", page)
        self.assertIn("bad_sample.fastq.gz", page)
        self.assertIn("gzip_stream", page)
        self.assertIn("Invalid input reads", page)
        self.assertIn("Read QC was not run", page)
        self.assertNotIn("Recruitment &amp; coverage gate", page)

    def test_intake_failure_page_without_file_table(self):
        metadata = self._invalid()
        metadata["intake"] = None
        page = _render(metadata)
        self.assertIn('id="intake-failure"', page)
        self.assertNotIn('id="intake-files"', page)

    def test_qc_unavailable_state_renders_without_empty_table(self):
        reason = "NanoPlot read QC is unavailable for this sample (test)"
        metadata = base_metadata(
            "ok", read_qc={
                "raw": None, "clean": None, "filter_yield": None,
                "unavailable_reason": reason})
        page = _render(metadata)
        self.assertIn('id="read-qc-unavailable"', page)
        self.assertIn(reason, page)
        self.assertNotIn("<th>Raw reads</th>", page)
        warnings = report_mod.build_warnings(metadata)
        self.assertTrue(any(w["text"] == reason for w in warnings))

    def test_partial_qc_still_shows_table_and_warning(self):
        metadata = base_metadata(
            "ok", read_qc={
                "raw": {"number_of_reads": 10, "number_of_bases": 100.0},
                "clean": None, "filter_yield": None,
                "unavailable_reason": "clean reads missing"})
        page = _render(metadata)
        self.assertNotIn('id="read-qc-unavailable"', page)
        self.assertIn("<th>Raw reads</th>", page)


class TestDedupNotice(unittest.TestCase):
    """Task 71 §2.4 — the deduplication notice in the QC section."""

    @staticmethod
    def _dedup(records_in, removed, ran=True):
        return {"deduplication": {
            "ran": ran, "records_in": records_in,
            "records_out": records_in - removed, "removed": removed}}

    def test_every_read_twice_wording(self):
        metadata = base_metadata("ok", intake=self._dedup(74006, 37003))
        notice = report_mod.dedup_notice(metadata)
        self.assertEqual(
            notice,
            "37,003 duplicate reads (every read appeared twice) were "
            "removed before analysis. Raw QC below describes the file "
            "as submitted.")
        self.assertIn('id="read-qc-dedup"', _render(metadata))

    def test_partial_duplication_wording(self):
        metadata = base_metadata("ok", intake=self._dedup(100, 5))
        self.assertIn(
            "5 duplicate reads (5 of 100 submitted reads)",
            report_mod.dedup_notice(metadata))

    def test_missing_counts_still_render(self):
        metadata = base_metadata(
            "ok", intake={"deduplication": {"ran": True}})
        self.assertIn(
            "0 duplicate reads (0 of 0 submitted reads)",
            report_mod.dedup_notice(metadata))

    def test_absent_when_not_deduplicated(self):
        for intake in (
            self._dedup(10, 0, ran=False), {}, None,
        ):
            metadata = base_metadata("ok", intake=intake)
            self.assertIsNone(report_mod.dedup_notice(metadata))
            self.assertNotIn('id="read-qc-dedup"', _render(metadata))


class TestRecruitmentSection(unittest.TestCase):

    def test_present(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "recruit_stats.json"
            path.write_text(json.dumps({"reads_aligned": 10}))
            self.assertEqual(
                collate.recruitment_section(path), {"reads_aligned": 10})

    def test_absent(self):
        self.assertIsNone(collate.recruitment_section(None))


class TestRenderFailureFallback(unittest.TestCase):
    """§5.2 / §9 case 7 — a rendering defect must not take the sample's
    bundle down; COLLATE must still exit 0 with a fallback report."""

    def test_render_bundle_report_writes_fallback_on_failure(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "report.html"

            class Args:
                report_templates = Path(tmp) / "does-not-exist"
                report_static = STATIC_DIR
                params_json = None
                nanoplot_raw = None
                nanoplot_clean = None
                organelle_map_svg = None
                graph_svg = None
                annotation_gff = None
                barcodes_fasta = None
                target_fasta = None
                workflow_start = None
                out_report = out

            collate.render_bundle_report(Args(), base_metadata("ok"))
            html = out.read_text()
            self.assertIn("Report rendering failed", html)
            self.assertIn("TESTSAMPLE01", html)

    def test_no_templates_configured_touches_empty_report(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "report.html"

            class Args:
                report_templates = None
                report_static = None
                out_report = out

            collate.render_bundle_report(Args(), base_metadata("ok"))
            self.assertTrue(out.is_file())
            self.assertEqual(out.stat().st_size, 0)

    def test_collate_main_exits_zero_on_render_failure(self):
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            status_json = d / "status.json"
            status_json.write_text(json.dumps({"status": "ok"}))
            coverage_json = d / "coverage.json"
            coverage_json.write_text(json.dumps({}))
            meta_json = d / "meta.json"
            meta_json.write_text(json.dumps({
                "sample_id": "S1", "assembly_target": "animal_mt",
            }))
            bad_templates = d / "not-a-real-template-dir"
            out_report = d / "report.html"
            out_metadata = d / "metadata.json"

            argv = [
                "collate.py",
                "--meta-json", str(meta_json),
                "--status-json", str(status_json),
                "--coverage-json", str(coverage_json),
                "--report-templates", str(bad_templates),
                "--report-static", str(STATIC_DIR),
                "--out-metadata", str(out_metadata),
                "--out-report", str(out_report),
            ]
            old_argv = sys.argv
            old_cwd = Path.cwd()
            try:
                sys.argv = argv
                import os
                os.chdir(tmp)
                rc = collate.main()
            finally:
                sys.argv = old_argv
                import os
                os.chdir(old_cwd)
            self.assertEqual(rc, 0)
            self.assertIn("Report rendering failed", out_report.read_text())


class TestCssHashFilter(unittest.TestCase):
    """`css_hash` is registered as a Jinja filter (task 43a §2 — kept
    from the boilerplate for 43b's use) but no template calls it yet;
    direct unit coverage per rule 14."""

    def test_deterministic_and_length(self):
        from report.filters.css_hash import css_hash
        self.assertEqual(css_hash("same-input"), css_hash("same-input"))
        self.assertEqual(len(css_hash("x")), 10)
        self.assertEqual(len(css_hash("x", length=6)), 6)


class TestSchemaValidation(unittest.TestCase):

    def test_metadata_with_read_qc_and_recruitment_validates(self):
        import jsonschema
        metadata = base_metadata("ok", read_qc={
            "raw": {"number_of_reads": 100},
            "clean": {"number_of_reads": 90},
            "filter_yield": {"reads_retained": 90},
        })
        jsonschema.validate(metadata, SCHEMA)

    def test_metadata_with_null_read_qc_validates(self):
        import jsonschema
        jsonschema.validate(base_metadata("ok"), SCHEMA)


# ---------------------------------------------------------------------------
# Task 43b — four-tab restructure. Cases numbered against task
# 43b_report_stage_tabs.md §6.
# ---------------------------------------------------------------------------


FIXTURES_DIR = Path(__file__).resolve().parent / "fixtures"
INT_ANIMAL_METADATA = json.loads(
    (FIXTURES_DIR / "INT-ANIMAL-01.metadata.json").read_text()
)
INT_PLANT_PT_METADATA = json.loads(
    (FIXTURES_DIR / "INT-PLANT-01-pt.metadata.json").read_text()
)


class TestOrganelleTitle(unittest.TestCase):

    def test_mt_title(self):
        context = report_mod.build_context(
            base_metadata("ok", organelle="mt"), params={},
            nanoplot_raw_dir=None, nanoplot_clean_dir=None,
            organelle_map_svg=None, graph_svg=None, annotation_gff=None,
            barcodes_fasta=None, workflow_start=None,
        )
        self.assertEqual(context["title"], "Mitochondrial genome assembly")

    def test_pt_title(self):
        context = report_mod.build_context(
            base_metadata("ok", organelle="pt"), params={},
            nanoplot_raw_dir=None, nanoplot_clean_dir=None,
            organelle_map_svg=None, graph_svg=None, annotation_gff=None,
            barcodes_fasta=None, workflow_start=None,
        )
        self.assertEqual(context["title"], "Chloroplast genome assembly")

    def test_unknown_organelle_falls_back_to_default(self):
        context = report_mod.build_context(
            base_metadata("ok", organelle="unknown"), params={},
            nanoplot_raw_dir=None, nanoplot_clean_dir=None,
            organelle_map_svg=None, graph_svg=None, annotation_gff=None,
            barcodes_fasta=None, workflow_start=None,
        )
        self.assertEqual(context["title"], report_mod.DEFAULT_TITLE)
        self.assertNotIn("Mitochondrial", context["title"])
        self.assertNotIn("Chloroplast", context["title"])


class TestWallTime(unittest.TestCase):

    def test_absent_start_renders_none(self):
        ctx = report_mod.wall_time_context(None)
        self.assertIsNone(ctx["start_time"])
        self.assertIsNone(ctx["end_time"])
        self.assertIsNone(ctx["duration"])

    def test_malformed_start_falls_back(self):
        ctx = report_mod.wall_time_context("not-a-timestamp")
        self.assertEqual(ctx["start_time"], "not-a-timestamp")
        self.assertIsNone(ctx["duration"])

    def test_valid_start_computes_duration(self):
        from datetime import datetime, timedelta
        start = (datetime.now() - timedelta(hours=1, minutes=2, seconds=3))
        ctx = report_mod.wall_time_context(start.isoformat())
        self.assertIsNotNone(ctx["start_time"])
        self.assertIsNotNone(ctx["end_time"])
        self.assertRegex(ctx["duration"], r"^\d{2}:\d{2}:\d{2}$")

    def test_facility_analyst_unset_render_dash(self):
        context = report_mod.build_context(
            base_metadata("ok"), params={},
            nanoplot_raw_dir=None, nanoplot_clean_dir=None,
            organelle_map_svg=None, graph_svg=None, annotation_gff=None,
            barcodes_fasta=None, workflow_start=None,
        )
        self.assertEqual(context["facility"], "-")
        self.assertEqual(context["analyst_name"], "-")

    def test_facility_analyst_set_from_params(self):
        context = report_mod.build_context(
            base_metadata("ok"),
            params={"facility": "QCIF Lab", "analyst_name": "A. Analyst"},
            nanoplot_raw_dir=None, nanoplot_clean_dir=None,
            organelle_map_svg=None, graph_svg=None, annotation_gff=None,
            barcodes_fasta=None, workflow_start=None,
        )
        self.assertEqual(context["facility"], "QCIF Lab")
        self.assertEqual(context["analyst_name"], "A. Analyst")

    def test_facility_analyst_dash_rendered_in_html(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "report.html"
            report_mod.render(
                base_metadata("ok"), TEMPLATE_DIR, STATIC_DIR, out,
                params={},
            )
            html = out.read_text()
            self.assertIn(">-</td>", html)


class TestConfidenceClassifier(unittest.TestCase):
    """Direct unit coverage of the quadrant classifier, independent of
    rendering (task 43b §6 — "the quadrant classifier is unit-tested
    directly, at and either side of each threshold")."""

    def test_null_triplet_is_unscored(self):
        self.assertEqual(
            confidence.classify(None, 90.0), confidence.UNSCORED)
        self.assertEqual(
            confidence.classify(80.0, None), confidence.UNSCORED)
        self.assertEqual(
            confidence.classify(None, None), confidence.UNSCORED)

    def test_complete_well_referenced(self):
        self.assertEqual(
            confidence.classify(80.0, 90.0),
            confidence.COMPLETE_WELL_REFERENCED)

    def test_truncated_well_referenced(self):
        self.assertEqual(
            confidence.classify(68.75, 13.0),
            confidence.TRUNCATED_WELL_REFERENCED)

    def test_complete_under_referenced_real_examples(self):
        # INT-ANIMAL-01's real spread (task 43b §5.4) — COX3 and ATP6
        # are intact genes in an under-referenced clade, not failures.
        self.assertEqual(
            confidence.classify(39.453, 96.0),
            confidence.COMPLETE_UNDER_REFERENCED)
        self.assertEqual(
            confidence.classify(39.286, 100.0),
            confidence.COMPLETE_UNDER_REFERENCED)

    def test_fragmentary(self):
        self.assertEqual(
            confidence.classify(38.863, 68.0), confidence.FRAGMENTARY)

    def test_threshold_boundaries_pident(self):
        below = confidence.PIDENT_THRESHOLD - 0.1
        at = confidence.PIDENT_THRESHOLD
        above = confidence.PIDENT_THRESHOLD + 0.1
        qcov = confidence.QCOVHSP_THRESHOLD + 10
        self.assertEqual(
            confidence.classify(below, qcov),
            confidence.COMPLETE_UNDER_REFERENCED)
        self.assertEqual(
            confidence.classify(at, qcov),
            confidence.COMPLETE_WELL_REFERENCED)
        self.assertEqual(
            confidence.classify(above, qcov),
            confidence.COMPLETE_WELL_REFERENCED)

    def test_threshold_boundaries_qcovhsp(self):
        pident = confidence.PIDENT_THRESHOLD + 10
        below = confidence.QCOVHSP_THRESHOLD - 0.1
        at = confidence.QCOVHSP_THRESHOLD
        above = confidence.QCOVHSP_THRESHOLD + 0.1
        self.assertEqual(
            confidence.classify(pident, below),
            confidence.TRUNCATED_WELL_REFERENCED)
        self.assertEqual(
            confidence.classify(pident, at),
            confidence.COMPLETE_WELL_REFERENCED)
        self.assertEqual(
            confidence.classify(pident, above),
            confidence.COMPLETE_WELL_REFERENCED)

    def test_label_and_description_cover_every_quadrant(self):
        for q in (
            confidence.COMPLETE_WELL_REFERENCED,
            confidence.TRUNCATED_WELL_REFERENCED,
            confidence.COMPLETE_UNDER_REFERENCED,
            confidence.FRAGMENTARY,
            confidence.UNSCORED,
        ):
            self.assertTrue(confidence.label(q))
            self.assertTrue(confidence.description(q))

    def test_label_unknown_quadrant_falls_back_to_value(self):
        self.assertEqual(confidence.label("bogus"), "bogus")
        self.assertEqual(confidence.description("bogus"), "")


class TestNoCompositeScore(unittest.TestCase):
    """§5.4 rule 1 — the regression that matters most: no composite
    score exists anywhere. Mechanically checkable, not merely a style
    guideline."""

    def test_score_row_never_combines_axes(self):
        row = report_mod._score_row({
            "gene": "COX3", "pident": 39.453, "qcovhsp": 96.0,
            "bitscore": 196.0, "seqid": "contig_10", "start": 419,
        })
        # bitscore/pident/qcovhsp are legitimate single-axis fields
        # from upstream tools, not composites of the two confidence
        # axes — excluded from the forbidden-substring scan below.
        allowed = {"bitscore", "pident", "qcovhsp"}
        forbidden = (
            "confidence", "score", "combined", "mean", "weighted",
            "average",
        )
        for key in row:
            if key in allowed:
                continue
            lowered = key.lower()
            for word in forbidden:
                self.assertNotIn(
                    word, lowered,
                    msg=f"result row exposes a composite-looking key: {key}")
        # pident and qcovhsp are exposed as two separately-labelled
        # values, not reduced to one.
        self.assertIn("pident", row)
        self.assertIn("qcovhsp", row)
        self.assertNotEqual(row["pident"], row["qcovhsp"])

    def test_rendered_row_shows_both_axes_separately_labelled(self):
        html = _render(base_metadata_with_scores())
        self.assertIn("Identity (pident)", html)
        self.assertIn("Coverage (qcovhsp)", html)

    def test_low_identity_high_coverage_carries_affirmative_label(self):
        # COX3 from INT-ANIMAL-01, 39.5% identity / 96% coverage — a
        # real intact gene that must not read as a single-scale
        # failure (task 43b §6). Task 46 §7 moves the affirmative
        # wording from a visible interpretation-key row into the
        # Reference-axis tooltip, so this is retargeted there rather
        # than dropped (task 46 §3.2/§12).
        html = _render(INT_ANIMAL_METADATA)
        self.assertIn(
            "Complete gene in an under-referenced clade. This is not "
            "a failure.", html)

    def test_null_triplet_renders_unscored_not_zero(self):
        metadata = base_metadata_with_scores()
        metadata["annotation"]["cds_scores"] = [{
            "gene": "ND9", "seqid": "contig_1", "start": 1, "end": 100,
            "source": "mitos", "pident": None, "qcovhsp": None,
            "bitscore": None,
        }]
        html = _render(metadata)
        self.assertIn("unscored", html)
        # No row in this render should show a lone "0" as the
        # confidence value for the unscored feature.
        self.assertNotIn(">0%</td>", html)

    def test_bitscore_does_not_drive_cross_gene_sort_order(self):
        # A high-bitscore long gene (COX1-like) must not outrank a
        # better-covered short gene purely on bitscore — sort is by
        # genomic position only (task 43b §5.4).
        metadata = base_metadata_with_scores()
        metadata["annotation"]["cds_scores"] = [
            {
                "gene": "HIGH_BITSCORE_LONG", "seqid": "contig_1",
                "start": 500, "end": 2500, "source": "miniprot",
                "pident": 70.0, "qcovhsp": 99.0, "bitscore": 900.0,
            },
            {
                "gene": "BETTER_COVERED_SHORT", "seqid": "contig_1",
                "start": 10, "end": 110, "source": "mitos",
                "pident": 60.0, "qcovhsp": 85.0, "bitscore": 60.0,
            },
        ]
        view = report_mod.assembly_view(metadata)
        genes_in_order = [s["gene"] for s in view["cds_scores"]]
        # Sorted by (seqid, start): the short gene at start=10 comes
        # first, even though its bitscore (60.0) is far below the
        # other gene's (900.0) — bitscore never enters the sort key.
        self.assertEqual(
            genes_in_order, ["BETTER_COVERED_SHORT", "HIGH_BITSCORE_LONG"])


def base_metadata_with_scores(**overrides):
    metadata = base_metadata("ok", **overrides)
    metadata["annotation"] = {
        **metadata["annotation"],
        "cds_scores": [{
            "gene": "COX3", "seqid": "contig_1", "start": 100,
            "end": 900, "source": "miniprot",
            "pident": 39.453, "qcovhsp": 96.0, "bitscore": 196.0,
        }],
    }
    return metadata


def _render(metadata, **kwargs):
    with tempfile.TemporaryDirectory() as tmp:
        out = Path(tmp) / "report.html"
        report_mod.render(metadata, TEMPLATE_DIR, STATIC_DIR, out, **kwargs)
        return out.read_text()


class TestAssemblyView(unittest.TestCase):
    # contig_bucket()/BUCKET_COLOURS are now bin/contig_bucket.py's —
    # see scripts/tests/test_contig_bucket.py (task 52 §5.1/§5.3).

    @staticmethod
    def _c(name, cov, bucket, length=None):
        contig = {"contig": name, "coverage": cov, "bucket": bucket}
        if length is not None:
            contig["length"] = length
        return contig

    def _bars(self, contigs):
        return report_mod._coverage_chart_data(contigs)["bars"]

    def test_no_off_target_gives_no_summary_bar(self):
        bars = self._bars([
            self._c("c1", 10.0, "target"),
            self._c("c2", 5.0, "secondary"),
            self._c("c3", 7.0, "target"),
        ])
        self.assertEqual(
            [(b["label"], b["bucket"]) for b in bars],
            [("c1", "target"), ("c3", "target"), ("c2", "secondary")])

    def test_single_off_target_contig(self):
        bars = self._bars([
            self._c("c1", 10.0, "target"),
            self._c("c2", 4.0, "off-target", 100),
        ])
        summary = bars[-1]
        self.assertEqual(summary["label"], "Off-target (1 contig)")
        self.assertEqual(summary["n"], 1)
        self.assertEqual(summary["min"], 4.0)
        self.assertEqual(summary["max"], 4.0)
        self.assertEqual(summary["coverage"], 4.0)

    def test_off_target_length_weighted_mean(self):
        bars = self._bars([
            self._c("c1", 2.0, "off-target", 900),
            self._c("c2", 12.0, "off-target", 100),
            self._c("c3", 4.0, "off-target", 0),
        ])
        self.assertEqual(len(bars), 1)
        summary = bars[0]
        self.assertEqual(summary["label"], "Off-target (3 contigs)")
        # (2*900 + 12*100 + 4*0) / 1000 = 3.0; plain mean would be 6.0
        self.assertAlmostEqual(summary["coverage"], 3.0)
        self.assertTrue(summary["weighted"])
        self.assertEqual(summary["total_bp"], 1000)
        self.assertEqual(summary["min"], 2.0)
        self.assertEqual(summary["max"], 12.0)
        self.assertEqual(summary["median"], 4.0)

    def test_off_target_missing_length_falls_back_to_plain_mean(self):
        bars = self._bars([
            self._c("c1", 2.0, "off-target", 900),
            self._c("c2", 10.0, "off-target"),
        ])
        summary = bars[0]
        self.assertFalse(summary["weighted"])
        self.assertAlmostEqual(summary["coverage"], 6.0)
        self.assertIsNone(summary["total_bp"])

    def test_off_target_all_zero_length_falls_back_to_plain_mean(self):
        bars = self._bars([
            self._c("c1", 2.0, "off-target", 0),
            self._c("c2", 10.0, "off-target", 0),
        ])
        self.assertFalse(bars[0]["weighted"])
        self.assertAlmostEqual(bars[0]["coverage"], 6.0)

    def test_none_coverage_excluded_from_summary(self):
        bars = self._bars([
            self._c("c1", 10.0, "target"),
            self._c("c2", None, "off-target", 500),
            self._c("c3", 3.0, "off-target", 100),
        ])
        self.assertEqual(bars[-1]["n"], 1)
        self.assertEqual(bars[-1]["coverage"], 3.0)

    def test_only_none_coverage_off_target_gives_no_summary(self):
        bars = self._bars([
            self._c("c1", 10.0, "target"),
            self._c("c2", None, "off-target", 500),
        ])
        self.assertEqual([b["label"] for b in bars], ["c1"])

    def test_summary_max_exposes_high_depth_off_target(self):
        bars = self._bars([
            self._c("c1", 6.0, "target", 1000),
            self._c("c2", 168.0, "off-target", 10),
            self._c("c3", 2.0, "off-target", 1000),
        ])
        self.assertEqual(bars[-1]["max"], 168.0)
        self.assertGreater(bars[-1]["max"], bars[0]["coverage"])

    def test_sibling_and_unknown_fall_into_summary(self):
        view = report_mod.assembly_view({
            "assembly": {
                "contigs": [
                    {"contig": "a", "coverage": 1.0, "length": 10},
                    {"contig": "b", "coverage": 3.0, "length": 10},
                    {"contig": "c", "coverage": 5.0, "length": 10},
                ],
                "bin_metadata": {"contigs": [
                    {"contig_id": "a",
                     "classification": "sibling_organelle"},
                    {"contig_id": "b", "classification": "something_new"},
                ]},
            },
        })
        bars = view["coverage_chart"]["bars"]
        self.assertEqual(len(bars), 1)
        self.assertEqual(bars[0]["n"], 3)

    def test_log_scale_when_value_ratio_below_threshold(self):
        chart = report_mod._coverage_chart_data([
            self._c("c1", 100.0, "target"),
            self._c("c2", 4.0, "off-target", 10),
        ])
        self.assertTrue(chart["log_scale"])

    def test_linear_scale_when_value_ratio_at_or_above_threshold(self):
        chart = report_mod._coverage_chart_data([
            self._c("c1", 100.0, "target"),
            self._c("c2", 5.0, "off-target", 10),
        ])
        self.assertFalse(chart["log_scale"])

    def test_whiskers_count_towards_log_scale_ratio(self):
        chart = report_mod._coverage_chart_data([
            self._c("c1", 100.0, "target"),
            self._c("c2", 50.0, "off-target", 10),
            self._c("c3", 2.0, "off-target", 10),
        ])
        self.assertTrue(chart["log_scale"])

    def test_log_scale_when_a_value_is_zero(self):
        chart = report_mod._coverage_chart_data([
            self._c("c1", 100.0, "target"),
            self._c("c2", 0.0, "secondary"),
        ])
        self.assertTrue(chart["log_scale"])

    def test_no_log_scale_with_no_values_or_all_zero(self):
        self.assertFalse(report_mod._coverage_chart_data([])["log_scale"])
        chart = report_mod._coverage_chart_data(
            [self._c("c1", 0.0, "target")])
        self.assertFalse(chart["log_scale"])

    def test_real_fixture_chart_bars(self):
        bars = report_mod.assembly_view(
            INT_ANIMAL_METADATA)["coverage_chart"]["bars"]
        self.assertEqual(
            [(b["label"], b["bucket"]) for b in bars[:-1]],
            [("contig_10", "target")])
        self.assertEqual(bars[-1]["n"], 9)
        self.assertEqual(bars[-1]["label"], "Off-target (9 contigs)")

    def test_render_collapses_off_target_in_chart_block(self):
        html = _render(INT_ANIMAL_METADATA)
        start = html.index("var bars = ")
        end = html.index("var bucketOrder", start)
        chart_data = html[start:end]
        self.assertIn("Off-target (9 contigs)", chart_data)
        self.assertIn("contig_10", chart_data)
        self.assertNotIn("contig_5", chart_data)

    def test_real_fixture_bucket_join(self):
        view = report_mod.assembly_view(INT_ANIMAL_METADATA)
        buckets = {c["contig"]: c["bucket"] for c in view["contigs"]}
        self.assertEqual(buckets["contig_10"], "target")
        self.assertEqual(buckets["contig_5"], "off-target")

    def test_target_bp_sums_only_target_bucket_contigs(self):
        view = report_mod.assembly_view(INT_ANIMAL_METADATA)
        target_length = next(
            c["length"] for c in view["contigs"]
            if c["contig"] == "contig_10")
        self.assertEqual(view["target_bp"], target_length)

    def test_target_bp_none_when_no_contigs(self):
        view = report_mod.assembly_view(base_metadata("ok"))
        self.assertIsNone(view["target_bp"])

    def test_target_assembly_length_renders(self):
        html = _render(INT_ANIMAL_METADATA)
        self.assertIn("Total assembly length (target)", html)

    def test_graph_colour_key_renders(self):
        # task 52 §3.7 — the static colour key, rendered alongside the
        # graph thumbnail (and duplicated in the fullscreen modal).
        with tempfile.TemporaryDirectory() as tmp:
            svg = Path(tmp) / "graph.svg"
            svg.write_text('<svg><g data-node="edge_1"/></svg>')
            html = _render(INT_ANIMAL_METADATA, graph_svg=svg)
        self.assertIn("Mixed (multiple buckets)", html)
        self.assertIn("Unknown (unclassified)", html)
        self.assertIn("#9467bd", html)

    def test_graph_info_badge_no_longer_says_not_meaningful(self):
        html = _render(INT_ANIMAL_METADATA)
        self.assertNotIn("not meaningful", html)

    def test_annotator_failed_flag(self):
        metadata = base_metadata("ok")
        metadata["annotation"] = {
            "status": "annotator_failed",
            "reason": "mitos2 exited 1",
            "annotator_exit_code": 1,
        }
        view = report_mod.assembly_view(metadata)
        self.assertTrue(view["annotator_failed"])
        self.assertFalse(view["cds_only"])

    def test_cds_only_flag_plant_mt(self):
        metadata = base_metadata("ok", kingdom="plant")
        metadata["annotation"] = {
            "status": "ok_cds_only", "assembly_target": "plant_mt"}
        view = report_mod.assembly_view(metadata)
        self.assertTrue(view["cds_only"])
        self.assertFalse(view["annotator_failed"])

    def test_cds_only_flag_false_for_plant_pt(self):
        metadata = base_metadata("ok", kingdom="plant")
        metadata["annotation"] = {
            "status": "ok_cds_only", "assembly_target": "plant_pt"}
        view = report_mod.assembly_view(metadata)
        self.assertFalse(view["cds_only"])

    def test_known_gaps_rendered_as_info_list(self):
        metadata = base_metadata("ok", kingdom="plant")
        metadata["annotation"] = {
            "status": "ok", "assembly_target": "plant_pt",
            "non_cds_known_gaps": [
                {"code": "rrn4.5_not_called", "text": "rrn4.5 is missed."},
            ],
        }
        view = report_mod.assembly_view(metadata)
        self.assertEqual(len(view["known_gaps"]), 1)
        html = _render(metadata)
        self.assertIn("Known limitations of this annotation", html)
        self.assertIn('data-gap-code="rrn4.5_not_called"', html)
        self.assertNotIn("CDS-only", html)

    def test_no_known_gaps_list_when_empty(self):
        metadata = base_metadata("ok", kingdom="animal")
        metadata["annotation"] = {
            "status": "ok", "non_cds_known_gaps": []}
        html = _render(metadata)
        self.assertNotIn("Known limitations of this annotation", html)

    def test_cds_only_flag_false_for_animal(self):
        metadata = base_metadata("ok", kingdom="animal")
        metadata["annotation"] = {"status": "ok_cds_only"}
        view = report_mod.assembly_view(metadata)
        self.assertFalse(view["cds_only"])

    def test_plastid_applied_renders_target_source(self):
        html = _render(INT_PLANT_PT_METADATA)
        self.assertIn("c4_plastid_path1", html)

    def test_plastid_withheld_renders_warning(self):
        metadata = json.loads(json.dumps(INT_PLANT_PT_METADATA))
        metadata["assembly"]["bin_metadata"][
            "plastid_canonicalisation"] = {
                "branch": "canonical",
                "edge_count": 3,
                "lsc_edge": "edge_3",
                "ir_edge": "edge_2",
                "ssc_edge": "edge_1",
                "substitution_applied": False,
                "substitution_withheld_reason": "no_target_selected",
                "non_canonical_reason": None,
            }
        html = _render(metadata)
        self.assertIn("canonical structure, no", html.lower())
        warnings = report_mod.build_warnings(metadata)
        self.assertTrue(
            any("no taxonomic support" in w["text"] for w in warnings))

    def _rotation_metadata(self, *contigs, anchors=("COX1", "COX2")):
        metadata = base_metadata("ok", kingdom="animal")
        metadata["rotation"] = {
            "status": contigs[0]["status"],
            "anchors": list(anchors),
            "contigs": list(contigs),
        }
        return metadata

    def test_rotation_lines_per_status(self):
        cases = [
            ({"status": "rotated", "anchor_gene": "COX1",
              "fallback": False, "reverse_complemented": True},
             "Rotated to start at COX1 (reverse-complemented).", "info"),
            ({"status": "rotated", "anchor_gene": "COX1",
              "fallback": False, "reverse_complemented": False},
             "Rotated to start at COX1.", "info"),
            ({"status": "rotated", "anchor_gene": "COX2",
              "fallback": True, "reverse_complemented": False},
             "Rotated to start at COX2 \u2014 COX1 not found.", "info"),
            ({"status": "no_anchor"},
             "Not rotated: no anchor gene found; coordinates follow "
             "Flye's arbitrary origin.", "warning"),
            ({"status": "not_circular"},
             "Not rotated: contig is linear.", "info"),
        ]
        for contig, text, severity in cases:
            lines = report_mod.rotation_lines(
                self._rotation_metadata(contig))
            self.assertEqual(
                lines, [{"text": text, "severity": severity}])
            html = _render(self._rotation_metadata(contig))
            self.assertIn(text, html_mod.unescape(html))

    def _frame_lines(self, **frame):
        metadata = base_metadata("ok", kingdom="plant")
        metadata["rotation"] = {
            "status": "framed", "anchors": ["psbA", "ndhF"],
            "contigs": [{"status": "framed"}],
            "plant_pt_frame": {
                "lsc": "oriented", "ssc": "oriented",
                "lsc_anchor": "psbA", "ssc_anchor": "ndhF",
                "junctions": "link_consistent", **frame},
        }
        lines = report_mod.rotation_lines(metadata)
        html = html_mod.unescape(_render(metadata))
        warned = [w["text"] for w in report_mod.build_warnings(metadata)]
        for line in lines:
            self.assertIn(line["text"], html)
            self.assertEqual(
                line["text"] in warned, line["severity"] == "warning")
        return lines

    def test_plastome_frame_success_adds_no_message(self):
        for frame in (
                {}, {"lsc": "reversed", "ssc": "swapped"},
                {"ssc": "no_anchor", "ssc_anchor": None},
                {"junctions": "not_checked"}):
            self.assertEqual(self._frame_lines(**frame), [])

    def test_plastome_frame_without_lsc_anchor_is_warning(self):
        line, = self._frame_lines(lsc="no_anchor", lsc_anchor=None)
        self.assertEqual(line["severity"], "warning")
        self.assertIn("LSC orientation not set", line["text"])

    def test_plastome_unsupported_junctions_are_a_warning(self):
        line, = self._frame_lines(junctions="link_inconsistent")
        self.assertEqual(line["severity"], "warning")
        self.assertIn("does not confirm", line["text"])

    def test_rotation_notes_sit_under_genome_annotation_buttons(self):
        metadata = self._rotation_metadata({
            "status": "rotated", "anchor_gene": "COX1",
            "fallback": False, "reverse_complemented": True})
        metadata["annotation"] = {
            "status": "ok", "cds_scores": [{"id": "MP1", "gene": "COX1"}]}
        html = _render(metadata)
        heading = html.index("Genome annotation")
        buttons = html.index('data-bs-target="#confidenceModal"')
        notes = html.index('id="rotation-notes"')
        self.assertLess(heading, buttons)
        self.assertLess(buttons, notes)
        self.assertIn(
            "Rotated to start at COX1",
            html_mod.unescape(html[notes:notes + 300]))

    def test_tandem_collapsed_is_an_info_line(self):
        contig = {
            "status": "rotated", "anchor_gene": "COX1", "fallback": False,
            "reverse_complemented": False, "length_bp": 16951,
            "input_length_bp": 33905,
            "tandem": {"status": "collapsed", "copies": 2}}
        metadata = self._rotation_metadata(contig)
        lines = report_mod.rotation_lines(metadata)
        self.assertEqual(lines[1], {
            "text": "Flye assembled this contig as 2 tandem copies of the "
                    "genome (33,905 bp). One copy was kept (16,951 bp), "
                    "starting at COX1.",
            "severity": "info"})
        self.assertFalse(any(
            "tandem" in w["text"]
            for w in report_mod.build_warnings(metadata)))
        self.assertIn("2 tandem copies", html_mod.unescape(_render(metadata)))

    def test_tandem_collapsed_without_anchor_has_no_start(self):
        contig = {
            "status": "no_anchor", "length_bp": 16951,
            "input_length_bp": 33905,
            "tandem": {"status": "collapsed", "copies": 2}}
        lines = report_mod.rotation_lines(self._rotation_metadata(contig))
        self.assertTrue(lines[1]["text"].endswith("(16,951 bp)."))

    def test_tandem_unresolved_is_a_warning_on_assembly_tab(self):
        contig = {
            "status": "rotated", "anchor_gene": "COX1", "fallback": False,
            "tandem": {
                "status": "unresolved", "period_bp": 16951,
                "support": 0.768, "params": {"kmer": 31}}}
        metadata = self._rotation_metadata(contig)
        text = (
            "This contig repeats itself (period 16,951 bp, 77 % of "
            "31-mers) but the repeat does not tile the circle, so it was "
            "not collapsed. Length, gene order and barcodes may count "
            "some genes twice.")
        self.assertEqual(
            report_mod.rotation_lines(metadata)[1],
            {"text": text, "severity": "warning"})
        self.assertTrue(any(
            w["tab"] == "Assembly" and w["severity"] == "warning"
            and w["text"] == text
            for w in report_mod.build_warnings(metadata)))

    def test_tandem_single_and_not_tested_add_no_line(self):
        for status in ("single", "not_tested"):
            contig = {
                "status": "not_circular", "tandem": {"status": status}}
            lines = report_mod.rotation_lines(
                self._rotation_metadata(contig))
            self.assertEqual(len(lines), 1)

    def test_rotation_shown_nothing_when_not_configured_or_absent(self):
        metadata = self._rotation_metadata({"status": "not_configured"})
        self.assertEqual(report_mod.rotation_lines(metadata), [])
        metadata.pop("rotation")
        self.assertEqual(report_mod.rotation_lines(metadata), [])

    def test_rotation_fallback_without_anchor_list(self):
        contig = {"status": "rotated", "anchor_gene": "COX2",
                  "fallback": True}
        metadata = self._rotation_metadata(contig, anchors=())
        text = report_mod.rotation_lines(metadata)[0]["text"]
        self.assertIn("COX2", text)

    def test_rotation_multi_contig_prefixes_contig_id(self):
        metadata = self._rotation_metadata(
            {"status": "not_circular", "contig_id": "contig_2"},
            {"status": "no_anchor", "contig_id": "contig_3"})
        texts = [x["text"] for x in report_mod.rotation_lines(metadata)]
        self.assertTrue(texts[0].startswith("contig_2: "))
        self.assertTrue(texts[1].startswith("contig_3: "))

    def test_no_anchor_rotation_is_a_warning_on_assembly_tab(self):
        metadata = self._rotation_metadata({"status": "no_anchor"})
        warnings = report_mod.build_warnings(metadata)
        self.assertTrue(any(
            w["tab"] == "Assembly" and w["severity"] == "warning"
            and "Not rotated" in w["text"] for w in warnings))
        info = self._rotation_metadata({"status": "not_circular"})
        self.assertFalse(any(
            "Not rotated" in w["text"]
            for w in report_mod.build_warnings(info)))

    def test_plant_cds_only_warning_mirrors_to_overview(self):
        metadata = base_metadata("ok", kingdom="plant")
        metadata["annotation"] = {
            "status": "ok_cds_only", "assembly_target": "plant_mt"}
        warnings = report_mod.build_warnings(metadata)
        self.assertTrue(any("CDS-only" in w["text"] for w in warnings))
        html = _render(metadata)
        self.assertIn("CDS-only", html)


class TestValidationView(unittest.TestCase):

    def test_below_species_threshold_flagged(self):
        metadata = base_metadata("ok")
        metadata["homology"]["top_hits"][0]["pident"] = 85.0
        view = report_mod.validation_view(metadata)
        self.assertTrue(view["top_hits"][0]["below_species_threshold"])

    def test_above_species_threshold_not_flagged(self):
        view = report_mod.validation_view(base_metadata("ok"))
        self.assertFalse(view["top_hits"][0]["below_species_threshold"])

    def test_below_species_threshold_renders_flag_not_assignment(self):
        metadata = base_metadata("ok")
        metadata["homology"]["top_hits"][0]["pident"] = 85.0
        html = _render(metadata)
        self.assertIn("below species threshold", html)
        self.assertNotIn("taxonomic assignment:", html.lower())

    def test_sibling_split_present_for_plant_target(self):
        view = report_mod.validation_view(INT_PLANT_PT_METADATA)
        self.assertEqual(view["gate"]["target_assigned_bases"], 38120021)
        self.assertEqual(view["gate"]["sibling_assigned_bases"], 3415019)

    def test_bases_chart_is_raw_clean_recruited_in_mb(self):
        metadata = base_metadata("ok")
        metadata["read_qc"] = {
            "raw": {"number_of_bases": 7_900_845},
            "clean": {"number_of_bases": 5_761_647},
        }
        metadata["coverage"]["gate"]["total_recruited_bases"] = 5_567_855
        bases = report_mod.validation_view(metadata)["charts"]["bases"]
        self.assertEqual(bases["labels"], ["Raw", "Clean", "Recruited"])
        self.assertEqual(bases["values"], [7.9, 5.76, 5.57])

    def test_bases_chart_missing_stage_is_none_not_zero(self):
        metadata = base_metadata("ok")
        metadata["read_qc"] = {"raw": None, "clean": None}
        metadata["coverage"]["gate"].pop("total_recruited_bases", None)
        bases = report_mod.validation_view(metadata)["charts"]["bases"]
        self.assertEqual(bases["values"], [None, None, None])

    def test_total_recruited_basis_caveat_renders(self):
        metadata = base_metadata("ok")
        metadata["coverage"]["gate"]["coverage_basis"] = "total_recruited"
        html = _render(metadata)
        self.assertIn("may over-state", html)

    def test_total_recruited_after_failed_mapping_says_so(self):
        metadata = base_metadata("ok")
        metadata["coverage"]["gate"].update({
            "coverage_basis": "total_recruited",
            "configured_basis": "aligned",
            "target_merged_aligned_bases": None,
        })
        self.assertIn(
            "Mapping to the reference panel was unavailable",
            _render(metadata))

    def _basis_text(self, **gate):
        return report_mod.validation_view(
            {"coverage": {"gate": gate}})["coverage_basis_text"]

    def test_basis_text_shows_both_figures_when_they_differ(self):
        gate = {
            "coverage_basis": "target_aligned", "estimated_cov": 23.0,
            "estimated_cov_by_basis": {"target_assigned": 76.4},
        }
        text = self._basis_text(**gate)
        self.assertEqual(
            text,
            "Estimated 23.0× from bases aligned to the target reference "
            "panel; 76.4× counting whole reads.")
        metadata = base_metadata("ok")
        metadata["coverage"]["gate"].update(gate)
        self.assertIn(text, _render(metadata))

    def test_basis_text_shows_one_figure_when_close(self):
        text = self._basis_text(
            coverage_basis="target_aligned", estimated_cov=100.0,
            estimated_cov_by_basis={"target_assigned": 110.0})
        self.assertNotIn("whole reads", text)

    def test_basis_text_for_whole_read_bases(self):
        self.assertIn("whole reads assigned", self._basis_text(
            coverage_basis="target_assigned", estimated_cov=40.0))

    def test_basis_text_absent_when_basis_not_recorded(self):
        self.assertIsNone(self._basis_text(estimated_cov=40.0))
        metadata = base_metadata("ok")
        del metadata["coverage"]["gate"]["coverage_basis"]
        self.assertNotIn('id="coverage-basis"', _render(metadata))

    def test_subsampled_renders_fraction_seed_and_pre_post(self):
        metadata = base_metadata("ok")
        metadata["coverage"]["estimate"] = {
            "subsampled": True, "fraction": 0.5, "seed": 42,
            "pre_subsample_cov": 300.0, "post_subsample_cov": 150.0,
        }
        html = _render(metadata)
        self.assertIn("0.5", html)
        self.assertIn("42", html)
        self.assertIn("300.0", html)
        self.assertIn("150.0", html)

    def test_low_coverage_renders_warn_floor_warning_in_both_places(self):
        metadata = base_metadata("low_coverage")
        html = _render(metadata)
        # Both the Validation tab body and the Overview warnings
        # mirror must carry the warn-floor text (task 43b §6/§9) — at
        # least twice; Key findings' own softer framing may add a
        # third occurrence.
        self.assertGreaterEqual(
            html.count("below the coverage warn floor"), 2,
            msg="expected the warn-floor warning in both the "
                "Validation tab and the Overview mirror")
        # Task 46 §4 — Validation is tab-1 and Assembly is tab-2 in
        # the new strip order (Overview, Validation, Assembly,
        # Barcodes).
        overview_start = html.index('id="tab-0"')
        overview_end = html.index('id="tab-1"')
        validation_end = html.index('id="tab-2"')
        self.assertIn(
            "below the coverage warn floor",
            html[overview_start:overview_end])
        self.assertIn(
            "below the coverage warn floor",
            html[overview_end:validation_end])

    def test_cds_crosscheck_and_genetic_code_disagreement_surface(self):
        # Shape matches bin/annotate_summary.py's real output: `agreed`
        # / `miniprot_only` are flat lists of raw gene names (no
        # {raw, canonical} wrapper), and `annotator_only` entries carry
        # only `gene` + `reason` (no `canonical` key) — see
        # cds_crosscheck() and rescue_annotator_only()'s `held_back`.
        metadata = base_metadata("ok")
        metadata["annotation"]["cds_crosscheck"] = {
            "agreed": ["cox1_0"],
            "miniprot_only": [],
            "coordinate_conflicts": [],
            "annotator_only": [
                {"gene": "atp8_1", "reason": "overlap"},
            ],
        }
        metadata["annotation"]["genetic_code_agreement"] = False
        metadata["annotation"]["genetic_code_annotate"] = 5
        metadata["annotation"]["genetic_code_cds"] = 2
        html = _render(metadata)
        self.assertIn("cox1_0", html)
        self.assertIn("atp8_1 (overlap)", html)
        self.assertIn("different genetic-code tables", html)

    def test_crosscheck_canonical_pair_shows_canonical_not_dict_keys(self):
        # Shape matches bin/collate.py's with_canonical_names() output:
        # `agreed`/`miniprot_only` are {'raw': [...], 'canonical': [...]}
        # pairs, not flat lists. Iterating this dict directly (the
        # original bug) renders its keys ("raw"/"canonical") as badge
        # text instead of the gene names inside it.
        metadata = base_metadata("ok")
        metadata["annotation"]["cds_crosscheck"] = {
            "agreed": {"raw": ["atp6"], "canonical": ["ATP6"]},
            "miniprot_only": {"raw": ["RBCL"], "canonical": ["RBCL"]},
            "coordinate_conflicts": [],
            "annotator_only": [
                {"gene": "lagli", "reason": "off_panel",
                 "canonical": "LAGLI"},
            ],
        }
        html = _render(metadata)
        self.assertIn(">ATP6<", html)
        self.assertIn("also called: atp6", html)
        self.assertIn(">RBCL<", html)
        self.assertIn("LAGLI (off_panel)", html)
        self.assertIn("LAGLIDADG", html)
        self.assertNotIn(">raw<", html)
        self.assertNotIn(">canonical<", html)

    def test_crosscheck_unknown_annotator_only_reason_still_renders(self):
        metadata = base_metadata("ok")
        metadata["annotation"]["cds_crosscheck"] = {
            "agreed": [], "miniprot_only": [], "coordinate_conflicts": [],
            "annotator_only": [{"gene": "mystery", "reason": "a_mystery"}],
        }
        html = _render(metadata)
        self.assertIn("mystery (a_mystery)", html)
        self.assertIn("Unrecognised reason", html)

    def test_soft_fail_validation_is_terminal_content(self):
        metadata = base_metadata("fail")
        html = _render(metadata)
        self.assertIn("terminal content", html)


class TestBarcodesView(unittest.TestCase):

    def test_barcode_id_matches_extract_barcodes_convention(self):
        locus = {
            "gene": "COX1", "seqid": "contig_10", "start": "2863",
            "end": "4387",
        }
        self.assertEqual(
            report_mod._barcode_id(locus), "COX1_contig_10_2863_4387")

    def test_parse_fasta_absent_and_empty(self):
        self.assertEqual(report_mod._parse_fasta(None), {})
        with tempfile.TemporaryDirectory() as tmp:
            empty = Path(tmp) / "empty.fasta"
            empty.touch()
            self.assertEqual(report_mod._parse_fasta(empty), {})

    def test_parse_fasta_no_header_lines(self):
        # Malformed FASTA with sequence lines but no leading '>' —
        # current_id never gets set, exercising the loop's "no record
        # seen yet" branch.
        with tempfile.TemporaryDirectory() as tmp:
            fasta = Path(tmp) / "malformed.fasta"
            fasta.write_text("ACGTACGT\n")
            self.assertEqual(report_mod._parse_fasta(fasta), {})

    def test_parse_fasta_multi_record(self):
        with tempfile.TemporaryDirectory() as tmp:
            fasta = Path(tmp) / "barcodes.fasta"
            fasta.write_text(">a\nACGT\nACGT\n>b\nTTTT\n")
            seqs = report_mod._parse_fasta(fasta)
            self.assertEqual(seqs, {"a": "ACGTACGT", "b": "TTTT"})

    def test_passed_locus_carries_sequence(self):
        with tempfile.TemporaryDirectory() as tmp:
            fasta = Path(tmp) / "barcodes.fasta"
            fasta.write_text(">COX2_contig_10_2125_2792\nACGTACGT\n")
            metadata = base_metadata("ok")
            metadata["barcodes"]["loci"] = [{
                "gene": "COX2", "status": "pass", "reason": "",
                "seqid": "contig_10", "start": "2125", "end": "2792",
                "strand": "-", "identity": "0.6", "genetic_code": "5",
                "length_nt": "668",
            }]
            view = report_mod.barcodes_view(metadata, fasta)
            self.assertEqual(view["recovered"][0]["sequence"], "ACGTACGT")
            self.assertFalse(view["recovered"][0]["is_partial"])

    def test_partial_locus_carries_sequence_and_badge(self):
        with tempfile.TemporaryDirectory() as tmp:
            fasta = Path(tmp) / "barcodes.fasta"
            fasta.write_text(
                ">COX1_contig_10_2968_4384 partial=internal_stop_trimmed "
                "source=2863-4384\nACGTACGT\n")
            metadata = base_metadata("ok")
            metadata["barcodes"]["loci"] = [{
                "gene": "COX1", "status": "partial",
                "reason": "internal_stop_codon",
                "seqid": "contig_10", "start": "2968", "end": "4384",
                "strand": "-", "identity": "0.94", "genetic_code": "5",
                "length_nt": "1417", "source_start": "2863",
                "source_end": "4384", "source_length_nt": "1522",
                "n_internal_stops": "1",
            }]
            view = report_mod.barcodes_view(metadata, fasta)
            recovered = view["recovered"][0]
            self.assertEqual(recovered["sequence"], "ACGTACGT")
            self.assertTrue(recovered["is_partial"])
            self.assertNotIn(recovered, view["dropped"])

    def _primer_locus(self, **changes):
        return {
            "gene": "psbA", "status": "pass", "reason": "",
            "seqid": "path1", "start": "64", "end": "559", "strand": "+",
            "identity": "not_applicable", "genetic_code": "not_applicable",
            "length_nt": "496", "frame_ok": "not_applicable",
            "region": "trnH-psbA spacer", "method": "primers",
            "gene_overlap": "true",
            "forward_primer": "trnHf_05", "forward_start": "41",
            "forward_end": "63", "forward_mismatches": "0",
            "reverse_primer": "psbA3_f", "reverse_start": "560",
            "reverse_end": "581", "reverse_mismatches": "1",
            "weaker_products_ignored": "0",
            "forward_primer_seq": "CGCGCATGGTGGATTCACAATCC",
            "reverse_primer_seq": "GTTATGCATGAACGTAATGCTC", **changes,
        }

    def _render_barcodes(self, *loci):
        metadata = base_metadata("ok")
        metadata["barcodes"]["loci"] = list(loci)
        return report_mod.barcodes_view(metadata), _render(metadata)

    def test_primer_locus_states_region_and_method(self):
        view, html = self._render_barcodes(self._primer_locus())
        [locus] = view["recovered"]
        self.assertTrue(locus["is_primer_defined"])
        self.assertEqual(locus["overlap_warning"], "")
        self.assertEqual(locus["frame_explanation"], "")
        self.assertIn("coordinates differ", locus["region_explanation"])
        for text in ("trnH-psbA spacer", "trnHf_05", "560–581",
                     '<td class="text-muted">N/A</td>'):
            self.assertIn(text, html)
        self.assertNotIn("Not applicable", html)
        self.assertNotIn("check region", html)
        self.assertNotIn("weaker primer match", html)

    def test_primers_shown_in_a_modal_per_barcode(self):
        _, html = self._render_barcodes(
            self._primer_locus(), self._primer_locus(gene="trnL"))
        for n in (1, 2):
            self.assertEqual(
                html.count(f'data-bs-target="#primersModal{n}"'), 1)
            self.assertEqual(html.count(f'id="primersModal{n}"'), 1)
        table = html[html.index("Recovered barcodes"):
                     html.index('id="primersModal1"')]
        self.assertNotIn("trnHf_05", table)
        self.assertNotIn("CGCGCATGGTGGATTCACAATCC", table)
        for sequence in (
            "CGCGCATGGTGGATTCACAATCC", "GTTATGCATGAACGTAATGCTC",
        ):
            self.assertIn(f"<code>{sequence}</code>", html)
        self.assertNotIn("coordinates differ", table)
        self.assertIn("coordinates differ", html)
        self.assertIn("trnL: trnH-psbA spacer", html)

    def test_region_button_labels(self):
        for region, label in (
            ("trnH-psbA spacer", "Intergenic barcode"),
            ("trnL-UAA intron", "Intron barcode"),
            ("partial 16S rRNA", "rRNA barcode"),
            ("new region", "new region"),
        ):
            view, html = self._render_barcodes(
                self._primer_locus(region=region))
            self.assertEqual(view["recovered"][0]["region_label"], label)
            self.assertIn(label, html)

    def test_ignored_weaker_products_are_stated(self):
        for n, text in (("1", "1 weaker primer match ignored"),
                        ("2", "2 weaker primer matches ignored")):
            _, html = self._render_barcodes(
                self._primer_locus(weaker_products_ignored=n))
            self.assertIn(text, html)

    def test_primer_locus_away_from_gene_is_flagged(self):
        view, html = self._render_barcodes(
            self._primer_locus(gene_overlap="false"))
        self.assertIn("psbA", view["recovered"][0]["overlap_warning"])
        self.assertIn("check region", html)

    def test_dropped_primer_locus_shows_what_was_seen(self):
        no_site = {
            "status": "not_found", "reason": "primer_site_not_found",
            "start": "", "end": "", "length_nt": "", "gene_overlap": "",
            "forward_start": "", "forward_end": "",
            "forward_mismatches": "9",
            "reverse_start": "", "reverse_end": "",
            "reverse_mismatches": "",
        }
        view, html = self._render_barcodes(
            self._primer_locus(**no_site),
            self._primer_locus(status="fail", reason="multiple_products"),
            self._primer_locus(
                status="fail", reason="product_length_out_of_range"),
            self._primer_locus(
                status="not_found", reason="primers_not_paired"))
        self.assertEqual(view["recovered"], [])
        for locus in view["dropped"]:
            self.assertNotEqual(locus["reason_text"], locus["reason"])
        self.assertIn("closest site has 9 mismatches", html)
        self.assertIn("no sequence to search", html)
        self.assertIn("Found 496 nt at", html)

    def test_cds_locus_has_no_primer_view(self):
        view, _ = self._render_barcodes({
            "gene": "rbcL", "status": "pass", "region": "CDS",
            "method": "protein_alignment", "identity": "0.9"})
        self.assertFalse(view["recovered"][0]["is_primer_defined"])

    def test_cds_label_says_whether_the_gene_is_complete(self):
        for status, coverage, label in (
            ("pass", "0.98", "Full CDS"), ("pass", "0.9", "Full CDS"),
            ("pass", "0.38", "Partial CDS"),
            ("partial", "1.0", "Partial CDS"), ("pass", "", "CDS"),
        ):
            view, html = self._render_barcodes({
                "gene": "nad1", "status": status, "region": "CDS",
                "method": "protein_alignment", "identity": "0.9",
                "reference_coverage": coverage})
            self.assertEqual(view["recovered"][0]["region_label"], label)
            self.assertIn(label, html)

    def test_partial_locus_not_in_dropped_list(self):
        metadata = base_metadata("ok")
        metadata["barcodes"]["loci"] = [{
            "gene": "COX1", "status": "partial",
            "reason": "internal_stop_codon",
        }]
        view = report_mod.barcodes_view(metadata, None)
        self.assertEqual(view["dropped"], [])
        self.assertEqual(len(view["recovered"]), 1)

    def test_every_dropout_reason_renders(self):
        metadata = base_metadata("ok")
        metadata["barcodes"]["loci"] = [
            {"gene": "A", "status": "fail", "reason": "not_found"},
            {"gene": "B", "status": "fail", "reason": "invalid_length"},
            {"gene": "C", "status": "fail",
             "reason": "identity_below_floor"},
            {"gene": "D", "status": "fail",
             "reason": "internal_stop_codon"},
        ]
        html = _render(metadata)
        for reason in (
            "not_found", "invalid_length", "identity_below_floor",
            "internal_stop_codon",
        ):
            self.assertIn(reason, html, msg=reason)

    def test_barcodes_fasta_wired_as_download(self):
        with tempfile.TemporaryDirectory() as tmp:
            fasta = Path(tmp) / "barcodes.fasta"
            fasta.write_text(">COX2_contig_10_2125_2792\nACGT\n")
            html = _render(
                base_metadata("ok"), barcodes_fasta=fasta)
            self.assertIn('download="barcodes.fasta"', html)
            self.assertIn("data:text/plain;base64,", html)

    def test_download_barcodes_button_precedes_table(self):
        with tempfile.TemporaryDirectory() as tmp:
            fasta = Path(tmp) / "barcodes.fasta"
            fasta.write_text(">COX1_contig_1_1_600\nACGT\n")
            html = _render(base_metadata("ok"), barcodes_fasta=fasta)
            button_idx = html.index("Download barcodes FASTA")
            table_idx = html.index("<th>Genetic code</th>")
            self.assertLess(button_idx, table_idx)

    def test_per_locus_download_button_present_when_sequence_available(self):
        with tempfile.TemporaryDirectory() as tmp:
            fasta = Path(tmp) / "barcodes.fasta"
            fasta.write_text(">COX1_contig_1_1_600\nACGTACGT\n")
            html = _render(base_metadata("ok"), barcodes_fasta=fasta)
            self.assertIn("downloadSequenceAsFasta(this)", html)
            self.assertIn('data-sequence="ACGTACGT"', html)

    def test_per_locus_download_button_absent_without_sequence(self):
        html = _render(base_metadata("ok"))
        self.assertNotIn("downloadSequenceAsFasta(this)", html)

    def test_annotation_gff_wired_as_download(self):
        with tempfile.TemporaryDirectory() as tmp:
            gff = Path(tmp) / "annotation.gff"
            gff.write_text("##gff-version 3\n")
            html = _render(base_metadata("ok"), annotation_gff=gff)
            self.assertIn('download="organelle_annotation.gff"', html)

    def test_terminal_barcodes_tab_states_no_assembly(self):
        html = _render(base_metadata("no_assembly"))
        self.assertIn(
            "no barcode extraction was possible", html)


class TestFourTabStrip(unittest.TestCase):

    def test_exactly_four_tabs_overview_active(self):
        html = _render(base_metadata("ok"))
        self.assertEqual(html.count('role="tab"'), 4)
        for name in ("Overview", "Assembly", "Validation", "Barcodes"):
            self.assertIn(name, html)
        self.assertIn('id="tab-0-btn"', html)
        # Overview's button is the one carrying the "active" class.
        active_idx = html.index('class="nav-link active"')
        tab1_idx = html.index('id="tab-1-btn"')
        self.assertLess(active_idx, tab1_idx)

    def test_key_findings_is_inside_overview_tab_not_a_header_row(self):
        html = _render(base_metadata("ok"))
        overview_start = html.index('id="tab-0"')
        overview_end = html.index('id="tab-1"')
        key_findings_idx = html.index('id="key-findings"')
        self.assertGreater(key_findings_idx, overview_start)
        self.assertLess(key_findings_idx, overview_end)
        # And it is not part of an always-visible header above the
        # strip: the tab strip markup precedes it.
        tabs_idx = html.index('id="mainTabs"')
        self.assertLess(tabs_idx, key_findings_idx)


# ---------------------------------------------------------------------------
# Task 46 — presentation review follow-ups. Cases numbered against
# task 46_report_enhancement.md §12.
# ---------------------------------------------------------------------------


class TestBadgeRegression(unittest.TestCase):
    """§2.1 — the invisible-badge defect. These are the highest-value
    assertions in this task because the defect was invisible rather
    than loud."""

    def test_no_text_bg_string_for_every_status(self):
        for status in (
            "ok", "low_coverage", "no_assembly", "no_barcode", "fail",
        ):
            html = _render(base_metadata(status))
            self.assertNotIn("text-bg-", html, msg=status)

    def test_every_badge_carries_bg_and_foreground_class(self):
        html = _render(INT_ANIMAL_METADATA)
        for m in re.finditer(r'<span class="badge ([^"]+)"', html):
            classes = m.group(1).split()
            self.assertTrue(
                any(c.startswith("bg-") for c in classes), msg=classes)
            self.assertTrue(
                "text-white" in classes or "text-dark" in classes,
                msg=classes)

    def test_pairing_matches_task_46_table(self):
        # success/danger/secondary -> text-white; warning/info ->
        # text-dark (task 46 §2.1's luminance-derived pairing).
        from jinja2 import Environment, FileSystemLoader
        j2 = Environment(loader=FileSystemLoader(str(TEMPLATE_DIR)))
        tpl = j2.from_string(
            '{% from "macros/badge.html" import render_badge %}'
            '{{ render_badge("x", context) }}'
        )
        pairs = {
            "success": "text-white", "danger": "text-white",
            "secondary": "text-white", "warning": "text-dark",
            "info": "text-dark",
        }
        for context, foreground in pairs.items():
            html = tpl.render(context=context)
            self.assertIn(f"bg-{context}", html)
            self.assertIn(foreground, html)

    def test_sample_status_badge_renders_label_for_every_status(self):
        # Terminal statuses (task 43b §3.3) short-circuit Assembly/
        # Barcodes to a single explanatory alert that names the status
        # label directly. Non-terminal statuses convey their outcome
        # via distinct key-finding text instead (see the "partial
        # result" / outcome-text assertions elsewhere in this file),
        # not this literal label — it was deliberately dropped from
        # the Inputs panel, which isn't the right place for a result.
        for status in report_mod.TERMINAL_STATUSES:
            label = STATUS_LABELS[status]
            html = _render(base_metadata(status))
            self.assertIn(label, html, msg=status)


STATUS_LABELS = report_mod.STATUS_LABELS


class TestOverviewLayoutOrder(unittest.TestCase):
    """§3.1 / §5 — context strip, then Key findings, then warnings,
    then read QC."""

    def test_context_strip_precedes_key_findings_precedes_warnings_read_qc(
            self):
        html = _render(base_metadata("ok"))
        overview_start = html.index('id="tab-0"')
        overview_end = html.index('id="tab-1"')
        overview = html[overview_start:overview_end]
        strip_idx = overview.index("Input parameters")
        key_findings_idx = overview.index('id="key-findings"')
        warnings_idx = overview.index(">Warnings<")
        read_qc_idx = overview.index("Sequencing data quality")
        self.assertLess(strip_idx, key_findings_idx)
        self.assertLess(key_findings_idx, warnings_idx)
        self.assertLess(warnings_idx, read_qc_idx)


class TestKeyFindingsTable(unittest.TestCase):

    def test_renders_as_table_not_alert_list(self):
        html = _render(base_metadata("ok"))
        start = html.index('id="key-findings"')
        end = html.index('</table>', start)
        block = html[start:end]
        self.assertNotIn("alert-", block)
        preceding = html[max(0, start - 60):start]
        self.assertIn("<table", preceding)
        self.assertIn("table-bordered", preceding)

    def test_low_coverage_distinct_from_ok_no_failure_wording(self):
        low_html = _render(base_metadata("low_coverage"))
        # Severity is conveyed by a badge next to the value, not a row
        # tint (task 54 §3.2) — the low_coverage Outcome row carries
        # the 'info' badge class.
        self.assertIn("bg-info", low_html)
        self.assertNotIn("No organelle was assembled", low_html)


class TestTabOrder(unittest.TestCase):

    def test_validation_is_tab_1_assembly_is_tab_2(self):
        html = _render(base_metadata("ok"))
        # Validation's button precedes Assembly's, within the nav strip.
        nav_start = html.index('id="mainTabs"')
        nav_end = html.index('id="mainTabsContent"')
        nav = html[nav_start:nav_end]
        self.assertLess(nav.index("Validation"), nav.index("Assembly"))

        overview_end = html.index('id="tab-1"')
        assembly_start = html.index('id="tab-2"')
        barcodes_start = html.index('id="tab-3"')
        # Validation content (recruitment/coverage gate) is in tab-1.
        self.assertIn(
            "Recruitment", html[overview_end:assembly_start])
        # Assembly content (per-contig breakdown) is in tab-2.
        self.assertIn(
            "Assembled contig statistics",
            html[assembly_start:barcodes_start])


class TestOrganelleNames(unittest.TestCase):

    def test_mt_renders_mitochondrion(self):
        html = _render(base_metadata("ok", organelle="mt"))
        self.assertIn("Mitochondrion", html)

    def test_pt_renders_chloroplast(self):
        html = _render(base_metadata("ok", organelle="pt"))
        self.assertIn("Chloroplast", html)

    def test_unrecognised_organelle_degrades_gracefully(self):
        context = report_mod.build_context(
            base_metadata("ok", organelle="unknown"), params={},
            nanoplot_raw_dir=None, nanoplot_clean_dir=None,
            organelle_map_svg=None, graph_svg=None, annotation_gff=None,
            barcodes_fasta=None, workflow_start=None,
        )
        self.assertEqual(context["organelle_name"], "unknown")


class TestConfidenceAxisMapping(unittest.TestCase):
    """§7/§12 — the quadrant -> (completeness, reference) axis mapping,
    unit-tested directly on confidence.py, independent of rendering,
    for all five quadrants. Reference must never be 'danger'."""

    EXPECTED = {
        confidence.COMPLETE_WELL_REFERENCED: ("success", "success"),
        confidence.TRUNCATED_WELL_REFERENCED: ("warning", "success"),
        confidence.COMPLETE_UNDER_REFERENCED: ("success", "info"),
        confidence.FRAGMENTARY: ("warning", "info"),
        confidence.UNSCORED: ("unscored", "unscored"),
    }

    def test_all_five_quadrants(self):
        for quadrant, (completeness, reference) in self.EXPECTED.items():
            self.assertEqual(
                confidence.axis_severity(quadrant, confidence.COMPLETENESS),
                completeness, msg=quadrant)
            self.assertEqual(
                confidence.axis_severity(quadrant, confidence.REFERENCE),
                reference, msg=quadrant)

    def test_reference_axis_never_danger(self):
        for quadrant in self.EXPECTED:
            self.assertNotEqual(
                confidence.axis_severity(quadrant, confidence.REFERENCE),
                "danger", msg=quadrant)

    def test_reference_axis_never_danger_for_real_animal_fixture(self):
        # COX3 (39.5/96) and ATP6 (39.3/100) from INT-ANIMAL-01.
        for pident, qcovhsp in ((39.453, 96.0), (39.3, 100.0)):
            quadrant = confidence.classify(pident, qcovhsp)
            self.assertEqual(
                quadrant, confidence.COMPLETE_UNDER_REFERENCED)
            self.assertNotEqual(
                confidence.axis_severity(quadrant, confidence.REFERENCE),
                "danger")

    def test_unscored_marker_distinct_from_zero_or_low_score(self):
        metadata = base_metadata_with_scores()
        metadata["annotation"]["cds_scores"].append({
            "gene": "ND9", "seqid": "contig_1", "start": 1, "end": 100,
            "source": "mitos", "pident": None, "qcovhsp": None,
            "bitscore": None,
        })
        html = _render(metadata)
        self.assertIn("➖", html)
        self.assertNotIn(">0%</td>", html)


class TestAnnotationDetailsModal(unittest.TestCase):

    def test_modal_present_and_contains_confidence_table(self):
        html = _render(base_metadata_with_scores())
        self.assertIn('id="confidenceModal"', html)
        modal_idx = html.index('id="confidenceModal"')
        table_idx = html.index('id="confidence-table"')
        self.assertGreater(table_idx, modal_idx)
        self.assertIn("Annotation statistics", html)


class TestSiblingCaveatSeverity(unittest.TestCase):

    def test_warning_severity_in_both_tab_and_mirror(self):
        metadata = base_metadata("ok")
        metadata["coverage"]["gate"]["coverage_basis"] = "total_recruited"
        warnings = report_mod.build_warnings(metadata)
        basis_warnings = [
            w for w in warnings if "counts every recruited read" in w["text"]]
        self.assertTrue(basis_warnings)
        self.assertEqual(basis_warnings[0]["severity"], "warning")

        html = _render(metadata)
        overview_start = html.index('id="tab-0"')
        overview_end = html.index('id="tab-1"')
        validation_end = html.index('id="tab-2"')
        self.assertIn(
            "alert-warning", html[overview_start:overview_end])
        self.assertIn(
            "may over-state", html[overview_end:validation_end])
        self.assertIn(
            "alert-warning small",
            html[overview_end:validation_end])


class TestFlyeDepthRow(unittest.TestCase):
    # Task 54 §4.2 replaces this row with the coverage chart — the
    # caption now names the organelle, and the per-contig coverage
    # figures reach the chart's underlying data/script rather than a
    # formatted table cell.

    def test_present_and_labelled_for_single_contig_target(self):
        html = _render(INT_ANIMAL_METADATA)
        self.assertIn("Estimated mitochondrion coverage", html)
        view = report_mod.validation_view(INT_ANIMAL_METADATA)
        coverage = view["charts"]["coverage"]
        # INT-ANIMAL-01 was subsampled, so the middle bar is present.
        self.assertEqual(
            coverage["labels"], ["Recruited", "Subsampled", "Assembled"])
        self.assertEqual(coverage["values"], [327.52, 294.17, 123.0])

    def test_renders_every_contig_for_emit_all_target(self):
        metadata = base_metadata("ok", organelle="mt")
        metadata["assembly"]["bin_metadata"] = {
            "contigs_selected": ["contig_1", "contig_2", "contig_3"],
        }
        metadata["assembly"]["contigs"] = [
            {"contig": "contig_1", "length": 100, "coverage": 7.0,
             "circular": False},
            {"contig": "contig_2", "length": 100, "coverage": 7.0,
             "circular": False},
            {"contig": "contig_3", "length": 100, "coverage": 5.0,
             "circular": False},
        ]
        view = report_mod.validation_view(metadata)
        self.assertEqual(
            view["flye_depth"]["coverages"], [7.0, 7.0, 5.0])
        coverage = view["charts"]["coverage"]
        self.assertEqual(coverage["values"], [42.0, 7.0, 7.0, 5.0])
        self.assertEqual(
            coverage["labels"],
            ["Recruited", "Assembled (contig_1)", "Assembled (contig_2)",
             "Assembled (contig_3)"])
        html = _render(metadata)
        self.assertIn("[42.0, 7.0, 7.0, 5.0]", html)

    def test_absent_for_fail_and_no_assembly_never_renders_zero(self):
        # No zero-height Assembled bar for a status with no assembled
        # contig (principle 7) — the chart carries only the recruited
        # estimate, not a fabricated zero.
        for status in ("fail", "no_assembly"):
            metadata = base_metadata(status)
            view = report_mod.validation_view(metadata)
            self.assertIsNone(view["flye_depth"], msg=status)
            self.assertEqual(
                view["charts"]["coverage"]["labels"], ["Recruited"],
                msg=status)


# ---------------------------------------------------------------------------
# Task 54 — report UI enhancements. Cases numbered against
# task 54_report_ui_enhancements.md §9.1.
# ---------------------------------------------------------------------------


class TestSeverityBadges(unittest.TestCase):

    BADGE_CSS = {
        "success": "bg-success", "warning": "bg-warning",
        "danger": "bg-danger", "info": "bg-info", "secondary": "bg-secondary",
    }

    def test_every_severity_renders_its_badge_class(self):
        from jinja2 import Environment, FileSystemLoader
        j2 = Environment(loader=FileSystemLoader(str(TEMPLATE_DIR)))
        tpl = j2.from_string(
            '{% from "macros/severity-badge.html" import severity_badge %}'
            '{{ severity_badge(severity) }}'
        )
        for severity, css in self.BADGE_CSS.items():
            html = tpl.render(severity=severity)
            self.assertIn(css, html, msg=severity)
            # Named in words too, not colour alone (rule 7).
            self.assertIn("title=", html, msg=severity)
            self.assertIn("aria-label=", html, msg=severity)

    def test_badge_precedes_value_text_in_key_findings(self):
        html = _render(base_metadata("ok"))
        start = html.index('id="key-findings"')
        end = html.index('</table>', start)
        block = html[start:end]
        badge_idx = block.index('class="badge')
        outcome_idx = block.index('Clean recovery.')
        self.assertLess(badge_idx, outcome_idx)

    def test_no_table_class_row_tint_remains(self):
        for status in (
            "ok", "low_coverage", "no_assembly", "no_barcode", "fail",
        ):
            html = _render(base_metadata(status))
            start = html.index('id="key-findings"')
            end = html.index('</table>', start)
            self.assertNotIn("table-success", html[start:end], msg=status)
            self.assertNotIn("table-warning", html[start:end], msg=status)
            self.assertNotIn("table-danger", html[start:end], msg=status)
            self.assertNotIn("table-info", html[start:end], msg=status)
            self.assertNotIn("table-secondary", html[start:end], msg=status)

    def test_low_coverage_outcome_row_has_no_warning_or_danger_badge(self):
        findings = report_mod.key_findings(base_metadata("low_coverage"))
        outcome = next(f for f in findings if f["label"] == "Outcome")
        self.assertEqual(outcome["class"], "info")


class TestTopBlastHitCompactHint(unittest.TestCase):

    def test_top_blast_hit_carries_compact_hint(self):
        finding = report_mod._top_blast_hit_finding(base_metadata("ok"))
        self.assertTrue(finding["compact"])

    def test_other_findings_do_not_carry_compact_hint(self):
        findings = report_mod.key_findings(base_metadata("ok"))
        for f in findings:
            if f["label"] == "Top BLAST hit":
                continue
            self.assertNotIn("compact", f)

    def test_compact_hint_wraps_text_in_small_not_badge(self):
        html = _render(base_metadata("ok"))
        label_idx = html.index(">Top BLAST hit<")
        value_td_idx = html.index("<td", label_idx)
        value_td_end = html.index("</td>", value_td_idx)
        cell = html[value_td_idx:value_td_end]
        self.assertIn("<small>", cell)
        badge_idx = cell.index("badge")
        small_idx = cell.index("<small>")
        self.assertLess(badge_idx, small_idx)
        self.assertNotIn('class="small"', cell[:small_idx])


class TestGeneticCodeNames(unittest.TestCase):

    def test_known_tables_render_names(self):
        for table_id, name in (
            (1, "Standard"), (2, "Vertebrate mitochondrial"),
            (5, "Invertebrate mitochondrial"),
            (11, "Bacterial, archaeal and plant plastid"),
        ):
            self.assertEqual(
                report_mod.genetic_code_name(table_id), name)

    def test_string_table_id_accepted(self):
        self.assertEqual(
            report_mod.genetic_code_name("5"), "Invertebrate mitochondrial")

    def test_unknown_table_renders_ncbi_table_n(self):
        self.assertEqual(
            report_mod.genetic_code_name(99), "NCBI table 99")

    def test_none_renders_dash(self):
        self.assertEqual(report_mod.genetic_code_name(None), "-")

    def test_non_numeric_value_does_not_raise(self):
        self.assertEqual(
            report_mod.genetic_code_name("bogus"), "NCBI table bogus")

    def test_tooltip_names_the_raw_table_number(self):
        self.assertEqual(
            report_mod.genetic_code_tooltip(5), "NCBI translation table 5")

    def test_tooltip_empty_for_none(self):
        self.assertEqual(report_mod.genetic_code_tooltip(None), "")

    def test_tooltip_empty_for_non_numeric(self):
        self.assertEqual(report_mod.genetic_code_tooltip("bogus"), "")

    def test_applied_in_validation_tab(self):
        metadata = base_metadata("ok")
        metadata["annotation"]["genetic_code_annotate"] = 5
        metadata["annotation"]["genetic_code_cds"] = 11
        html = _render(metadata)
        self.assertIn(
            '<span title="NCBI translation table 5">'
            'Invertebrate mitochondrial</span>', html)
        self.assertIn(
            '<span title="NCBI translation table 11">'
            'Bacterial, archaeal and plant plastid</span>', html)

    def test_applied_in_barcodes_tab(self):
        metadata = base_metadata("ok")
        metadata["barcodes"]["loci"][0]["genetic_code"] = "5"
        html = _render(metadata)
        self.assertIn("Invertebrate mitochondrial", html)

    def test_unknown_id_in_barcodes_tab_renders_ncbi_table_n(self):
        metadata = base_metadata("ok")
        metadata["barcodes"]["loci"][0]["genetic_code"] = "99"
        html = _render(metadata)
        self.assertIn("NCBI table 99", html)

    def test_empty_string_genetic_code_renders_dash(self):
        metadata = base_metadata("ok")
        metadata["barcodes"]["loci"][0]["genetic_code"] = ""
        html = _render(metadata)
        # The Barcodes table row for this locus should show a dash,
        # not a stray "NCBI table " with no number.
        self.assertNotIn("NCBI table </span>", html)
        self.assertNotIn("NCBI table  ", html)


class TestSubsamplingModal(unittest.TestCase):

    def test_button_and_modal_present_when_subsampled(self):
        metadata = base_metadata("ok")
        metadata["coverage"]["estimate"] = {
            "subsampled": True, "fraction": 0.5, "seed": 42,
            "pre_subsample_cov": 300.0, "post_subsample_cov": 150.0,
        }
        html = _render(metadata)
        self.assertIn('id="subsamplingModal"', html)
        self.assertIn("Details", html)
        self.assertNotIn("Below threshold", html)
        self.assertIn("0.5", html)
        self.assertIn("42", html)
        self.assertIn("300.0", html)
        self.assertIn("150.0", html)

    def test_button_and_modal_absent_when_not_subsampled(self):
        metadata = base_metadata("ok")
        metadata["coverage"]["estimate"] = {"subsampled": False}
        html = _render(metadata)
        self.assertNotIn('id="subsamplingModal"', html)
        self.assertIn("Below threshold", html)
        self.assertIn("not performed", html)

    def test_subsampled_key_absent_renders_not_performed_text(self):
        html = _render(base_metadata("ok"))
        self.assertIn("Below threshold", html)
        self.assertNotIn('id="subsamplingModal"', html)


class TestValidationCharts(unittest.TestCase):

    def test_bases_chart_uses_gate_total_recruited_bases(self):
        metadata = base_metadata("ok")
        metadata["coverage"]["gate"]["total_recruited_bases"] = 12_345_678
        charts = report_mod.validation_view(metadata)["charts"]
        self.assertEqual(charts["bases"]["values"][2], 12.35)

    def test_coverage_chart_subsampled_bar_sits_between(self):
        metadata = base_metadata("ok")
        metadata["coverage"]["estimate"] = {
            "subsampled": True, "post_subsample_cov": 30.0,
        }
        coverage = report_mod.validation_view(metadata)["charts"]["coverage"]
        self.assertEqual(coverage["labels"][:2], ["Recruited", "Subsampled"])
        self.assertEqual(coverage["values"][:2], [42.0, 30.0])

    def test_coverage_chart_no_subsampled_bar_when_not_subsampled(self):
        metadata = base_metadata("ok")
        metadata["coverage"]["estimate"] = {"subsampled": False}
        coverage = report_mod.validation_view(metadata)["charts"]["coverage"]
        self.assertNotIn("Subsampled", coverage["labels"])

    def test_coverage_chart_floors(self):
        metadata = base_metadata("ok")
        metadata["coverage"]["gate"].update({
            "hard_min_required": 5, "warn_threshold": 20, "max_allowed": 500,
        })
        charts = report_mod.validation_view(metadata)["charts"]
        self.assertEqual(charts["coverage"]["floors"]["hard_min"], 5)
        self.assertEqual(charts["coverage"]["floors"]["warn"], 20)
        self.assertEqual(charts["coverage"]["floors"]["max"], 500)

    def test_coverage_chart_multi_contig_values(self):
        metadata = base_metadata("ok")
        metadata["assembly"]["bin_metadata"] = {
            "contigs_selected": ["contig_1", "contig_2"],
        }
        metadata["assembly"]["contigs"] = [
            {"contig": "contig_1", "length": 100, "coverage": 7.0,
             "circular": False},
            {"contig": "contig_2", "length": 100, "coverage": 5.0,
             "circular": False},
        ]
        charts = report_mod.validation_view(metadata)["charts"]
        self.assertEqual(
            charts["coverage"]["labels"],
            ["Recruited", "Assembled (contig_1)", "Assembled (contig_2)"])
        self.assertEqual(charts["coverage"]["values"], [42.0, 7.0, 5.0])

    def test_charts_render_in_html_with_values(self):
        html = _render(INT_ANIMAL_METADATA)
        self.assertNotIn('id="reads-chart"', html)
        self.assertIn('id="bases-chart"', html)
        self.assertIn('id="coverage-chart"', html)
        self.assertIn("renderLabelledBarChart('bases-chart'", html)

    def test_missing_inputs_carry_none_not_zero(self):
        # Sparse metadata with no gate, read QC or assembly figures —
        # every bar value is None rather than zero, so the JS leaves the
        # bar out or shows "not available" (principle 7).
        metadata = base_metadata("ok")
        metadata["coverage"] = {"gate": {}, "estimate": {}}
        metadata["read_qc"] = {}
        metadata["assembly"]["bin_metadata"] = {}
        charts = report_mod.validation_view(metadata)["charts"]
        self.assertEqual(charts["bases"]["values"], [None, None, None])
        self.assertEqual(charts["coverage"]["values"], [None])
        html = _render(metadata)
        self.assertIn("renderLabelledBarChart", html)


class TestReadDepth(unittest.TestCase):

    CONTIG = {
        "contig": "contig_1", "length": 100, "circular": False,
        "median": 40, "mean": 38.2, "p5": 3, "p95": 52,
        "low_depth_fraction": 0.12, "zero_depth_runs": [[1, 4], [90, 90]],
    }

    def _metadata(self, contig=None, **overrides):
        metadata = base_metadata("ok", **overrides)
        metadata["assembly"]["contigs"] = [
            {"contig": "contig_1", "length": 100, "coverage": 45.0,
             "circular": False}]
        metadata["assembly"]["bin_metadata"] = {
            "contigs_selected": ["contig_1"],
            "contigs": [{"contig_id": "contig_1",
                         "classification": "target_candidate"}]}
        metadata["assembly"]["depth"] = {
            "per_contig": [contig or self.CONTIG], "sample_median": 40}
        return metadata

    def _render(self, metadata, fraction=1.0, contig=None, text=None):
        track = {
            **(contig or self.CONTIG), "window_size": 50,
            "windows": [36.4, 40.0]}
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "depth.json"
            path.write_text(text if text is not None else json.dumps({
                "contigs": [track], "subsample_fraction": fraction,
                "low_depth_threshold": 10, "filters": {}}))
            view = report_mod.depth_view(metadata, path)
            return view, _render(metadata, depth_json=path)

    def test_chart_and_summary_line(self):
        view, page = self._render(self._metadata())
        self.assertEqual(view["tracks"][0]["bands"], [])
        self.assertIsNone(view["subsampled_pct"])
        self.assertIn("renderDepthChart('depth-chart-1'", page)
        for text in ("Median: 40×", "90% range: 3–52×",
                     "&lt;10×: 12.0%", "Zero coverage: 5 bp"):
            self.assertIn(f"{text}</span>", page)
        self.assertIn("form 2 stretches", page)
        self.assertNotIn("subsampled to", page)
        self.assertNotIn("inverted-repeat copies", page)

    def test_section_is_last_in_the_validation_tab(self):
        _, page = self._render(self._metadata())
        self.assertEqual(page.count('id="read-depth"'), 1)
        pane = page[page.index('id="tab-1"'):page.index('id="tab-2"')]
        self.assertLess(
            pane.index("Homology\n"), pane.index('id="read-depth"'))
        self.assertIn("charted in the Validation tab", page)

    def test_no_section_without_an_assembly(self):
        for status in ("fail", "no_assembly", "invalid_input"):
            with self.subTest(status=status):
                self.assertNotIn(
                    'id="read-depth"', _render(base_metadata(status)))

    def test_subsampled_fraction_is_stated(self):
        _, page = self._render(self._metadata(), fraction=0.507)
        self.assertIn("subsampled to 50.7%", page)

    def _badge_classes(self, gate=None, **values):
        contig = {
            "median": 40, "p5": 30, "p95": 50, "low_depth_fraction": 0,
            "zero_depth_runs": [], **values}
        gate = {"hard_min_required": 10, "warn_threshold": 30} \
            if gate is None else gate
        return [
            b["class"] for b in report_mod._depth_badges(contig, 10, gate)]

    def test_badge_colours(self):
        good = ["success"] * 4
        self.assertEqual(self._badge_classes(), good)
        for index, severity, values in (
            (0, "warning", {"median": 29, "p5": 20}),
            (0, "danger", {"median": 9, "p5": 7, "p95": 12}),
            (1, "warning", {"p5": 19}),
            (1, "warning", {"p95": 81}),
            (1, "danger", {"p5": 9}),
            (1, "danger", {"p5": 0}),
            (2, "warning", {"low_depth_fraction": 0.02}),
            (2, "danger", {"low_depth_fraction": 0.2}),
            (3, "warning", {"zero_depth_runs": [[1, 1]]}),
            (3, "warning", {"zero_depth_runs": [[1, 100]]}),
            (3, "danger", {"zero_depth_runs": [[1, 50], [60, 110]]}),
        ):
            with self.subTest(values=values):
                expected = list(good)
                expected[index] = severity
                self.assertEqual(self._badge_classes(**values), expected)

    def test_median_badge_is_neutral_without_gate_floors(self):
        self.assertEqual(self._badge_classes(gate={})[0], "secondary")

    def test_nothing_mapped(self):
        self.assertEqual(self._badge_classes(
            median=0, p5=0, p95=0, low_depth_fraction=1,
            zero_depth_runs=[[1, 200]]), ["danger"] * 4)

    def test_plastome_bands_match_the_map(self):
        metadata = self._metadata(
            organelle="pt", assembly_target="plant_pt")
        metadata["assembly"]["bin_metadata"]["plastid_canonicalisation"] = {
            "substitution_applied": True,
            "lsc_len": 50, "ir_len": 20, "ssc_len": 10}
        view, page = self._render(metadata)
        self.assertEqual(
            [(b["name"], b["start"], b["end"])
             for b in view["tracks"][0]["bands"]],
            [("LSC", 1, 50), ("IRb", 51, 70), ("SSC", 71, 80),
             ("IRa", 81, 100)])
        self.assertIn("inverted-repeat copies", page)

    def test_plant_mt_caption_explains_repeats(self):
        _, page = self._render(self._metadata(assembly_target="plant_mt"))
        self.assertIn("Large repeats are normal", page)
        self.assertIn("chloroplast-derived", page)

    def test_nothing_to_draw(self):
        metadata = base_metadata("ok")
        self.assertIsNone(report_mod.depth_view(metadata, None))
        for text in ("{not json", '{"contigs": []}'):
            view, page = self._render(metadata, text=text)
            self.assertIsNone(view)
            self.assertIn("Read depth not available", page)
            self.assertNotIn("renderDepthChart('depth-chart", page)

    def test_mapped_median_beside_flye_figures(self):
        metadata = self._metadata()
        chart = report_mod.assembly_view(metadata)["coverage_chart"]
        self.assertEqual(
            chart["mapped"], [{"label": "contig_1", "median": 40}])
        self.assertEqual(len(chart["bars"]), 1)
        coverage = report_mod.validation_view(metadata)["charts"]["coverage"]
        self.assertEqual(
            coverage["labels"],
            ["Recruited", "Assembled", "Mapped (median)"])
        self.assertEqual(coverage["values"], [42.0, 45.0, 40])

    def test_mapped_median_counts_towards_the_log_axis(self):
        metadata = self._metadata({**self.CONTIG, "median": 1})
        self.assertTrue(report_mod.assembly_view(
            metadata)["coverage_chart"]["log_scale"])

    def test_older_metadata_without_depth(self):
        metadata = self._metadata()
        del metadata["assembly"]["depth"]
        self.assertEqual(
            report_mod.assembly_view(metadata)["coverage_chart"]["mapped"],
            [])
        self.assertNotIn(
            "Mapped (median)", report_mod.validation_view(
                metadata)["charts"]["coverage"]["labels"])
        self.assertIn("Read depth not available", _render(metadata))


class TestAssemblyFasta(unittest.TestCase):

    def test_assembly_fasta_src_set_for_real_file(self):
        with tempfile.TemporaryDirectory() as tmp:
            fasta = Path(tmp) / "assembly.fasta"
            fasta.write_text(">contig_1\nACGT\n")
            context = report_mod.build_context(
                base_metadata("ok"), params={},
                nanoplot_raw_dir=None, nanoplot_clean_dir=None,
                organelle_map_svg=None, graph_svg=None, annotation_gff=None,
                barcodes_fasta=None, assembly_fasta=fasta,
                workflow_start=None,
            )
            self.assertTrue(
                context["assembly_fasta_src"].startswith(
                    "data:text/plain;base64,"))

    def test_assembly_fasta_src_none_for_absent_and_zero_byte(self):
        with tempfile.TemporaryDirectory() as tmp:
            zero = Path(tmp) / "zero.fasta"
            zero.write_bytes(b"")
            for path in (None, zero, Path(tmp) / "absent.fasta"):
                context = report_mod.build_context(
                    base_metadata("ok"), params={},
                    nanoplot_raw_dir=None, nanoplot_clean_dir=None,
                    organelle_map_svg=None, graph_svg=None,
                    annotation_gff=None, barcodes_fasta=None,
                    assembly_fasta=path, workflow_start=None,
                )
                self.assertIsNone(context["assembly_fasta_src"], msg=path)

    def test_render_accepts_assembly_fasta_argument(self):
        with tempfile.TemporaryDirectory() as tmp:
            fasta = Path(tmp) / "assembly.fasta"
            fasta.write_text(">contig_1\nACGT\n")
            html = _render(base_metadata("ok"), assembly_fasta=fasta)
            self.assertIn("Assembly FASTA", html)
            self.assertIn('download="organelle_assembly.fasta"', html)
            self.assertIn("copyAssemblyFastaToClipboard", html)

    def test_buttons_absent_when_fasta_not_set(self):
        html = _render(base_metadata("ok"))
        self.assertNotIn("Assembly FASTA", html)
        self.assertNotIn("copyAssemblyFastaToClipboard", html)


class TestGraphPlacement(unittest.TestCase):

    def test_assembly_graph_sits_inside_assembly_statistics(self):
        with tempfile.TemporaryDirectory() as tmp:
            svg = Path(tmp) / "graph.svg"
            svg.write_text('<svg><g data-node="edge_1"/></svg>')
            html = _render(INT_ANIMAL_METADATA, graph_svg=svg)
        stats_idx = html.index("Assembly statistics")
        graph_idx = html.index('id="assembly-graph"')
        next_section_idx = html.index("Genome annotation")
        self.assertLess(stats_idx, graph_idx)
        self.assertLess(graph_idx, next_section_idx)

    def test_colour_key_sits_outside_assembly_graph_div(self):
        with tempfile.TemporaryDirectory() as tmp:
            svg = Path(tmp) / "graph.svg"
            svg.write_text('<svg><g data-node="edge_1"/></svg>')
            html = _render(INT_ANIMAL_METADATA, graph_svg=svg)
        graph_div_start = html.index('id="assembly-graph"')
        graph_div_end = html.index('</div>', graph_div_start)
        key_idx = html.index("Mixed (multiple buckets)")
        self.assertGreater(key_idx, graph_div_end)

    def test_genome_map_heading_removed_badge_on_genome_annotation(self):
        html = _render(INT_ANIMAL_METADATA)
        self.assertNotIn("<h4>\n        Genome map", html)
        annotation_idx = html.index("Genome annotation")
        # The info badge that used to sit on "Genome map" now
        # immediately follows the Genome annotation heading.
        badge_idx = html.index("info-badge", annotation_idx)
        next_heading_idx = html.index("<h3>", annotation_idx + 1) \
            if "<h3>" in html[annotation_idx + 1:] else len(html)
        self.assertLess(badge_idx, next_heading_idx)


class TestMapTooltips(unittest.TestCase):

    def test_map_tooltip_js_called_when_map_present(self):
        with tempfile.TemporaryDirectory() as tmp:
            svg = Path(tmp) / "map.svg"
            svg.write_text(
                '<svg><g data-gene="cox1"><title>cox1</title></g></svg>')
            html = _render(base_metadata("ok"), organelle_map_svg=svg)
        self.assertIn(
            "promoteSvgTitleTooltips('organelle-map', "
            "'g[data-gene], g[data-segment]', 'map-tooltip')", html)
        self.assertIn(
            "hideSvgTooltipsAroundModal(\n    'organelle-map', "
            "'organelle-map-modal-body', "
            "'g[data-gene], g[data-segment]', 'mapModal')",
            html)

    def test_map_tooltip_js_not_called_when_map_absent(self):
        with tempfile.TemporaryDirectory() as tmp:
            html = _render(
                base_metadata("ok"),
                organelle_map_svg=Path(tmp) / "absent.svg")
        self.assertNotIn("promoteSvgTitleTooltips('organelle-map'", html)

    def test_map_svg_title_children_survive_server_render(self):
        with tempfile.TemporaryDirectory() as tmp:
            svg = Path(tmp) / "map.svg"
            svg.write_text(
                '<svg><g data-gene="cox1"><title>cox1</title></g></svg>')
            html = _render(base_metadata("ok"), organelle_map_svg=svg)
        self.assertIn(
            '<g data-gene="cox1"><title>cox1</title></g>', html)


class TestDiagnosticNotices(unittest.TestCase):

    REASON = "The picture is unavailable (test)."
    IDS = {
        "graph_svg": 'id="graph-unavailable"',
        "organelle_map_svg": 'id="map-unavailable"',
        "depth_track": 'id="depth-unavailable"',
    }
    TABS = {
        "graph_svg": "Assembly",
        "organelle_map_svg": "Assembly",
        "depth_track": "Validation",
    }

    def _metadata(self, reasons, status="ok"):
        return base_metadata(status, diagnostics={
            name: {"present": name not in reasons,
                   "unavailable_reason": reasons.get(name)}
            for name in self.IDS})

    def test_notice_shown_only_for_the_missing_picture(self):
        for name in self.IDS:
            with self.subTest(missing=name):
                metadata = self._metadata({name: self.REASON})
                page = _render(metadata)
                for other, other_id in self.IDS.items():
                    self.assertEqual(other_id in page, other == name)
                self.assertIn(
                    {"severity": "info", "tab": self.TABS[name],
                     "text": self.REASON},
                    report_mod.build_warnings(metadata))
                self.assertEqual(
                    report_mod.key_findings(metadata),
                    report_mod.key_findings(base_metadata("ok")))

    def test_no_notice_when_nothing_is_missing(self):
        not_applicable = self._metadata(
            {name: "not_applicable" for name in self.IDS}, status="fail")
        for metadata in (
            self._metadata({}), not_applicable, base_metadata("ok"),
        ):
            page = _render(metadata)
            for element_id in self.IDS.values():
                self.assertNotIn(element_id, page)
            self.assertNotIn("not_applicable", [
                w["text"] for w in report_mod.build_warnings(metadata)])


class TestShowDuplicatesSwitch(unittest.TestCase):

    SWITCH_ID = 'id="show-secondary-loci"'

    def _html(self, secondary_loci, with_map=True):
        metadata = base_metadata("ok")
        metadata["annotation"] = {
            "status": "ok", "secondary_loci": secondary_loci}
        with tempfile.TemporaryDirectory() as tmp:
            svg = Path(tmp) / "map.svg"
            if with_map:
                svg.write_text('<svg><g data-gene="cox1"></g></svg>')
            return _render(metadata, organelle_map_svg=svg)

    def test_switch_shows_count_and_is_off(self):
        html = self._html([{"gene": "ND6"}, {"gene": "ATP8"}])
        self.assertIn(self.SWITCH_ID, html)
        self.assertIn("Show duplicates (2)", html)
        switch = html[html.index(self.SWITCH_ID) - 200:
                      html.index(self.SWITCH_ID) + 200]
        self.assertNotIn("checked>", switch)
        self.assertNotIn('checked="', switch)

    def test_switch_in_button_row_with_help_in_badge(self):
        metadata = base_metadata("ok")
        metadata["annotation"] = {
            "status": "ok", "secondary_loci": [{"gene": "ND6"}],
            "cds_scores": [{"id": "MP1", "gene": "ND6"}],
        }
        with tempfile.TemporaryDirectory() as tmp:
            svg = Path(tmp) / "map.svg"
            svg.write_text('<svg><g data-gene="cox1"></g></svg>')
            html = _render(metadata, organelle_map_svg=svg)
        row_start = html.rindex(
            '<div class="d-flex', 0, html.index("Annotation statistics"))
        row = html[row_start:html.index(self.SWITCH_ID) + 1000]
        self.assertIn('data-bs-target="#confidenceModal"', row)
        switch = row[row.index('id="secondary-loci-switch"'):]
        self.assertRegex(
            switch, r'class="info-badge[^"]*"\s+title="A duplicate is')
        self.assertNotIn('class="form-text"', switch)

    def test_switch_absent_when_none_or_null(self):
        for secondary_loci in ([], None):
            with self.subTest(secondary_loci=secondary_loci):
                html = self._html(secondary_loci)
                self.assertNotIn(self.SWITCH_ID, html)
                self.assertNotIn("Show duplicates", html)

    def test_switch_absent_without_map(self):
        html = self._html([{"gene": "ND6"}], with_map=False)
        self.assertNotIn(self.SWITCH_ID, html)

    def test_count_in_assembly_view(self):
        metadata = base_metadata("ok")
        for summary, n in (({}, 0), ({"secondary_loci": None}, 0),
                           ({"secondary_loci": [{}, {}, {}]}, 3)):
            with self.subTest(summary=summary):
                metadata["annotation"] = summary
                view = report_mod.assembly_view(metadata)
                self.assertEqual(view["n_secondary_loci"], n)


class TestSecondaryLociTable(unittest.TestCase):

    TABLE_ID = 'id="secondary-loci-table"'
    PRIMARY = {
        "id": "MP1", "gene": "ND6", "seqid": "contig_10",
        "start": 4976, "end": 5465, "source": "miniprot",
        "pident": 66.0, "qcovhsp": 90.0,
    }
    SECONDARY = {
        "gene": "ND6", "seqid": "contig_10", "strand": "-",
        "start": 8377, "end": 9738, "identity": 0.2386,
        "mrna_id": "MP2", "raw_label": "NC_056779.1_ND6",
        "primary_mrna_id": "MP1", "reason": "single_copy_gene",
    }

    def _annotation(self, secondary_loci):
        return {
            "status": "ok", "cds_scores": [self.PRIMARY],
            "secondary_loci": secondary_loci,
        }

    def test_rows_joined_to_primary(self):
        rows = report_mod.secondary_rows(self._annotation([self.SECONDARY]))
        self.assertEqual(len(rows), 1)
        self.assertEqual(rows[0]["primary_start"], 4976)
        self.assertEqual(rows[0]["primary_end"], 5465)
        self.assertEqual(rows[0]["raw_label"], "NC_056779.1_ND6")

    def test_missing_primary_gives_none(self):
        orphan = {**self.SECONDARY, "primary_mrna_id": "MP9"}
        annotation = self._annotation([orphan])
        annotation["cds_scores"].append({"gene": "X"})
        rows = report_mod.secondary_rows(annotation)
        self.assertIsNone(rows[0]["primary_start"])
        self.assertIsNone(rows[0]["primary_end"])

    def test_no_rows_when_none_or_null(self):
        for secondary_loci in ([], None):
            with self.subTest(secondary_loci=secondary_loci):
                self.assertEqual(
                    report_mod.secondary_rows(
                        self._annotation(secondary_loci)), [])
        self.assertEqual(report_mod.secondary_rows({}), [])

    def test_table_in_statistics_modal(self):
        metadata = base_metadata("ok")
        metadata["annotation"] = self._annotation([self.SECONDARY])
        html = _render(metadata)
        self.assertIn(self.TABLE_ID, html)
        modal = html[html.index('id="confidenceModal"'):]
        table = modal[modal.index(self.TABLE_ID):]
        table = table[:table.index("</table>")]
        self.assertIn("8377", table)
        self.assertIn("0.2386", table)
        self.assertIn("NC_056779.1_ND6", table)
        self.assertIn("4976–5465", table)

    def test_table_absent_without_secondaries(self):
        for secondary_loci in ([], None):
            with self.subTest(secondary_loci=secondary_loci):
                metadata = base_metadata("ok")
                metadata["annotation"] = self._annotation(secondary_loci)
                html = _render(metadata)
                self.assertIn('id="confidence-table"', html)
                self.assertNotIn(self.TABLE_ID, html)


class TestBarcodesDroppedSection(unittest.TestCase):

    def test_absent_when_dropped_is_empty(self):
        html = _render(base_metadata("ok"))
        self.assertNotIn("Panel barcodes not recovered", html)

    def test_absent_when_only_partials_present(self):
        metadata = base_metadata("ok")
        metadata["barcodes"]["loci"] = [{
            "gene": "COX1", "status": "partial",
            "reason": "internal_stop_codon",
        }]
        html = _render(metadata)
        self.assertNotIn("Panel barcodes not recovered", html)

    def test_present_when_dropped_non_empty(self):
        metadata = base_metadata("ok")
        metadata["barcodes"]["loci"] = [
            {"gene": "A", "status": "fail", "reason": "not_found"},
        ]
        html = _render(metadata)
        self.assertIn("Panel barcodes not recovered", html)


if __name__ == "__main__":
    unittest.main()


class TestRecoveryFindings(unittest.TestCase):
    PARTIAL = {
        "completeness": "partial",
        "reasons": ["target_short", "loci_not_found"],
        "target_length_bp": 5340, "expected_min_bp": 15000,
        "expected_max_bp": 20000, "min_fraction": 0.8,
        "loci_not_found": ["COX1", "COX2"], "unknown_reason": None,
    }
    COMPLETE = {
        **PARTIAL, "completeness": "complete", "reasons": [],
        "target_length_bp": 16000, "loci_not_found": [],
    }
    UNKNOWN = {
        **PARTIAL, "completeness": "unknown", "reasons": [],
        "loci_not_found": [], "unknown_reason": "no length",
    }

    @staticmethod
    def _by_label(metadata):
        return {
            f["label"]: f for f in report_mod.key_findings(metadata)}

    def test_ok_partial_is_info_never_clean(self):
        outcome = self._by_label(
            base_metadata("ok", recovery=self.PARTIAL))["Outcome"]
        self.assertEqual(outcome["class"], "info")
        self.assertIn("Partial recovery", outcome["text"])
        self.assertIn("5,340 bp against an expected 15–20 kb", outcome["text"])
        self.assertIn("COX1, COX2", outcome["text"])
        self.assertNotIn("Clean recovery", outcome["text"])

    def test_ok_partial_single_clauses(self):
        for reason, present, absent in (
            ("target_short", "5,340 bp", "panel loci"),
            ("loci_not_found", "panel loci", "5,340 bp"),
        ):
            rec = {**self.PARTIAL, "reasons": [reason]}
            text = self._by_label(
                base_metadata("ok", recovery=rec))["Outcome"]["text"]
            self.assertIn(present, text)
            self.assertNotIn(absent, text)

    def test_low_coverage_partial_appends(self):
        outcome = self._by_label(
            base_metadata("low_coverage", recovery=self.PARTIAL))["Outcome"]
        self.assertEqual(outcome["class"], "info")
        self.assertIn("warn floor", outcome["text"])
        self.assertIn("Partial recovery", outcome["text"])

    def test_low_coverage_complete_unchanged(self):
        text = self._by_label(
            base_metadata("low_coverage", recovery=self.COMPLETE)
        )["Outcome"]["text"]
        self.assertNotIn("Partial recovery", text)

    def test_unknown_is_secondary(self):
        outcome = self._by_label(
            base_metadata("ok", recovery=self.UNKNOWN))["Outcome"]
        self.assertEqual(outcome["class"], "secondary")
        self.assertIn("could not be assessed", outcome["text"])

    def test_complete_is_clean(self):
        outcome = self._by_label(
            base_metadata("ok", recovery=self.COMPLETE))["Outcome"]
        self.assertEqual(outcome["text"], "Clean recovery.")

    def test_target_length_row(self):
        short = self._by_label(base_metadata("ok", recovery=self.PARTIAL))
        row = short["Organelle target length"]
        self.assertEqual(row["class"], "info")
        self.assertEqual(row["text"], "5,340 bp (expected 15–20 kb)")
        ok = self._by_label(base_metadata("ok", recovery=self.COMPLETE))
        self.assertEqual(ok["Organelle target length"]["class"], "success")
        self.assertNotIn(
            "Organelle target length", self._by_label(base_metadata("ok")))

    def test_open_ended_and_unknown_range_text(self):
        self.assertEqual(report_mod.expected_range_text(
            {"expected_min_bp": 200000, "expected_max_bp": None}),
            "≥ 200 kb")
        self.assertEqual(report_mod.expected_range_text(
            {"expected_min_bp": None}), "unknown")

    def test_warnings_mirror_tabs(self):
        warnings = report_mod.build_warnings(
            base_metadata("ok", recovery=self.PARTIAL))
        tabs = {w["tab"]: w["severity"] for w in warnings}
        self.assertEqual(tabs["Assembly"], "info")
        self.assertEqual(tabs["Validation"], "info")
        none = report_mod.build_warnings(
            base_metadata("ok", recovery=self.COMPLETE))
        self.assertFalse(any("partial recovery" in w["text"] for w in none))

    def test_render_never_clean_for_partial(self):
        html = _render(base_metadata("ok", recovery=self.PARTIAL))
        self.assertNotIn("Clean recovery.", html)
        self.assertIn("Organelle target length", html)


class TestLongTarget(unittest.TestCase):
    LONG = {
        **TestRecoveryFindings.COMPLETE, "target_length_bp": 33905,
        "max_size_tested": True, "size_findings": ["target_long"],
    }

    @staticmethod
    def _rotation(status):
        return {"contigs": [{
            "contig_id": "c1", "tandem": {"status": status, "copies": 2}}]}

    def test_absent_when_not_long_or_older_metadata(self):
        for recovery in (None, TestRecoveryFindings.COMPLETE):
            metadata = base_metadata("ok", recovery=recovery)
            self.assertEqual(report_mod.long_target_text(metadata), "")
            self.assertNotIn('id="long-target-note"', _render(metadata))

    def test_info_line_on_overview_and_assembly(self):
        metadata = base_metadata("ok", recovery=self.LONG)
        text = report_mod.long_target_text(metadata)
        self.assertIn("33,905 bp, longer than the expected 15–20 kb", text)
        self.assertNotIn("tandem copies were collapsed", text)
        self.assertIn(
            {"severity": "info", "tab": "Assembly", "text": text},
            report_mod.build_warnings(metadata))
        findings = {
            f["label"]: f for f in report_mod.key_findings(metadata)}
        self.assertEqual(
            findings["Organelle target length"]["class"], "info")
        self.assertIn('id="long-target-note"', _render(metadata))

    def test_same_line_mentions_tandem_collapse(self):
        for status, expected in (("collapsed", True), ("single", False)):
            text = report_mod.long_target_text(base_metadata(
                "ok", recovery=self.LONG, rotation=self._rotation(status)))
            self.assertEqual(
                "tandem copies were collapsed" in text, expected)


class TestBarcodeFrameMarker(unittest.TestCase):
    def _html(self, **locus):
        metadata = base_metadata("ok")
        metadata["barcodes"]["loci"][0].update(locus)
        return _render(metadata)

    def test_marker_only_when_frame_is_broken(self):
        self.assertIn(
            report_mod.BARCODE_FRAME_EXPLANATION,
            self._html(frame_ok="false"))
        for locus in ({"frame_ok": "true"}, {}):
            self.assertNotIn(
                report_mod.BARCODE_FRAME_EXPLANATION, self._html(**locus))

    def test_marker_uses_bootstrap_tooltip(self):
        self.assertIn(
            'data-bs-toggle="tooltip" '
            f'title="{report_mod.BARCODE_FRAME_EXPLANATION}"',
            self._html(frame_ok="false"))


class TestBarcodeGeneticCodeBadge(unittest.TestCase):
    def _html(self, table_id):
        metadata = base_metadata("ok")
        metadata["barcodes"]["loci"][0]["genetic_code"] = table_id
        return _render(metadata)

    def test_badge_shows_id_with_name_in_tooltip(self):
        self.assertIn(
            '<span class="badge bg-secondary text-white" '
            'data-bs-toggle="tooltip" title="Invertebrate mitochondrial '
            '(NCBI translation table 5)">5</span>',
            self._html("5"))

    def test_no_badge_without_a_table_id(self):
        for table_id in (None, ""):
            self.assertNotIn(
                "(NCBI translation table", self._html(table_id))


INFO_BADGE_IMPORT = (
    '{% from "macros/info-badge.html" import info_badge %}')
VOID_TAGS = {
    "area", "base", "br", "col", "embed", "hr", "img", "input", "link",
    "meta", "source", "track", "wbr",
}
DOC_PREFIX = "doc-"


class _PageParser(HTMLParser):
    """Collects each element's attributes, and whether it sits inside a
    `.modal`."""

    def __init__(self):
        super().__init__()
        self.stack = []
        self.elements = []

    def handle_starttag(self, tag, attrs):
        attrs = dict(attrs)
        classes = (attrs.get("class") or "").split()
        self.elements.append({
            "tag": tag, "attrs": attrs, "classes": classes,
            "in_modal": any(is_modal for _, is_modal in self.stack),
        })
        if tag not in VOID_TAGS:
            self.stack.append((tag, "modal" in classes))

    def handle_startendtag(self, tag, attrs):
        self.handle_starttag(tag, attrs)
        if tag not in VOID_TAGS:
            self.stack.pop()

    def handle_endtag(self, tag):
        for i in range(len(self.stack) - 1, -1, -1):
            if self.stack[i][0] == tag:
                del self.stack[i:]
                return


def _elements(html):
    parser = _PageParser()
    parser.feed(html)
    return parser.elements


class TestInfoBadgeMacro(unittest.TestCase):

    def _badge(self, source):
        j2 = Environment(loader=FileSystemLoader(str(TEMPLATE_DIR)))
        html = j2.from_string(INFO_BADGE_IMPORT + source).render()
        badges = [e for e in _elements(html) if "info-badge" in e["classes"]]
        self.assertEqual(len(badges), 1, msg=html)
        return badges[0], html

    def test_plain_string_is_the_tooltip(self):
        badge, _ = self._badge('{{ info_badge("Plain text.") }}')
        self.assertEqual(badge["tag"], "span")
        self.assertEqual(badge["attrs"]["title"], "Plain text.")
        self.assertNotIn("data-bs-html", badge["attrs"])

    def test_block_markup_is_escaped_in_source_and_decodes_back(self):
        badge, html = self._badge(
            "{% call info_badge() %}\n<b>Raw</b>: all<br>x\n{% endcall %}")
        self.assertIn("&lt;b&gt;Raw&lt;/b&gt;", html)
        self.assertEqual(badge["attrs"]["title"], "<b>Raw</b>: all<br>x")
        self.assertEqual(badge["attrs"]["data-bs-html"], "true")

    def test_special_characters_stay_inside_the_attribute(self):
        text = """a "quoted" <5x & it's <img src=x>"""
        for source in (
            "{{ info_badge('" + text.replace("'", "\\'") + "') }}",
            "{% call info_badge() %}" + text + "{% endcall %}",
        ):
            badge, _ = self._badge(source)
            self.assertEqual(badge["attrs"]["title"], text, msg=source)

    def test_modal_badge_is_a_labelled_button(self):
        badge, _ = self._badge(
            '{{ info_badge(modal="doc-x", about="the gate") }}')
        self.assertEqual(badge["tag"], "button")
        attrs = badge["attrs"]
        self.assertEqual(attrs["type"], "button")
        self.assertEqual(attrs["data-bs-toggle"], "modal")
        self.assertEqual(attrs["data-bs-target"], "#doc-x")
        self.assertEqual(attrs["aria-label"], "About the gate")
        self.assertNotIn("title", attrs)
        self.assertIn("text-primary", badge["classes"])

    def test_tooltip_only_badge_has_no_modal_attributes(self):
        badge, _ = self._badge('{{ info_badge("How.") }}')
        for attr in ("data-bs-toggle", "data-bs-target", "aria-label"):
            self.assertNotIn(attr, badge["attrs"])
        self.assertNotIn("text-primary", badge["classes"])


DOC_DEPTH = {
    "low_depth_threshold": 5,
    "contigs": [{
        "contig": "contig_1", "length": 100, "circular": True,
        "window_size": 50, "depth": [40.0, 42.0], "median": 41.0,
        "mean": 41.0, "p5": 30.0, "p95": 50.0,
        "low_depth_fraction": 0.0, "zero_depth_runs": [],
    }],
}


class TestDocModals(unittest.TestCase):

    def _full_render(self, metadata):
        """Render with a graph and a depth track, so that every badge
        that can appear does."""
        with tempfile.TemporaryDirectory() as tmp:
            svg = Path(tmp) / "graph.svg"
            svg.write_text('<svg><g data-node="edge_1"/></svg>')
            depth = Path(tmp) / "depth.json"
            depth.write_text(json.dumps(DOC_DEPTH))
            return _render(metadata, graph_svg=svg, depth_json=depth)

    def _doc_ids(self, html):
        return {
            e["attrs"]["id"] for e in _elements(html)
            if "doc-modal" in e["classes"]}

    def _pages(self):
        yield "animal_mt", self._full_render(INT_ANIMAL_METADATA)
        yield "plant_pt", self._full_render(INT_PLANT_PT_METADATA)
        yield "no extras", _render(INT_ANIMAL_METADATA)
        for status in report_mod.STATUS_LABELS:
            metadata = base_metadata_with_scores()
            metadata["sample_status"] = status
            yield status, _render(metadata)

    def test_triggers_and_modals_match_one_to_one(self):
        for name, html in self._pages():
            elements = _elements(html)
            modals = [
                e["attrs"]["id"] for e in elements
                if "modal" in e["classes"]
                and e["attrs"].get("id", "").startswith(DOC_PREFIX)]
            targets = {
                e["attrs"]["data-bs-target"][1:] for e in elements
                if e["attrs"].get("data-bs-target", "").startswith(
                    "#" + DOC_PREFIX)}
            self.assertEqual(sorted(modals), sorted(targets), msg=name)

    def test_no_doc_modal_is_nested_in_another_modal(self):
        for name, html in self._pages():
            for e in _elements(html):
                if "doc-modal" in e["classes"]:
                    self.assertFalse(e["in_modal"], msg=(name, e))

    def test_only_the_annotation_confidence_badge_is_inside_a_modal(self):
        html = self._full_render(INT_ANIMAL_METADATA)
        inside = [
            e["attrs"]["data-bs-target"] for e in _elements(html)
            if "info-badge-modal" in e["classes"] and e["in_modal"]]
        self.assertEqual(inside, ["#doc-annotation-confidence"])
        title = html[html.index('id="confidenceModalLabel"'):]
        title = title[:title.index("</h5>")]
        self.assertIn('data-bs-target="#doc-annotation-confidence"', title)

    def test_element_ids_are_unique(self):
        for name, html in self._pages():
            ids = [
                e["attrs"]["id"] for e in _elements(html)
                if e["attrs"].get("id")]
            repeated = {i for i in ids if ids.count(i) > 1}
            self.assertEqual(repeated, set(), msg=name)

    def test_annotation_confidence_absent_without_its_table(self):
        for metadata in (base_metadata("ok"), base_metadata("fail")):
            self.assertNotIn("doc-annotation-confidence", _render(metadata))

    def test_modals_by_target(self):
        shared = {
            "doc-status", "doc-coverage-gate", "doc-homology",
            "doc-read-depth", "doc-assembly-graph", "doc-annotation",
            "doc-annotation-confidence", "doc-barcodes"}
        self.assertEqual(
            self._doc_ids(self._full_render(INT_ANIMAL_METADATA)),
            shared | {"doc-annotation-crosscheck"})
        self.assertEqual(
            self._doc_ids(self._full_render(INT_PLANT_PT_METADATA)),
            shared | {"doc-plastid-structure"})

    def test_modals_on_terminal_reports(self):
        gate = {
            "doc-status", "doc-coverage-gate", "doc-annotation-crosscheck"}
        for status, expected in (
            ("fail", gate), ("no_assembly", gate),
            ("invalid_input", {"doc-status"}),
        ):
            html = _render(base_metadata(status))
            self.assertEqual(self._doc_ids(html), expected, msg=status)

    def test_status_modal_marks_the_current_outcome(self):
        for status, label in report_mod.STATUS_LABELS.items():
            html = _render(base_metadata(status))
            start = html.index('id="doc-status-table"')
            table = html[start:html.index("</table>", start)]
            rows = table.split("<tr")[1:]
            self.assertEqual(len(rows), len(report_mod.STATUS_LABELS))
            current = [row for row in rows if "This sample" in row]
            self.assertEqual(len(current), 1, msg=status)
            self.assertIn(label, current[0])
            for row in rows:
                self.assertNotIn("<td></td>", row)

    def test_barcode_modal_covers_primers_only_when_used(self):
        metadata = base_metadata("ok")
        self.assertNotIn("doc-barcodes-primers", _render(metadata))
        locus = {
            "gene": "psbA", "region": "trnH-psbA spacer",
            "method": "primers", "status": "not_found",
            "reason": "primer_site_not_found", "gene_overlap": "",
            "weaker_products_ignored": "0"}
        for side in ("forward", "reverse"):
            locus.update({
                f"{side}_primer": "p", f"{side}_start": "",
                f"{side}_end": "", f"{side}_mismatches": "9"})
        metadata["barcodes"]["loci"].append(locus)
        self.assertIn("doc-barcodes-primers", _render(metadata))

    def test_plastid_graph_guide_moved_into_the_graph_modal(self):
        html = self._full_render(INT_PLANT_PT_METADATA)
        self.assertNotIn("plastidGraphGuideModal", html)
        start = html.index('id="doc-assembly-graph"')
        self.assertIn(
            "The same genome as a ring",
            html[start:html.index('id="doc-plastid-structure"')])
        self.assertNotIn(
            "The same genome as a ring",
            self._full_render(INT_ANIMAL_METADATA))

    def test_homology_threshold_follows_the_constant(self):
        with mock.patch.object(
                report_mod, "SPECIES_IDENTITY_THRESHOLD", 93.5):
            html = _render(base_metadata("ok"))
        self.assertIn("93.5%", html[html.index('id="doc-homology"'):])

    def _coverage_zones(self, cov, **floors):
        metadata = base_metadata("ok")
        metadata["coverage"]["gate"].update(
            estimated_cov=cov, **{
                "hard_min_required": 4, "warn_threshold": 31,
                "max_allowed": 77, **floors})
        html = _render(metadata)
        if 'id="doc-coverage-zones"' not in html:
            return None
        zones = html[html.index('id="doc-coverage-zones"'):].split(
            '<div class="col ')[1:5]
        return zones

    def test_coverage_zones_use_the_samples_floors(self):
        for cov, name in (
            (3.9, "Fail"), (4, "Low coverage"), (31, "OK"), (77, "OK"),
            (77.1, "OK, subsampled"),
        ):
            zones = self._coverage_zones(cov)
            for text, zone in zip(
                ("below 4×", "4× to 31×", "31× to 77×", "above 77×"), zones,
            ):
                self.assertIn(text, zone)
            current = [z for z in zones if "This sample" in z]
            self.assertEqual(len(current), 1, msg=cov)
            self.assertIn(f"<b>{name}</b>", current[0])

    def test_coverage_zones_without_floors_or_estimate(self):
        self.assertIsNone(self._coverage_zones(40, warn_threshold=None))
        for zone in self._coverage_zones(None):
            self.assertNotIn("This sample", zone)

    def test_only_animal_mt_claims_a_second_annotator(self):
        for target, expected in (
            ("animal_mt", True), ("plant_mt", False), ("plant_pt", False),
        ):
            html = _render(base_metadata("ok", assembly_target=target))
            self.assertEqual(
                "two independent tools" in html, expected, msg=target)

    def _confidence_grid(self):
        html = _render(base_metadata_with_scores())
        start = html.index('id="doc-confidence-grid"')
        return html[start:html.index("</table>", start)]

    def test_confidence_thresholds_follow_the_constants(self):
        with mock.patch.object(confidence, "PIDENT_THRESHOLD", 41.5), \
                mock.patch.object(confidence, "QCOVHSP_THRESHOLD", 63.0):
            grid = self._confidence_grid()
        self.assertIn("Identity 41.5% or more", grid)
        self.assertIn("Identity below 41.5%", grid)
        self.assertIn("Coverage 63% or more", grid)
        self.assertIn("Coverage below 63%", grid)

    def test_confidence_grid_cells_match_the_classifier(self):
        cells = re.findall(
            r'<div class="fw-bold">([^<]+)</div>', self._confidence_grid())
        high, low = 100.0, 0.0
        self.assertEqual(cells, [
            confidence.label(confidence.classify(pident, qcovhsp))
            for pident in (high, low) for qcovhsp in (low, high)])


class TestRichTooltips(unittest.TestCase):

    def _titles(self, metadata):
        return [
            e["attrs"]["title"] for e in _elements(_render(metadata))
            if e["attrs"].get("data-bs-html") == "true"]

    def test_subsampled_entry_follows_subsampling(self):
        metadata = base_metadata("ok")
        for subsampled in (True, False):
            metadata["coverage"]["estimate"]["subsampled"] = subsampled
            title = next(
                t for t in self._titles(metadata) if "Assembled" in t)
            self.assertEqual("<b>Subsampled</b>" in title, subsampled)

    def test_per_contig_coverage_mentions_diamonds_only_when_drawn(self):
        metadata = base_metadata("ok")
        metadata["assembly"]["contigs"] = [{
            "contig": "contig_1", "length": 16000, "coverage": 40,
            "circular": True}]
        for depth in (
            None, {"per_contig": [{"contig": "contig_1", "median": 41.0}]},
        ):
            metadata["assembly"]["depth"] = depth
            title = next(
                t for t in self._titles(metadata) if "<b>Bars</b>" in t)
            self.assertEqual("<b>Diamonds</b>" in title, depth is not None)

    def test_gate_statuses_are_listed_by_their_badge_names(self):
        title = next(
            t for t in self._titles(base_metadata("ok")) if "warn floor" in t)
        for status in ("ok", "low_coverage", "fail"):
            self.assertIn(f"<b>{status}</b>", title)
