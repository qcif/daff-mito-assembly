"""Unit tests for bin/validate_barcodes.py (C5) — spec §2 stage 13,
§2.2 C5, task 30 §5.

Fixtures are synthetic GFF3 + FASTA text built inline; no checked-in
binary/real miniprot output. Sequences use only codons that translate
identically under NCBI tables 1/2/5/11 (avoiding TGA/AGA/AGR) unless a
case is specifically exercising a table-dependent stop.

Cases (task 30 §5, numbered to match):
  1. Happy path — panel subset selected from a larger cds.gff.
  2. Coherence invariant — emitted coordinates match cds.gff exactly.
  3. Case-insensitive symbol match.
  4. Strand handling — minus-strand reverse complement.
  5. animal_mt clade trial — table-5-only vs valid-under-both.
  6. Neither table valid → fail, explicit reason.
  7. Internal stop codon → fail.
  8. Below identity floor → fail.
  9. Panel locus absent from cds.gff → not_found.
 10. All loci fail → empty FASTA, populated TSV, exit 0.
 11. Empty cds.gff → all loci not_found, exit 0.
 12. Duplicate gene at two loci (plastid IR case) — both emitted.
 13. Malformed GFF line → skipped with a warning, rest processed.
 14. Exit code 0 in every case — parametrised via main().

Plus: parser edge cases (attrs without '=', CDS with unknown Parent,
mRNA with no CDS children) and cluster-merge branches, for 100%
branch coverage per CONSTITUTION.md rule 14.
"""

import argparse
import importlib.util
import json
import sys
import tempfile
import unittest
from pathlib import Path

MODULE_PATH = (
    Path(__file__).resolve().parents[2] / "bin" / "validate_barcodes.py"
)
_spec = importlib.util.spec_from_file_location(
    "validate_barcodes", MODULE_PATH
)
sys.path.insert(0, str(MODULE_PATH.parent))
vb = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(vb)


# Codons restricted to residues that translate identically under NCBI
# tables 1 (standard), 2 (vertebrate mt), 5 (invertebrate mt) and 11
# (plastid/bacterial) — no TGA/AGA/AGG/ATA, so a "clean" ORF is clean
# under every table this module trials.
CLEAN_CODON = "GGT"  # Gly, universal


def clean_cds(n_codons: int) -> str:
    return "ATG" + CLEAN_CODON * (n_codons - 1)


def revcomp(seq: str) -> str:
    comp = str.maketrans("ACGT", "TGCA")
    return seq.translate(comp)[::-1]


def mrna_line(mrna_id, seqid, start, end, strand, protein_id,
              identity, extra=""):
    attrs = (
        f"ID={mrna_id};Rank=1;Identity={identity:.4f};"
        f"Target={protein_id} 1 100{extra}"
    )
    return (
        f"{seqid}\tminiprot\tmRNA\t{start}\t{end}\t100\t{strand}\t.\t"
        f"{attrs}"
    )


def cds_line(mrna_id, seqid, start, end, strand, protein_id,
             identity, extra=""):
    attrs = (
        f"Parent={mrna_id};Rank=1;Identity={identity:.4f};"
        f"Target={protein_id} 1 100{extra}"
    )
    return (
        f"{seqid}\tminiprot\tCDS\t{start}\t{end}\t100\t{strand}\t0\t"
        f"{attrs}"
    )


def feature_lines(
    mrna_id, seqid, start, end, strand, protein_id, identity, extra=""
):
    return [
        mrna_line(mrna_id, seqid, start, end, strand, protein_id,
                  identity, extra),
        cds_line(mrna_id, seqid, start, end, strand, protein_id,
                 identity, extra),
    ]


class BaseCase(unittest.TestCase):

    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())

    def _write(self, name, text):
        path = self.tmp / name
        path.write_text(text)
        return path

    def _run(
        self, gff_lines, fasta_records, loci, assembly_target, tables,
        min_identity=60.0, partial_min_nt=0, single_copy=False,
        bin_metadata=None,
    ):
        if bin_metadata is not None:
            bin_metadata = self._write(
                "bin_metadata.json", json.dumps(bin_metadata))
        gff_path = self._write("cds.gff", "\n".join(gff_lines) + "\n")
        fasta_text = "".join(
            f">{seqid}\n{seq}\n" for seqid, seq in fasta_records.items()
        )
        fasta_path = self._write("target.fasta", fasta_text)
        loci_path = self._write(
            "loci.json", json.dumps({assembly_target: loci}))
        gene_sets_path = self._write(
            "gene_sets.json", json.dumps({"sets": {assembly_target: {
                "protein_coding": ["COX1", "ATP6", "psbA"],
                "protein_coding_aliases": {"COX1": ["COI"]},
            }}}))
        out_fasta = self.tmp / "barcodes.fasta"
        out_coords = self.tmp / "coords.gff"
        out_tsv = self.tmp / "validation.tsv"

        vb.run(
            gff_path, fasta_path, assembly_target, loci_path,
            gene_sets_path, tables, min_identity, out_fasta, out_coords,
            out_tsv, partial_min_nt=partial_min_nt,
            single_copy=single_copy, bin_metadata=bin_metadata,
        )
        return out_fasta, out_coords, out_tsv

    def _tsv_rows(self, out_tsv):
        import csv
        with open(out_tsv) as fh:
            return list(csv.DictReader(fh, delimiter="\t"))

    def _fasta_headers(self, out_fasta):
        return [
            line[1:] for line in out_fasta.read_text().splitlines()
            if line.startswith(">")
        ]


class TestCaseMatrix(BaseCase):

    def test_case1_happy_path_subset(self):
        seq = clean_cds(30)
        # 6 panel loci, 14 off-panel genes -> 20 features total.
        panel_genes = ["COX1", "COX2", "COX3", "CYTB", "ND1", "ATP6"]
        off_panel = [f"ORF{i}" for i in range(14)]
        gff_lines = []
        seqid = "contig_1"
        genome_full = ""
        pos = 1
        for i, gene in enumerate(panel_genes + off_panel):
            start = pos
            end = start + len(seq) - 1
            genome_full += seq
            pos = end + 1
            gff_lines += feature_lines(
                f"MP{i:06d}", seqid, start, end, "+",
                f"ACC{i}_{gene}", 0.95)

        out_fasta, out_coords, out_tsv = self._run(
            gff_lines, {seqid: genome_full}, panel_genes, "animal_mt",
            [2, 5])

        headers = self._fasta_headers(out_fasta)
        self.assertEqual(len(headers), 6)
        for gene in panel_genes:
            self.assertTrue(any(h.startswith(gene + "_") for h in headers))

    def test_case2_coherence_invariant(self):
        seq = clean_cds(20)
        seqid = "contig_1"
        start, end = 11, 10 + len(seq)
        genome = "N" * 10 + seq
        gff_lines = feature_lines(
            "MP000001", seqid, start, end, "+", "ACC1_COX1", 0.9)

        out_fasta, out_coords, out_tsv = self._run(
            gff_lines, {seqid: genome}, ["COX1"], "animal_mt", [2, 5])

        coords_text = out_coords.read_text()
        self.assertIn(
            f"{seqid}\tminiprot\tCDS\t{start}\t{end}", coords_text)
        rows = self._tsv_rows(out_tsv)
        self.assertEqual(rows[0]["seqid"], seqid)
        self.assertEqual(int(rows[0]["start"]), start)
        self.assertEqual(int(rows[0]["end"]), end)

    def test_case3_case_insensitive_symbol_match(self):
        seq = clean_cds(20)
        seqid = "contig_1"
        gff_lines = feature_lines(
            "MP000001", seqid, 1, len(seq), "+", "ACC1_cox1", 0.9)

        out_fasta, _coords, tsv = self._run(
            gff_lines, {seqid: seq}, ["COX1"], "animal_mt", [2, 5])

        self.assertEqual(self._fasta_headers(out_fasta)[0][:4], "COX1")
        self.assertEqual(self._tsv_rows(tsv)[0]["status"], "pass")

    def test_alias_labelled_best_hit_is_the_barcode(self):
        seq = clean_cds(20)
        seqid = "contig_1"
        gff_lines = (
            feature_lines(
                "MP000001", seqid, 1, len(seq), "+", "ACC1_COX1", 0.7)
            + feature_lines(
                "MP000002", seqid, 1, len(seq), "+", "ACC2_COI", 0.95)
        )

        out_fasta, _coords, tsv = self._run(
            gff_lines, {seqid: seq}, ["COX1"], "animal_mt", [2, 5])

        rows = self._tsv_rows(tsv)
        self.assertEqual(len(rows), 1)
        self.assertEqual(rows[0]["status"], "pass")
        self.assertEqual(rows[0]["identity"], "0.95")
        self.assertEqual(
            self._fasta_headers(out_fasta),
            [f"COX1_{seqid}_1_{len(seq)}"])

    def test_case4_strand_handling_reverse_complement(self):
        seq = clean_cds(20)
        seqid = "contig_1"
        genome = revcomp(seq)
        gff_lines = feature_lines(
            "MP000001", seqid, 1, len(seq), "-", "ACC1_COX1", 0.9)

        out_fasta, _coords, _tsv = self._run(
            gff_lines, {seqid: genome}, ["COX1"], "animal_mt", [2, 5])

        emitted = out_fasta.read_text().splitlines()[1]
        self.assertEqual(emitted, seq)

    def test_case5a_clade_trial_table5_only(self):
        # AGA is a stop under table 2 (vertebrate) but Ser under table
        # 5 (invertebrate): valid only under 5.
        seq = "ATG" + CLEAN_CODON * 5 + "AGA" + CLEAN_CODON * 5
        seqid = "contig_1"
        gff_lines = feature_lines(
            "MP000001", seqid, 1, len(seq), "+", "ACC1_COX1", 0.9)

        _fasta, _coords, tsv = self._run(
            gff_lines, {seqid: seq}, ["COX1"], "animal_mt", [2, 5])

        row = self._tsv_rows(tsv)[0]
        self.assertEqual(row["status"], "pass")
        self.assertEqual(row["genetic_code"], "5")

    def test_case5b_clade_trial_valid_under_both_picks_first(self):
        seq = clean_cds(20)
        seqid = "contig_1"
        gff_lines = feature_lines(
            "MP000001", seqid, 1, len(seq), "+", "ACC1_COX1", 0.9)

        _fasta, _coords, tsv = self._run(
            gff_lines, {seqid: seq}, ["COX1"], "animal_mt", [2, 5])

        row = self._tsv_rows(tsv)[0]
        self.assertEqual(row["genetic_code"], "2")

    def test_case6_neither_table_valid(self):
        # TAA is a universal stop under every table trialled here.
        seq = "ATG" + CLEAN_CODON * 5 + "TAA" + CLEAN_CODON * 5
        seqid = "contig_1"
        gff_lines = feature_lines(
            "MP000001", seqid, 1, len(seq), "+", "ACC1_COX1", 0.9)

        _fasta, _coords, tsv = self._run(
            gff_lines, {seqid: seq}, ["COX1"], "animal_mt", [2, 5])

        row = self._tsv_rows(tsv)[0]
        self.assertEqual(row["status"], "fail")
        self.assertEqual(row["reason"], vb.REASON_INTERNAL_STOP)

    def test_case7_internal_stop_single_table(self):
        seq = "ATG" + CLEAN_CODON * 5 + "TAG" + CLEAN_CODON * 5
        seqid = "contig_1"
        gff_lines = feature_lines(
            "MP000001", seqid, 1, len(seq), "+", "ACC1_rbcL", 0.9)

        _fasta, _coords, tsv = self._run(
            gff_lines, {seqid: seq}, ["rbcL"], "plant_pt", [11])

        row = self._tsv_rows(tsv)[0]
        self.assertEqual(row["status"], "fail")
        self.assertEqual(row["reason"], vb.REASON_INTERNAL_STOP)

    def test_case8_below_identity_floor(self):
        seq = clean_cds(20)
        seqid = "contig_1"
        gff_lines = feature_lines(
            "MP000001", seqid, 1, len(seq), "+", "ACC1_COX1", 0.30)

        _fasta, _coords, tsv = self._run(
            gff_lines, {seqid: seq}, ["COX1"], "animal_mt", [2, 5],
            min_identity=60.0)

        row = self._tsv_rows(tsv)[0]
        self.assertEqual(row["status"], "fail")
        self.assertEqual(row["reason"], vb.REASON_IDENTITY_BELOW_FLOOR)

    def test_case9_panel_locus_absent_not_found(self):
        seq = clean_cds(20)
        seqid = "contig_1"
        gff_lines = feature_lines(
            "MP000001", seqid, 1, len(seq), "+", "ACC1_COX1", 0.9)

        out_fasta, _coords, tsv = self._run(
            gff_lines, {seqid: seq}, ["COX1", "CYTB"], "animal_mt",
            [2, 5])

        rows = {r["gene"]: r for r in self._tsv_rows(tsv)}
        self.assertEqual(rows["CYTB"]["status"], "not_found")
        self.assertEqual(rows["CYTB"]["reason"], vb.REASON_NOT_FOUND)
        self.assertNotIn("CYTB", "".join(self._fasta_headers(out_fasta)))

    def test_case10_all_loci_fail(self):
        seq = clean_cds(20)
        seqid = "contig_1"
        gff_lines = feature_lines(
            "MP000001", seqid, 1, len(seq), "+", "ACC1_COX1", 0.1)

        out_fasta, _coords, tsv = self._run(
            gff_lines, {seqid: seq}, ["COX1"], "animal_mt", [2, 5])

        self.assertEqual(out_fasta.read_text(), "")
        rows = self._tsv_rows(tsv)
        self.assertEqual(len(rows), 1)
        self.assertEqual(rows[0]["status"], "fail")

    def test_case11_empty_cds_gff(self):
        out_fasta, out_coords, tsv = self._run(
            [], {}, ["COX1", "CYTB"], "animal_mt", [2, 5])

        self.assertEqual(out_fasta.read_text(), "")
        self.assertEqual(out_coords.read_text(), "")
        rows = self._tsv_rows(tsv)
        self.assertEqual(len(rows), 2)
        self.assertTrue(all(r["status"] == "not_found" for r in rows))

    def test_case12_duplicate_gene_two_loci_not_deduplicated(self):
        seq = clean_cds(20)
        seqid = "contig_1"
        # Two non-overlapping loci, same gene symbol (plastid IR case).
        gff_lines = (
            feature_lines(
                "MP000001", seqid, 1, len(seq), "+", "ACC1_rbcL", 0.9)
            + feature_lines(
                "MP000002", seqid, 5000, 5000 + len(seq) - 1, "+",
                "ACC2_rbcL", 0.9)
        )
        genome = list("N" * (5000 - 1 + len(seq)))
        genome[0:len(seq)] = list(seq)
        genome[5000 - 1:5000 - 1 + len(seq)] = list(seq)
        genome_seq = "".join(genome)

        out_fasta, _coords, tsv = self._run(
            gff_lines, {seqid: genome_seq}, ["rbcL"], "plant_pt", [11])

        headers = self._fasta_headers(out_fasta)
        self.assertEqual(len(headers), 2)
        self.assertEqual(len(set(headers)), 2)
        rows = [r for r in self._tsv_rows(tsv) if r["status"] == "pass"]
        self.assertEqual(len(rows), 2)

    def test_single_copy_weaker_second_locus_not_validated(self):
        seq = clean_cds(20)
        seqid = "contig_1"
        # A good COX1 and a weaker, still passing, second COX1 elsewhere.
        gff_lines = (
            feature_lines(
                "MP000001", seqid, 5000, 5000 + len(seq) - 1, "+",
                "ACC2_COX1", 0.7)
            + feature_lines(
                "MP000002", seqid, 1, len(seq), "+", "ACC1_COX1", 0.9)
        )
        genome = list("N" * (5000 - 1 + len(seq)))
        genome[0:len(seq)] = list(seq)
        genome[5000 - 1:5000 - 1 + len(seq)] = list(seq)
        genome_seq = "".join(genome)

        out_fasta, out_coords, tsv = self._run(
            gff_lines, {seqid: genome_seq}, ["COX1"], "animal_mt", [2, 5],
            single_copy=True)

        self.assertEqual(
            self._fasta_headers(out_fasta), [f"COX1_{seqid}_1_{len(seq)}"])
        rows = self._tsv_rows(tsv)
        self.assertEqual(len(rows), 1)
        self.assertEqual(rows[0]["start"], "1")
        self.assertNotIn("MP000001", out_coords.read_text())

    def test_case13_malformed_gff_line_skipped_with_warning(self):
        seq = clean_cds(20)
        seqid = "contig_1"
        good = feature_lines(
            "MP000001", seqid, 1, len(seq), "+", "ACC1_COX1", 0.9)
        gff_lines = [good[0], "not\ta\tvalid\tgff\tline"] + [good[1]]

        with self.assertLogs(level="WARNING") as log:
            out_fasta, _coords, tsv = self._run(
                gff_lines, {seqid: seq}, ["COX1"], "animal_mt", [2, 5])

        self.assertIn("cds.gff line", log.output[0])
        self.assertEqual(self._tsv_rows(tsv)[0]["status"], "pass")

    def test_case14_exit_code_zero_every_case(self):
        seq = clean_cds(20)
        seqid = "contig_1"
        clean_feature = feature_lines(
            "MP000001", seqid, 1, len(seq), "+", "ACC1_COX1", 0.9)
        low_id_feature = feature_lines(
            "MP000001", seqid, 1, len(seq), "+", "ACC1_COX1", 0.1)
        scenarios = [
            # (gff lines, fasta, loci)
            ([], {}, ["COX1"]),
            (clean_feature, {seqid: seq}, ["COX1"]),
            (low_id_feature, {seqid: seq}, ["COX1"]),
        ]
        for gff_lines, fasta, loci in scenarios:
            with self.subTest(gff_lines=bool(gff_lines)):
                gff_path = self._write(
                    f"cds_{id(gff_lines)}.gff",
                    "\n".join(gff_lines) + "\n")
                fasta_text = "".join(
                    f">{sid}\n{s}\n" for sid, s in fasta.items())
                fasta_path = self._write(
                    f"target_{id(gff_lines)}.fasta", fasta_text)
                loci_path = self._write(
                    f"loci_{id(gff_lines)}.json",
                    json.dumps({"animal_mt": loci}))
                gene_sets_path = self._write(
                    "gene_sets.json",
                    json.dumps({"sets": {"animal_mt": {
                        "protein_coding": ["COX1"]}}}))
                out_fasta = self.tmp / f"bc_{id(gff_lines)}.fasta"
                out_coords = self.tmp / f"co_{id(gff_lines)}.gff"
                out_tsv = self.tmp / f"va_{id(gff_lines)}.tsv"

                argv = [
                    "validate_barcodes.py",
                    "--cds-gff", str(gff_path),
                    "--target-fasta", str(fasta_path),
                    "--assembly-target", "animal_mt",
                    "--locus-panel", str(loci_path),
                    "--gene-sets", str(gene_sets_path),
                    "--genetic-codes", "2,5",
                    "--min-identity", "60",
                    "--out-fasta", str(out_fasta),
                    "--out-coords", str(out_coords),
                    "--out-tsv", str(out_tsv),
                ]
                old_argv = sys.argv
                sys.argv = argv
                try:
                    rc = vb.main()
                finally:
                    sys.argv = old_argv
                self.assertEqual(rc, 0)


FWD_PRIMER = "CGCGCATGGTGGATTCACAATCC"
REV_PRIMER = "GTTATGCATGAACGTAATGCTC"
SPACER = "ATTAGGACCA" * 12
GENE_BODY = "GGTGCTCTTA" * 20
SPACER_LOCUS = {
    "gene": "psbA", "region": "trnH-psbA spacer", "method": "primers",
    "forward": {"name": "trnHf", "seq": FWD_PRIMER},
    "reverse": {"name": "psbAr", "seq": REV_PRIMER},
    "max_mismatches": 2, "product_length": [50, 400], "source": "test",
}
AMPLICON = FWD_PRIMER + SPACER + revcomp(REV_PRIMER)
PLASTOME = "TTGACCATAG" * 10 + AMPLICON + GENE_BODY
C4_METADATA = {"target_source": "c4_plastid_path1"}


class TestPrimerLocus(BaseCase):
    """psbA's barcode is the trnH-psbA spacer, never its CDS."""

    # psbA's CDS starts inside the reverse primer site (244-265).
    GENE_SPAN = (250, 450)

    def _psba(self, contig, span=GENE_SPAN, **kwargs):
        features = feature_lines(
            "MP1", "path1", *span, "-", "NC_1_psbA", 0.99)
        paths = self._run(
            features, {"path1": contig}, kwargs.pop("loci", [SPACER_LOCUS]),
            "plant_pt", [11], **kwargs)
        return (self._tsv_rows(paths[2]), paths[0].read_text(),
                paths[1].read_text())

    def test_spacer_replaces_cds(self):
        [row], fasta, coords = self._psba(PLASTOME)
        self.assertEqual(
            fasta, ">psbA_path1_124_243 region=trnH-psbA_spacer "
            f"method=primers\n{SPACER}\n")
        self.assertEqual(
            (row["gene"], row["status"], row["region"], row["method"]),
            ("psbA", "pass", "trnH-psbA spacer", "primers"))
        self.assertEqual(
            (row["forward_start"], row["forward_end"],
             row["forward_mismatches"]), ("101", "123", "0"))
        self.assertEqual(
            (row["reverse_start"], row["reverse_end"],
             row["reverse_mismatches"]), ("244", "265", "0"))
        self.assertEqual(row["gene_overlap"], "true")
        for column in vb.CDS_ONLY_COLUMNS:
            self.assertEqual(row[column], "not_applicable", column)
        self.assertEqual(
            [line.split("\t")[2] for line in coords.splitlines()],
            ["PCR_product", "primer_binding_site", "primer_binding_site"])
        self.assertNotIn("\tCDS\t", coords)

    def test_cds_rows_say_so(self):
        gene = clean_cds(20)
        paths = self._run(
            feature_lines("MP1", "c", 1, len(gene), "+", "A_rbcL", 0.9),
            {"c": gene}, ["rbcL", "matK"], "plant_pt", [11])
        for row in self._tsv_rows(paths[2]):
            self.assertEqual(
                (row["region"], row["method"]), ("CDS", "protein_alignment"))
            for column in vb.PRIMER_COLUMNS:
                self.assertEqual(row[column], "not_applicable")

    def test_missing_site_is_not_found_never_cds(self):
        contig = PLASTOME.replace(FWD_PRIMER, "A" * len(FWD_PRIMER))
        [row], fasta, coords = self._psba(contig)
        self.assertEqual(
            (row["status"], row["reason"]),
            ("not_found", "primer_site_not_found"))
        self.assertGreater(int(row["forward_mismatches"]), 2)
        self.assertEqual(row["reverse_mismatches"], "0")
        self.assertEqual((row["start"], row["gene_overlap"]), ("", ""))
        self.assertEqual((fasta, coords), ("", ""))

    def test_empty_assembly(self):
        paths = self._run([], {}, [SPACER_LOCUS], "plant_pt", [11])
        [row] = self._tsv_rows(paths[2])
        self.assertEqual(row["reason"], "primer_site_not_found")
        self.assertEqual(row["forward_mismatches"], "")

    def test_unpaired_sites_not_found(self):
        [row], fasta, _ = self._psba(PLASTOME[180:] + PLASTOME[:180])
        self.assertEqual(
            (row["status"], row["reason"]),
            ("not_found", "primers_not_paired"))
        self.assertEqual(fasta, "")

    def test_length_out_of_range_fails(self):
        locus = {**SPACER_LOCUS, "product_length": [200, 400]}
        [row], fasta, _ = self._psba(PLASTOME, loci=[locus])
        self.assertEqual(
            (row["status"], row["reason"], row["length_nt"]),
            ("fail", "product_length_out_of_range", "120"))
        self.assertEqual(fasta, "")

    def test_multiple_products_all_listed_none_shipped(self):
        second = FWD_PRIMER + SPACER[:80] + revcomp(REV_PRIMER)
        rows, fasta, coords = self._psba(PLASTOME + GENE_BODY + second)
        self.assertEqual(
            [(r["status"], r["reason"], r["length_nt"]) for r in rows],
            [("fail", "multiple_products", "120"),
             ("fail", "multiple_products", "80")])
        self.assertEqual((fasta, coords), ("", ""))

    def test_fallback_primers_used_and_named(self):
        fallback = {
            "forward": {"name": "F2", "seq": FWD_PRIMER},
            "reverse": {"name": "R2", "seq": REV_PRIMER},
            "max_mismatches": 3, "product_length": [50, 400],
            "source": "citation"}
        locus = {
            **SPACER_LOCUS, "fallbacks": [fallback], "max_mismatches": 0,
            "forward": {"name": "F1", "seq": "ACGGTCTTAGGCAACTTGAC"}}
        with self.assertLogs(level="INFO") as log:
            [row], fasta, coords = self._psba(PLASTOME, loci=[locus])
        self.assertIn("using fallback primers F2/R2", "".join(log.output))
        self.assertEqual(
            (row["status"], row["forward_primer"], row["reverse_primer"],
             row["region"]), ("pass", "F2", "R2", "trnH-psbA spacer"))
        self.assertEqual(
            (row["forward_primer_seq"], row["reverse_primer_seq"]),
            (FWD_PRIMER, REV_PRIMER))
        self.assertIn(SPACER, fasta)
        self.assertIn("Name=F2", coords)

    def test_weaker_product_ignored_and_counted(self):
        weaker = "A" + FWD_PRIMER[1:] + SPACER[:80] + revcomp(REV_PRIMER)
        with self.assertLogs(level="INFO") as log:
            [row], fasta, _ = self._psba(PLASTOME + GENE_BODY + weaker)
        output = "\n".join(log.output)
        self.assertIn(
            "Locus psbA: 1 weaker primer match(es) ignored", output)
        self.assertNotIn("not a whole number of codons", output)
        self.assertNotIn("not_applicable", output)
        self.assertEqual(
            (row["status"], row["length_nt"],
             row["weaker_products_ignored"]), ("pass", "120", "1"))
        self.assertEqual(fasta.count(">"), 1)

    def test_minus_strand(self):
        size = len(PLASTOME)
        [row], fasta, coords = self._psba(
            revcomp(PLASTOME),
            span=(size - self.GENE_SPAN[1] + 1, size - self.GENE_SPAN[0] + 1))
        self.assertEqual((row["strand"], row["gene_overlap"]), ("-", "true"))
        self.assertIn(SPACER, fasta)
        self.assertEqual(
            [line.split("\t")[6] for line in coords.splitlines()],
            ["-", "-", "+"])

    def test_across_origin_of_circular_target(self):
        contig = PLASTOME[180:] + PLASTOME[:180]
        size = len(contig)
        span = tuple(p - 180 for p in self.GENE_SPAN)
        contig_circular = {"contigs": [
            {"contig_id": "path1", "circular": True,
             "circular_method": "flye_circ"},
            {"contig_id": "other", "circular": False,
             "circular_method": "none"}]}
        for metadata in (C4_METADATA, contig_circular):
            with self.subTest(metadata=metadata):
                [row], fasta, _ = self._psba(
                    contig, span=span, bin_metadata=metadata)
                self.assertEqual(row["status"], "pass")
                self.assertGreater(int(row["end"]), size)
                self.assertEqual(row["gene_overlap"], "true")
                self.assertIn(SPACER, fasta)

    def test_product_away_from_the_gene_is_flagged(self):
        [row], _, _ = self._psba(PLASTOME, span=(300, 450))
        self.assertEqual((row["status"], row["gene_overlap"]),
                         ("pass", "false"))

    def test_rna_gene_has_no_cds_to_overlap(self):
        locus = {**SPACER_LOCUS, "gene": "16S", "annotated_as": "rrnL"}
        [row], fasta, _ = self._psba(PLASTOME, loci=[locus])
        self.assertEqual(
            (row["gene"], row["status"], row["gene_overlap"]),
            ("16S", "pass", "not_applicable"))
        self.assertTrue(fasta.startswith(">16S_path1_"))

    def test_malformed_panel_raises(self):
        with self.assertRaises(ValueError):
            self._psba(PLASTOME, loci=[{"gene": "psbA"}])


class TestParserEdgeCases(unittest.TestCase):

    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())

    def _write(self, name, text):
        path = self.tmp / name
        path.write_text(text)
        return path

    def test_parse_attrs_skips_empty_and_keyless_tokens(self):
        attrs = vb.parse_attrs("ID=MP1;;Target=ACC_GENE 1 10;flagonly")
        self.assertEqual(attrs, {"ID": "MP1", "Target": "ACC_GENE 1 10"})

    def test_cds_with_unknown_parent_ignored(self):
        gff = self._write(
            "cds.gff",
            "contig_1\tminiprot\tCDS\t1\t30\t100\t+\t0\t"
            "Parent=NOSUCH;Target=ACC1_COX1 1 10\n",
        )
        records = vb.parse_gff(gff)
        self.assertEqual(records, [])

    def test_mrna_with_no_cds_children_filtered_out(self):
        gff = self._write(
            "cds.gff",
            mrna_line("MP000001", "contig_1", 1, 30, "+",
                      "ACC1_COX1", 0.9) + "\n",
        )
        records = vb.parse_gff(gff)
        self.assertEqual(records, [])

    def test_malformed_start_coordinate_skipped(self):
        gff = self._write(
            "cds.gff",
            "contig_1\tminiprot\tmRNA\tNOTANINT\t30\t100\t+\t.\t"
            "ID=MP1;Identity=0.9;Target=ACC1_COX1 1 10\n",
        )
        with self.assertLogs(level="WARNING") as log:
            records = vb.parse_gff(gff)
        self.assertEqual(records, [])
        self.assertIn("cds.gff line", log.output[0])

    def test_cluster_by_locus_merges_overlapping_reps(self):
        # Two representative hits for the same gene at overlapping
        # coordinates (redundant panel representatives) collapse to
        # one winner; a third, non-overlapping hit stays separate.
        records = [
            {"gene": "cox1", "seqid": "c1", "strand": "+",
             "cds": [(100, 200)], "identity": 0.5},
            {"gene": "COX1", "seqid": "c1", "strand": "+",
             "cds": [(105, 205)], "identity": 0.9},
            {"gene": "COX1", "seqid": "c1", "strand": "+",
             "cds": [(9000, 9100)], "identity": 0.4},
        ]
        winners = vb.cluster_by_locus(records, {})
        self.assertEqual(len(winners["COX1"]), 2)
        identities = sorted(r["identity"] for r in winners["COX1"])
        self.assertEqual(identities, [0.4, 0.9])

    def test_non_mrna_non_cds_feature_type_ignored(self):
        seq = clean_cds(20)
        lines = feature_lines(
            "MP000001", "contig_1", 1, len(seq), "+", "ACC1_COX1", 0.9)
        lines.append(
            "contig_1\tminiprot\tstop_codon\t21\t23\t0\t+\t0\t"
            "Parent=MP000001")
        gff = self._write("cds.gff", "\n".join(lines) + "\n")

        records = vb.parse_gff(gff)

        self.assertEqual(len(records), 1)
        self.assertEqual(records[0]["cds"], [(1, len(seq))])

    def test_extract_cds_seq_multi_exon_concatenates(self):
        from Bio.Seq import Seq

        sequences = {"c1": Seq("AAACCCGGGTTT")}
        feature = {
            "seqid": "c1", "strand": "+", "cds": [(1, 3), (7, 9)],
        }
        result = vb.extract_cds_seq(sequences, feature)
        self.assertEqual(str(result), "AAAGGG")

    def test_validate_orf_empty_sequence_invalid_length(self):
        from Bio.Seq import Seq

        result = vb.validate_orf(Seq(""), None, [1], 60.0, 0.9)
        self.assertEqual(result["status"], vb.STATUS_FAIL)
        self.assertEqual(result["reason"], vb.REASON_INVALID_LENGTH)
        self.assertIsNone(result["table"])


def paf_comment(protein_id, cigar, seqid="contig_1", strand="+"):
    """Minimal ##PAF comment line carrying a cg:Z: tag — only the
    fields cigar_tag()/parse_gff() actually read need to be realistic.
    """
    return (
        f"##PAF\t{protein_id}\t100\t0\t100\t{strand}\t{seqid}\t1000\t"
        f"0\t100\t100\t100\t0\tAS:i:100\tcg:Z:{cigar}"
    )


class TestCigarAwareTranslation(BaseCase):
    """A single-base indel is the dominant real-world failure mode on
    ONT-derived assemblies (task 30 outcomes): miniprot flags it with
    a Frameshift= attribute and a cg:Z op that can't be assigned to a
    codon (F/G), rather than corrupting the reading frame outright.
    These tests pin the CIGAR-segmented translation that recovers a
    locus despite that, without ever altering the emitted sequence.
    """

    def test_cigar_tag_extracts_cg_field(self):
        line = paf_comment("ACC1_COX1", "5M2G5M")
        self.assertEqual(vb.cigar_tag(line), "5M2G5M")

    def test_paf_coverage(self):
        for fields, expected in (
            ("359\t129\t266", 0.382), ("100\t0\t100", 1.0),
            ("0\t0\t0", None), ("x\t0\t1", None), ("100", None),
        ):
            self.assertEqual(
                vb.paf_coverage(f"##PAF\tNC_1_nad1\t{fields}"), expected)

    def test_reference_coverage_reaches_the_table(self):
        paf = "##PAF\tNC_1_COX1\t200\t0\t100\t+\tcontig_1"
        hit = feature_lines(
            "MP1", "contig_1", 1, 300, "+", "NC_1_COX1", 0.9)
        for lines, expected in (([paf, *hit], "0.5"), (hit, "")):
            paths = self._run(
                lines, {"contig_1": "ATG" + "GCA" * 98 + "TAA"}, ["COX1"],
                "animal_mt", [5])
            [row] = self._tsv_rows(paths[2])
            self.assertEqual(row["reference_coverage"], expected)

    def test_cigar_tag_returns_none_when_absent(self):
        line = "##PAF\tACC1_COX1\t100\t0\t100\t+\tc1\t1000\t0\t100"
        self.assertIsNone(vb.cigar_tag(line))

    def test_parse_gff_captures_paf_cigar_for_next_mrna(self):
        seq = clean_cds(10)
        lines = [paf_comment("ACC1_COX1", "10M")] + feature_lines(
            "MP000001", "contig_1", 1, len(seq), "+", "ACC1_COX1", 0.9)
        gff = self._write("cds.gff", "\n".join(lines) + "\n")

        records = vb.parse_gff(gff)

        self.assertEqual(records[0]["cigar"], "10M")

    def test_parse_gff_cigar_not_carried_to_unrelated_mrna(self):
        seq = clean_cds(10)
        lines = (
            [paf_comment("ACC1_COX1", "10M")]
            + feature_lines(
                "MP000001", "contig_1", 1, len(seq), "+",
                "ACC1_COX1", 0.9)
            + feature_lines(
                "MP000002", "contig_1", 5000, 5000 + len(seq) - 1,
                "+", "ACC2_COX1", 0.9)
        )
        gff = self._write("cds.gff", "\n".join(lines) + "\n")

        records = {r["protein_id"]: r for r in vb.parse_gff(gff)}

        self.assertEqual(records["ACC1_COX1"]["cigar"], "10M")
        self.assertIsNone(records["ACC2_COX1"]["cigar"])

    def test_codon_blocks_frame_safe_ops_only(self):
        # 2M (6nt) + 1D (3nt, in-frame deletion, still real codons) +
        # 1I (0nt, protein-only) + 2M (6nt) — all frame-safe, one block.
        seq = "AAACCCGGGTTTGGGCCC"
        blocks = vb.codon_blocks(seq, "2M1D1I2M")
        self.assertEqual(blocks, [seq])

    def test_codon_blocks_frameshift_break_drops_bases(self):
        # A single-base deletion error: 5 clean codons, a 2-nt
        # frameshift junction that can't form a codon, 5 more clean
        # codons. The 2 junction bases are excluded from both blocks.
        block1 = clean_cds(5)
        block2 = clean_cds(5)
        garbage = "TA"
        genome_seq = block1 + garbage + block2

        blocks = vb.codon_blocks(genome_seq, "5M2G5M")

        self.assertEqual(blocks, [block1, block2])

    def test_codon_blocks_intron_ops_break_like_frameshift(self):
        block1 = clean_cds(4)
        block2 = clean_cds(4)
        intron = "GTAAGT"  # 6nt, arbitrary — dropped either way
        genome_seq = block1 + intron + block2

        blocks = vb.codon_blocks(genome_seq, "4M6N4M")

        self.assertEqual(blocks, [block1, block2])

    def test_codon_blocks_trailing_codon_remainder_kept(self):
        # A trailing stop codon appended past the CIGAR's own span
        # (task 30 outcomes: cg:Z covers the protein-coding portion,
        # not the terminal stop) is folded into the last block.
        body = clean_cds(4)
        stop = "TAA"
        seq = body + stop

        blocks = vb.codon_blocks(seq, "4M")

        self.assertEqual(blocks, [body + stop])

    def test_codon_blocks_non_codon_remainder_dropped(self):
        body = clean_cds(4)
        seq = body + "TA"  # 2 leftover nt — not a whole codon

        blocks = vb.codon_blocks(seq, "4M")

        self.assertEqual(blocks, [body])

    def test_codon_blocks_with_offsets_remainder_after_break_only(self):
        # No frame-safe op precedes the trailing remainder, so its
        # offset is set from the break's own cursor advance, not
        # inherited from an already-open block.
        seq = "AAA" + "GGG"  # 3nt dropped by the break, 3nt remainder
        blocks = vb.codon_blocks_with_offsets(seq, "3G")
        self.assertEqual(blocks, [(3, "GGG")])

    def test_block_has_internal_stop_last_block_strips_trailing(self):
        codon_seq = clean_cds(3) + "TAA"
        self.assertFalse(
            vb.block_has_internal_stop(codon_seq, 1, is_last=True))

    def test_block_has_internal_stop_middle_block_keeps_trailing(self):
        # A stop at the end of a non-final block is not a trailing
        # terminator — it's a real internal stop.
        codon_seq = clean_cds(3) + "TAA"
        self.assertTrue(
            vb.block_has_internal_stop(codon_seq, 1, is_last=False))

    def test_validate_orf_recovers_single_base_indel_via_cigar(self):
        # Naive whole-sequence translation hits a spurious stop at the
        # frameshift junction; CIGAR-segmented translation does not.
        block1 = clean_cds(5)
        block2 = clean_cds(5)
        genome_seq = block1 + "TA" + block2  # "TA"+"A.." -> TAA naively

        naive = vb.validate_orf(genome_seq, None, [1], 60.0, 0.95)
        cigar_aware = vb.validate_orf(
            genome_seq, "5M2G5M", [1], 60.0, 0.95)

        self.assertEqual(naive["status"], vb.STATUS_FAIL)
        self.assertEqual(naive["reason"], vb.REASON_INTERNAL_STOP)
        self.assertEqual(cigar_aware["status"], vb.STATUS_PASS)

    def test_validate_orf_cigar_with_no_frame_safe_blocks_fails(self):
        # Every op is a block-break op — nothing left to translate.
        result = vb.validate_orf("TAGTC", "5G", [1], 60.0, 0.95)
        self.assertEqual(result["status"], vb.STATUS_FAIL)
        self.assertEqual(result["reason"], vb.REASON_INVALID_LENGTH)

    def test_end_to_end_single_base_indel_recovered_unmodified_seq(self):
        # Full run() pipeline: emitted barcode sequence is the raw
        # coordinate-verbatim genome slice, unmodified by the CIGAR —
        # only the pass/fail verdict is CIGAR-aware.
        block1 = clean_cds(5)
        block2 = clean_cds(5)
        genome_seq = block1 + "TA" + block2
        seqid = "contig_1"
        lines = [paf_comment("ACC1_COX1", "5M2G5M")] + feature_lines(
            "MP000001", seqid, 1, len(genome_seq), "+", "ACC1_COX1",
            0.9)

        out_fasta, _coords, tsv = self._run(
            lines, {seqid: genome_seq}, ["COX1"], "animal_mt", [1])

        self.assertEqual(self._tsv_rows(tsv)[0]["status"], "pass")
        emitted = out_fasta.read_text().splitlines()[1]
        self.assertEqual(emitted, genome_seq)


class TestFrameFlag(BaseCase):
    """An emitted barcode that is not a whole number of codons is
    flagged without changing its status, coordinates or sequence."""

    SEQID = "contig_1"

    def _run_one(self, seq, cigar=None, identity=0.9, **kwargs):
        lines = feature_lines(
            "MP000001", self.SEQID, 1, len(seq), "+", "ACC1_COX1",
            identity)
        if cigar:
            lines = [paf_comment("ACC1_COX1", cigar)] + lines
        fasta, coords, tsv = self._run(
            lines, {self.SEQID: seq}, ["COX1"], "animal_mt", [1],
            **kwargs)
        return (
            fasta.read_text().splitlines(),
            [ln.split("\t") for ln in coords.read_text().splitlines()],
            self._tsv_rows(tsv)[0],
            lines[-1],
        )

    def test_pass_whole_codons(self):
        seq = clean_cds(20)
        _fasta, coords, row, source = self._run_one(seq)
        self.assertEqual(row["frame_ok"], "true")
        self.assertEqual(row["frame_warning"], "")
        self.assertEqual("\t".join(coords[0]), source + ";frame_ok=true")

    def test_pass_broken_frame(self):
        seq = clean_cds(5) + "TA" + clean_cds(5)
        fasta, coords, row, source = self._run_one(seq, cigar="5M2G5M")
        self.assertEqual(row["status"], "pass")
        self.assertEqual(row["reason"], "")
        self.assertEqual(row["frame_ok"], "false")
        self.assertEqual(row["frame_warning"], vb.FRAME_WARNING_LENGTH)
        # Only the attribute is added: coordinates and sequence stand.
        self.assertEqual("\t".join(coords[0]), source + ";frame_ok=false")
        self.assertEqual((row["start"], row["end"]), ("1", str(len(seq))))
        self.assertEqual(fasta, [f">COX1_contig_1_1_{len(seq)}", seq])

    def test_partial_whole_codons(self):
        seq = clean_cds(40) + "TAA" + CLEAN_CODON * 3
        fasta, coords, row, source = self._run_one(seq, partial_min_nt=100)
        self.assertEqual(row["status"], "partial")
        self.assertEqual(row["frame_ok"], "true")
        self.assertEqual(row["frame_warning"], "")
        # The source row stays verbatim; the derived row has the flag.
        self.assertEqual("\t".join(coords[0]), source)
        self.assertTrue(coords[1][8].endswith(";frame_ok=true"))
        self.assertEqual(fasta[1], clean_cds(40))

    def test_partial_broken_frame(self):
        body = clean_cds(20) + "G" + CLEAN_CODON * 20
        seq = body + "TAA" + CLEAN_CODON * 3
        fasta, coords, row, _source = self._run_one(
            seq, cigar="20M1G24M", partial_min_nt=100)
        self.assertEqual(row["status"], "partial")
        self.assertEqual(row["reason"], vb.REASON_INTERNAL_STOP)
        self.assertEqual(row["frame_ok"], "false")
        self.assertEqual(row["frame_warning"], vb.FRAME_WARNING_LENGTH)
        self.assertTrue(coords[1][8].endswith(";frame_ok=false"))
        self.assertEqual(fasta[1], body)
        self.assertEqual((row["start"], row["end"]), ("1", str(len(body))))

    def test_unshipped_locus_has_no_flag(self):
        _fasta, _coords, row, _source = self._run_one(
            clean_cds(20), identity=0.3)
        self.assertEqual(row["status"], "fail")
        self.assertEqual((row["frame_ok"], row["frame_warning"]), ("", ""))


class TestPartialRecovery(BaseCase):
    """Task 51 — a locus that fails only on a short, isolated internal
    stop is trimmed to its longest stop-free stretch and shipped as a
    labelled `partial` instead of dropped, provided that stretch clears
    `--partial-min-nt` (§3.1, §3.2)."""

    def test_no_regression_clean_orf_still_plain_pass(self):
        seq = clean_cds(20)
        seqid = "contig_1"
        gff_lines = feature_lines(
            "MP000001", seqid, 1, len(seq), "+", "ACC1_COX1", 0.9)

        out_fasta, _coords, tsv = self._run(
            gff_lines, {seqid: seq}, ["COX1"], "animal_mt", [2, 5],
            partial_min_nt=100)

        row = self._tsv_rows(tsv)[0]
        self.assertEqual(row["status"], "pass")
        self.assertEqual(row["source_start"], row["start"])
        self.assertEqual(row["source_end"], row["end"])
        self.assertEqual(row["source_length_nt"], row["length_nt"])
        headers = self._fasta_headers(out_fasta)
        self.assertEqual(headers, [f"COX1_{seqid}_1_{len(seq)}"])

    def test_rescue_at_3prime_end_plus_strand(self):
        # 40 clean codons, a universal stop, 3 more clean codons.
        body = clean_cds(40)
        tail = clean_cds(3)[3:]  # 2 extra codons worth, no leading ATG
        seq = body + "TAA" + "GGT" + tail
        seqid = "contig_1"
        gff_lines = feature_lines(
            "MP000001", seqid, 1, len(seq), "+", "ACC1_COX1", 0.9)

        _fasta, _coords, tsv = self._run(
            gff_lines, {seqid: seq}, ["COX1"], "animal_mt", [1],
            partial_min_nt=100)

        row = self._tsv_rows(tsv)[0]
        self.assertEqual(row["status"], "partial")
        self.assertEqual(row["reason"], vb.REASON_INTERNAL_STOP)
        self.assertEqual(int(row["n_internal_stops"]), 1)
        self.assertEqual(int(row["start"]), 1)
        self.assertEqual(int(row["end"]), len(body))
        self.assertEqual(int(row["length_nt"]), len(body))
        self.assertEqual(int(row["source_start"]), 1)
        self.assertEqual(int(row["source_end"]), len(seq))
        self.assertEqual(int(row["source_length_nt"]), len(seq))

    def test_rescue_at_3prime_end_minus_strand_coordinate_mapping(self):
        # Same case as above, mirrored onto the minus strand — this is
        # where an off-by-one in the offset->genome mapping would hide.
        body = clean_cds(40)
        seq = body + "TAA" + "GGT" * 3
        seqid = "contig_1"
        genome = revcomp(seq)
        gff_lines = feature_lines(
            "MP000001", seqid, 1, len(seq), "-", "ACC1_COX1", 0.9)

        out_fasta, _coords, tsv = self._run(
            gff_lines, {seqid: genome}, ["COX1"], "animal_mt", [1],
            partial_min_nt=100)

        row = self._tsv_rows(tsv)[0]
        self.assertEqual(row["status"], "partial")
        self.assertEqual(int(row["start"]), len(seq) - len(body) + 1)
        self.assertEqual(int(row["end"]), len(seq))
        emitted = out_fasta.read_text().splitlines()[1]
        self.assertEqual(emitted, body)

    def test_rescue_at_5prime_end_selects_3prime_segment(self):
        head = clean_cds(2)
        tail = clean_cds(40)
        seq = head + "TAA" + tail
        seqid = "contig_1"
        gff_lines = feature_lines(
            "MP000001", seqid, 1, len(seq), "+", "ACC1_COX1", 0.9)

        _fasta, _coords, tsv = self._run(
            gff_lines, {seqid: seq}, ["COX1"], "animal_mt", [1],
            partial_min_nt=100)

        row = self._tsv_rows(tsv)[0]
        self.assertEqual(row["status"], "partial")
        self.assertEqual(int(row["start"]), len(head) + 3 + 1)
        self.assertEqual(int(row["end"]), len(seq))
        self.assertEqual(int(row["length_nt"]), len(tail))

    def test_frameshifts_before_and_after_stop_offsets_account_for_gaps(
        self,
    ):
        # Mirrors the §2 COX1 CIGAR shape: frameshift junctions on
        # both sides of the internal stop. The rescued segment spans
        # the back half of the second CIGAR block, a frameshift gap,
        # and the whole third block.
        region0 = clean_cds(30)               # 90nt, 30 codons
        gap1 = "TA"                            # 2nt frameshift junk
        region1 = clean_cds(5) + "TAA" + "GGT" * 30  # 36 codons
        gap2 = "TA"
        region2 = clean_cds(20)                # 60nt, 20 codons
        genome_seq = region0 + gap1 + region1 + gap2 + region2
        seqid = "contig_1"
        lines = [paf_comment("ACC1_COX1", "30M2G36M2G20M")] + feature_lines(
            "MP000001", seqid, 1, len(genome_seq), "+", "ACC1_COX1", 0.9)

        out_fasta, _coords, tsv = self._run(
            lines, {seqid: genome_seq}, ["COX1"], "animal_mt", [1],
            partial_min_nt=100)

        row = self._tsv_rows(tsv)[0]
        self.assertEqual(row["status"], "partial")
        self.assertEqual(int(row["n_internal_stops"]), 1)
        expected_len = len(genome_seq) - (
            len(region0) + len(gap1) + 6 * 3)  # up to+incl. the stop
        self.assertEqual(int(row["length_nt"]), expected_len)
        emitted = out_fasta.read_text().splitlines()[1]
        self.assertEqual(emitted, genome_seq[-expected_len:])

    def test_length_floor_below_minimum_fails(self):
        seq = clean_cds(10) + "TAA" + clean_cds(2)[3:]
        seqid = "contig_1"
        gff_lines = feature_lines(
            "MP000001", seqid, 1, len(seq), "+", "ACC1_COX1", 0.9)
        longest = len(clean_cds(10))

        _fasta, _coords, tsv = self._run(
            gff_lines, {seqid: seq}, ["COX1"], "animal_mt", [1],
            partial_min_nt=longest + 1)

        row = self._tsv_rows(tsv)[0]
        self.assertEqual(row["status"], "fail")
        self.assertEqual(row["reason"], vb.REASON_INTERNAL_STOP)
        self.assertEqual(int(row["n_internal_stops"]), 1)

    def test_length_floor_exactly_at_minimum_partial(self):
        seq = clean_cds(10) + "TAA" + clean_cds(2)[3:]
        seqid = "contig_1"
        gff_lines = feature_lines(
            "MP000001", seqid, 1, len(seq), "+", "ACC1_COX1", 0.9)
        longest = len(clean_cds(10))

        _fasta, _coords, tsv = self._run(
            gff_lines, {seqid: seq}, ["COX1"], "animal_mt", [1],
            partial_min_nt=longest)

        row = self._tsv_rows(tsv)[0]
        self.assertEqual(row["status"], "partial")

    def test_disabled_partial_min_nt_zero_reproduces_todays_behaviour(self):
        seq = clean_cds(40) + "TAA" + clean_cds(3)[3:]
        seqid = "contig_1"
        gff_lines = feature_lines(
            "MP000001", seqid, 1, len(seq), "+", "ACC1_COX1", 0.9)

        _fasta, _coords, tsv = self._run(
            gff_lines, {seqid: seq}, ["COX1"], "animal_mt", [1],
            partial_min_nt=0)

        row = self._tsv_rows(tsv)[0]
        self.assertEqual(row["status"], "fail")
        self.assertEqual(row["reason"], vb.REASON_INTERNAL_STOP)

    def test_earlier_failures_never_rescued(self):
        seq = clean_cds(20)
        seqid = "contig_1"

        # identity_below_floor
        gff_low_id = feature_lines(
            "MP000001", seqid, 1, len(seq), "+", "ACC1_COX1", 0.30)
        _fasta, _coords, tsv = self._run(
            gff_low_id, {seqid: seq}, ["COX1"], "animal_mt", [1],
            min_identity=60.0, partial_min_nt=100)
        row = self._tsv_rows(tsv)[0]
        self.assertEqual(row["status"], "fail")
        self.assertEqual(row["reason"], vb.REASON_IDENTITY_BELOW_FLOOR)

        # invalid_length: no CIGAR, every op a block-break -> nothing
        # translatable.
        lines = [paf_comment("ACC1_COX1", "5G")] + feature_lines(
            "MP000001", seqid, 1, 5, "+", "ACC1_COX1", 0.9)
        _fasta, _coords, tsv2 = self._run(
            lines, {seqid: "TAGTC"}, ["COX1"], "animal_mt", [1],
            partial_min_nt=100)
        row2 = self._tsv_rows(tsv2)[0]
        self.assertEqual(row2["status"], "fail")
        self.assertEqual(row2["reason"], vb.REASON_INVALID_LENGTH)

    def test_table_choice_pass_under_first_table_never_rescued(self):
        # AGA is a stop under table 2 but Ser under table 5 — trialled
        # in that order, table 5 passes outright, so this is a plain
        # pass, never even considered for rescue.
        seq = clean_cds(10) + "AGA" + clean_cds(10)[3:]
        result = vb.validate_orf(
            seq, None, [5, 2], 60.0, 0.95, partial_min_nt=100)
        self.assertEqual(result["status"], vb.STATUS_PASS)
        self.assertEqual(result["table"], 5)

    def test_find_orf_segments_no_blocks(self):
        self.assertEqual(vb.find_orf_segments([], 1), ([], 0))

    def test_table_choice_longer_segment_wins_regardless_of_order(self):
        # Same case as below, tables reversed — table 11's segment is
        # still the longer one even though it's tried second, and
        # table 2's shorter candidate must not overwrite it.
        seq = (
            clean_cds(5) + "AGA" + clean_cds(10)[3:]
            + "TGA" + clean_cds(3)[3:]
        )
        feature = {
            "seqid": "c1", "strand": "+", "cds": [(1, len(seq))],
            "start": 1, "end": len(seq),
        }
        result = vb.validate_orf(
            seq, None, [11, 2], 60.0, 0.95, feature=feature,
            partial_min_nt=30)
        self.assertEqual(result["status"], vb.STATUS_PARTIAL)
        self.assertEqual(result["table"], 11)

    def test_table_choice_picks_table_with_longer_segment(self):
        # AGA is a stop only under table 2; TGA is a stop only under
        # table 11. Both tables have exactly one internal stop, at
        # different positions, so the rescue picks whichever table's
        # stop leaves the longer stop-free stretch — table 11's, here.
        seq = (
            clean_cds(5) + "AGA" + clean_cds(10)[3:]
            + "TGA" + clean_cds(3)[3:]
        )
        feature = {
            "seqid": "c1", "strand": "+", "cds": [(1, len(seq))],
            "start": 1, "end": len(seq),
        }
        result = vb.validate_orf(
            seq, None, [2, 11], 60.0, 0.95, feature=feature,
            partial_min_nt=30)
        self.assertEqual(result["status"], vb.STATUS_PARTIAL)
        self.assertEqual(result["table"], 11)
        self.assertEqual(result["n_internal_stops"], 1)

    def test_terminal_stop_never_ends_segment_or_counts_as_internal(self):
        seq = clean_cds(10) + "TAA"
        result = vb.validate_orf(seq, None, [1], 60.0, 0.95)
        self.assertEqual(result["status"], vb.STATUS_PASS)
        self.assertEqual(result["n_internal_stops"], 0)

    def test_exon_junction_span_fails_instead_of_guessing(self):
        # A stop-free rescue candidate that would need to span two CDS
        # exons is refused rather than built as a spliced sub-range.
        exon1 = clean_cds(10)                     # 30nt, 10 codons
        # 3 clean codons, a non-terminal stop, 2 more clean codons —
        # the only stop-free segment (the 5' one) starts in exon1 and
        # ends partway through exon2.
        exon2 = "GGT" * 3 + "TAA" + "GGT" * 2      # 18nt, 6 codons
        seq = exon1 + exon2
        feature = {
            "seqid": "c1", "strand": "+",
            "cds": [(1, len(exon1)), (len(exon1) + 1, len(seq))],
            "start": 1, "end": len(seq),
        }
        result = vb.validate_orf(
            seq, None, [1], 60.0, 0.95, feature=feature,
            partial_min_nt=30)
        self.assertEqual(result["status"], vb.STATUS_FAIL)
        self.assertEqual(result["reason"], vb.REASON_INTERNAL_STOP)


class TestPartialMinNtCLI(unittest.TestCase):
    """§3.4 — 0 disables the rescue; any other value must clear
    Taxodactyl's own accepted-partial floor of 20 nt."""

    def test_zero_disables(self):
        self.assertEqual(vb.partial_min_nt_type("0"), 0)

    def test_twenty_accepted(self):
        self.assertEqual(vb.partial_min_nt_type("20"), 20)

    def test_above_twenty_accepted(self):
        self.assertEqual(vb.partial_min_nt_type("100"), 100)

    def test_one_to_nineteen_rejected(self):
        for value in (1, 5, 19):
            with self.subTest(value=value):
                with self.assertRaises(argparse.ArgumentTypeError):
                    vb.partial_min_nt_type(str(value))


if __name__ == "__main__":
    unittest.main()
