"""Unit tests for bin/insilico_pcr.py — primer search and pairing."""

import importlib.util
import random
import unittest
from pathlib import Path

_spec = importlib.util.spec_from_file_location(
    "insilico_pcr",
    Path(__file__).resolve().parents[2] / "bin" / "insilico_pcr.py")
pcr = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(pcr)

FWD = "CGCGCATGGTGGATTCACAATCC"
REV = "GTTATGCATGAACGTAATGCTC"
LIMIT = 3
BOUNDS = [50, 400]


def filler(n, seed):
    return "".join(random.Random(seed).choices("ACGT", k=n))


def mutate(primer, n):
    """Change the first ``n`` bases."""
    swap = {"A": "C", "C": "A", "G": "T", "T": "G"}
    return "".join(swap[b] for b in primer[:n]) + primer[n:]


INNER = filler(120, 1)
AMPLICON = FWD + INNER + pcr.revcomp(REV)
LEFT, RIGHT = filler(200, 2), filler(300, 3)


def amplify(contigs, circular=(), bounds=BOUNDS, limit=LIMIT):
    if isinstance(contigs, str):
        contigs = {"c1": contigs}
    return pcr.amplify(contigs, set(circular), FWD, REV, limit, bounds)


def primer_set(forward, reverse, limit=LIMIT):
    return {
        "forward": {"name": "F", "seq": forward},
        "reverse": {"name": "R", "seq": reverse},
        "max_mismatches": limit, "product_length": BOUNDS}


class TestFallbacks(unittest.TestCase):
    FWD2, REV2 = filler(20, 21), filler(20, 22)
    FWD3, REV3 = filler(20, 23), filler(20, 24)
    SETS = [primer_set(FWD, REV), primer_set(FWD2, REV2),
            primer_set(FWD3, REV3)]

    @staticmethod
    def product(forward, reverse, seed, size=130):
        return forward + filler(size, seed) + pcr.revcomp(reverse)

    def run_sets(self, *parts):
        contig = LEFT + "".join(part + RIGHT * 2 for part in parts)
        used, result = pcr.amplify_with_fallbacks(
            {"c1": contig}, set(), self.SETS)
        return self.SETS.index(used), result

    def test_first_pair_wins_even_when_a_fallback_is_closer(self):
        used, result = self.run_sets(
            self.product(mutate(FWD, 3), REV, 31),
            self.product(self.FWD2, self.REV2, 32))
        self.assertEqual(used, 0)
        self.assertEqual(result["products"][0]["sequence"], filler(130, 31))

    def test_ambiguous_first_pair_is_not_replaced(self):
        used, result = self.run_sets(
            self.product(FWD, REV, 31), self.product(FWD, REV, 33),
            self.product(self.FWD2, self.REV2, 32))
        self.assertEqual((used, result["reason"]), (0, pcr.REASON_MULTIPLE))

    def test_closest_fallback_wins(self):
        used, result = self.run_sets(
            self.product(mutate(self.FWD2, 1), mutate(self.REV2, 1), 32),
            self.product(self.FWD3, mutate(self.REV3, 1), 34))
        self.assertEqual(used, 2)
        self.assertIsNone(result["reason"])

    def test_fallback_used_when_first_product_has_wrong_length(self):
        used, _ = self.run_sets(
            self.product(FWD, REV, 31, size=500),
            self.product(self.FWD2, self.REV2, 32))
        self.assertEqual(used, 1)

    def test_first_pair_reported_when_nothing_works(self):
        used, result = self.run_sets(self.product(FWD, REV, 31, size=500))
        self.assertEqual((used, result["reason"]), (0, pcr.REASON_LENGTH))
        self.assertEqual(
            self.run_sets()[1]["reason"], pcr.REASON_SITE_NOT_FOUND)


class TestAmbiguityCodes(unittest.TestCase):

    def test_code_matches_only_its_bases(self):
        for template, mismatches in (("ACA", 0), ("ACG", 0), ("ACT", 1),
                                     ("ACN", 1), ("ACR", 1)):
            self.assertEqual(
                pcr.find_sites(template, 1, "ACR", 3),
                ([(0, mismatches)], mismatches), template)

    def test_reverse_complement(self):
        self.assertEqual(pcr.revcomp("ACGTRYMKSWBDHVN"), "NBDHVWSMKRYACGT")
        for code, bases in pcr.IUPAC.items():
            self.assertEqual(
                set(pcr.IUPAC[pcr.revcomp(code)]), set(pcr.revcomp(bases)))


class TestAmplify(unittest.TestCase):

    def test_plus_strand_with_primers_trimmed(self):
        result = amplify(LEFT + AMPLICON + RIGHT)
        self.assertIsNone(result["reason"])
        [product] = result["products"]
        self.assertEqual(product["sequence"], INNER)
        self.assertEqual(
            (product["strand"], product["start"], product["end"]),
            ("+", 224, 343))
        self.assertEqual(product["forward"], (201, 223, 0))
        self.assertEqual(product["reverse"], (344, 365, 0))

    def test_minus_strand_same_sequence(self):
        contig = pcr.revcomp(LEFT + AMPLICON + RIGHT)
        [product] = amplify(contig)["products"]
        self.assertEqual(product["sequence"], INNER)
        self.assertEqual(product["strand"], "-")
        self.assertEqual(
            pcr.revcomp(contig[product["start"] - 1:product["end"]]), INNER)
        for name, primer in (("forward", FWD), ("reverse", pcr.revcomp(REV))):
            start, end, _ = product[name]
            self.assertEqual(
                pcr.revcomp(contig[start - 1:end]), primer)

    def test_lower_case_contig(self):
        [product] = amplify((LEFT + AMPLICON).lower())["products"]
        self.assertEqual(product["sequence"], INNER)

    def test_found_at_every_origin_position(self):
        genome = LEFT + AMPLICON + RIGHT
        size = len(genome)
        for strand in "+-":
            for cut in range(195, 370, 5):
                contig = genome[cut:] + genome[:cut]
                if strand == "-":
                    contig = pcr.revcomp(contig)
                with self.subTest(strand=strand, cut=cut):
                    result = amplify(contig, circular=["c1"])
                    [product] = result["products"]
                    self.assertEqual(product["sequence"], INNER)
                    self.assertTrue(1 <= product["start"] <= size)
                    self.assertEqual(
                        product["end"] - product["start"] + 1, len(INNER))
                    doubled = contig * 2
                    emitted = doubled[product["start"] - 1:product["end"]]
                    self.assertEqual(
                        emitted if strand == "+" else pcr.revcomp(emitted),
                        INNER)

    def test_split_product_not_joined_on_linear_contig(self):
        genome = LEFT + AMPLICON + RIGHT
        contig = genome[280:] + genome[:280]
        result = amplify(contig)
        self.assertEqual(result["reason"], pcr.REASON_NOT_PAIRED)
        self.assertEqual(result["products"], [])

    def test_mismatches_at_and_over_limit(self):
        def contig(n):
            return (LEFT + mutate(FWD, n) + INNER
                    + pcr.revcomp(mutate(REV, 1)) + RIGHT)
        [product] = amplify(contig(LIMIT))["products"]
        self.assertEqual(product["forward"][2], LIMIT)
        self.assertEqual(product["reverse"][2], 1)
        over = amplify(contig(LIMIT + 1))
        self.assertEqual(over["reason"], pcr.REASON_SITE_NOT_FOUND)
        self.assertEqual(
            over["best_mismatches"], {"forward": LIMIT + 1, "reverse": 1})

    def test_ambiguous_base_is_a_mismatch(self):
        contig = LEFT + "N" + AMPLICON[1:] + RIGHT
        [product] = amplify(contig)["products"]
        self.assertEqual(product["forward"][2], 1)

    def test_one_site_missing(self):
        for contig in (LEFT + FWD + RIGHT, LEFT + pcr.revcomp(REV) + RIGHT):
            result = amplify(contig)
            self.assertEqual(result["reason"], pcr.REASON_SITE_NOT_FOUND)
            self.assertEqual(result["products"], [])

    def test_nothing_to_search(self):
        for contigs in ({}, {"c1": "ACGT"}):
            result = amplify(contigs)
            self.assertEqual(result["reason"], pcr.REASON_SITE_NOT_FOUND)
            self.assertEqual(
                result["best_mismatches"], {"forward": None, "reverse": None})

    def test_sites_on_different_contigs_not_paired(self):
        result = amplify({
            "c1": LEFT + FWD + RIGHT, "c2": LEFT + pcr.revcomp(REV)})
        self.assertEqual(result["reason"], pcr.REASON_NOT_PAIRED)

    def test_sites_facing_away_not_paired(self):
        contig = LEFT + pcr.revcomp(REV) + INNER + FWD + RIGHT
        self.assertEqual(amplify(contig)["reason"], pcr.REASON_NOT_PAIRED)

    def test_length_limits_are_inclusive(self):
        contig = LEFT + AMPLICON + RIGHT
        for bounds in ([120, 120], [1, 120], [120, 999]):
            self.assertIsNone(amplify(contig, bounds=bounds)["reason"])
        for bounds in ([121, 999], [1, 119]):
            result = amplify(contig, bounds=bounds)
            self.assertEqual(result["reason"], pcr.REASON_LENGTH)
            self.assertEqual(result["products"][0]["length"], 120)

    def test_identical_copies_all_returned(self):
        contig = LEFT + AMPLICON + RIGHT * 2 + pcr.revcomp(AMPLICON) + LEFT
        result = amplify(contig)
        self.assertIsNone(result["reason"])
        self.assertEqual(
            [p["strand"] for p in result["products"]], ["+", "-"])

    def test_different_products_are_ambiguous(self):
        other = FWD + filler(130, 9) + pcr.revcomp(REV)
        result = amplify(LEFT + AMPLICON + RIGHT * 2 + other + LEFT)
        self.assertEqual(result["reason"], pcr.REASON_MULTIPLE)
        self.assertEqual(len(result["products"]), 2)

    def test_closest_match_wins_over_a_weaker_one(self):
        def product(n_forward, n_reverse, seed):
            return (mutate(FWD, n_forward) + filler(130, seed)
                    + pcr.revcomp(mutate(REV, n_reverse)))
        # Judged on the worse primer: 1+1 beats 0+2.
        contig = (LEFT + product(0, 2, 8) + RIGHT * 2 + product(1, 1, 9)
                  + LEFT)
        result = amplify(contig)
        self.assertIsNone(result["reason"])
        self.assertEqual(
            [p["sequence"] for p in result["products"]], [filler(130, 9)])
        self.assertEqual(result["n_weaker"], 1)

    def test_no_weaker_products_is_zero(self):
        self.assertEqual(amplify(LEFT + AMPLICON)["n_weaker"], 0)
        self.assertEqual(amplify(LEFT)["n_weaker"], 0)

    def test_closer_match_outside_length_range_is_not_used(self):
        contig = (LEFT + FWD + filler(500, 5) + pcr.revcomp(REV)
                  + RIGHT * 2 + mutate(FWD, 1) + INNER + pcr.revcomp(REV))
        [product] = amplify(contig)["products"]
        self.assertEqual(product["sequence"], INNER)

    def test_span_never_exceeds_a_circle(self):
        contig = pcr.revcomp(REV) + "ACGTACGTAC" + FWD
        result = amplify(contig, circular=["c1"], bounds=[1, 400])
        self.assertEqual(result["reason"], pcr.REASON_NOT_PAIRED)


if __name__ == "__main__":
    unittest.main()
