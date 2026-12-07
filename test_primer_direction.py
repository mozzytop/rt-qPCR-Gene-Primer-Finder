"""Direction labels for primers extracted from article text.

Short-form keywords ("F:", "R:", "fwd", "rev") must match only as standalone
tokens: the "r:" at the end of "primer:" used to label every
"Forward primer: 5'-...-3'" as reverse, which dropped real pairs.
"""

import unittest
from unittest.mock import patch

import ncbi_fixtures as fx
import ncbi_queries
from utils import _infer_direction, extract_primers_with_direction

FWD = fx.FORWARD_PRIMER
REV = fx.REVERSE_PRIMER


def directions(text: str) -> dict[str, str]:
    """Map each extracted primer sequence to its inferred direction."""
    return {p.sequence: p.direction for p in extract_primers_with_direction(text)}


class InferDirectionTest(unittest.TestCase):
    def assertDirection(self, before: str, expected: str):
        self.assertEqual(_infer_direction(before + "ACGT", len(before)), expected, before)

    def test_long_form_labels(self):
        self.assertDirection("Forward primer: 5'-", "forward")
        self.assertDirection("Reverse primer: 5'-", "reverse")
        self.assertDirection("Sense primer: 5'-", "forward")
        self.assertDirection("Antisense primer: 5'-", "reverse")
        self.assertDirection("anti-sense primer: 5'-", "reverse")
        self.assertDirection("anti sense primer: ", "reverse")

    def test_short_form_labels(self):
        self.assertDirection("GAPDH F: ", "forward")
        self.assertDirection("GAPDH F : ", "forward")
        self.assertDirection("GAPDH R: ", "reverse")
        self.assertDirection("GAPDH R : ", "reverse")
        self.assertDirection("Fwd ", "forward")
        self.assertDirection("Fwd: ", "forward")
        self.assertDirection("Rev ", "reverse")
        self.assertDirection("Rev. ", "reverse")

    def test_short_forms_inside_words_are_ignored(self):
        self.assertDirection("Primer: 5'-", "")
        self.assertDirection("Primer sequence (see Table 1): ", "")
        self.assertDirection("The leaf: ", "")
        self.assertDirection("As previously revealed in our review, ", "")

    def test_closest_keyword_wins(self):
        self.assertDirection(f"Forward primer: 5'-{FWD}-3', Reverse primer: 5'-", "reverse")
        self.assertDirection(f"Reverse primer: 5'-{REV}-3', Forward primer: 5'-", "forward")
        self.assertDirection(f"F: {FWD} R: ", "reverse")


class ExtractPrimersWithDirectionTest(unittest.TestCase):
    def test_forward_primer_colon_phrasing(self):
        text = f"Forward primer: 5'-{FWD}-3'; Reverse primer: 5'-{REV}-3'."
        self.assertEqual(directions(text), {FWD: "forward", REV: "reverse"})

    def test_sense_antisense_phrasing(self):
        text = f"sense primer: 5'-{FWD}-3' and antisense primer: 5'-{REV}-3'"
        self.assertEqual(directions(text), {FWD: "forward", REV: "reverse"})

    def test_table_style_short_labels(self):
        text = f"Table 1. qPCR primers. GAPDH F: {FWD} R: {REV} 112 bp"
        self.assertEqual(directions(text), {FWD: "forward", REV: "reverse"})

    def test_fwd_rev_abbreviations(self):
        text = f"Fwd 5'-{FWD}-3', Rev 5'-{REV}-3'"
        self.assertEqual(directions(text), {FWD: "forward", REV: "reverse"})


class ExtractAndVerifyPrimersTest(unittest.TestCase):
    def setUp(self):
        # The article XML is supplied up front, so nothing should reach NCBI.
        patcher = patch.object(
            ncbi_queries.NCBI_CLIENT,
            "efetch_text",
            side_effect=AssertionError("unexpected NCBI request"),
        )
        patcher.start()
        self.addCleanup(patcher.stop)

    def test_pair_found_from_forward_primer_colon_body(self):
        body = (
            "Total RNA was reverse transcribed and amplified by qPCR. "
            f"Forward primer: 5'-{FWD}-3'. Reverse primer: 5'-{REV}-3'."
        )
        article = {
            "pmc_id": "PMC11",
            "pmcid": "PMC11",
            "pmid": "110",
            "title": "Fixture article 11",
            "raw_xml": fx.pmc_article_xml("11", body),
        }
        pairs = ncbi_queries.extract_and_verify_primers(article, "FIXG1", fx.FIXTURE_CDS)
        self.assertEqual(len(pairs), 1)
        self.assertEqual(pairs[0].forward, FWD)
        self.assertEqual(pairs[0].reverse, REV)
        self.assertEqual(pairs[0].source_pmcid, "PMC11")


if __name__ == "__main__":
    unittest.main()
