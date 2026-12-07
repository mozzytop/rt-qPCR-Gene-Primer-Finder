"""Acceptance checks for consistent "Matches selected coding sequence" labels."""

import unittest
from unittest.mock import patch

from Bio import Entrez
from streamlit.testing.v1 import AppTest

import ncbi_fixtures as fx
import ncbi_queries
from ncbi_queries import PMCSearchResult, VerifiedPrimerPair

LABEL = "Matches selected coding sequence"
ACCESSION = "NM_000001.1"
URL = f"https://www.ncbi.nlm.nih.gov/nuccore/{ACCESSION}"


class MatchLabelAppTest(unittest.TestCase):
    def setUp(self):
        fake = fx.FakeNCBI(genbank={ACCESSION: fx.HUMAN_NM})
        patcher = patch.object(Entrez, "_open", fake)
        patcher.start()
        self.addCleanup(patcher.stop)
        self.at = AppTest.from_file("app.py", default_timeout=30)
        self.at.secrets["ncbi_email"] = "tester@example.test"
        self.at.run()
        self.at.text_input[0].set_value(URL)
        self.at.button[0].click().run()
        self.assertEqual(self.at.session_state.cds.accession, ACCESSION)

    # helpers -------------------------------------------------------------

    def enter_primers(self, forward, reverse):
        inputs = {t.label: t for t in self.at.text_input}
        inputs["Forward Primer"].set_value(forward)
        inputs["Reverse Primer"].set_value(reverse)
        self.at.run()

    def click(self, label):
        next(b for b in self.at.button if b.label == label).click().run()
        self.assertFalse(self.at.exception, self.at.exception)

    def visible_text(self):
        parts = [m.value for m in self.at.markdown]
        for kind in (self.at.success, self.at.info, self.at.warning, self.at.error):
            parts.extend(e.value for e in kind)
        parts.extend(c.value for c in self.at.code)
        return "\n".join(parts)

    # tests ---------------------------------------------------------------

    def test_successful_pair_uses_same_label_in_app_preview_and_txt(self):
        self.enter_primers(fx.FORWARD_PRIMER, fx.REVERSE_PRIMER)
        manual = [s.value for s in self.at.success if LABEL in s.value]
        self.assertEqual(manual, [f"{LABEL} ({ACCESSION})"])

        self.click("Generate Report")
        report_txt = self.at.session_state.final_report  # the .txt download's data
        report_html = self.at.session_state.final_report_html

        self.assertIn(f"Result: {LABEL} ({ACCESSION})", report_txt)
        self.assertIn(f"Accession: {ACCESSION} (CDS", report_txt)
        self.assertIn(f"{LABEL} ({ACCESSION})", report_html)
        self.assertIn(ACCESSION, report_html)
        preview = [m.value for m in self.at.markdown if m.value.startswith('<div class="report-box">')]
        self.assertEqual(len(preview), 1)
        self.assertIn(LABEL, preview[0])
        pill = [m.value for m in self.at.markdown if "status-pill" in m.value and LABEL in m.value]
        self.assertTrue(any(ACCESSION in p for p in pill))

    def test_failed_pair_never_receives_label(self):
        self.enter_primers(fx.UNRELATED_PRIMER, fx.UNRELATED_PRIMER)
        self.assertNotIn(LABEL, self.visible_text())
        self.click("Generate Report")
        self.assertEqual(self.at.session_state.final_report, "")
        self.assertNotIn(LABEL, self.visible_text())

    def test_partial_match_never_receives_label(self):
        # Forward maps, reverse does not.
        self.enter_primers(fx.FORWARD_PRIMER, fx.UNRELATED_PRIMER)
        self.assertNotIn(LABEL, self.visible_text())
        # Reverse given in the wrong orientation (binds the sense strand).
        self.enter_primers(fx.FORWARD_PRIMER, fx.FIXTURE_CDS[220:242])
        self.assertNotIn(LABEL, self.visible_text())
        self.click("Generate Report")
        self.assertEqual(self.at.session_state.final_report, "")

    def test_pmc_results_use_same_label(self):
        pair = VerifiedPrimerPair(
            forward=fx.FORWARD_PRIMER,
            reverse=fx.REVERSE_PRIMER,
            reverse_comp=fx.FIXTURE_CDS[220:242],
            fwd_position=30,
            rev_position=58,
            source_pmcid="PMC11",
            title="Fixture article",
            citation="Doe J. Fixture article. Fixture Journal 2024.",
        )
        canned = PMCSearchResult(articles=[{"title": "Fixture article", "pmcid": "PMC11"}],
                                 verified_pairs=[pair], articles_fetched=1)
        with patch.object(ncbi_queries, "search_pmc_for_primer_pairs", return_value=canned):
            self.click("Search PMC for Primers")

        pills = [m.value for m in self.at.markdown if "status-pill" in m.value and LABEL in m.value]
        self.assertTrue(pills)
        self.assertIn(ACCESSION, pills[0])

    def test_pmc_partial_results_are_identified(self):
        canned = PMCSearchResult(
            articles=[{"title": "A", "pmcid": "PMC1"}], articles_fetched=1,
            partial=True, throttled=True,
            notice="NCBI throttled the PMC search (HTTP 429). These results are partial. "
                   "Wait a few seconds, then try Search PMC for Primers again.",
        )
        with patch.object(ncbi_queries, "search_pmc_for_primer_pairs", return_value=canned):
            self.click("Search PMC for Primers")
        warnings = " ".join(w.value for w in self.at.warning)
        self.assertIn("Partial results", warnings)
        self.assertIn("try Search PMC for Primers again", warnings)
        self.assertNotIn(LABEL, self.visible_text())


if __name__ == "__main__":
    unittest.main()
