"""Acceptance checks for the human/mouse reference transcript scope."""

import io
import unittest
from unittest.mock import patch

from Bio import Entrez, SeqIO
from streamlit.testing.v1 import AppTest

import ncbi_fixtures as fx
from ncbi_queries import (
    IneligibleTranscriptError,
    build_scoped_query,
    check_transcript_eligibility,
    fetch_eligible_transcript,
    run_refined_nucleotide_search,
    search_nucleotide,
)

URL = "https://www.ncbi.nlm.nih.gov/nuccore/{}"
CREDS = {"email": "tester@example.test", "api_key": None}

GENBANK = {
    "NM_000001.1": fx.HUMAN_NM,
    "NM_000002.2": fx.MOUSE_NM,
    "AF000003.1": fx.HUMAN_NOT_REFSEQ,
    "XM_000004.1": fx.HUMAN_PREDICTED_XM,
    "NM_000005.1": fx.HUMAN_NO_CDS,
}


def parse(genbank_text):
    return SeqIO.read(io.StringIO(genbank_text), "genbank")


class EligibilityCheckTest(unittest.TestCase):
    def test_human_and_mouse_fixtures_load_under_matching_selection(self):
        human = check_transcript_eligibility(parse(fx.HUMAN_NM), "Homo sapiens")
        mouse = check_transcript_eligibility(parse(fx.MOUSE_NM), "Mus musculus")
        self.assertTrue(human.eligible, human.reasons)
        self.assertEqual(human.taxonomy_id, "9606")
        self.assertTrue(mouse.eligible, mouse.reasons)
        self.assertEqual(mouse.taxonomy_id, "10090")

    def test_wrong_organism_is_rejected(self):
        result = check_transcript_eligibility(parse(fx.HUMAN_NM), "Mus musculus")
        self.assertFalse(result.eligible)
        self.assertIn("taxid 9606", result.message)
        self.assertIn("Mus musculus (taxid 10090) is selected", result.message)

    def test_non_refseq_records_are_rejected(self):
        for text in (fx.HUMAN_NOT_REFSEQ, fx.HUMAN_PREDICTED_XM):
            result = check_transcript_eligibility(parse(text), "Homo sapiens")
            self.assertFalse(result.eligible)
            self.assertIn("not a curated RefSeq mRNA", result.message)

    def test_record_without_cds_is_rejected(self):
        result = check_transcript_eligibility(parse(fx.HUMAN_NO_CDS), "Homo sapiens")
        self.assertFalse(result.eligible)
        self.assertIn("no annotated coding sequence", result.message)

    def test_record_without_taxonomy_is_rejected(self):
        text = fx.make_genbank("NM_000007.1", taxid=None)
        result = check_transcript_eligibility(parse(text), "Homo sapiens")
        self.assertFalse(result.eligible)
        self.assertIn("no NCBI taxonomy ID", result.message)

    def test_decision_uses_fetched_metadata_not_requested_id(self):
        # The URL asks for an NM_ accession, but NCBI returns a mouse record.
        fake = fx.FakeNCBI(genbank={"NM_000001.1": fx.MOUSE_NM})
        with patch.object(Entrez, "_open", fake):
            with self.assertRaises(IneligibleTranscriptError):
                fetch_eligible_transcript("NM_000001.1", "Homo sapiens", **CREDS)


class ScopedQueryTest(unittest.TestCase):
    def test_refined_query_is_wrapped_with_organism_scope(self):
        query = build_scoped_query('BRCA1[Title] OR "Mus musculus"[Organism]', "Homo sapiens")
        self.assertTrue(query.startswith('(BRCA1[Title] OR "Mus musculus"[Organism]) AND '))
        self.assertIn("txid9606[Organism:noexp]", query)
        self.assertIn("srcdb_refseq_known[PROP]", query)
        self.assertIn("biomol_mrna[PROP]", query)

    def test_refined_search_sends_scope_and_filters_results(self):
        fake = fx.FakeNCBI(
            nucleotide_ids=["1", "2", "3"],
            nucleotide_docs=[
                {"id": "1", "accession": "NM_000001.1", "title": "Homo sapiens FIXG1, mRNA", "taxid": "9606"},
                {"id": "2", "accession": "XM_000004.1", "title": "PREDICTED: Homo sapiens FIXG1", "taxid": "9606"},
                {"id": "3", "accession": "NM_000002.2", "title": "Mus musculus Fixg1, mRNA", "taxid": "10090"},
            ],
        )
        with patch.object(Entrez, "_open", fake):
            refined = run_refined_nucleotide_search(
                '"FIXG1"[Title] AND "Mus musculus"[Organism]', "Homo sapiens", **CREDS
            )
            initial = search_nucleotide("FIXG1", "Homo sapiens", **CREDS)

        self.assertEqual([r["accession"] for r in refined], ["NM_000001.1"])
        self.assertEqual([r["accession"] for r in initial], ["NM_000001.1"])
        searches = [r for r in fake.requests if r.utility == "esearch"]
        self.assertTrue(searches)
        for request in searches:
            self.assertIn("txid9606[Organism:noexp]", request.params["term"])


class PrimerFinderScopeAppTest(unittest.TestCase):
    """Drives app.py with Streamlit's AppTest against offline fixtures."""

    def setUp(self):
        self.fake = fx.FakeNCBI(genbank=dict(GENBANK))
        patcher = patch.object(Entrez, "_open", self.fake)
        patcher.start()
        self.addCleanup(patcher.stop)
        self.at = AppTest.from_file("app.py", default_timeout=30)
        self.at.secrets["ncbi_email"] = "tester@example.test"
        self.at.run()

    def submit(self, text):
        self.at.text_input[0].set_value(text)
        self.at.button[0].click().run()
        self.assertFalse(self.at.exception, self.at.exception)

    def select_organism(self, name):
        self.at.sidebar.selectbox[0].set_value(name).run()

    def errors(self):
        return " ".join(e.value for e in self.at.error)

    def load_human_with_results(self):
        self.submit(URL.format("NM_000001.1"))
        self.assertEqual(self.at.session_state.cds.accession, "NM_000001.1")
        inputs = {t.label: t for t in self.at.text_input}
        inputs["Forward Primer"].set_value(fx.FORWARD_PRIMER)
        inputs["Reverse Primer"].set_value(fx.REVERSE_PRIMER)
        self.at.run()
        next(b for b in self.at.button if b.label == "Generate Report").click().run()
        self.assertTrue(self.at.session_state.final_report)

    def test_human_url_loads_under_human(self):
        self.submit(URL.format("NM_000001.1"))
        self.assertEqual(self.at.session_state.cds.taxonomy_id, "9606")
        self.assertIn("Search PMC for Primers", [b.label for b in self.at.button])

    def test_mouse_url_loads_under_mouse(self):
        self.select_organism("Mus musculus")
        self.submit(URL.format("NM_000002.2"))
        self.assertEqual(self.at.session_state.cds.taxonomy_id, "10090")

    def test_ineligible_urls_are_rejected_with_clear_messages(self):
        cases = {
            "NM_000002.2": "Mus musculus (taxid 10090), but Homo sapiens (taxid 9606) is selected",
            "AF000003.1": "not a curated RefSeq mRNA",
            "XM_000004.1": "not a curated RefSeq mRNA",
            "NM_000005.1": "no annotated coding sequence",
        }
        for accession, expected in cases.items():
            with self.subTest(accession=accession):
                self.submit(URL.format(accession))
                self.assertIsNone(self.at.session_state.cds)
                self.assertIn(expected, self.errors())
                labels = [b.label for b in self.at.button]
                self.assertNotIn("Search PMC for Primers", labels)
                self.assertNotIn("Generate Report", labels)

    def test_rejected_target_cannot_reuse_previous_results(self):
        self.load_human_with_results()
        self.at.session_state.verified_pairs = ["stale"]
        self.at.session_state.pmc_articles = [{"title": "stale"}]

        self.submit(URL.format("NM_000005.1"))

        state = self.at.session_state
        self.assertIsNone(state.cds)
        self.assertEqual(state.selected_accession, "")
        self.assertEqual(state.final_report, "")
        self.assertEqual(state.final_report_html, "")
        self.assertEqual(state.fwd_primer, "")
        self.assertEqual(state.rev_primer, "")
        self.assertEqual(state.verified_pairs, [])
        self.assertEqual(state.pmc_articles, [])
        self.assertNotIn("Generate Report", [b.label for b in self.at.button])

    def test_organism_change_clears_transcript_and_results(self):
        self.load_human_with_results()
        self.select_organism("Mus musculus")
        self.assertIsNone(self.at.session_state.cds)
        self.assertEqual(self.at.session_state.final_report, "")
        self.assertNotIn("Generate Report", [b.label for b in self.at.button])

    def test_gene_search_refined_search_and_selection_enforce_scope(self):
        self.fake.nucleotide_ids = ["1", "2"]
        self.fake.nucleotide_docs = [
            {"id": "1", "accession": "NM_000001.1", "title": "Homo sapiens FIXG1, mRNA", "taxid": "9606"},
            {"id": "2", "accession": "NM_000002.2", "title": "Mus musculus Fixg1, mRNA", "taxid": "10090"},
        ]
        self.submit("FIXG1")
        self.assertEqual(
            [r["accession"] for r in self.at.session_state.summaries], ["NM_000001.1"]
        )

        refined = next(t for t in self.at.text_input if t.label == "NCBI Query String")
        refined.set_value('"FIXG1"[Title] AND "Mus musculus"[Organism]')
        next(b for b in self.at.button if b.label == "Run Refined Search").click().run()
        self.assertFalse(self.at.exception, self.at.exception)
        terms = [r.params["term"] for r in self.fake.requests if r.utility == "esearch"]
        self.assertEqual(len(terms), 2)
        self.assertTrue(terms[-1].startswith('("FIXG1"[Title] AND "Mus musculus"[Organism]) AND '))
        for term in terms:
            self.assertIn("txid9606[Organism:noexp]", term)

        next(b for b in self.at.button if b.label == "Use Selected Variant").click().run()
        self.assertEqual(self.at.session_state.cds.accession, "NM_000001.1")

        # A new target starts from its own query, not the previous edited one.
        self.submit("FIXG2")
        refined = next(t for t in self.at.text_input if t.label == "NCBI Query String")
        self.assertEqual(refined.value, '("FIXG2"[Title]) AND mRNA[Title]')

    def test_pasted_sequence_is_not_accepted_in_primer_finder(self):
        self.submit(fx.FIXTURE_CDS)
        self.assertIsNone(self.at.session_state.cds)
        self.assertIn("Pasted sequences aren't accepted", self.errors())
        self.assertEqual(self.fake.requests, [])

    def test_sequence_utilities_still_accept_pasted_input(self):
        pasted = "  1 atgttcaact cgatgacccc\n 21 accaccaatc "
        filter_area = next(t for t in self.at.text_area if t.key == "filter_dna_input")
        filter_area.set_value(pasted).run()
        self.assertTrue(
            any("atgttcaactcgatgaccccaccaccaatc" in m.value for m in self.at.markdown)
        )

        calc_area = next(t for t in self.at.text_area if t.key == "calc_input")
        calc_area.set_value("ATGC").run()
        rendered = " ".join(m.value for m in self.at.markdown)
        self.assertIn("Reverse Complement", rendered)
        self.assertIn("GCAT", rendered)


if __name__ == "__main__":
    unittest.main()
