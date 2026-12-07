"""Filter DNA drops FASTA header lines instead of keeping their letters."""

import unittest

from utils import filter_dna


class FilterDnaTest(unittest.TestCase):
    def test_header_letters_are_not_kept(self):
        pasted = ">test seq\n  1 atgttcaact cgatgacccc\n 21 accaccaatc"
        self.assertEqual(filter_dna(pasted), "atgttcaactcgatgaccccaccaccaatc")

    def test_multi_record_and_indented_headers(self):
        pasted = (
            ">NM_005269.3 Homo sapiens GLI1, mRNA\nATGTTC\n"
            "  >second record, Mus musculus\nGGCCAA\n"
        )
        self.assertEqual(filter_dna(pasted), "ATGTTCGGCCAA")

    def test_greater_than_mid_line_is_not_a_header(self):
        # Only a '>' that starts a line marks a header.
        self.assertEqual(filter_dna("ACGT > TTGCA"), "ACGTTTGCA")

    def test_plain_sequences_are_unchanged(self):
        self.assertEqual(filter_dna("AGC GTG\nAGC 12 U"), "AGCGTGAGCU")


if __name__ == "__main__":
    unittest.main()
