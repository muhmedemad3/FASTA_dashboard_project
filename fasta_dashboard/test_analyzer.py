import unittest

from analyzer import analyze, compare, parse_fasta


class AnalyzerTests(unittest.TestCase):
    def test_quality(self):
        rows = analyze(parse_fasta(">a\nACGT\n>b\nACGT\n>c\nNNX\n>d\n"))
        self.assertEqual(rows[0]["GC %"], 50)
        self.assertTrue(rows[1]["Duplicate"])
        self.assertIn("High N", rows[2]["Status"])
        self.assertEqual(rows[2]["Invalid"], "X")
        self.assertEqual(rows[3]["Status"], "Empty")

    def test_bad_input(self):
        for text in ("", "ACGT", ">\nACGT"):
            with self.assertRaises(ValueError):
                parse_fasta(text)

    def test_compare(self):
        result = compare("ACGT", "ACGA")
        self.assertEqual(result["Similarity %"], 75)
        self.assertEqual(result["Positional differences"], 1)
        self.assertEqual(compare("ACGT", "AC")["Length difference"], 2)
        self.assertIsNone(compare("", "")["Similarity %"])


if __name__ == "__main__":
    unittest.main()
