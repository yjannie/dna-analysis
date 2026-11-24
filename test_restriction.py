"""예상값은 코드 실행 결과가 아니라 FASTA의 G|AATTC 위치로 정했습니다."""

import csv
from pathlib import Path
import tempfile
import unittest

from analyze_restriction import (
    analyze_sequence, analyze_fasta, run_analysis, SUMMARY_COLUMNS,
)


class RestrictionTests(unittest.TestCase):
    def test_one_site_and_coordinate(self):
        row, sites, fragments = analyze_sequence(1, "one", "AAGAATTCCC")
        self.assertEqual(row["recognition_starts_1based"], "3")
        self.assertEqual(row["cut_after_bp"], "3")
        self.assertEqual(row["fragment_lengths_bp"], "3;7")
        self.assertEqual(sites[0]["recognition_end_1based"], 8)
        self.assertEqual(fragments[1]["start_1based"], 4)

    def test_no_site_is_valid_zero(self):
        row, _, _ = analyze_sequence(1, "none", "ACGTACGT")
        self.assertEqual(row["status"], "ok")
        self.assertEqual(row["site_count"], 0)
        self.assertEqual(row["fragment_lengths_bp"], "8")

    def test_short_sequence(self):
        row, _, _ = analyze_sequence(1, "short", "A")
        self.assertEqual(row["fragment_lengths_bp"], "1")

    def test_exact_motif_and_terminal_sites(self):
        row, _, _ = analyze_sequence(1, "motif", "GAATTC")
        self.assertEqual(row["fragment_lengths_bp"], "1;5")
        row, _, _ = analyze_sequence(1, "terminal", "GAATTCGAATTC")
        self.assertEqual(row["cut_after_bp"], "1;7")
        self.assertEqual(row["fragment_lengths_bp"], "1;6;5")

    def test_normalization(self):
        row, _, _ = analyze_sequence(1, "lower", "  aagaattccc  ")
        self.assertEqual(row["fragment_lengths_bp"], "3;7")

    def test_invalid_not_recorded_as_zero(self):
        for sequence, status in [("", "empty_sequence"),
                                 ("GAANTC", "invalid_character"),
                                 ("AC GT", "invalid_character")]:
            row, sites, fragments = analyze_sequence(1, "bad", sequence)
            self.assertEqual(row["status"], status)
            self.assertEqual(row["site_count"], "")
            self.assertEqual(row["fragment_lengths_bp"], "")
            self.assertEqual(sites, [])
            self.assertEqual(fragments, [])

    def test_supplied_fasta_expected_values(self):
        path = Path(__file__).with_name("dna_sequences.fasta")
        rows, _, _ = analyze_fasta(path)
        self.assertEqual(len(rows), 3)
        expected = [("DNA_A", "20;80", "20;60;40"),
                    ("DNA_B", "10;50", "10;40;70"),
                    ("DNA_C", "30;90", "30;60;30")]
        for row, (name, cuts, lengths) in zip(rows, expected):
            self.assertEqual(row["sequence_id"], name)
            self.assertEqual(row["length_bp"], 120)
            self.assertEqual(row["site_count"], 2)
            self.assertEqual(row["cut_after_bp"], cuts)
            self.assertEqual(row["fragment_lengths_bp"], lengths)
            self.assertEqual(row["fragment_sum_bp"], 120)
            self.assertEqual(row["fragment_count"], 3)

    def test_multiline_duplicate_ids_and_csv_connection(self):
        with tempfile.TemporaryDirectory() as directory:
            base = Path(directory)
            fasta = base / "test.fasta"
            fasta.write_text(">same\nAAGAA\nTTCCC\n>same\nACGT\n>empty\n>bad\nN\n",
                             encoding="utf-8")
            output = base / "results"
            run_analysis(fasta, output)
            with open(output / "summary.csv", encoding="utf-8-sig",
                      newline="") as handle:
                reader = csv.DictReader(handle)
                self.assertEqual(reader.fieldnames, SUMMARY_COLUMNS)
                rows = list(reader)
            self.assertEqual(len(rows), 4)
            self.assertEqual(rows[0]["sequence_id"], rows[1]["sequence_id"])
            self.assertEqual(rows[1]["record_no"], "2")
            self.assertEqual(rows[0]["fragment_lengths_bp"], "3;7")
            self.assertEqual(rows[2]["status"], "empty_sequence")
            self.assertEqual(rows[3]["site_count"], "")
            for name in ["digest_map.png", "fragment_lengths.png"]:
                self.assertGreater((output / name).stat().st_size, 0)

    def test_empty_and_nonfasta_files(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "bad.fasta"
            for text in ["", "ACGT\n"]:
                path.write_text(text, encoding="utf-8")
                with self.assertRaises(ValueError):
                    analyze_fasta(path)


if __name__ == "__main__":
    unittest.main(verbosity=2)
