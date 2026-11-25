"""지원 10종의 정해진 절단 규칙과 기존 EcoRI 예상값을 검증합니다."""

from contextlib import redirect_stdout
import csv
import io
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

from analyze_restriction import (
    analyze_sequence, analyze_fasta, run_analysis, SUMMARY_COLUMNS,
    SITE_COLUMNS, FRAGMENT_COLUMNS,
    SUPPORTED_ENZYMES, SCAN_COLUMNS, get_enzyme, scan_records, run_scan,
)


# 인식 서열과 입력 가닥 절단 오프셋. 실행 결과로 예상값을 만들지 않습니다.
KNOWN_RULES = [
    ("EcoRI", "GAATTC", 1), ("BamHI", "GGATCC", 1),
    ("HindIII", "AAGCTT", 1), ("XhoI", "CTCGAG", 1),
    ("PstI", "CTGCAG", 5), ("KpnI", "GGTACC", 5),
    ("EcoRV", "GATATC", 3), ("HaeIII", "GGCC", 2),
    ("AluI", "AGCT", 2), ("NotI", "GCGGCCGC", 2),
]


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
            output.mkdir()
            (output / "sites.csv").write_text("old detail", encoding="utf-8")
            (output / "fragments.csv").write_text("old detail", encoding="utf-8")
            (output / "enzyme_scan.csv").write_text("old scan", encoding="utf-8")
            with redirect_stdout(io.StringIO()):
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
            self.assertEqual(
                sorted(path.name for path in output.iterdir()),
                ["digest_map.png", "fragment_lengths.png", "summary.csv"],
            )

    def test_empty_and_nonfasta_files(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "bad.fasta"
            for text in ["", "ACGT\n"]:
                path.write_text(text, encoding="utf-8")
                with self.assertRaises(ValueError):
                    analyze_fasta(path)

    def test_exactly_ten_supported_enzymes(self):
        self.assertEqual(len(SUPPORTED_ENZYMES), 10)
        for name, motif, offset in KNOWN_RULES:
            enzyme = SUPPORTED_ENZYMES[name]
            self.assertEqual(str(enzyme.site), motif)
            self.assertEqual(enzyme.fst5, offset)
            self.assertTrue(enzyme.is_palindromic())

    def test_all_ten_known_cut_coordinates(self):
        for name, motif, offset in KNOWN_RULES:
            with self.subTest(enzyme=name):
                row, sites, fragments = analyze_sequence(1, "example", "AA" + motif + "CC", name)
                cut = 2 + offset
                self.assertEqual(row["enzyme"], name)
                self.assertEqual(row["recognition_starts_1based"], "3")
                self.assertEqual(row["cut_after_bp"], str(cut))
                self.assertEqual(row["fragment_lengths_bp"], f"{cut};{len(motif) + 4 - cut}")
                self.assertEqual(sites[0]["enzyme"], name)
                self.assertEqual(fragments[1]["enzyme"], name)

    def test_all_ten_exact_motifs(self):
        for name, motif, offset in KNOWN_RULES:
            with self.subTest(enzyme=name):
                row, _, _ = analyze_sequence(1, "exact", motif, name)
                self.assertEqual(row["fragment_lengths_bp"], f"{offset};{len(motif) - offset}")

    def test_all_ten_tandem_sites(self):
        for name, motif, offset in KNOWN_RULES:
            with self.subTest(enzyme=name):
                row, _, _ = analyze_sequence(1, "twice", motif * 2, name)
                self.assertEqual(row["site_count"], 2)
                self.assertEqual(row["fragment_lengths_bp"], f"{offset};{len(motif)};{len(motif) - offset}")

    def test_no_site_for_all_ten(self):
        for name in SUPPORTED_ENZYMES:
            row, _, _ = analyze_sequence(1, "none", "AAAAAAAAAAAA", name)
            self.assertEqual(row["site_count"], 0)
            self.assertEqual(row["fragment_lengths_bp"], "12")

    def test_psti_start_differs_from_cut(self):
        row, _, _ = analyze_sequence(1, "psti", "AACTGCAGCC", "PstI")
        self.assertEqual(row["recognition_starts_1based"], "3")
        self.assertEqual(row["cut_after_bp"], "7")
        self.assertEqual(row["fragment_lengths_bp"], "7;3")

    def test_enzymes_are_case_insensitive(self):
        self.assertEqual(get_enzyme("  bAmHi ")[0], "BamHI")
        row, _, _ = analyze_sequence(1, "case", "aaggatcccc", "bamhi")
        self.assertEqual(row["enzyme"], "BamHI")
        self.assertEqual(row["fragment_lengths_bp"], "3;7")

    def test_unsupported_enzyme_rejected(self):
        for name in ["", "EcoR1", "BsaI", "__import__('os')", None]:
            with self.subTest(name=name), self.assertRaises(ValueError):
                get_enzyme(name)

    def test_scan_order_and_error_rows(self):
        rows = scan_records([(1, "same", "GAATTC"), (2, "same", ""), (3, "bad", "N")])
        self.assertEqual(len(rows), 30)
        self.assertEqual(list(rows[0]), SCAN_COLUMNS)
        self.assertEqual(rows[0]["enzyme"], "EcoRI")
        self.assertEqual(rows[0]["site_count"], 1)
        self.assertEqual(rows[1]["site_count"], 0)
        self.assertEqual(rows[10]["record_no"], 2)
        self.assertEqual(rows[10]["status"], "empty_sequence")
        self.assertEqual(rows[20]["status"], "invalid_character")
        self.assertEqual(rows[20]["site_count"], "")

    def test_new_example_fasta(self):
        path = Path(__file__).with_name("multi_enzyme_examples.fasta")
        rows, _, _ = analyze_fasta(path)
        self.assertEqual(len(rows), 11)
        for name, motif, offset in KNOWN_RULES:
            selected, _, _ = analyze_fasta(path, name)
            matching = next(row for row in selected if row["sequence_id"] == name + "_example")
            self.assertEqual(matching["recognition_starts_1based"], "3")
            self.assertEqual(matching["cut_after_bp"], str(2 + offset))

    def test_basic_and_detailed_output_modes(self):
        path = Path(__file__).with_name("dna_sequences.fasta")
        with tempfile.TemporaryDirectory() as directory, redirect_stdout(io.StringIO()):
            output = Path(directory)
            basic = run_analysis(path, output, "AluI")
            with open(output / "summary.csv", encoding="utf-8-sig", newline="") as handle:
                reader = csv.DictReader(handle)
                basic_rows = list(reader)
                self.assertEqual(reader.fieldnames, SUMMARY_COLUMNS)
            self.assertEqual(len(basic_rows), len(basic))
            self.assertEqual(basic_rows[0]["enzyme"], "AluI")
            self.assertEqual(
                sorted(item.name for item in output.iterdir()),
                ["digest_map.png", "fragment_lengths.png", "summary.csv"],
            )

            run_analysis(path, output, "AluI", detailed=True)
            self.assertEqual(
                sorted(item.name for item in output.iterdir()),
                ["digest_map.png", "fragment_lengths.png", "fragments.csv", "sites.csv", "summary.csv"],
            )
            with open(output / "sites.csv", encoding="utf-8-sig", newline="") as handle:
                self.assertEqual(csv.DictReader(handle).fieldnames, SITE_COLUMNS)
            with open(output / "fragments.csv", encoding="utf-8-sig", newline="") as handle:
                self.assertEqual(csv.DictReader(handle).fieldnames, FRAGMENT_COLUMNS)

    def test_scan_only_does_not_generate_details(self):
        path = Path(__file__).with_name("dna_sequences.fasta")
        with tempfile.TemporaryDirectory() as directory, redirect_stdout(io.StringIO()):
            output = Path(directory)
            for filename in ["summary.csv", "sites.csv", "fragments.csv", "digest_map.png", "fragment_lengths.png"]:
                (output / filename).write_text("stale", encoding="utf-8")
            rows = run_scan(path, output)
            self.assertEqual(len(rows), 30)
            self.assertEqual(sorted(p.name for p in output.iterdir()), ["enzyme_scan.csv"])

    def test_all_invalid_removes_only_own_stale_figures(self):
        with tempfile.TemporaryDirectory() as directory, redirect_stdout(io.StringIO()):
            output = Path(directory) / "out"
            fasta = Path(directory) / "bad.fasta"
            fasta.write_text(">bad\nN\n>empty\n", encoding="utf-8")
            output.mkdir()
            for name in ["digest_map.png", "fragment_lengths.png", "keep.png"]:
                (output / name).write_bytes(b"previous image")
            run_analysis(fasta, output, "PstI")
            self.assertFalse((output / "digest_map.png").exists())
            self.assertFalse((output / "fragment_lengths.png").exists())
            self.assertTrue((output / "keep.png").exists())

    def test_cli_list_without_input(self):
        script = Path(__file__).with_name("analyze_restriction.py")
        result = subprocess.run([sys.executable, str(script), "--list-enzymes", "--input", "missing.fasta"],
                                capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("PstI\tCTGCAG\tCTGCA|G", result.stdout)

    def test_cli_selected_and_scan_modes(self):
        script = Path(__file__).with_name("analyze_restriction.py")
        path = Path(__file__).with_name("dna_sequences.fasta")
        with tempfile.TemporaryDirectory() as directory:
            modes = [
                ("default", []),
                ("selected", ["--enzyme", "PstI"]),
                ("detailed", ["--enzyme", "PstI", "--detailed"]),
                ("scan", ["--scan-all"]),
            ]
            for label, options in modes:
                out = Path(directory) / label
                result = subprocess.run([sys.executable, str(script), "--input", str(path),
                                         "--output", str(out)] + options, capture_output=True, text=True)
                self.assertEqual(result.returncode, 0, result.stderr)
                names = sorted(item.name for item in out.iterdir())
                if label in ("default", "selected"):
                    self.assertEqual(names, ["digest_map.png", "fragment_lengths.png", "summary.csv"])
                    with open(out / "summary.csv", encoding="utf-8-sig", newline="") as handle:
                        self.assertEqual(next(csv.DictReader(handle))["enzyme"], "EcoRI" if label == "default" else "PstI")
                elif label == "detailed":
                    self.assertEqual(names, ["digest_map.png", "fragment_lengths.png", "fragments.csv", "sites.csv", "summary.csv"])
                else:
                    self.assertEqual(names, ["enzyme_scan.csv"])

    def test_cli_invalid_and_conflicting_options(self):
        script = Path(__file__).with_name("analyze_restriction.py")
        with tempfile.TemporaryDirectory() as directory:
            output = Path(directory) / "out"
            for options in [
                ["--enzyme", "EcoR1"],
                ["--scan-all", "--enzyme", "EcoRI"],
                ["--scan-all", "--detailed"],
                ["--list-enzymes", "--detailed"],
            ]:
                result = subprocess.run([sys.executable, str(script), "--output", str(output)] + options,
                                        capture_output=True, text=True)
                self.assertNotEqual(result.returncode, 0)
                self.assertFalse(output.exists())


if __name__ == "__main__":
    unittest.main(verbosity=2)
