"""Scientific-data integrity and analysis checks; no long numerical reruns."""
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "benchmarks"))
import validate_paper as paper


class ManuscriptDataTests(unittest.TestCase):
    def test_recorded_inputs_and_observables(self):
        result = paper.validate_all()
        self.assertEqual(result["comparison_points"], 48)
        self.assertEqual(result["alpha_points"], 13)
        self.assertEqual(result["unchanged_inputs"], 4)

    def test_duplicate_solve_is_rejected(self):
        rows = paper.tsv(paper.DATA / "free_energy_comparison.tsv")
        with self.assertRaisesRegex(ValueError, "Duplicate"):
            paper.validate_comparison(rows + rows[:1])

    def test_misnormalised_free_energy_is_rejected(self):
        row = paper.tsv(paper.DATA / "free_energy_comparison.tsv")[0].copy()
        row["abs_error"] = "0.01"
        with self.assertRaisesRegex(ValueError, "absolute error"):
            paper.error_consistency(row)

    def test_wrong_thread_count_is_rejected(self):
        row = paper.tsv(paper.DATA / "free_energy_comparison.tsv")[0].copy()
        row["julia_threads"] = "1"
        with self.assertRaisesRegex(ValueError, "eight Julia"):
            paper.error_consistency(row)

    def test_cft_geometry_mismatch_is_rejected(self):
        rows = paper.tsv(paper.DATA / "ising_fig2_chi24.tsv")
        rows[0] = {**rows[0], "central_charge": "0.1"}
        with self.assertRaisesRegex(ValueError, "strip normalization"):
            paper.validate_spectrum(rows)


if __name__ == "__main__":
    unittest.main()
