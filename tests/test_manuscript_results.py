"""Independent checks of rounded quantitative claims in the supplied final PDF."""
from dataclasses import replace
import unittest

from scipy.optimize import brentq
from economic_dna import Scenario, simulate_scenario


class ManuscriptResultsTests(unittest.TestCase):
    def test_page_six_baseline_totals(self):
        totals = simulate_scenario(Scenario()).totals.set_index("technology").total_cost_usd
        for technology, expected, tolerance in (
            ("DNA", 15.6e9, 0.05e9), ("Amazon Deep Archive", 111, 0.5),
            ("Azure Blob Archive", 225, 0.5), ("Tape On-premise", 8.41, 0.005),
        ):
            with self.subTest(technology=technology):
                self.assertAlmostEqual(totals[technology], expected, delta=tolerance)

    def test_page_nine_synthesis_decline_threshold(self):
        baseline = Scenario(start_year=2050, technologies=("DNA", "Amazon Deep Archive"))

        def difference(rate):
            totals = simulate_scenario(replace(baseline, synthesis_decline_percent=rate)).totals
            costs = totals.set_index("technology").total_cost_usd
            return costs["DNA"] - costs["Amazon Deep Archive"]

        threshold = brentq(difference, 50, 70)
        self.assertAlmostEqual(threshold, 58.82, delta=0.005)

    def test_no_website_dependency_in_calculation_package(self):
        import ast
        from pathlib import Path
        root = Path(__file__).resolve().parents[1]
        for path in (root / "economic_dna").glob("*.py"):
            tree = ast.parse(path.read_text(encoding="utf-8"))
            for node in ast.walk(tree):
                if isinstance(node, ast.Import):
                    self.assertNotIn("streamlit", [alias.name for alias in node.names])
                elif isinstance(node, ast.ImportFrom):
                    self.assertFalse((node.module or "").startswith("streamlit"))

    def test_native_configuration_matches_website_template(self):
        from pathlib import Path
        root = Path(__file__).resolve().parents[1]
        self.assertEqual((root / ".streamlit/config.toml").read_bytes(),
                         (root / "website/config.toml").read_bytes())
