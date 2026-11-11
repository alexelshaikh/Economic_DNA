import unittest
import numpy as np

from paper.verify_figure2_costs import audit


class Figure2CostAuditTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.report = audit()

    def test_independent_raw_tariffs_and_streams_match(self):
        self.assertTrue(self.report['implementation_matches_independent_calculation'])
        tariffs = self.report['amazon_2026_per_mb']
        self.assertAlmostEqual(tariffs['allocated_storage'] / tariffs['storage_per_stored_mb_year'], 100)
        self.assertAlmostEqual(tariffs['restore_requests'], .025/1000/1000)
        np.testing.assert_allclose(tariffs['retrieval_volume'] * (2**30 / 1e6), .0025, rtol=1e-14)

    def test_retrieval_only_and_allocated_storage_are_distinct(self):
        row = next(row for row in self.report['selected_year_comparison'] if row['year'] == 2026)
        self.assertGreater(row['dna_sequencing_usd_per_logical_mb'], row['amazon_retrieval_usd_per_logical_mb'])
        self.assertLess(row['dna_sequencing_usd_per_logical_mb'], row['amazon_retrieval_plus_storage_usd_per_retrieved_mb'])
        self.assertAlmostEqual(self.report['crossing_years']['retrieval_only'], 2031.7525906176807, places=8)
        self.assertAlmostEqual(self.report['crossing_years']['retrieval_plus_allocated_storage'], 2022.4458987096516, places=8)

    def test_recent_slope_does_not_imply_near_term_parity(self):
        comparison = self.report['slope_sensitivity_same_2026_anchor']
        self.assertGreater(comparison['retrieval_only_crossing_with_recent_slope'], 2059)
        self.assertLess(comparison['2015_onward_log_fit_decline_percent'], 20)


if __name__ == '__main__':
    unittest.main()
