"""Independently audit Figure 2 unit costs without changing model parameters."""
from dataclasses import replace
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from economic_dna import Scenario, simulate_scenario


def audit():
    scenario = Scenario()
    data = pd.read_csv(ROOT / 'data/Sequencing_Cost_Data_Table_May2022.csv')
    dates = pd.to_datetime(data['Date'])
    years = dates.dt.year + (dates.dt.dayofyear - 1) / 365.25
    observations = data['Cost per Mb'].to_numpy(float)
    # Independent least-squares design matrix, using all raw CSV observations.
    slope, intercept = np.linalg.lstsq(
        np.column_stack((years.to_numpy() - 2011.5, np.ones(len(years)))),
        np.log(observations), rcond=None,
    )[0]
    dna_anchor = 4 * np.exp(intercept + slope * (2026 - 2011.5))
    np.testing.assert_allclose(dna_anchor, scenario.dna_sequencing_cost_per_mb, rtol=1e-12)
    np.testing.assert_allclose(-np.expm1(slope) * 100, scenario.sequencing_decline_percent, rtol=1e-12)
    # Raw adopted tariffs, independently converted from provider GiB to decimal MB.
    mb_per_gib = 2**30 / 1e6
    volume_price = 0.0025 / mb_per_gib
    request_price = (0.025 / 1000) / 1000  # per request / MB in one retrieved object
    storage_per_stored_mb = 12 * 0.00099 / mb_per_gib
    storage_per_retrieved_mb = storage_per_stored_mb / 0.01
    read_anchor = volume_price + request_price
    combined_anchor = read_anchor + storage_per_retrieved_mb
    cloud_slope = np.log(0.9)

    def dna(year):
        return float(4 * np.exp(intercept + slope * (year - 2011.5)))

    def cloud(year, anchor):
        return float(anchor * 0.9**(year - 2026))

    roots = {}
    for label, anchor in [('retrieval_only', read_anchor), ('retrieval_plus_allocated_storage', combined_anchor)]:
        # Brent root of logarithmic costs; agrees with analytic equality.
        root = brentq(lambda year: np.log(dna(year)) - np.log(cloud(year, anchor)), 2000, 2100, xtol=1e-11)
        analytic = 2026 + np.log(dna_anchor / anchor) / (-slope + cloud_slope)
        np.testing.assert_allclose(root, analytic, atol=1e-10, rtol=0)
        np.testing.assert_allclose(dna(root), cloud(root, anchor), rtol=1e-11)
        roots[label] = root
    rows = []
    for year in sorted([2026., 2030., 2040., 2050., *roots.values()]):
        row = {'year': year, 'dna_sequencing_usd_per_logical_mb': dna(year),
               'amazon_retrieval_usd_per_logical_mb': cloud(year, read_anchor),
               'amazon_retrieval_plus_storage_usd_per_retrieved_mb': cloud(year, combined_anchor)}
        if year in (2026, 2030, 2040, 2050):
            streams = simulate_scenario(replace(scenario, start_year=int(year), horizon_years=1)).yearly.set_index('technology')
            retrieved_mb = 1e6 * .01
            np.testing.assert_allclose(streams.loc['DNA', 'read_cost_usd'] / retrieved_mb, dna(year), rtol=1e-12)
            np.testing.assert_allclose(streams.loc['Amazon Deep Archive', 'read_cost_usd'] / retrieved_mb, cloud(year, read_anchor), rtol=1e-12)
            np.testing.assert_allclose((streams.loc['Amazon Deep Archive', 'read_cost_usd'] + streams.loc['Amazon Deep Archive', 'maintenance_cost_usd']) / retrieved_mb, cloud(year, combined_anchor), rtol=1e-12)
        rows.append(row)
    recent = years >= 2015
    recent_slope, recent_intercept = np.linalg.lstsq(
        np.column_stack((years[recent].to_numpy() - 2011.5, np.ones(recent.sum()))),
        np.log(observations[recent]), rcond=None,
    )[0]
    return {
        'units': 'nominal USD per decimal logical MB; c allocates annual storage over annual retrieved MB',
        'workload': {'archive_mb': 1e6, 'object_mb': 1000, 'retrieval_fraction_per_year': .01, 'retrieved_mb_per_year': 10000, 'requests_per_year': 10},
        'sequencing': {'n_observations': len(data), 'lambda_per_year': -slope, 'amplitude_usd_per_million_bases_at_2011_5': np.exp(intercept), 'anchor_2026': dna_anchor, 'annual_reduction_percent': -np.expm1(slope) * 100},
        'amazon_2026_per_mb': {'retrieval_volume': volume_price, 'restore_requests': request_price, 'storage_per_stored_mb_year': storage_per_stored_mb, 'allocated_storage': storage_per_retrieved_mb, 'retrieval_only': read_anchor, 'retrieval_plus_allocated_storage': combined_anchor},
        'crossing_years': roots, 'selected_year_comparison': rows,
        'slope_sensitivity_same_2026_anchor': {
            'zero_sequencing_decline': 'No future retrieval-only parity: DNA already costs more and Amazon continues declining',
            '2015_onward_log_fit_decline_percent': -np.expm1(recent_slope) * 100,
            'retrieval_only_crossing_with_recent_slope': 2026 + np.log(dna_anchor / read_anchor) / (-recent_slope + cloud_slope),
        },
        'last_observation': {'date': str(dates.iloc[-1].date()), 'usd_per_logical_mb': 4 * observations[-1], 'full_fit_same_date_usd_per_logical_mb': dna(float(years.iloc[-1]))},
        'implementation_matches_independent_calculation': True,
        'interpretation': 'Figure 2b compares sequencing with retrieval only. Figure 2c adds the annual archive storage bill to Amazon, allocated over 1% retrieval. Its pre-2026 intersection is a backward extension of anchored scenarios, not an observed historical crossing.',
        'scope': 'DNA-storage-specific selection, amplification, access/sample preparation, coverage redundancy and decoding are not separately costed. NHGRI production costs may already include general laboratory consumables, labor and equipment. Amazon egress, temporary restored-copy storage, additional GET charges and metadata overhead are not added to the adopted simplified bulk-retrieval model.',
    }


if __name__ == '__main__':
    result = audit()
    target = ROOT / 'paper/validation/figure2-cost-audit.json'
    target.write_text(json.dumps(result, indent=2) + '\n', encoding='utf-8')
    print(json.dumps(result, indent=2))
