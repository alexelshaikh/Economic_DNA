"""Independent regression, unit-conversion and data-integrity checks."""
import hashlib
import json
import math
from pathlib import Path
import unittest

import numpy as np
from scipy.optimize import minimize_scalar
from scipy.stats import linregress

from economic_dna import Scenario
from economic_dna.assumptions import load_assumptions
from economic_dna.historical import load_observed_sequencing_costs, load_observed_synthesis_costs
from paper.fitting import fit_sequencing, fit_synthesis
from paper.fit_historical_costs import parameter_updates, calculate

ROOT = Path(__file__).resolve().parents[1]


class HistoricalFitTests(unittest.TestCase):
    def test_nhgri_dataset_is_the_verified_78_observation_release(self):
        data = load_observed_sequencing_costs()
        self.assertEqual(len(data), 78)
        self.assertFalse(data.isna().any().any())
        self.assertTrue(data.year.is_unique)
        self.assertTrue((data.sequencing_cost_usd_per_mb > 0).all())
        self.assertEqual(hashlib.sha256((ROOT/'data/Sequencing_Cost_Data_Table_May2022.csv').read_bytes()).hexdigest(),
                         '69a998b33ca098fd5309f138e58aada4a00edf5759bdb1b641a9a072458fa73a')

    def test_sequencing_matches_two_independent_ols_solutions(self):
        data = load_observed_sequencing_costs()
        x, z = data.year.to_numpy()-2011.5, np.log(data.sequencing_cost_usd_per_mb.to_numpy())
        fit = fit_sequencing()
        slope, intercept = np.linalg.lstsq(np.column_stack((x, np.ones(len(x)))), z, rcond=None)[0]
        self.assertAlmostEqual(fit['lambda_per_year'], -slope, places=13)
        self.assertAlmostEqual(fit['lambda_per_year'], -linregress(x,z).slope, places=13)
        residual = z - (intercept+slope*x)
        self.assertAlmostEqual(float(residual.sum()), 0, places=10)
        self.assertAlmostEqual(float(np.dot(x,residual)), 0, places=10)
        self.assertAlmostEqual(fit['lambda_per_year'], .766731963346881, places=12)

    def test_units_reference_year_and_log_base_do_not_change_decay(self):
        data = load_observed_sequencing_costs()
        x, y = data.year.to_numpy(), data.sequencing_cost_usd_per_mb.to_numpy()
        expected = fit_sequencing()['lambda_per_year']
        for unit_multiplier, reference in [(4,2026),(1e-6,2000),(1,2011.5)]:
            self.assertAlmostEqual(-linregress(x-reference,np.log(y*unit_multiplier)).slope,expected,places=13)
        self.assertAlmostEqual(-linregress(x,np.log10(y)).slope*np.log(10),expected,places=13)

    def test_synthesis_excludes_invalid_point_and_matches_independent_minimum(self):
        data = load_observed_synthesis_costs()
        self.assertEqual(len(data),12)
        self.assertEqual(data.year.max(),2017)
        self.assertFalse((data.year==2023).any())
        t,y=data.year.to_numpy()-1995,data.cost_usd_per_base.to_numpy()
        def profile_sse(k):
            e=np.exp(-k*t)
            a=np.dot(e,y)/np.dot(e,e)
            return float(np.sum((y-a*e)**2))
        optimum=minimize_scalar(profile_sse,bounds=(.01,1),method='bounded',options={'xatol':1e-14})
        fit=fit_synthesis()
        self.assertAlmostEqual(fit['lambda_per_year'],optimum.x,delta=2e-9)
        self.assertAlmostEqual(fit['r_squared_original'],.984952615299616,places=12)

    def test_all_stored_parameters_and_diagnostics_are_reproducible(self):
        result=calculate()
        dna=load_assumptions()['dna']
        for key,value in parameter_updates(result).items():
            self.assertTrue(math.isclose(dna[key],value,rel_tol=1e-10,abs_tol=1e-14),key)
        saved=json.loads((ROOT/'paper/validation/historical-fits.json').read_text())
        for process in ('synthesis','sequencing'):
            for key,value in result[process].items():
                if isinstance(value,float):
                    self.assertTrue(math.isclose(saved[process][key],value,rel_tol=1e-10,abs_tol=1e-14),(process,key))
                else:
                    self.assertEqual(saved[process][key],value)

    def test_annual_decline_and_anchors_match_fitted_curves(self):
        s=Scenario()
        for name,fit in [('synthesis',fit_synthesis()),('sequencing',fit_sequencing())]:
            rate=getattr(s,f'{name}_decline_percent')/100
            anchor=getattr(s,f'dna_{name}_cost_per_mb')
            self.assertAlmostEqual(rate,1-math.exp(-fit['lambda_per_year']),places=14)
            for year in (1995,2017,2026,2050):
                direct=fit['logical_mb_multiplier']*fit['amplitude']*math.exp(-fit['lambda_per_year']*(year-fit['reference_year']))
                self.assertTrue(math.isclose(anchor*(1-rate)**(year-2026),direct,rel_tol=1e-12))
