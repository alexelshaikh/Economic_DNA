"""Reproducible historical fits. SciPy is needed only for research, not the app.

Synthesis: unweighted nonlinear least squares in nominal USD/base.
Sequencing: unweighted OLS of natural-log nominal USD/million sequenced bases.
The exponent coefficient lambda is per year; annual reduction is 1-exp(-lambda).
No smearing correction is applied: the sequencing curve is a fitted geometric
trend, not an estimator of arithmetic mean costs under a lognormal error model.
"""
from __future__ import annotations

import numpy as np
from scipy.optimize import curve_fit

from economic_dna.historical import (
    load_observed_sequencing_costs, load_observed_synthesis_costs,
)


def diagnostics(observed, predicted) -> dict[str, float]:
    observed, predicted = np.asarray(observed), np.asarray(predicted)
    residual = observed - predicted
    log_residual = np.log(observed) - np.log(predicted)
    return {
        "r_squared_original": float(1 - np.sum(residual**2) / np.sum((observed-observed.mean())**2)),
        "rmse_original": float(np.sqrt(np.mean(residual**2))),
        "r_squared_log": float(1 - np.sum(log_residual**2) / np.sum((np.log(observed)-np.log(observed).mean())**2)),
        "rmse_log": float(np.sqrt(np.mean(log_residual**2))),
    }


def _result(years, costs, reference_year, amplitude, coefficient, multiplier, method, unit):
    predicted = amplitude * np.exp(-coefficient * (years - reference_year))
    return {
        "method": method, "observation_unit": unit, "n_observations": len(costs),
        "first_year": float(years.min()), "last_year": float(years.max()),
        "reference_year": reference_year, "amplitude": float(amplitude),
        "lambda_per_year": float(coefficient),
        "annual_reduction_fraction": float(-np.expm1(-coefficient)),
        "logical_mb_multiplier": multiplier,
        "cost_2026_usd_per_logical_mb": float(multiplier*amplitude*np.exp(-coefficient*(2026-reference_year))),
        **diagnostics(costs, predicted),
        "rmse_usd_per_logical_mb": float(np.sqrt(np.mean((costs-predicted)**2))*multiplier),
    }


def fit_synthesis() -> dict:
    data = load_observed_synthesis_costs()
    years, costs = data.year.to_numpy(float), data.cost_usd_per_base.to_numpy(float)
    t = years - 1995

    def exponential(t, amplitude, coefficient):
        return amplitude*np.exp(-coefficient*t)

    def jacobian(t, amplitude, coefficient):
        e = np.exp(-coefficient*t)
        return np.column_stack((e, -amplitude*t*e))

    (a, coefficient), _ = curve_fit(
        exponential, t, costs, p0=(0.75, 0.17), jac=jacobian,
        bounds=(0, np.inf), method="trf", ftol=1e-13, xtol=1e-13,
        gtol=1e-13, max_nfev=10000,
    )
    return _result(years, costs, 2000, a*np.exp(-coefficient*5), coefficient,
                   4e6, "unweighted nonlinear least squares on original costs",
                   "nominal USD/base")


def fit_sequencing() -> dict:
    data = load_observed_sequencing_costs()
    years = data.year.to_numpy(float)
    costs = data.sequencing_cost_usd_per_mb.to_numpy(float)
    if not (np.isfinite(years).all() and np.isfinite(costs).all() and (costs > 0).all()):
        raise ValueError("Sequencing regression requires finite years and positive costs")
    # Centered closed-form OLS avoids conditioning from absolute calendar years.
    x, z = years-2011.5, np.log(costs)
    slope = np.dot(x-x.mean(), z-z.mean()) / np.dot(x-x.mean(), x-x.mean())
    intercept = z.mean()-slope*x.mean()
    return _result(years, costs, 2011.5, np.exp(intercept), -slope,
                   4.0, "unweighted OLS of natural-log costs; fractional calendar years",
                   "nominal USD/million sequenced bases")
