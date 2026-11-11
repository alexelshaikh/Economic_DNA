from economic_dna.assumptions import load_assumptions

_ASSUMPTIONS = load_assumptions()
_DNA_FIT = _ASSUMPTIONS["dna"]
SYNTHESIS_COEFFICIENT = _DNA_FIT["synthesis_historical_decay_coefficient"]
SEQUENCING_COEFFICIENT = _DNA_FIT["sequencing_historical_decay_coefficient"]

from numbers import Real

from sympy import Symbol, exp
from models import model3
import numpy as np


def _validate_common(n, k, obj_size_mb, d, device_durability=None):
    numeric_values = {
        "n": n,
        "k": k,
        "obj_size_mb": obj_size_mb,
        "d": d,
    }
    for name, value in numeric_values.items():
        if isinstance(value, Real) and value < 0:
            raise ValueError(f"{name} must not be negative")
    if isinstance(obj_size_mb, Real) and obj_size_mb == 0:
        raise ValueError("obj_size_mb must be greater than zero")
    if device_durability is not None and device_durability <= 0:
        raise ValueError("device durability must be greater than zero")


def _validate_decline(name, value):
    if not 0 <= value < 1:
        raise ValueError(f"{name} must be at least 0 and below 1")

def _synthesis_cost(year,
                           drop_rate: float = SYNTHESIS_COEFFICIENT,
                           anchor_year: float = 2000):
    """Return synthesis USD/MB using a continuous exponential coefficient."""
    _validate_decline("drop_rate", drop_rate)
    # 1) reproducible historical baseline:
    orig_rate              = SYNTHESIS_COEFFICIENT     # fixed, from the corrected 12-observation fit
    baseline_year          = 2000
    baseline_cost_per_base = _DNA_FIT["synthesis_baseline_usd_per_base"]

    # 2) roll that baseline to your chosen anchor, using the ORIGINAL rate
    cost_per_base_at_anchor = (
        baseline_cost_per_base
        * np.exp(-orig_rate * (anchor_year - baseline_year))
    )

    # 3) from that anchor, apply whichever drop_rate you like:
    years_since_anchor = year - anchor_year
    cost = (
        cost_per_base_at_anchor
        * exp(-drop_rate * years_since_anchor)
        * 1_000_000
        * 4
    )
    return cost
def _sequencing_cost(year, drop_rate=SEQUENCING_COEFFICIENT, anchor_year=2000):
    """Return modeled sequencing USD/MB using a continuous coefficient."""
    _validate_decline("drop_rate", drop_rate)
    # 1) original “baseline” point:
    baseline_year        = 2011.5
    baseline_cost_per_mb_coefficient = _DNA_FIT["sequencing_baseline_usd_per_mb_coefficient"]
    multiplier            = 4         # your original ×4 factor

    # 2) roll that baseline back or forward to your anchor using the *original* rate
    orig_rate = SEQUENCING_COEFFICIENT
    cost_at_anchor = (
        baseline_cost_per_mb_coefficient
        * np.exp(-orig_rate * (anchor_year - baseline_year))
        * multiplier
    )
    # 3) from the anchor, decay/grow to the target year with the chosen drop_rate
    return cost_at_anchor * exp(-drop_rate * (year - anchor_year))

def dna(n=1000, k=10, obj_size_mb=100, start_year=2025, d=100, device_durability=1000, synthesis_anchor_year=2025, synthesis_drop_rate=SYNTHESIS_COEFFICIENT, sequencing_anchor_year=2025, sequencing_drop_rate=SEQUENCING_COEFFICIENT):
    _validate_common(n, k, obj_size_mb, d, device_durability)
    _t = Symbol('t', integer=True)
    dna_model = model3.CostModel("DNA")
    dna_model.cost_write = _synthesis_cost(_t, anchor_year=synthesis_anchor_year, drop_rate=synthesis_drop_rate)
    dna_model.cost_read = _sequencing_cost(_t, anchor_year=sequencing_anchor_year, drop_rate=sequencing_drop_rate)
    dna_model.cost_maint = 0
    dna_model.max_repls = d // device_durability
    dna_model.device_durability = device_durability
    dna_model.n = n
    dna_model.k = k
    dna_model.obj_size = obj_size_mb
    dna_model.start_year = start_year
    dna_model.d = d
    return dna_model

def azure(n=1000, k=10, obj_size_mb=100, start_year=2025, d=100, drop_rate=0.1):
    _validate_common(n, k, obj_size_mb, d)
    _validate_decline("drop_rate", drop_rate)
    t = Symbol('t', integer=True)

    # ----------------------------------------------------------------------
    # Base unit prices (US East, PAYG, 2026 model anchor; historical reference tariffs)
    # https://azure.microsoft.com/en-us/pricing/details/storage/blobs/#pricing
    # Flat Namespace, Region East US 2
    write_per_op       = _ASSUMPTIONS["azure"]["write_usd_per_request"]        # USD per write request
    read_per_op        = _ASSUMPTIONS["azure"]["read_usd_per_request"]        # USD per read request
    retrieval_per_mb   = _ASSUMPTIONS["azure"]["retrieval_usd_per_mb"]          # USD per MB retrieved
    storage_per_mb_mon = _ASSUMPTIONS["azure"]["storage_usd_per_mb_month"]          # USD per MB‑month stored
    # ----------------------------------------------------------------------

    azure_model = model3.CostModel(f"azure_blob_archive_{drop_rate}")
    # one write request (independent of size)
    azure_model.cost_write = (write_per_op * (1 - drop_rate)**(t - 2026)) / obj_size_mb

    # one read request + obj_size_mb MB of data
    azure_model.cost_read = ((
        read_per_op +
        retrieval_per_mb * obj_size_mb
    ) * (1 - drop_rate)**(t - 2026)) / obj_size_mb

    # storing obj_size_mb for 12 months
    azure_model.cost_maint = ((
        storage_per_mb_mon * obj_size_mb * 12
    ) * (1 - drop_rate)**(t - 2026)) / obj_size_mb

    azure_model.n = n
    azure_model.k = k
    azure_model.obj_size = obj_size_mb
    azure_model.start_year = start_year
    azure_model.d = d
    azure_model.max_repls = 0
    azure_model.device_durability = d

    return azure_model


def amazon(n=1000, k=10, obj_size_mb=100, start_year=2025, d=100, drop_rate=0.1):
    _validate_common(n, k, obj_size_mb, d)
    _validate_decline("drop_rate", drop_rate)
    t = Symbol('t', integer=True)

    # ----------------------------------------------------------------------
    # Base unit prices (US East, PAYG, 2026 model anchor; historical reference tariffs)
    # https://aws.amazon.com/s3/pricing/?nc=sn&loc=4
    # US East (N. Virginia)
    put_per_req = _ASSUMPTIONS["amazon"]["put_usd_per_request"]  # direct PUT to Deep Archive
    bulk_request_per_req = _ASSUMPTIONS["amazon"]["bulk_restore_usd_per_request"]  # restore-job invocation
    bulk_data_per_mb = _ASSUMPTIONS["amazon"]["bulk_retrieval_usd_per_mb"]  # data retrieval
    storage_per_mb_mon = _ASSUMPTIONS["amazon"]["storage_usd_per_mb_month"]  # storage

    amazon_model = model3.CostModel(f"amazon_deep_archive_{drop_rate}")

    # one direct write request
    amazon_model.cost_write = (put_per_req * (1 - drop_rate) ** (t - 2026)) / obj_size_mb

    # one restore-job request + obj_size_mb MB of data
    amazon_model.cost_read = (
            (bulk_request_per_req / obj_size_mb + bulk_data_per_mb)
            * (1 - drop_rate) ** (t - 2026)
    )

    # storing obj_size_mb for 12 months
    amazon_model.cost_maint = ((
                                      storage_per_mb_mon * 12
                              ) * (1 - drop_rate) ** (t - 2026))
    amazon_model.n = n
    amazon_model.k = k
    amazon_model.obj_size = obj_size_mb
    amazon_model.start_year = start_year
    amazon_model.d = d
    amazon_model.max_repls = 0
    amazon_model.device_durability = d

    return amazon_model


def tape_on_premise(improv_rate_per_year=0.1, write_cost_per_mb=0.00000639, read_cost_per_mb=0, maint_cost_per_mb_per_year=0.00000671, device_durability_years=30, d=100, n=1000, k=10, obj_size_mb=100, start_year=2025, model_name=None):
    _validate_common(n, k, obj_size_mb, d, device_durability_years)
    _validate_decline("improv_rate_per_year", improv_rate_per_year)
    _t = Symbol('t', integer=True)

    tape_on_premise = model3.CostModel(f"Tape_on_premise_{improv_rate_per_year}") if model_name is None else model3.CostModel(model_name)

    tape_on_premise.cost_write = write_cost_per_mb * (1 - improv_rate_per_year) ** (_t - 2025)
    tape_on_premise.cost_read = read_cost_per_mb * (1 - improv_rate_per_year) ** (_t - 2025) if read_cost_per_mb > 0 else 0
    tape_on_premise.cost_maint = maint_cost_per_mb_per_year * (1 - improv_rate_per_year) ** (_t - 2025)

    tape_on_premise.n = n
    tape_on_premise.k = k
    tape_on_premise.obj_size = obj_size_mb
    tape_on_premise.start_year = start_year
    tape_on_premise.d = d
    tape_on_premise.device_durability = device_durability_years
    tape_on_premise.max_repls = d // device_durability_years

    return tape_on_premise



def tape_on_premise_updated(
    # --- Base‐Year (2025) Costs ---
    media_cost_per_tb: float           = 6.39,   # $/TB
    hardware_cost_per_tb: float        = 6.86,   # $/TB
    energy_cost_per_tb_per_year: float = 0.05,   # $/TB/yr

    # --- Cost‐Decline Rates ---
    media_decline_per_year: float      = 0.20,   # 20%/yr
    hardware_decline_per_year: float   = 0.00,   # 0%/yr
    energy_decline_per_year: float     = 0.15,   # 15%/yr

    # --- Workloads & Timing ---
    n: int                             = 1000,
    k: int                             = 10,
    obj_size_mb: float                 = 100,
    d: int                             = 100,
    start_year: int                    = 2025,
    device_durability_years: int       = 30,
    model_name: str | None             = None
):
    _validate_common(n, k, obj_size_mb, d, device_durability_years)
    for name, value in (
        ("media_decline_per_year", media_decline_per_year),
        ("hardware_decline_per_year", hardware_decline_per_year),
        ("energy_decline_per_year", energy_decline_per_year),
    ):
        _validate_decline(name, value)
    t = Symbol('t', integer=True)

    # --- Convert to per‐MB and per‐MB/yr ---
    media_per_mb     = media_cost_per_tb / 1e6
    energy_per_mb_yr = energy_cost_per_tb_per_year / 1e6
    # amortize hardware over its lifetime:
    hardware_per_tb_per_year  = hardware_cost_per_tb / device_durability_years
    hardware_per_mb_yr        = hardware_per_tb_per_year / 1e6

    # --- Build model ---
    tape = model3.CostModel(model_name or f"Tape_on_premise_{media_decline_per_year}")

    # --- Cost curves ---
    tape.cost_write = media_per_mb * (1 - media_decline_per_year)**(t - 2025)
    tape.cost_maint = energy_per_mb_yr   * (1 - energy_decline_per_year)**(t - 2025) + hardware_per_mb_yr * (1 - hardware_decline_per_year)**(t - 2025)
    tape.cost_read = 0


    # --- Workload params ---
    tape.n               = n
    tape.k               = k
    tape.obj_size        = obj_size_mb
    tape.start_year      = start_year
    tape.d               = d
    tape.device_durability = device_durability_years
    tape.max_repls       = d // device_durability_years

    return tape

