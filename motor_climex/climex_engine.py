"""
CLIMEX-equivalent bioclimatic niche engine.

Reimplements, from first principles, the published CLIMEX equations
(Sutherst & Maywald 1985; Sutherst et al. 1995; Kriticos et al. 2015,
"CLIMEX Version 4: Exploring the effects of climate on plants, animals
and diseases", CSIRO) -- growth indices, stress indices and the
Ecoclimatic Index (EI).  It is an independent, open re-implementation
of the published algorithm, not a copy of CSIRO/Hearne Scientific's
proprietary CLIMEX software (which is Windows-only, closed-source and
licensed).  Equation numbers/labels below refer to sections of the
CLIMEX v4 User Guide (Ch. 5, "CLIMEX Model Theory").

Units and conventions
----------------------
- All climate inputs are WEEKLY series of length 52 (i.e. already
  resampled/interpolated from daily or monthly data -- see
  climate_prep.py for helpers).
- Temperatures in degrees C, rainfall in mm/week, radiation in MJ/m2/day
  (optional), soil moisture is dimensionless (fraction of capacity),
  daylength in hours.
- Species parameters follow CLIMEX's own mnemonics (DV0-DV3, SM0-SM3,
  RV0-RV3, stress thresholds/rates, etc.) so that published parameter
  sets and templates can be reused directly.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Optional

import numpy as np

N_WEEKS = 52

# --------------------------------------------------------------------------
# Species parameter set (mirrors the CLIMEX "species file")
# --------------------------------------------------------------------------


@dataclass
class ClimexParams:
    # --- Temperature Index (5.3.2) ---
    DV0: float = 10.0   # lower temperature threshold
    DV1: float = 20.0   # lower optimum temperature
    DV2: float = 30.0   # upper optimum temperature
    DV3: float = 35.0   # upper temperature threshold
    PDD: float = 0.0    # degree-days/generation needed (0 = no constraint)

    # --- Moisture Index (5.3.3) ---
    SM0: float = 0.1    # lower soil moisture threshold
    SM1: float = 0.3    # lower optimum soil moisture
    SM2: float = 0.8    # upper optimum soil moisture
    SM3: float = 1.5    # upper soil moisture threshold
    Smax: float = 100.0     # soil water holding capacity (mm)
    evap_coef: float = 0.8  # evapotranspiration coefficient

    # --- Radiation Index (5.3.4), optional ---
    use_radiation: bool = False
    RV0: float = 5.0
    RV1: float = 10.0
    RV2: float = 25.0
    RV3: float = 35.0

    # --- Light Index (5.3.7), optional ---
    use_light: bool = False
    LT0: float = 12.0   # daylength (h) above which growth is maximal
    LT1: float = 8.0    # daylength (h) below which growth is zero

    # --- Substrate Index (5.3.5), optional: left at 1 (non-limiting) ---

    # --- Diapause (5.3.6 / 5.6.2), optional ---
    use_diapause: bool = False
    DPD0: float = 0.0    # induction daylength (0 disables)
    DPT0: float = 10.0   # induction temperature
    DPT1: float = 15.0   # termination temperature
    DPD: float = 0.0     # min development days in diapause (0 disables)
    DPSW: int = 0        # 0 = winter diapause, 1 = summer diapause

    # --- Cold Stress (5.4.1): up to three sub-models, each active when its rate > 0.
    # "auto" (default) sums every active sub-model, as CLIMEX .cxp files may enable
    # several at once; an explicit mode restricts to that single sub-model.
    cold_stress_mode: str = "auto"  # "auto" | "temperature" | "degree_day" | "average_temperature"
    DVCS: Optional[float] = None  # base temp for cold-stress degree-days (None -> DV0)
    DTCS: float = 20.0   # cold stress degree-day threshold
    DHCS: float = 0.0    # cold stress degree-day accumulation rate
    TTCS: float = 0.0    # cold stress temperature threshold (deg C)
    THCS: float = 0.0    # cold stress temperature accumulation rate
    TTCSA: float = 0.0   # cold stress AVERAGE-temperature threshold
    THCSA: float = 0.0   # cold stress average-temperature accumulation rate

    # --- Heat Stress (5.4.2) ---
    heat_stress_mode: str = "auto"  # "auto" | "temperature" | "degree_day"
    DVHS: Optional[float] = None  # base temp for heat-stress degree-days (None -> DV3)
    DTHS: float = 0.0
    DHHS: float = 0.0
    TTHS: float = 0.0
    THHS: float = 0.0

    # --- Dry Stress (5.4.3) ---
    SMDS: float = 0.0
    HDS: float = 0.0

    # --- Wet Stress (5.4.4) ---
    SMWS: float = 2.0
    HWS: float = 0.0

    # --- Interaction stresses (5.5), all optional (rate 0 disables) ---
    DTCD: float = 0.0
    MTCD: float = 0.0
    PCD: float = 0.0

    TTHD: float = 0.0
    MTHD: float = 0.0
    PHD: float = 0.0

    DTCW: float = 0.0
    MTCW: float = 0.0
    PCW: float = 0.0

    TTHW: float = 0.0
    MTHW: float = 0.0
    PHW: float = 0.0


@dataclass
class WeeklyClimate:
    """52-length weekly climate series for one location/year."""

    tmin: np.ndarray
    tmax: np.ndarray
    rainfall: np.ndarray            # mm/week
    tavg: Optional[np.ndarray] = None
    radiation: Optional[np.ndarray] = None   # MJ/m2/day, optional
    daylength: Optional[np.ndarray] = None   # hours, optional

    def __post_init__(self):
        self.tmin = np.asarray(self.tmin, dtype=float)
        self.tmax = np.asarray(self.tmax, dtype=float)
        self.rainfall = np.asarray(self.rainfall, dtype=float)
        for name in ("tmin", "tmax", "rainfall"):
            arr = getattr(self, name)
            if arr.shape[0] != N_WEEKS:
                raise ValueError(f"{name} must have {N_WEEKS} weekly values, got {arr.shape[0]}")
        if self.tavg is None:
            self.tavg = (self.tmin + self.tmax) / 2.0
        else:
            self.tavg = np.asarray(self.tavg, dtype=float)


# --------------------------------------------------------------------------
# Degree-day helper (single-sine method; the standard closed-form
# equivalent of the Baskerville & Emin 1969 procedure CLIMEX cites)
# --------------------------------------------------------------------------


def dd_above_threshold(tmin: np.ndarray, tmax: np.ndarray, threshold: float) -> np.ndarray:
    """Degree-days per DAY above `threshold`, single-sine method (Allen 1976),
    vectorised over an array of weekly-representative Tmin/Tmax."""
    tmin = np.asarray(tmin, dtype=float)
    tmax = np.asarray(tmax, dtype=float)
    tavg = (tmin + tmax) / 2.0
    amp = (tmax - tmin) / 2.0
    dd = np.zeros_like(tavg)

    # Case 1: whole day above threshold
    above_all = tmin >= threshold
    dd[above_all] = tavg[above_all] - threshold

    # Case 2: whole day below threshold -> 0 (already initialised)

    # Case 3: threshold crosses within the day
    mixed = (~above_all) & (tmax > threshold)
    if np.any(mixed):
        ratio = np.clip((2 * threshold - tmax[mixed] - tmin[mixed]) / (tmax[mixed] - tmin[mixed]), -1.0, 1.0)
        theta = np.arcsin(ratio)
        dd_mixed = ((tavg[mixed] - threshold) * (math.pi / 2 - theta) +
                    (tmax[mixed] - tmin[mixed]) * np.cos(theta) / 2) / math.pi
        dd[mixed] = np.clip(dd_mixed, 0.0, None)
    return dd


def weekly_dd_between(tmin: np.ndarray, tmax: np.ndarray, lower: float, upper: float) -> np.ndarray:
    """Weekly (x7) degree-days confined between `lower` and `upper`."""
    dd_lower = dd_above_threshold(tmin, tmax, lower)
    dd_upper = dd_above_threshold(tmin, tmax, upper)
    return 7.0 * np.clip(dd_lower - dd_upper, 0.0, None)


def weekly_dd_above(tmin: np.ndarray, tmax: np.ndarray, threshold: float) -> np.ndarray:
    return 7.0 * dd_above_threshold(tmin, tmax, threshold)


# --------------------------------------------------------------------------
# Ramp response function shared by TI/MI/RI/SVI (trapezoidal 0-1-1-0)
# --------------------------------------------------------------------------


def trapezoid_index(x: np.ndarray, p0: float, p1: float, p2: float, p3: float) -> np.ndarray:
    x = np.asarray(x, dtype=float)
    idx = np.zeros_like(x)
    idx = np.where((x >= p1) & (x <= p2), 1.0, idx)
    rising = (x > p0) & (x < p1)
    idx = np.where(rising, (x - p0) / (p1 - p0), idx)
    falling = (x > p2) & (x < p3)
    idx = np.where(falling, 1.0 - (x - p2) / (p3 - p2), idx)
    idx = np.where((x <= p0) | (x >= p3), 0.0, idx)
    return np.clip(idx, 0.0, 1.0)


# --------------------------------------------------------------------------
# Growth-related indices (5.3)
# --------------------------------------------------------------------------


def temperature_index(clim: WeeklyClimate, p: ClimexParams) -> np.ndarray:
    """TIw = Iq * Ih  (5.3.2)."""
    Q = weekly_dd_between(clim.tmin, clim.tmax, p.DV0, p.DV3)
    A = 7.0 * (p.DV1 - p.DV0)  # accumulated DD above DV0 at constant temp DV1, for the week
    Iq = np.where(Q <= A, np.divide(Q, A, out=np.zeros_like(Q), where=A > 0), 1.0)
    Iq = np.clip(Iq, 0.0, 1.0)

    tmax = clim.tmax
    Ih = np.ones_like(tmax)
    Ih = np.where(tmax >= p.DV3, 0.0, Ih)
    between = (tmax >= p.DV2) & (tmax < p.DV3)
    Ih = np.where(between, 1.0 - (tmax - p.DV2) / (p.DV3 - p.DV2), Ih)
    return Iq * Ih


def soil_moisture_balance(clim: WeeklyClimate, p: ClimexParams) -> np.ndarray:
    """Weekly soil-moisture index SM (0-1, >1 = runoff), simple bucket
    model (Fitzpatrick 1963 / Sands & Hughes 1976 lineage).  PET is
    approximated with a Hargreaves-type formula driven by Tavg and the
    diurnal temperature range, scaled by `evap_coef` -- the CLIMEX guide
    does not publish the exact Tetens-based coefficients, so this is a
    documented, physically-reasonable stand-in."""
    n = N_WEEKS
    sm = np.zeros(n)
    S = 0.0
    tr = np.clip(clim.tmax - clim.tmin, 0.1, None)
    # Hargreaves reference ET (mm/day) -> weekly totals
    et0_daily = 0.0023 * (clim.tavg + 17.8) * np.sqrt(tr) * 15.0  # ~15 MJ/m2/day extraterrestrial proxy
    et0_daily = np.clip(et0_daily, 0.0, None)
    E_week = et0_daily * 7.0 * p.evap_coef
    for i in range(n):
        S_prev = S
        S = S_prev + clim.rainfall[i] - E_week[i]
        S = max(S, 0.0)
        sm[i] = S / p.Smax
        S = min(S, p.Smax)  # excess above capacity runs off, not carried to next week
    return sm


def moisture_index(sm: np.ndarray, p: ClimexParams) -> np.ndarray:
    return trapezoid_index(sm, p.SM0, p.SM1, p.SM2, p.SM3)


def radiation_index(clim: WeeklyClimate, p: ClimexParams) -> np.ndarray:
    if not p.use_radiation or clim.radiation is None:
        return np.ones(N_WEEKS)
    return trapezoid_index(clim.radiation, p.RV0, p.RV1, p.RV2, p.RV3)


def light_index(clim: WeeklyClimate, p: ClimexParams) -> np.ndarray:
    if not p.use_light or clim.daylength is None:
        return np.ones(N_WEEKS)
    D = clim.daylength
    li = np.ones(N_WEEKS)
    li = np.where(D <= p.LT1, 0.0, li)
    mid = (D > p.LT1) & (D < p.LT0)
    li = np.where(mid, 1.0 - (D - p.LT0) / (p.LT1 - p.LT0), li)
    li = np.where(D >= p.LT0, 1.0, li)
    return np.clip(li, 0.0, 1.0)


def diapause_index(clim: WeeklyClimate, p: ClimexParams) -> tuple[np.ndarray, bool]:
    """Returns (DIw over 52 weeks, obligate_diapause_satisfied)."""
    if not p.use_diapause or p.DPD0 <= 0 or clim.daylength is None:
        return np.ones(N_WEEKS), True

    D = clim.daylength
    tmin, tmax = clim.tmin, clim.tmax
    in_diapause = False
    dev_days = 0.0
    di = np.ones(N_WEEKS)
    daylength_increasing = np.gradient(D) > 0

    for i in range(N_WEEKS):
        if p.DPSW == 0:  # winter diapause
            induce = (D[i] < p.DPD0) and (tmin[i] < p.DPT0) and (not daylength_increasing[i])
            terminate_cond = (tmin[i] > p.DPT1) and daylength_increasing[i]
            dev_step_ok = tmin[i] < p.DPT0
        else:  # summer diapause
            induce = (D[i] > p.DPD0) and (tmax[i] > p.DPT0) and daylength_increasing[i]
            terminate_cond = (tmax[i] < p.DPT1) and (not daylength_increasing[i])
            dev_step_ok = tmax[i] > p.DPT0

        if not in_diapause and induce:
            in_diapause = True
            dev_days = 0.0
        if in_diapause:
            di[i] = 0.0
            if dev_step_ok:
                dev_days += 7.0
            if terminate_cond and (p.DPD <= 0 or dev_days >= p.DPD):
                in_diapause = False

    obligate_ok = True
    if p.DPD > 0:
        obligate_ok = dev_days >= p.DPD or not np.any(di == 0.0)
    return di, obligate_ok


def growth_index(clim: WeeklyClimate, p: ClimexParams, sm: Optional[np.ndarray] = None):
    """Returns dict with TI, MI, RI, LI, DI, GIw, GIa, SM, PDD_generations."""
    if sm is None:
        sm = soil_moisture_balance(clim, p)
    TI = temperature_index(clim, p)
    MI = moisture_index(sm, p)
    RI = radiation_index(clim, p)
    LI = light_index(clim, p)
    DI, obligate_ok = diapause_index(clim, p)

    TGIw = TI * MI * RI * LI * DI
    GIw = TGIw  # BIw = 1 for single-species runs
    GIa = 100.0 * np.sum(GIw) / N_WEEKS

    dd_dv0 = weekly_dd_above(clim.tmin, clim.tmax, p.DV0)
    annual_dd = float(np.sum(dd_dv0))
    generations = annual_dd / p.PDD if p.PDD > 0 else None
    pdd_ok = (p.PDD <= 0) or (generations is not None and generations >= 1.0)

    return {
        "TI": TI, "MI": MI, "RI": RI, "LI": LI, "DI": DI, "SM": sm,
        "GIw": GIw, "GIa": GIa,
        "annual_degree_days_DV0": annual_dd,
        "generations_per_year": generations,
        "pdd_satisfied": pdd_ok,
        "diapause_satisfied": obligate_ok,
    }


# --------------------------------------------------------------------------
# Stress indices (5.4) -- shared exponential accumulation rule:
# "each week's stress is multiplied by the number of weeks since the
# stress first exceeded zero" (User Guide, sec. 5.4, p.41)
# --------------------------------------------------------------------------


def _accumulate_stress(weekly_base: np.ndarray) -> tuple[np.ndarray, float]:
    n = len(weekly_base)
    weighted = np.zeros(n)
    counter = 0
    for i in range(n):
        if weekly_base[i] > 0:
            counter += 1
            weighted[i] = weekly_base[i] * counter
        else:
            counter = 0
            weighted[i] = 0.0
    # User Guide sec. 5.4 (p.42): "an accumulated stress of 1.0 or greater
    # becomes an annual stress index value of 100" -> SI = 100 * sum(Vi),
    # not averaged over the 52 weeks.
    annual = 100.0 * np.sum(weighted)
    return weighted, min(annual, 100.0)


def _combine_submodels(bases: list[np.ndarray]) -> tuple[np.ndarray, float]:
    if not bases:
        return np.zeros(N_WEEKS), 0.0
    weekly_total = np.zeros(N_WEEKS)
    annual_total = 0.0
    for base in bases:
        weekly, annual = _accumulate_stress(base)
        weekly_total += weekly
        annual_total += annual
    return weekly_total, min(annual_total, 100.0)


def cold_stress(clim: WeeklyClimate, p: ClimexParams) -> tuple[np.ndarray, float]:
    mode = p.cold_stress_mode
    bases = []
    if mode in ("auto", "temperature") and p.THCS > 0:
        bases.append(np.where(clim.tmin < p.TTCS, (p.TTCS - clim.tmin) * p.THCS, 0.0))
    if mode in ("auto", "degree_day") and p.DHCS > 0:
        base_temp = p.DV0 if p.DVCS is None else p.DVCS
        DD = weekly_dd_above(clim.tmin, clim.tmax, base_temp)
        bases.append(np.where(DD < p.DTCS, (p.DTCS - DD) * p.DHCS, 0.0))
    if mode in ("auto", "average_temperature") and p.THCSA > 0:
        bases.append(np.where(clim.tavg < p.TTCSA, (p.TTCSA - clim.tavg) * p.THCSA, 0.0))
    return _combine_submodels(bases)


def heat_stress(clim: WeeklyClimate, p: ClimexParams) -> tuple[np.ndarray, float]:
    mode = p.heat_stress_mode
    bases = []
    if mode in ("auto", "temperature") and p.THHS > 0:
        bases.append(np.where(clim.tmax > p.TTHS, (clim.tmax - p.TTHS) * p.THHS, 0.0))
    if mode in ("auto", "degree_day") and p.DHHS > 0:
        base_temp = p.DV3 if p.DVHS is None else p.DVHS
        DD = weekly_dd_above(clim.tmin, clim.tmax, base_temp)
        bases.append(np.where(DD > p.DTHS, (DD - p.DTHS) * p.DHHS, 0.0))
    return _combine_submodels(bases)


def dry_stress(sm: np.ndarray, p: ClimexParams) -> tuple[np.ndarray, float]:
    base = np.where(sm < p.SMDS, (p.SMDS - sm) * p.HDS, 0.0)
    return _accumulate_stress(base)


def wet_stress(sm: np.ndarray, p: ClimexParams) -> tuple[np.ndarray, float]:
    base = np.where(sm > p.SMWS, (sm - p.SMWS) * p.HWS, 0.0)
    return _accumulate_stress(base)


def _interaction_stress(cond: np.ndarray, rate: float) -> tuple[np.ndarray, float]:
    base = np.where(cond, rate, 0.0)
    return _accumulate_stress(base)


def cold_dry_stress(clim, sm, p) -> tuple[np.ndarray, float]:
    if p.PCD <= 0:
        return np.zeros(N_WEEKS), 0.0
    DD = weekly_dd_above(clim.tmin, clim.tmax, 0.0)  # DV0 handled via param DTCD directly on DD above DV0
    DD0 = weekly_dd_above(clim.tmin, clim.tmax, 0.0)
    cond = (DD0 < p.DTCD) & (sm < p.MTCD)
    return _interaction_stress(cond, p.PCD)


def hot_dry_stress(clim, sm, p) -> tuple[np.ndarray, float]:
    if p.PHD <= 0:
        return np.zeros(N_WEEKS), 0.0
    cond = (clim.tmax > p.TTHD) & (sm < p.MTHD)
    return _interaction_stress(cond, p.PHD)


def cold_wet_stress(clim, sm, p) -> tuple[np.ndarray, float]:
    if p.PCW <= 0:
        return np.zeros(N_WEEKS), 0.0
    DD0 = weekly_dd_above(clim.tmin, clim.tmax, 0.0)
    cond = (DD0 < p.DTCW) & (sm > p.MTCW)
    return _interaction_stress(cond, p.PCW)


def hot_wet_stress(clim, sm, p) -> tuple[np.ndarray, float]:
    if p.PHW <= 0:
        return np.zeros(N_WEEKS), 0.0
    cond = (clim.tmax > p.TTHW) & (sm > p.MTHW)
    return _interaction_stress(cond, p.PHW)


# --------------------------------------------------------------------------
# Ecoclimatic Index (5.7)
# --------------------------------------------------------------------------


def run_climex(clim: WeeklyClimate, p: ClimexParams) -> dict:
    growth = growth_index(clim, p)
    sm = growth["SM"]

    _, CS = cold_stress(clim, p)
    _, HS = heat_stress(clim, p)
    _, DS = dry_stress(sm, p)
    _, WS = wet_stress(sm, p)

    _, CDX = cold_dry_stress(clim, sm, p)
    _, HDX = hot_dry_stress(clim, sm, p)
    _, CWX = cold_wet_stress(clim, sm, p)
    _, HWX = hot_wet_stress(clim, sm, p)

    SI = (1 - CS / 100) * (1 - DS / 100) * (1 - HS / 100) * (1 - WS / 100)
    SX = (1 - CDX / 100) * (1 - CWX / 100) * (1 - HDX / 100) * (1 - HWX / 100)

    GIa = growth["GIa"]
    EI = GIa * SI * SX

    if not growth["pdd_satisfied"] or not growth["diapause_satisfied"]:
        EI = 0.0

    return {
        **growth,
        "CS": CS, "HS": HS, "DS": DS, "WS": WS,
        "CDX": CDX, "HDX": HDX, "CWX": CWX, "HWX": HWX,
        "SI": SI, "SX": SX,
        "EI": round(EI, 2),
    }
