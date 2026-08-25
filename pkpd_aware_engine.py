#!/usr/bin/env python3
"""
PK/PD dosing, AWaRe classification, and PCT-duration enrichment features
for amr-guardian-pro.

Implements three high-impact items from specifications:

1. PK/PD dose optimization engine
   - Cockcroft-Gault creatinine clearance
   - Vancomycin AUC24/MIC estimation (Rybak 2020 consensus target 400-600)
     with population elimination from Matzke: kel = 0.00083*CrCl + 0.0044 /h
   - Beta-lactam %fT>MIC (time-dependent killing) with continuous-infusion
     rate solving Css = infusion_rate/CL at a 4xMIC steady-state target

2. WHO AWaRe classification integration (2023 list subset) with Access/
   Watch/Reserve share benchmarks (Access >= 60% of total use).

3. Procalcitonin-guided duration protocol per the PRORATA trial algorithm.

Author: Dr. Abu Suraih Sakhri
License: MIT
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Dict, List, Optional, Sequence, Tuple


def cockcroft_gault_crcl(age_years: int, weight_kg: float, scr_mg_dl: float,
                         female: bool = False) -> float:
    if scr_mg_dl <= 0:
        raise ValueError("serum creatinine must be positive")
    crcl = ((140 - age_years) * weight_kg) / (72.0 * scr_mg_dl)
    if female:
        crcl *= 0.85
    return round(crcl, 2)


def _matzke_kel(crcl_ml_min: float) -> float:
    return 0.00083 * max(crcl_ml_min, 5.0) + 0.0044


@dataclass
class VancoAUCResult:
    kel_per_hr: float
    vd_liters: float
    clearance_l_hr: float
    auc24_mg_h_l: float
    auc24_mic_ratio: float
    within_target: bool
    recommended_daily_dose_mg: int


def vancomycin_auc24(dose_mg: float, interval_h: float, weight_kg: float,
                     scr_mg_dl: float, age_years: int, female: bool,
                     mic_mg_l: float = 1.0,
                     trough_mg_l: Optional[float] = None,
                     peak_mg_l: Optional[float] = None,
                     peak_trough_dt_h: Optional[float] = None) -> VancoAUCResult:
    """AUC24 = daily dose / CL; CL = kel x Vd (Vd 0.7 L/kg population value).

    When a paired peak/trough is supplied, kel is derived from the measured
    first-order decline instead of the Matzke population estimate.
    """
    if trough_mg_l and peak_mg_l and peak_trough_dt_h:
        if peak_mg_l <= trough_mg_l or peak_trough_dt_h <= 0:
            raise ValueError("peak must exceed trough with positive elapsed time")
        kel = math.log(peak_mg_l / trough_mg_l) / peak_trough_dt_h
    else:
        crcl = cockcroft_gault_crcl(age_years, weight_kg, scr_mg_dl, female)
        kel = _matzke_kel(crcl)

    vd = 0.7 * weight_kg
    cl = kel * vd
    daily_dose = dose_mg * 24.0 / interval_h
    auc24 = daily_dose / cl
    ratio = auc24 / mic_mg_l

    within_target = 400.0 <= ratio <= 600.0
    scale_to_midpoint = 500.0 / ratio if ratio > 0 else 1.0
    adjusted_daily = daily_dose * scale_to_midpoint
    recommended_interval = interval_h
    step = 250.0
    recommended_daily = int(round(adjusted_daily / step) * step)

    return VancoAUCResult(
        kel_per_hr=round(kel, 5),
        vd_liters=round(vd, 1),
        clearance_l_hr=round(cl, 3),
        auc24_mg_h_l=round(auc24, 1),
        auc24_mic_ratio=round(ratio, 1),
        within_target=within_target,
        recommended_daily_dose_mg=recommended_daily,
    )


def beta_lactam_ft_mic(cmax_mg_l: float, mic_mg_l: float, kel_per_hr: float,
                       interval_h: float, infusion_h: float) -> Dict[str, float]:
    """Intermittent-infusion %fT>MIC for concentration-independent killers.

    Time above MIC solves cmax*exp(-k*t) = MIC; capped at the dosing interval.
    Target: >= 50% fT>MIC for cephalosporins, >= 40% carbapenems,
    >= 60-70% piperacillin-tazobactam.
    """
    if cmax_mg_l <= mic_mg_l:
        pct_above = 0.0
    else:
        t_above = math.log(cmax_mg_l / mic_mg_l) / kel_per_hr
        pct_above = min(t_above, interval_h) / interval_h * 100.0
    return {
        "pct_fT_above_MIC": round(pct_above, 1),
        "meets_50pct_target": bool(pct_above >= 50.0),
    }


def continuous_infusion_rate(target_xmic: float, mic_mg_l: float,
                             clearance_l_hr: float) -> Dict[str, float]:
    """Steady-state rate so Css = rate/CL equals the target multiple of MIC."""
    css_target = target_xmic * mic_mg_l
    rate_mg_hr = css_target * clearance_l_hr
    return {
        "css_target_mg_l": round(css_target, 1),
        "infusion_rate_mg_hr": round(rate_mg_hr, 1),
        "loading_dose_mg_over_0_5h": round(rate_mg_hr * 0.5, 0),
    }


AWARE_2023: Dict[str, str] = {
    "amoxicillin": "Access", "cephalexin": "Access", "cefazolin": "Access",
    "nitrofurantoin": "Access", "doxycycline": "Access",
    "trimethoprim-sulfamethoxazole": "Access", "metronidazole": "Access",
    "clindamycin": "Access",
    "amoxicillin-clavulanate": "Watch", "azithromycin": "Watch",
    "ceftriaxone": "Watch", "cefuroxime": "Watch", "ciprofloxacin": "Watch",
    "levofloxacin": "Watch", "moxifloxacin": "Watch", "vancomycin": "Watch",
    "piperacillin-tazobactam": "Watch", "cefepime": "Watch",
    "ceftazidime": "Watch", "meropenem": "Watch",
    "imipenem-cilastatin": "Watch", "linezolid": "Watch",
    "colistin": "Reserve", "polymyxin-b": "Reserve",
    "ceftazidime-avibactam": "Reserve", "cefiderocol": "Reserve",
    "eravacycline": "Reserve", "plazomicin": "Reserve",
}


def aware_metrics(drug_orders: List[str]) -> Dict[str, object]:
    """Classify orders and score against WHO Access/Watch share benchmarks."""
    counts = {"Access": 0, "Watch": 0, "Reserve": 0, "unclassified": 0}
    unclassified_names: List[str] = []
    for order in drug_orders:
        key = order.strip().lower()
        category = AWARE_2023.get(key)
        if category is None:
            counts["unclassified"] += 1
            unclassified_names.append(order)
        else:
            counts[category] += 1

    total = len(drug_orders)
    access_share = counts["Access"] / total * 100.0 if total else 0.0
    watch_share = counts["Watch"] / total * 100.0 if total else 0.0

    alerts: List[str] = []
    if total and access_share < 60.0:
        alerts.append(f"Access share {access_share:.0f}% below WHO >= 60% benchmark")
    if watch_share > 40.0:
        alerts.append(f"Watch share {watch_share:.0f}% exceeds WHO <= 40% benchmark")
    if counts["Reserve"]:
        alerts.append("Reserve-group orders require documented justification")

    return {
        "counts": counts,
        "shares_pct": {"Access": round(access_share, 1), "Watch": round(watch_share, 1)},
        "alerts": alerts,
        "unclassified_orders": unclassified_names,
    }


@dataclass
class PCTRecommendation:
    day: int
    pct_ng_ml: float
    recommendation: str


def prorata_pct_protocol(series: Sequence[Tuple[int, float]]) -> List[PCTRecommendation]:
    """PRORATA-style rules over serial procalcitonin values.

    Day 3: discontinue if PCT fell >= 80% from its peak AND is < 0.5 ng/mL.
    Day 5-7: discontinue if PCT < 0.5 ng/mL.
    A rise after an initial >= 30% fall flags possible treatment failure.
    """
    if not series:
        raise ValueError("empty PCT series")
    ordered = sorted(series, key=lambda p: p[0])
    peak_value = max(v for _, v in ordered)
    recommendations: List[PCTRecommendation] = []
    had_decline = False

    for idx, (day, value) in enumerate(ordered):
        drop_from_peak = (peak_value - value) / peak_value if peak_value > 0 else 0.0
        rec = "continue therapy"
        if day == 3 and drop_from_peak >= 0.80 and value < 0.5:
            rec = "recommend discontinuation (>=80% fall and <0.5 ng/mL)"
        elif 5 <= day <= 7 and value < 0.5:
            rec = "recommend discontinuation (<0.5 ng/mL days 5-7)"
        elif idx > 0 and had_decline and value > ordered[idx - 1][1]:
            rec = "flag treatment failure risk: PCT rising after initial decline"

        if idx > 0 and (ordered[idx - 1][1] - value) / max(ordered[idx - 1][1], 1e-9) >= 0.30:
            had_decline = True

        recommendations.append(PCTRecommendation(day=day, pct_ng_ml=value, recommendation=rec))
    return recommendations


def _demo() -> None:
    auc = vancomycin_auc24(
        dose_mg=1500, interval_h=12, weight_kg=78, scr_mg_dl=1.1,
        age_years=58, female=False, mic_mg_l=1.0,
    )
    print({"auc24": auc.auc24_mg_h_l, "ratio": auc.auc24_mic_ratio,
           "within_target": auc.within_target,
           "recommended_daily_mg": auc.recommended_daily_dose_mg})

    pip_tazo = beta_lactam_ft_mic(cmax_mg_l=45.0, mic_mg_l=16.0,
                                 kel_per_hr=0.28, interval_h=6.0, infusion_h=0.5)
    print(pip_tazo)
    print(continuous_infusion_rate(target_xmic=4.0, mic_mg_l=16.0,
                                   clearance_l_hr=6.5))

    print(aware_metrics(["ceftriaxone", "vancomycin", "colistin", "amoxicillin",
                         "meropenem", "levofloxacin", "nitrofurantoin",
                         "unknown-drug-x"]))

    series = [(1, 8.0), (2, 4.5), (3, 1.2), (5, 0.35)]
    for rec in prorata_pct_protocol(series):
        print({"day": rec.day, "pct": rec.pct_ng_ml, "rec": rec.recommendation})


if __name__ == "__main__":
    _demo()
