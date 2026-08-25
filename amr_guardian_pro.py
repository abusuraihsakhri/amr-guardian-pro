#!/usr/bin/env python3
"""
AMR-Guardian Pro: Advanced Antimicrobial Stewardship & PK/PD Dosing Intelligence System.

Core Domain Implementations:
1. PK/PD Dosing & Target Attainment Engine:
   - Vancomycin AUC24/MIC Bayesian & Sawchuk-Zaske / Matzke kinetics (target 400-600 mg*h/L).
   - Beta-lactam %fT>MIC (extended/continuous infusion rate solver for time-dependent bactericidal targets).
   - Aminoglycoside Cmax/MIC extended-interval dosing (target Cmax/MIC >= 8-10).
2. WHO AWaRe Classification (Access, Watch, Reserve) & Stewardship Compliance Scoring (Access >= 60%).
3. Antibiogram Cumulative Susceptibility Analytics & 90% Empiric Safety Profiling.
4. Serial Procalcitonin (PCT) Kinetics & PRORATA Biomarker-Guided Duration Protocol.
5. Cockcroft-Gault CrCl with Devine Ideal Body Weight (IBW) & Adjusted Body Weight (AdjBW).

Author: Dr. Abu Suraih Sakhri
License: MIT
"""

from __future__ import annotations

import enum
import json
import math
from dataclasses import asdict, dataclass, field
from datetime import datetime, timezone
from typing import Any, Dict, List, Optional, Sequence, Set, Tuple


# =====================================================================
# 1. ENUMS & CONSTANTS
# =====================================================================

class AWaReCategory(str, enum.Enum):
    ACCESS = "Access"
    WATCH = "Watch"
    RESERVE = "Reserve"
    UNCLASSIFIED = "Unclassified"


class PKPDParadigm(str, enum.Enum):
    AUC_MIC = "AUC24/MIC"
    TIME_DEPENDENT = "%fT>MIC"
    CONCENTRATION_DEPENDENT = "Cmax/MIC"


class RenalFunctionCategory(str, enum.Enum):
    NORMAL = "Normal (CrCl >= 90 mL/min)"
    MILD = "Mild Impairment (CrCl 60-89 mL/min)"
    MODERATE = "Moderate Impairment (CrCl 30-59 mL/min)"
    SEVERE = "Severe Impairment (CrCl 15-29 mL/min)"
    ESRD = "End-Stage / Dialysis (CrCl < 15 mL/min)"


# WHO AWaRe 2023 Comprehensive Reference Registry
AWARE_REGISTRY: Dict[str, AWaReCategory] = {
    # Access Group
    "amoxicillin": AWaReCategory.ACCESS,
    "ampicillin": AWaReCategory.ACCESS,
    "amoxicillin-clavulanate": AWaReCategory.ACCESS,
    "ampicillin-sulbactam": AWaReCategory.ACCESS,
    "cefazolin": AWaReCategory.ACCESS,
    "cephalexin": AWaReCategory.ACCESS,
    "cefadroxil": AWaReCategory.ACCESS,
    "cloxacillin": AWaReCategory.ACCESS,
    "oxacillin": AWaReCategory.ACCESS,
    "gentamicin": AWaReCategory.ACCESS,
    "tobramycin": AWaReCategory.ACCESS,
    "amikacin": AWaReCategory.ACCESS,
    "doxycycline": AWaReCategory.ACCESS,
    "nitrofurantoin": AWaReCategory.ACCESS,
    "trimethoprim-sulfamethoxazole": AWaReCategory.ACCESS,
    "metronidazole": AWaReCategory.ACCESS,
    "clindamycin": AWaReCategory.ACCESS,
    "chloramphenicol": AWaReCategory.ACCESS,
    
    # Watch Group
    "ceftriaxone": AWaReCategory.WATCH,
    "cefotaxime": AWaReCategory.WATCH,
    "ceftazidime": AWaReCategory.WATCH,
    "cefepime": AWaReCategory.WATCH,
    "cefuroxime": AWaReCategory.WATCH,
    "ciprofloxacin": AWaReCategory.WATCH,
    "levofloxacin": AWaReCategory.WATCH,
    "moxifloxacin": AWaReCategory.WATCH,
    "ofloxacin": AWaReCategory.WATCH,
    "piperacillin-tazobactam": AWaReCategory.WATCH,
    "ticarcillin-clavulanate": AWaReCategory.WATCH,
    "meropenem": AWaReCategory.WATCH,
    "ertapenem": AWaReCategory.WATCH,
    "imipenem-cilastatin": AWaReCategory.WATCH,
    "doripenem": AWaReCategory.WATCH,
    "vancomycin": AWaReCategory.WATCH,
    "teicoplanin": AWaReCategory.WATCH,
    "linezolid": AWaReCategory.WATCH,
    "daptomycin": AWaReCategory.WATCH,
    "azithromycin": AWaReCategory.WATCH,
    "clarithromycin": AWaReCategory.WATCH,

    # Reserve Group
    "colistin": AWaReCategory.RESERVE,
    "polymyxin-b": AWaReCategory.RESERVE,
    "ceftazidime-avibactam": AWaReCategory.RESERVE,
    "ceftolozane-tazobactam": AWaReCategory.RESERVE,
    "meropenem-vaborbactam": AWaReCategory.RESERVE,
    "imipenem-relebactam": AWaReCategory.RESERVE,
    "cefiderocol": AWaReCategory.RESERVE,
    "eravacycline": AWaReCategory.RESERVE,
    "plazomicin": AWaReCategory.RESERVE,
    "tedizolid": AWaReCategory.RESERVE,
    "dalbavancin": AWaReCategory.RESERVE,
    "oritavancin": AWaReCategory.RESERVE,
    "tigecycline": AWaReCategory.RESERVE,
}


# =====================================================================
# 2. DATA MODELS
# =====================================================================

@dataclass
class PatientPK:
    patient_id: str
    age_years: int
    gender: str
    weight_kg: float
    height_cm: float
    serum_creatinine_mg_dl: float
    is_dialysis: bool = False

    @property
    def is_female(self) -> bool:
        return self.gender.strip().upper().startswith("F")

    def to_dict(self) -> Dict[str, Any]:
        return asdict(self)


@dataclass
class VancoAUCPlan:
    dose_mg: float
    interval_hours: float
    kel_per_hr: float
    vd_liters: float
    clearance_l_hr: float
    auc24_mg_h_l: float
    auc24_mic_ratio: float
    target_achieved: bool
    recommended_daily_dose_mg: float
    recommended_regimen: str
    trough_estimate_mg_l: float
    aki_risk_warning: bool

    def to_dict(self) -> Dict[str, Any]:
        return asdict(self)


@dataclass
class BetaLactamPlan:
    drug: str
    dose_mg: float
    interval_hours: float
    infusion_duration_hours: float
    cmax_free_mg_l: float
    pct_ft_above_mic: float
    target_threshold_pct: float
    target_achieved: bool
    continuous_infusion_rate_mg_hr: float
    loading_dose_mg: float

    def to_dict(self) -> Dict[str, Any]:
        return asdict(self)


@dataclass
class AminoglycosidePlan:
    drug: str
    dose_mg: float
    dose_mg_per_kg: float
    interval_hours: float
    cmax_peak_mg_l: float
    cmax_mic_ratio: float
    target_achieved: bool
    trough_estimated_mg_l: float
    trough_safe: bool

    def to_dict(self) -> Dict[str, Any]:
        return asdict(self)


@dataclass
class PCTRecommendation:
    day: int
    pct_ng_ml: float
    drop_from_peak_pct: float
    recommendation: str
    action_flag: str

    def to_dict(self) -> Dict[str, Any]:
        return asdict(self)


@dataclass
class AWaReAuditResult:
    total_orders: int
    counts: Dict[str, int]
    shares_pct: Dict[str, float]
    compliant_with_who_target: bool
    advisories: List[str]
    reserve_orders: List[str]

    def to_dict(self) -> Dict[str, Any]:
        return asdict(self)


# =====================================================================
# 3. RENAL FUNCTION CALCULATOR (COCKCROFT-GAULT)
# =====================================================================

def calculate_ideal_body_weight(gender: str, height_cm: float) -> float:
    """Calculates Devine Ideal Body Weight (IBW) in kg."""
    height_in = height_cm / 2.54
    inches_over_5ft = max(0.0, height_in - 60.0)
    if gender.strip().upper().startswith("F"):
        return round(45.5 + 2.3 * inches_over_5ft, 2)
    return round(50.0 + 2.3 * inches_over_5ft, 2)


def calculate_dosing_weight(actual_weight_kg: float, ibw_kg: float) -> Tuple[float, bool]:
    """Calculates Adjusted Body Weight if actual weight > 1.2 * IBW."""
    if actual_weight_kg > 1.2 * ibw_kg:
        adj = ibw_kg + 0.4 * (actual_weight_kg - ibw_kg)
        return round(adj, 2), True
    return round(actual_weight_kg, 2), False


def calculate_cockcroft_gault_crcl(patient: PatientPK) -> Dict[str, Any]:
    """
    Calculates Cockcroft-Gault Creatinine Clearance with Devine IBW adjustment.
    CrCl = [(140 - Age) * Weight / (72 * SCr)] * (0.85 if Female)
    """
    if patient.age_years <= 0 or patient.serum_creatinine_mg_dl <= 0 or patient.weight_kg <= 0:
        raise ValueError("Age, serum creatinine, and weight must be positive.")

    ibw = calculate_ideal_body_weight(patient.gender, patient.height_cm)
    dosing_wt, is_adjusted = calculate_dosing_weight(patient.weight_kg, ibw)

    raw_crcl = ((140.0 - float(patient.age_years)) * dosing_wt) / (72.0 * float(patient.serum_creatinine_mg_dl))
    if patient.is_female:
        crcl = raw_crcl * 0.85
    else:
        crcl = raw_crcl

    crcl_val = max(1.0, round(crcl, 1))

    if crcl_val >= 90.0:
        stage = RenalFunctionCategory.NORMAL
    elif crcl_val >= 60.0:
        stage = RenalFunctionCategory.MILD
    elif crcl_val >= 30.0:
        stage = RenalFunctionCategory.MODERATE
    elif crcl_val >= 15.0:
        stage = RenalFunctionCategory.SEVERE
    else:
        stage = RenalFunctionCategory.ESRD

    return {
        "crcl_ml_min": crcl_val,
        "ibw_kg": ibw,
        "dosing_weight_kg": dosing_wt,
        "used_adjusted_weight": is_adjusted,
        "stage": stage.value
    }


# =====================================================================
# 4. PK/PD DOSE OPTIMIZATION ENGINE
# =====================================================================

def calculate_matzke_kel(crcl_ml_min: float) -> float:
    """Matzke population elimination rate constant: kel = 0.00083 * CrCl + 0.0044 (1/hr)."""
    return 0.00083 * max(crcl_ml_min, 5.0) + 0.0044


def optimize_vancomycin_auc(
    patient: PatientPK,
    dose_mg: float = 1250.0,
    interval_hours: float = 12.0,
    mic_mg_l: float = 1.0,
    measured_peak_mg_l: Optional[float] = None,
    measured_trough_mg_l: Optional[float] = None,
    peak_trough_dt_hours: Optional[float] = None
) -> VancoAUCPlan:
    """
    Computes Vancomycin AUC24/MIC and recommends dose to attain 400-600 mg*h/L.
    Supports either population Matzke model or patient-specific paired peak/trough measurements.
    """
    if measured_peak_mg_l and measured_trough_mg_l and peak_trough_dt_hours:
        if measured_peak_mg_l <= measured_trough_mg_l or peak_trough_dt_hours <= 0:
            raise ValueError("Measured peak must be higher than trough with positive elapsed time.")
        kel = math.log(measured_peak_mg_l / measured_trough_mg_l) / peak_trough_dt_hours
    else:
        renal = calculate_cockcroft_gault_crcl(patient)
        kel = calculate_matzke_kel(renal["crcl_ml_min"])

    vd = 0.7 * patient.weight_kg
    cl = kel * vd
    daily_dose = dose_mg * (24.0 / interval_hours)
    auc24 = daily_dose / cl
    ratio = auc24 / max(0.1, mic_mg_l)

    target_achieved = 400.0 <= ratio <= 600.0
    aki_risk = ratio > 650.0

    # Calculate optimal daily dose targeting 500 AUC24
    scale_factor = 500.0 / ratio if ratio > 0 else 1.0
    target_daily = daily_dose * scale_factor
    # Round to nearest 250 mg step
    rec_daily = round(target_daily / 250.0) * 250.0

    # Interval recommendation based on clearance
    if cl >= 5.0:
        rec_interval = 8.0
    elif cl >= 2.5:
        rec_interval = 12.0
    elif cl >= 1.2:
        rec_interval = 24.0
    else:
        rec_interval = 48.0

    doses_per_day = 24.0 / rec_interval
    rec_single_dose = round((rec_daily / doses_per_day) / 250.0) * 250.0
    rec_regimen = f"{int(rec_single_dose)} mg IV every {int(rec_interval)} hours"

    # Estimate steady state trough: C_trough = (Dose/Vd) / (1 - exp(-kel*tau)) * exp(-kel*tau)
    trough_est = (dose_mg / vd) / max(0.01, (1.0 - math.exp(-kel * interval_hours))) * math.exp(-kel * interval_hours)

    return VancoAUCPlan(
        dose_mg=dose_mg,
        interval_hours=interval_hours,
        kel_per_hr=round(kel, 5),
        vd_liters=round(vd, 2),
        clearance_l_hr=round(cl, 3),
        auc24_mg_h_l=round(auc24, 1),
        auc24_mic_ratio=round(ratio, 1),
        target_achieved=target_achieved,
        recommended_daily_dose_mg=rec_daily,
        recommended_regimen=rec_regimen,
        trough_estimate_mg_l=round(trough_est, 1),
        aki_risk_warning=aki_risk
    )


def optimize_beta_lactam(
    patient: PatientPK,
    drug_name: str,
    dose_mg: float,
    interval_hours: float,
    infusion_duration_hours: float = 0.5,
    mic_mg_l: float = 2.0,
    protein_binding_pct: float = 20.0
) -> BetaLactamPlan:
    """
    Computes time-dependent %fT>MIC and continuous infusion rate for beta-lactams.
    Targets: Cephalosporins (>= 50-70%), Carbapenems (>= 40-50%), Pip-Tazo (>= 50-70%).
    """
    renal = calculate_cockcroft_gault_crcl(patient)
    crcl = renal["crcl_ml_min"]
    
    # Estimate clearance and Vd
    vd = 0.25 * patient.weight_kg  # Typical extracellular water volume
    kel = (0.002 * crcl + 0.1)     # Beta-lactam elimination approx
    cl = kel * vd

    unbound_fraction = 1.0 - (protein_binding_pct / 100.0)
    peak_total = (dose_mg / vd)
    cmax_free = peak_total * unbound_fraction

    target_threshold = 50.0
    if "mero" in drug_name.lower() or "erta" in drug_name.lower() or "imip" in drug_name.lower():
        target_threshold = 40.0
    elif "piperacillin" in drug_name.lower():
        target_threshold = 60.0

    if cmax_free <= mic_mg_l:
        pct_ft = 0.0
    else:
        t_above = math.log(cmax_free / mic_mg_l) / kel
        pct_ft = min(100.0, (t_above / interval_hours) * 100.0)

    # Continuous infusion rate to maintain Css = 4 * MIC (unbound)
    target_css_unbound = 4.0 * mic_mg_l
    target_css_total = target_css_unbound / unbound_fraction
    cont_rate = target_css_total * cl
    loading_dose = target_css_total * vd

    return BetaLactamPlan(
        drug=drug_name,
        dose_mg=dose_mg,
        interval_hours=interval_hours,
        infusion_duration_hours=infusion_duration_hours,
        cmax_free_mg_l=round(cmax_free, 2),
        pct_ft_above_mic=round(pct_ft, 1),
        target_threshold_pct=target_threshold,
        target_achieved=pct_ft >= target_threshold,
        continuous_infusion_rate_mg_hr=round(cont_rate, 1),
        loading_dose_mg=round(loading_dose, 0)
    )


def optimize_aminoglycoside_extended_interval(
    patient: PatientPK,
    drug_name: str = "Gentamicin",
    dose_mg_per_kg: float = 7.0,
    mic_mg_l: float = 1.0
) -> AminoglycosidePlan:
    """
    Computes High-Dose Extended-Interval Aminoglycoside dosing (Hartford nomogram style).
    Target: Cmax / MIC >= 8-10, trough < 1.0 ug/mL.
    """
    renal = calculate_cockcroft_gault_crcl(patient)
    crcl = renal["crcl_ml_min"]

    # Dosing weight
    ibw = renal["ibw_kg"]
    dosing_wt = renal["dosing_weight_kg"]

    dose_mg = dose_mg_per_kg * dosing_wt
    vd = 0.25 * dosing_wt
    kel = 0.0024 * crcl + 0.01
    
    # Interval selection based on CrCl
    if crcl >= 60.0:
        interval = 24.0
    elif crcl >= 40.0:
        interval = 36.0
    elif crcl >= 20.0:
        interval = 48.0
    else:
        interval = 48.0  # Dose-by-level required

    cmax = dose_mg / vd
    cmax_mic = cmax / max(0.1, mic_mg_l)
    trough = cmax * math.exp(-kel * interval)

    return AminoglycosidePlan(
        drug=drug_name,
        dose_mg=round(dose_mg, 1),
        dose_mg_per_kg=dose_mg_per_kg,
        interval_hours=interval,
        cmax_peak_mg_l=round(cmax, 1),
        cmax_mic_ratio=round(cmax_mic, 1),
        target_achieved=cmax_mic >= 8.0,
        trough_estimated_mg_l=round(trough, 2),
        trough_safe=trough < 1.0
    )


# =====================================================================
# 5. WHO AWARE CLASSIFICATION & BENCHMARK AUDITING
# =====================================================================

def audit_aware_classification(drug_orders: List[str]) -> AWaReAuditResult:
    """
    Audits a list of antibiotic orders against the WHO AWaRe categorization.
    Target: Access group >= 60% of total hospital antibiotic utilization.
    """
    counts = {
        AWaReCategory.ACCESS.value: 0,
        AWaReCategory.WATCH.value: 0,
        AWaReCategory.RESERVE.value: 0,
        AWaReCategory.UNCLASSIFIED.value: 0
    }
    reserve_orders: List[str] = []
    advisories: List[str] = []

    for drug in drug_orders:
        norm = drug.strip().lower()
        cat = AWARE_REGISTRY.get(norm, AWaReCategory.UNCLASSIFIED)
        counts[cat.value] += 1
        if cat == AWaReCategory.RESERVE:
            reserve_orders.append(drug)

    total = len(drug_orders)
    if total == 0:
        return AWaReAuditResult(
            total_orders=0,
            counts=counts,
            shares_pct={"Access": 0.0, "Watch": 0.0, "Reserve": 0.0},
            compliant_with_who_target=True,
            advisories=["No antibiotic orders present."],
            reserve_orders=[]
        )

    access_pct = (counts[AWaReCategory.ACCESS.value] / total) * 100.0
    watch_pct = (counts[AWaReCategory.WATCH.value] / total) * 100.0
    reserve_pct = (counts[AWaReCategory.RESERVE.value] / total) * 100.0

    compliant = access_pct >= 60.0

    if access_pct < 60.0:
        advisories.append(f"WHO Target Alert: Access share ({access_pct:.1f}%) is below the >= 60% benchmark.")
    if watch_pct > 40.0:
        advisories.append(f"WHO Stewardship Alert: Watch share ({watch_pct:.1f}%) exceeds the <= 40% threshold.")
    if reserve_orders:
        advisories.append(f"Specialist Review Required: {len(reserve_orders)} Reserve-group antibiotic order(s) detected.")

    return AWaReAuditResult(
        total_orders=total,
        counts=counts,
        shares_pct={
            "Access": round(access_pct, 1),
            "Watch": round(watch_pct, 1),
            "Reserve": round(reserve_pct, 1)
        },
        compliant_with_who_target=compliant,
        advisories=advisories,
        reserve_orders=reserve_orders
    )


# =====================================================================
# 6. ANTIBIOGRAM CUMULATIVE SUSCEPTIBILITY & SAFETY PROFILING
# =====================================================================

@dataclass
class AntibiogramEntry:
    pathogen: str
    drug: str
    isolates_tested: int
    isolates_susceptible: int

    @property
    def susceptibility_pct(self) -> float:
        if self.isolates_tested <= 0:
            return 0.0
        return round((self.isolates_susceptible / float(self.isolates_tested)) * 100.0, 1)

    @property
    def empiric_safe(self) -> bool:
        """CLSI / IDSA >= 90% threshold for empiric monotherapy."""
        return self.susceptibility_pct >= 90.0


class AntibiogramAnalytics:
    """Manages hospital-wide cumulative antibiogram matrices."""
    def __init__(self):
        self.entries: List[AntibiogramEntry] = []

    def add_entry(self, pathogen: str, drug: str, tested: int, susceptible: int) -> None:
        self.entries.append(AntibiogramEntry(pathogen, drug, tested, susceptible))

    def get_pathogen_profile(self, pathogen: str) -> List[Dict[str, Any]]:
        results = []
        for e in self.entries:
            if e.pathogen.lower() == pathogen.lower():
                results.append({
                    "drug": e.drug,
                    "tested": e.isolates_tested,
                    "susceptible": e.isolates_susceptible,
                    "pct": e.susceptibility_pct,
                    "empiric_recommended_90pct": e.empiric_safe
                })
        return sorted(results, key=lambda x: x["pct"], reverse=True)


# =====================================================================
# 7. PROCALCITONIN (PCT) BIOMARKER PROTOCOL (PRORATA GUIDELINES)
# =====================================================================

def evaluate_prorata_pct_protocol(series: Sequence[Tuple[int, float]]) -> List[PCTRecommendation]:
    """
    Evaluates serial Procalcitonin (PCT) trajectory according to PRORATA trial criteria:
    - Day 3: Stop if PCT fell >= 80% from peak AND is < 0.5 ng/mL.
    - Days 5-7: Stop if PCT < 0.5 ng/mL or fell >= 80% from peak.
    - Rebound check: Flag treatment failure if PCT rises after a prior >= 30% drop.
    """
    if not series:
        raise ValueError("PCT series cannot be empty.")

    ordered = sorted(series, key=lambda x: x[0])
    peak_val = max(v for _, v in ordered)
    recs: List[PCTRecommendation] = []
    had_decline = False

    for idx, (day, val) in enumerate(ordered):
        drop_pct = ((peak_val - val) / peak_val * 100.0) if peak_val > 0 else 0.0
        rec_text = "Continue antimicrobial therapy."
        action = "CONTINUE"

        if day == 3 and drop_pct >= 80.0 and val < 0.5:
            rec_text = "Strongly encourage antibiotic discontinuation (>=80% drop from peak and PCT < 0.5 ng/mL)."
            action = "DISCONTINUE"
        elif 5 <= day <= 7 and (val < 0.5 or drop_pct >= 80.0):
            rec_text = f"Recommend antibiotic cessation (Day {day} PCT is < 0.5 ng/mL or >= 80% reduction achieved)."
            action = "DISCONTINUE"
        elif idx > 0 and had_decline and val > ordered[idx - 1][1]:
            rec_text = "Warning: Secondary PCT rise detected after initial drop. Evaluate for treatment failure or superinfection."
            action = "WARNING_REBOUND"

        if idx > 0 and (ordered[idx - 1][1] - val) / max(1e-6, ordered[idx - 1][1]) >= 0.30:
            had_decline = True

        recs.append(PCTRecommendation(
            day=day,
            pct_ng_ml=val,
            drop_from_peak_pct=round(drop_pct, 1),
            recommendation=rec_text,
            action_flag=action
        ))

    return recs


# =====================================================================
# 8. MASTER PRO STEWARDSHIP DOSSIER COORDINATOR
# =====================================================================

class AMRGuardianProDirector:
    """Enterprise coordinator for AMR-Guardian Pro clinical stewardship workflows."""

    def evaluate_case(
        self,
        patient: PatientPK,
        orders: List[str],
        vanco_dose: Optional[float] = None,
        pct_series: Optional[List[Tuple[int, float]]] = None
    ) -> Dict[str, Any]:
        """Runs full suite of PK/PD, AWaRe, Renal, and PCT audits on a clinical case."""
        renal_res = calculate_cockcroft_gault_crcl(patient)
        aware_res = audit_aware_classification(orders)

        vanco_plan = None
        if vanco_dose and "vancomycin" in [d.lower() for d in orders]:
            vanco_plan = optimize_vancomycin_auc(patient, dose_mg=vanco_dose).to_dict()

        pct_plan = None
        if pct_series:
            pct_plan = [r.to_dict() for r in evaluate_prorata_pct_protocol(pct_series)]

        return {
            "patient_id": patient.patient_id,
            "renal_clearance": renal_res,
            "aware_audit": aware_res.to_dict(),
            "vancomycin_pkpd": vanco_plan,
            "pct_recommendations": pct_plan,
            "timestamp": datetime.now(timezone.utc).isoformat()
        }
