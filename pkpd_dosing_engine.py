"""
AMR-Guardian Pro — PK/PD Dose Optimization Engine
Computes individualized antimicrobial dosing based on pharmacokinetic/pharmacodynamic principles.
Supports time-dependent, concentration-dependent, and AUC/MIC-guided paradigms.
"""

from __future__ import annotations

import json
import math
from dataclasses import dataclass, field
from enum import Enum
from typing import Any, Dict, List, Optional


class PKPDParadigm(str, Enum):
    TIME_DEPENDENT = "time_dependent"       # Beta-lactams: %fT>MIC
    CONCENTRATION_DEPENDENT = "conc_dependent"  # Aminoglycosides: Cmax/MIC
    AUC_MIC = "auc_mic"                     # Vancomycin: AUC/MIC


class RenalFunction(str, Enum):
    NORMAL = "normal"          # CrCl >= 90
    MILD = "mild_impairment"   # CrCl 60-89
    MODERATE = "moderate"      # CrCl 30-59
    SEVERE = "severe"          # CrCl 15-29
    DIALYSIS = "dialysis"      # CrCl < 15


@dataclass
class PatientParameters:
    """Patient-specific PK parameters."""
    weight_kg: float
    height_cm: float
    age_years: int
    sex: str  # "M" or "F"
    serum_creatinine_mg_dl: float
    albumin_g_dl: float = 3.5
    is_obese: bool = False
    renal_function: Optional[RenalFunction] = None


@dataclass
class DrugParameters:
    """Drug-specific PK/PD parameters."""
    name: str
    paradigm: PKPDParadigm
    typical_dose_mg: float
    typical_interval_hours: float
    infusion_duration_hours: float
    protein_binding_pct: float
    vd_per_kg: float  # Volume of distribution L/kg
    half_life_hours: float
    renal_elimination_pct: float  # Fraction renally eliminated
    mic_breakpoint_mg_l: float  # CLSI breakpoint
    target_ftmic_pct: float = 0.0  # For time-dependent
    target_cmax_mic: float = 0.0  # For conc-dependent
    target_auc_mic: float = 0.0  # For AUC/MIC
    max_daily_dose_mg: float = 0.0
    nephrotoxic: bool = False


@dataclass
class DosingRecommendation:
    """Output dosing recommendation."""
    drug_name: str
    paradigm: str
    recommended_dose_mg: float
    interval_hours: float
    infusion_rate_mg_hr: float
    infusion_duration_hours: float
    estimated_peak_mg_l: float
    estimated_trough_mg_l: float
    estimated_auc_mg_hr_l: float
    pd_target: str
    pd_achieved: bool
    renal_adjustment: bool
    renal_function: str
    crcl_ml_min: float
    monitoring_parameters: List[str]
    warnings: List[str]
    ibw_kg: float
    abw_kg: float


# ── Drug Knowledge Base ──────────────────────────────────────────────

DRUG_DB: Dict[str, DrugParameters] = {
    "vancomycin": DrugParameters(
        name="Vancomycin",
        paradigm=PKPDParadigm.AUC_MIC,
        typical_dose_mg=1000.0,
        typical_interval_hours=12.0,
        infusion_duration_hours=1.0,
        protein_binding_pct=30.0,
        vd_per_kg=0.7,
        half_life_hours=6.0,
        renal_elimination_pct=90.0,
        mic_breakpoint_mg_l=2.0,
        target_auc_mic=400.0,
        max_daily_dose_mg=4500.0,
        nephrotoxic=True,
    ),
    "meropenem": DrugParameters(
        name="Meropenem",
        paradigm=PKPDParadigm.TIME_DEPENDENT,
        typical_dose_mg=1000.0,
        typical_interval_hours=8.0,
        infusion_duration_hours=0.5,
        protein_binding_pct=2.0,
        vd_per_kg=0.3,
        half_life_hours=1.0,
        renal_elimination_pct=70.0,
        mic_breakpoint_mg_l=1.0,
        target_ftmic_pct=40.0,
        max_daily_dose_mg=6000.0,
    ),
    "piperacillin_tazobactam": DrugParameters(
        name="Piperacillin-Tazobactam",
        paradigm=PKPDParadigm.TIME_DEPENDENT,
        typical_dose_mg=4500.0,
        typical_interval_hours=6.0,
        infusion_duration_hours=0.5,
        protein_binding_pct=30.0,
        vd_per_kg=0.3,
        half_life_hours=1.0,
        renal_elimination_pct=70.0,
        mic_breakpoint_mg_l=16.0,
        target_ftmic_pct=50.0,
        max_daily_dose_mg=18000.0,
    ),
    "gentamicin": DrugParameters(
        name="Gentamicin",
        paradigm=PKPDParadigm.CONCENTRATION_DEPENDENT,
        typical_dose_mg=5.0,  # mg/kg
        typical_interval_hours=24.0,
        infusion_duration_hours=0.5,
        protein_binding_pct=10.0,
        vd_per_kg=0.26,
        half_life_hours=2.5,
        renal_elimination_pct=95.0,
        mic_breakpoint_mg_l=4.0,
        target_cmax_mic=8.0,
        max_daily_dose_mg=700.0,
        nephrotoxic=True,
    ),
    "ciprofloxacin": DrugParameters(
        name="Ciprofloxacin",
        paradigm=PKPDParadigm.AUC_MIC,
        typical_dose_mg=400.0,
        typical_interval_hours=12.0,
        infusion_duration_hours=1.0,
        protein_binding_pct=20.0,
        vd_per_kg=2.5,
        half_life_hours=4.0,
        renal_elimination_pct=50.0,
        mic_breakpoint_mg_l=1.0,
        target_auc_mic=125.0,
        max_daily_dose_mg=800.0,
    ),
}


class PKPDDosingEngine:
    """
    Computes individualized antimicrobial dosing using PK/PD principles.
    
    Supports three paradigms:
    - Time-dependent (beta-lactams): %fT>MIC target
    - Concentration-dependent (aminoglycosides): Cmax/MIC ratio
    - AUC/MIC-guided (vancomycin): Bayesian AUC estimation
    """

    def __init__(self, drug_db: Optional[Dict[str, DrugParameters]] = None):
        self.drug_db = drug_db or DRUG_DB

    def compute_crcl(self, params: PatientParameters) -> float:
        """Compute CrCl using Cockcroft-Gault equation."""
        ibw = self._compute_ibw(params)
        factor = (140 - params.age_years) * ibw
        crcl = factor / (72 * params.serum_creatinine_mg_dl)
        if params.sex.upper() == "F":
            crcl *= 0.85
        return max(0, crcl)

    def _compute_ibw(self, params: PatientParameters) -> float:
        """Compute Ideal Body Weight (Devine formula)."""
        if params.sex.upper() == "M":
            return 50 + 2.3 * (params.height_cm / 2.54 - 60)
        else:
            return 45.5 + 2.3 * (params.height_cm / 2.54 - 60)

    def _compute_abw(self, params: PatientParameters) -> float:
        """Compute Adjusted Body Weight for obese patients."""
        ibw = self._compute_ibw(params)
        if params.is_obese or params.weight_kg > ibw * 1.2:
            return ibw + 0.4 * (params.weight_kg - ibw)
        return params.weight_kg

    def _classify_renal(self, crcl: float) -> RenalFunction:
        """Classify renal function from CrCl."""
        if crcl >= 90:
            return RenalFunction.NORMAL
        elif crcl >= 60:
            return RenalFunction.MILD
        elif crcl >= 30:
            return RenalFunction.MODERATE
        elif crcl >= 15:
            return RenalFunction.SEVERE
        return RenalFunction.DIALYSIS

    def recommend_dose(
        self,
        drug_name: str,
        patient: PatientParameters,
        mic: Optional[float] = None,
        organism: str = "",
    ) -> DosingRecommendation:
        """
        Generate individualized dosing recommendation.
        
        Args:
            drug_name: Name of antimicrobial (key in drug DB)
            patient: Patient parameters
            mic: Optional organism-specific MIC (uses breakpoint if not provided)
            organism: Organism name for context
            
        Returns:
            DosingRecommendation with dose, interval, monitoring
        """
        drug_key = drug_name.lower().replace("-", "_").replace(" ", "_")
        drug = self.drug_db.get(drug_key)
        if not drug:
            raise ValueError(f"Drug '{drug_name}' not found in knowledge base. "
                           f"Available: {list(self.drug_db.keys())}")

        crcl = self.compute_crcl(patient)
        renal = self._classify_renal(crcl)
        ibw = self._compute_ibw(patient)
        abw = self._compute_abw(patient)
        dose_weight = abw if patient.is_obese else patient.weight_kg
        effective_mic = mic or drug.mic_breakpoint_mg_l

        warnings: List[str] = []
        monitoring: List[str] = []
        renal_adjustment = False

        # ── Paradigm-specific dosing ──────────────────────────────
        if drug.paradigm == PKPDParadigm.AUC_MIC:
            rec = self._dose_auc_mic(drug, patient, dose_weight, crcl, renal, effective_mic, warnings, monitoring)
        elif drug.paradigm == PKPDParadigm.TIME_DEPENDENT:
            rec = self._dose_time_dependent(drug, patient, dose_weight, crcl, renal, effective_mic, warnings, monitoring)
        elif drug.paradigm == PKPDParadigm.CONCENTRATION_DEPENDENT:
            rec = self._dose_conc_dependent(drug, patient, dose_weight, crcl, renal, effective_mic, warnings, monitoring)
        else:
            raise ValueError(f"Unknown paradigm: {drug.paradigm}")

        # Check renal adjustment
        if renal in (RenalFunction.MODERATE, RenalFunction.SEVERE, RenalFunction.DIALYSIS):
            renal_adjustment = True
            warnings.append(f"Renal dose adjustment applied ({renal.value}, CrCl {crcl:.0f} mL/min)")

        if drug.nephrotoxic:
            monitoring.extend([
                "Serum creatinine daily",
                "Trough levels before 3rd dose",
                "BUN/Creatinine ratio monitoring",
            ])

        return DosingRecommendation(
            drug_name=drug.name,
            paradigm=drug.paradigm.value,
            recommended_dose_mg=rec["dose"],
            interval_hours=rec["interval"],
            infusion_rate_mg_hr=rec["dose"] / drug.infusion_duration_hours,
            infusion_duration_hours=drug.infusion_duration_hours,
            estimated_peak_mg_l=rec.get("peak", 0.0),
            estimated_trough_mg_l=rec.get("trough", 0.0),
            estimated_auc_mg_hr_l=rec.get("auc", 0.0),
            pd_target=rec.get("target", ""),
            pd_achieved=rec.get("achieved", False),
            renal_adjustment=renal_adjustment,
            renal_function=renal.value,
            crcl_ml_min=round(crcl, 1),
            monitoring_parameters=monitoring,
            warnings=warnings,
            ibw_kg=round(ibw, 1),
            abw_kg=round(abw, 1),
        )

    def _dose_auc_mic(
        self, drug: DrugParameters, patient: PatientParameters,
        weight: float, crcl: float, renal: RenalFunction,
        mic: float, warnings: List[str], monitoring: List[str],
    ) -> Dict[str, Any]:
        """AUC/MIC-guided dosing (vancomycin, fluoroquinolones)."""
        # Estimate Ke and Vd
        vd = drug.vd_per_kg * weight
        ke = 0.693 / drug.half_life_hours
        if renal == RenalFunction.MODERATE:
            ke *= 0.6
        elif renal == RenalFunction.SEVERE:
            ke *= 0.3
        elif renal == RenalFunction.DIALYSIS:
            ke *= 0.15

        # Vancomycin: target AUC/MIC 400-600
        target_auc = drug.target_auc_mic * mic
        # Estimate clearance
        cl = ke * vd
        # Daily dose to achieve target AUC
        daily_dose = target_auc * cl
        # Split into appropriate interval
        if crcl >= 60:
            interval = 12.0
        elif crcl >= 30:
            interval = 18.0
        elif crcl >= 15:
            interval = 24.0
        else:
            interval = 48.0

        dose = daily_dose / (24.0 / interval)
        dose = min(dose, drug.max_daily_dose_mg / (24.0 / interval))
        dose = round(dose / 250) * 250  # Round to nearest 250mg

        # Estimate steady-state levels
        tau = interval
        peak = (dose / vd) * (1 / (1 - math.exp(-ke * tau)))
        trough = peak * math.exp(-ke * tau)
        auc_24 = (dose / cl) * (24.0 / tau)

        monitoring.extend([
            "Vancomycin trough before 3rd or 4th dose",
            "AUC-guided monitoring (Bayesian if available)",
            "Target AUC/MIC 400-600 mg·h/L",
        ])

        if trough > 20:
            warnings.append("Predicted trough >20 mg/L — high nephrotoxicity risk")

        return {
            "dose": dose, "interval": interval, "peak": round(peak, 1),
            "trough": round(trough, 1), "auc": round(auc_24, 0),
            "target": f"AUC/MIC ≥ {drug.target_auc_mic}",
            "achieved": auc_24 / mic >= drug.target_auc_mic,
        }

    def _dose_time_dependent(
        self, drug: DrugParameters, patient: PatientParameters,
        weight: float, crcl: float, renal: RenalFunction,
        mic: float, warnings: List[str], monitoring: List[str],
    ) -> Dict[str, Any]:
        """Time-dependent dosing (beta-lactams): optimize %fT>MIC."""
        dose = drug.typical_dose_mg
        interval = drug.typical_interval_hours

        # Renal adjustments for beta-lactams
        if renal == RenalFunction.MODERATE:
            interval = max(interval, 12.0)
            renal_adjust = True
        elif renal == RenalFunction.SEVERE:
            interval = max(interval, 24.0)
            renal_adjust = True
        elif renal == RenalFunction.DIALYSIS:
            interval = 48.0
            renal_adjust = True
        else:
            renal_adjust = False

        # For extended infusion strategies (piperacillin-tazobactam, meropenem)
        infusion_hours = drug.infusion_duration_hours
        if drug.name in ("Meropenem", "Piperacillin-Tazobactam") and crcl >= 30:
            # Extended infusion: 3-4 hours
            infusion_hours = 3.0
            warnings.append("Extended infusion recommended for improved %fT>MIC")

        # Estimate levels
        vd = drug.vd_per_kg * weight
        ke = 0.693 / drug.half_life_hours
        if renal_adjust:
            ke *= max(0.2, crcl / 90)

        peak = dose / vd
        trough = peak * math.exp(-ke * (interval - infusion_hours))

        # Estimate %fT>MIC
        if trough >= mic:
            ftmic_pct = 100.0
        else:
            time_above = (1 / ke) * math.log(peak / mic) if peak > mic else 0
            ftmic_pct = min(100.0, (time_above / interval) * 100)

        monitoring.extend([
            "Beta-lactam therapeutic drug monitoring if available",
            f"Target: {drug.target_ftmic_pct}% fT>MIC",
        ])

        return {
            "dose": dose, "interval": interval, "peak": round(peak, 1),
            "trough": round(trough, 1), "auc": 0.0,
            "target": f"%fT>MIC ≥ {drug.target_ftmic_pct}%",
            "achieved": ftmic_pct >= drug.target_ftmic_pct,
        }

    def _dose_conc_dependent(
        self, drug: DrugParameters, patient: PatientParameters,
        weight: float, crcl: float, renal: RenalFunction,
        mic: float, warnings: List[str], monitoring: List[str],
    ) -> Dict[str, Any]:
        """Concentration-dependent dosing (aminoglycosides): Cmax/MIC."""
        # Extended-interval aminoglycoside dosing
        dose_per_kg = drug.typical_dose_mg  # mg/kg
        dose = dose_per_kg * weight

        if renal == RenalFunction.MODERATE:
            interval = 36.0
        elif renal == RenalFunction.SEVERE:
            interval = 48.0
        elif renal == RenalFunction.DIALYSIS:
            interval = 48.0
            warnings.append("Dose after dialysis session")
        else:
            interval = 24.0

        vd = drug.vd_per_kg * weight
        peak = dose / vd
        ke = 0.693 / drug.half_life_hours
        if renal in (RenalFunction.MODERATE, RenalFunction.SEVERE):
            ke *= max(0.2, crcl / 90)
        trough = peak * math.exp(-ke * interval)

        cmax_mic_ratio = peak / mic

        monitoring.extend([
            "Peak level 30 min post-infusion",
            "Trough level before next dose",
            "Serum creatinine every 2-3 days",
            "Hearing assessment if prolonged use",
        ])

        if trough > 2:
            warnings.append(f"Predicted trough {trough:.1f} mg/L — high nephrotoxicity risk")

        return {
            "dose": round(dose), "interval": interval, "peak": round(peak, 1),
            "trough": round(trough, 1), "auc": 0.0,
            "target": f"Cmax/MIC ≥ {drug.target_cmax_mic}",
            "achieved": cmax_mic_ratio >= drug.target_cmax_mic,
        }

    def to_json(self, rec: DosingRecommendation) -> str:
        """Serialize recommendation to JSON."""
        return json.dumps({
            "drug_name": rec.drug_name,
            "paradigm": rec.paradigm,
            "recommended_dose_mg": rec.recommended_dose_mg,
            "interval_hours": rec.interval_hours,
            "infusion_rate_mg_hr": round(rec.infusion_rate_mg_hr, 1),
            "infusion_duration_hours": rec.infusion_duration_hours,
            "estimated_peak_mg_l": rec.estimated_peak_mg_l,
            "estimated_trough_mg_l": rec.estimated_trough_mg_l,
            "estimated_auc_mg_hr_l": rec.estimated_auc_mg_hr_l,
            "pd_target": rec.pd_target,
            "pd_achieved": rec.pd_achieved,
            "renal_adjustment": rec.renal_adjustment,
            "renal_function": rec.renal_function,
            "crcl_ml_min": rec.crcl_ml_min,
            "monitoring_parameters": rec.monitoring_parameters,
            "warnings": rec.warnings,
            "ibw_kg": rec.ibw_kg,
            "abw_kg": rec.abw_kg,
        }, indent=2)


def demo():
    """Demonstration with sample patient."""
    engine = PKPDDosingEngine()

    patient = PatientParameters(
        weight_kg=80, height_cm=175, age_years=65, sex="M",
        serum_creatinine_mg_dl=1.2, albumin_g_dl=3.2,
    )

    for drug in ["vancomycin", "meropenem", "gentamicin"]:
        rec = engine.recommend_dose(drug, patient)
        print(f"\n{'='*50}")
        print(f"Drug: {rec.drug_name}")
        print(f"Dose: {rec.recommended_dose_mg}mg q{rec.interval_hours}h")
        print(f"Target: {rec.pd_target}")
        print(f"Achieved: {rec.pd_achieved}")
        print(f"CrCl: {rec.crcl_ml_min} mL/min ({rec.renal_function})")


if __name__ == "__main__":
    demo()
