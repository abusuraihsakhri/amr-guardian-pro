# AMR Guardian Pro

A pure Python precision Antimicrobial Stewardship (ASP) and Pharmacokinetic/Pharmacodynamic (PK/PD) dosing optimization suite implementing:
- **Vancomycin $\text{AUC}_{24}/\text{MIC}$ Target Attainment:** Target $400 - 600\text{ mg}\cdot\text{h/L}$ optimization based on 2020 consensus guidelines, replacing trough-only monitoring with personalized clearance calculations.
- **Beta-Lactam $\%fT_{>\text{MIC}}$ Optimization:** Enforces time above MIC targets ($\ge 50 - 70\%$ for penicillins/cephalosporins, $\ge 40\%$ for carbapenems) with extended/continuous infusion modeling under renal impairment.
- **Once-Daily Aminoglycoside Dosing:** Extended-interval nomogram kinetics for gentamicin, tobramycin, and amikacin with individual clearance and peak/trough safety checks.
- **WHO AWaRe Classification Auditing:** Classifies regimens into Access ($\ge 60\%$ institutional target), Watch, and Reserve categories to detect stewardship diversion.
- **PRORATA Procalcitonin (PCT) Protocol:** Longitudinal trajectory tracking for safe antibiotic cessation and rebound sepsis early alerts.
- **Cumulative Antibiogram Analytics:** Continuous susceptibility matrix generation with CLSI M39 conformance.
- **Batch CSV Processing:** High-throughput clinical cohort processing for precision antimicrobial stewardship rounds.

Requires Python standard library only (zero external runtime dependencies).

---

## Clinical PK/PD Formulation & Modeling

### Vancomycin AUC24/MICConsensus Model
$$\text{CrCl} = \frac{(140 - \text{Age}) \times \text{Weight}}{72 \times \text{SCr}} \times (0.85 \text{ if Female})$$
$$CL_{vanco} = 0.048 \times \text{CrCl} \quad (\text{L/h}), \quad \text{AUC}_{24} = \frac{\text{Daily Dose (mg)}}{CL_{vanco}}$$
$$\text{Target Target Attainment Ratio}: \frac{\text{AUC}_{24}}{\text{MIC}} \in [400, 600] \quad (\text{for MIC} = 1.0\text{ mg/L})$$

### Beta-Lactam Time Above MIC (%fT>MIC)
$$\%fT_{>\text{MIC}} = \frac{\ln(100 \cdot f \cdot \text{Dose} / (V_d \cdot \text{MIC}))}{k_{el} \cdot \tau} \times 100$$

### WHO AWaRe Target
$$\text{Access Ratio} = \frac{\sum \text{Access Orders}}{\text{Total Antibiotic Orders}} \ge 60\%$$

---

## Features

- **Consensus Vancomycin PK/PD:** Implements 2020 ASHP/IDSA/PIDS consensus guidelines with automatic dose adjustment recommendations.
- **WHO AWaRe Monitoring:** Directly quantifies hospital Watch/Reserve antibiotic consumption.
- **PCT Stepdown Rule:** Evaluates PRORATA criteria ($> 80\%$ drop or absolute level $< 0.25\ \mu\text{g/L}$) to safely truncate therapy duration.
- **Batch CSV Processing:** Evaluates cohort panels for clinical pharmacy surveillance.

---

## Installation & Requirements

- Python 3.10+ (tested on 3.10, 3.11, 3.12)
- Zero external runtime dependencies. `pytest` is optional for running tests.

```bash
git clone https://github.com/abusuraihsakhri/amr-guardian-pro.git
cd amr-guardian-pro
```

---

## CLI Usage

### 1. Run Benchmark Clinical Patient Audit
```bash
python cli.py --demo --json
```

### 2. Vancomycin AUC24 / MIC Optimization
```bash
python cli.py --vanco 62 M 84.0 1.3 1500.0 12.0 1.0
```

### 3. WHO AWaRe Formulary Check
```bash
python cli.py --aware amoxicillin meropenem colistin
```

### 4. Batch CSV Patient Cohort Evaluation
```bash
python cli.py --batch sample.csv results.csv
```

---

## Python API Quickstart

```python
from amr_guardian_pro import (
    AMRGuardianProDirector,
    PatientPK,
    optimize_vancomycin_auc,
    audit_aware_classification,
)

# 1. Vancomycin AUC24 Calculation
patient = PatientPK("PT-01", age_years=65, gender="Male", weight_kg=78.0, height_cm=175.0, serum_creatinine_mg_dl=1.1)
plan = optimize_vancomycin_auc(patient, dose_mg=1250.0, interval_h=12.0, mic=1.0)
print(f"Predicted AUC24: {plan.predicted_auc24:.1f} mg*h/L")
print(f"Target Met (400-600): {plan.target_met}")
print(f"Dose Recommendation: {plan.recommendation}")

# 2. WHO AWaRe Audit
aware = audit_aware_classification(["cefazolin", "ceftriaxone", "meropenem"])
print(f"Access Share: {aware.shares_pct.get('Access', 0.0)}%")
print(f"Compliant with WHO Target: {aware.compliant_with_who_target}")
```

---

## Running Tests

Run the test suite using standard `unittest` or `pytest`:

```bash
pytest -v
```

