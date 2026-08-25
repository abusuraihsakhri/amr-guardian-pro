# AMR-Guardian Pro
*Advanced Antimicrobial Stewardship, Precision PK/PD Dosing & AWaRe Intelligence*

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Python: 3.10+](https://img.shields.io/badge/Python-3.10+-brightgreen.svg)](https://python.org)
[![Tests: 100% Pass](https://img.shields.io/badge/Tests-23%20Passed-success.svg)]()

AMR-Guardian Pro is an advanced clinical decision support system combining precision pharmacokinetic/pharmacodynamic (PK/PD) dosing engines, WHO AWaRe antibiotic classification auditing, serial Procalcitonin (PCT) biomarker-guided duration protocols, and cumulative hospital antibiogram analytics.

---

## Clinical Architecture & Mathematical Formulations

### 1. Vancomycin AUC24/MIC Bayesian & Kinetic Solver
Designed per the **2020 ASHP/IDSA/PIDS/SIDP Consensus Guidelines** (Target $\text{AUC}_{24}/\text{MIC} = 400 - 600\text{ mg}\cdot\text{h/L}$):

- **Matzke Elimination Model** (when levels pending):
  $$k_{\text{el}} = 0.00083 \times \text{CrCl} + 0.0044 \quad (\text{hr}^{-1})$$
- **Paired Peak/Trough Calculation** (patient-specific first-order elimination):
  $$k_{\text{el}} = \frac{\ln(C_{\text{peak}} / C_{\text{trough}})}{\Delta t}$$
- **Volume of Distribution & Clearance**:
  $$V_d = 0.70\text{ L/kg} \times \text{Weight}, \quad \text{CL} = k_{\text{el}} \times V_d$$
  $$\text{AUC}_{24} = \frac{\text{Daily Dose}}{\text{CL}}$$
- **Nephrotoxicity Guard**: Flags excessive exposure ($\text{AUC}_{24} > 650\text{ mg}\cdot\text{h/L}$) with elevated Acute Kidney Injury (AKI) risk alerts.

---

### 2. Beta-Lactam %fT>MIC & Infusion Optimization
Models time-dependent bactericidal action ($T_{>\text{MIC}}$) for penicillins, cephalosporins, and carbapenems:

- **Fraction Unbound ($f_u$)**:
  $$f_u = 1 - \frac{\text{Protein Binding}\%}{100}$$
- **Time Above MIC**:
  $$t_{>\text{MIC}} = \frac{\ln(f_u \cdot C_{\text{max}} / \text{MIC})}{k_{\text{el}}}$$
  $$\%fT_{>\text{MIC}} = \min\left(100.0, \frac{t_{>\text{MIC}}}{\tau} \times 100\right)$$
- **Continuous Infusion Rate Solver** (targeting steady-state $C_{\text{ss}} = 4 \times \text{MIC}$):
  $$R_{\text{infusion}} = \frac{4 \times \text{MIC} \times \text{CL}}{f_u} \quad (\text{mg/hr})$$

---

### 3. Hartford Extended-Interval Aminoglycoside Dosing
Concentration-dependent killing optimization ($C_{\text{max}}/\text{MIC} \ge 8 - 10$):
- Weight-based dosing ($5 - 7\text{ mg/kg}$ Gentamicin/Tobramycin, $15\text{ mg/kg}$ Amikacin).
- Interval assignment ($\tau = 24\text{h} \to 36\text{h} \to 48\text{h}$) based on Cockcroft-Gault CrCl.
- Safety check confirming estimated trough $< 1.0\ \mu\text{g/mL}$ to minimize ototoxicity and nephrotoxicity.

---

### 4. WHO AWaRe 2023 Classification & Surveillance
Audits inpatient prescribing patterns against World Health Organization benchmarks:
- **Access Group** ($\ge 60\%$ target): First- and second-choice therapies with lower resistance potential (e.g., Amoxicillin, Cefazolin, Metronidazole, Doxycycline).
- **Watch Group** ($\le 40\%$ target): Broad-spectrum agents with higher selection pressure (e.g., Ceftriaxone, Fluoroquinolones, Carbapenems, Vancomycin).
- **Reserve Group**: Last-resort antibiotics (e.g., Colistin, Ceftazidime-Avibactam, Cefiderocol) requiring strict infectious disease authorization.

---

### 5. Procalcitonin (PCT) PRORATA Cessation Protocol
Evaluates serial biomarker trajectories in lower respiratory and septic infections:
- **Day 3 Rule**: Recommend discontinuation if PCT fell $\ge 80\%$ from peak AND absolute level is $< 0.5\text{ ng/mL}$.
- **Day 5–7 Rule**: Recommend discontinuation if absolute PCT is $< 0.5\text{ ng/mL}$.
- **Rebound Alert**: Flags possible treatment failure if PCT rises after a prior $\ge 30\%$ drop.

---

## CLI Usage Examples

### 1. Run Complete Benchmark Audit
```bash
python cli.py --demo
```

### 2. Vancomycin AUC24/MIC Precision Calculator
```bash
# Syntax: python cli.py --vanco <age> <gender: M/F> <weight_kg> <serum_creatinine> <dose_mg> <interval_h> [mic]
python cli.py --vanco 62 M 84 1.3 1500 12 1.0
```
Output:
```text
--- Vancomycin AUC24/MIC Analysis ---
 Clearance           : 3.424 L/hr (kel: 0.05822/hr, Vd: 58.8 L)
 Current AUC24 / MIC : 876.2 (Target: 400 - 600)
 Target Attained     : False
 Recommended Dosing  : 1000 mg IV every 12 hours (Target Daily: 1750 mg)
 [WARNING] High AKI Nephrotoxicity Risk: AUC exceeds 650 mg*h/L.
```

### 3. Audit AWaRe Classification on Drug List
```bash
python cli.py --aware amoxicillin cefazolin metronidazole vancomycin colistin
```

### 4. Interactive Terminal Mode
```bash
python cli.py --interactive
```

---

## Test Suite Execution

Run the complete 23-test suite with 100% pure standard library Python:

```bash
python -m unittest test_amr_guardian_pro.py
python -m unittest discover -s tests
```

---

## License
MIT License. Developed for clinical antimicrobial stewardship research and hospital quality improvement.
