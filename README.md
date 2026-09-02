# Amr Guardian Pro

> **Domain:** Infectious Disease Surveillance & Microbiology  
> **Reference Guidelines & Standards:** `CLSI M100, EUCAST & CDC NHSN Clinical Standards`

<div align="center">

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
![Python](https://img.shields.io/badge/Python-3.10%20%7C%203.11%20%7C%203.12-3776AB.svg?logo=python&logoColor=white)
![FastAPI](https://img.shields.io/badge/FastAPI-0.111-009688.svg?logo=fastapi&logoColor=white)
![Audit Trail](https://img.shields.io/badge/Audit-HMAC--SHA256_Tamper--Evident-brightgreen.svg)
![Zero-PHI Guard](https://img.shields.io/badge/Guard-Zero--PHI_Outbound-blue.svg)
![Docker](https://img.shields.io/badge/Docker-Ready-2496ED.svg?logo=docker&logoColor=white)

</div>

---

## 📖 What It Does

**Amr Guardian Pro** is an advanced analytical and computational platform implementing Inpatient Antimicrobial Stewardship & Bug-Drug Discordance Supervisor.

AMR-Guardian Pro — Antibiogram Heatmap Generator
Generates real-time resistance heatmaps from streaming LIS culture data.
Supports configurable rolling windows (30/90/365 days) with trend overlays.

---

## ⚙️ Key Capabilities & Algorithmic Modules

### 🔬 Core Algorithmic & Evaluation Engines

- **`AWaReCategory`** — dedicated module for a wa re category evaluation and state verification.
- **`PKPDParadigm`** — dedicated module for p k p d paradigm evaluation and state verification.
- **`RenalFunctionCategory`** — dedicated module for renal function category evaluation and state verification.
- **`PatientPK`** — dedicated module for patient p k evaluation and state verification.
- **`VancoAUCPlan`** — dedicated module for vanco a u c plan evaluation and state verification.
- **`BetaLactamPlan`** — dedicated module for beta lactam plan evaluation and state verification.

---

## 📐 Mathematical Formulation & Logic

```text
  """Calculates Devine Ideal Body Weight (IBW) in kg."""
  """Calculates Adjusted Body Weight if actual weight > 1.2 * IBW."""
  Calculates Cockcroft-Gault Creatinine Clearance with Devine IBW adjustment.
  ibw = calculate_ideal_body_weight(patient.gender, patient.height_cm)
  dosing_wt, is_adjusted = calculate_dosing_weight(patient.weight_kg, ibw)
```

---

## 💻 CLI Quickstart & Usage

### 1. Guided Interactive Mode
```bash
python cli.py
```

### 2. Direct Parameterized Evaluation
```bash
python cli.py --- <value> --demo <value> --json <value> --interactive <value>
```

### Parameter Reference
- `---`: Specifies input measurement or parameter value.
- `--demo`: Specifies input measurement or parameter value.
- `--json`: Specifies input measurement or parameter value.
- `--interactive`: Specifies input measurement or parameter value.
- `--vanco`: Specifies input measurement or parameter value.
- `--aware`: Specifies input measurement or parameter value.

### Input Data Schema

| Field | Description | Requirement |
|:------|:------------|:------------|
| `case_id` | Parameter / observation metric | Required |
| `patient_synthetic_id` | Parameter / observation metric | Required |
| `metric_primary` | Parameter / observation metric | Required |
| `metric_secondary` | Parameter / observation metric | Required |
| `is_stat` | Parameter / observation metric | Required |
| `status_flag` | Parameter / observation metric | Required |

---

## 🛡️ Security & Enterprise Architecture

* **Zero-PHI Outbound Interceptor:** Active AST and regex inspection blocking SSNs, MRNs, phone numbers, and patient identifiers.
* **Tamper-Evident HMAC-SHA256 Audit Trail:** Chained, cryptographically signed logs for every evaluation and state transition.
* **Air-Gapped LLM Reasoning Adapter:** Agnostic integration for local Ollama instances (`llama3`, `mistral`), Claude 3.5 Sonnet, GPT-4o, and deterministic test mocks.
* **Active Learning Bayesian Calibration:** Dynamic tracker updating worker reliability weights and monitoring Brier calibration drift.
* **FastAPI & Prometheus Telemetry:** Exposes OpenAPI 3.1 REST endpoints and operational Prometheus metrics (`/metrics`).

---

## 🧪 Testing & Verification

Run the automated test suite:

```bash
pytest -v
```

Execute high-throughput batch simulation benchmarks:

```bash
python simulator.py --tasks 1000 --concurrency 8
```

---

## 🐳 Container Deployment

```bash
docker build -t amr-guardian-pro .
docker run -p 8000:8000 amr-guardian-pro
```
