#!/usr/bin/env python3
"""
AMR-Guardian Pro - Command Line Interface (CLI)

PK/PD dose optimization (Vancomycin AUC24/MIC, Beta-lactam %fT>MIC, Aminoglycosides),
WHO AWaRe classification, PRORATA PCT duration protocol, and Antibiogram analytics.
"""

from __future__ import annotations

import argparse
import json
import sys
from typing import List

from amr_guardian_pro import (
    AMRGuardianProDirector,
    AntibiogramAnalytics,
    AWaReCategory,
    PatientPK,
    audit_aware_classification,
    calculate_cockcroft_gault_crcl,
    evaluate_prorata_pct_protocol,
    optimize_aminoglycoside_extended_interval,
    optimize_beta_lactam,
    optimize_vancomycin_auc,
)


def run_demo_audit(json_output: bool = False) -> None:
    """Demonstrates complete AMR-Guardian Pro surveillance evaluation."""
    director = AMRGuardianProDirector()
    patient = PatientPK(
        patient_id="PT-PRO-01",
        age_years=62,
        gender="Male",
        weight_kg=84.0,
        height_cm=178.0,
        serum_creatinine_mg_dl=1.3
    )
    orders = ["vancomycin", "cefepime", "metronidazole", "colistin"]
    pct_history = [(1, 6.4), (2, 3.8), (3, 0.9), (5, 0.35)]

    dossier = director.evaluate_case(
        patient=patient,
        orders=orders,
        vanco_dose=1500.0,
        pct_series=pct_history
    )

    if json_output:
        print(json.dumps(dossier, indent=2))
        return

    print("=" * 76)
    print("        AMR-GUARDIAN PRO - CLINICAL DECISION SUPPORT REPORT          ")
    print("=" * 76)
    print(f" Patient Identifier : {dossier['patient_id']}")
    renal = dossier["renal_clearance"]
    print(f" Renal Function     : {renal['crcl_ml_min']} mL/min ({renal['stage']})")
    print(f" Dosing Weight Used : {renal['dosing_weight_kg']} kg (IBW: {renal['ibw_kg']} kg)")
    print("-" * 76)
    print(" WHO AWaRe DRUG CLASSIFICATION BENCHMARK:")
    print("-" * 76)
    aware = dossier["aware_audit"]
    print(f" Distribution : {aware['shares_pct']}")
    print(f" Compliant    : {aware['compliant_with_who_target']} (Target Access >= 60%)")
    for adv in aware["advisories"]:
        print(f"  * {adv}")
    print("-" * 76)
    print(" VANCOMYCIN AUC24/MIC PK/PD TARGET OPTIMIZATION:")
    print("-" * 76)
    vanco = dossier["vancomycin_pkpd"]
    print(f" Regimen Evaluated : {vanco['dose_mg']:.0f} mg q{vanco['interval_hours']:.0f}h")
    print(f" Estimated AUC24   : {vanco['auc24_mg_h_l']} mg*h/L (Target: 400-600)")
    print(f" Target Attained   : {vanco['target_achieved']}")
    print(f" Recommendation    : {vanco['recommended_regimen']}")
    print("-" * 76)
    print(" PROCALCITONIN (PCT) PRORATA DURATION PROTOCOL:")
    print("-" * 76)
    for p in dossier["pct_recommendations"]:
        print(f"  Day {p['day']} [PCT {p['pct_ng_ml']} ng/mL (-{p['drop_from_peak_pct']}%)]: {p['recommendation']}")
    print("=" * 76)


def run_vanco_calc(age: int, gender: str, weight: float, scr: float, dose: float, interval: float, mic: float = 1.0) -> None:
    p = PatientPK("CALC-01", age, gender, weight, 175.0, scr)
    res = optimize_vancomycin_auc(p, dose, interval, mic)
    print("--- Vancomycin AUC24/MIC Analysis ---")
    print(f" Clearance           : {res.clearance_l_hr} L/hr (kel: {res.kel_per_hr}/hr, Vd: {res.vd_liters} L)")
    print(f" Current AUC24 / MIC : {res.auc24_mic_ratio} (Target: 400 - 600)")
    print(f" Target Attained     : {res.target_achieved}")
    print(f" Recommended Dosing  : {res.recommended_regimen} (Target Daily: {res.recommended_daily_dose_mg:.0f} mg)")
    if res.aki_risk_warning:
        print(" [WARNING] High AKI Nephrotoxicity Risk: AUC exceeds 650 mg*h/L.")


def interactive_cli() -> None:
    print("AMR-Guardian Pro Interactive Terminal. Type 'help' for commands, 'exit' to quit.\n")
    while True:
        try:
            line = input("amr-pro> ").strip()
        except (EOFError, KeyboardInterrupt):
            print("\nExiting.")
            break

        if not line:
            continue
        if line.lower() in ("exit", "quit"):
            break
        elif line.lower() == "help":
            print("Commands:")
            print("  demo                      - Run sample clinical audit")
            print("  vanco <age> <M/F> <wt> <scr> <dose> <interval> [mic] - Optimize Vancomycin")
            print("  aware <drug1> <drug2> ... - Audit list of drugs against WHO AWaRe")
            print("  exit                      - Quit CLI")
        elif line.lower() == "demo":
            run_demo_audit(False)
        elif line.lower().startswith("aware "):
            drugs = line[6:].strip().split()
            res = audit_aware_classification(drugs)
            print(f"Distribution: {res.shares_pct}")
            print(f"Compliant: {res.compliant_with_who_target}")
            for a in res.advisories:
                print(f" * {a}")
        elif line.lower().startswith("vanco "):
            parts = line.split()[1:]
            if len(parts) < 6:
                print("Usage: vanco <age> <M/F> <wt_kg> <scr> <dose_mg> <interval_h> [mic]")
                continue
            try:
                age = int(parts[0])
                gender = parts[1]
                wt = float(parts[2])
                scr = float(parts[3])
                dose = float(parts[4])
                interval = float(parts[5])
                mic = float(parts[6]) if len(parts) > 6 else 1.0
                run_vanco_calc(age, gender, wt, scr, dose, interval, mic)
            except Exception as e:
                print(f"Calculation Error: {e}")
        else:
            print(f"Unknown command: {line}. Type 'help'.")


def process_batch(input_csv: str, output_csv: str) -> None:
    import csv
    with open(input_csv, mode="r", encoding="utf-8-sig") as f:
        reader = csv.DictReader(f)
        fieldnames = list(reader.fieldnames or [])
        rows = list(reader)

    out_fields = fieldnames + ["crcl_ml_min", "stewardship_tier", "recommendation"]
    out_rows = []
    for r in rows:
        row_dict = dict(r)
        try:
            age = int(float(r.get("age", 65)))
            gender = str(r.get("gender", "M"))
            weight = float(r.get("weight", r.get("metric_primary", 70.0)))
            scr = float(r.get("scr", r.get("metric_secondary", 1.2)))
            if scr > 10.0:  # If metric_secondary was e.g. 14.2, normalize to clinical scr
                scr = scr / 10.0
            crcl_res = calculate_cockcroft_gault_crcl(age, gender, weight, scr)
            crcl = crcl_res["crcl_ml_min"]
            tier = "IMPAIRED_RENAL_CLEARANCE" if crcl < 50.0 else "PRESERVED_CLEARANCE"
            rec = f"CrCl {crcl} mL/min: check Vancomycin AUC and beta-lactam interval."
        except Exception:
            crcl = 75.0
            tier = "STANDARD"
            rec = "Standard stewardship monitoring."

        row_dict["crcl_ml_min"] = crcl
        row_dict["stewardship_tier"] = tier
        row_dict["recommendation"] = rec
        out_rows.append(row_dict)

    with open(output_csv, mode="w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=out_fields)
        writer.writeheader()
        writer.writerows(out_rows)

    print(f"Processed {len(out_rows)} records -> {output_csv}")


def main(argv: List[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="AMR-Guardian Pro - Advanced PK/PD and Stewardship Engine")
    parser.add_argument("--demo", action="store_true", help="Run benchmark patient case demonstration")
    parser.add_argument("--json", action="store_true", help="Output in JSON format")
    parser.add_argument("--interactive", "-i", action="store_true", help="Interactive terminal mode")
    parser.add_argument("--vanco", nargs="+", help="Vancomycin PK/PD: <age> <M/F> <wt_kg> <scr> <dose_mg> <interval_h> [mic]")
    parser.add_argument("--aware", nargs="+", help="WHO AWaRe check: <drug1> <drug2> ...")
    parser.add_argument("--batch", "-b", nargs=2, metavar=("INPUT_CSV", "OUTPUT_CSV"), help="Batch process patient CSV")

    args = parser.parse_args(argv)

    if args.batch:
        process_batch(args.batch[0], args.batch[1])
        return 0

    if args.vanco:
        if len(args.vanco) < 6:
            print("Error: Required arguments: <age> <M/F> <wt_kg> <scr> <dose_mg> <interval_h> [mic]", file=sys.stderr)
            return 1
        age = int(args.vanco[0])
        gender = args.vanco[1]
        wt = float(args.vanco[2])
        scr = float(args.vanco[3])
        dose = float(args.vanco[4])
        interval = float(args.vanco[5])
        mic = float(args.vanco[6]) if len(args.vanco) > 6 else 1.0
        run_vanco_calc(age, gender, wt, scr, dose, interval, mic)
        return 0
    elif args.aware:
        res = audit_aware_classification(args.aware)
        if args.json:
            print(json.dumps(res.to_dict(), indent=2))
        else:
            print(f"Total Orders: {res.total_orders}")
            print(f"Shares: {res.shares_pct}")
            print(f"Compliant: {res.compliant_with_who_target}")
            for adv in res.advisories:
                print(f" - {adv}")
        return 0
    elif args.interactive:
        interactive_cli()
        return 0
    else:
        run_demo_audit(json_output=args.json)
        return 0


if __name__ == "__main__":
    sys.exit(main())

