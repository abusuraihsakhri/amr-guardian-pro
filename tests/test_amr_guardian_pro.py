#!/usr/bin/env python3
"""
Comprehensive Unit Test Suite for AMR-Guardian Pro.

Tests:
1. Cockcroft-Gault CrCl with Devine IBW and Adjusted Body Weight.
2. Vancomycin AUC24/MIC (Population Matzke & Paired Peak/Trough Models).
3. Beta-Lactam %fT>MIC & Continuous Infusion Rate Solver.
4. Extended-Interval Aminoglycoside Cmax/MIC Optimization.
5. WHO AWaRe Classification Auditing & Benchmark Thresholds.
6. Cumulative Antibiogram Matrix & 90% Empiric Safety Scoring.
7. PRORATA Procalcitonin Biomarker Protocol & Rebound Alerts.
8. AMRGuardianProDirector Full Clinical Case Orchestration.
"""

import unittest
from amr_guardian_pro import (
    AMRGuardianProDirector,
    AntibiogramAnalytics,
    AWaReCategory,
    PatientPK,
    RenalFunctionCategory,
    audit_aware_classification,
    calculate_cockcroft_gault_crcl,
    calculate_dosing_weight,
    calculate_ideal_body_weight,
    calculate_matzke_kel,
    evaluate_prorata_pct_protocol,
    optimize_aminoglycoside_extended_interval,
    optimize_beta_lactam,
    optimize_vancomycin_auc,
)


class TestRenalCalculations(unittest.TestCase):
    def test_devine_ibw_male(self):
        # Male 5 ft 10 in (70 inches) -> 50 + 2.3 * 10 = 73.0 kg
        ibw = calculate_ideal_body_weight("Male", 177.8)
        self.assertAlmostEqual(ibw, 73.0, delta=0.1)

    def test_devine_ibw_female(self):
        # Female 5 ft 5 in (65 inches) -> 45.5 + 2.3 * 5 = 57.0 kg
        ibw = calculate_ideal_body_weight("Female", 165.1)
        self.assertAlmostEqual(ibw, 57.0, delta=0.1)

    def test_dosing_weight_obese_vs_non_obese(self):
        ibw = 60.0
        wt_normal = 65.0
        wt_obese = 100.0  # > 1.2 * 60 = 72

        dw_norm, adj_norm = calculate_dosing_weight(wt_normal, ibw)
        self.assertEqual(dw_norm, 65.0)
        self.assertFalse(adj_norm)

        dw_obese, adj_obese = calculate_dosing_weight(wt_obese, ibw)
        # 60 + 0.4 * (100 - 60) = 76.0 kg
        self.assertEqual(dw_obese, 76.0)
        self.assertTrue(adj_obese)

    def test_cockcroft_gault_normal(self):
        p = PatientPK("P1", age_years=40, gender="Male", weight_kg=70.0, height_cm=175.0, serum_creatinine_mg_dl=1.0)
        res = calculate_cockcroft_gault_crcl(p)
        # (140-40)*70 / 72 = 97.2 mL/min
        self.assertAlmostEqual(res["crcl_ml_min"], 97.2, delta=0.5)
        self.assertEqual(res["stage"], RenalFunctionCategory.NORMAL.value)

    def test_cockcroft_gault_female_and_impaired(self):
        p = PatientPK("P2", age_years=75, gender="Female", weight_kg=60.0, height_cm=160.0, serum_creatinine_mg_dl=2.0)
        res = calculate_cockcroft_gault_crcl(p)
        # CrCl = (140-75)*53.4 / (72*2) * 0.85 = 20.4 mL/min
        self.assertTrue(res["crcl_ml_min"] < 30.0)
        self.assertEqual(res["stage"], RenalFunctionCategory.SEVERE.value)

    def test_invalid_patient_pk_raises(self):
        p = PatientPK("P_ERR", age_years=-5, gender="Male", weight_kg=70.0, height_cm=175.0, serum_creatinine_mg_dl=1.0)
        with self.assertRaises(ValueError):
            calculate_cockcroft_gault_crcl(p)


class TestVancomycinPKPD(unittest.TestCase):
    def test_vanco_population_in_target(self):
        p = PatientPK("P_V1", age_years=50, gender="Male", weight_kg=75.0, height_cm=175.0, serum_creatinine_mg_dl=1.0)
        plan = optimize_vancomycin_auc(p, dose_mg=1250.0, interval_hours=12.0, mic_mg_l=1.0)
        self.assertTrue(300.0 < plan.auc24_mg_h_l < 700.0)
        self.assertTrue(plan.clearance_l_hr > 0)
        self.assertTrue(plan.recommended_daily_dose_mg > 0)

    def test_vanco_paired_peak_trough(self):
        p = PatientPK("P_V2", age_years=50, gender="Male", weight_kg=75.0, height_cm=175.0, serum_creatinine_mg_dl=1.0)
        # Measured peak 30 mg/L, trough 10 mg/L over 10 hours
        # kel = ln(30/10)/10 = 1.0986 / 10 = 0.10986 /hr
        plan = optimize_vancomycin_auc(
            p, dose_mg=1000.0, interval_hours=12.0, mic_mg_l=1.0,
            measured_peak_mg_l=30.0, measured_trough_mg_l=10.0, peak_trough_dt_hours=10.0
        )
        self.assertAlmostEqual(plan.kel_per_hr, 0.10986, delta=0.001)

    def test_vanco_invalid_peak_trough_raises(self):
        p = PatientPK("P_V3", age_years=50, gender="Male", weight_kg=75.0, height_cm=175.0, serum_creatinine_mg_dl=1.0)
        with self.assertRaises(ValueError):
            optimize_vancomycin_auc(p, measured_peak_mg_l=10.0, measured_trough_mg_l=15.0, peak_trough_dt_hours=8.0)

    def test_vanco_aki_warning_on_supratherapeutic_dose(self):
        p = PatientPK("P_V4", age_years=70, gender="Female", weight_kg=55.0, height_cm=155.0, serum_creatinine_mg_dl=2.5)
        # Giving 2000mg q8h in severe renal failure
        plan = optimize_vancomycin_auc(p, dose_mg=2000.0, interval_hours=8.0, mic_mg_l=1.0)
        self.assertTrue(plan.aki_risk_warning)


class TestBetaLactamPKPD(unittest.TestCase):
    def test_beta_lactam_time_dependent_attainment(self):
        p = PatientPK("P_BL", age_years=45, gender="Male", weight_kg=80.0, height_cm=180.0, serum_creatinine_mg_dl=0.9)
        plan = optimize_beta_lactam(p, drug_name="Cefepime", dose_mg=2000.0, interval_hours=8.0, mic_mg_l=2.0)
        self.assertTrue(plan.pct_ft_above_mic > 0)
        self.assertTrue(plan.continuous_infusion_rate_mg_hr > 0)
        self.assertTrue(plan.loading_dose_mg > 0)

    def test_beta_lactam_carbapenem_target(self):
        p = PatientPK("P_MERO", age_years=45, gender="Male", weight_kg=80.0, height_cm=180.0, serum_creatinine_mg_dl=0.9)
        plan = optimize_beta_lactam(p, drug_name="Meropenem", dose_mg=1000.0, interval_hours=8.0, mic_mg_l=1.0)
        self.assertEqual(plan.target_threshold_pct, 40.0)


class TestAminoglycosidePKPD(unittest.TestCase):
    def test_gentamicin_extended_interval_hartford(self):
        p = PatientPK("P_AG", age_years=50, gender="Male", weight_kg=70.0, height_cm=175.0, serum_creatinine_mg_dl=1.0)
        plan = optimize_aminoglycoside_extended_interval(p, drug_name="Gentamicin", dose_mg_per_kg=7.0, mic_mg_l=1.0)
        self.assertEqual(plan.interval_hours, 24.0)
        self.assertTrue(plan.target_achieved)
        self.assertTrue(plan.trough_safe)


class TestWHOAWaReAuditing(unittest.TestCase):
    def test_aware_compliant_cohort(self):
        orders = ["amoxicillin", "cefazolin", "metronidazole", "doxycycline", "ceftriaxone"]
        # 4 Access, 1 Watch -> 80% Access >= 60%
        result = audit_aware_classification(orders)
        self.assertTrue(result.compliant_with_who_target)
        self.assertEqual(result.counts[AWaReCategory.ACCESS.value], 4)
        self.assertEqual(result.shares_pct["Access"], 80.0)

    def test_aware_non_compliant_watch_heavy(self):
        orders = ["meropenem", "vancomycin", "ciprofloxacin", "cefepime"]
        # 0 Access, 4 Watch -> 0% Access < 60%
        result = audit_aware_classification(orders)
        self.assertFalse(result.compliant_with_who_target)
        self.assertTrue(any("Access share" in a for a in result.advisories))

    def test_aware_reserve_flagging(self):
        orders = ["colistin", "ceftazidime-avibactam", "amoxicillin"]
        result = audit_aware_classification(orders)
        self.assertEqual(len(result.reserve_orders), 2)
        self.assertIn("colistin", result.reserve_orders)

    def test_aware_empty_orders(self):
        result = audit_aware_classification([])
        self.assertEqual(result.total_orders, 0)
        self.assertTrue(result.compliant_with_who_target)


class TestAntibiogramAnalytics(unittest.TestCase):
    def test_antibiogram_susceptibility_and_empiric_threshold(self):
        ab = AntibiogramAnalytics()
        ab.add_entry("Pseudomonas aeruginosa", "Cefepime", tested=100, susceptible=92)
        ab.add_entry("Pseudomonas aeruginosa", "Ciprofloxacin", tested=100, susceptible=75)

        profile = ab.get_pathogen_profile("Pseudomonas aeruginosa")
        self.assertEqual(len(profile), 2)
        self.assertEqual(profile[0]["drug"], "Cefepime")
        self.assertEqual(profile[0]["pct"], 92.0)
        self.assertTrue(profile[0]["empiric_recommended_90pct"])
        self.assertFalse(profile[1]["empiric_recommended_90pct"])


class TestProcalcitoninProtocol(unittest.TestCase):
    def test_pct_day3_cessation(self):
        # Peak 5.0 on day 1, fell to 0.4 on day 3 (92% fall and < 0.5)
        series = [(1, 5.0), (2, 2.0), (3, 0.4)]
        recs = evaluate_prorata_pct_protocol(series)
        self.assertEqual(len(recs), 3)
        self.assertEqual(recs[2].action_flag, "DISCONTINUE")

    def test_pct_rebound_warning(self):
        # Fall from 5.0 to 1.0 (>30% drop), then rise to 2.5 on day 4
        series = [(1, 5.0), (2, 2.0), (3, 1.0), (4, 2.5)]
        recs = evaluate_prorata_pct_protocol(series)
        self.assertEqual(recs[3].action_flag, "WARNING_REBOUND")

    def test_pct_empty_raises(self):
        with self.assertRaises(ValueError):
            evaluate_prorata_pct_protocol([])


class TestAMRGuardianProDirector(unittest.TestCase):
    def test_full_director_evaluation(self):
        director = AMRGuardianProDirector()
        patient = PatientPK("PT-DIR-01", 65, "Male", 80.0, 175.0, 1.2)
        dossier = director.evaluate_case(
            patient=patient,
            orders=["vancomycin", "meropenem"],
            vanco_dose=1250.0,
            pct_series=[(1, 4.0), (3, 0.3)]
        )
        self.assertEqual(dossier["patient_id"], "PT-DIR-01")
        self.assertIsNotNone(dossier["vancomycin_pkpd"])
        self.assertEqual(len(dossier["pct_recommendations"]), 2)


class TestCLICommands(unittest.TestCase):
    def test_cli_demo_json(self):
        from cli import main
        import io
        from unittest.mock import patch
        with patch("sys.stdout", new=io.StringIO()) as fake_out:
            code = main(["--demo", "--json"])
            self.assertEqual(code, 0)
            self.assertIn("patient_id", fake_out.getvalue())

    def test_cli_aware(self):
        from cli import main
        code = main(["--aware", "amoxicillin", "meropenem", "colistin"])
        self.assertEqual(code, 0)

    def test_cli_batch(self):
        from cli import main
        import os
        import tempfile
        sample_path = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "sample.csv")
        with tempfile.TemporaryDirectory() as tmpdir:
            out_file = os.path.join(tmpdir, "out_batch.csv")
            code = main(["--batch", sample_path, out_file])
            self.assertEqual(code, 0)
            self.assertTrue(os.path.exists(out_file))


if __name__ == "__main__":
    unittest.main()

