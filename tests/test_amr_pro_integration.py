#!/usr/bin/env python3
"""
Integration and regression test module for AMR Guardian Pro.
"""

import sys
import os
sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..")))

import unittest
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


class TestProIntegration(unittest.TestCase):
    def test_full_pipeline_workflow(self):
        p = PatientPK("PT-INT", 55, "Female", 65.0, 165.0, 1.1)
        director = AMRGuardianProDirector()
        dossier = director.evaluate_case(
            patient=p,
            orders=["vancomycin", "meropenem", "amikacin"],
            vanco_dose=1000.0,
            pct_series=[(1, 4.5), (3, 0.45)]
        )
        self.assertEqual(dossier["patient_id"], "PT-INT")
        self.assertTrue(dossier["renal_clearance"]["crcl_ml_min"] > 0)
        self.assertIn("shares_pct", dossier["aware_audit"])


if __name__ == "__main__":
    unittest.main()
