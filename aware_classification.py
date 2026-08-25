"""
AMR-Guardian Pro — WHO AWaRe Classification Integration
Categorizes antimicrobial orders by WHO AWaRe (Access/Watch/Restricted) classification.
Generates alerts for inappropriate prescribing patterns.
"""

from __future__ import annotations

import json
from collections import defaultdict
from dataclasses import dataclass, field
from datetime import datetime, timedelta
from enum import Enum
from typing import Any, Dict, List, Optional, Tuple


class AWaReCategory(str, Enum):
    ACCESS = "Access"
    WATCH = "Watch"
    RESTRICTED = "Restricted"
    NOT_RECOMMENDED = "Not Recommended"


class AlertSeverity(str, Enum):
    INFO = "INFO"
    WARNING = "WARNING"
    CRITICAL = "CRITICAL"


@dataclass
class AwaReDrugEntry:
    """Single drug entry in the AWaRe database."""
    drug_name: str
    category: AWaReCategory
    atc_code: str
    therapeutic_group: str
    notes: str = ""


@dataclass
class AntimicrobialOrder:
    """An antimicrobial medication order."""
    order_id: str
    drug_name: str
    dose_mg: float
    route: str  # "IV", "PO", "IM"
    indication: str = ""
    patient_location: str = "General"
    order_date: str = ""  # ISO format
    prescriber_id: str = ""


@dataclass
class AwaReClassificationResult:
    """Result of classifying a single order."""
    order_id: str
    drug_name: str
    normalized_name: str
    category: AWaReCategory
    therapeutic_group: str
    atc_code: str
    alert: Optional[str] = None
    alert_severity: Optional[AlertSeverity] = None


@dataclass
class AwaReMetrics:
    """Institutional AWaRe prescribing metrics."""
    period_days: int
    total_orders: int
    access_count: int
    watch_count: int
    restricted_count: int
    not_recommended_count: int
    access_pct: float
    watch_pct: float
    restricted_pct: float
    who_benchmark_met: bool
    alerts: List[Dict[str, str]]
    unit_breakdown: Dict[str, Dict[str, float]]
    generated_at: str


# ── WHO AWaRe 2023 Database ──────────────────────────────────────────

AWARE_DB: Dict[str, AwaReDrugEntry] = {}

def _populate_aware_db():
    """Populate the AWaRe database with WHO 2023 classifications."""
    access_drugs = [
        ("Amoxicillin", "J01CA04", "Beta-lactam"),
        ("Amoxicillin-Clavulanate", "J01CR02", "Beta-lactam"),
        ("Ampicillin", "J01CA01", "Beta-lactam"),
        ("Azithromycin", "J01FA10", "Macrolide"),
        ("Cefalexin", "J01DB01", "Cephalosporin 1st"),
        ("Cefazolin", "J01DB04", "Cephalosporin 1st"),
        ("Ciprofloxacin", "J01MA02", "Fluoroquinolone"),
        ("Clindamycin", "J01FF01", "Lincosamide"),
        ("Cloxacillin", "J01CF02", "Beta-lactam"),
        ("Doxycycline", "J01AA02", "Tetracycline"),
        ("Erythromycin", "J01FA01", "Macrolide"),
        ("Metronidazole", "J01XD01", "Nitroimidazole"),
        ("Nitrofurantoin", "J01XE01", "Nitrofuran"),
        ("Penicillin G", "J01CE01", "Penicillin"),
        ("Penicillin V", "J01CE02", "Penicillin"),
        ("Sulfamethoxazole-Trimethoprim", "J01EE01", "Sulfonamide"),
        ("Trimethoprim", "J01EA01", "Diaminopyrimidine"),
    ]

    watch_drugs = [
        ("Amikacin", "J01GB06", "Aminoglycoside"),
        ("Amphotericin B", "J02AA01", "Antifungal"),
        ("Aztreonam", "J01DF01", "Beta-lactam"),
        ("Cefepime", "J01DE01", "Cephalosporin 4th"),
        ("Cefotaxime", "J01DD01", "Cephalosporin 3rd"),
        ("Ceftriaxone", "J01DD04", "Cephalosporin 3rd"),
        ("Cefuroxime", "J01DC02", "Cephalosporin 2nd"),
        ("Chloramphenicol", "J01BA01", "Amphenicol"),
        ("Fluconazole", "J02AC01", "Antifungal"),
        ("Gentamicin", "J01GB03", "Aminoglycoside"),
        ("Imipenem-Cilastatin", "J01DH51", "Carbapenem"),
        ("Levofloxacin", "J01MA12", "Fluoroquinolone"),
        ("Linezolid", "J01XX08", "Oxazolidinone"),
        ("Meropenem", "J01DH02", "Carbapenem"),
        ("Moxifloxacin", "J01MA14", "Fluoroquinolone"),
        ("Piperacillin-Tazobactam", "J01CR05", "Beta-lactam"),
        ("Tobramycin", "J01GB01", "Aminoglycoside"),
        ("Vancomycin", "J01XA01", "Glycopeptide"),
        ("Voriconazole", "J02AC03", "Antifungal"),
    ]

    restricted_drugs = [
        ("Caspofungin", "J02AX04", "Echinocandin"),
        ("Colistin", "J01XB01", "Polymyxin"),
        ("Daptomycin", "J01XX09", "Lipopeptide"),
        ("Fosfomycin", "J01XX01", "Phosphonic acid"),
        ("Micafungin", "J02AX05", "Echinocandin"),
        ("Polymyxin B", "J01XB02", "Polymyxin"),
        ("Tedizolid", "J01XX11", "Oxazolidinone"),
        ("Tigecycline", "J01AA12", "Glycylcycline"),
    ]

    for name, atc, group in access_drugs:
        key = name.lower().replace("-", " ").replace(" ", "_")
        AWARE_DB[key] = AwaReDrugEntry(name, AWaReCategory.ACCESS, atc, group)

    for name, atc, group in watch_drugs:
        key = name.lower().replace("-", " ").replace(" ", "_")
        AWARE_DB[key] = AwaReDrugEntry(name, AWaReCategory.WATCH, atc, group)

    for name, atc, group in restricted_drugs:
        key = name.lower().replace("-", " ").replace(" ", "_")
        AWARE_DB[key] = AwaReDrugEntry(name, AWaReCategory.RESTRICTED, atc, group)

_populate_aware_db()


class AwaReClassifier:
    """
    Classifies antimicrobial orders by WHO AWaRe category and generates
    prescribing metrics with WHO benchmark alerts.
    
    WHO Benchmarks:
    - Access group: >60% of total use (target)
    - Watch group: 20-40% of total use (acceptable range)
    - Restricted group: <5% of total use (target)
    """

    # WHO benchmark thresholds
    ACCESS_MIN_PCT = 60.0
    WATCH_MIN_PCT = 20.0
    WATCH_MAX_PCT = 40.0
    RESTRICTED_MAX_PCT = 5.0

    def __init__(self, aware_db: Optional[Dict[str, AwaReDrugEntry]] = None):
        self.db = aware_db or AWARE_DB
        self.orders: List[AntimicrobialOrder] = []

    def add_order(self, order: AntimicrobialOrder) -> None:
        """Add an antimicrobial order."""
        self.orders.append(order)

    def add_orders_batch(self, orders: List[AntimicrobialOrder]) -> None:
        """Add multiple orders."""
        self.orders.extend(orders)

    def _normalize_drug_name(self, name: str) -> str:
        """Normalize drug name for lookup."""
        return name.lower().strip().replace("-", " ").replace(" ", "_")

    def classify_order(self, order: AntimicrobialOrder) -> AwaReClassificationResult:
        """Classify a single antimicrobial order."""
        normalized = self._normalize_drug_name(order.drug_name)
        entry = self.db.get(normalized)

        if not entry:
            # Try partial matching
            for key, val in self.db.items():
                if normalized in key or key in normalized:
                    entry = val
                    break

        if not entry:
            return AwaReClassificationResult(
                order_id=order.order_id,
                drug_name=order.drug_name,
                normalized_name=normalized,
                category=AWaReCategory.NOT_RECOMMENDED,
                therapeutic_group="Unknown",
                atc_code="",
                alert=f"Drug '{order.drug_name}' not found in AWaRe database",
                alert_severity=AlertSeverity.WARNING,
            )

        alert = None
        severity = None

        # Check for restricted agent without documented indication
        if entry.category == AWaReCategory.RESTRICTED and not order.indication:
            alert = f"Restricted agent '{entry.drug_name}' used without documented indication"
            severity = AlertSeverity.CRITICAL

        return AwaReClassificationResult(
            order_id=order.order_id,
            drug_name=order.drug_name,
            normalized_name=entry.drug_name,
            category=entry.category,
            therapeutic_group=entry.therapeutic_group,
            atc_code=entry.atc_code,
            alert=alert,
            alert_severity=severity,
        )

    def compute_metrics(
        self,
        period_days: int = 90,
        unit_filter: Optional[str] = None,
    ) -> AwaReMetrics:
        """
        Compute institutional AWaRe prescribing metrics.
        
        Args:
            period_days: Analysis period in days
            unit_filter: Optional unit/location filter
            
        Returns:
            AwaReMetrics with category percentages and alerts
        """
        cutoff = datetime.now() - timedelta(days=period_days)

        filtered = [
            o for o in self.orders
            if self._parse_date(o.order_date) >= cutoff
            and (unit_filter is None or o.patient_location == unit_filter)
        ]

        total = len(filtered)
        if total == 0:
            return AwaReMetrics(
                period_days=period_days, total_orders=0,
                access_count=0, watch_count=0, restricted_count=0,
                not_recommended_count=0, access_pct=0.0, watch_pct=0.0,
                restricted_pct=0.0, who_benchmark_met=True,
                alerts=[], unit_breakdown={}, generated_at=datetime.now().isoformat(),
            )

        counts: Dict[AWaReCategory, int] = defaultdict(int)
        unit_counts: Dict[str, Dict[AWaReCategory, int]] = defaultdict(lambda: defaultdict(int))
        alerts: List[Dict[str, str]] = []

        for order in filtered:
            result = self.classify_order(order)
            counts[result.category] += 1
            unit_counts[order.patient_location][result.category] += 1

            if result.alert:
                alerts.append({
                    "order_id": result.order_id,
                    "drug": result.drug_name,
                    "category": result.category.value,
                    "alert": result.alert,
                    "severity": result.alert_severity.value if result.alert_severity else "INFO",
                })

        access_pct = counts[AWaReCategory.ACCESS] / total * 100
        watch_pct = counts[AWaReCategory.WATCH] / total * 100
        restricted_pct = counts[AWaReCategory.RESTRICTED] / total * 100

        # WHO benchmark checks
        who_met = True
        if access_pct < self.ACCESS_MIN_PCT:
            alerts.append({
                "type": "WHO_BENCHMARK",
                "metric": "Access group",
                "actual": f"{access_pct:.1f}%",
                "target": f">{self.ACCESS_MIN_PCT}%",
                "severity": "WARNING",
            })
            who_met = False

        if watch_pct > self.WATCH_MAX_PCT:
            alerts.append({
                "type": "WHO_BENCHMARK",
                "metric": "Watch group",
                "actual": f"{watch_pct:.1f}%",
                "target": f"<{self.WATCH_MAX_PCT}%",
                "severity": "WARNING",
            })
            who_met = False

        if restricted_pct > self.RESTRICTED_MAX_PCT:
            alerts.append({
                "type": "WHO_BENCHMARK",
                "metric": "Restricted group",
                "actual": f"{restricted_pct:.1f}%",
                "target": f"<{self.RESTRICTED_MAX_PCT}%",
                "severity": "CRITICAL",
            })
            who_met = False

        # Unit breakdown
        unit_breakdown: Dict[str, Dict[str, float]] = {}
        for unit, cat_counts in unit_counts.items():
            unit_total = sum(cat_counts.values())
            if unit_total > 0:
                unit_breakdown[unit] = {
                    "access_pct": round(cat_counts[AWaReCategory.ACCESS] / unit_total * 100, 1),
                    "watch_pct": round(cat_counts[AWaReCategory.WATCH] / unit_total * 100, 1),
                    "restricted_pct": round(cat_counts[AWaReCategory.RESTRICTED] / unit_total * 100, 1),
                    "total_orders": unit_total,
                }

        return AwaReMetrics(
            period_days=period_days,
            total_orders=total,
            access_count=counts[AWaReCategory.ACCESS],
            watch_count=counts[AWaReCategory.WATCH],
            restricted_count=counts[AWaReCategory.RESTRICTED],
            not_recommended_count=counts[AWaReCategory.NOT_RECOMMENDED],
            access_pct=round(access_pct, 1),
            watch_pct=round(watch_pct, 1),
            restricted_pct=round(restricted_pct, 1),
            who_benchmark_met=who_met,
            alerts=alerts,
            unit_breakdown=unit_breakdown,
            generated_at=datetime.now().isoformat(),
        )

    @staticmethod
    def _parse_date(date_str: str) -> datetime:
        for fmt in ("%Y-%m-%dT%H:%M:%S", "%Y-%m-%d", "%Y-%m-%dT%H:%M:%S.%f"):
            try:
                return datetime.strptime(date_str, fmt)
            except ValueError:
                continue
        return datetime.now()

    def to_json(self, metrics: AwaReMetrics) -> str:
        """Serialize metrics to JSON."""
        return json.dumps({
            "period_days": metrics.period_days,
            "total_orders": metrics.total_orders,
            "access_pct": metrics.access_pct,
            "watch_pct": metrics.watch_pct,
            "restricted_pct": metrics.restricted_pct,
            "who_benchmark_met": metrics.who_benchmark_met,
            "alerts": metrics.alerts,
            "unit_breakdown": metrics.unit_breakdown,
            "generated_at": metrics.generated_at,
        }, indent=2)


def demo():
    """Demonstration with synthetic orders."""
    import random
    classifier = AwaReClassifier()

    drugs = list(AWARE_DB.keys())
    now = datetime.now()

    for i in range(200):
        drug_key = random.choice(drugs)
        entry = AWARE_DB[drug_key]
        order = AntimicrobialOrder(
            order_id=f"ORD-{i:04d}",
            drug_name=entry.drug_name,
            dose_mg=random.choice([250, 500, 750, 1000]),
            route=random.choice(["IV", "PO"]),
            indication=random.choice(["UTI", "Pneumonia", "Cellulitis", ""]),
            patient_location=random.choice(["ICU", "Med-Surg", "ED"]),
            order_date=(now - timedelta(days=random.randint(0, 90))).strftime("%Y-%m-%d"),
        )
        classifier.add_order(order)

    metrics = classifier.compute_metrics(period_days=90)
    print(f"Total orders: {metrics.total_orders}")
    print(f"Access: {metrics.access_pct}% | Watch: {metrics.watch_pct}% | Restricted: {metrics.restricted_pct}%")
    print(f"WHO benchmark met: {metrics.who_benchmark_met}")
    print(f"Alerts: {len(metrics.alerts)}")


if __name__ == "__main__":
    demo()
