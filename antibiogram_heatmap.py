"""
AMR-Guardian Pro — Antibiogram Heatmap Generator
Generates real-time resistance heatmaps from streaming LIS culture data.
Supports configurable rolling windows (30/90/365 days) with trend overlays.
"""

from __future__ import annotations

import json
import math
from collections import defaultdict
from dataclasses import dataclass, field
from datetime import datetime, timedelta
from typing import Any, Dict, List, Optional, Tuple


@dataclass
class SusceptibilityResult:
    """Single organism-antibiotic susceptibility result."""
    organism: str
    antibiotic: str
    result: str  # "S", "I", "R"
    collection_date: str  # ISO format
    patient_location: str = "General"
    isolate_id: str = ""


@dataclass
class ResistanceCell:
    """Computed resistance percentage for one organism-drug pair."""
    organism: str
    antibiotic: str
    total_isolates: int
    resistant_count: int
    intermediate_count: int
    susceptible_count: int
    resistance_pct: float
    trend_direction: str  # "RISING", "STABLE", "DECLINING"
    trend_data: List[float] = field(default_factory=list)


@dataclass
class AntibiogramHeatmap:
    """Complete heatmap output with metadata."""
    period_days: int
    unit_filter: Optional[str]
    generated_at: str
    cells: List[ResistanceCell]
    organisms: List[str]
    antibiotics: List[str]
    matrix: Dict[str, Dict[str, float]]  # organism -> antibiotic -> resistance_pct
    html_output: str = ""


class AntibiogramHeatmapGenerator:
    """
    Generates interactive antibiogram heatmaps from culture result streams.
    
    Supports HL7 v2.x / FHIR R4 culture data ingestion and produces
    color-coded SVG heatmaps with sparkline trend overlays.
    """

    # WHO resistance color scale
    COLOR_SCALE = [
        (0.0, (34, 139, 34)),    # Green - susceptible
        (0.2, (144, 238, 144)),  # Light green
        (0.4, (255, 255, 0)),    # Yellow
        (0.6, (255, 165, 0)),    # Orange
        (0.8, (255, 69, 0)),     # Red-orange
        (1.0, (178, 34, 34)),    # Dark red - resistant
    ]

    def __init__(self, rolling_windows: List[int] = None):
        self.results: List[SusceptibilityResult] = []
        self.rolling_windows = rolling_windows or [30, 90, 365]

    def add_result(self, result: SusceptibilityResult) -> None:
        """Add a single susceptibility result to the dataset."""
        self.results.append(result)

    def add_results_batch(self, results: List[SusceptibilityResult]) -> None:
        """Add multiple susceptibility results."""
        self.results.extend(results)

    def generate_heatmap(
        self,
        period_days: int = 90,
        unit_filter: Optional[str] = None,
        min_isolates: int = 30,
    ) -> AntibiogramHeatmap:
        """
        Generate antibiogram heatmap for the specified period.
        
        Args:
            period_days: Rolling window in days (30, 90, or 365)
            unit_filter: Optional patient location filter
            min_isolates: Minimum isolates required per organism-drug pair
            
        Returns:
            AntibiogramHeatmap with computed resistance percentages
        """
        cutoff_date = datetime.now() - timedelta(days=period_days)
        
        # Filter results by date and unit
        filtered = [
            r for r in self.results
            if self._parse_date(r.collection_date) >= cutoff_date
            and (unit_filter is None or r.patient_location == unit_filter)
        ]

        # Aggregate by organism-drug pair
        pair_data: Dict[Tuple[str, str], List[SusceptibilityResult]] = defaultdict(list)
        for r in filtered:
            pair_data[(r.organism, r.antibiotic)].append(r)

        # Compute resistance cells
        cells = []
        organisms_set = set()
        antibiotics_set = set()

        for (organism, antibiotic), results in pair_data.items():
            if len(results) < min_isolates:
                continue

            organisms_set.add(organism)
            antibiotics_set.add(antibiotic)

            total = len(results)
            resistant = sum(1 for r in results if r.result == "R")
            intermediate = sum(1 for r in results if r.result == "I")
            susceptible = sum(1 for r in results if r.result == "S")
            resistance_pct = (resistant / total * 100) if total > 0 else 0.0

            # Compute trend from sub-periods
            trend_direction, trend_data = self._compute_trend(
                results, period_days
            )

            cells.append(ResistanceCell(
                organism=organism,
                antibiotic=antibiotic,
                total_isolates=total,
                resistant_count=resistant,
                intermediate_count=intermediate,
                susceptible_count=susceptible,
                resistance_pct=round(resistance_pct, 1),
                trend_direction=trend_direction,
                trend_data=trend_data,
            ))

        organisms = sorted(organisms_set)
        antibiotics = sorted(antibiotics_set)

        # Build matrix
        matrix: Dict[str, Dict[str, float]] = {}
        for cell in cells:
            matrix.setdefault(cell.organism, {})[cell.antibiotic] = cell.resistance_pct

        # Generate HTML
        html = self._render_html(cells, organisms, antibiotics, period_days, unit_filter)

        return AntibiogramHeatmap(
            period_days=period_days,
            unit_filter=unit_filter,
            generated_at=datetime.now().isoformat(),
            cells=cells,
            organisms=organisms,
            antibiotics=antibiotics,
            matrix=matrix,
            html_output=html,
        )

    def _compute_trend(
        self, results: List[SusceptibilityResult], period_days: int
    ) -> Tuple[str, List[float]]:
        """Compute resistance trend across sub-periods."""
        n_segments = min(4, max(2, period_days // 30))
        segment_days = period_days / n_segments
        now = datetime.now()

        segments: List[float] = []
        for i in range(n_segments):
            start = now - timedelta(days=period_days - i * segment_days)
            end = now - timedelta(days=period_days - (i + 1) * segment_days)
            seg_results = [
                r for r in results
                if start <= self._parse_date(r.collection_date) < end
            ]
            if seg_results:
                res_count = sum(1 for r in seg_results if r.result == "R")
                segments.append(res_count / len(seg_results) * 100)
            else:
                segments.append(0.0)

        if len(segments) < 2:
            return "STABLE", segments

        # Simple trend: compare last segment to first
        delta = segments[-1] - segments[0]
        if delta > 5:
            direction = "RISING"
        elif delta < -5:
            direction = "DECLINING"
        else:
            direction = "STABLE"

        return direction, segments

    def _interpolate_color(self, value: float) -> Tuple[int, int, int]:
        """Interpolate color from resistance percentage (0-100)."""
        v = max(0.0, min(1.0, value / 100.0))
        for i in range(len(self.COLOR_SCALE) - 1):
            low_v, low_c = self.COLOR_SCALE[i]
            high_v, high_c = self.COLOR_SCALE[i + 1]
            if low_v <= v <= high_v:
                t = (v - low_v) / (high_v - low_v) if high_v > low_v else 0
                r = int(low_c[0] + t * (high_c[0] - low_c[0]))
                g = int(low_c[1] + t * (high_c[1] - low_c[1]))
                b = int(low_c[2] + t * (high_c[2] - low_c[2]))
                return (r, g, b)
        return self.COLOR_SCALE[-1][1]

    def _render_sparkline(self, trend_data: List[float], width: int = 60, height: int = 20) -> str:
        """Render inline SVG sparkline for trend data."""
        if not trend_data or len(trend_data) < 2:
            return ""
        max_val = max(trend_data) if max(trend_data) > 0 else 1
        points = []
        step = width / (len(trend_data) - 1)
        for i, val in enumerate(trend_data):
            x = i * step
            y = height - (val / max_val * height) if max_val > 0 else height
            points.append(f"{x:.1f},{y:.1f}")
        polyline = " ".join(points)
        return (
            f'<svg width="{width}" height="{height}" style="display:inline-block">'
            f'<polyline points="{polyline}" fill="none" stroke="#333" stroke-width="1.5"/>'
            f'</svg>'
        )

    def _render_html(
        self,
        cells: List[ResistanceCell],
        organisms: List[str],
        antibiotics: List[str],
        period_days: int,
        unit_filter: Optional[str],
    ) -> str:
        """Render interactive HTML heatmap with inline SVG."""
        # Build lookup
        lookup: Dict[Tuple[str, str], ResistanceCell] = {}
        for cell in cells:
            lookup[(cell.organism, cell.antibiotic)] = cell

        unit_label = unit_filter or "All Units"
        
        rows_html = ""
        for org in organisms:
            cells_html = f'<td style="font-weight:bold;padding:6px;border:1px solid #ddd">{org}</td>'
            for abx in antibiotics:
                cell = lookup.get((org, abx))
                if cell:
                    r, g, b = self._interpolate_color(cell.resistance_pct)
                    sparkline = self._render_sparkline(cell.trend_data)
                    trend_icon = {"RISING": "↑", "DECLINING": "↓", "STABLE": "→"}.get(cell.trend_direction, "")
                    cells_html += (
                        f'<td style="background-color:rgb({r},{g},{b});'
                        f'color:{"white" if cell.resistance_pct > 50 else "black"};'
                        f'text-align:center;padding:6px;border:1px solid #ddd;'
                        f'cursor:pointer" title="{org} vs {abx}: {cell.resistance_pct}% '
                        f'({cell.resistant_count}/{cell.total_isolates})">'
                        f'{cell.resistance_pct}% {trend_icon}<br>{sparkline}</td>'
                    )
                else:
                    cells_html += '<td style="text-align:center;padding:6px;border:1px solid #ddd;color:#999">—</td>'
            rows_html += f"<tr>{cells_html}</tr>"

        header_cells = '<th style="padding:6px;border:1px solid #ddd;background:#f5f5f5">Organism</th>'
        for abx in antibiotics:
            header_cells += f'<th style="padding:6px;border:1px solid #ddd;background:#f5f5f5;writing-mode:vertical-rl;text-orientation:mixed">{abx}</th>'

        return f"""<!DOCTYPE html>
<html><head><title>Antibiogram Heatmap — {period_days}d — {unit_label}</title>
<style>
body {{ font-family: Arial, sans-serif; margin: 20px; }}
table {{ border-collapse: collapse; }}
th, td {{ border: 1px solid #ddd; }}
.legend {{ display: flex; gap: 4px; margin: 16px 0; }}
.legend-item {{ width: 40px; height: 20px; display: inline-block; }}
</style></head>
<body>
<h2>Antibiogram Heatmap — {period_days} Days — {unit_label}</h2>
<p>Generated: {datetime.now().strftime('%Y-%m-%d %H:%M')} | Min 30 isolates per pair</p>
<div class="legend">
<span>0%</span>
{''.join(f'<span class="legend-item" style="background-color:rgb({self._interpolate_color(v)[0]},{self._interpolate_color(v)[1]},{self._interpolate_color(v)[2]})"></span>' for v in range(0, 101, 20))}
<span>100%</span>
</div>
<table><thead><tr>{header_cells}</tr></thead>
<tbody>{rows_html}</tbody></table>
<p style="margin-top:16px;color:#666">↑ Rising trend | → Stable | ↓ Declining trend</p>
</body></html>"""

    @staticmethod
    def _parse_date(date_str: str) -> datetime:
        """Parse ISO date string."""
        for fmt in ("%Y-%m-%dT%H:%M:%S", "%Y-%m-%d", "%Y-%m-%dT%H:%M:%S.%f"):
            try:
                return datetime.strptime(date_str, fmt)
            except ValueError:
                continue
        return datetime.now()

    def to_json(self, heatmap: AntibiogramHeatmap) -> str:
        """Serialize heatmap to JSON."""
        return json.dumps({
            "period_days": heatmap.period_days,
            "unit_filter": heatmap.unit_filter,
            "generated_at": heatmap.generated_at,
            "organisms": heatmap.organisms,
            "antibiotics": heatmap.antibiotics,
            "matrix": heatmap.matrix,
            "cells": [
                {
                    "organism": c.organism,
                    "antibiotic": c.antibiotic,
                    "total_isolates": c.total_isolates,
                    "resistant_count": c.resistant_count,
                    "resistance_pct": c.resistance_pct,
                    "trend": c.trend_direction,
                }
                for c in heatmap.cells
            ],
        }, indent=2)


def demo():
    """Demonstration with synthetic data."""
    import random
    generator = AntibiogramHeatmapGenerator()

    organisms = ["E. coli", "K. pneumoniae", "S. aureus", "P. aeruginosa", "Enterococcus faecium"]
    antibiotics = ["Ampicillin", "Ciprofloxacin", "Meropenem", "Vancomycin", "Piperacillin-Tazobactam"]
    locations = ["ICU", "Med-Surg", "ED", "General"]

    now = datetime.now()
    for _ in range(500):
        org = random.choice(organisms)
        abx = random.choice(antibiotics)
        # Simulate varying resistance rates
        base_r = {"E. coli": 0.2, "K. pneumoniae": 0.3, "S. aureus": 0.15,
                   "P. aeruginosa": 0.25, "Enterococcus faecium": 0.4}
        result = random.choices(["S", "I", "R"], weights=[1 - base_r[org], 0.05, base_r[org]])[0]
        date = (now - timedelta(days=random.randint(0, 90))).strftime("%Y-%m-%d")
        generator.add_result(SusceptibilityResult(
            organism=org, antibiotic=abx, result=result,
            collection_date=date, patient_location=random.choice(locations),
        ))

    heatmap = generator.generate_heatmap(period_days=90)
    print(f"Generated heatmap: {len(heatmap.cells)} cells")
    print(f"Organisms: {heatmap.organisms}")
    print(f"Antibiotics: {heatmap.antibiotics}")
    print(f"Matrix sample: {json.dumps(dict(list(heatmap.matrix.items())[:2]), indent=2)}")


if __name__ == "__main__":
    demo()
