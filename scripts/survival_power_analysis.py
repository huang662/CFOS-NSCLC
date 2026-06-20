#!/usr/bin/env python3
"""
survival_power_analysis.py — Survival power analysis for CFOS-NSCLC.

Estimates sample size required to detect a clinically meaningful survival
difference between architecture-supported fusion-positive and fusion-negative
NSCLC patients, given the effect size observed in TCGA analysis (HR=0.77).

Method: Schoenfeld-Freedman formulation for survival analysis sample size.
"""

from __future__ import annotations

import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

warnings.filterwarnings("ignore")

ROOT = Path(__file__).resolve().parents[1]
TABLES = ROOT / "results" / "tables"

TABLES.mkdir(parents=True, exist_ok=True)

# ---------------------------------------------------------------------------
# Observed TCGA parameters
# ---------------------------------------------------------------------------
OBSERVED_HR = 0.766  # precise value from TCGA multivariable Cox (statsmodels PHReg, HR=0.765922)
OBSERVED_EVENT_RATE = 399 / 1011  # events / total N in TCGA LUAD+LUSC
FUSION_POS_PREVALENCE = 40 / 1011  # ~3.96%


def schoenfeld_required_events(hr: float, alpha: float, power: float,
                                pi_pos: float) -> dict:
    """
    Schoenfeld-Freedman formula for required number of events.

    d = (Z_{α/2} + Z_β)² / [π_pos × (1−π_pos) × (ln HR)²]

    Parameters
    ----------
    hr : float
        Hazard ratio (positive vs. negative)
    alpha : float
        Two-sided type I error
    power : float
        Statistical power (1 − β)
    pi_pos : float
        Proportion of subjects in fusion-positive group

    Returns
    -------
    dict with required_events, required_total_n, etc.
    """
    z_alpha = stats.norm.ppf(1 - alpha / 2)
    z_beta = stats.norm.ppf(power)
    log_hr = np.log(hr)

    pi_neg = 1 - pi_pos
    required_events = (z_alpha + z_beta) ** 2 / (pi_pos * pi_neg * log_hr ** 2)

    # Convert events to total N using expected event rate
    required_total = required_events / OBSERVED_EVENT_RATE
    required_pos = required_total * pi_pos

    return {
        "hazard_ratio": hr,
        "alpha": alpha,
        "power": power,
        "pi_pos": pi_pos,
        "required_events": np.ceil(required_events),
        "required_total_n": np.ceil(required_total),
        "required_pos_n": np.ceil(required_pos),
        "z_alpha": z_alpha,
        "z_beta": z_beta,
    }


def main():
    print("=" * 70)
    print("CFOS-NSCLC Survival Power Analysis")
    print("=" * 70)

    print(f"\nObserved TCGA parameters:")
    print(f"  Hazard ratio (architecture-supported pos vs neg): {OBSERVED_HR}")
    print(f"  Event rate: {OBSERVED_EVENT_RATE:.3f} ({int(OBSERVED_EVENT_RATE * 1011)}/1011)")
    print(f"  Fusion-positive prevalence: {FUSION_POS_PREVALENCE:.3%} ({int(FUSION_POS_PREVALENCE * 1011)}/1011)")
    print(f"  Observed Cox p-value: 0.367 (not significant at α=0.05)")

    # Power analysis across scenarios
    results = []

    hr_values = [0.65, 0.70, 0.75, 0.77, 0.80, 0.85]
    power_values = [0.80, 0.90]
    pi_values = [0.04, 0.08, 0.12, 0.20]  # 4% (unselected) to 20% (enriched)

    print(f"\n--- Power Analysis ---")
    print(f"{'HR':>6} {'Power':>6} {'π_pos':>6} {'Events':>8} {'Total N':>8} {'Pos N':>8}")
    print("-" * 52)

    for hr in hr_values:
        for power in power_values:
            for pi_pos in pi_values:
                res = schoenfeld_required_events(hr, alpha=0.05, power=power, pi_pos=pi_pos)
                results.append(res)
                print(f"{hr:>6.2f} {power:>6.0%} {pi_pos:>6.0%} "
                      f"{res['required_events']:>8.0f} {res['required_total_n']:>8.0f} "
                      f"{res['required_pos_n']:>8.0f}")

    # Key finding
    base_case = schoenfeld_required_events(OBSERVED_HR, 0.05, 0.80, FUSION_POS_PREVALENCE)
    print(f"\n--- Key Finding ---")
    print(f"To detect HR={OBSERVED_HR} at α=0.05 with 80% power in an unselected NSCLC cohort:")
    print(f"  Required events: {base_case['required_events']:.0f}")
    print(f"  Required total N: {base_case['required_total_n']:.0f}")
    print(f"  Required fusion-positive N: {base_case['required_pos_n']:.0f}")
    print(f"  Current TCGA fusion-positive N: {int(FUSION_POS_PREVALENCE * 1011)}")
    print(f"  Shortfall: {base_case['required_pos_n'] - FUSION_POS_PREVALENCE * 1011:.0f} fusion-positive patients")

    # For enriched cohort (e.g., never-smokers, young-onset, Asian ethnicity)
    enriched = schoenfeld_required_events(OBSERVED_HR, 0.05, 0.80, 0.12)
    print(f"\nIf enriched to 12% fusion-positive prevalence:")
    print(f"  Required total N: {enriched['required_total_n']:.0f}")
    print(f"  Required fusion-positive N: {enriched['required_pos_n']:.0f}")

    # Save results
    df = pd.DataFrame(results)
    df["notes"] = df.apply(
        lambda r: f"HR={r['hazard_ratio']:.2f}, power={r['power']:.0%}, "
                  f"π_pos={r['pi_pos']:.0%}", axis=1
    )
    out_path = TABLES / "TableS_survival_power_analysis.csv"
    df.to_csv(out_path, index=False)
    print(f"\nResults saved to: {out_path}")
    print("=" * 70)


if __name__ == "__main__":
    main()
