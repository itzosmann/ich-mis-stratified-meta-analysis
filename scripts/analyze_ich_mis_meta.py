#!/usr/bin/env python3
"""Reproducible DerSimonian-Laird random-effects meta-analysis of supratentorial ICH surgical trials."""

from __future__ import annotations

import csv
import json
import math
from pathlib import Path
from typing import Any

import numpy as np

REPO_ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = REPO_ROOT / "data"


def _parse_int(val: Any) -> int | None:
    s = str(val or "").strip()
    if not s:
        return None
    try:
        return int(float(s))
    except ValueError:
        return None


def compute_random_effects_or(
    studies: list[dict[str, Any]],
    *,
    n_key_int: str,
    n_key_ctrl: str,
    event_key_int: str,
    event_key_ctrl: str,
) -> dict[str, Any] | None:
    """Compute DerSimonian-Laird random-effects pooled OR, 95% CI, Q, I^2, and tau^2."""
    valid_rows: list[dict[str, Any]] = []
    for st in studies:
        n1 = _parse_int(st.get(n_key_int))
        n2 = _parse_int(st.get(n_key_ctrl))
        e1 = _parse_int(st.get(event_key_int))
        e2 = _parse_int(st.get(event_key_ctrl))
        if None in (n1, n2, e1, e2) or n1 <= 0 or n2 <= 0:
            continue
        a, b = float(e1), float(n1 - e1)
        c, d = float(e2), float(n2 - e2)
        if min(a, b, c, d) <= 0:
            a, b, c, d = a + 0.5, b + 0.5, c + 0.5, d + 0.5
        log_or = math.log((a * d) / (b * c))
        var_i = 1.0 / a + 1.0 / b + 1.0 / c + 1.0 / d
        w_fe = 1.0 / var_i
        z_i = log_or / math.sqrt(var_i)
        p_i = math.erfc(abs(z_i) / math.sqrt(2.0))
        valid_rows.append({
            "trial": st["trial_name"],
            "year": st["year"],
            "design": st["study_design"],
            "comparison": f"{st['arm_intervention']} vs {st['arm_control']}",
            "subgroup": st.get("location_subgroup") or "All",
            "events_int": f"{e1}/{n1}",
            "events_ctrl": f"{e2}/{n2}",
            "e1": e1, "n1": n1, "e2": e2, "n2": n2,
            "pct_int": round(100.0 * e1 / n1, 1),
            "pct_ctrl": round(100.0 * e2 / n2, 1),
            "or": round(math.exp(log_or), 3),
            "ci_low": round(math.exp(log_or - 1.96 * math.sqrt(var_i)), 3),
            "ci_high": round(math.exp(log_or + 1.96 * math.sqrt(var_i)), 3),
            "p_value": p_i,
            "log_or": log_or,
            "var_i": var_i,
            "w_fe": w_fe,
        })

    if not valid_rows:
        return None

    k = len(valid_rows)
    w_fe = np.array([r["w_fe"] for r in valid_rows], dtype=np.float64)
    y = np.array([r["log_or"] for r in valid_rows], dtype=np.float64)
    theta_fe = float(np.sum(w_fe * y) / np.sum(w_fe))
    q_stat = float(np.sum(w_fe * ((y - theta_fe) ** 2)))
    df = max(k - 1, 1)
    c_denom = float(np.sum(w_fe) - np.sum(w_fe**2) / np.sum(w_fe)) if k > 1 else 1.0
    tau2 = max(0.0, (q_stat - df) / c_denom) if (k > 1 and c_denom > 0) else 0.0
    i2 = max(0.0, 100.0 * (q_stat - df) / q_stat) if (k > 1 and q_stat > df and q_stat > 0) else 0.0

    w_re = 1.0 / (np.array([r["var_i"] for r in valid_rows], dtype=np.float64) + tau2)
    theta_re = float(np.sum(w_re * y) / np.sum(w_re))
    se_re = math.sqrt(1.0 / float(np.sum(w_re)))
    p_val = math.erfc(abs(theta_re / se_re) / math.sqrt(2.0))
    for idx, r in enumerate(valid_rows):
        r["weight_pct"] = round(100.0 * float(w_re[idx] / np.sum(w_re)), 1)

    return {
        "k": k,
        "pooled_or": round(math.exp(theta_re), 3),
        "ci_low": round(math.exp(theta_re - 1.96 * se_re), 3),
        "ci_high": round(math.exp(theta_re + 1.96 * se_re), 3),
        "p_value": p_val,
        "q_stat": round(q_stat, 2),
        "i2_pct": round(i2, 1),
        "tau2": round(tau2, 4),
        "studies": valid_rows,
    }


def compute_exact_2x2_or(e1: int, n1: int, e2: int, n2: int, label: str) -> dict[str, Any]:
    """Compute single-stratum 2x2 OR (95% CI) and two-sided Wald z p-value."""
    a, b, c, d = float(e1), float(n1 - e1), float(e2), float(n2 - e2)
    if min(a, b, c, d) <= 0:
        a, b, c, d = a + 0.5, b + 0.5, c + 0.5, d + 0.5
    log_or = math.log((a * d) / (b * c))
    se = math.sqrt(1.0 / a + 1.0 / b + 1.0 / c + 1.0 / d)
    p_val = math.erfc(abs(log_or / se) / math.sqrt(2.0))
    return {
        "label": label,
        "e1": e1, "n1": n1, "pct1": round(100.0 * e1 / n1, 1),
        "e2": e2, "n2": n2, "pct2": round(100.0 * e2 / n2, 1),
        "or": round(math.exp(log_or), 3),
        "ci_low": round(math.exp(log_or - 1.96 * se), 3),
        "ci_high": round(math.exp(log_or + 1.96 * se), 3),
        "p_value": p_val,
    }


def fmt_p(p: float) -> str:
    """Format p-value cleanly."""
    if p < 0.0001:
        return "<0.0001"
    if p < 0.001:
        return f"{p:.4f}"
    return f"{p:.3f}"


def main() -> int:
    with (DATA_DIR / "extraction_sheet.csv").open("r", encoding="utf-8") as fh:
        all_rows = list(csv.DictReader(fh))

    verified = [r for r in all_rows if str(r.get("primary_full_text_verified") or "").strip().upper() == "YES"]
    mis_vs_cran = [r for r in verified if r.get("comparison_group") == "MIS_vs_Craniotomy"]
    surg_vs_med = [r for r in verified if r.get("comparison_group") == "Surgery_vs_Medical"]

    analyses = {
        "mis_vs_cran_rebleeding": compute_random_effects_or(
            mis_vs_cran, n_key_int="n_safety_int", n_key_ctrl="n_safety_ctrl", event_key_int="rebleed_int", event_key_ctrl="rebleed_ctrl"
        ),
        "mis_vs_cran_respiratory": compute_random_effects_or(
            mis_vs_cran, n_key_int="n_safety_int", n_key_ctrl="n_safety_ctrl", event_key_int="resp_comp_int", event_key_ctrl="resp_comp_ctrl"
        ),
        "mis_vs_cran_mortality": compute_random_effects_or(
            mis_vs_cran, n_key_int="n_mort_int", n_key_ctrl="n_mort_ctrl", event_key_int="deaths_180d_int", event_key_ctrl="deaths_180d_ctrl"
        ),
        "mis_vs_cran_resp_acute": compute_random_effects_or(
            [r for r in mis_vs_cran if "Hashimoto" not in r["trial_name"]],
            n_key_int="n_safety_int", n_key_ctrl="n_safety_ctrl", event_key_int="resp_comp_int", event_key_ctrl="resp_comp_ctrl",
        ),
        "surg_vs_med_mortality_180d": compute_random_effects_or(
            surg_vs_med, n_key_int="n_mort_int", n_key_ctrl="n_mort_ctrl", event_key_int="deaths_180d_int", event_key_ctrl="deaths_180d_ctrl"
        ),
        "exact_contrasts": {
            "misich_overall_mrs02": compute_exact_2x2_or(145, 439, 47, 212, "MISICH Combined MIS vs Craniotomy (6m mRS 0-2)"),
            "misich_endoscopy_mrs02": compute_exact_2x2_or(73, 219, 47, 212, "MISICH Endoscopy vs Craniotomy (6m mRS 0-2)"),
            "misich_aspiration_mrs02": compute_exact_2x2_or(72, 220, 47, 212, "MISICH Aspiration vs Craniotomy (6m mRS 0-2)"),
            "misich_deep_mrs02": compute_exact_2x2_or(104, 354, 25, 169, "MISICH Deep Basal Ganglia/Thalamus (6m mRS 0-2)"),
            "misich_deep_endo_mrs02": compute_exact_2x2_or(54, 178, 25, 169, "MISICH Deep Endoscopy vs Craniotomy"),
            "misich_deep_asp_mrs02": compute_exact_2x2_or(50, 176, 25, 169, "MISICH Deep Aspiration vs Craniotomy"),
            "misich_lobar_mrs02": compute_exact_2x2_or(41, 85, 22, 43, "MISICH Lobar MIS vs Craniotomy (6m mRS 0-2)"),
            "stich2_lobar_mrs02": compute_exact_2x2_or(132, 295, 114, 284, "STICH II Lobar Early Surgery vs Medical (6m mRS 0-2)"),
            "misich_pneumonia": compute_exact_2x2_or(99, 485, 75, 236, "MISICH Combined MIS vs Craniotomy (Pneumonia)"),
            "misich_mort_6m_table3": compute_exact_2x2_or(66, 439, 28, 212, "MISICH 6m Mortality (Table 3 counts)"),
            "misich_mort_6m_prose": compute_exact_2x2_or(63, 439, 35, 212, "MISICH 6m Mortality (p.6 prose sensitivity)"),
            "misich_mort_1m": compute_exact_2x2_or(37, 485, 19, 236, "MISICH 1m Mortality"),
            "switch_mrs56_180d": compute_exact_2x2_or(42, 95, 55, 95, "SWITCH 180d Severe Disability/Death (mRS 5-6)"),
            "switch_mrs03_180d": compute_exact_2x2_or(13, 96, 14, 101, "SWITCH 180d mRS 0-3 (derived from Table 2 mRS 4-6)"),
        },
    }

    expected = json.loads((DATA_DIR / "meta_analysis_summary.json").read_text(encoding="utf-8"))
    for pool_key in ("mis_vs_cran_rebleeding", "mis_vs_cran_respiratory", "mis_vs_cran_mortality", "mis_vs_cran_resp_acute", "surg_vs_med_mortality_180d"):
        calc_p, exp_p = analyses[pool_key], expected[pool_key]
        for fld in ("k", "pooled_or", "ci_low", "ci_high", "q_stat", "i2_pct", "tau2"):
            assert calc_p[fld] == exp_p[fld], f"{pool_key}.{fld}: {calc_p[fld]} vs {exp_p[fld]}"
        assert abs(calc_p["p_value"] - exp_p["p_value"]) < 1e-12
    for c_key, exp_c in expected["exact_contrasts"].items():
        calc_c = analyses["exact_contrasts"][c_key]
        assert calc_c["or"] == exp_c["or"] and calc_c["ci_low"] == exp_c["ci_low"] and calc_c["ci_high"] == exp_c["ci_high"]
        assert abs(calc_c["p_value"] - exp_c["p_value"]) < 1e-12

    print("=== Supratentorial ICH Stratified Meta-Analysis Verification ===")
    print(f"Loaded {len(all_rows)} extraction rows ({len(verified)} primary-full-text-verified).")
    for pool_key in ("mis_vs_cran_resp_acute", "mis_vs_cran_respiratory", "mis_vs_cran_rebleeding", "mis_vs_cran_mortality", "surg_vs_med_mortality_180d"):
        r = analyses[pool_key]
        print(f"  {pool_key:28s} | k={r['k']} | OR {r['pooled_or']:.3f} ({r['ci_low']:.3f}-{r['ci_high']:.3f}) | I^2={r['i2_pct']}% | p={fmt_p(r['p_value'])}")
    deep = analyses["exact_contrasts"]["misich_deep_mrs02"]
    print(f"  MISICH Deep BG/Thal 6m mRS 0-2 | OR {deep['or']:.2f} ({deep['ci_low']:.2f}-{deep['ci_high']:.2f}), p={fmt_p(deep['p_value'])}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
