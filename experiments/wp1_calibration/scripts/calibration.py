"""Calibration arithmetic used by the WP1 analysis (independent of the OpenProblems R code).

Conventions
-----------
A *tidy score table* has one row per (dataset_id, normalization_id, method_id, paramset, seed,
metric_id) with a numeric `value`. `seed` is -1 for deterministic entries.

`scaled = (value - negative) / (positive - negative)` is direction-free: because the positive
control is the better one, the same formula maps the negative reference to 0 and the positive
control to 1 for both "minimize" and "maximize" metrics. Nothing is ever clipped here; clipping is
applied only where we explicitly emulate the OpenProblems report aggregate.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

GROUP = ["dataset_id", "normalization_id", "metric_id"]
FULL_KEY = ["dataset_id", "normalization_id", "method_id", "paramset", "seed", "metric_id"]
DEGENERATE_REL_TOL = 1e-9


def is_better(a, b, maximize: bool):
    """True where score `a` is strictly better than score `b` for this metric direction."""
    return (a > b) if maximize else (a < b)


def worsening(value, reference, maximize: bool):
    """Signed amount by which `value` is worse than `reference` (positive = worse), in metric units."""
    return (reference - value) if maximize else (value - reference)


def scale(value, negative, positive):
    """Unclipped control-anchored score: 0 at the negative reference, 1 at the positive control."""
    value, negative, positive = (np.asarray(x, dtype=np.float64) for x in (value, negative, positive))
    denom = positive - negative
    span = np.maximum(np.abs(positive), np.abs(negative))
    ok = np.isfinite(denom) & (np.abs(denom) > DEGENERATE_REL_TOL * np.maximum(span, 1e-300))
    return np.where(ok, (value - negative) / np.where(ok, denom, 1.0), np.nan)


def integrity_report(scores: pd.DataFrame, maximize: dict[str, bool], positive: str, negative: str) -> pd.DataFrame:
    """Check a tidy score table for the failure modes that silently corrupt a calibration."""
    issues = []
    dup = scores[scores.duplicated(FULL_KEY, keep=False)]
    issues.append({"check": "duplicated_keys", "n_problems": len(dup), "detail": "" if dup.empty else dup[FULL_KEY].drop_duplicates().to_json(orient="records")})
    nonfinite = scores[(scores["status"] == "succeeded") & ~np.isfinite(scores["value"])]
    issues.append({"check": "nonfinite_values_among_succeeded", "n_problems": len(nonfinite), "detail": "" if nonfinite.empty else nonfinite[FULL_KEY].to_json(orient="records")})
    not_ok = scores[scores["status"] != "succeeded"]
    issues.append({"check": "runs_not_succeeded", "n_problems": len(not_ok), "detail": not_ok.groupby(["method_id", "status"]).size().to_json() if len(not_ok) else ""})
    unknown = sorted(set(scores["metric_id"]) - set(maximize))
    issues.append({"check": "metrics_without_direction", "n_problems": len(unknown), "detail": ",".join(unknown)})

    missing, misordered, degenerate, nonpositive_ref = [], [], [], []
    for key, grp in scores[scores["status"] == "succeeded"].groupby(GROUP):
        pos = grp.loc[grp["method_id"] == positive, "value"]
        neg = grp.loc[grp["method_id"] == negative, "value"]
        if len(pos) != 1 or len(neg) != 1:
            missing.append({"group": key, "n_positive": len(pos), "n_negative": len(neg)})
            continue
        p, n = float(pos.iloc[0]), float(neg.iloc[0])
        if not is_better(p, n, maximize[key[2]]):
            misordered.append({"group": key, "positive": p, "negative": n})
        if np.isnan(scale(p, n, p)):
            degenerate.append({"group": key, "positive": p, "negative": n})
        if n <= 0:
            nonpositive_ref.append({"group": key, "negative": n})
    issues.append({"check": "missing_or_duplicated_control_scores", "n_problems": len(missing), "detail": str(missing) if missing else ""})
    issues.append({"check": "invalid_control_ordering", "n_problems": len(misordered), "detail": str(misordered) if misordered else ""})
    issues.append({"check": "degenerate_scaling_denominator", "n_problems": len(degenerate), "detail": str(degenerate) if degenerate else ""})
    issues.append(
        {
            "check": "negative_reference_not_strictly_positive (relative % undefined there)",
            "n_problems": len(nonpositive_ref),
            "detail": str(nonpositive_ref) if nonpositive_ref else "",
        }
    )
    return pd.DataFrame(issues)


def openproblems_aggregate(scaled: pd.Series) -> float:
    """Emulates `aggregate_scores()` of the pinned OpenProblems report: NA->0, clip to [0,1], mean."""
    x = scaled.to_numpy(dtype=np.float64, copy=True)
    x[np.isnan(x)] = 0.0
    return float(np.clip(x, 0.0, 1.0).mean())


def pool_range(control_values: pd.Series, maximize: bool) -> tuple[float, float, str, str]:
    """OpenProblems control range: best and worst value over the whole control pool.

    Returns (worst_value, best_value, worst_control, best_control). OpenProblems does not know which
    control is "positive" or "negative"; it takes min and max over everything typed `control_method`.
    """
    best_id = control_values.idxmax() if maximize else control_values.idxmin()
    worst_id = control_values.idxmin() if maximize else control_values.idxmax()
    return float(control_values[worst_id]), float(control_values[best_id]), str(worst_id), str(best_id)
