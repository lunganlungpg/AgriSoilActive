"""Reconstruction, calibration metrics and Monte Carlo standard errors (spec §7).

>>> import numpy as np
>>> from agrisoilactive.metrics import crps_gaussian
>>> float(crps_gaussian(np.array([0.0]), np.array([0.0]), np.array([1.0]))[0])  # doctest: +ELLIPSIS
0.2336...
"""

from __future__ import annotations

from collections.abc import Sequence

import numpy as np
import pandas as pd
from scipy.stats import norm

from .field import FloatArray

__all__ = [
    "METRIC_NAMES",
    "bias",
    "coverage",
    "crps_gaussian",
    "field_metrics",
    "hotspot_f1",
    "interval_width",
    "mae",
    "mcse_mean",
    "mcse_paired_diff",
    "mcse_ratio",
    "paired_comparison",
    "r2",
    "rmse",
    "summarize",
]

Z95 = 1.959963984540054


def rmse(truth: FloatArray, pred: FloatArray) -> float:
    return float(np.sqrt(np.mean((np.asarray(pred) - np.asarray(truth)) ** 2)))


def mae(truth: FloatArray, pred: FloatArray) -> float:
    return float(np.mean(np.abs(np.asarray(pred) - np.asarray(truth))))


def bias(truth: FloatArray, pred: FloatArray) -> float:
    """Mean signed error ``mean(pred - truth)``."""
    return float(np.mean(np.asarray(pred) - np.asarray(truth)))


def r2(truth: FloatArray, pred: FloatArray) -> float:
    truth = np.asarray(truth)
    ss = float(np.sum((truth - truth.mean()) ** 2))
    return float(1.0 - np.sum((np.asarray(pred) - truth) ** 2) / ss) if ss > 0 else float("nan")


def hotspot_f1(truth: FloatArray, pred: FloatArray, quantile: float = 0.9) -> float:
    """F1 overlap of the true and predicted top-(1-quantile) plots."""
    truth, pred = np.asarray(truth), np.asarray(pred)
    H = truth >= np.quantile(truth, quantile)
    Hh = pred >= np.quantile(pred, quantile)
    denom = H.sum() + Hh.sum()
    return float(2.0 * np.sum(H & Hh) / denom) if denom else float("nan")


def coverage(truth: FloatArray, mean: FloatArray, sd: FloatArray, level: float = 0.95) -> float:
    z = norm.ppf(0.5 + level / 2)
    return float(np.mean(np.abs(np.asarray(truth) - np.asarray(mean)) <= z * np.asarray(sd)))


def interval_width(sd: FloatArray, level: float = 0.95) -> float:
    return float(2.0 * norm.ppf(0.5 + level / 2) * np.mean(sd))


def crps_gaussian(truth: FloatArray, mean: FloatArray, sd: FloatArray) -> FloatArray:
    """Closed-form CRPS of ``N(mean, sd^2)`` at ``truth`` (Gneiting & Raftery 2007)."""
    truth, mean, sd = (np.asarray(a, dtype=float) for a in (truth, mean, sd))
    out = np.abs(truth - mean)
    pos = sd > 0
    z = (truth[pos] - mean[pos]) / sd[pos]
    out[pos] = sd[pos] * (z * (2 * norm.cdf(z) - 1) + 2 * norm.pdf(z) - 1 / np.sqrt(np.pi))
    return out


METRIC_NAMES = ("rmse", "mae", "bias", "r2", "hotspot_f1", "coverage95", "width95", "crps")


def field_metrics(truth: FloatArray, mean: FloatArray, sd: FloatArray) -> dict[str, float]:
    """All reconstruction and calibration metrics; NaN if the prediction failed."""
    if not (np.all(np.isfinite(mean)) and np.all(np.isfinite(sd))):
        return {k: float("nan") for k in METRIC_NAMES}
    return {
        "rmse": rmse(truth, mean),
        "mae": mae(truth, mean),
        "bias": bias(truth, mean),
        "r2": r2(truth, mean),
        "hotspot_f1": hotspot_f1(truth, mean),
        "coverage95": coverage(truth, mean, sd),
        "width95": interval_width(sd),
        "crps": float(np.mean(crps_gaussian(truth, mean, sd))),
    }


# ---------------------------------------------------------------------------
# Monte Carlo standard errors (Morris, White & Crowther 2019)
# ---------------------------------------------------------------------------
def _valid(x: Sequence[float] | FloatArray) -> FloatArray:
    a = np.asarray(x, dtype=float)
    return a[np.isfinite(a)]


def mcse_mean(x: Sequence[float] | FloatArray) -> float:
    """``s / sqrt(M')`` over finite values."""
    a = _valid(x)
    return float(a.std(ddof=1) / np.sqrt(len(a))) if len(a) > 1 else float("nan")


def mcse_paired_diff(a: Sequence[float] | FloatArray, b: Sequence[float] | FloatArray) -> float:
    """MCSE of ``mean(a - b)`` for CRN-paired replicates."""
    d = np.asarray(a, dtype=float) - np.asarray(b, dtype=float)
    return mcse_mean(d)


def mcse_ratio(a: Sequence[float] | FloatArray, b: Sequence[float] | FloatArray) -> float:
    """Delta-method MCSE of ``mean(a) / mean(b)`` for paired replicates."""
    A, Bv = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    ok = np.isfinite(A) & np.isfinite(Bv)
    A, Bv = A[ok], Bv[ok]
    m = len(A)
    if m < 2:
        return float("nan")
    ma, mb = A.mean(), Bv.mean()
    va, vb = A.var(ddof=1), Bv.var(ddof=1)
    cab = float(np.cov(A, Bv)[0, 1])
    r = ma / mb
    return float(
        abs(r) * np.sqrt(max(va / (m * ma**2) + vb / (m * mb**2) - 2 * cab / (m * ma * mb), 0.0))
    )


def summarize(df: pd.DataFrame, by: Sequence[str], metrics: Sequence[str]) -> pd.DataFrame:
    """Mean, MCSE, number of valid and failed replicates for each group and metric.

    Failed replicates (NaN metric) are excluded from the mean **and counted**
    in ``<metric>_n_failed``.
    """
    rows = []
    for key, g in df.groupby(list(by), sort=True, observed=True):
        key_t = key if isinstance(key, tuple) else (key,)
        row: dict[str, object] = dict(zip(by, key_t, strict=True))
        for m in metrics:
            v = g[m].to_numpy(dtype=float)
            ok = np.isfinite(v)
            row[f"{m}_mean"] = float(v[ok].mean()) if ok.any() else float("nan")
            row[f"{m}_mcse"] = mcse_mean(v)
            row[f"{m}_n"] = int(ok.sum())
            row[f"{m}_n_failed"] = int((~ok).sum())
        rows.append(row)
    return pd.DataFrame(rows)


def paired_comparison(
    df: pd.DataFrame,
    metric: str,
    reference: str,
    by: Sequence[str] = ("scenario", "budget"),
    method_col: str = "method",
    rep_col: str = "rep",
) -> pd.DataFrame:
    """CRN-paired differences ``method - reference`` with MCSE and the ratio of means."""
    rows = []
    for key, g in df.groupby(list(by), sort=True):
        key_t = key if isinstance(key, tuple) else (key,)
        wide = g.pivot_table(index=rep_col, columns=method_col, values=metric, aggfunc="first")
        if reference not in wide:
            continue
        ref = wide[reference].to_numpy(float)
        for meth in wide.columns:
            v = wide[meth].to_numpy(float)
            d = v - ref
            rows.append(
                {
                    **dict(zip(by, key_t, strict=True)),
                    "method": meth,
                    f"diff_{metric}": float(np.nanmean(d)),
                    "diff_mcse": mcse_paired_diff(v, ref),
                    "ratio": float(np.nanmean(v) / np.nanmean(ref)),
                    "ratio_mcse": mcse_ratio(v, ref),
                    "p_better": float(np.nanmean(d < 0)),
                    "n_pairs": int(np.isfinite(d).sum()),
                }
            )
    return pd.DataFrame(rows)
