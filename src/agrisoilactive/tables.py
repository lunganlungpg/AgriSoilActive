"""Publication tables (Markdown, LaTeX, HTML) from benchmark summaries.

Every cell is ``mean (MCSE)``; the best method per column is marked in bold.
"""

from __future__ import annotations

from collections.abc import Sequence

import numpy as np
import pandas as pd

__all__ = ["failure_table", "results_table", "to_latex", "to_markdown"]


def results_table(
    summary: pd.DataFrame,
    metric: str,
    budget: int,
    lower_is_better: bool = True,
    digits: int = 3,
    methods: Sequence[str] | None = None,
    mark_best: bool = True,
    bold: tuple[str, str] = ("**", "**"),
) -> pd.DataFrame:
    """Methods x scenarios table of ``mean (MCSE)`` for one metric and budget."""
    d = summary[summary.budget == budget]
    methods = list(methods or d.method.unique())
    scen = list(d.scenario.unique())
    out = pd.DataFrame(index=methods, columns=scen, dtype=object)
    for sc in scen:
        ds = d[d.scenario == sc].set_index("method")
        means = ds[f"{metric}_mean"].reindex(methods)
        best = means.idxmin() if lower_is_better else means.idxmax()
        for m in methods:
            if m not in ds.index or not np.isfinite(ds.loc[m, f"{metric}_mean"]):
                out.loc[m, sc] = "—"
                continue
            mu, se = ds.loc[m, f"{metric}_mean"], ds.loc[m, f"{metric}_mcse"]
            txt = f"{mu:.{digits}f} ({se:.{digits}f})"
            nf = int(ds.loc[m, f"{metric}_n_failed"]) if f"{metric}_n_failed" in ds else 0
            if nf:
                txt += f" [{nf} failed]"
            out.loc[m, sc] = f"{bold[0]}{txt}{bold[1]}" if (mark_best and m == best) else txt
    out.columns = [c.replace("_", " ") for c in out.columns]
    out.index.name = "method"
    return out.reset_index()


def failure_table(raw: pd.DataFrame) -> pd.DataFrame:
    """Per method: final-fit failures, steps with failed or non-converged fits, boundary optima."""
    g = raw.groupby("method", sort=False)
    out = pd.DataFrame(
        {
            "rows": g.size(),
            "final_fit_failed": g["fit_failed"].sum().astype(int),
            "final_fit_nonconverged": (~raw["converged"].astype(bool))
            .groupby(raw["method"], sort=False)
            .sum()
            .astype(int),
            "at_bound": g["at_bound"].sum().astype(int),
        }
    )
    if "n_nonconverged" in raw:
        out["step_fits_nonconverged"] = g["n_nonconverged"].sum().fillna(0).astype(int)
    if "n_fallback_steps" in raw:
        out["fallback_steps"] = g["n_fallback_steps"].sum().fillna(0).astype(int)
    return out.reset_index()


def to_markdown(df: pd.DataFrame) -> str:
    """Dependency-free Markdown rendering (pandas' ``to_markdown`` needs tabulate)."""
    cols = list(df.columns)
    lines = ["| " + " | ".join(map(str, cols)) + " |", "|" + "|".join("---" for _ in cols) + "|"]
    for _, r in df.iterrows():
        lines.append("| " + " | ".join(str(r[c]) for c in cols) + " |")
    return "\n".join(lines)


def to_latex(df: pd.DataFrame, caption: str = "", label: str = "") -> str:
    """Booktabs LaTeX table; ``**x**`` becomes ``\\textbf{x}``."""
    import re

    def esc(s: object) -> str:
        t = str(s).replace("&", r"\&").replace("%", r"\%").replace("_", r"\_")
        return re.sub(r"\*\*(.+?)\*\*", r"\\textbf{\1}", t)

    cols = list(df.columns)
    body = [" & ".join(esc(r[c]) for c in cols) + r" \\" for _, r in df.iterrows()]
    return "\n".join(
        [
            r"\begin{table}[ht]",
            r"\centering",
            r"\small",
            r"\begin{tabular}{l" + "r" * (len(cols) - 1) + "}",
            r"\toprule",
            " & ".join(esc(c) for c in cols) + r" \\",
            r"\midrule",
            *body,
            r"\bottomrule",
            r"\end{tabular}",
            *([rf"\caption{{{esc(caption)}}}"] if caption else []),
            *([rf"\label{{{label}}}"] if label else []),
            r"\end{table}",
        ]
    )
