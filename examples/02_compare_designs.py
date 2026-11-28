"""02 — Compare sampling designs on the same field (common random numbers).

Run:  python examples/02_compare_designs.py
Shows how a fair comparison is set up: every design sees the same field and
the same laboratory errors; only *where* we sample differs.
"""

import numpy as np

from agrisoilactive import FieldGrid, make_scenario, make_surrogate
from agrisoilactive.baselines import DESIGNS
from agrisoilactive.metrics import field_metrics

grid = FieldGrid(20, 10)
budget, n_fields = 35, 20
scores: dict[str, list[float]] = {name: [] for name in DESIGNS}

for rep in range(n_fields):
    field = make_scenario("linear_gradient", grid).simulate(np.random.default_rng(rep))
    for name, design in DESIGNS.items():
        idx = design(grid, budget, np.random.default_rng(1000 + rep))
        model = make_surrogate("ok", random_state=rep).fit(grid.coords[idx], field.observe(idx))
        mean, sd = model.predict(grid.coords, return_std=True)
        scores[name].append(field_metrics(field.Z, mean, sd)["rmse"])

print(f"Mean RMSE over {n_fields} simulated fields (B = {budget}); lower is better")
for name, v in sorted(scores.items(), key=lambda kv: np.mean(kv[1])):
    se = np.std(v, ddof=1) / np.sqrt(len(v))
    print(f"  {name:11s} {np.mean(v):.3f}  ± {se:.3f} (Monte Carlo SE)")
