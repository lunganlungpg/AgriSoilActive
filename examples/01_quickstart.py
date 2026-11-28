"""01 — Quickstart: simulate a field, sample it smartly, map it.

Run:  python examples/01_quickstart.py
Time: ~10 seconds. Writes quickstart_map.png next to this script.
"""

import numpy as np

from agrisoilactive import ActiveLearner, FieldGrid, make_scenario
from agrisoilactive.metrics import field_metrics
from agrisoilactive.plotting import plot_reconstruction, save_figure

# 1. A field of 20 rows x 10 columns = 200 plots.
grid = FieldGrid(n_rows=20, n_cols=10)

# 2. A realistic soil-fertility surface with two nutrient hotspots + lab noise.
field = make_scenario("hotspot", grid).simulate(np.random.default_rng(seed=1))

# 3. Budget: we can only afford 30 lab analyses. Start with 10 well-spread
#    "pilot" samples, then let the model choose the other 20 one at a time,
#    always where they reduce total map uncertainty the most (IMSE).
learner = ActiveLearner(surrogate="ok", acquisition="imse", budget=30, pilot_size=10)
result = learner.run(field, np.random.default_rng(seed=2))

# 4. The fitted map after 30 samples, and how good it is.
final = result.checkpoints[30]
for name, value in field_metrics(field.Z, final.mean, final.sd).items():
    print(f"{name:12s} {value:7.3f}")

# 5. A four-panel figure: truth, map, uncertainty, error.
save_figure(
    plot_reconstruction(field, final.mean, final.sd, final.sampled, "Quickstart"),
    "quickstart_map",
    formats=("png",),
)
print("saved quickstart_map.png")
