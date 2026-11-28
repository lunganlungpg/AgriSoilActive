"""04 — Does a better soil map give a better field experiment?

Run:  python examples/04_downstream_trial.py
Lays out a 4-treatment trial on the field and compares the precision of
(a) a completely randomised design, (b) blocks of neighbouring plots, and
(c) blocks built from the reconstructed fertility map.
"""

import numpy as np

from agrisoilactive import ActiveLearner, FieldGrid, make_scenario
from agrisoilactive.downstream import TrialConfig, evaluate_downstream

grid = FieldGrid(20, 10)
field = make_scenario("hotspot", grid).simulate(np.random.default_rng(7))
res = ActiveLearner("ok", "hybrid", budget=35).run(field, np.random.default_rng(8))
fert_map = res.checkpoints[35].mean

out = evaluate_downstream(field.Z, fert_map, grid, np.random.default_rng(9),
                          TrialConfig(n_treatments=4, n_randomisations=50))
print("Relative efficiency versus a completely randomised design (higher = more precise):")
print(f"  geometric blocks (no map)       {out['re_geo']:.2f}")
print(f"  blocks from the 35-sample map   {out['re_block']:.2f}")
print(f"  blocks from the TRUE map        {out['re_block_oracle']:.2f}  (best possible)")
print(f"  share of the possible gain captured by the map: {100 * out['gain_block']:.0f}%")
