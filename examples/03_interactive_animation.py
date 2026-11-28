"""03 — Watch active learning happen in your browser.

Run:  python examples/03_interactive_animation.py
Opens nothing by itself; double-click the written HTML file. Use the slider or
the play button to step through each sample the algorithm chooses.
Needs plotly:  pip install "agrisoilactive[interactive]"
"""

import numpy as np

from agrisoilactive import ActiveLearner, FieldGrid, make_scenario
from agrisoilactive.interactive import animate_active_learning, field_surface, write_report

grid = FieldGrid(20, 10)
field = make_scenario("anisotropic_matern", grid).simulate(np.random.default_rng(3))
result = ActiveLearner("ok", "mi", budget=35, pilot_size=10, record_history=True).run(
    field, np.random.default_rng(4)
)
page = write_report(
    "active_learning_animation.html",
    "Active learning on an anisotropic field",
    [
        ("Step through the samples", animate_active_learning(field, result)),
        ("The true field in 3-D", field_surface(field)),
    ],
    subtitle="mutual-information acquisition, ordinary kriging, 35 samples",
    offline=True,  # embed plotly.js so the page works without internet
)
print("open", page.resolve())
