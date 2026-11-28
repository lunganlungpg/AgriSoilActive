"""AgriSoilActive: active-learning soil sampling and spatial fertility reconstruction.

The five-line tour::

    import numpy as np
    from agrisoilactive import FieldGrid, make_scenario, ActiveLearner, field_metrics
    grid = FieldGrid(20, 10)                                   # 200 plots
    field = make_scenario("hotspot", grid).simulate(np.random.default_rng(1))
    res = ActiveLearner("ok", "imse", budget=30).run(field, np.random.default_rng(2))
    print(field_metrics(field.Z, res.checkpoints[30].mean, res.checkpoints[30].sd))
"""

from .acquisition import ACQUISITIONS, get_acquisition
from .active_loop import ActiveLearner, ActiveResult
from .baselines import DESIGNS, get_design
from .field import (
    SCENARIOS,
    CovarianceError,
    CovarianceModel,
    FieldGrid,
    FieldRealization,
    FieldScenario,
    make_scenario,
    validate_covariance,
)
from .surrogates import SURROGATES, Kriging, PSpline2D, Surrogate, make_surrogate

__version__ = "0.2.0"

__all__ = [
    "ACQUISITIONS",
    "DESIGNS",
    "SCENARIOS",
    "SURROGATES",
    "ActiveLearner",
    "ActiveResult",
    "CovarianceError",
    "CovarianceModel",
    "FieldGrid",
    "FieldRealization",
    "FieldScenario",
    "Kriging",
    "PSpline2D",
    "Surrogate",
    "__version__",
    "get_acquisition",
    "get_design",
    "make_scenario",
    "make_surrogate",
    "validate_covariance",
]
