"""The Python twins of MATLAB's analysis runners (`app/mmacos/design/runners`), one stage at a time.

`run_sensitivities`: the Jacobians of the wavefront with respect to the rigid-body motions, the figure modes and the
grid-influence maps of the segments.  `run_met`: the laser-metrology stage (edge sensors, laser gauges, the estimator
products and merits, and the search for the gauge layout).  `run_compare`: the comparison of the linear model with the
engine, every degree of freedom poked in turn.  See README.md in this folder for what they do and do not do."""
from .compare import run_compare
from .met import run_met
from .sensitivities import run_sensitivities

__all__ = ["run_compare", "run_met", "run_sensitivities"]
