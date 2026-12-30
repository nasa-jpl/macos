"""The Python twins of MATLAB's analysis runners (`app/mmacos/design/runners`), one stage at a time.

`run_sensitivities`: the Jacobians of the wavefront with respect to the rigid-body motions, the figure modes and the
grid-influence maps of the segments.  `run_met`: the laser-metrology stage (edge sensors, laser gauges, the estimator
products and merits, and the search for the gauge layout).  `run_compare`: the comparison of the linear model with the
engine, every degree of freedom poked in turn.  `run_simulator`: a time history of rigid-body, figure and grid states played
through the engine twice, uncorrected and corrected by wavefront control and a metrology loop; `make_history` builds the
scenarios of the end-to-end example's stage 7.  `run_budget`: the covariance and Monte Carlo wavefront error budget of a harvest of
the Jacobians, with the control stage and the metrology stage (module `budget`).  See README.md in this folder for what they do and
do not do."""
from .budget import run_budget
from .compare import run_compare
from .met import run_met
from .sensitivities import run_sensitivities
from .simulate import make_history, run_simulator

__all__ = ["make_history", "run_budget", "run_compare", "run_met", "run_sensitivities", "run_simulator"]
