"""The Python twins of MATLAB's analysis runners (`app/mmacos/design/runners`), one stage at a time.

`run_sensitivities` (this stage): the Jacobians of the wavefront with respect to the rigid-body motions, the figure
modes and the grid-influence maps of the segments.  See README.md in this folder for what it does and does not do."""
from .sensitivities import run_sensitivities

__all__ = ["run_sensitivities"]
