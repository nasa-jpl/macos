"""Driver of the introduction page (src/00b_introduction.md): the first pymacos session.

Loads a prescription that ships with MACOS (app/pymacos/tests/Rx/Rx_e5hex1.in: seven hexagonal
segments, a nonzero nominal wavefront error), traces it to the exit pupil, reads the OPD, and pins the
rms and peak-to-valley wavefront error and the number of rays that passed.  Run by
tools/regen_pymacos_transcripts.py in a scratch directory; never by hand.
"""
import os
import sys

import numpy as np
from matplotlib.figure import Figure

from pmlib import pm_figure, pm_pin, pm_repo, pm_session, pm_work

sys.path.insert(0, os.environ["PYMACOS_SRC"])

# the page's session reads the prescription by a path from the repository root: link that root's app/
# into the scratch directory (read only; the engine writes nothing there)
os.symlink(pm_repo() / "app", os.path.join(pm_work(), "app"))

SESSION = '''\
import numpy as np
import pymacos.macos as macos
macos.init(256)
n_elt = macos.load("app/pymacos/tests/Rx/Rx_e5hex1.in")
n_elt
macos.modify()
macos.trace_rays(-1)
macos.fex()
macos.modify()
macos.trace_rays(-2)
w = macos.opd()
ok = macos.opd_mask()
w_nm = w[ok] * 1e6   # the prescription's lengths are mm
print(f"{ok.sum()} rays passed; OPD in nm")
print(f"rms {w_nm.std():.1f} nm, peak to valley {np.ptp(w_nm):.1f} nm")
'''

ns = pm_session("ch00_session", SESSION)

w_nm = ns["w_nm"]
n_ok = int(ns["ok"].sum())
rms, pv = float(w_nm.std()), float(np.ptp(w_nm))
pm_pin("ch00_rms_nm", rms, "sig5", f"{rms:.5g} nm")
pm_pin("ch00_pv_nm", pv, "sig5", f"{pv:.5g} nm")
pm_pin("ch00_nrays", n_ok, "sig5", f"{n_ok:d}")

# the wavefront map over the pupil (x to the right, y up); rays that did not pass are blank
macos = ns["macos"]
wxy = np.ma.masked_array(macos.opd(orient="xy") * 1e6, mask=~macos.opd_mask(orient="xy"))
cmap = __import__("matplotlib").colormaps["viridis"].copy()
cmap.set_bad("white")
fig = Figure(figsize=(5.2, 4.4), dpi=150)
ax = fig.add_subplot(111)
im = ax.imshow(wxy, origin="lower", cmap=cmap)
ax.set_xlabel("pupil x (grid index)")
ax.set_ylabel("pupil y (grid index)")
fig.colorbar(im, ax=ax).set_label("OPD (nm)")
fig.tight_layout()
png = os.path.join(pm_work(), "ch00_wfe.png")
fig.savefig(png)
pm_figure("ch00_wfe", png)
