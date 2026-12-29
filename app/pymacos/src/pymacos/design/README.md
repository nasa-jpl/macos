# `pymacos.design`: the design layer in Python

The Python twin of MATLAB's `macos.design` (in `app/mmacos`). It builds optical systems from a few numbers, writes
their prescriptions, traces them with the engine through `pymacos`, and scores and solves them. It was ported
from the MATLAB library one function at a time, each under the same name, and it is tested against records made
by the MATLAB functions themselves.

```python
from pymacos.design.telescope import Telescope

t = Telescope(family="rc", aperture_diameter_m=1.0, system_fnum=10.0, primary_fnum=2.5, BFD_m=0.3)
t.build()                               # writes the prescription and loads it in the engine
W, M, rms = t.wavefront()               # the wavefront at the exit pupil (metres), its mask, its rms (metres)
```

## What is here

| Module | What it is | MATLAB |
|---|---|---|
| `telescope/` | the class `Telescope`: two-mirror and N-mirror families, the layout, the prescription writer, load and trace, exit pupil and wavefront, the multi-field solve, freeforms and aspheres, off-axis sections, apertures, figures | `+macos/+design/Telescope.m` |
| `system.py`, `sens.py` | the class `System`: any loaded prescription with variables, a merit and a solve; sensitivities | `System.m` |
| `lens.py`, `glass.py`, `camera.py` | lenses from a glass table, the lens catalog, a Cassegrain camera with a field corrector | `Lens.m`, `glass.m`, `lens_*.m`, `cass_camera.m` |
| `bench.py`, `interferometers.py`, `coating.py`, `ideal_lens.py`, `prop_layout.py` | the class `Bench`, a Twyman-Green and a point-source reference interferometer, thin films and a polarizing cube, an ideal lens, a diffraction layout | `Bench.m`, `twyman_green.m`, `psri_bench.m`, `thinfilm_rt.m`, `pbs_macneille.m`, `ideal_lens*.m`, `prop_layout.m` |
| `oi/` | the offset imager's closure, score, gates and solver | `templates/10_telescopes/offset_imager/oi_*.m` |
| `confocal.py`, `seeds.py`, `fields.py`, `fieldzone.py`, `pupilq.py`, `reports.py`, `recipes.py`, `geometry.py`, `strict.py`, `lm.py`, `neldermead.py`, `drawframe.py`, `rxtext.py` | the helpers the classes and the templates call | `design/src/*.m` |
| `beam.py` | `beam_focus`: the focus of the beam that leaves an element, read from the engine's rays | `+macos/beam_focus.m` |
| `offner.py` | `offner_layout`: the chief-path chain parameters of a concentric Offner relay (closed form, one bisection) | `offner_layout.m` |
| `zernsolve.py` | `zern_jacobian_solve`: a Zernike figure solve on a built telescope by a wavefront Jacobian and a truncated SVD | `zern_jacobian_solve.m` |
| `mlab.py`, `mlmath.py`, `mlsolve.py`, `mltext.py`, `mlfzero.py`, `mlfminbnd.py` | MATLAB's arithmetic and text, reproduced: sums and products in MATLAB's order, its elementary functions and powers, its small linear solves, `sprintf` and `num2str`, `fzero`'s and `fminbnd`'s paths | built-in functions |
| `session.py`, `paths.py`, `errors.py` | the engine session and its model size; where the repository is; `DesignError` and `DesignWarning`, which carry MATLAB's identifiers | |

The worked examples are in `app/pymacos/templates/`, in the same thread folders as `app/mmacos/templates/`:
thirteen telescopes, three lenses and a small camera. Each is a script with its knobs at the top:
`python app/pymacos/templates/10_telescopes/rc_onaxis/rc_onaxis.py --out DIR`.

## How it is held to MATLAB

- **Records.** `app/pymacos/tests/design/ref/` holds what the MATLAB functions returned for several thousand
  cases (decks, states, wavefronts, error identifiers, printed text), with the MATLAB scripts that made them. The
  tests compare leaf by leaf.
- **On Linux the comparison is exact** for nearly everything: the engine's rays there are MATLAB's to the last
  bit, and the arithmetic modules reproduce MATLAB's own rounding. A rule about how MATLAB computes something
  entered these modules only from a record of that function.
- **On another machine** (an Apple-silicon Mac was measured) the rays differ in the last bits, so the tests hold
  second, looser bounds there, each set from a measurement and by its cause (`tests/design/align_bounds.py`,
  `machine_spread.py`). A solve can take another path on such a machine; for the designs whose solve sits in a
  flat valley only the structure and a wavefront-not-worse rule are checked.
- **Faults are reproduced, then fixed in both.** Where the MATLAB library had a fault, the port had it too, and
  the fault went on a list: `devnotes/FIXLIST_PYTHON_DESIGN_LAYER.md`. A fix goes into both libraries.

## Tests

```
cd app/pymacos/tests/design
python -B -m pytest -q -m "not template"        # everything but the whole-template runs
python -B -m pytest -q test_d5t_*.py            # the telescope templates, about half an hour
```

The package finds the engine of the repository it is in. `PYDESIGN_STRICT=0` or `1` forces the loose or the exact
rule; `PYDESIGN_MEASURE=file.csv` turns a run into a measurement of the differences (it ends with a failing
status on purpose).

## Not in Python yet

The end-to-end example, the segmentation and sensitivity examples, the DM gauges, the coronagraph bench and the
long-slit telescope. The analysis chain (sensitivities, compare, metrology, simulate, budget) exists in Python
and will follow with a trimmed set of reference data.
