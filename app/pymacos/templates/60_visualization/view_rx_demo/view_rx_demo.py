"""view_rx_demo.py  (templates/60_visualization/ -- the general prescription visualizer on stock .in files)

pymacos.view.view_rx works on ANY loaded prescription -- no design-layer structs: the beam is a sparse-but-FILLED
rings-and-spokes bundle cut from the engine's per-trace ray-position history, each optic renders as a thin flat-toned
sag-following shell (the true aperture boundary on the real conic sag; exact hex tiles for Segment elements on
hex-segmented sources; consecutive refractors join into one glass solid; Reference/Return/FocalPlane/Obscuring draw as
outline frames), and laser-MET gauge paths render whenever the Rx declares nMetPos/tMetElt/metBeamFlg.

Five cases, the PNGs go to the output folder:
  1. CassWithExitPupil.in  -- classic double-pass Cassegrain (manual example), view_rx
  2. CoroExample.in        -- coronagraph train (manual example), view_rx
  3. e5mono + hand-added met blocks -- MET paths on a PLAIN Rx that never went near the design layer (the .in is
     written to the output folder so you can inspect the met keywords), view_rx
  4. e5hex1.in -- segmented hex primary, view_std (the standard beam-aligned views)
  5. e5pie.in  -- pie segmentation, view_std

The decks are read where the repository keeps them: the manual's examples (docs/macos-manual/examples), the
segmenter's test decks (tools/segmirmaker/test_in) and, for e5hex1.in and e5pie.in, the folder of the MATLAB version
of this demo (app/mmacos/templates/60_visualization/view_rx_demo).  Nothing is copied beside this file.

Run:  $ python view_rx_demo.py --out DIR [--model N] [--nrays N]
(DIR is created and must be new or empty.)  Needs the built pymacos engine.
"""
import os
import sys

# this repository's app/pymacos/src (PYMACOS_SRC names another build's), first on the path
_HERE = os.path.dirname(os.path.abspath(__file__))
_SRC = os.environ.get("PYMACOS_SRC") or os.path.abspath(os.path.join(_HERE, os.pardir, os.pardir, os.pardir, "src"))
if not sys.path or sys.path[0] != _SRC:
    sys.path.insert(0, _SRC)
_m = sys.modules.get("pymacos")
if _m is not None and getattr(_m, "__file__", None) is None:     # an empty namespace found by accident: not the package
    for _k in [k for k in sys.modules if k == "pymacos" or k.startswith("pymacos.")]:
        del sys.modules[_k]

from pymacos.design import session  # noqa: E402
from pymacos.design.system import check_model_size  # noqa: E402


def _v3(p):
    """One line of a met block: a point as three numbers."""
    return '  %.15E  %.15E  %.15E' % (p[0], p[1], p[2])


def _met_deck(src, dst):
    """Write `dst`: the deck `src` with two launchers spliced in after `EltName=  m2` and two fiducials after
    `EltName=  fpa` (two launchers on m2 beamed to two fiducials on the focal-plane bench)."""
    with open(src, newline='') as fh:
        lines = fh.read().splitlines()
    a = [0.0, -5471.177517626807, -21308.82954482988]          # m2 vertex
    b = [a[0] + 400.0, a[1] + 0.0, a[2] + 0.0]
    c = [0.0, -6571.126153057798, 3678.032705099662]           # fpa vertex
    d = [c[0] + 0.0, c[1] + 400.0, c[2] + 0.0]
    stripped = [x.strip() for x in lines]
    im2 = stripped.index("EltName=  m2") + 1                   # lines up to and including the name
    lines = (lines[:im2] + ["          nMetPos=  2", _v3(a), _v3(b), "          tMetElt=  5  2", "  1  0", "  0  1"]
             + lines[im2:])
    stripped = [x.strip() for x in lines]
    ifpa = stripped.index("EltName=  fpa") + 1
    lines = lines[:ifpa] + ["          nMetPos=  2", _v3(c), _v3(d)] + lines[ifpa:]
    with open(dst, 'w', newline='') as fh:
        fh.write("\n".join(lines) + "\n")


def main(out_dir, *, model=512, nrays=25):
    """Run the five cases; write the five PNGs, `e5mono_met.in` and a copy of `flat.txt` into `out_dir`.
    `model` is the model size for all cases, `nrays` the bundle ray budget."""
    import matplotlib
    matplotlib.use("Agg")
    import shutil
    from pymacos.view import view_rx, view_std

    root = os.path.abspath(os.path.join(_HERE, *([os.pardir] * 5)))      # the repository root (above app/)
    man = os.path.join(root, 'docs', 'macos-manual', 'examples')
    tin = os.path.join(root, 'tools', 'segmirmaker', 'test_in')
    here = os.path.join(root, 'app', 'mmacos', 'templates', '60_visualization', 'view_rx_demo')
    out = os.path.abspath(str(out_dir))
    os.makedirs(out, exist_ok=True)

    check_model_size(model)
    session.macos(model) if session.size() is None else session.restart(model)

    def load(path):
        with session.quiet():
            session.engine().load(path)

    def draw(fn, name, **kw):
        with session.quiet():
            fig = fn(save=os.path.join(out, name), **kw)
        return fig

    old = os.getcwd()
    try:
        # ---- 1. classic Cassegrain with exit-pupil return -------------------
        print('[1] CassWithExitPupil.in')
        os.chdir(man)                                      # a deck's GridFile= resolves from the working folder
        load(os.path.join(man, 'CassWithExitPupil.in'))
        draw(view_rx, 'view_rx_cass.png', nrays=nrays, title='CassWithExitPupil.in -- macos.view_rx')

        # ---- 2. coronagraph train -------------------------------------------
        print('[2] CoroExample.in')
        load(os.path.join(man, 'CoroExample.in'))
        draw(view_rx, 'view_rx_coro.png', nrays=nrays, ray_color=(0.72, 0.0, 0.72),
             title='CoroExample.in -- macos.view_rx')

        # ---- 3. MET paths on a plain prescription ---------------------------
        print('[3] e5mono + met blocks')
        met_in = os.path.join(out, 'e5mono_met.in')
        _met_deck(os.path.join(tin, 'e5mono.in'), met_in)
        shutil.copyfile(os.path.join(tin, 'flat.txt'), os.path.join(out, 'flat.txt'))
        os.chdir(out)                                      # GridFile= resolves from the working folder
        load(met_in)
        draw(view_rx, 'view_rx_met.png', nrays=nrays,
             title='e5mono + met keywords -- gauges via macos.met_geom')

        # ---- 4. segmented hex primary: e5hex1, standard views ---------------
        print('[4] e5hex1.in (segmented hex primary), standard views')
        load(os.path.join(here, 'e5hex1.in'))
        draw(view_std, 'view_rx_e5hex1.png', args={'ray_color': (0.9, 0.45, 0.0)},
             title='e5hex1.in -- macos.view_std (front / back / iso / side)')

        # ---- 5. pie segmentation: e5pie, same standard views ----------------
        print('[5] e5pie.in (pie segmentation), standard views')
        load(os.path.join(here, 'e5pie.in'))
        draw(view_std, 'view_rx_e5pie.png', args={'ray_color': (0.15, 0.45, 0.85)},
             title='e5pie.in -- macos.view_std (front / back / iso / side)')
    finally:
        os.chdir(old)

    print('done: view_rx_cass/coro/met/e5hex1/e5pie.png + e5mono_met.in + flat.txt in %s' % out)


if __name__ == '__main__':
    import argparse
    ap = argparse.ArgumentParser(description='The prescription viewer on five stock prescriptions.')
    ap.add_argument('--out', required=True, help='folder for the pictures and the met deck (new or empty)')
    ap.add_argument('--model', type=int, default=512, help='model size for all cases (default 512)')
    ap.add_argument('--nrays', type=int, default=25, help='bundle ray budget (default 25)')
    a = ap.parse_args()
    if os.path.exists(a.out) and (not os.path.isdir(a.out) or os.listdir(a.out)):
        sys.stderr.write('view_rx_demo: --out %s exists and is not an empty folder\n' % a.out)
        sys.exit(2)
    os.makedirs(a.out, exist_ok=True)
    main(a.out, model=a.model, nrays=a.nrays)
