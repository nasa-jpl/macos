"""The grid-influence channel of `pymacos.design.runners` (`runners/grid.py`, and its use in `run_sensitivities`).

No engine run in most tests: a fake binding records what the channel hands it, the stored MATLAB record
(`ref/chain/s4_ref.mat`, the grid deck `ref/chain/s4_grid.in`; see `ref/chain/README.md`) gives the known answers, and
the rest is hand calculation (marked "not compared with MATLAB").  Every shape of the record is read FROM it.  Two tests
run the engine at model size 128 (the record's size): the basis builder against MATLAB's `og.sgb`, and the grid
channel's error message."""
import os

import numpy as np
import pytest
import scipy.io

from d5_cases import measure
from test_d2a_common import passes, tol
from where import REF
from pymacos.design import session
from pymacos.design.runners import grid as G

CHAIN = os.path.join(REF, "chain")
RECORD = os.path.join(CHAIN, "s4_ref.mat")
DECK = os.path.join(CHAIN, "e2e_pie.in")
GRID_DECK = os.path.join(CHAIN, "s4_grid.in")
_M = {}


def rec():
    if "M" not in _M:
        _M["M"] = scipy.io.loadmat(RECORD, squeeze_me=True)
    return _M["M"]


class FakeM:
    """The part of the binding the channel uses: a grid-element list, grid sizes, elt_grid_add and modify."""

    def __init__(self, grid_elts=(1, 2, 5, 8), n=4):
        self.grid_elts, self.n = list(grid_elts), n
        self.adds, self.modifies = [], 0

    def elt_grid_fnd(self):
        return np.array(self.grid_elts)

    def elt_grid_npts(self, ie):
        return np.array([self.n])

    def elt_grid_add(self, srf, g):
        self.adds.append((srf, np.array(g, float, copy=True)))

    def modify(self):
        self.modifies += 1


def _map(n=4):
    return np.arange(1.0, n * n + 1).reshape(n, n)             # asymmetric: M != M.T


# ------------------------------------------------------------------------------------------------ the channel
def test_channel_apply_restore_follow_GridChannel_m_and_transpose_the_map_for_the_binding():
    m, M = FakeM(), _map()
    ch = G.GridChannel(m, 2, M, 3)
    assert ch.name == "Elt 2 Grid3"
    ch.apply(+1e-6)                       # adds +1e-6 M
    ch.apply(-1e-6)                       # absolute amplitude: the increment is -2e-6 M
    ch.restore()                          # takes the applied -1e-6 off: adds +1e-6 M
    ch.restore()                          # nothing applied: no call
    assert [a[0] for a in m.adds] == [2, 2, 2]
    # MATLAB hands M(r,c) to the engine as A(r,c); the binding hands G[r,c] over as A(c,r): so it must get M.T
    assert np.array_equal(m.adds[0][1], 1e-6 * M.T) and not np.array_equal(m.adds[0][1], 1e-6 * M)
    assert np.array_equal(m.adds[1][1], -2e-6 * M.T)
    assert np.array_equal(m.adds[2][1], 1e-6 * M.T)
    net = sum(a[1] for a in m.adds)
    assert np.abs(net).max() < 1e-20
    assert m.modifies == 3                # apply, apply, restore (the second restore does nothing)


def test_channel_binding_orientation_is_the_untransposed_map():
    m, M = FakeM(), _map()
    G.GridChannel(m, 1, M, 1, orient="binding").apply(2e-6)
    assert np.array_equal(m.adds[0][1], 2e-6 * M)
    with pytest.raises(ValueError):
        G.GridChannel(m, 1, M, 1, orient="x")


@pytest.mark.needs_macos
def test_a_refused_grid_add_carries_the_engines_messages():
    """Not compared with MATLAB: the error names the channel and quotes the engine's own message buffer."""
    session.macos(128)

    class Refusing(FakeM):
        def elt_grid_add(self, srf, g):
            raise ValueError("no grid on this element")

    with pytest.raises(RuntimeError, match=r"Elt 3 Grid2: the engine refused the grid add \(no grid on this element\); "
                                           r"engine messages: \["):
        G.GridChannel(Refusing(), 3, _map(), 2).apply(1e-6)


def test_grid_channels_order_filter_and_size_check():
    m = FakeM(grid_elts=(1, 2, 5, 8), n=4)
    B = lambda k: np.stack([_map() * (10 * k + q) for q in range(3)], axis=2)       # noqa: E731
    sgb = dict(seg=[dict(iElt=5, B=B(5)), dict(iElt=2, B=B(2)), dict(iElt=7, B=B(7))])
    ch = G.grid_channels(m, sgb)
    # the elements the basis covers AND that carry a grid, in find_grid_elts order (2, 5), element-major, map-minor
    assert [c.name for c in ch] == ["Elt 2 Grid1", "Elt 2 Grid2", "Elt 2 Grid3", "Elt 5 Grid1", "Elt 5 Grid2", "Elt 5 Grid3"]
    assert np.array_equal(ch[4].map, B(5)[:, :, 1])
    assert [c.name for c in G.grid_channels(m, sgb, elts=[5])] == ["Elt 5 Grid1", "Elt 5 Grid2", "Elt 5 Grid3"]
    with pytest.raises(ValueError, match="no grid-bearing"):
        G.grid_channels(m, sgb, elts=[1])
    with pytest.raises(ValueError, match="influence is"):
        G.grid_channels(FakeM(n=5), sgb)


# ------------------------------------------------------------------------------------------------ the basis container
def test_the_records_basis_loads_and_survives_the_array_round_trip():
    M = rec()
    sgb = G.sgb_from_ref(RECORD)
    n, k = int(M["og_sgb_N"]), np.atleast_1d(M["og_sgb_modes"]).size
    assert [s["iElt"] for s in sgb["seg"]] == [int(e) for e in np.atleast_1d(M["og_sgb_center_elts"])]
    assert sgb["seg"][0]["B"].shape == (n, n, k) and sgb["seg"][0]["mask"].dtype == bool
    back = G.sgb_from_arrays(G.sgb_to_arrays(sgb))
    for a, b in zip(sgb["seg"], back["seg"]):
        assert a["iElt"] == b["iElt"] and np.array_equal(a["B"], b["B"]) and np.array_equal(a["mask"], b["mask"])
        assert np.array_equal(a["pMon"], b["pMon"]) and np.array_equal(a["xData"], b["xData"])
    assert back["N"] == n and back["gdx"] == sgb["gdx"]
    assert G.sgb_from_arrays({}) is None


def test_the_basis_modes_are_unit_rms_orthogonal_and_free_of_piston_tip_tilt():
    """Not compared with MATLAB."""
    N, gdx = 41, 0.1
    c = (N + 1) / 2
    I, J = np.meshgrid(np.arange(1, N + 1), np.arange(1, N + 1), indexing="ij")
    GU, GV = (I - c) * gdx, (J - c) * gdx
    hx = np.array([1.5, 0.0, -1.5, 0.0])                      # a diamond (convex, counter-clockwise)
    hy = np.array([0.0, 1.2, 0.0, -1.2])
    mask = G._inpolygon_convex(GU, GV, hx, hy)
    B, R = G._seg_modes(mask, GU, GV, [4, 5, 6, 7, 8, 9], True, True)
    mv = mask.ravel(order="F")
    flat = lambda a: a.ravel(order="F")[mv]                    # noqa: E731
    Bf = np.stack([flat(B[:, :, k]) for k in range(6)], axis=1)
    gram = Bf.T @ Bf / Bf.shape[0]
    assert np.abs(gram - np.eye(6)).max() < 1e-12              # unit RMS and orthogonal over the mask
    for rb in (np.ones(mv.sum()), flat(GU), flat(GV)):
        assert np.abs(Bf.T @ rb).max() / mv.sum() < 1e-12      # no piston, tip or tilt left
    assert np.all(B[~mask] == 0)
    Bn, _ = G._seg_modes(mask, GU, GV, [4, 5, 6, 7, 8, 9], False, True)
    assert np.abs(Bn - B).max() > 0.1                          # plain circular modes differ from the orthogonalized ones


def test_ansi_zernike_hand_values():
    """Not compared with MATLAB."""
    rho, th = np.array([0.5]), np.array([np.pi / 4])
    assert G.ansi_zernike(4, rho, th)[0] == pytest.approx(np.sqrt(6) * 0.25, rel=1e-14)         # oblique astigmatism sin(2 th) rho^2
    assert G.ansi_zernike(5, rho, th)[0] == pytest.approx(np.sqrt(3) * (2 * 0.25 - 1), rel=1e-14)  # defocus
    assert G.ansi_zernike(6, rho, th)[0] == pytest.approx(np.sqrt(6) * 0.25 * np.cos(np.pi / 2), abs=1e-15)  # vertical astigmatism
    with pytest.raises(ValueError):
        G.ansi_zernike(16, rho, th)


def test_inpolygon_convex_inside_boundary_outside():
    """Not compared with MATLAB."""
    hx, hy = np.array([0.0, 2.0, 2.0, 0.0]), np.array([0.0, 0.0, 2.0, 2.0])
    X, Y = np.array([1.0, 0.0, 2.0, 2.0, -0.1, 1.0]), np.array([1.0, 1.0, 2.0, 0.5, 1.0, 2.1])
    assert list(G._inpolygon_convex(X, Y, hx, hy)) == [True, True, True, True, False, False]


@pytest.mark.needs_macos
def test_segment_grid_basis_against_the_records_basis(tmp_path):
    """`segment_grid_basis` on the record's grid deck against MATLAB's `og.sgb`: the grid size and spacing, the centres
    and frames, the masks pixel for pixel, the footprint-ray counts and the maps (unit RMS: an absolute bound).  The
    maps carry the last bits of the Gram-Schmidt sums: measured 4.4e-15 on the machine of the record, held to ten times
    that, one digit up (5e-14), so that a drift of the basis builder shows here, where it starts, and not only in the
    grid Jacobian.  Off a strict machine the same 5e-14: one Apple-silicon
    Mac, 2026-12-29, measured 4.88e-15 (ten times, rounded up) and the frame vectors exact."""
    import shutil
    ng = int(rec()["sens_cfg_ng"])
    shutil.copy(GRID_DECK, tmp_path / "s4_grid.in")
    G.write_grid_file(str(tmp_path / f"flat{ng}.txt"), np.zeros((ng, ng)))
    m = session.macos(128)
    mine = G.segment_grid_basis(m, str(tmp_path / "s4_grid.in"), pm_ref_elt=int(rec()["sens_cfg_pm_ref_elt"]),
                                modes=tuple(int(k) for k in np.atleast_1d(rec()["og_sgb_modes"])))
    ref = G.sgb_from_ref(RECORD)
    assert mine["N"] == ref["N"] == int(rec()["og_sgb_N"])
    # both come from the same printed text (GridSrfdx=6.349206E-02 in the deck, the record's og.sgb.gdx): measured 0 on
    # the machine of the record and on one Apple-silicon Mac, 2026-12-29; text is the same on every machine: bound 0
    measure("sgb.gdx", [mine["gdx"]], [ref["gdx"]])
    assert passes(abs(mine["gdx"] - ref["gdx"]), 0.0)
    assert [s["iElt"] for s in mine["seg"]] == [s["iElt"] for s in ref["seg"]]
    for a, b in zip(mine["seg"], ref["seg"]):
        assert np.array_equal(a["mask"], b["mask"]), a["iElt"]
        assert a["B"].shape == b["B"].shape
        measure(f"sgb.seg{a['iElt']}.B", a["B"], b["B"])
        d = float(np.abs(a["B"] - b["B"]).max())
        assert passes(d, tol(5e-14, 5e-14)), (a["iElt"], d)
        for key in ("pMon", "xData", "yData"):
            measure(f"sgb.seg{a['iElt']}.{key}", a[key], b[key])
            assert passes(float(np.abs(a[key] - b[key]).max()), tol(0.0, 0.0)), (a["iElt"], key)
    n_rays = rec()["og_sgb_seg_1_n_rays"]
    assert mine["seg"][0]["n_rays"] == int(n_rays)


# ------------------------------------------------------------------------------------------------ the deck writer
def test_augment_rx_reproduces_the_records_deck_byte_for_byte(tmp_path):
    ng = int(rec()["sens_cfg_ng"])
    o = G.augment_rx(DECK, str(tmp_path / "s4_grid.in"), ng=ng)
    assert o["nseg"] == np.atleast_1d(rec()["og_sgb_center_elts"]).size and not any(o["replaced"])
    gd = float(rec()["og_sgb_gdx"])                                  # the record stores it as printed
    measure("augment.gdx", [o["gdx"][0]], [gd])
    # computed 4/63 against the record's 0.06349206 (eight decimals): 3.49e-9 on the machine of the record and on one
    # Apple-silicon Mac, 2026-12-29.  The cause is the printed digits, and plain arithmetic is the same on every machine,
    # so one bound serves both: half a unit of the last printed digit, 5e-9
    assert passes(abs(o["gdx"][0] - gd), 5e-9)
    assert open(tmp_path / "s4_grid.in").read() == open(GRID_DECK).read()
    g = open(o["gridfile"]).read().split("\n")
    assert os.path.basename(o["gridfile"]) == f"flat{ng}.txt"
    assert len(g) == ng + 1 and g[0] == "  0.00000000E+00" * ng and g[ng] == ""         # ng lines of ng zeros


_DECK = """ Aperture=  2.0D+00
 nElt= 2
 Element= Segment
 EltName= s1
 lMon= 0.5
 pMon= 0.0 0.0 0.0
 xMon= 1.0 0.0 0.0
 yMon= 0.0 1.0 0.0
 zMon= 0.0 0.0 1.0
 nGridMat= 9
 GridFile= old.txt
 pData= 9.0 9.0 9.0
 Element= Segment
 EltName= s2
 pMon= 1.0 0.0 0.0
 xMon= 1.0 0.0 0.0
 yMon= 0.0 1.0 0.0
 zMon= 0.0 0.0 1.0
 lMon= 0.25
 Element= Reference
 EltName= r
"""


def test_augment_rx_replaces_stale_grid_lines_and_finds_lmon_after_zmon(tmp_path):
    """Not compared with MATLAB."""
    src = tmp_path / "in.in"
    src.write_text(_DECK)
    o = G.augment_rx(str(src), str(tmp_path / "out.in"), ng=5, gridfile="g5.txt")
    assert o["replaced"] == [True, False] and o["lmon"] == [0.5, 0.25]
    assert o["gdx"] == [2.0 / 4, 2.0 / 4]                            # Aperture 2 D+00 / (ng - 1), the D exponent parsed
    L = open(tmp_path / "out.in").read().split("\n")
    assert not any("old.txt" in x or "9.0 9.0 9.0" in x for x in L)  # the stale block is gone, not shadowed
    i = next(k for k, x in enumerate(L) if x.strip().startswith("zMon="))
    assert [x.strip() for x in L[i + 1:i + 8]] == ["nGridMat=  5", "GridFile=  g5.txt", "GridSrfdx=5.000000E-01",
                                                   "pData= 0.0 0.0 0.0", "xData= 1.0 0.0 0.0", "yData= 0.0 1.0 0.0",
                                                   "zData= 0.0 0.0 1.0"]
    assert sum(1 for x in L if x.strip().startswith("nGridMat=")) == 2     # one per segment, none on the Reference
    # the flat grid file: ng lines of ng '%16.8E' values
    g = open(o["gridfile"]).read().split("\n")
    assert len(g) == 6 and g[0] == "  0.00000000E+00" * 5 and g[5] == ""
    with pytest.raises(ValueError, match="Segment"):
        src.write_text("Aperture= 1.0\nElement= Reference\n")
        G.augment_rx(str(src), str(tmp_path / "o2.in"))
    with pytest.raises(ValueError, match="Aperture"):
        src.write_text("Element= Segment\n")
        G.augment_rx(str(src), str(tmp_path / "o3.in"))


def test_write_grid_file_is_column_per_line(tmp_path):
    """Not compared with MATLAB."""
    M = np.array([[1.0, 2.0, 3.0], [4.0, 5.0, 6.0], [7.0, 8.0, 9.0]])
    G.write_grid_file(str(tmp_path / "g.txt"), M)
    rows = [[float(v) for v in ln.split()] for ln in open(tmp_path / "g.txt").read().strip().split("\n")]
    assert np.array_equal(np.array(rows), M.T)                      # line j == column j of M (write_grid_file.m)


# ------------------------------------------------------------------------------------------------ in the driver
def test_the_grid_channel_builder_is_swapped_into_the_dwdz_driver_and_put_back():
    """Not compared with MATLAB."""
    from pymacos.design.runners import sensitivities
    from pymacos.design.runners.drivers import channels as ch
    orig = ch.freeform_monzern_channels
    with sensitivities._grid_channels_in_dwdz_driver(lambda mm: ["sentinel"]):
        assert ch.freeform_monzern_channels(None, "rx", modes_per_elt={1: [4]}) == ["sentinel"]
    assert ch.freeform_monzern_channels is orig


def test_the_element_subset_filters_the_figure_channel_builder_and_is_put_back():
    """Not compared with MATLAB: `_patched(elts=...)` keeps only the listed elements' modes and restores the builder."""
    from pymacos.design.runners import sensitivities
    from pymacos.design.runners.drivers import channels as ch, dw_dx as dx, dw_dz_zernike as dz

    class Hooks:
        m = type("M", (), {"init": staticmethod(lambda n: None)})()
        wrap = staticmethod(lambda f: f)

    seen = {}
    orig = (ch.freeform_monzern_channels, ch.rigid_body_channels, dx.dwdx_for_current_source, dz.dwdz_for_current_source)
    try:
        ch.freeform_monzern_channels = lambda mm, rx, modes_per_elt=None, **kw: seen.setdefault("modes", modes_per_elt)
        keep = ch.freeform_monzern_channels
        with sensitivities._patched(Hooks(), [2, 5], 128):
            ch.freeform_monzern_channels(None, "rx", modes_per_elt={1: [4], 2: [4, 5], 5: [6], 7: [9]})
            assert ch.freeform_monzern_channels is not keep
        assert seen["modes"] == {2: [4, 5], 5: [6]}
        assert ch.freeform_monzern_channels is keep
    finally:
        ch.freeform_monzern_channels, ch.rigid_body_channels, dx.dwdx_for_current_source, dz.dwdz_for_current_source = orig
