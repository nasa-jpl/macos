"""D2b branches no stored answer reaches, tested WITHOUT the engine (stand-ins by monkeypatch): the scorer's line-90
loss, the parallel exit-pupil lines, a patch with fewer than 3 hull vertices, the map's lost fields, the gates'
lost centre field, an empty clear_m, an arccosine below -1, the hull's collinear points."""
import numpy as np
import pytest
from scipy.spatial import QhullError

from pymacos.design.oi import clear as clear_mod
from pymacos.design.oi import gates as gates_mod
from pymacos.design.oi import map as map_mod
from pymacos.design.oi import score as score_mod


def test_score_line90_loss_is_not_the_complex_branch(monkeypatch):
    """oi_score.m line 90: fewer than 10 good rays (here five) loses the field without the complex warning, and a
    resid row is the wall.  The aimed trace is a stand-in."""
    calls = []
    monkeypatch.setattr(score_mod, "warn_complex_", lambda q: calls.append(q))
    ok = np.zeros(30, bool)
    ok[1:6] = True

    def fake(txt0, tmp, G, cdir, aiming, want_miss=False):
        return dict(pos=np.zeros((3, 30)), dir=np.zeros((3, 30)), opl=np.zeros(30), ok=ok.copy()), np.nan
    monkeypatch.setattr(score_mod, "aimed_trace_", fake)
    G = dict(fpa=dict(Vpt=np.zeros(3), psi=np.array([0.0, 0.0, 1.0])))
    o = score_mod.oi_score("", G, [[0.0, 1.0]], resid=True)
    assert calls == [] and o["nrays"][0] == 0 and np.isnan(o["wfe_cen_nm"][0])
    assert np.array_equal(o["resid"], [1e9])


def test_fex_cross_parallel_lines_put_the_anchor_far_up_the_chief():
    """oi_score.m line 267: parallel chiefs (telecentric exit): X = p1 - 1e3*d1."""
    p1 = np.array([0.0, 0.0, 0.0])
    d = np.array([0.0, 0.0, 1.0])
    X = score_mod.fex_cross_(p1, d, np.array([1.0, 0.0, 0.0]), d)
    assert np.array_equal(X, np.array([0.0, 0.0, -1000.0]))
    # not parallel: the midpoint of the closest points of two crossing lines (they meet at (0, 0, 5))
    d2 = np.array([0.0, 0.6, 0.8])
    X = score_mod.fex_cross_(np.array([0.0, 0.0, 5.0]), d, np.array([0.0, 0.0, 5.0]) - 5 * d2, d2)
    assert np.allclose(X, [0.0, 0.0, 5.0], atol=1e-12)


def _leg():
    A = np.array([[0.02, 0.0], [0.0, 0.0], [-0.5, -0.5]])
    B = np.array([[0.02, 0.0], [0.0, 0.0], [0.5, 0.5]])
    return A, B


def test_patch_with_fewer_than_three_hull_vertices_uses_the_disk():
    """oi_clear.m line 171: V2 with fewer than 3 vertices means the disk of record."""
    A, B = _leg()
    base = dict(C=np.zeros(3), n=np.array([0.0, 0.0, 1.0]), r=0.05, xa=np.array([1.0, 0.0, 0.0]),
                ya=np.array([0.0, 1.0, 0.0]))
    two = clear_mod.seg_patch_min_(A, B, dict(base, V2=np.array([[0.0, 0.01], [0.0, 0.01]])), 0.005)
    disk = clear_mod.seg_patch_min_(A, B, dict(base, V2=None), 0.005)
    assert two == disk and disk < 0                                  # the leg pierces the disk: signed depth
    tri = dict(base, V2=np.array([[-0.1, 0.1, 0.0], [-0.1, -0.1, 0.1]]))
    assert clear_mod.seg_patch_min_(A, B, tri, 0.005) != disk        # three vertices: the polygon is used


def test_convhull_keeps_points_on_an_edge_and_degenerate_sets_raise():
    x = np.array([0.0, 1.0, 2.0, 2.0, 0.0, 1.0])
    y = np.array([0.0, 0.0, 0.0, 2.0, 2.0, 1.0])
    k = clear_mod.convhull_(x, y)
    assert sorted(k) == [0, 1, 2, 3, 4]                              # (1, 0) is on an edge: kept; (1, 1) inside
    with pytest.raises(QhullError):
        clear_mod.convhull_(np.arange(5.0), 2 * np.arange(5.0))      # collinear: MATLAB's convhull errors


def test_mmin_mmax_ignore_nan():
    assert clear_mod.mmin([np.nan, 3.0, 2.0]) == 2.0 and clear_mod.mmax([np.nan, 3.0, 2.0]) == 3.0
    assert np.isnan(clear_mod.mmin([np.nan, np.nan]))


def test_poly_bdist_nan_point_is_ignored_as_matlab_min_does():
    """MATLAB min(db, vecnorm(...)) ignores NaN: a NaN point's distance is NaN only when every edge gives NaN."""
    V2 = np.array([[-1.0, 1.0, 1.0, -1.0], [-1.0, -1.0, 1.0, 1.0]])
    db, ins = clear_mod.poly_bdist_(np.array([[0.0, 3.0], [0.0, 0.0]]), V2)
    assert np.allclose(db, [1.0, 2.0]) and list(ins) == [True, False]


def _P():
    return dict(box_deg=[10.0, 10.0], map_n=3)


def test_map_all_fields_lost(monkeypatch):
    """oi_map_fig.m lines 29 to 44: every field lost: NaN statistics, max_at [NaN NaN], valid false."""
    monkeypatch.setattr(map_mod, "oi_score", lambda txt, G, F: dict(wfe_cen_nm=np.full(len(F), np.nan)))
    mp = map_mod.oi_map(None, None, _P(), 12.0, deck_txt="x")
    assert mp["W"].shape == (3, 3) and np.all(np.isnan(mp["W"]))
    assert all(np.isnan(mp[k]) for k in ("max_nm", "avg_nm", "std_nm", "min_nm"))
    assert np.all(np.isnan(mp["max_at"])) and mp["valid"] is False
    assert mp["n_fields"] == 9 and mp["n_failed"] == 9


def test_map_some_fields_lost(monkeypatch):
    """oi_map_fig.m lines 45 to 49: finite-only statistics; valid false; n_failed; max_at is the field of the max."""
    w = np.array([10.0, 20.0, np.nan, 40.0, 90.0, 60.0, np.nan, 80.0, 30.0])
    monkeypatch.setattr(map_mod, "oi_score", lambda txt, G, F: dict(wfe_cen_nm=w.copy()))
    mp = map_mod.oi_map(None, None, _P(), 12.0, deck_txt="x")
    fin = w[np.isfinite(w)]
    assert mp["max_nm"] == 90.0 and mp["min_nm"] == 10.0
    assert mp["avg_nm"] == pytest.approx(np.mean(fin), rel=1e-15) and mp["std_nm"] == pytest.approx(np.std(fin, ddof=1), rel=1e-15)
    assert mp["n_failed"] == 2 and mp["valid"] is False
    F = map_mod.oi_fieldset(_P(), 12.0, 3)
    assert np.array_equal(mp["max_at"], F[4])                         # element 5 of the column-major list
    assert mp["W"][1, 1] == 90.0


def _gates_P(**kw):
    P = dict(EPD_m=0.2, lambda_m=1e-6, sampling=21, name="t", box_deg=[10.0, 10.0], clear_m=[0.02, 0.05],
             exit_dir=None, exit_tol_deg=0.1)
    P.update(kw)
    return P


def _stub_gates(monkeypatch, rays0, dmin=0.03):
    monkeypatch.setattr(gates_mod, "deck_text", lambda D: "")
    monkeypatch.setattr(gates_mod, "oi_score", lambda txt, G, F, rays=False: dict(rays=[rays0] + [None] * 4))
    monkeypatch.setattr(gates_mod, "oi_clear", lambda X, G, P, off: (dmin, np.full(9, dmin)))


def test_gates_centre_field_lost(monkeypatch, capsys):
    """oi_gates.m lines 41 to 47: the box centre loses every ray: NaN direction, exit_pass false, no crash."""
    _stub_gates(monkeypatch, None)
    g = gates_mod.oi_gates({}, {}, _gates_P(), 12.0)
    assert np.all(np.isnan(g["exit_dir"])) and np.isnan(g["exit_ang_deg"]) and np.isnan(g["exit_err_deg"])
    assert g["exit_pass"] is False
    assert "unmeasurable" in capsys.readouterr().out


def _rays_with_exit(d):
    E = [dict(pos=np.zeros((3, 4)), dir=np.zeros((3, 4)), ok=np.ones(4, bool)) for _ in range(5)]
    E[3]["dir"] = np.array(d, float).reshape(3, 1) * np.ones((1, 4))
    return E


def test_gates_empty_clear_m_and_acos_below_minus_one(monkeypatch):
    """No stored answer (MATLAB text): an empty clear_m gives empty clear_pass and clear_warn (None); an argument of
    acosd below -1 is clamped to 180 deg (MATLAB: 180 plus a tiny imaginary part)."""
    _stub_gates(monkeypatch, _rays_with_exit([0.0, 0.0, 1.0 + 1e-7]))
    g = gates_mod.oi_gates({}, {}, _gates_P(exit_dir=[0.0, 0.0, -1.0], clear_m=None), 12.0)
    assert g["clear_pass"] is None and g["clear_warn"] is None
    assert g["exit_err_deg"] == 180.0 and g["exit_pass"] is False
    g = gates_mod.oi_gates({}, {}, _gates_P(), 12.0)
    assert g["clear_pass"] is True and g["clear_warn"] is True        # 0.03 >= 0.02 - 1.5e-3; 0.03 < 0.05


@pytest.mark.parametrize("dmin,passes,warns", [(0.02 - 1.0e-3, True, True), (0.02 - 2.0e-3, False, True),
                                               (0.05 + 1e-6, True, False), (0.05 - 1e-6, True, True)])
def test_gates_clearance_knee_and_warning(monkeypatch, dmin, passes, warns):
    """oi_gates.m lines 74 to 76: the gate passes down to min(P.clear_m) less a 1.5 mm knee, and warns below
    max(P.clear_m).  The stored runs all fail the gate by 0.1 m, so they cannot show the knee: this does, with a
    stand-in for the clearance (no stored answer: the MATLAB text)."""
    _stub_gates(monkeypatch, _rays_with_exit([0.0, 0.0, -1.0]), dmin=dmin)
    g = gates_mod.oi_gates({}, {}, _gates_P(), 12.0)
    assert g["clear_min_m"] == dmin
    assert g["clear_pass"] is passes and g["clear_warn"] is warns
