"""D1b: the strict wavefront kernel on hand-computable rays (no engine)."""
import numpy as np

from pymacos.design.strict import strict_refs, strict_rungs, strict_sphere_opl


def test_sphere_opl_hand_value():
    """A ray from the origin along +z with path 5 m, sphere of radius 1 centred at z = 3: the ray meets it at z = 2,
    s = 2, W = 7.  A second ray (x = 0.6, parallel): v = (0.6, 0, -3), a = -3, e = 9.36, s = 3 - sqrt(1 + 9 - 9.36)."""
    P = np.array([[0.0, 0.6], [0.0, 0.0], [0.0, 0.0]])
    D = np.array([[0.0, 0.0], [0.0, 0.0], [1.0, 1.0]])
    W = strict_sphere_opl(P, D, np.array([5.0, 5.0]), np.array([0.0, 0.0, 3.0]), 1.0)
    assert abs(W[0] - 7.0) < 1e-15
    assert abs(W[1] - (5.0 + 3.0 - np.sqrt(1 + 9 - 9.36))) < 1e-15


def test_sphere_opl_miss_is_complex():
    P = np.array([[2.0], [0.0], [0.0]])
    D = np.array([[0.0], [0.0], [1.0]])
    W = strict_sphere_opl(P, D, np.array([0.0]), np.array([0.0, 0.0, 3.0]), 1.0)
    assert np.iscomplexobj(W)


def _spherical_wave_rays(n=15, defocus=0.0):
    """Rays of a perfect spherical wave converging on the point (0, 0, 10) from a pupil of radius 0.5 at z = 0 (path
    lengths equal to the distance to the focus, minus a constant), with an optional extra path `defocus * rho^2`."""
    g = np.linspace(-0.5, 0.5, n)
    x, y = np.meshgrid(g, g)
    k = (x ** 2 + y ** 2) <= 0.25
    x, y = x[k], y[k]
    P = np.vstack([x, y, np.zeros_like(x)])
    f = np.array([0.0, 0.0, 10.0]).reshape(3, 1)
    D = (f - P) / np.linalg.norm(f - P, axis=0)
    L = 10.0 - np.linalg.norm(f - P, axis=0) + defocus * (x ** 2 + y ** 2)
    # the chief ray is column 0 of the arrays handed to the kernel in the study; here it is a separate ray
    return P, D, L


def test_perfect_wave_has_zero_error_and_defocus_has_the_hand_value():
    """On a plane through the focus (Vd = (0,0,10), normal z), centroid = chief = the focus: a perfect spherical wave
    anchored at the exit pupil point X = (0,0,0) scores zero.  Adding path c*rho^2 scores std(c*rho^2) (N-1 divisor)
    to the order of the second-order terms of the sphere: the hand value uses the same pupil rays."""
    P, D, L = _spherical_wave_rays()
    X = np.zeros(3)
    p1, d1 = np.array([0.0, 0.0, 0.0]), np.array([0.0, 0.0, 1.0])
    Vd, Nd = np.array([0.0, 0.0, 10.0]), np.array([0.0, 0.0, 1.0])
    r = strict_refs(P, D, L, p1, d1, Vd, Nd, X)
    assert r["wfe_centroid"] < 1e-14 and r["wfe_chief"] < 1e-14
    c = 3e-6
    P2, D2, L2 = _spherical_wave_rays(defocus=c)
    r2 = strict_refs(P2, D2, L2, p1, d1, Vd, Nd, X)
    rho2 = P2[0] ** 2 + P2[1] ** 2
    want = np.std(c * rho2, ddof=1)
    assert abs(r2["wfe_centroid"] - want) < 1e-3 * want
    assert abs(r2["wfe_centroid"] - np.std(c * rho2, ddof=0)) > 1e-6 * want        # the N-1 divisor is in use


def test_rungs_hand_values():
    """Path c*rho^2 (defocus) plus t*x (tilt) on a perfect wave.  Rung 2 sees both: sqrt(std(c rho^2)^2 + std(t x)^2)
    (the two are uncorrelated by symmetry).  Rung 3 slides the sphere along the chief, which removes the defocus and
    leaves the tilt: std(t x).  Rung 4 removes the tilt as well: only the sphere's own 1e-10 m remains."""
    c, t = 3e-6, 2e-7
    P, D, L = _spherical_wave_rays(defocus=c)
    L = L + t * P[0]
    p1, d1 = np.array([0.0, 0.0, 0.0]), np.array([0.0, 0.0, 1.0])
    Vd, Nd = np.array([0.0, 0.0, 10.0]), np.array([0.0, 0.0, 1.0])
    v, W = strict_rungs(P, D, L, p1, d1, Vd, Nd, np.zeros(3))
    sd = np.std(c * (P[0] ** 2 + P[1] ** 2), ddof=1)
    st = np.std(t * P[0], ddof=1)
    assert W.shape == (P.shape[1], 4)
    assert abs(v[1] - np.hypot(sd, st)) < 1e-3 * v[1]
    assert abs(v[2] - st) < 1e-3 * st
    assert v[3] < 1e-9
    assert v[3] < v[2] < v[1]
