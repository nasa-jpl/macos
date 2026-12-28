"""B40: the offset imager (oi/*.py), strict.py, lm.py, drawframe.py use the MATLAB-matching arithmetic of the package.

(1) The degree functions of oi.geometry give MATLAB's values.  (2) `normv` does not turn a vector holding an Inf and a
NaN into Inf, and `newton_` goes on through a singular Jacobian.  (3) A scan of the source for platform arithmetic calls:
each function may hold exactly the calls listed in LEFT (reason beside each); one more or one fewer fails, with the lines
found.  Counted: `np.`/`numpy.`/`linalg.`/`scipy.` calls of the names in NAMES, `math.` calls of the same names (and
`math.hypot`: only `mlinalg` holds one), a method call `.dot(`/`.sum(`/`.mean(`/`.std(` on any object, and the `@` operator."""
import ast
import collections
import pathlib
import warnings

import numpy as np

from pymacos.design.errors import DesignWarning
from pymacos.design.oi import firstorder, geometry
from pymacos.design.telescope.mlinalg import norm3, normv

PKG = pathlib.Path(__file__).resolve().parents[2] / "src" / "pymacos" / "design"
NAMES = {"norm", "solve", "lstsq", "dot", "cross", "hypot", "arcsin", "arccos", "arctan2", "sin", "cos", "tan", "sum",
         "mean", "std", "einsum", "radians", "degrees", "acos", "asin", "exp", "log", "prod", "cumsum", "deg2rad",
         "rad2deg", "matmul", "inner", "vdot", "atan2", "atan", "pow", "fsum"}
METHODS = {"dot", "sum", "mean", "std"}

# (module, function) -> {name: number of calls left on purpose}; the reason is beside each entry
LEFT = {
    ("drawframe.py", "assert_draw_frame_global"): {"math.hypot": 1,            # the module cannot import mlinalg (cycle): norm3's own rule
                                                   "math.degrees": 1, "math.acos": 1},   # formatting an error message
    ("lm.py", "_step"): {"solve": 2},                       # np/scipy solve of -A: operands J'J, J'r have no record (F1, F2)
    ("lm.py", "lm_solve"): {"@": 2},                        # J.T @ J and J.T @ r: a transposed matrix operand, no record
    ("oi/clear.py", "oi_clear"): {"@": 1},                  # [xa'; ya'] * S (2 x 3 times 3 x N): no reproducing function
    ("oi/clear.py", "convhull_"): {"@": 1, "mean": 1, "arctan2": 1},   # this port's own rule for the hull points: indices only
    ("oi/clear.py", "seg_patch_min_"): {"@": 1,             # [xa'; ya'] * v: no reproducing function
                                        "einsum": 2, "norm": 1, "hypot": 1},   # C: cost, 60 times slower over the samples
    ("oi/clear.py", "poly_bdist_"): {"@": 2, "norm": 1},    # C: cost (samples x rays columns)
    ("oi/score.py", "_oi_score_body"): {"mean": 1},         # mean of two numbers: (a+b)/2 on every machine
    ("oi/solve.py", "rfun"): {"norm": 1},                   # a debug print
    ("strict.py", "_std"): {"std": 1},                      # complex wavefront: no reproducing function
    ("strict.py", "_backslash"): {"lstsq": 1},              # complex right side or not tall
    ("strict.py", "_times"): {"@": 1},                      # complex vector
    ("strict.py", "strict_refs"): {"norm": 1},              # complex dcen_implied
}


def _calls(rel):
    tree = ast.parse((PKG / rel).read_text()); out=[]
    def visit(node, fn):
        for ch in ast.iter_child_nodes(node):
            f = ch.name if isinstance(ch,(ast.FunctionDef,ast.AsyncFunctionDef)) else fn
            if isinstance(ch, ast.Call) and isinstance(ch.func, ast.Attribute):
                a = ch.func.attr; b = ch.func.value
                root = b.id if isinstance(b, ast.Name) else (b.value.id if isinstance(b, ast.Attribute) and isinstance(b.value, ast.Name) else "")
                if root in ("np","numpy","linalg","scipy") and a in NAMES: out.append((fn,a,ch.lineno))
                elif root == "math" and (a in NAMES): out.append((fn,"math."+a,ch.lineno))
                elif a in METHODS and root not in ("np","numpy"): out.append((fn,"."+a,ch.lineno))
            if isinstance(ch, ast.BinOp) and isinstance(ch.op, ast.MatMult): out.append((fn,"@",ch.lineno))
            visit(ch, f)
    visit(tree,""); return out


FILES = sorted(["oi/" + p.name for p in (PKG / "oi").glob("*.py")] + ["strict.py", "lm.py", "drawframe.py"])


def test_geometry_degree_functions_are_matlabs():
    # old code (math.sin(math.radians(x)) etc.) gave 0.49999999999999994, 0.5000000000000001, 0.9999999999999999
    assert geometry.sind(30.0) == 0.5
    assert geometry.cosd(60.0) == 0.5
    assert geometry.tand(45.0) == 1.0
    # the next ones the old code also gave (exact-angle special cases): kept as a guard, they do not discriminate
    assert geometry.atan2d(1.0, 1.0) == 45.0
    assert geometry.sind(180.0) == 0.0 and geometry.cosd(90.0) == 0.0
    assert geometry.tand(90.0) == float("inf") and geometry.tand(270.0) == float("-inf")


def test_normv_of_inf_and_nan_is_nan_and_equals_norm3_on_finite_vectors():
    assert np.isnan(normv([np.inf, np.nan]))            # math.hypot gives inf
    assert np.isnan(normv([np.nan, 1.0, np.inf]))
    v = np.array([0.1, -0.7, 0.33])
    assert normv(v) == norm3(v)
    assert normv([3.0, 4.0]) == 5.0


def test_newton_through_a_singular_jacobian_with_inf_and_nan_does_not_raise():
    # J = 0 (a constant residual), so the step is Inf/NaN, x becomes non-finite, f(x) = [Inf, NaN] at the last test
    def f(c):
        return np.array([np.inf, np.nan]) if not np.all(np.isfinite(c)) else np.array([1.0, 1.0])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", DesignWarning)
        warnings.simplefilter("ignore", RuntimeWarning)
        x = firstorder.newton_(f, np.array([1.0, 1.0]))
    assert not np.all(np.isfinite(x))


def test_no_platform_arithmetic_call_beyond_the_listed_ones():
    found = collections.defaultdict(list)
    for rel in FILES:
        for fn, name, line in _calls(rel):
            found[(rel, fn)].append((name, line))
    bad = []
    for key in sorted(set(found) | set(LEFT)):
        got = collections.Counter(n for n, _ in found.get(key, []))
        want = collections.Counter(LEFT.get(key, {}))
        if got != want:
            bad.append("%s %s: found %s (lines %s), listed %s" % (key[0], key[1], dict(got), found.get(key, []), dict(want)))
    assert not bad, "\n".join(bad)
