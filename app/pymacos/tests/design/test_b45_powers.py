"""B45: no power operator on a float in the package.

MATLAB's x^n for a whole n is the correctly rounded power (a square is the product); Python's `x ** y` and
numpy's `array ** y` are the C library's pow, whose last bit depends on the machine.  The package writes a square
as a product and any other power as `mlmath.power`.  This test parses every module (except the three that hold
the measured MATLAB rules) and lists each `**`, `**=`, `numpy.power`, `math.pow`, `pow(` and `float_power`;
a base of the literal -1 is exact on every machine and is allowed."""
import ast
import pathlib

PKG = pathlib.Path(__file__).resolve().parents[2] / "src" / "pymacos" / "design"
SKIP = {"mlmath.py", "mltext.py", "mlab.py"}
ALLOWED = {}      # (relative file, line) -> reason, for a power left on purpose


def _minus_one(node):
    return (isinstance(node, ast.UnaryOp) and isinstance(node.op, ast.USub)
            and isinstance(node.operand, ast.Constant) and node.operand.value == 1)


def _found(path):
    tree = ast.parse(path.read_text(), filename=str(path))
    out = []
    for nd in ast.walk(tree):
        if isinstance(nd, ast.BinOp) and isinstance(nd.op, ast.Pow) and not _minus_one(nd.left):
            out.append((nd.lineno, "**"))
        elif isinstance(nd, ast.AugAssign) and isinstance(nd.op, ast.Pow):
            out.append((nd.lineno, "**="))
        elif isinstance(nd, ast.Call):
            f = nd.func
            name = f.attr if isinstance(f, ast.Attribute) else (f.id if isinstance(f, ast.Name) else "")
            if name in ("power", "pow", "float_power"):
                base = f.value.id if isinstance(f, ast.Attribute) and isinstance(f.value, ast.Name) else ""
                if name == "pow" and base in ("", "math") or base in ("np", "numpy") or name == "float_power":
                    out.append((nd.lineno, "%s.%s" % (base, name) if base else name))
    return out


def test_no_float_power_operator_in_the_package():
    bad = []
    n = 0
    for p in sorted(PKG.rglob("*.py")):
        if p.name in SKIP:
            continue
        n += 1
        rel = str(p.relative_to(PKG))
        for line, what in _found(p):
            if (rel, line) not in ALLOWED:
                bad.append("%s:%d %s" % (rel, line, what))
    assert n > 40, "the scan found only %d modules" % n
    assert not bad, "power operators on floats (use x * x, or mlmath.power):\n" + "\n".join(bad)


def test_the_scan_sees_a_power(tmp_path):
    f = tmp_path / "m.py"
    f.write_text("import numpy as np\na = x ** 3\nb = (-1) ** k\nc = np.power(x, 3)\nd = (-1.0) ** k\ne = y ** 2\n")
    assert _found(f) == [(2, "**"), (4, "np.power"), (6, "**")]
