"""The rules `test_d5t_rules.py` checks for every telescope template, applied to the two bench examples
(`templates/40_benches/*/example_*.py`), which that file does not scan (it reads `templates/10_telescopes` only).  Its
rule functions take a source text, so they are imported and fed the bench sources.  Covered: R1 (every printed number
goes through `mltext.sprintf`; no `%`, f-string, `format` or `str` of a number), R2 (no Python or numpy max/min where
MATLAB's skips a NaN), R4 (no `np.arange` / `np.linspace` for a range of MATLAB), R8 (no `assert` statement), R11 (no
pointer to a `.m` file), R12 (no `.mat` file named in a printed line), and the command line (`--out`, `--no-figures`).
NOT covered: R9 (no template reads or writes a data file of its own): it is about the geometry file of the telescope
templates, and each bench example saves its own output struct, as MATLAB's `save(..., 'out')`, to `bench_NAME.json`.
Two behaviours are tested here by running the script: it refuses a non-empty `--out` (exit 2) and an override that
`PARAMS` does not hold is a `TypeError` (`bench_common.cli_checks`)."""
import ast
import os

import pytest

import bench_common as B
import test_d5t_rules as R

EXAMPLES = [("bench_layout", "example_bench_layout"), ("bench_ifo", "example_bench_ifo")]
IDS = [s for _f, s in EXAMPLES]


def _src(folder, script):
    with open(B.template_path(folder, script), encoding="utf-8") as fh:
        return fh.read()


@pytest.mark.parametrize("folder,script", EXAMPLES, ids=IDS)
def test_the_telescope_rules_hold(folder, script):
    src = _src(folder, script)
    bad = {"R1": R.r1_problems(src), "R2": R.r2_problems(src), "R4": R.r4_problems(src), "R11": R.r11_problems(src),
           "R12": R.r12_problems(src), "cli": R.cli_problems(src)}
    bad = {k: v for k, v in bad.items() if v}
    assert not bad, "%s: %s" % (script, bad)


@pytest.mark.parametrize("folder,script", EXAMPLES, ids=IDS)
def test_r8_no_assert_statement(folder, script):
    bad = [n.lineno for n in ast.walk(ast.parse(_src(folder, script))) if isinstance(n, ast.Assert)]
    assert not bad, "%s: assert at line %s" % (script, bad)


@pytest.mark.parametrize("folder,script", EXAMPLES, ids=IDS)
def test_no_float_power_of_a_number_that_feeds_a_compared_value_except_a_square(folder, script):
    """`x ** 2` is MATLAB's `x.^2` to the last bit (mlmath's docstring); any other power would be `mlmath.power`."""
    for n in ast.walk(ast.parse(_src(folder, script))):
        if isinstance(n, ast.BinOp) and isinstance(n.op, ast.Pow):
            assert isinstance(n.right, ast.Constant) and n.right.value == 2, "%s line %d: a power other than 2" % (
                script, n.lineno)


@pytest.mark.parametrize("folder,script", EXAMPLES, ids=IDS)
def test_no_numpy_reduction_where_matlabs_is_meant(folder, script):
    """No `np.linalg.norm`, `np.mean`, `np.std`, `np.sum`, `np.median` (`np.sort` and an odd count is `median_odd`)."""
    bad = []
    for n in ast.walk(ast.parse(_src(folder, script))):
        if isinstance(n, ast.Call) and isinstance(n.func, ast.Attribute) and n.func.attr in (
                "norm", "mean", "std", "sum", "median", "var", "nanmean", "nansum", "dot", "matmul", "cumsum"):
            bad.append((n.lineno, n.func.attr))
        if isinstance(n, ast.BinOp) and isinstance(n.op, ast.MatMult):
            bad.append((n.lineno, "@"))
    assert not bad, "%s: %s" % (script, bad)


@pytest.mark.parametrize("folder,script", EXAMPLES, ids=IDS)
def test_unknown_override_and_nonempty_out(folder, script, tmp_path):
    B.cli_checks(B.template_path(folder, script), tmp_path, script)


def test_the_checks_see_a_source_that_breaks_the_rules():
    assert R.r2_problems("import numpy as np\nm = np.fmax(x, y)\n")
    assert R.r1_problems("from pymacos.design.mltext import sprintf\nprint(x)\nprint(sprintf('%d', 1))\n")
    assert R.cli_problems("") == ["no --out option", "no --no-figures option"]
