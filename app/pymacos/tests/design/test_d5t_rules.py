"""The rules of FIXES_D5_T_review that hold for every telescope template, tested on all nineteen: R1 (every printed
number goes through `mltext.sprintf`), R2 (MATLAB's max and min, not Python's), R7 (the path guard is
`import pymacos.design.telescope`), R8 (no `assert` for a check the user must get), R9 (no private geometry reader or
writer), R11 (a line that points to another script names the Python file).  No engine.

Each rule is a function of a SOURCE TEXT (`r1_problems(src)`, `r2_problems(src)`, `r9_problems(src)`,
`r11_problems(src)`), so that a test can feed it a text that breaks the rule and see it flagged.  What reading the
source cannot see is said in each function's docstring."""
import ast
import os
import re
import subprocess
import sys

import pytest

import d5t_common as C

# offset_imager is left out: its script is a pass-through to the package's command line (`python -m pymacos.design.oi`),
# not a port of a MATLAB script in the template form (no main, no PARAMS, no --no-figures); its own test is
# test_oi_template.py.
SCRIPTS = [(d, f[:-3]) for d in sorted(os.listdir(C.TEMPLATES)) if os.path.isdir(os.path.join(C.TEMPLATES, d))
           and d != "offset_imager"
           for f in sorted(os.listdir(os.path.join(C.TEMPLATES, d))) if f.endswith(".py")]
IDS = [s for _d, s in SCRIPTS]
assert len(SCRIPTS) == 19, SCRIPTS


def _tree(folder, script):
    with open(C.template_path_in(folder, script), encoding="utf-8") as fh:
        src = fh.read()
    return src, ast.parse(src)


def _is_text(node):
    """A node that is text for certain: a str constant, a concatenation of such, or a call of `sprintf`."""
    if isinstance(node, ast.Constant):
        return isinstance(node.value, str)
    if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Add):
        return _is_text(node.left) and _is_text(node.right)
    return isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id == "sprintf"


# names that hold TEXT (a parameter's key, a file name, an exception, a folder): `str(...)` of them, and `%s`/`%r`
# with them, are not a number printed
TEXT_NAMES = {"out_dir", "geometry", "ME", "GEOMETRY_FILE", "script"}
# the one message every template has for a parameter name it does not know: `'...%r' % k`, k the name given
KEY_MESSAGE = "got an unexpected parameter %r"


def r1_problems(src):
    """R1: every printed number goes through `mltext.sprintf` with MATLAB's format held as a text in the call.
    Flags: `%` formatting of a number, an f-string with a value, `str.format`, `format(x, ...)`, `str(x)` of
    anything but a name of TEXT_NAMES or the name an `except ... as e` binds, `'%s' % x` / `'%r' % x` of anything but
    a name of TEXT_NAMES (and the one KEY_MESSAGE), the operator `%` with a left side that is not a constant (a
    format held in a variable: `fmt % x`; a remainder of numbers is `np.mod` in a template), `.format(...)` of
    anything, `print(...)` of anything that is not a text for certain (a text constant, a concatenation of such, a
    call of `sprintf`), a `sprintf` whose format is not a text constant (a format held in a variable), and a source
    that does not import and call `sprintf`.  NOT SEEN: a number turned to text by a function the check does not know
    (`np.array2string`, `repr` of a value), and a text printed through a name (`print(msg)`): that is flagged as
    a possible number, so a template that prints a held text writes it through `sprintf('%s', msg)`."""
    tree = ast.parse(src)
    num = re.compile(r"%[-+ 0#]*\d*(?:\.\d+)?[diouxXeEfgG]")
    bad = []
    called = False
    caught = {h.name for h in ast.walk(tree) if isinstance(h, ast.ExceptHandler) and h.name}
    for n in ast.walk(tree):
        if isinstance(n, ast.BinOp) and isinstance(n.op, ast.Mod) and not isinstance(n.left, ast.Constant):
            bad.append("line %d: '%%' with a left side that is not a constant (a format held in a variable?)" % n.lineno)
        if isinstance(n, ast.BinOp) and isinstance(n.op, ast.Mod) and isinstance(n.left, ast.Constant) \
                and isinstance(n.left.value, str):
            if num.search(n.left.value):
                bad.append("line %d: '%%' formatting of a number" % n.lineno)
            elif re.search(r"%[sr]", n.left.value) and not (isinstance(n.right, ast.Name) and (
                    n.right.id in TEXT_NAMES or n.left.value.endswith(KEY_MESSAGE))):
                bad.append("line %d: '%%s' formatting of a value that may be a number" % n.lineno)
        if isinstance(n, ast.JoinedStr) and any(isinstance(v, ast.FormattedValue) for v in n.values):
            bad.append("line %d: an f-string" % n.lineno)
        if isinstance(n, ast.Call) and isinstance(n.func, ast.Attribute) and n.func.attr == "format":
            bad.append("line %d: .format(...)" % n.lineno)
        if isinstance(n, ast.Call) and isinstance(n.func, ast.Name):
            if n.func.id == "format":
                bad.append("line %d: format(x, ...)" % n.lineno)
            if n.func.id == "str" and not (len(n.args) == 1 and isinstance(n.args[0], ast.Name)
                                           and (n.args[0].id in TEXT_NAMES or n.args[0].id in caught)):
                bad.append("line %d: str(x) of a value that may be a number" % n.lineno)
            if n.func.id == "print" and any(not _is_text(a) for a in n.args):
                bad.append("line %d: print of something that is not a text for certain" % n.lineno)
            if n.func.id == "sprintf":
                called = True
                if not n.args or not _is_text(n.args[0]) or isinstance(n.args[0], ast.Call):
                    bad.append("line %d: sprintf with a format that is not a text constant" % n.lineno)
    if not called or not re.search(r"from pymacos\.design\.mltext import[^\n]*\bsprintf\b", src):
        bad.append("sprintf is not imported from pymacos.design.mltext and called")
    return bad


_ATTR_EXTREMES = {"max", "min", "argmax", "argmin", "nanmax", "nanmin", "nanargmax", "nanargmin", "amax", "amin",
                  "fmax", "fmin", "maximum", "minimum"}


def r2_problems(src):
    """R2: MATLAB's max and min are `mltext.mmax`, `mmin`, `mmax0`.  Flags a call of `max` / `min`, a method or a
    numpy function of the names in `_ATTR_EXTREMES` (`np.max`, `np.amax`, `np.fmin`, `np.maximum`, `a.argmax()`...),
    `sorted(...)` or `np.sort(...)` indexed `[0]` or `[-1]`, and an import of one of those names (`from numpy import amax`).  NOT SEEN: an extreme
    taken through an alias (`f = np.max; f(x)`, `getattr(np, 'max')`), `heapq.nlargest`, `x.sort()` then `x[0]`, and
    a `sorted` list indexed through a variable."""
    tree = ast.parse(src)
    bad = []
    for n in ast.walk(tree):
        if isinstance(n, ast.Call) and isinstance(n.func, ast.Name) and n.func.id in ("max", "min"):
            bad.append("line %d: %s(" % (n.lineno, n.func.id))
        if isinstance(n, ast.Call) and isinstance(n.func, ast.Attribute) and n.func.attr in _ATTR_EXTREMES:
            bad.append("line %d: .%s(" % (n.lineno, n.func.attr))
        if isinstance(n, ast.Subscript) and isinstance(n.value, ast.Call) and (
                (isinstance(n.value.func, ast.Name) and n.value.func.id == "sorted")
                or (isinstance(n.value.func, ast.Attribute) and n.value.func.attr == "sort")):
            ix = n.slice
            if isinstance(ix, ast.UnaryOp) and isinstance(ix.op, ast.USub) and isinstance(ix.operand, ast.Constant):
                ix = ast.Constant(value=-ix.operand.value)
            if isinstance(ix, ast.Constant) and ix.value in (0, -1):
                bad.append("line %d: sorted(...)[%d]" % (n.lineno, ix.value))
        if isinstance(n, ast.ImportFrom) and n.module in ("numpy", "builtins", "math"):
            for a in n.names:
                if a.name in _ATTR_EXTREMES:
                    bad.append("line %d: import of %s" % (n.lineno, a.name))
    return bad


_PRIVATE_GEOMETRY = {"write_geometry", "write_geometry_json_", "read_geometry", "load_geometry_", "_back", "_from_mat",
                     "_from_json", "colon_"}
_FILE_CALLS = {"dump", "dumps", "load", "loads", "loadmat", "savemat", "read_geometry_", "pickle"}


def r9_problems(src):
    """R9: one writer and one reader of the geometry file, `pymacos.design.geometry`.  Flags a function named as a private
    copy (`_PRIVATE_GEOMETRY`), a call of `json.dump(s)` / `json.load(s)`, `scipy.io.loadmat` / `savemat` or `pickle`
    in a template (a template reads and writes no data file of its own: the library does), a `.json` / `.mat`
    file opened with `open(...)`, and a use of `read_geometry` / `write_geometry` that is not imported from
    `pymacos.design.geometry`.  NOT SEEN: a copy under another name that reads the file through a library call the check
    does not know."""
    tree = ast.parse(src)
    bad = []
    for n in ast.walk(tree):
        if isinstance(n, ast.FunctionDef) and n.name in _PRIVATE_GEOMETRY:
            bad.append("line %d: defines %s" % (n.lineno, n.name))
        if isinstance(n, ast.Call) and isinstance(n.func, ast.Attribute) and n.func.attr in _FILE_CALLS \
                and isinstance(n.func.value, (ast.Name, ast.Attribute)):
            base = n.func.value.id if isinstance(n.func.value, ast.Name) else n.func.value.attr
            if base in ("json", "pickle", "io", "scipy", "sio"):
                bad.append("line %d: %s.%s(" % (n.lineno, base, n.func.attr))
        if isinstance(n, ast.Call) and isinstance(n.func, ast.Name) and n.func.id == "open" and n.args \
                and any(isinstance(c, ast.Constant) and isinstance(c.value, str) and c.value.lower().endswith((".json", ".mat"))
                        for c in ast.walk(n.args[0])):
            bad.append("line %d: open of a .json / .mat file" % n.lineno)
    uses = [n for n in ast.walk(tree) if isinstance(n, ast.Name) and n.id in ("read_geometry", "write_geometry")]
    if uses and not re.search(r"from pymacos\.design\.geometry import[^\n]*\b(read_geometry|write_geometry)\b", src):
        bad.append("read_geometry / write_geometry used and not imported from pymacos.design.geometry")
    return bad


def r4_problems(src):
    """R4: a range of MATLAB (`5:15`, `1.2:0.2:3.2`) is `mltext.colon`, never `np.arange` / `np.linspace` of
    constants (numpy's range does not give MATLAB's last bit).  Flags `np.arange(...)` / `numpy.arange(...)`
    whose arguments are all numeric constants, and any `np.linspace(...)` (MATLAB's is `pymacos.design.mlab.linspace`).  NOT SEEN: a MATLAB range whose ends are variables, and a plain
    `range(...)` of integers used as an index (which is not a MATLAB range of values)."""
    tree = ast.parse(src)
    bad = []
    for n in ast.walk(tree):
        if isinstance(n, ast.Call) and isinstance(n.func, ast.Attribute) and n.func.attr == "arange" \
                and n.args and all(isinstance(a, ast.Constant) or (isinstance(a, ast.UnaryOp) and isinstance(a.operand, ast.Constant))
                                   for a in n.args):
            bad.append("line %d: np.arange of constants (use mltext.colon)" % n.lineno)
        if isinstance(n, ast.Call) and isinstance(n.func, ast.Attribute) and n.func.attr == "linspace" \
                and isinstance(n.func.value, ast.Name) and n.func.value.id in ("np", "numpy"):
            bad.append("line %d: np.linspace (use pymacos.design.mlab.linspace)" % n.lineno)
    return bad


def r12_problems(src):
    """R12: a printed line that names a file names a file PYTHON writes: no `.mat` in a text that is printed
    (`print`, `sprintf`): the data files of a template are `.in`, `.json`, `.png`, `.txt`.  Flags a text constant
    with `.mat` or `.{in,mat}` in the arguments of a `print` or `sprintf`.  NOT SEEN: a file name built from
    pieces (`name + ext`), and a line that names a file Python does not write for another reason."""
    tree = ast.parse(src)
    bad = []
    for n in ast.walk(tree):
        if isinstance(n, ast.Call) and isinstance(n.func, ast.Name) and n.func.id in ("print", "sprintf"):
            for a in n.args:
                for c in ast.walk(a):
                    if isinstance(c, ast.Constant) and isinstance(c.value, str) and re.search(r"\.(\{[^}]*)?mat\b", c.value):
                        bad.append("line %d: a printed text names a .mat file" % n.lineno)
    return bad


_SCRIPT_NAME = re.compile(r"(?<![\w.])([A-Za-z_]\w*)\.m(?![\w(])")


def r11_problems(src):
    """R11: a line that points to another script names the Python file.  Flags every `NAME.m` in the source (a name
    that is a word, then `.m`, not followed by a word character or `(`), whatever NAME is and whatever word
    (`run`, `Run`, `see`, none) comes before it, in code, texts and comments.  NOT SEEN: a MATLAB file named
    without its ending (`run tma_3plus1_aoi_search`)."""
    return ["%s.m" % m.group(1) for m in _SCRIPT_NAME.finditer(src)]


@pytest.mark.parametrize("folder,script", SCRIPTS, ids=IDS)
def test_r1_no_percent_formatting_of_a_number_and_no_fstring(folder, script):
    src, _tree_ = _tree(folder, script)
    assert not r1_problems(src), "%s: %s" % (script, r1_problems(src))


@pytest.mark.parametrize("folder,script", SCRIPTS, ids=IDS)
def test_r2_no_python_max_min_where_matlabs_skips_a_nan(folder, script):
    src, _tree_ = _tree(folder, script)
    assert not r2_problems(src), "%s: %s (use mltext.mmax, mmin, mmax0)" % (script, r2_problems(src))


@pytest.mark.parametrize("folder,script", SCRIPTS, ids=IDS)
def test_r4_a_range_of_matlab_is_mltext_colon(folder, script):
    src, _tree_ = _tree(folder, script)
    assert not r4_problems(src), "%s: %s" % (script, r4_problems(src))


@pytest.mark.parametrize("line", ["m = np.arange(5, 16)", "m = np.arange(0.0, 1.0, 0.1)", "m = numpy.arange(-1, 3)",
                                  "m = np.linspace(0.0, 1.0, 5)", "m = np.linspace(a, b, n)"])
def test_r4_flags(line):
    assert r4_problems("import numpy as np\n" + line + "\n"), line


def test_r4_leaves_an_index_made_from_a_size_alone():
    assert not r4_problems("import numpy as np\nx = np.arange(v.size)\ny = colon(5, 15)\n")


@pytest.mark.parametrize("folder,script", SCRIPTS, ids=IDS)
def test_r12_a_printed_line_names_the_files_python_writes(folder, script):
    src, _tree_ = _tree(folder, script)
    assert not r12_problems(src), "%s: %s" % (script, r12_problems(src))


@pytest.mark.parametrize("line", ["print('  saved: a.{in,mat}')", "print(sprintf('saved %s', 'x.mat'))", "print('wrote b.mat')"])
def test_r12_flags(line):
    assert r12_problems(line + "\n"), line
    assert not r12_problems("print('  saved: a.{in,json}')\n")


def cli_problems(src):
    """The command line takes `--out` and `--no-figures` (the README says every script does; a script that draws
    nothing accepts it and ignores it).  Flags a source whose `ap.add_argument` calls lack either.  NOT SEEN: an
    option that is added but not passed to `main`."""
    tree = ast.parse(src)
    opts = {a.value for n in ast.walk(tree) if isinstance(n, ast.Call) and isinstance(n.func, ast.Attribute)
            and n.func.attr == "add_argument" for a in n.args if isinstance(a, ast.Constant)}
    return ["no %s option" % o for o in ("--out", "--no-figures") if o not in opts]


@pytest.mark.parametrize("folder,script", SCRIPTS, ids=IDS)
def test_every_script_takes_out_and_no_figures_on_the_command_line(folder, script):
    src, _tree_ = _tree(folder, script)
    assert not cli_problems(src), "%s: %s" % (script, cli_problems(src))


def test_cli_check_flags_a_missing_option():
    assert cli_problems("ap.add_argument('--out')\n") == ["no --no-figures option"]
    assert cli_problems("") == ["no --out option", "no --no-figures option"]
    assert not cli_problems("ap.add_argument('--out')\nap.add_argument('--no-figures')\n")


@pytest.mark.parametrize("folder,script", SCRIPTS, ids=IDS)
def test_r8_no_assert_statement(folder, script):
    _src, tree = _tree(folder, script)
    bad = [n.lineno for n in ast.walk(tree) if isinstance(n, ast.Assert)]
    assert not bad, "%s: assert at line %s: `python -O` drops it" % (script, bad)


@pytest.mark.parametrize("folder,script", SCRIPTS, ids=IDS)
def test_r9_no_private_geometry_reader_or_writer(folder, script):
    src, _tree_ = _tree(folder, script)
    assert not r9_problems(src), "%s: %s" % (script, r9_problems(src))


@pytest.mark.parametrize("folder,script", SCRIPTS, ids=IDS)
def test_r11_a_pointer_to_another_script_names_the_python_file(folder, script):
    src, _tree_ = _tree(folder, script)
    assert not r11_problems(src), "%s points to %s: name the .py file" % (script, r11_problems(src))


# --- each check sees a source that breaks its rule (no template, no engine) -------------------------------------------
GOOD = ("from pymacos.design.mltext import mmax, sprintf\n"
        "def f(x, out_dir):\n"
        "    exdir = str(out_dir)\n"
        "    print(sprintf('%.3f', mmax(x)[0]))\n"
        "    print('a text')\n")


def test_the_checks_accept_a_source_that_follows_the_rules():
    assert r1_problems(GOOD) == [] and r2_problems(GOOD) == [] and r9_problems(GOOD) == [] and r11_problems(GOOD) == []


@pytest.mark.parametrize("line", [
    "print(x)",                                  # a number printed as is
    "print(x, y)",
    "print(1.5)",
    "t = str(x)",                                # a number turned to text
    "t = format(x, '.3f')",
    "t = '%s' % x",
    "t = 'value %s' % (x,)",
    "t = '%5.3f' % x",
    "t = '{:.3f}'.format(x)",
    "t = f'{x}'",
    "fmt = '%.3f'\n    print(sprintf(fmt, x))",    # a format held in a variable
    "fmt = '%.3f'\n    t = fmt % x",
    "fmt = '{:.3f}'\n    t = fmt.format(x)",
    "k = 2.5\n    t = str(k)",                   # `k` and `e` are numbers in some templates: no name is text by its spelling
    "e = 2.5\n    t = 'value %r' % e",
    "print(sprintf(a + b, x))",
])
def test_r1_flags(line):
    src = "from pymacos.design.mltext import sprintf\ndef f(x, y, a, b):\n    " + line + "\n    print(sprintf('%d', x))\n"
    assert r1_problems(src), line


def test_r1_leaves_the_text_of_a_caught_error_and_the_unknown_parameter_message_alone():
    src = ("from pymacos.design.mltext import sprintf\ndef f(x, kw):\n    for k in kw:\n"
           "        raise TypeError('f.main() got an unexpected parameter %r' % k)\n"
           "    try:\n        g()\n    except ValueError as e:\n        t = str(e)\n    print(sprintf('%d', x))\n")
    assert not r1_problems(src), r1_problems(src)


def test_r1_flags_a_source_that_never_calls_sprintf():
    assert r1_problems("print('a text')\n")
    assert r1_problems("from pymacos.design.mltext import sprintf\nprint('a text')\n")      # imported, not called


@pytest.mark.parametrize("line", ["m = np.amax(x)", "m = np.amin(x)", "m = np.fmax(x, y)", "m = np.fmin(x, y)", "m = np.max(x)",
                                  "m = max(x)", "m = x.argmax()", "m = sorted(x)[0]", "m = sorted(x)[-1]",
                                  "m = sorted(x, reverse=True)[0]", "from numpy import amax", "m = np.maximum(x, y)",
                                  "m = np.minimum(x, 0.0)", "m = np.sort(x)[0]", "m = np.sort(x)[-1]"])
def test_r2_flags(line):
    assert r2_problems("import numpy as np\n" + line + "\n"), line


def test_r2_leaves_a_sorted_list_indexed_otherwise_and_mmax_alone():
    assert not r2_problems("import numpy as np\nm = sorted(x)[1]\nn = mmax(x)[0]\n")


@pytest.mark.parametrize("line", ["import json\nj = json.load(fh)", "import json\njson.dump(d, fh)",
                                  "import scipy.io\nd = scipy.io.loadmat(p)", "import scipy.io\nscipy.io.savemat(p, d)",
                                  "import pickle\npickle.load(fh)", "fh = open('g.json')", "fh = open(os.path.join(d, 'x.mat'))",
                                  "def read_geometry(p):\n    return 1", "def _from_json(v):\n    return v",
                                  "g = read_geometry(p)"])
def test_r9_flags(line):
    assert r9_problems(line + "\n"), line


def test_r9_accepts_the_imported_one_reader():
    assert not r9_problems("from pymacos.design.geometry import read_geometry\ng = read_geometry(p)\n")


@pytest.mark.parametrize("text", ["print('run tma_3plus1_optimize.m')", "print('Run sz_tma.m')", "# see wf2_freeform.m",
                                  "print('run freeform_unobscured.m first')", "print('see foo.m')", "x = 'bar.m'"])
def test_r11_flags(text):
    assert r11_problems(text + "\n"), text


def test_r11_leaves_python_names_alone():
    assert not r11_problems("print('run tma_3plus1_optimize.py')\nm.main(out)\nz = 1\n")


@pytest.mark.parametrize("folder,script", SCRIPTS, ids=IDS)
def test_r7_the_path_guard_finds_the_library_beside_a_namespace_folder(tmp_path, folder, script):
    # a folder `pymacos` with no __init__ in the working folder is a namespace package: `import pymacos` succeeds on
    # it, and only `import pymacos.design.telescope` (the pilot's guard) sends the template to look for the library's folder
    (tmp_path / "pymacos").mkdir()
    code = ("import importlib.util, sys\n"
            "s = importlib.util.spec_from_file_location('t', sys.argv[1]); m = importlib.util.module_from_spec(s)\n"
            "s.loader.exec_module(m)\n"
            "import pymacos.design.telescope\n"
            "print('imported', hasattr(m, 'main'), pymacos.design.telescope.__file__)\n")
    env = {k: v for k, v in os.environ.items() if k != "PYTHONPATH"}
    r = subprocess.run([sys.executable, "-B", "-c", code, C.template_path_in(folder, script)], cwd=str(tmp_path),
                       env=env, capture_output=True, text=True)
    assert r.returncode == 0 and r.stdout.startswith("imported True"), r.stdout + r.stderr[-1500:]
    assert not r.stdout.split()[-1].startswith(str(tmp_path))          # the library, not the decoy folder
