"""Tests of tools/gen_reference.py (no engine, no pymacos import; pandoc only where marked)."""
import ast
import importlib.util
import os
import sys
import re
import shutil
import subprocess
from pathlib import Path

import pytest

TOOLS = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("gen_reference", TOOLS / "gen_reference.py")
gr = importlib.util.module_from_spec(spec)
spec.loader.exec_module(gr)

RULE = "# " + "-" * 40


def fake(*parts):
    return "\n".join(parts) + "\n"


def entries(out, level="####"):
    return re.findall(rf"^{level} (.*)$", out, re.M)


def fences(text):
    """CommonMark fenced blocks of text: list of (info, body).  An opening fence is a line of >= 3
    backticks (+ info); it is closed by the next line of only backticks, at least as many."""
    blocks, lines, i = [], text.split("\n"), 0
    while i < len(lines):
        m = re.match(r"^(`{3,})(\S*)$", lines[i])
        if not m:
            i += 1
            continue
        n, info, body, i = len(m.group(1)), m.group(2), [], i + 1
        while i < len(lines) and not re.match(rf"^`{{{n},}}\s*$", lines[i]):
            body.append(lines[i])
            i += 1
        assert i < len(lines), "fence never closed"
        blocks.append((info, "\n".join(body)))
        i += 1
    return blocks


# ---------------------------------------------------------------- 1 grouping
GROUPED = fake(
    "def early():", '    "Before any banner."', "",
    RULE, "# [ ] Alpha Group", RULE, "#     [ ] a_one   first", "",
    "def a_one():", '    "A one."', "",
    "def _hidden():", '    "Private."', "",
    "class Public:", '    "A class."', "",
    "class _Hidden:", "    pass", "",
    RULE, "#     [x] listed_first    foo", "#     [x] listed_second", RULE, "",
    "def listed_first():", '    "Listed."', "",
    RULE, "# [ ] Beta Group", RULE, "",
    "def b_one():", '    "B."', "",
)


def test_grouping_titles_lists_and_private(monkeypatch):
    monkeypatch.setitem(gr.GROUP_TITLES, "listed_first", "Listed Group")
    items = gr.read_module(GROUPED, "macos")
    got = [(i["name"], i["kind"], i["group"]) for i in items]
    assert got == [("early", "function", "Ungrouped"),
                   ("a_one", "function", "Alpha Group"),
                   ("Public", "class", "Alpha Group"),
                   ("listed_first", "function", "Listed Group"),
                   ("b_one", "function", "Beta Group")]


def test_untitled_banner_without_table_entry_names_first_function():
    with pytest.raises(ValueError) as e:
        gr.read_module(GROUPED, "macos")
    assert "listed_first" in str(e.value)
    assert "listed_second" not in str(e.value)


def test_indented_list_first_line_is_not_a_title(monkeypatch):
    # "#     [ ] x" (list entry, deep indent) must not become the group name "x"
    monkeypatch.setitem(gr.GROUP_TITLES, "x", "Titled By Table")
    src = fake(RULE, "#     [ ] x", "#     [ ] y", RULE, "", "def x():", "    pass")
    assert gr.read_module(src, "macos")[0]["group"] == "Titled By Table"


PROSE = fake(RULE, "# [ ] Real Title", RULE, "", "def f():", "    pass", "",
             RULE, "# Bound for some reason, this is prose that runs", "# on to a second line", RULE, "",
             "def g():", "    pass")


def test_unknown_rule_led_block_raises_naming_the_line():
    with pytest.raises(ValueError) as e:
        gr.read_module(PROSE, "macos")
    assert "line 8" in str(e.value) and "Bound for some reason" in str(e.value)


def test_not_a_group_block_is_ignored(monkeypatch):
    monkeypatch.setattr(gr, "NOT_A_GROUP", {"Bound for some reason, this is prose that runs"})
    assert [i["group"] for i in gr.read_module(PROSE, "macos")] == ["Real Title", "Real Title"]


def test_not_a_group_title_block_does_not_change_the_group(monkeypatch):
    monkeypatch.setattr(gr, "NOT_A_GROUP", {"Status"})
    src = fake(RULE, "# [ ] Real Title", RULE, "", "def f():", "    pass", "",
               RULE, "# Status", RULE, "", "def g():", "    pass")
    assert [i["group"] for i in gr.read_module(src, "macos")] == ["Real Title", "Real Title"]
    monkeypatch.setattr(gr, "NOT_A_GROUP", set())
    assert [i["group"] for i in gr.read_module(src, "macos")] == ["Real Title", "Status"]


def test_real_prose_block_needs_its_notagroup_entry(monkeypatch):
    assert gr.read_module(MACOS, "macos")
    monkeypatch.setattr(gr, "NOT_A_GROUP", set())
    with pytest.raises(ValueError, match="Bound 2026-10-16"):
        gr.read_module(MACOS, "macos")


# ---------------------------------------------------------------- 2 signatures
SIGSRC = '''
def f(a, b: int = 3, /, c='x|y', *args, d: str = "`q`", e=None, **kw) -> dict | None:
    """Doc."""
def g(*, k: float = 1.5):
    """Doc."""
def h():
    """Doc."""
'''


def test_signatures_roundtrip_and_literals():
    items = gr.read_module(SIGSRC, "toolbox")
    sig = {i["name"]: gr.signature(i) for i in items}
    assert sig["h"] == "toolbox.h()"
    assert sig["g"].startswith("toolbox.g(*, k")
    s = sig["f"]
    assert s.startswith("toolbox.f(a, b") and s.endswith("-> dict | None")
    assert "'x|y'" in s and "`q`" in s and "*args" in s and "**kw" in s and ", /," in s
    # the signature is valid Python and describes the same arguments as the source
    body = s[len("toolbox."):]
    again = ast.parse("def " + body + ": pass").body[0]
    orig = ast.parse(SIGSRC).body[0]
    assert ast.dump(again.args) == ast.dump(orig.args)
    assert ast.dump(again.returns) == ast.dump(orig.returns)


def test_class_signature():
    items = gr.read_module('class K(Base):\n    "Doc."\n', "toolbox")
    assert gr.signature(items[0]) == "class K"


# ---------------------------------------------------------------- 3 docstrings
def test_first_paragraph_escaped_rest_fenced():
    src = ('def f(x):\n'
           '    """Use *star* and a_b <tag> x|y $5 [r] #1 ^ ~ `t`\n'
           '    - not a list, and 2. not either\n'
           '\n'
           '    Rest:\n'
           '        indented *line* stays\n'
           '    """\n')
    out = gr.render_reference({"macos": src})
    assert ("Use \\*star\\* and a\\_b \\<tag\\> x\\|y \\$5 \\[r\\] \\#1 \\^ \\~ \\`t\\`\n"
            "\\- not a list, and 2. not either") in out
    blocks = fences(out)
    assert blocks[0][0] == "python"
    assert blocks[1] == ("text", "Rest:\n    indented *line* stays")


def test_leading_digit_dot_is_escaped():
    src = 'def f():\n    """Intro\n    1. second line\n    """\n'
    out = gr.render_reference({"macos": src})
    assert "Intro\n1\\. second line" in out


def test_no_docstring_line():
    out = gr.render_reference({"macos": "def f(x):\n    return x\n"})
    assert "*No docstring.*" in out and len(fences(out)) == 1


def test_docstring_with_fence_does_not_end_block_early():
    rest = "Example:\n```python\nx = 1\n```\n````\nfour\n````"
    src = 'def f():\n    """Intro.\n\n    ' + rest.replace("\n", "\n    ") + '\n    """\n'
    out = gr.render_reference({"macos": src})
    blocks = fences(out)
    assert [b[0] for b in blocks] == ["python", "text"]
    assert blocks[1][1] == rest
    # the opening fence is longer than any run inside the docstring
    assert re.search(r"^`{5}text$", out, re.M)


# ---------------------------------------------------------------- 4 audit rules
AUDIT = '''
def nodoc(a):
    return a
def oneline(a):
    """Does a thing with a."""
def oneline_noargs():
    """Does a thing."""
def missing(alpha, beta, *args, **kw):
    """Takes alpha.

    More text about nothing in particular.
    """
def noret(a):
    """Doc about a.

    Second paragraph.
    """
    return a * 2
def retnone(a):
    """Doc about a.

    Second paragraph.
    """
    return None
def nested(a):
    """Doc about a.

    Second paragraph.
    """
    def inner():
        return 5
    return None
def clean(a, b):
    """Add a and b.

    Returns:
        the sum of a and b
    """
    return a + b
'''


def test_audit_rules_one_function_each():
    res = {i["name"]: gr.audit_function(i["node"]) for i in gr.read_module(AUDIT, "macos")}
    assert res["nodoc"] == [("none", "")]
    assert res["oneline"] == [("one-line", "")]
    assert res["oneline_noargs"] == []
    assert res["missing"] == [("param", "beta")]
    assert res["noret"] == [("returns", "")]
    assert res["retnone"] == []
    assert res["nested"] == []
    assert res["clean"] == []


def test_audit_param_whole_word_only():
    src = 'def f(a):\n    """Uses data, not the name.\n\n    More."""\n'
    assert gr.audit_function(ast.parse(src).body[0]) == [("param", "a")]


def test_audit_file_totals():
    out = gr.render_audit({"macos": AUDIT})
    assert "Functions listed: 8. Functions with at least one finding: 4." in out
    assert "none 1, one-line 1, param 1, returns 1." in out
    rows = [r for r in out.split("\n") if r.startswith("| macos.py")]
    assert len(rows) == 4


# ---------------------------------------------------------------- 5-7 the real files
REAL = gr.read_sources()
GROUPS = gr.read_groups()
MACOS = (gr.PYMACOS / "macos.py").read_text()


def test_real_macos_every_public_function_once():
    out = gr.render_reference(REAL, GROUPS)
    names = re.findall(r"^def ([A-Za-z]\w*)", MACOS, re.M)
    assert len(names) == len(re.findall(r"^def [A-Za-z]", MACOS, re.M)) > 100
    listed = re.findall(r"^macos\.(\w+)\(", out, re.M)
    assert sorted(listed) == sorted(names)
    assert len(set(listed)) == len(listed)
    assert not re.findall(r"^macos\._", out, re.M)
    classes = re.findall(r"^class ([A-Za-z]\w*)", MACOS, re.M)
    # view.py's own public classes are listed too (its __all__ names them): the warning OutlineReplaced
    view = (gr.PYMACOS / "view.py").read_text()
    view_all = re.findall(r"'(\w+)'", view.split("__all__", 1)[1].split("]", 1)[0])
    classes += [c for c in re.findall(r"^class ([A-Za-z]\w*)", view, re.M) if c in view_all]
    assert "OutlineReplaced" in classes
    assert sorted(re.findall(r"^class (\w+)$", out, re.M)) == sorted(classes)
    macos_entries = [e for e in entries(out)]
    assert len(macos_entries) >= len(names) + len(classes)


def test_real_private_names_absent():
    out = gr.render_reference(REAL, GROUPS)
    for p in re.findall(r"^def (_\w+)", MACOS, re.M):
        assert f"{p}(" not in "\n".join(re.findall(r"^macos\.\S+", out, re.M))
        assert "#### " + p.replace("_", "\\_") not in out


def test_committed_files_in_sync():
    design = gr.read_design()
    assert gr.render_reference(REAL, GROUPS, design).encode() == (gr.OUT_REF).read_bytes()
    assert gr.render_audit(REAL, design).encode() == (gr.OUT_AUDIT).read_bytes()


def test_deterministic_and_plain():
    a, b = gr.render_reference(REAL, GROUPS), gr.render_reference(REAL, GROUPS)
    assert a == b and gr.render_audit(REAL) == gr.render_audit(REAL)
    for t in (a, gr.render_audit(REAL)):
        assert "\r" not in t and "/home/" not in t


# ---------------------------------------------------------------- 8 view.py
def test_view_absent_and_present(tmp_path):
    (tmp_path / "macos.py").write_text("def a():\n    'A.'\n")
    assert gr.read_sources(tmp_path)["view"] is None
    base = {"macos": "def a():\n    'A.'\n", "toolbox": "def t():\n    'T.'\n"}
    out0 = gr.render_reference({**base, "view": None})
    assert "### view" not in out0 and not re.search(r"^view\.\w+\(", out0, re.M)
    out1 = gr.render_reference({**base, "view": "def show(x):\n    'Show x.'\n"})
    assert "### view" in out1 and "view.show(x)" in out1
    assert out1.index("### toolbox") < out1.index("### view")
    assert "lists 3 functions" in out1 and "lists 2 functions" in out0


# ---------------------------------------------------------------- pandoc reads the text back
@pytest.mark.skipif(shutil.which("pandoc") is None, reason="pandoc not installed")
def test_escaped_paragraph_reads_back_as_the_original():
    para = "Use *star* and a_b <tag> x|y\n- dash -- here ... done @user 1. one"
    md = gr.escape(para)
    plain = subprocess.run(["pandoc", "-f", "markdown", "-t", "plain", "--wrap=none"],
                           input=md, capture_output=True, text=True, check=True).stdout
    assert plain.split() == para.split()


# ---------------------------------------------------------------- the editorial group map
MAPPED = fake(
    RULE, "# [ ] Alpha", RULE, "",
    "def a1():", "    'A1.'", "def a2():", "    'A2.'", "def a3():", "    'A3.'", "",
    RULE, "# [ ] System requests / more", RULE, "",
    "def c1():", "    'C1.'", "def c2():", "    'C2.'", "def c3():", "    'C3.'", "",
)


def group_lists(out):
    res, cur = {}, None
    for line in out.split("\n"):
        if line.startswith("### "):
            cur = line[4:]
            res[cur] = []
        elif line.startswith("#### "):
            res[cur].append(line[5:])
    return res


def test_map_moves_functions_in_file_order_and_orders_groups():
    mp = "Zed: c3 c1\nBee: a2\nOther: c2\n"
    out = gr.render_reference({"macos": MAPPED, "toolbox": "def t():\n    'T.'\n"}, mp)
    g = group_lists(out)
    assert list(g) == ["Alpha", "Zed", "Bee", "Other", "toolbox"]
    assert g["Alpha"] == ["a1", "a3"]
    assert g["Zed"] == ["c3", "c1"]            # the file's order, not the source order
    assert g["Bee"] == ["a2"] and g["Other"] == ["c2"]


def test_emptied_banner_group_not_printed():
    mp = "Moved: a1 a2 a3 c1 c2 c3\n"
    g = group_lists(gr.render_reference({"macos": MAPPED}, mp))
    assert list(g) == ["Moved"]
    assert g["Moved"] == ["a1", "a2", "a3", "c1", "c2", "c3"]


def test_map_error_unknown_name():
    with pytest.raises(ValueError, match="nosuch"):
        gr.render_reference({"macos": MAPPED}, "G: c1 c2 c3 nosuch\n")


def test_map_error_private_or_class_name_is_unknown():
    src = MAPPED + "def _p():\n    pass\nclass K:\n    pass\n"
    for nm in ("_p", "K"):
        with pytest.raises(ValueError, match=nm):
            gr.render_reference({"macos": src}, f"G: c1 c2 c3 {nm}\n")


def test_map_error_name_twice():
    with pytest.raises(ValueError, match="c1.*twice"):
        gr.render_reference({"macos": MAPPED}, "G: c1 c2 c3\nH: c1\n")


def test_map_error_catch_all_function_unnamed():
    with pytest.raises(ValueError, match="c3"):
        gr.render_reference({"macos": MAPPED}, "G: c1 c2\n")


def test_map_applies_to_macos_only():
    tb = "def tb1():\n    'T.'\n"
    out = gr.render_reference({"macos": MAPPED, "toolbox": tb}, "G: c1 c2 c3\n")
    g = group_lists(out)
    assert g["toolbox"] == ["tb1"] and g["G"] == ["c1", "c2", "c3"]


def _expected_entries():
    """Public top-level functions + classes of the real files, counted by regex; a module that declares
    `__all__` counts exactly the names it lists."""
    n = 0
    for mod in ("macos", "toolbox", "view"):
        t = REAL[mod]
        if t is not None:
            declared = gr.module_all(ast.parse(t))
            if declared is not None:
                n += len(declared)
            else:
                n += len(re.findall(r"^def [A-Za-z]", t, re.M)) + len(re.findall(r"^class [A-Za-z]", t, re.M))
    return n


def test_real_nothing_public_hidden_from_the_line_count():
    for mod in ("macos", "toolbox", "view"):
        t = REAL[mod]
        if t is None:
            continue
        assert not re.search(r"^async def ", t, re.M)
        for node in ast.parse(t).body:
            if isinstance(node, (ast.If, ast.Try, ast.With)):
                for sub in ast.walk(node):
                    if isinstance(sub, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
                        assert sub.name.startswith("_"), (mod, sub.name, sub.lineno)


def test_real_groups_are_small_and_named():
    g = group_lists(gr.render_reference(REAL, GROUPS))
    for title, names in g.items():
        assert len(names) <= 15, (title, len(names))
        assert not title.startswith("System requests")
        assert title not in ("internal functions", "System Perturbation", "Optical System Analysis")
    assert "Ungrouped" not in g
    assert sum(len(v) for v in g.values()) == _expected_entries()


def test_real_main_exits_nonzero_and_writes_nothing_on_bad_map(tmp_path, monkeypatch):
    bad = tmp_path / "g.txt"
    bad.write_text("G: nosuchfunction\n")
    monkeypatch.setattr(gr, "GROUPS_FILE", bad)
    monkeypatch.setattr(gr, "read_groups", lambda path=bad: gr.Path(path).read_text())
    monkeypatch.setattr(gr, "OUT_REF", tmp_path / "r.md")
    monkeypatch.setattr(gr, "OUT_AUDIT", tmp_path / "a.md")
    assert gr.main([]) == 1
    assert not (tmp_path / "r.md").exists() and not (tmp_path / "a.md").exists()


# ---------------------------------------------------------------- async, nested, titles with ": "
def test_async_function_listed_with_prefix():
    src = "async def go(a):\n    'Go a.'\n"
    out = gr.render_reference({"macos": src})
    assert "async macos.go(a)" in out
    assert [i["name"] for i in gr.read_module(src, "macos")] == ["go"]


@pytest.mark.parametrize("head", ["if True:", "try:", "with open('x') as f:"])
def test_public_def_nested_in_compound_statement_raises(head):
    tail = "\nexcept Exception:\n    pass" if head == "try:" else ""
    src = f"{head}\n    def hidden():\n        'H.'\n{tail}\n"
    with pytest.raises(ValueError, match="hidden"):
        gr.read_module(src, "toolbox")


def test_private_def_nested_is_fine():
    assert gr.read_module("if True:\n    def _p():\n        pass\n", "toolbox") == []


def test_map_title_may_contain_colon_space():
    assert gr.parse_groups("Element Surface Properties: Conic: elt_kc elt_kr\n") == [
        ("Element Surface Properties: Conic", ["elt_kc", "elt_kr"])]
    g = group_lists(gr.render_reference(
        {"macos": fake(RULE, "# [ ] Alpha", RULE, "", "def a():", "    'A.'", "def b():", "    'B.'")},
        "Top: Sub: b\n"))
    assert g == {"Alpha": ["a"], "Top: Sub": ["b"]}


# ---------------------------------------------------------------- heading ids
def test_heading_id_rule():
    assert gr.heading_id("Polarization and Coatings") == "polarization-and-coatings"
    assert gr.heading_id("System requests / a: b ...") == "system-requests--a-b-..."
    assert gr.heading_id("elt_grid") == "elt_grid"
    assert gr.heading_id("11 Section") == "section"


def test_heading_id_collision_raises():
    src = fake(RULE, "# [ ] Polarization", RULE, "", "def polarization():", "    'P.'")
    with pytest.raises(ValueError, match="same pandoc id 'polarization'"):
        gr.render_reference({"macos": src})
    with pytest.raises(ValueError, match="same pandoc id"):
        gr.render_reference({"macos": "def Abc():\n    'A.'\ndef abc():\n    'B.'\n"})


# ---------------------------------------------------------------- the opening paragraph
def test_intro_names_only_files_read():
    one = gr.render_reference({"macos": "def a():\n    'A.'\n"})
    assert "`macos.py` in" in one and "toolbox" not in one and "when it exists" not in one
    assert "`help(pymacos.macos.<name>)` for the macos functions prints" in one
    two = gr.render_reference({"macos": "def a():\n    'A.'\n", "toolbox": "def t():\n    'T.'\n"})
    assert "`macos.py` and `toolbox.py`" in two
    assert "`help(pymacos.toolbox.<name>)` for the toolbox ones" in two
    three = gr.render_reference({"macos": "def a():\n    'A.'\n", "toolbox": "def t():\n    'T.'\n",
                                 "view": "def v():\n    'V.'\n"})
    assert "`macos.py`, `toolbox.py` and `view.py`" in three and "pymacos.view.<name>" in three


# ---------------------------------------------------------------- escaping, read back by pandoc
needs_pandoc = pytest.mark.skipif(shutil.which("pandoc") is None, reason="pandoc is not on PATH")

ESC_CASES = [
    "2026. text", "12345) text", "iv. text", "(a) text", "(1) text", "A. text", "1. text",
    "Don't say \"no\" & go", "a -- b --- c ... d", "- dash first", "+ plus first", ": colon first",
    "= equals first", "# hash", "> quote", "Use *star* a_b <tag> x|y $5 [r] ~t~ ^s^ `c` @user",
    "line one\n2026. line two\n(a) line three\n- line four", "back\\slash", "![img](u)", "Eg. fine",
]


def test_escape_string_level():
    assert gr.escape("2026. text") == "2026\\. text"
    assert gr.escape("12345) text") == "12345\\) text"
    assert gr.escape("iv. text") == "iv\\. text"
    assert gr.escape("(a) text") == "(a\\) text"
    assert gr.escape("it's \"q\" & x") == "it\\'s \\\"q\\\" \\& x"


@needs_pandoc
@pytest.mark.parametrize("text", ESC_CASES)
def test_escape_read_back_by_pandoc(text):
    plain = subprocess.run(["pandoc", "-f", "markdown", "-t", "plain", "--wrap=none"],
                           input=gr.escape(text), capture_output=True, text=True, check=True).stdout
    assert plain.split() == text.split()


# ---------------------------------------------------------------- __all__
ALLSRC = ("__all__ = ['b', 'a']\n"
          "def a():\n    'A.'\n"
          "def b():\n    'B.'\n"
          "def c():\n    'C, public by name but not in __all__.'\n"
          "def _d():\n    'D, private but in __all__ below.'\n")


def test_all_lists_exactly_its_names_in_source_order():
    assert [i["name"] for i in gr.read_module(ALLSRC, "view")] == ["a", "b"]
    src = ALLSRC.replace("['b', 'a']", "('_d', 'c')")
    assert [i["name"] for i in gr.read_module(src, "view")] == ["c", "_d"]


def test_module_without_all_is_read_as_before():
    src = ALLSRC.split("\n", 1)[1]
    assert [i["name"] for i in gr.read_module(src, "view")] == ["a", "b", "c"]
    # an __all__ that is not a plain list of string constants does not count
    src2 = "__all__ = ['a'] + ['b']\n" + src
    assert [i["name"] for i in gr.read_module(src2, "view")] == ["a", "b", "c"]


def test_all_naming_an_undefined_name_is_an_error_and_writes_nothing(tmp_path, monkeypatch):
    src = ALLSRC.replace("['b', 'a']", "['b', 'ghost']")
    with pytest.raises(ValueError, match="ghost"):
        gr.read_module(src, "view")
    monkeypatch.setattr(gr, "read_sources", lambda: {"macos": None, "toolbox": None, "view": src})
    monkeypatch.setattr(gr, "OUT_REF", tmp_path / "r.md")
    monkeypatch.setattr(gr, "OUT_AUDIT", tmp_path / "a.md")
    monkeypatch.setattr(gr, "read_groups", lambda path=None: "")
    assert gr.main([]) == 1
    assert not (tmp_path / "r.md").exists() and not (tmp_path / "a.md").exists()


def test_all_naming_a_non_function_is_left_out_and_listed_in_the_audit():
    src = ("__all__ = ['a', 'LIMIT']\nLIMIT = 3\n"
           "def a():\n    'A.'\n")
    assert [i["name"] for i in gr.read_module(src, "view")] == ["a"]       # no error, not listed
    assert gr.all_left_out(src) == ["LIMIT"]
    audit = gr.render_audit({"macos": None, "toolbox": None, "view": src})
    assert "Left out of the reference" in audit and "`view.py`: `LIMIT`" in audit
    assert "Left out" not in gr.render_audit({"macos": None, "toolbox": None, "view": ALLSRC})


# ---------------------------------------------------------------- the design layer
MADE_UP = {
    "alpha.py": ("'Alpha module text: the rules of this file.'\n"
                 "def both(a, b=2):\n    'Both.\\n\\n    Element 3 is 1-based.  See the module text.'\n"
                 "def only_py():\n    'Only in Python.'\n"
                 "def _hidden():\n    'Private.'\n"),
    "base.py": ("class Base:\n"
                "    def inherited(self, x):\n        'Inherited method.'\n"
                "    def trailing_(self):\n        'Not public.'\n"
                "    def _lead(self):\n        'Not public.'\n"
                "    @property\n    def prop(self):\n        'A property.'\n        return 1\n"
                "    @prop.setter\n    def prop(self, v):\n        pass\n"
                "    @classmethod\n    def make(cls, path):\n        'Made.'\n"),
    "sub/__init__.py": "",
    "sub/thing.py": ("from ..base import Base\n\n\n"
                     "class Thing(Base):\n    'A thing.'\n"
                     "    def own(self):\n        'Own.'\n"
                     "    def inherited(self, x):\n        'Overridden.'\n"),
}
MADE_UP_M = ["both", "Thing", "only_ml"]


@pytest.fixture
def made_up(tmp_path):
    ml = tmp_path / "ml"
    (ml / "private").mkdir(parents=True)
    for n in ("both", "Thing", "only_ml"):
        (ml / f"{n}.m").write_text("function x = " + n + "\nend\n")
    (ml / "private" / "hidden.m").write_text("function hidden\nend\n")
    (ml / "alpha_note.txt").write_text("not a function\n")
    return ml


def made_design(ml, listing):
    return {"pkg": MADE_UP, "list": listing, "matlab": gr.matlab_public_names([(ml, None)])}


def test_rule_listed_not_ported_and_py_only(made_up):
    names = gr.matlab_public_names([(made_up, None)])
    assert names == sorted(MADE_UP_M)                        # private/ and the .txt are not public names
    listed, missing = gr.design_rule(MADE_UP, names)
    assert sorted(n for _g, _r, n in listed) == ["Thing", "both"]
    assert missing == ["only_ml"]                            # only in MATLAB: not ported
    assert "only_py" not in [n for _g, _r, n in listed]      # only in Python: not listed
    assert {n: r for _g, r, n in listed} == {"both": "alpha.py", "Thing": "sub/thing.py"}


def test_rule_places_by_module_and_defaults(made_up, monkeypatch):
    monkeypatch.setitem(gr.MODULE_GROUP, "sub", "The offset imager")
    listed, _ = gr.design_rule(MADE_UP, gr.matlab_public_names([(made_up, None)]))
    assert {n: g for g, _r, n in listed} == {"both": gr.DEFAULT_GROUP, "Thing": "The offset imager"}
    d = made_design(made_up, gr.design_list_text(listed))
    assert "- `both` (alpha.py)" in gr.render_audit({"macos": None, "toolbox": None, "view": None}, d)


def test_rule_name_defined_twice_is_an_error(made_up):
    pkg = dict(MADE_UP, **{"zeta.py": "def both():\n    'Again.'\n"})
    with pytest.raises(ValueError, match="both"):
        gr.design_rule(pkg, ["both"])


def test_rename_is_the_one_in_the_table(made_up, monkeypatch):
    monkeypatch.setitem(gr.RENAMES, "only_ml", ("alpha.py", "only_py"))
    listed, missing = gr.design_rule(MADE_UP, ["only_ml"])
    assert [(r, n) for _g, r, n in listed] == [("alpha.py", "only_py")] and missing == []


def test_class_methods_inherited_and_underscores(made_up):
    methods, unresolved = gr.class_methods(MADE_UP, "sub/thing.py", "Thing")
    got = {(n, k): (rel, cls) for k, n, rel, cls, _fn in methods}
    assert got == {("own", "method"): ("sub/thing.py", "Thing"),
                   ("inherited", "method"): ("sub/thing.py", "Thing"),     # the subclass's own wins
                   ("prop", "property"): ("base.py", "Base"),              # one entry; the setter is no second
                   ("make", "classmethod"): ("base.py", "Base")}
    assert [n for _k, n, *_ in methods] == ["own", "inherited", "prop", "make"]
    assert unresolved == []
    assert not [n for _k, n, *_ in methods if n.endswith("_") or n.startswith("_")]


def test_unresolved_base_is_reported():
    pkg = {"m.py": "class A(dict):\n    def go(self):\n        'G.'\n"}
    methods, unresolved = gr.class_methods(pkg, "m.py", "A")
    assert [n for _k, n, *_ in methods] == ["go"] and unresolved == ["dict"]


def test_design_part_entries_property_and_classmethod(made_up):
    listed, _ = gr.design_rule(MADE_UP, gr.matlab_public_names([(made_up, None)]))
    out = gr.render_reference({"macos": "def a():\n    'A.'\n"}, None,
                              made_design(made_up, gr.design_list_text(listed)))
    assert "### The design layer (pymacos.design)" in out
    assert ("It lists 1 functions and 1 classes, with the classes' 3 methods and 1 properties, "
            "and the text of 1 modules that those docstrings refer to.") in out
    assert "Element numbers are 1-based as in MATLAB." in out and "docstrings below say so" not in out
    assert "also a name" not in out and "also names" not in out       # no name shared with the binding here
    assert "pymacos.design.alpha.both(a, b=2)" in out
    assert "class pymacos.design.sub.thing.Thing" in out
    assert "property pymacos.design.sub.thing.Thing.prop" in out
    assert "pymacos.design.sub.thing.Thing.make(path)" in out        # cls dropped from a classmethod
    assert "pymacos.design.sub.thing.Thing.inherited(self, x)" in out
    assert "#### Thing.make" in out and "#### Thing.trailing" not in out
    assert "Thing.trailing_" not in out and "Thing.\\_lead" not in out
    assert "`import pymacos.design.alpha`, then `help(pymacos.design.alpha.both)`" in out
    assert "A second part, The design layer (`pymacos.design`), follows these groups." in out
    assert "#### Module pymacos.design.alpha" in out and "Alpha module text: the rules of this file." in out
    assert out.count("#### Module ") == 1                              # sub/thing.py has no such reference
    assert "### Design layer: Reports and helpers" in out


def test_design_audit_lists_not_ported_and_missing_docstrings(made_up):
    pkg = dict(MADE_UP, **{"nodoc.py": "def nodoc_fn(a):\n    pass\n"})
    (made_up / "nodoc_fn.m").write_text("function nodoc_fn\nend\n")
    listed, _ = gr.design_rule(pkg, gr.matlab_public_names([(made_up, None)]))
    d = {"pkg": pkg, "list": gr.design_list_text(listed), "matlab": gr.matlab_public_names([(made_up, None)])}
    audit = gr.render_audit({"macos": None, "toolbox": None, "view": None}, d)
    part = audit.split("## The design layer (pymacos.design)")[1]
    assert "1 of the 4 MATLAB public names" in part and "- `only_ml`" in part
    assert "- `nodoc_fn` (nodoc.py)" in part.split("### Listed names with no docstring")[1]
    assert "| nodoc.py | `nodoc_fn` | 1 | none |" in part
    assert "`Thing.make`" not in part.split("### Listed names with no docstring")[1]


def test_list_file_round_trip_and_errors(made_up):
    listed, _ = gr.design_rule(MADE_UP, gr.matlab_public_names([(made_up, None)]))
    text = gr.design_list_text(listed)
    assert gr.parse_design_list(text) == [tuple(e) for e in listed]
    with pytest.raises(ValueError, match="not a group"):
        gr.parse_design_list("Nowhere | a.py | f\n")
    with pytest.raises(ValueError, match="line 1"):
        gr.parse_design_list("only two | parts\n")
    stale = text.replace("| both", "| gone")
    with pytest.raises(ValueError, match="gone"):
        gr.render_reference({"macos": None}, None, made_design(made_up, stale))
    with pytest.raises(ValueError, match="--design-list"):
        gr.render_reference({"macos": None}, None, made_design(made_up, None))


def test_design_output_deterministic_and_plain(made_up):
    listed, _ = gr.design_rule(MADE_UP, gr.matlab_public_names([(made_up, None)]))
    d = made_design(made_up, gr.design_list_text(listed))
    srcs = {"macos": "def a():\n    'A.'\n"}
    a, b = gr.render_reference(srcs, None, d), gr.render_reference(srcs, None, d)
    assert a == b and gr.render_audit(srcs, d) == gr.render_audit(srcs, d)
    assert str(made_up) not in a and str(made_up) not in gr.render_audit(srcs, d)


def test_real_design_list_is_what_the_rule_gives_today():
    d = gr.read_design()
    listed, missing = gr.design_rule(d["pkg"], d["matlab"], d["matlab_audit"])
    assert gr.DESIGN_LIST.read_bytes().decode() == gr.design_list_text(listed)
    assert set(missing) <= set(d["matlab_audit"]) and len(listed) > 40
    assert "offset_imager_params" not in missing                 # the one renaming holds
    assert ("The offset imager", "oi/params.py", "params") in listed
    # read the folders and the package again without the generator's own readers
    app = gr.ROOT / "app"
    folders = [app / "mmacos" / "src" / "+macos" / "+design", app / "mmacos" / "src" / "+macos",
               app / "mmacos" / "design" / "src",
               app / "mmacos" / "templates" / "10_telescopes" / "offset_imager"]
    for _g, rel, name in listed:
        ml = "offset_imager_params" if name == "params" else name
        assert any((f / f"{ml}.m").is_file() for f in folders), name
        src = (gr.DESIGN / rel).read_text()
        assert re.search(rf"^(def|class) {name}\b", src, re.M), (rel, name)


def test_real_design_output_in_sync_deterministic_and_no_machine_path():
    d = gr.read_design()
    ref, audit = gr.render_reference(REAL, GROUPS, d), gr.render_audit(REAL, d)
    assert ref.encode() == gr.OUT_REF.read_bytes() and audit.encode() == gr.OUT_AUDIT.read_bytes()
    for t in (ref, audit, gr.DESIGN_LIST.read_text()):
        assert "/home/" not in t and "\r" not in t and "/Users/" not in t
    # every MATLAB name with no Python twin is in the audit's list, each once
    _l, missing = gr.design_rule(d["pkg"], d["matlab"], d["matlab_audit"])
    part = audit.split("### MATLAB public names with no same-named Python definition")[1].split("###")[0]
    assert sorted(re.findall(r"^- `(\w+)`$", part, re.M)) == sorted(missing)


def test_real_design_part_is_appended_and_leaves_the_first_part_alone():
    d = gr.read_design()
    without = gr.render_reference(REAL, GROUPS)
    with_design = gr.render_reference(REAL, GROUPS, d)
    a, b = without.split("\n"), with_design.split("\n")
    assert len(a) < len(b)
    assert a[:4] == b[:4] and a[5:-1] == b[5:len(a) - 1]         # only the opening paragraph (line 5) differs
    assert b[len(a) - 1] == "" and b[len(a)] == "### The design layer (pymacos.design)"
    assert "156 functions and 4 classes" in b[4]


def test_real_main_design_list_writes_the_list(tmp_path, monkeypatch):
    out = tmp_path / "list.txt"
    monkeypatch.setattr(gr, "DESIGN_LIST", out)
    assert gr.main(["--design-list"]) == 0
    assert out.read_text() == (TOOLS / "reference_design.txt").read_text()


def test_wider_rule_top_folder_and_template_folder(tmp_path, made_up):
    top, tpl = tmp_path / "top", tmp_path / "tpl"
    (top / "private").mkdir(parents=True)
    (top / "+sub").mkdir()
    tpl.mkdir()
    for f in (top / "alpha_top.m", top / "only_top.m", top / "private" / "p.m", top / "+sub" / "deep.m",
              tpl / "tpl_fn.m", tpl / "tpl_missing.m"):
        f.write_text("function x\nend\n")
    srcs = [(made_up, None, True), (top, None, False), (tpl, None, True)]
    names = gr.matlab_public_names(srcs)
    assert names == sorted(MADE_UP_M + ["alpha_top", "only_top", "tpl_fn", "tpl_missing"])  # no +sub, no private
    audit = gr.matlab_public_names(srcs, audited_only=True)
    assert "only_top" not in audit and "tpl_missing" in audit and "alpha_top" not in audit
    pkg = dict(MADE_UP, **{"x.py": "def alpha_top():\n    'T.'\ndef tpl_fn():\n    'F.'\n"})
    listed, missing = gr.design_rule(pkg, names, audit)
    assert {n for _g, _r, n in listed} == {"both", "Thing", "alpha_top", "tpl_fn"}
    assert missing == ["only_ml", "tpl_missing"]              # only_top is not asked about


def test_name_table_places_before_module(made_up, monkeypatch):
    monkeypatch.setitem(gr.NAME_GROUP, "both", "The offset imager")
    listed, _ = gr.design_rule(MADE_UP, ["both", "Thing"])
    assert {n: g for g, _r, n in listed}["both"] == "The offset imager"


def test_name_also_in_binding_part_is_counted_and_headed_apart(made_up):
    listed, _ = gr.design_rule(MADE_UP, gr.matlab_public_names([(made_up, None)]))
    out = gr.render_reference({"macos": "def both():\n    'B.'\n"}, None,
                              made_design(made_up, gr.design_list_text(listed)))
    assert "1 name of this part (`both`) is also in the first part." in out
    assert "the heading here carries (design layer)" in out and "engine call" not in out
    assert "#### both (design layer)" in out and "#### both\n" in out
    assert "macos.both()" in out and "pymacos.design.alpha.both(a, b=2)" in out


def test_real_design_part_same_bytes_under_two_hash_seeds(tmp_path):
    script = tmp_path / "run.py"
    script.write_text(
        "import importlib.util, sys\n"
        "spec = importlib.util.spec_from_file_location('gen_reference', sys.argv[1])\n"
        "gr = importlib.util.module_from_spec(spec); spec.loader.exec_module(gr)\n"
        "d = gr.read_design()\n"
        "src = gr.read_sources()\n"
        "sys.stdout.buffer.write(gr.render_reference(src, gr.read_groups(), d).encode())\n"
        "sys.stdout.buffer.write(gr.render_audit(src, d).encode())\n")
    outs = []
    for seed in ("1", "2"):
        env = dict(os.environ, PYTHONHASHSEED=seed)
        r = subprocess.run([sys.executable, "-B", str(script), str(TOOLS / "gen_reference.py")],
                           env=env, capture_output=True, check=True)
        outs.append(r.stdout)
    assert outs[0] == outs[1] and len(outs[0]) > 100000
    assert outs[0].startswith(gr.OUT_REF.read_bytes())            # and it is the committed chapter


def test_module_text_entry_only_for_a_docstring_that_refers_to_it(made_up):
    pkg = {"m.py": "'Module text of m.'\ndef f():\n    'Plain.'\n",
           "n.py": "'Text of n.'\ndef g():\n    'See the Module Docstring.'\n",
           "o.py": "def h():\n    'See the module text.'\n"}
    d = {"pkg": pkg, "matlab": ["f", "g", "h"], "list": gr.design_list_text(
        [(gr.DEFAULT_GROUP, "m.py", "f"), (gr.DEFAULT_GROUP, "n.py", "g"), (gr.DEFAULT_GROUP, "o.py", "h")])}
    out = gr.render_reference({"macos": "def a():\n    'A.'\n"}, None, d)
    assert "#### Module pymacos.design.n" in out and "Text of n." in out         # case ignored
    assert "Module pymacos.design.m" not in out and "Module pymacos.design.o" not in out
    assert out.index("#### Module pymacos.design.n") < out.index("#### g")
    assert "the text of 1 modules" in out
    audit = gr.render_audit({"macos": None, "toolbox": None, "view": None}, d)
    assert "refer to a module text the module does not have" in audit and "- o.py" in audit


def test_package_scan_leaves_out_runners_drivers(tmp_path):
    """A module under runners/drivers/ does not enter the design list; one directly under runners/ does."""
    for rel, name in (("runners/drivers/dw_dx.py", "drv_only"), ("runners/grid.py", "grid_only"),
                      ("sens.py", "drv_only")):
        p = tmp_path / rel
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(f"def {name}():\n    '''x'''\n")
    pkg = gr.read_design_package(tmp_path)
    assert sorted(pkg) == ["runners/grid.py", "sens.py"]
    listed, _ = gr.design_rule(pkg, ["drv_only", "grid_only"])      # no "defined in 2 files" error
    assert sorted((rel, n) for _g, rel, n in listed) == [("runners/grid.py", "grid_only"), ("sens.py", "drv_only")]
