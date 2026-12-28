"""tools/renumber_figures.py: a figure added to Part I moves every later number, and the check sees
a numbering that is out of order.  Run:  python -m pytest tools/tests -q -p no:cacheprovider"""
import importlib.util
from pathlib import Path

import pytest

TOOLS = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location('renumber_figures', TOOLS / 'renumber_figures.py')
rf = importlib.util.module_from_spec(spec)
spec.loader.exec_module(rf)


@pytest.fixture
def man(tmp_path):
    (tmp_path / 'src').mkdir()
    (tmp_path / 'tools' / 'part2' / 'specs').mkdir(parents=True)
    (tmp_path / 'part2').mkdir()
    (tmp_path / 'src' / '01_a.md').write_text(
        '![](media/a.png)\n\n**FIGURE 1** The first.\n\n![](media/n.png)\n\n**FIGURE NEW** Added.\n\n'
        'See FIGURE 2 and FIGURE 3.\n\n![](media/b.png)\n\n**FIGURE 2** The second.\n')
    (tmp_path / 'src' / '02_b.md').write_text('**FIGURE 3** The third; compare FIGURE 1 and FIGURE 4.\n')
    (tmp_path / 'src' / '201_p.md').write_text('**FIGURE 4** A catalog page; the inputs are FIGURE 2.\n')
    (tmp_path / 'tools' / 'part2' / 'specs' / 'p.json').write_text('{"caption": "the inputs are FIGURE 2"}\n')
    (tmp_path / 'part2' / 'kept.md').write_text('as in FIGURE 3\n')
    (tmp_path / 'tools' / 'gen_part2.py').write_text('X = 1\nFIRST_FIGURE = 4      # a comment\n')
    return tmp_path


def test_a_new_figure_moves_every_later_number_and_reference(man):
    changed, n = rf.renumber(man)
    assert n == 4
    a = (man / 'src' / '01_a.md').read_text()
    assert '**FIGURE 2** Added.' in a and '**FIGURE 3** The second.' in a
    assert 'See FIGURE 3 and FIGURE 4.' in a
    assert (man / 'src' / '02_b.md').read_text() == '**FIGURE 4** The third; compare FIGURE 1 and FIGURE 5.\n'
    assert 'FIGURE 3' in (man / 'tools' / 'part2' / 'specs' / 'p.json').read_text()
    assert (man / 'part2' / 'kept.md').read_text() == 'as in FIGURE 4\n'
    assert 'FIRST_FIGURE = 5      # a comment' in (man / 'tools' / 'gen_part2.py').read_text()
    # Part II's own pages are gen_part2.py's to write, not this tool's
    assert (man / 'src' / '201_p.md').read_text().startswith('**FIGURE 4**')


def test_a_second_run_changes_nothing(man):
    rf.renumber(man)
    changed, n = rf.renumber(man)
    assert changed == [] and n == 4


def test_a_reference_to_no_figure_writes_nothing(man):
    p = man / 'src' / '02_b.md'
    p.write_text(p.read_text() + 'and FIGURE 0.\n')
    before = {f: f.read_text() for f in man.rglob('*') if f.is_file()}
    with pytest.raises(SystemExit):
        rf.renumber(man)
    assert {f: f.read_text() for f in man.rglob('*') if f.is_file()} == before


def test_the_check_sees_a_new_marker_a_gap_and_a_dangling_reference(man):
    bad, n = rf.check(man)
    assert n == 5 and any('NEW' in b for b in bad)
    rf.renumber(man)
    (man / 'src' / '201_p.md').write_text('**FIGURE 5** A catalog page; the inputs are FIGURE 3.\n')
    assert rf.check(man) == ([], 5)
    (man / 'src' / '201_p.md').write_text('**FIGURE 5** A catalog page; see FIGURE 9.\n')
    bad, n = rf.check(man)
    assert len(bad) == 1 and 'FIGURE 9' in bad[0]


def test_the_manual_itself_is_numbered_in_order():
    bad, n = rf.check(TOOLS.parent)
    assert bad == [], bad
