"""regen_mmacos_transcripts.py writes nothing until every gate has passed.

No MATLAB is needed: the tool starts whatever the MATLAB environment variable names, and here that is
a stub that prints a driver's tagged lines.  Run:  python -m pytest tools/tests -q -p no:cacheprovider
"""
import importlib.util
import os
import stat
from pathlib import Path

import pytest

TOOL = Path(os.environ.get('MMMAN_TOOL_UNDER_TEST',
                           Path(__file__).resolve().parents[1] / 'regen_mmacos_transcripts.py'))


@pytest.fixture
def tool(tmp_path, monkeypatch):
    spec = importlib.util.spec_from_file_location('regen_mm_under_test', TOOL)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    man = tmp_path / 'man'
    for name, sub in (('OUT', 'src/transcripts'), ('MEDIA', 'src/media'), ('DRIVERS', 'tools/transcripts'),
                      ('LIB', 'tools/transcripts/mmlib'), ('PINS', 'tools/pins'), ('LOGS', 'build/logs'),
                      ('EXAMPLES', 'examples')):
        monkeypatch.setattr(mod, name, man / sub)
    monkeypatch.setattr(mod, 'MAN', man)
    (man / 'tools' / 'transcripts').mkdir(parents=True)
    (man / 'tools' / 'transcripts' / 'chx.m').write_text('% the stub prints this driver\'s lines\n')
    printed = tmp_path / 'printed.txt'
    stub = tmp_path / 'matlab_stub.sh'
    stub.write_text(f'#!/bin/sh\ncat "{printed}"\n')
    stub.chmod(stub.stat().st_mode | stat.S_IXUSR)
    monkeypatch.setenv('MATLAB', str(stub))

    def run(lines, repin=False):
        printed.write_text('\n'.join(lines) + '\n')
        return mod.run_driver('chx', repin)
    return man, run


LISTING = ['@@MM|T|chx_a|>> x = 1', '@@MM|T|chx_a|x = 1', '@@MM|E|chx_a']
PIN = ['@@MM|P|chx_n|1.2345|sig5|1.23']


def files(man):
    return sorted(str(f.relative_to(man)) for f in man.rglob('*')
                  if f.is_file() and f.parts[-2:] != ('transcripts', 'chx.m') and 'logs' not in f.parts)


def test_a_first_run_records_the_listing_and_the_pins(tool):
    man, run = tool
    assert run(LISTING + PIN) is True
    assert files(man) == ['src/transcripts/chx_a.md', 'tools/pins/chx.tsv']
    assert '1.2345\tsig5\t1.23' in (man / 'tools/pins/chx.tsv').read_text()


def test_a_first_run_on_a_listing_that_moved_writes_no_pin_file(tool):
    """The committed listing differs from the run's and no pin file exists yet: the run fails at the
    listing gate.  Until 2026-12-24 the pins were recorded before that gate and a pin file was left."""
    man, run = tool
    (man / 'src' / 'transcripts').mkdir(parents=True)
    (man / 'src' / 'transcripts' / 'chx_a.md').write_text('    >> x = 1\n    x = 2 and other words\n')
    before = (man / 'src/transcripts/chx_a.md').read_text()
    assert run(LISTING + PIN) is False
    assert files(man) == ['src/transcripts/chx_a.md']
    assert (man / 'src/transcripts/chx_a.md').read_text() == before


def test_a_figure_the_driver_names_but_did_not_make_writes_nothing(tool):
    man, run = tool
    assert run(LISTING + PIN + [f'@@MM|F|chx_fig|{man}/no_such_figure.png']) is False
    assert files(man) == []


RX = '% a prescription\n   KrElt= -1.4000000000000000E+01\n    nElt=  7\n'


def example(tmp_path, text=RX):
    src = tmp_path / 'made.in'
    src.write_text(text)
    return [f'@@MM|X|chx.in|{src}']


def test_an_example_is_carried_after_the_gates(tool, tmp_path):
    man, run = tool
    assert run(LISTING + PIN + example(tmp_path)) is True
    assert files(man) == ['examples/chx.in', 'src/transcripts/chx_a.md', 'tools/pins/chx.tsv']
    assert (man / 'examples/chx.in').read_text() == RX


def test_an_example_within_the_rule_keeps_its_committed_text(tool, tmp_path):
    man, run = tool
    assert run(LISTING + PIN + example(tmp_path)) is True
    assert run(LISTING + PIN + example(tmp_path, RX.replace('-1.4000000000000000E+01',
                                                            '-1.4000000000000002E+01'))) is True
    assert (man / 'examples/chx.in').read_text() == RX


@pytest.mark.parametrize('moved', [RX.replace('-1.4000000000000000E+01', '-1.4100000000000000E+01'),
                                   RX.replace('nElt=  7', 'nElt=  8'), RX + ' one more line\n'])
def test_a_run_that_no_longer_makes_the_carried_example_fails(tool, tmp_path, moved):
    """The carried copy is what other chapters read: a run whose product moved must fail, and must
    leave the copy, the listings and the pins as they were."""
    man, run = tool
    assert run(LISTING + PIN + example(tmp_path)) is True
    before = {f: (man / f).read_text() for f in files(man)}
    assert run(LISTING + PIN + example(tmp_path, moved)) is False
    assert {f: (man / f).read_text() for f in files(man)} == before
    assert run(LISTING + PIN + example(tmp_path, moved), repin=True) is True
    assert (man / 'examples/chx.in').read_text() == moved


def test_an_example_the_driver_names_but_did_not_make_writes_nothing(tool, tmp_path):
    man, run = tool
    assert run(LISTING + PIN + [f'@@MM|X|chx.in|{tmp_path}/no_such.in']) is False
    assert files(man) == []
