"""Step D5, slice 5: the branches of emit_ that slice S3 could only derive by hand (the exit pupil's FarField and
the Return kind, TEL 4063 to 4083), against the decks MATLAB wrote for the designs of ref/d5/d5_pupil.mat.  No
engine: `emit_` of the spec MATLAB stored must give the deck MATLAB stored."""
import pytest

from d5_cases import load_ref_pupil
from pymacos.design.telescope import Telescope, specio
from test_d5s3_branches import block

R = load_ref_pupil()
STATES = [(n, k) for n in R._fieldnames if not int(getattr(R, n).afocal)
          for k in ("open", "pupil", "w3", "pupil_opts", "open2")]


@pytest.mark.parametrize("name,key", STATES)
def test_matlab_decks_with_a_pupil_branch(name, key):
    """`emit_` of the spec MATLAB stored (with its exit-pupil pair) equals the deck MATLAB wrote from it, byte for
    byte: the ExitPupil Return carries PropType FarField, ApType None and no ApVec; the other Return, `FP_return`,
    is Geometric (the branches of the two tests of test_d5s3_branches.py, now against MATLAB)."""
    S = getattr(getattr(R, name), key)
    t = Telescope.__new__(Telescope)
    t._spec = specio.spec_from_matlab(S.spec)
    assert t._spec["pupil"] is not None and len(t._spec["pupil"]) > 0
    want = str(S.txt)
    got = t.emit_()
    assert got == want
    ls = got.split("\n")
    n_ep = sum(x == "          EltName=  ExitPupil" for x in ls)       # two for the two-mirror `pupil_opts` (two pairs)
    assert n_ep in (1, 2) and sum("PropType=  FarField" in x for x in ls) == n_ep
    b = block(ls, "ExitPupil")
    assert "          Element=  Return" in b and "         PropType=  FarField" in b
    assert "           ApType=  None" in b and not any("ApVec" in x for x in b)
    b = block(ls, "FP_return")
    assert "          Element=  Return" in b and "         PropType=  Geometric" in b
