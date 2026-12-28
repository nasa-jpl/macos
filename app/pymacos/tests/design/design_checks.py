"""Helpers the design tests share (and the one thing their conftest hooks read): not a conftest, so that the name
does not collide with the binding's `tests/conftest.py`."""
import os

MEASURE_NOTE = "MEASUREMENT RUN: numeric comparisons do not fail; this is not a test result"


def measuring():
    """True when PYDESIGN_MEASURE names a file: the run is a measurement, not a test result."""
    return bool(os.environ.get("PYDESIGN_MEASURE", ""))


def _is_num(t):
    try:
        float(t)
        return True
    except ValueError:
        return False


def compare_decks(txt, ref, rtol=1e-12, atol_zero=1e-15, except_keys=()):
    """Compare two deck texts line by line.  Same number of lines, comment lines equal, each line's keyword (text
    left of the first '=') equal, every number equal to relative rtol of the reference value (absolute atol_zero where
    the reference is 0), other tokens equal.  Lines whose keyword is in except_keys are skipped.  Returns a list of
    difference strings (empty = same)."""
    a, b = txt.splitlines(), ref.splitlines()
    diffs = []
    if len(a) != len(b):
        diffs.append(f"line count {len(a)} != {len(b)}")
    for i, (x, y) in enumerate(zip(a, b)):
        if y.lstrip().startswith("%"):
            if x != y:
                diffs.append(f"line {i + 1}: comment differs")
            continue
        kx, _, vx = x.partition("=")
        ky, _, vy = y.partition("=")
        if "=" not in y:
            kx, ky, vx, vy = "", "", x, y
        if kx.strip() != ky.strip():
            diffs.append(f"line {i + 1}: keyword {kx.strip()!r} != {ky.strip()!r}")
            continue
        if ky.strip() in except_keys:
            continue
        tx, ty = vx.split(), vy.split()
        if len(tx) != len(ty):
            diffs.append(f"line {i + 1} ({ky.strip()}): {len(tx)} tokens != {len(ty)}")
            continue
        for p, q in zip(tx, ty):
            if _is_num(p) and _is_num(q):
                fp, fq = float(p), float(q)
                tol = atol_zero if fq == 0 else rtol * abs(fq)
                if abs(fp - fq) > tol:
                    diffs.append(f"line {i + 1} ({ky.strip()}): {fp!r} vs stored {fq!r}")
            elif p != q:
                diffs.append(f"line {i + 1} ({ky.strip()}): {p!r} != {q!r}")
    return diffs
