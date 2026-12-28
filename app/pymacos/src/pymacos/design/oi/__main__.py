"""Command line of the library's offset imager:

    python -m pymacos.design.oi --over FILE.json [--out DIR] [--stages N ...] [--iters N] [--dry-run]

FILE.json holds the overrides of `offset_imager_params`: an object of field names and values (a list is a row vector,
null is MATLAB's []; for example {"name": "t4smoke", "EPD_m": 0.2, "box_deg": [10, 10], "offset_deg": 12}).  Without
--over the defaults are run (the challenge instance).  The run writes the decks, the report, the state (NAME_run.npz +
NAME_run.json) and the log into DIR (required: there is no default folder), refusing a folder that already holds a result.
--stages overrides the file's stages, --iters sets P['gn_iters'] (the cap of every solve).  --dry-run prints the
parameters and the variable names of each stage and runs nothing: no engine, no file written (the folder is still
checked)."""
import json
import os
import sys

import numpy as np


def parse(argv):
    """The options from the command line: dict over (file or None), out, stages (list or None), iters, dry."""
    opts = dict(over=None, out=None, stages=None, iters=None, dry=False)
    i = 0
    while i < len(argv):
        a = argv[i]
        i += 1
        if a == "--over":
            opts["over"] = argv[i]
            i += 1
        elif a == "--out":
            opts["out"] = argv[i]
            i += 1
        elif a == "--iters":
            opts["iters"] = int(argv[i])
            i += 1
        elif a == "--stages":
            st = []
            while i < len(argv) and not argv[i].startswith("--"):
                st.append(int(argv[i]))
                i += 1
            opts["stages"] = st
        elif a == "--dry-run":
            opts["dry"] = True
        else:
            raise SystemExit("pymacos.design.oi: unknown option %s\nusage: python -m pymacos.design.oi --over FILE.json "
                             "[--out DIR] [--stages N ...] [--iters N] [--dry-run]" % a)
    return opts


def read_over(path):
    """The overrides of a JSON file (a dict of field names and values); {} for None."""
    if path is None:
        return {}
    with open(path, encoding="utf-8") as fh:
        over = json.load(fh)
    if not isinstance(over, dict):
        raise SystemExit("pymacos.design.oi: %s must hold one JSON object of parameter names and values" % path)
    return over


def _fmt(v):
    if isinstance(v, np.ndarray):
        return np.array2string(v, precision=10, separator=" ", max_line_width=110)
    return repr(v)


def dry_run(over, out=None, stages=None, iters=None, say=print):
    """Print the parameters and each stage's variable names; nothing is run or written (the engine is not started, no
    file is made; the output folder is checked as a run checks it).  Returns {stage name: [variable names]}.  The
    names are those of the driver's entry state: stop_y is in stages 3 to 5 (their stop is frozen), not in stage 1."""
    from . import run
    from .firstorder import oi_seed
    from .params import params
    from .solve import stage_name, varspec_
    from .state import check_free
    over = run.normalize_over(over)
    if stages is not None:
        over["stages"] = np.array(stages, float)
    if iters is not None:
        over["gn_iters"] = int(iters)
    P = params(over)
    folder = out if out is not None else (P["outdir"] or run.default_out(P["tag"]))
    check_free(folder)
    say("DRY RUN (nothing is run or written).  Output folder would be: %s" % folder)
    say("PARAMETERS")
    for k in sorted(P):
        say("  %-16s %s" % (k, _fmt(P[k])))
    names = {}
    X0 = oi_seed(P)
    for s in [int(v) for v in np.atleast_1d(np.asarray(P["stages"]))]:
        sn = stage_name(s)
        Ps = dict(P)
        if s == 5 and P.get("nsolve_s5") is not None:
            Ps["nsolve"] = P["nsolve_s5"]
        X = dict(X0)
        X["stop_fixed"] = s != 1
        V = varspec_(sn, X, Ps, None, P["lambda_m"])
        names[sn] = [v.name for v in V]
        say("STAGE %s: %d variables, solve set %dx%d" % (sn, len(V), int(Ps["nsolve"]), int(Ps["nsolve"])))
        say("  " + " ".join(names[sn]))
    return names


def main(argv=None):
    opts = parse(sys.argv[1:] if argv is None else argv)
    over = read_over(opts["over"])
    if opts["out"] is None and not over.get("outdir"):
        sys.stderr.write("pymacos.design.oi: no output folder: give --out DIR (there is no default)\n")
        return 2
    if opts["dry"]:
        dry_run(over, opts["out"], opts["stages"], opts["iters"])
        return 0
    from . import run
    over = dict(over)
    if opts["stages"] is not None:
        over["stages"] = list(opts["stages"])
    if opts["iters"] is not None:
        over["gn_iters"] = int(opts["iters"])
    if opts["out"] is not None:
        over["outdir"] = os.path.abspath(opts["out"])
    run.offset_imager(over)
    return 0


if __name__ == "__main__":
    sys.exit(main())
