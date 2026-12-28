"""Port of the template's `offset_imager.m` (366 lines): the stage driver of the library's five-stage offset imager.

S1 coaxial symmetric-asphere solve at the on-axis box; S2 the same mirrors at the offset box (FPA refit only); S3 the
symmetric surfaces re-solved at the offset (the better of two starts); S4 tilts, decenters and radii under the
constraint set; S5 Zernike departures (aspheres replaced, lMon frozen).  `offset_imager(over)` runs the stages of
P['stages'] and writes, into a NEW folder (P['outdir'], required; one that already holds a result is
refused): the deck of each stage `TAG_sN.in`, the report `TAG_REPORT.md`, the state `TAG_run.npz` + `TAG_run.json`
(after every stage) and the log `TAG_run.log`.  Figures are not made in this port: the report's line names the files
the figures will have (`TAG_sN_layout.png`, `TAG_sN_map.png`), as the MATLAB's does.

Units: metres, degrees, nm of wavefront; the formats of the report are the MATLAB's.  The degree sign of the report is
MATLAB's char(176), U+00B0; the file is written UTF-8 (the stored MATLAB reports are UTF-8: the bytes C2 B0).

Local functions of the MATLAB file with their names: close_refit_, start_qmean_, tern_, pose_stop_once_, wall_check_,
stage_out_, hdr_, stage_banner_, fill_ (is `deck.fill`), exit_txt_, warn_txt_, pf_, base_."""
import copy
import datetime
import math
import os

import numpy as np

from .. import session
from ..errors import DesignError
from ..mlab import mmean
from ..telescope.mlinalg import norm3
from .deck import deck_text
from .deck import fill as fill_
from .deck import write
from .firstorder import oi_close, oi_seed
from .gates import oi_gates
from .geometry import oi_apply_fpa, oi_fieldset, tand
from .map import oi_map
from .params import params
from .score import oi_score
from .solve import oi_solve
from .state import check_free, save_out
from .zern import oi_zern_seed

DEG = "°"                 # char(176)
INT_FIELDS = ("nsolve", "map_n", "nsolve_s5", "sampling", "solve_sampling", "gn_iters", "model")


# ---------------------------------------------------------------------------------------------------------------
class Log:
    """One line at a time to the console and the log file (the engine's own output is silenced by session.quiet)."""

    def __init__(self, path=None, echo=True):
        self.fh = open(path, "w", encoding="utf-8") if path else None
        self.echo = echo

    def __call__(self, s=""):
        if self.echo:
            print(s, flush=True)
        if self.fh:
            self.fh.write(s + "\n")
            self.fh.flush()

    def close(self):
        if self.fh:
            self.fh.close()
            self.fh = None


def normalize_over(over):
    """A copy of the overrides with the count fields (`INT_FIELDS`) made integers when they hold a whole number
    (a MATLAB number is a double; Python's counts are ints) and `hold_R1` a bool.  No MATLAB counterpart."""
    o = dict(over or {})
    for k in INT_FIELDS:
        if k in o and o[k] is not None and float(o[k]) == int(float(o[k])):
            o[k] = int(float(o[k]))
    if "hold_R1" in o and o["hold_R1"] is not None:
        o["hold_R1"] = bool(o["hold_R1"])
    return o


def _nn(s):
    """MATLAB prints NaN and Inf where Python prints nan and inf."""
    import re
    return re.sub(r"\bnan\b", "NaN", re.sub(r"\binf\b", "Inf", s))


def pf_(p):
    """pf_ (offset_imager.m line 365): 'PASS' or 'FAIL'."""
    return "PASS" if p else "FAIL"


def tern_(c, a, b):
    """tern_ (line 219)."""
    return a if c else b


def base_(p):
    """base_ (line 366): the file name of a path, with its extension."""
    return os.path.basename(str(p).replace("\\", "/"))


def _vec(v):
    return np.atleast_1d(np.asarray(v, float)).ravel()


# ---------------------------------------------------------------------------------------------------------------
# the report: pure text from numbers (live or stored)
def hdr_(P, when):
    """hdr_ (offset_imager.m lines 328 to 339): the report's title and header; when = 'yyyy-mm-dd HH:MM:SS'."""
    bx, sp = _vec(P["box_deg"]), _vec(P["spacings_m"])
    s = "# %s -- offset_imager run\n\n" % P["name"]
    s += ("%s.  EPD %.0f mm, F/%.4g (EFL %.3f m held as an identity), lambda %.2f um, box %gx%g%s offset %+g%s, "
          "spacings [%g %g %g] m, model %d, nGridpts %d.\n" % (
              when, P["EPD_m"] * 1e3, P["Fno"], P["EFL_m"], P["lambda_m"] * 1e6, bx[0], bx[1], DEG, P["offset_deg"],
              DEG, sp[0], sp[1], sp[2], int(P["model"]), int(P["sampling"])))
    s += ("\nEvery WFE number below: strict RMS WFE, sphere centred on the spot centroid on the stage's frozen FPA, "
          "anchored at the exit pupil, piston-only removal (design/src strict kernel); headline = dense-map MAXIMUM "
          "over the box.\n")
    return _nn(s)


def exit_txt_(gt, P):
    """exit_txt_ (lines 353 to 358)."""
    if P.get("exit_dir") is None or np.size(P["exit_dir"]) == 0:
        return " (report-only; no pin)"
    return "; err %.3f%s vs pin -> %s" % (gt["exit_err_deg"], DEG, pf_(gt["exit_pass"]))


def warn_txt_(gt, P):
    """warn_txt_ (lines 360 to 363)."""
    if gt["clear_warn"]:
        return "; WARN < %.0f mm" % (np.max(_vec(P["clear_m"])) * 1e3)
    return ""


def stage_text(P, sid, lbl, offset, X, fo, mp, gt, hist, fdeck, png_l, png_m):
    """The report section of stage_out_ (offset_imager.m lines 274 to 311), from the stage's numbers (live or
    stored).  sid 's1'..'s5', lbl the section title, offset the box centre YAN (deg); fdeck, png_l, png_m the file
    names (their base names are printed)."""
    bx = _vec(P["box_deg"])
    L = "\n## %s\n\n" % lbl
    L += ("Metric: strict RMS WFE, centroid reference on the frozen stage FPA, exit-pupil anchor, piston-only "
          "removal; dense %dx%d map over the %gx%g%s box at YAN %+g%s; solve set %dx%d (solve set != scoring "
          "set).\n\n" % (int(P["map_n"]), int(P["map_n"]), bx[0], bx[1], DEG, offset, DEG, int(P["nsolve"]),
                         int(P["nsolve"])))
    L += "| quantity | value |\n|---|---|\n"
    L += "| EFL (identity) | %.6f m = EPD %.0f mm x F/%.4g |\n" % (fo["EFL_m"], P["EPD_m"] * 1e3, P["Fno"])
    L += "| paraxial BFD | %.4f m |\n" % fo["BFD_m"]
    L += "| petzval c1-c2+c3 | %.3e 1/m |\n" % fo["petzval"]
    L += "| plate scale | %.2f um/arcmin |\n" % fo["plate_um_per_amin"]
    L += "| stop semi-diameter (traced) | %.1f mm |\n" % (fo["stop_semi_m"] * 1e3)
    L += "| radii R1..R3 | %.5f / %.5f / %.5f m |\n" % tuple(_vec(X["R"]))
    L += "| conics K1..K3 | %.5g / %.5g / %.5g |\n" % tuple(_vec(X["K"]))
    yde, ade = _vec(X["yde"]), _vec(X["ade"])
    if np.any(yde != 0) or np.any(ade != 0):
        L += "| YDE (mm) | %+.3f / %+.3f / %+.3f |\n" % tuple(yde * 1e3)
        L += "| ADE (deg) | %+.4f / %+.4f / %+.4f |\n" % tuple(ade)
    L += "| solve | %s: %.1f -> %.1f nm (qmean over solve set), %d iters |\n" % (
        sid, hist["rms0"], hist["rms"], int(hist["iters"]))
    if "valid" in mp and not bool(mp["valid"]):
        L += ("| **map max** | **INVALID -- %d/%d fields lost every ray** (finite-only max %.1f nm) |\n"
              % (int(mp["n_failed"]), int(mp["n_fields"]), mp["max_nm"]))
    else:
        ma = _vec(mp["max_at"])
        L += "| **map max** | **%.1f nm** at XAN %+.1f YAN %+.1f |\n" % (mp["max_nm"], ma[0], ma[1])
    L += "| map avg / std / min | %.1f / %.1f / %.1f nm |\n" % (mp["avg_nm"], mp["std_nm"], mp["min_nm"])
    L += "| exit chief | %.3f%s in Y-Z%s |\n" % (gt["exit_ang_deg"], DEG, exit_txt_(gt, P))
    L += "| clearance floor | %.1f mm (%s; gate >= %.0f mm%s) |\n" % (
        gt["clear_min_m"] * 1e3, pf_(gt["clear_pass"]), np.min(_vec(P["clear_m"])) * 1e3, warn_txt_(gt, P))
    L += "\nFigures: `%s`, `%s`.  Deck: `%s`.\n" % (base_(png_l), base_(png_m), base_(fdeck))
    return _nn(L)


def cost_text(P, map_max_1, map_max_2):
    """The S2 paragraph 'The cost of the offset' (offset_imager.m lines 98 to 103): returns (text, cost), cost = the
    S2 map max over the first ladder entry's (at least eps).  Map maxima in nm, the offset in deg."""
    cost = map_max_2 / max(map_max_1, np.finfo(float).eps)
    return (_nn("\n**The cost of the offset:** map max grows %.0fx (%.0f -> %.0f nm) when the box moves %g%s off axis "
                "with nothing but the FPA allowed to follow.\n" % (cost, map_max_1, map_max_2, P["offset_deg"], DEG)),
            float(cost))


def migration_text(K0, K):
    """The S3 paragraph 'Conic migration under the bias doctrine' (lines 144 to 146): the conics before and after."""
    return _nn("\nConic migration under the bias doctrine (solve at the used field): K = [%.4g %.4g %.4g] -> "
               "[%.4g %.4g %.4g].\n" % (tuple(_vec(K0)) + tuple(_vec(K))))


def ladder_text(ladder):
    """The ladder table of the report (lines 176 to 185): ladder = list of dicts stage, map_max_nm, map_avg_nm,
    map_std_nm."""
    s = "\n## The ladder\n\n| stage | map max (nm) | map avg | map std |\n|---|---|---|---|\n"
    for e in ladder:
        s += "| %s | %.1f | %.1f | %.1f |\n" % (e["stage"], e["map_max_nm"], e["map_avg_nm"], e["map_std_nm"])
    return _nn(s)


LABELS = {"s1": "S1 coaxial, on-axis box", "s2": "S2 offset box, FPA tilt/focus refit only",
          "s3": "S3 symmetric surfaces re-solved at the offset box", "s4": "S4 + mirror tilt/decenter + radii",
          "s5": "S5 + Zernike departures (aspheres replaced)"}


def report_from_state(OUT):
    """The whole report written from a stored OUT (dict: P, when, one dict per stage present, ladder) WITHOUT solving:
    the header, every stage present in order (the S2 'cost' paragraph after S2 when S1 and S2 are both there, the S3
    'conic migration' paragraph after S3 when S2 (else S1) is there), the ladder.  The stage files named are the
    state's (`deck`, `fig_layout`, `fig_map`)."""
    P = OUT["P"]
    txt = hdr_(P, OUT["when"])
    for sid in ("s1", "s2", "s3", "s4", "s5"):
        if sid not in OUT:
            continue
        S = OUT[sid]
        offset = 0.0 if sid == "s1" else P["offset_deg"]
        txt += stage_text(P, sid, LABELS[sid], offset, S["X"], S["fo"], S["map"], S["gates"], S["hist"], S["deck"],
                          S["fig_layout"], S["fig_map"])
        if sid == "s2" and "s1" in OUT:
            txt += cost_text(P, OUT["s1"]["map"]["max_nm"], S["map"]["max_nm"])[0]
        if sid == "s3":
            before = OUT.get("s2") or OUT.get("s1")
            if before is not None:
                txt += migration_text(before["X"]["K"], S["X"]["K"])
    txt += ladder_text(OUT.get("ladder") or [])
    return txt


# ---------------------------------------------------------------------------------------------------------------
# the local functions of the driver
def close_refit_(X, P, offset):
    """close_refit_ (offset_imager.m lines 192 to 197): the closure plus the stage's FPA refit deltas -> the final
    pose.  Returns (X, G, fo); offset = box-centre YAN (deg)."""
    X, G, fo = oi_close(X, P, offset_deg=offset)
    X["fpa"] = oi_apply_fpa(X)
    G["fpa"] = X["fpa"]
    return X, G, fo


def start_qmean_(X, P):
    """start_qmean_ (lines 199 to 217): the quadratic-mean strict WFE (nm) of a candidate S3 start over the solve
    set at the offset (shared-anchor fast path); 1e9 if the candidate cannot be closed or scored (MATLAB's
    try/catch: any Exception)."""
    try:
        Xc, G, _fo = oi_close(X, P, offset_deg=P["offset_deg"])
        Xc["fpa"] = oi_apply_fpa(Xc)
        G["fpa"] = Xc["fpa"]
        D = fill_(Xc, P)
        if P.get("solve_sampling") is not None:
            D["sampling"] = P["solve_sampling"]
        sc = oi_score(deck_text(D), G, oi_fieldset(P, P["offset_deg"], P["nsolve"]), anchor="center")
        w = np.asarray(sc["wfe_cen_nm"], float)
        w = w[np.isfinite(w)]
        q = math.sqrt(mmean(w * w)) if w.size else float("nan")
        return q if np.isfinite(q) else 1e9
    except Exception:
        return 1e9


def pose_stop_once_(X, P, say=print):
    """pose_stop_once_ (lines 221 to 248): construct the offset stop pose ONCE at stage entry (entrance-pupil
    construction, and the exit-pointing secant when P['exit_dir'] is pinned), then FREEZE it (X['stop_fixed'] =
    True): from here on the stop decenter is a solve variable.  If the constructed pose is farther than 2x the
    envelope span (max(1e-3, |spacings[0]| + |spacings[2]|), m) from the pose the state arrived with, the ARRIVED
    pose is kept.  Returns a new design; X is not changed."""
    X = copy.deepcopy(X)
    old = None
    if X.get("stopC") is not None and np.size(X["stopC"]) > 0:
        old = np.array(X["stopC"], float).ravel()
    X["stop_fixed"] = False
    X, _G, _fo = oi_close(X, P, offset_deg=P["offset_deg"])
    X["stop_fixed"] = True
    sp = _vec(X["spacings"])
    span = max(1e-3, abs(sp[0]) + abs(sp[2]))
    if old is not None and norm3(np.asarray(X["stopC"], float).ravel() - old) > 2 * span:
        say("  pose_stop_once_: constructed stop pose %.3g m from the carried one (span %.3g m) -- degenerate EP "
            "construction, keeping the carried pose" % (norm3(np.asarray(X["stopC"], float).ravel() - old),
                                                        span))
        X["stopC"] = old
    return X


def entry_state(stage, P, prev_X=None, say=lambda s: None):
    """The design the driver gives oi_solve at a stage, built as offset_imager.m builds it (lines 81-82, 92-93, 118-139,
    152, 166) from the end state `prev_X` of the stage before (a stored one or a live one; None for stage 1).
    stage 's1'..'s5': s1 oi_seed with eliminate R2R3; s2 prev_X with fpa_refit [0 0] through pose_stop_once_; s3 prev_X
    (the stage-2 design: the carried start, which both stored runs chose) with fpa_refit [0 0] and eliminate R2R3
    through pose_stop_once_; s4 prev_X with eliminate R3; s5 oi_zern_seed(prev_X, P5).  Needs the engine for s2, s3 and
    s5.  No MATLAB counterpart (the driver builds these inline)."""
    if stage == "s1":
        X = oi_seed(P)
        X["eliminate"] = "R2R3"
        return X
    X = copy.deepcopy(prev_X)
    if stage == "s2":
        X["fpa_refit"] = np.zeros(2)
        return pose_stop_once_(X, P, say)
    if stage == "s3":
        X["fpa_refit"] = np.zeros(2)
        X["eliminate"] = "R2R3"
        return pose_stop_once_(X, P, say)
    if stage == "s4":
        X["eliminate"] = "R3"
        return X
    if stage == "s5":
        P5 = dict(P)
        if P.get("nsolve_s5") is not None:
            P5["nsolve"] = P["nsolve_s5"]
        return oi_zern_seed(prev_X, P5)
    raise ValueError(stage)


def wall_check_(Xc, Gc, P):
    """wall_check_ (lines 250 to 258): reserved for genuine packaging walls; none (the exit direction is a residual
    row, the clearances are report gates).  Returns False."""
    return False


def stage_banner_(say, s):
    """stage_banner_ (lines 341 to 345)."""
    say("")
    say("=" * 65)
    say(" " + s)
    say("=" * 65)


def stage_out_(OUT, ladder, rpt, P, tag, sid, X, G, fo, offset, lbl, hist, gt, say):
    """stage_out_ (lines 260 to 326): score, gate and report one stage (the figures are not made).  Writes the stage's
    deck `tag_sid.in`, appends the report section to the open file rpt, stores OUT[sid] (copies) and the ladder
    entry.  Returns nothing (OUT and ladder are changed in place; MATLAB returns them)."""
    png_m = "%s_%s_map.png" % (tag, sid)
    png_l = "%s_%s_layout.png" % (tag, sid)
    mp = oi_map(X, G, P, offset)
    txt = deck_text(fill_(X, P))
    fdeck = "%s_%s.in" % (tag, sid)
    write(fdeck, txt)
    if gt is None:
        gt = oi_gates(X, G, P, offset)
    rpt.write(stage_text(P, sid, lbl, offset, X, fo, mp, gt, hist, fdeck, png_l, png_m))
    rpt.flush()
    OUT[sid] = copy.deepcopy(dict(X=X, G=G, fo=fo, map=mp, gates=gt, hist=hist, deck=base_(fdeck),
                                  fig_layout=base_(png_l), fig_map=base_(png_m)))
    ladder.append(dict(stage=sid, map_max_nm=mp["max_nm"], map_avg_nm=mp["avg_nm"], map_std_nm=mp["std_nm"]))
    if "valid" in mp and not mp["valid"]:
        say(_nn("  %s: map INVALID -- %d/%d fields lost every ray (finite-only max %.1f nm)"
                % (sid, mp["n_failed"], mp["n_fields"], mp["max_nm"])))
    else:
        say(_nn("  %s: map max %.1f nm  avg %.1f  (gates: exit %s, clear %s)"
                % (sid, mp["max_nm"], mp["avg_nm"], pf_(gt["exit_pass"]), pf_(gt["clear_pass"]))))


# ---------------------------------------------------------------------------------------------------------------
def default_out(tag):
    """There is no default output folder: P['outdir'] (or `--out DIR` on the command line) must name one."""
    raise ValueError("no output folder for the run '%s': give P['outdir'] (or --out DIR); there is no default" % tag)


def offset_imager(over=None, echo=True):
    """offset_imager.m.  Run the stages of the parameter set `params(over)` (P['stages'], P['gn_iters'] ...) and write
    the decks, the report, the state and the log into the folder P['outdir'] (required; it must
    not already hold a result).  The engine is started at P['model'].  Returns OUT, a dict: P, when, one dict per
    stage run (X, G, fo, map, gates, hist, deck, fig_layout, fig_map; s2 also cost_of_offset), ladder (a list of
    dicts)."""
    P = params(normalize_over(over))
    if not P["outdir"]:
        P["outdir"] = default_out(P["tag"])
    check_free(P["outdir"])
    os.makedirs(P["outdir"], exist_ok=True)
    tag = os.path.join(P["outdir"], P["tag"])
    say = Log(tag + "_run.log", echo)
    try:
        return _run(P, tag, say)
    finally:
        say.close()


def _run(P, tag, say):
    session.macos(P["model"])
    say("  figures are not made by this port; the report names the files they will have")
    # packaging advisory (compiled from the t4 retraction): the field walk tan(offset) x |M1->stop| is what
    # separates an unobscured W-fold; if it is below the beam-diameter scale, expect blocking.
    sep = tand(abs(P["offset_deg"])) * abs(_vec(P["spacings_m"])[0])
    if P["offset_deg"] != 0 and sep < 1.5 * P["EPD_m"]:
        say("  ADVISORY: field-walk separation tan(%g deg) x %.3g m = %.3f m is below ~1.5x EPD (%.3f m) -- clearance "
            "blocking is likely at this offset/envelope (PACKET 2026-08-21 addendum, t4 retraction)."
            % (P["offset_deg"], abs(_vec(P["spacings_m"])[0]), sep, 1.5 * P["EPD_m"]))
    when = datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    rpt = open(tag + "_REPORT.md", "w", encoding="utf-8")
    try:
        rpt.write(hdr_(P, when))
        OUT = dict(P=P, when=when)
        ladder = []
        stg = np.atleast_1d(np.asarray(P["stages"], float))
        X = None

        def stage_out(sid, X, G, fo, offset, lbl, hist, gt):
            stage_out_(OUT, ladder, rpt, P, tag, sid, X, G, fo, offset, lbl, hist, gt, say)
            OUT["ladder"] = copy.deepcopy(ladder)
            save_out(tag, OUT)                  # after EVERY stage, so a later stage's failure loses nothing

        def need(k):
            if X is None:
                raise DesignError("offset_imager:nostart", "stage %d needs the design of the stage before it: run "
                                  "the stages from 1" % k)

        # ================= S1: coaxial solve, on-axis box ======================
        if np.any(stg == 1):
            stage_banner_(say, "S1  coaxial symmetric-asphere solve, on-axis box")
            X = oi_seed(P)
            X["eliminate"] = "R2R3"            # S1: EFL + Petzval=0 identities
            X, hist1 = oi_solve(X, P, "S1", offset=0, target=P["s1_target_nm"], log=say)
            X, G, fo = close_refit_(X, P, 0)
            stage_out("s1", X, G, fo, 0, LABELS["s1"], hist1, None)

        # ================= S2: same mirrors at the offset box ===================
        if np.any(stg == 2):
            stage_banner_(say, "S2  the SAME mirrors at the offset box -- FPA refit only")
            need(2)
            X = copy.deepcopy(X)
            X["fpa_refit"] = np.zeros(2)
            X = pose_stop_once_(X, P, say)       # construct at the offset, then freeze
            X, hist2 = oi_solve(X, P, "fpa", log=say)
            X, G, fo = close_refit_(X, P, P["offset_deg"])
            stage_out("s2", X, G, fo, P["offset_deg"], LABELS["s2"], hist2, None)
            ctxt, cost = cost_text(P, ladder[0]["map_max_nm"], ladder[-1]["map_max_nm"])
            rpt.write(ctxt)
            rpt.flush()
            OUT["s2"]["cost_of_offset"] = cost
            save_out(tag, OUT)

        # ================= S3: re-solve symmetric surfaces at the offset ========
        if np.any(stg == 3):
            stage_banner_(say, "S3  re-solve symmetric aspheres/conics AT the offset field")
            need(3)
            K0 = np.array(X["K"], float)
            # TWO-CANDIDATE START: score the carried design and a fresh Petzval-flat seed at the offset and start
            # from the winner (offset_imager.m lines 111 to 117).
            Xc = copy.deepcopy(X)
            Xc["fpa_refit"] = np.zeros(2)
            Xc["eliminate"] = "R2R3"
            Xf = copy.deepcopy(Xc)
            Xs = oi_seed(P)
            Xf["K"], Xf["asph"], Xf["R"] = Xs["K"].copy(), Xs["asph"].copy(), Xs["R"].copy()
            qc = start_qmean_(Xc, P)
            qf = start_qmean_(Xf, P)
            say("  S3 start candidates: carry %.1f nm, fresh seed %.1f nm -> %s" % (qc, qf, tern_(qf < qc, "fresh",
                                                                                                    "carry")))
            if min(qc, qf) >= 1e9:
                # F8 (t5 experiment): both candidates scored the no-rays sentinel
                raise DesignError("offset_imager:S3untraceable",
                                  "S3: neither start candidate traces the offset box (carry %.3g nm, fresh %.3g nm "
                                  "-- 1e9 = the no-rays sentinel).  The S1 design is likely deeper than the offset "
                                  "can carry (the S2 mechanism, PACKET): cap S1 with P.s1_target_nm (e.g. the "
                                  "reference class depth) or revise the envelope/offset." % (qc, qf))
            X = Xf if qf < qc else Xc
            X = pose_stop_once_(X, P, say)       # re-construct at S3 entry, then free
            X, hist3 = oi_solve(X, P, "S3", log=say)
            X, G, fo = close_refit_(X, P, P["offset_deg"])
            stage_out("s3", X, G, fo, P["offset_deg"], LABELS["s3"], hist3, None)
            rpt.write(migration_text(K0, X["K"]))
            rpt.flush()

        # ================= S4: tilts/decenters + radii, constraints ==============
        if np.any(stg == 4):
            stage_banner_(say, "S4  open tilt/decenter + radii under the constraint set")
            need(4)
            X = copy.deepcopy(X)
            X["eliminate"] = "R3"                # S4+: Petzval released, EFL still exact
            X, hist4 = oi_solve(X, P, "S4", walls=lambda Xc, Gc: wall_check_(Xc, Gc, P), clear=True, log=say)
            X, G, fo = close_refit_(X, P, P["offset_deg"])
            gt4 = oi_gates(X, G, P, P["offset_deg"])
            stage_out("s4", X, G, fo, P["offset_deg"], LABELS["s4"], hist4, gt4)

        # ================= S5: Zernike departures ================================
        if np.any(stg == 5):
            stage_banner_(say, "S5  open Zernike departures (BornWolf, lMon frozen)")
            need(5)
            P5 = dict(P)
            if P.get("nsolve_s5") is not None:
                P5["nsolve"] = P["nsolve_s5"]
            X = oi_zern_seed(X, P5)
            X, hist5 = oi_solve(X, P5, "S5", walls=lambda Xc, Gc: wall_check_(Xc, Gc, P5), clear=True, log=say)
            X, G, fo = close_refit_(X, P, P["offset_deg"])
            gt5 = oi_gates(X, G, P, P["offset_deg"])
            stage_out("s5", X, G, fo, P["offset_deg"], LABELS["s5"], hist5, gt5)

        # ================= the ladder ============================================
        rpt.write(ladder_text(ladder))
        say("")
        say("  LADDER (dense %dx%d map max / avg / std, strict centroid nm)" % (int(P["map_n"]), int(P["map_n"])))
        for e in ladder:
            say(_nn("   %-4s %10.1f %10.1f %10.1f" % (e["stage"], e["map_max_nm"], e["map_avg_nm"],
                                                      e["map_std_nm"])))
        OUT["ladder"] = ladder
        save_out(tag, OUT)
        say("")
        say("saved %s_run.npz + .json + %s_REPORT.md" % (tag, tag))
        return OUT
    finally:
        rpt.close()
