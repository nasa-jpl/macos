"""Step D9c: MATLAB's `macos.design.twyman_green` and `macos.design.psri_bench`: two interferometer benches, each laid
out as a pair of `Bench` decks (the TEST arm and the REFERENCE arm), returned with the element numbers of their key
parts.  Neither function calls the engine: every number and every byte of the two emitted prescriptions is plain
arithmetic, equal to MATLAB's on every machine.  Lengths in mm, angles in degrees, retardance in waves.

`twyman_green(**options)`: a compensated Twyman-Green rig (the generic `bench_ifo` layout).
  TEST ARM  source -> baffle -> L1 -> BS reflect (45 deg, front-coated plate) -> compensator (double-passed) -> TEST
            OPTIC (retro) -> BS transmit -> Recomb -> L2 -> focal mask -> detector at the test optic's pupil image.
  REF ARM   the same front end -> BS transmit -> PZT (retro) -> BS internal-reflect return -> the same Recomb plane
            -> the same output train to the same detector plane.
  Glass paths balance exactly (identical plate and compensator, real internal V on the reference return).  The TEST
  OPTIC can carry the "unknown": `to_Kr` (a weak sphere) or `to_grid_file`/`to_grid_n`/`to_grid_dx` (a GridData
  figure map in the optic's own frame).
  `pbs` ('plate' default | 'cube').  'plate': a front-coated perfect-conductor plate plus a compensator; with
  `polarizing` the split is carried conceptually by an ideal polarizer in each arm.  'cube': a cemented MacNeille
  polarizing cube (one coated interface at 45 deg between two prisms of one glass; the test arm transmits out and
  reflects back, the reference arm reflects out and transmits back, each arm's double-passed quarter-wave plate
  swapping its state between the coating's s and p eigenaxes); faces are normal to their beams, no compensator;
  needs `polarizing` true.
  `optics` ('lens' default | 'oap'): the collimator L1 and the focuser L2 as lenses, or as off-axis parabola sections
  folded in the beam-splitter plane (`OAP1_AOI`, `OAP2_AOI`, `OAP1_SIDE`, `OAP2_SIDE`); `POL_IN` ('collimated' |
  'source') says where the input polarizer sits on an OAP rig.
  `tail_arch` ('singlet' | 'fieldlens' | 'doublet'): the detector leg; the detector sits at the thin-lens pupil
  image of the test optic (plus `DET_TRIM`).  `mask_prop` ('geometric' | 'nf' | 'nf_legacy', fieldlens only):
  reference spheres with NF1/NF2 legs bracket the focal mask.  `MASK_SUB` [n t]: the mask's own substrate, inserted
  inside the L2-to-mask gap.  `PLATE_SUB` [n t]: a substrate for every thin polarizing element.
  `polarizing`: input polarizer -> [splitter] -> a double-passed quarter-wave plate in each arm (fast axes
  `qwp_test_deg`, `qwp_ref_deg`, angles from the leg's local x, `perp(dir)`) -> [recomb] -> output wave plate
  (`out_qwp_deg`) -> analyzer (`analyzer_deg`) -> detector.  `ref_arm` ('flat' | 'lo'): 'lo' replaces the
  reference flat by a fibre-fed local oscillator (COPHI), plate rig only.  `SRC_AT_FOCUS` moves the source back by
  `zsource` (+ `SRC_TRIM`) so that the effective point source sits on the collimator's conjugate.
  Returns a dict G: `bt`, `br` (the Bench objects), `T`, `R` (dicts of 1-BASED element numbers: iTO iRC iMASK iDET,
  iPZT, ...; cube: iPBSf iPBSr = [face diagonal face]; lo: iLO src_lo seat), `bs` (the plate token, or the cube
  token), `det_leg` (detector leg, shared), `P` (the options after the NaN defaults are resolved), and for a cube
  `pbs` (the `pbs_macneille` design).

`psri_bench(**options)`: a phase-shifting self-referenced interferometer (P/SRI) on the DM-gauge bench: the TG96
front end followed by a Mach-Zehnder whose REFERENCE arm carries the point-diffraction pinhole and whose TEST arm
carries the beam unfiltered; both arms are recombined into one pupil-imaging tail to one camera.
  common   source -> baffle -> L1 -> BS1 reflect -> Comp -> DM (retro) -> Comp -> BS1 transmit -> Recomb plane
  TEST     -> BS2 transmit (top leg) -> [lens-glass compensator] -> M1 fold -> BS3 REFLECT (front face) -> tail
  REF      -> BS2 REFLECT (front face) -> Lr1 (focus) -> entrance sphere (NF1) -> PINHOLE seat (NF2) -> exit sphere
           -> Lr2 (recollimate) -> M3 fold -> BS3 transmit -> tail
  tail     L2 (focus) -> seat (empty) -> field lens -> camera at the DM image.
  Balance: each arm transmits ONE plate and reflects off the other's front face; the reference arm's two lenses are
  balanced by a normal-incidence plate in the test arm whose thickness is solved so that the two chief-ray optical
  paths are equal (`balance.t_comp_mm`); the reference arm's bottom fold is solved so that the two exit chiefs
  coincide.  Both arms are built several times: the test arm without the compensator, the reference arm twice (the
  second with the fold solved), then both again with the compensator.
  Returns a dict G: `bt`, `br`, `T`, `R` (iTO iRC iBS2 iM1 [iCOMP] iBS3 iL2 iSEAT iFL iDET; R also iLR1 iSPHIN iPIN
  iSPHOUT iLR2 iCHK iM3), `bs2`, `bs3` (plate tokens), `det_leg`, `balance`, `frame` (`across`, `down`), `P`.

MATLAB's axes: the source sits on the +x chief; the splitter turns the chief toward -y; the off-axis parabolas fold
in the x-y plane; the PSRI's legs run along +x, -y, +x.  MATLAB also accepts option names in any letter case or
abbreviated; Python takes the exact name.

Faults of the MATLAB code are reproduced as they are; see the report of step D9c.
"""
import math

import numpy as np

from . import mlmath
from .bench import (Bench, _char, _dbl, _fail, _is_nan, _member, _nonneg, _positive, _sub_row, _vec3,
                    _where)
from .coating import pbs_macneille
from .errors import DesignError
from .lens import _div
from .mltext import sprintf
from .telescope.mlinalg import cross3, dot3, norm3

__all__ = ["twyman_green", "psri_bench"]

_NAN = math.nan
_DEG2RAD = math.pi / 180


# ---------------------------------------------------------------------------------------------------------------------
# the options block (`arguments`): MATLAB's checks, in the order of the declarations
# ---------------------------------------------------------------------------------------------------------------------
def _logical(x, w):
    """`(1,1) logical`: a boolean, or a number (non-zero is true).  Not a scalar: IncompatibleSize; NaN or a
    scalar text: UnableToConvert (MATLAB's own answers)."""
    a = np.asarray(x)
    if (len(x) if isinstance(x, str) else a.size) != 1:
        raise DesignError("MATLAB:validation:IncompatibleSize", _where(w) + "Value must be a scalar.")
    if a.dtype.kind not in "biuf" or (a.dtype.kind == "f" and bool(np.isnan(a.reshape(-1)[0]))):
        raise DesignError("MATLAB:validation:UnableToConvert",
                          _where(w) + "Value must be of type logical or be convertible to logical.")
    return bool(a.reshape(-1)[0] != 0)


def _integer(x, w):
    v = _dbl(x, w)
    if not (math.isfinite(v) and v == math.floor(v)):
        raise DesignError("MATLAB:validators:mustBeInteger", _where(w) + "Value must be integer.")
    return v


def _pos_integer(x, w):
    return _positive(_integer(x, w), w)


def _coat3(x, w):
    """`(:,3) double`: an L x 3 array (a vector of 3 is one row, an empty array is none)."""
    a = np.asarray(x)
    if a.dtype.kind not in "biuf":
        raise DesignError("MATLAB:validation:IncompatibleSize", _where(w) + "Value must be a matrix with 3 columns.")
    if a.size == 0:
        return np.zeros((0, 3))
    if a.ndim == 1:
        a = a.reshape(1, -1)
    if a.ndim != 2 or a.shape[1] != 3:
        raise DesignError("MATLAB:validation:IncompatibleSize", _where(w) + "Value must be a matrix with 3 columns.")
    return np.array(a, dtype=float)


def _row(x, w):
    """`(1,:) double`."""
    return _sub_row(x, w)


def _pos(x, w):
    return _positive(x, w)


def _nonneg_(x, w):
    return _nonneg(x, w)


def _mem_text(members):
    return lambda x, w: _member(_char(x, w), members, w)


def _mem_num(members):
    return lambda x, w: _member(_dbl(x, w), members, w)


_D = _dbl


def _parse(spec, opts):
    """The resolved options: a dict in the order of the declarations, the defaults for what was not given and the
    checked value for what was.  An unknown name is refused as MATLAB refuses it."""
    names = [s[0] for s in spec]
    for k in opts:
        if k not in names:
            raise DesignError("MATLAB:TooManyInputs", "Invalid argument name '%s'. Name must be one of these:\n%s"
                              % (k, "".join("    '%s'\n" % n for n in names)))
    P = {}
    for name, default, check in spec:
        if name in opts:
            P[name] = check(opts[name], name)
        elif isinstance(default, np.ndarray):
            P[name] = default.copy()
        else:
            P[name] = default
    return P


# ---------------------------------------------------------------------------------------------------------------------
# twyman_green
# ---------------------------------------------------------------------------------------------------------------------
_TG_SPEC = [
    ("F1", 500.0, _D), ("F2", 250.0, _D), ("BS_AOI", 45.0, _pos), ("D_LENS", 60.0, _D), ("N_GLASS", 1.5, _D),
    ("R_BAFFLE", 12.5, _D), ("D_SB", 250.0, _D), ("FILL", 0.95, _D), ("BS_T", 1.5, _D),
    ("PLATE_SUB", np.zeros(0), _row), ("EDGE_MARGIN", 2.0, _nonneg_), ("MASK_SUB", np.zeros(0), _row),
    ("D_L1_BS", 150.0, _D), ("D_BS_TO", 250.0, _D), ("D_BS_CMP", 100.0, _D), ("D_RECOMB", 5.0, _D),
    ("D_RC_L2", _NAN, _D), ("R_TO_AP", 30.0, _D), ("L1_Kr", 236.866, _D), ("L1_Kc", -0.5829, _D),
    ("L2_Kr", -124.076, _D), ("L2_Kc", -0.5826, _D), ("ep_ref", False, _logical),
    ("optics", "lens", _mem_text(("lens", "oap"))), ("OAP1_AOI", 15.0, _pos), ("OAP2_AOI", 15.0, _pos),
    ("OAP1_SIDE", 1.0, _mem_num((-1, 1))), ("OAP2_SIDE", 1.0, _mem_num((-1, 1))), ("ngridpts", 63.0, _D),
    ("to_Kr", 0.0, _D), ("to_grid_file", "", _char), ("to_grid_n", 0.0, _D), ("to_grid_dx", 0.0, _D),
    ("tail_arch", "singlet", _mem_text(("singlet", "fieldlens", "doublet"))),
    ("mask_prop", "geometric", _mem_text(("geometric", "nf", "nf_legacy"))), ("DET_TRIM", 0.0, _D),
    ("MASK_TRIM", 0.0, _D), ("FL_F", 150.0, _D), ("FL_Kc", _NAN, _D), ("FL_D", 12.0, _D), ("D_MASK_FL", 5.0, _D),
    ("L2A_F", 500.0, _D), ("L2B_F", 500.0, _D), ("L2_SEP", 25.0, _D), ("L2A_Kc", _NAN, _D), ("L2B_Kc", _NAN, _D),
    ("polarizing", False, _logical), ("pol_in_deg", 45.0, _D), ("qwp_test_deg", _NAN, _D),
    ("qwp_ref_deg", _NAN, _D), ("out_qwp_deg", _NAN, _D), ("analyzer_deg", 0.0, _D), ("qwp_ret", 0.25, _D),
    ("D_QWP", 25.0, _D), ("D_POL", 10.0, _D), ("POL_IN", "collimated", _mem_text(("collimated", "source"))),
    ("SRC_AT_FOCUS", False, _logical), ("zsource", 25.0, _D), ("SRC_TRIM", 0.0, _D),
    ("pbs", "plate", _mem_text(("plate", "cube"))), ("CUBE_SIDE", 60.0, _pos), ("CUBE_N", _NAN, _D),
    ("pbs_coat", np.full((1, 3), _NAN), _coat3), ("pbs_nperiod", 4.0, _pos_integer), ("ar_faces", True, _logical),
    ("AR_N", 1.38, _pos), ("ref_arm", "flat", _mem_text(("flat", "lo"))), ("LO_Kr", _NAN, _D), ("LO_Kc", _NAN, _D),
    ("LO_TRIM", _NAN, _D), ("LO_DX", np.zeros(3), _vec3),
]


def twyman_green(**opts):
    """MATLAB `macos.design.twyman_green(...)`: both arms of a compensated Twyman-Green interferometer (see the
    module text for the bench and the options; every option is a keyword with MATLAB's name and default).  Returns
    the dict G: `bt br T R bs det_leg P` (and `pbs` for a cube).  Refusals carry MATLAB's identifier and text.
    Axes: the source sits on the +x chief; the splitter turns the chief toward -y; the off-axis parabolas fold in the
    x-y plane.  MATLAB also accepts these names in any letter case or abbreviated; Python takes the exact name."""
    P = _parse(_TG_SPEC, opts)

    # ---- azimuth defaults, resolved per PBS flavour -------------------------------------------------------------
    cube = P["pbs"] == "cube"
    if _is_nan(P["qwp_test_deg"]):
        P["qwp_test_deg"] = 45 * float(cube)
    if _is_nan(P["qwp_ref_deg"]):
        P["qwp_ref_deg"] = 45.0
    if _is_nan(P["out_qwp_deg"]):
        P["out_qwp_deg"] = 45 * float(cube)
    if _is_nan(P["D_RC_L2"]):
        P["D_RC_L2"] = 200 - _div(float(cube) * P["CUBE_SIDE"], 2)

    # ---- BS fold direction from the AOI --------------------------------------------------------------------------
    if abs(P["BS_AOI"] - 45) < 1e-12:
        bs_out = np.array([0.0, -1.0, 0.0])
    else:
        turn = 180 - 2 * P["BS_AOI"]
        bs_out = np.array([mlmath._cosd(turn), -mlmath._sind(turn), 0.0])

    # ---- v2: cemented MacNeille cube (built first: both arms share one cube token) --------------------------------
    if cube and P["ref_arm"] == "lo":
        _fail("twyman_green: 'ref_arm','lo' (COPHI) is built on the plate rig only.")
    if cube:
        if not P["polarizing"]:
            _fail("twyman_green: 'pbs','cube' IS the polarization split -- it needs 'polarizing',true (the arm "
                  "waveplates route the light).")
        PBS = pbs_macneille(nperiod=P["pbs_nperiod"], lambda_=6.328e-4, aoi=45)
        if not _is_nan(P["CUBE_N"]):
            PBS = pbs_macneille(nperiod=P["pbs_nperiod"], lambda_=6.328e-4, aoi=45, n_glass=P["CUBE_N"])
        coat_d = P["pbs_coat"]
        if coat_d.size > 0 and bool(np.all(np.isnan(coat_d))):
            coat_d = PBS["layers"]
        if P["ar_faces"]:
            coat_ar = np.array([[P["AR_N"], 0.0, 0.25]])
        else:
            coat_ar = np.zeros((0, 3))
        n_prism = PBS["n_glass"]

    # ---- test arm ---------------------------------------------------------------------------------------------
    T = {}
    R = {}
    if cube:
        bt = front_end(P, "ifo_test")
        bt.add_polarizer(P["D_POL"], ax_local(bt.dir, P["pol_in_deg"]), name="PolIn", substrate=P["PLATE_SUB"])
        cubetok = bt.pbs_cube(P["D_L1_BS"] - P["D_POL"], bs_out, side=P["CUBE_SIDE"], n=n_prism, coat=coat_d,
                              ar=coat_ar, name="PBS")
        T["iPBSf"] = bt.add_pbs_pass(cubetok, mode="transmit", tag="f")
        leg_to = P["D_BS_TO"] - _div(P["CUBE_SIDE"], 2) - P["D_QWP"]
        if not leg_to > 0:
            _fail("twyman_green: cube too large for D_BS_TO.")
        qa_t = ax_local(bt.dir, P["qwp_test_deg"])
        bt.add_waveplate(leg_to, qa_t, P["qwp_ret"], name="QWPtestIn", substrate=P["PLATE_SUB"])
        T["iTO"] = bt.add_mirror(P["D_QWP"], name="TestOptic", aprad=P["R_TO_AP"], Kr=P["to_Kr"],
                                 grid_file=P["to_grid_file"], grid_n=P["to_grid_n"], grid_dx=P["to_grid_dx"])
        bt.add_waveplate(P["D_QWP"], qa_t, P["qwp_ret"], name="QWPtestOut", substrate=P["PLATE_SUB"])
        T["iPBSr"] = bt.add_pbs_pass(cubetok, mode="reflect", tag="r")
        T["iRC"] = bt.add_reference(P["D_RECOMB"], "Recomb")
        T, det_leg = tail(bt, P, T, T["iTO"], None)

        # ---- reference arm
        br = front_end(P, "ifo_ref")
        br.add_polarizer(P["D_POL"], ax_local(br.dir, P["pol_in_deg"]), name="PolIn", substrate=P["PLATE_SUB"])
        R["iPBSf"] = br.add_pbs_pass(cubetok, mode="reflect", tag="f")
        qa_r = ax_local(br.dir, P["qwp_ref_deg"])
        br.add_waveplate(leg_to, qa_r, P["qwp_ret"], name="QWPrefIn", substrate=P["PLATE_SUB"])
        R["iPZT"] = br.add_mirror(P["D_QWP"], name="PZT")
        br.add_waveplate(P["D_QWP"], qa_r, P["qwp_ret"], name="QWPrefOut", substrate=P["PLATE_SUB"])
        R["iPBSr"] = br.add_pbs_pass(cubetok, mode="transmit", tag="r")
        d_rc = dot3(bt.elt(T["iRC"])["vpt"] - br.pos, br.dir)
        if not d_rc > 0:
            _fail("twyman_green: recomb plane behind the reference return")
        R["iRC"] = br.add_reference(d_rc, "Recomb")
        R, _ = tail(br, P, R, None, det_leg)
        return {"bt": bt, "br": br, "T": T, "R": R, "bs": cubetok, "det_leg": det_leg, "P": P, "pbs": PBS}

    bt = front_end(P, "ifo_test")
    # input polarizer in the collimated pre-BS leg; it steals its standoff from the L1->BS leg so the BS stays put
    if P["polarizing"] and not pol_at_source_(P):
        bt.add_polarizer(P["D_POL"], ax_local(bt.dir, P["pol_in_deg"]), name="PolIn", substrate=P["PLATE_SUB"])
        d_l1_bs = P["D_L1_BS"] - P["D_POL"]
    else:
        d_l1_bs = P["D_L1_BS"]                       # POL_IN 'source': front_end already placed it
    _, bs = bt.add_bs_reflect(d_l1_bs, bs_out, thickness=P["BS_T"], n=P["N_GLASS"])
    cmp = bt.plate(P["D_BS_CMP"], bs["psi"], thickness=P["BS_T"], n=P["N_GLASS"], name="Comp")
    bt.add_bs_transmit(cmp, tag="d")
    leg_to = P["D_BS_TO"] - P["D_BS_CMP"] - P["BS_T"]
    if P["polarizing"]:
        # double-passed QWP: the SAME global fast axis both passes -> net half-wave; ONE physical plate, D_QWP before
        # the retro: the forward pass ('In') is placed there too
        qa_t = ax_local(bt.dir, P["qwp_test_deg"])
        bt.add_waveplate(leg_to - P["D_QWP"], qa_t, P["qwp_ret"], name="QWPtestIn", substrate=P["PLATE_SUB"])
        leg_to = P["D_QWP"]
    T["iTO"] = bt.add_mirror(leg_to, name="TestOptic", aprad=P["R_TO_AP"], Kr=P["to_Kr"],
                             grid_file=P["to_grid_file"], grid_n=P["to_grid_n"], grid_dx=P["to_grid_dx"])
    if P["polarizing"]:
        bt.add_waveplate(P["D_QWP"], qa_t, P["qwp_ret"], name="QWPtestOut", substrate=P["PLATE_SUB"])
    bt.add_bs_transmit(cmp, tag="u")
    bt.add_bs_transmit(bs, tag="o")
    T["iRC"] = bt.add_reference(P["D_RECOMB"], "Recomb")
    T, det_leg = tail(bt, P, T, T["iTO"], None)

    # ---- reference arm
    if P["ref_arm"] == "lo":
        br, R = lo_arm_(P, bs, bt, T, det_leg)
        return {"bt": bt, "br": br, "T": T, "R": R, "bs": bs, "det_leg": det_leg, "P": P}
    br = front_end(P, "ifo_ref")
    if P["polarizing"] and not pol_at_source_(P):
        br.add_polarizer(P["D_POL"], ax_local(br.dir, P["pol_in_deg"]), name="PolIn", substrate=P["PLATE_SUB"])
    br.add_bs_transmit(bs, tag="f")
    leg_pzt = P["D_BS_TO"]
    if P["polarizing"]:
        qa_r = ax_local(br.dir, P["qwp_ref_deg"])
        br.add_waveplate(leg_pzt - P["D_QWP"], qa_r, P["qwp_ret"], name="QWPrefIn", substrate=P["PLATE_SUB"])
        leg_pzt = P["D_QWP"]
    R["iPZT"] = br.add_mirror(leg_pzt, name="PZT")
    if P["polarizing"]:
        br.add_waveplate(P["D_QWP"], qa_r, P["qwp_ret"], name="QWPrefOut", substrate=P["PLATE_SUB"])
    br.add_bs_reflect_return(bs)
    d_rc = dot3(bt.elt(T["iRC"])["vpt"] - br.pos, br.dir)
    if not d_rc > 0:
        _fail("twyman_green: recomb plane behind the reference return")
    R["iRC"] = br.add_reference(d_rc, "Recomb")
    R, _ = tail(br, P, R, None, det_leg)
    return {"bt": bt, "br": br, "T": T, "R": R, "bs": bs, "det_leg": det_leg, "P": P}


def lo_arm_(P, bs, bt, T, det_leg):
    """COPHI's local-oscillator arm at the reference flat's seat.  The seat is found by walking the reference arm's
    own chief exactly as the 'flat' build does (front end -> splitter transmit -> D_BS_TO), so the LO enters where the
    flat's return left from, along the same direction.  Returns `(br, R)`."""
    probe = front_end(P, "lo_probe")
    if P["polarizing"] and not pol_at_source_(P):
        probe.add_polarizer(P["D_POL"], ax_local(probe.dir, P["pol_in_deg"]), name="PolIn", substrate=P["PLATE_SUB"])
    probe.add_bs_transmit(bs, tag="f")
    seat = probe.pos + P["D_BS_TO"] * probe.dir                  # the flat's vertex
    d_lo = -probe.dir                                            # the flat's normal-incidence return
    Kr = P["LO_Kr"]
    if _is_nan(Kr):
        Kr = P["L1_Kr"]
    Kc = P["LO_Kc"]
    if _is_nan(Kc):
        Kc = P["L1_Kc"]
    tr = P["LO_TRIM"]
    if _is_nan(tr):
        tr = P["SRC_TRIM"] * float(P["optics"] == "lens")
    d_src = P["F1"]
    if P["SRC_AT_FOCUS"]:
        d_src = P["F1"] + P["zsource"] + tr
    AP = 2 * mlmath.atan(_div(P["R_BAFFLE"], P["D_SB"])) * P["FILL"]      # the test arm's cone: same beam
    src = seat - d_src * d_lo + P["LO_DX"]                       # the fiber tip (+ its drift)
    br = Bench("cophi_lo", aperture=AP, ngridpts=P["ngridpts"], pos=src, dir=d_lo, zsource=P["zsource"])
    br.add_baffle(P["D_SB"], P["R_BAFFLE"], name="LOBaffle")
    Llo = br.add_lens(d_src - P["D_SB"], P["F1"], P["D_LENS"], mode="collimate", edge_margin=P["EDGE_MARGIN"],
                      n=P["N_GLASS"], name="LOColl")
    e = br.elt(Llo["i_pow"])
    e["Kr"] = Kr
    e["Kc"] = Kc
    R = {"src_lo": src, "iLO": Llo["i_pow"], "seat": seat}
    br.add_bs_reflect_return(bs)
    d_rc = dot3(bt.elt(T["iRC"])["vpt"] - br.pos, br.dir)
    if not d_rc > 0:
        _fail("twyman_green: recomb plane behind the LO return")
    R["iRC"] = br.add_reference(d_rc, "Recomb")
    R, _ = tail(br, P, R, None, det_leg)
    return br, R


def pol_at_source_(P):
    """True when the input polarizer belongs in the diverging leg.  Only meaningful on a reflective front end; a lens
    collimator has no conjugate leg coming back along the collimated axis, so the option is ignored there."""
    return P["optics"] == "oap" and P["POL_IN"] == "source"


def front_end(P, name):
    """The source, its baffle and the collimator L1 (a lens, or an OAP section with the fold kept entirely in the
    source -> OAP1 leg so that the bench leaves the collimator along +x as the lens rig does)."""
    AP = 2 * mlmath.atan(_div(P["R_BAFFLE"], P["D_SB"])) * P["FILL"]
    if P["optics"] == "oap":
        d_out = np.array([1.0, 0.0, 0.0])
        dev = (180 - 2 * P["OAP1_AOI"]) * _DEG2RAD                # chief turn = 180 - 2*AOI
        a = P["OAP1_SIDE"] * dev                                 # rotate d_out by -turn to recover the incoming dir
        c = mlmath.cos(-a)
        s = mlmath.sin(-a)
        d_in = np.array([c * d_out[0] - s * d_out[1], s * d_out[0] + c * d_out[1], 0.0])
        pole = np.array([P["F1"], 0.0, 0.0])                     # == lens-rig L1 pole
        d_src = P["F1"]
        if P["SRC_AT_FOCUS"]:
            d_src = P["F1"] + P["zsource"] + P["SRC_TRIM"]
        src = pole - d_src * d_in
        b = Bench(name, aperture=AP, ngridpts=P["ngridpts"], pos=src, dir=d_in, zsource=P["zsource"])
        b.add_baffle(P["D_SB"], P["R_BAFFLE"])
        d_pole = d_src - P["D_SB"]
        if P["polarizing"] and pol_at_source_(P):
            # the input polarizer in the DIVERGING leg, D_POL past the baffle; its axis is reflected back through
            # OAP1 so that the state arriving at the splitter is the record's
            a_out = ax_local(d_out, P["pol_in_deg"])
            nh = d_out - d_in
            nh = nh / norm3(nh)                                  # pole normal (bisector)
            a_in = a_out - 2 * dot3(a_out, nh) * nh
            b.add_polarizer(P["D_POL"], a_in, name="PolIn", substrate=P["PLATE_SUB"])
            d_pole = d_pole - P["D_POL"]
        b.add_oap(d_pole, d_out, mode="collimate", focus_dist=P["F1"], name="L1", aprad=_div(P["D_LENS"], 2))
    else:
        # the lens rig.  SRC_AT_FOCUS moves the bench ORIGIN back by zsource (+ SRC_TRIM), which lands the effective
        # point source on the conjugate and leaves the powered face at the coordinates the record used.
        d_src = P["F1"]
        if P["SRC_AT_FOCUS"]:
            d_src = P["F1"] + P["zsource"] + P["SRC_TRIM"]
        b = Bench(name, aperture=AP, ngridpts=P["ngridpts"], pos=np.array([P["F1"] - d_src, 0.0, 0.0]),
                  zsource=P["zsource"])
        b.add_baffle(P["D_SB"], P["R_BAFFLE"])
        L1 = b.add_lens(d_src - P["D_SB"], P["F1"], P["D_LENS"], mode="collimate", edge_margin=P["EDGE_MARGIN"],
                        n=P["N_GLASS"], name="L1")
        e = b.elt(L1["i_pow"])
        e["Kr"] = P["L1_Kr"]
        e["Kc"] = P["L1_Kc"]
    return b


def add_focuser(b, dist, P):
    """L2 as a lens (default) or an OAP (`optics` 'oap').  Returns the dict L: `idx` (the powered surface's element
    number), `s` (its path station), `thk` (glass thickness; 0 for an OAP), `F` (the design focal length F2).  The OAP
    folds the recomb -> detector leg in the beam-splitter plane at OAP2_AOI."""
    if P["optics"] == "oap":
        d_rc = b.dir
        dev = (180 - 2 * P["OAP2_AOI"]) * _DEG2RAD
        a = P["OAP2_SIDE"] * dev
        c = mlmath.cos(a)
        s = mlmath.sin(a)
        out = np.array([c * d_rc[0] - s * d_rc[1], s * d_rc[0] + c * d_rc[1], 0.0])
        O = b.add_oap(dist, out, mode="focus", focus_dist=P["F2"], name="L2", aprad=_div(P["D_LENS"], 2))
        return {"idx": O["i"], "s": b.elt(O["i"])["s"], "thk": 0.0, "F": P["F2"]}
    L2 = b.add_lens(dist, P["F2"], P["D_LENS"], mode="focus", edge_margin=P["EDGE_MARGIN"], n=P["N_GLASS"],
                    name="L2")
    e = b.elt(L2["i_pow"])
    e["Kr"] = P["L2_Kr"]
    e["Kc"] = P["L2_Kc"]
    return {"idx": L2["i_pow"], "s": b.elt(L2["i_pow"])["s"], "thk": L2["thickness"], "F": P["F2"]}


def tail(b, P, ix, conj_elt, det_leg):
    """Detector leg: Recomb -> (L2 architecture) -> FocalMask -> Detector at the TEST-OPTIC pupil conjugate.  Shared
    by both arms (same `det_leg`).  `conj_elt` None (MATLAB's []) takes `det_leg` as given.  The polarizing output leg
    (output wave plate, analyzer) steals 2*D_POL from the Recomb -> L2 leg.  Returns `(ix, det_leg)`."""
    d_rc_l2 = P["D_RC_L2"]
    if not (P["mask_prop"] == "geometric" or P["tail_arch"] == "fieldlens"):
        _fail("twyman_green: mask_prop='nf'/'nf_legacy' is implemented for tail_arch='fieldlens' only.")
    if P["polarizing"]:
        ix["iOutQWP"] = b.add_waveplate(P["D_POL"], ax_local(b.dir, P["out_qwp_deg"]), P["qwp_ret"], name="OutQWP",
                                        substrate=P["PLATE_SUB"])
        ix["iAnalyzer"] = b.add_polarizer(P["D_POL"], ax_local(b.dir, P["analyzer_deg"]), name="Analyzer",
                                          substrate=P["PLATE_SUB"])
        d_rc_l2 = P["D_RC_L2"] - 2 * P["D_POL"]
    arch = P["tail_arch"]
    if arch == "singlet":                                        # original architecture (default)
        L2 = add_focuser(b, d_rc_l2, P)
        ix["iMASK"] = b.add_reference(mask_plate_(b, P["MASK_SUB"], L2["F"] - L2["thk"] + P["MASK_TRIM"]),
                                      "FocalMask")
        if conj_elt is not None:
            s_o = L2["s"] - b.elt(conj_elt)["s"]
            s_i = _div(1, _div(1, L2["F"]) - _div(1, s_o))
            det_leg = s_i - (b.elt(ix["iMASK"])["s"] - L2["s"]) + P["DET_TRIM"]
        ix["iDET"] = b.add_detector(det_leg, "Detector")
    elif arch == "fieldlens":                                    # field lens just behind the mask
        L2 = add_focuser(b, d_rc_l2, P)
        dmask = L2["F"] - L2["thk"] + P["MASK_TRIM"]
        if P["mask_prop"] == "nf" or P["mask_prop"] == "nf_legacy":
            # NF1/NF2 sandwich: a reference SPHERE concentric with the focus carries the sphere -> plane leg onto the
            # FocalMask; the mask's own leg goes plane -> sphere onto a matching sphere behind it
            d_in = 0.85 * dmask
            d_sph = mask_plate_(b, P["MASK_SUB"], dmask - d_in)
            b.add_reference(d_sph, "MaskSphereIn", surface="Conic", kr=-d_in, proptype="NF1", zelt=d_in)
            ix["iMASK"] = b.add_reference(d_in, "FocalMask", proptype="NF2", zelt=1e22)
            d_out = 0.6 * P["D_MASK_FL"]                         # the exit sphere's STATION
            if P["mask_prop"] == "nf":
                z_out = d_in                                     # SYMMETRIC sandwich
            else:
                z_out = d_out                                    # LEGACY: asymmetric
            b.add_reference(d_out, "MaskSphereOut", surface="Conic", kr=-z_out, zelt=z_out)
            d_fl = P["D_MASK_FL"] - d_out
        else:
            d_m = mask_plate_(b, P["MASK_SUB"], dmask)
            ix["iMASK"] = b.add_reference(d_m, "FocalMask")
            d_fl = P["D_MASK_FL"]
        fl_kw = {}
        if not _is_nan(P["FL_Kc"]):
            fl_kw["Kc"] = P["FL_Kc"]
        FL = b.add_lens(d_fl, P["FL_F"], P["FL_D"], mode="focus", n=P["N_GLASS"], name="FL",
                        edge_margin=P["EDGE_MARGIN"], **fl_kw)
        if conj_elt is not None:
            s_o = L2["s"] - b.elt(conj_elt)["s"]
            s_i1 = _div(1, _div(1, L2["F"]) - _div(1, s_o))      # DM image via L2
            d12 = b.elt(FL["i_pow"])["s"] - L2["s"]
            s_o2 = d12 - s_i1                                    # < 0 = virtual object
            s_i2 = _div(1, _div(1, P["FL_F"]) - _div(1, s_o2))
            det_leg = s_i2 - FL["thickness"] + P["DET_TRIM"]
        if P["ep_ref"]:
            ix["iEP"] = b.add_reference(det_leg, "ExitPupil")    # nElt-1 for pupil_quality
            ix["iDET"] = b.add_detector(1e-6, "Detector")
        else:
            ix["iDET"] = b.add_detector(det_leg, "Detector")
    elif arch == "doublet":                                      # L2 as two air-spaced singlets
        if P["optics"] == "oap":
            _fail("twyman_green: optics='oap' supports tail_arch singlet/fieldlens only.")
        kA = {} if _is_nan(P["L2A_Kc"]) else {"Kc": P["L2A_Kc"]}
        A = b.add_lens(d_rc_l2, P["L2A_F"], P["D_LENS"], mode="focus", n=P["N_GLASS"], name="L2A",
                       edge_margin=P["EDGE_MARGIN"], **kA)
        kB = {} if _is_nan(P["L2B_Kc"]) else {"Kc": P["L2B_Kc"]}
        gap = P["L2_SEP"] - A["thickness"]
        if not gap > 0:
            _fail(sprintf("twyman_green: L2_SEP %.3g <= L2A thickness %.3g", P["L2_SEP"], A["thickness"]))
        B = b.add_lens(gap, P["L2B_F"], P["D_LENS"], mode="focus", n=P["N_GLASS"], name="L2B",
                       edge_margin=P["EDGE_MARGIN"], **kB)
        # focus of the pair for collimated input (thin-lens seed)
        s_iB = _div(1, _div(1, P["L2B_F"]) - _div(1, P["L2_SEP"] - P["L2A_F"]))
        if not s_iB > B["thickness"]:
            _fail("twyman_green: doublet focus inside L2B")
        ix["iMASK"] = b.add_reference(mask_plate_(b, P["MASK_SUB"], s_iB - B["thickness"] + P["MASK_TRIM"]),
                                      "FocalMask")
        if conj_elt is not None:
            s_o = b.elt(A["i_pow"])["s"] - b.elt(conj_elt)["s"]
            s_i1 = _div(1, _div(1, P["L2A_F"]) - _div(1, s_o))
            d12 = b.elt(B["i_pow"])["s"] - b.elt(A["i_pow"])["s"]
            s_o2 = d12 - s_i1
            s_i2 = _div(1, _div(1, P["L2B_F"]) - _div(1, s_o2))
            det_leg = (b.elt(B["i_pow"])["s"] + s_i2) - b.elt(ix["iMASK"])["s"] + P["DET_TRIM"]
        ix["iDET"] = b.add_detector(det_leg, "Detector")
    return ix, det_leg


def ax_local(dir_, deg):
    """A polarization axis at DEG (from the local x) in the transverse plane of a beam travelling along DIR.  The
    local basis is (u1, u2) = (perp(dir), cross(dir, perp(dir))), the same right-handed transverse frame the Bench
    emitter uses for xObs, so '45 deg' means the same physical direction in every folded leg."""
    d = np.asarray(dir_, dtype=float).reshape(-1)
    u1 = Bench.perp(d)
    u2 = cross3(d, u1)
    return mlmath._cosd(deg) * u1 + mlmath._sind(deg) * u2


def mask_plate_(b, sub, d_total):
    """The mask's substrate, inserted INSIDE the gap ahead of it: the two faces are placed so that the distance still
    to run after them is the returned D_REST (1 mm of air behind the plate) and the total is unchanged at D_TOTAL, so
    the mask (or the sandwich's entrance sphere) does not move when the plate is switched on.  `sub` empty: the plate
    is off and D_TOTAL is returned."""
    if np.size(sub) == 0:
        return d_total
    if not (np.size(sub) == 2 and sub[0] > 1 and sub[1] > 0):
        _fail("twyman_green: MASK_SUB must be [n t] with n > 1 and t > 0.")
    gap = 1.0                                                    # mm of air behind the plate
    if not d_total > sub[1] + 2 * gap:
        _fail(sprintf("twyman_green: MASK_SUB plate (%g mm) does not fit in the %g mm run to the mask.",
                      float(sub[1]), d_total))
    b.add_substrate(d_total - float(sub[1]) - gap, float(sub[0]), float(sub[1]), name="MaskSub")
    return gap


# ---------------------------------------------------------------------------------------------------------------------
# psri_bench
# ---------------------------------------------------------------------------------------------------------------------
_PS_SPEC = [
    ("F1", 857.1428571428571, _D), ("F2", 428.5714285714286, _D), ("BS_AOI", 7.0, _pos),
    ("D_LENS", 102.8571428571429, _D), ("N_GLASS", 1.5, _D), ("R_BAFFLE", 21.42857142857143, _D),
    ("D_SB", 428.5714285714286, _D), ("FILL", 0.95, _D), ("BS_T", 2.571428571428571, _D),
    ("D_L1_BS", 257.1428571428571, _D), ("D_BS_TO", 700.0, _D), ("D_BS_CMP", 171.4285714285714, _D),
    ("D_RECOMB", 5.0, _D), ("R_TO_AP", 51.42857142857143, _D), ("L1_Kr", 406.0560000000000, _D),
    ("L1_Kc", -0.5829, _D), ("L2_Kr", -212.7017142857143, _D), ("L2_Kc", -0.5826, _D), ("ngridpts", 63.0, _D),
    ("to_Kr", 0.0, _D), ("to_grid_file", "", _char), ("to_grid_n", 0.0, _D), ("to_grid_dx", 0.0, _D),
    ("D_RC_BS2", 60.0, _D), ("MZ_T", 2.571428571428571, _D), ("MZ_C", 320.0, _D), ("MZ_A", 120.0, _D),
    ("F_REF", 300.0, _D), ("D_REF_OUT", 25.0, _D), ("MZ_B", 120.0, _D), ("REF_TRIM", 0.0, _D),
    ("LR1_Kc", _NAN, _D), ("LR2_Kc", _NAN, _D), ("M_APRAD", 75.0, _D), ("D_COMP", 60.0, _D),
    ("D_BS3_L2", 200.0, _D), ("MASK_TRIM", -5.582, _D), ("FL_F", 42.5325, _D), ("FL_Kc", -2.58764, _D),
    ("FL_D", 20.57142857142857, _D), ("D_MASK_FL", 39.7694, _D), ("DET_TRIM", -1.2473, _D),
]


def psri_bench(**opts):
    """MATLAB `macos.design.psri_bench(...)`: a buildable P/SRI (see the module text).  Every option is a keyword with
    MATLAB's name and default; an unknown name is refused (`MATLAB:TooManyInputs`).  Returns the dict G: `bt br T R
    bs2 bs3 det_leg balance frame P`.
    Axes: the legs run along +x, -y, +x (source on the +x chief, the splitter turns it toward -y).  MATLAB also
    accepts these names in any letter case or abbreviated; Python takes the exact name."""
    P = _parse(_PS_SPEC, opts)
    turn = 180 - 2 * P["BS_AOI"]
    bs1_out = np.array([mlmath._cosd(turn), -mlmath._sind(turn), 0.0])
    # The Mach-Zehnder is laid out in the frame of the chief AFTER the DM return: 'across' = that chief, 'down' = its
    # in-plane normal on the -y side.
    bt, T, bs2, bs3, det_leg, fr = psri_build_test(P, bs1_out, 0.0, _NAN)
    # ===== the reference arm: solve the bottom fold so the exit chiefs coincide
    c_exit = dot3(bt.elt(T["iBS3"])["vpt"], fr["down"])            # the test arm's exit chief, 'down' coordinate
    br, R = psri_build_ref(P, bs1_out, fr, bs2, bs3, bt, T, det_leg, c_exit)
    dc = dot3(br.elt(int(R["iBS3"][1]))["vpt"], fr["down"]) - c_exit   # exit-chief offset after the transmit
    br, R = psri_build_ref(P, bs1_out, fr, bs2, bs3, bt, T, det_leg, c_exit - dc)
    # ===== the compensator: null the chief optical path difference
    oplA = psri_chief_opl(bt, T["iDET"])
    oplB = psri_chief_opl(br, R["iDET"])
    t_comp = _div(oplB - oplA, P["N_GLASS"] - 1)                  # normal-incidence plate in the TEST arm
    if not t_comp > 0:
        _fail(sprintf("psri_bench: the reference arm is the shorter one (dOPL %.3f mm); shorten MZ_B or lengthen MZ_A",
                      oplB - oplA))
    bt, T, bs2, bs3, det_leg, fr = psri_build_test(P, bs1_out, t_comp, _NAN)
    br, R = psri_build_ref(P, bs1_out, fr, bs2, bs3, bt, T, det_leg, c_exit - dc)
    oplA = psri_chief_opl(bt, T["iDET"])
    oplB = psri_chief_opl(br, R["iDET"])
    exit_off = br.elt(int(R["iBS3"][1]))["vpt"] - bt.elt(T["iBS3"])["vpt"]
    det_off = br.elt(R["iDET"])["vpt"] - bt.elt(T["iDET"])["vpt"]
    bal = {"opl_test_mm": oplA, "opl_ref_mm": oplB, "dopl_mm": oplB - oplA, "t_comp_mm": t_comp,
           "exit_offset_mm": norm3(exit_off - dot3(exit_off, fr["across"]) * fr["across"]),
           "det_offset_mm": norm3(det_off), "ref_dir_at_exit": br.elt(int(R["iBS3"][1]))["psi"].copy(),
           "test_dir_at_exit": bt.elt(T["iL2"])["psi"].copy()}
    return {"bt": bt, "br": br, "T": T, "R": R, "bs2": bs2, "bs3": bs3, "det_leg": det_leg, "balance": bal,
            "frame": fr, "P": P}


def psri_front_end(P, name):
    """Source, baffle and the collimator L1 (a lens; its powered face's Kr and Kc set after it is made)."""
    AP = 2 * mlmath.atan(_div(P["R_BAFFLE"], P["D_SB"])) * P["FILL"]
    b = Bench(name, aperture=AP, ngridpts=P["ngridpts"])
    b.add_baffle(P["D_SB"], P["R_BAFFLE"])
    L1 = b.add_lens(P["F1"] - P["D_SB"], P["F1"], P["D_LENS"], mode="collimate", n=P["N_GLASS"], name="L1")
    e = b.elt(L1["i_pow"])
    e["Kr"] = P["L1_Kr"]
    e["Kc"] = P["L1_Kc"]
    return b


def psri_common_arm(b, P, bs1_out, ix):
    """BS1 reflect -> compensator -> DM (retro) -> compensator -> BS1 transmit -> Recomb.  Returns `(ix, iRC)`."""
    _, bs1 = b.add_bs_reflect(P["D_L1_BS"], bs1_out, thickness=P["BS_T"], n=P["N_GLASS"])
    cmp = b.plate(P["D_BS_CMP"], bs1["psi"], thickness=P["BS_T"], n=P["N_GLASS"], name="Comp")
    b.add_bs_transmit(cmp, tag="d")
    leg_to = P["D_BS_TO"] - P["D_BS_CMP"] - P["BS_T"]
    ix["iTO"] = b.add_mirror(leg_to, name="TestOptic", aprad=P["R_TO_AP"], Kr=P["to_Kr"],
                             grid_file=P["to_grid_file"], grid_n=P["to_grid_n"], grid_dx=P["to_grid_dx"])
    b.add_bs_transmit(cmp, tag="u")
    b.add_bs_transmit(bs1, tag="o")
    iRC = b.add_reference(P["D_RECOMB"], "Recomb")
    ix["iRC"] = iRC
    return ix, iRC


def psri_build_test(P, bs1_out, t_comp, _unused):
    """The test deck.  `t_comp` > 0 adds the lens-glass compensator plate on the right leg.  Returns `(bt, T, bs2,
    bs3, det_leg, fr)`."""
    bt = psri_front_end(P, "psri_test")
    T = {}
    T, _ = psri_common_arm(bt, P, bs1_out, T)
    d = bt.dir.copy()
    out_px = d
    out_dn = np.array([d[1], -d[0], 0.0])                        # the MZ frame: across = the chief, down = -y normal
    fr = {"across": out_px, "down": out_dn}
    # BS2: the plate token (its reflect lives in the reference deck; here a transmit)
    psi2 = Bench.unit(out_dn - bt.dir)
    bs2 = bt.plate(P["D_RC_BS2"], psi2, thickness=P["MZ_T"], n=P["N_GLASS"], name="BS2")
    T["iBS2"] = bt.add_bs_transmit(bs2, tag="t")
    # top leg to M1, fold down the right leg
    T["iM1"] = bt.add_fold(P["MZ_C"], out_dn, name="M1")
    e = bt.elt(T["iM1"])
    e["aptype"] = "Circular"
    e["aprad"] = P["M_APRAD"]
    leg = P["MZ_A"] + 2 * P["F_REF"] + P["MZ_B"]                 # nominal right-leg length (matched to the left leg)
    d_bs3 = leg
    if t_comp > 0:
        # the lens-glass compensator: a normal-incidence plate on the right leg
        cp = bt.plate(P["D_COMP"], -bt.dir, thickness=t_comp, n=P["N_GLASS"], name="CompLens")
        T["iCOMP"] = bt.add_bs_transmit(cp, tag="")
        d_bs3 = leg - P["D_COMP"] - t_comp
    # BS3: the test arm reflects off its front face to +x
    T["iBS3"], bs3 = bt.add_bs_reflect(d_bs3, out_px, thickness=P["MZ_T"], n=P["N_GLASS"], name="BS3")
    T, det_leg = psri_tail(bt, P, T, T["iTO"], None)
    return bt, T, bs2, bs3, det_leg, fr


def psri_build_ref(P, bs1_out, fr, bs2, bs3, bt, T, det_leg, c_m3):
    """The reference deck, its bottom fold M3 at the 'down' coordinate `c_m3`.  Returns `(br, R)`."""
    br = psri_front_end(P, "psri_ref")
    R = {}
    R, _ = psri_common_arm(br, P, bs1_out, R)
    out_dn = fr["down"]
    out_px = fr["across"]
    # BS2 reflect (front face) down the left leg
    R["iBS2"], tok2 = br.add_bs_reflect(P["D_RC_BS2"], out_dn, thickness=P["MZ_T"], n=P["N_GLASS"], name="BS2")
    if not (norm3(tok2["vpt"] - bs2["vpt"]) < 1e-9 and norm3(tok2["psi"] - bs2["psi"]) < 1e-9):
        _fail("psri_bench: BS2 tokens differ between the arms")
    # Lr1 focuses onto the pinhole seat inside the sphere bracket
    a1 = {} if _is_nan(P["LR1_Kc"]) else {"Kc": P["LR1_Kc"]}
    Lr1 = br.add_lens(P["MZ_A"], P["F_REF"], P["D_LENS"], mode="focus", n=P["N_GLASS"], name="Lr1", **a1)
    R["iLR1"] = Lr1["i_pow"]
    dpin = P["F_REF"] - Lr1["thickness"] + P["REF_TRIM"]         # thin-lens focus from the flat back, trimmed
    d_in = 0.85 * dpin
    R["iSPHIN"] = br.add_reference(dpin - d_in, "RefSphereIn", surface="Conic", kr=-d_in, proptype="NF1", zelt=d_in)
    R["iPIN"] = br.add_reference(d_in, "Pinhole", proptype="NF2", zelt=1e22)
    R["iSPHOUT"] = br.add_reference(P["D_REF_OUT"], "RefSphereOut", surface="Conic", kr=-d_in, zelt=d_in)
    # Lr2 recollimates, placed MIRROR-SYMMETRIC to Lr1 about the pinhole
    a2 = {} if _is_nan(P["LR2_Kc"]) else {"Kc": P["LR2_Kc"]}
    Lr2 = br.add_lens(dpin - P["D_REF_OUT"] + Lr1["thickness"], P["F_REF"], P["D_LENS"], mode="collimate",
                      n=P["N_GLASS"], name="Lr2", **a2)
    R["iLR2"] = Lr2["i_pow"]
    # a passive plane normal to the recollimated reference
    R["iCHK"] = br.add_reference(10, "RefCollimated")
    # M3 at the solved 'down' coordinate, fold to 'across' along the bottom leg
    d_m3 = c_m3 - dot3(br.pos, out_dn)
    if not d_m3 > _div(P["MZ_B"], 4):
        _fail(sprintf("psri_bench: M3 would sit inside Lr2 (d %.1f mm); lengthen MZ_C or shorten the reference leg",
                      d_m3))
    R["iM3"] = br.add_fold(d_m3, out_px, name="M3")
    e = br.elt(R["iM3"])
    e["aptype"] = "Circular"
    e["aprad"] = P["M_APRAD"]
    # BS3 transmit (the token the test arm reflected off)
    R["iBS3"] = br.add_bs_transmit(bs3, tag="r")
    # the tail at the test arm's stations
    R, _ = psri_tail(br, P, R, None, det_leg, bt, T)
    return br, R


def psri_tail(b, P, ix, conj_elt, det_leg, bt=None, T=None):
    """L2 -> empty seat -> field lens -> camera at the DM image; the reference deck (given `bt`, `T`) places L2 at the
    test deck's L2 point and copies its distances.  Returns `(ix, det_leg)`."""
    if bt is not None:
        d_l2 = dot3(bt.elt(T["iL2"])["vpt"] - b.pos, b.dir)
        if not d_l2 > 0:
            _fail("psri_bench: L2 plane behind the reference exit")
    else:
        d_l2 = P["D_BS3_L2"]
    L2 = b.add_lens(d_l2, P["F2"], P["D_LENS"], mode="focus", n=P["N_GLASS"], name="L2")
    e = b.elt(L2["i_pow"])
    e["Kr"] = P["L2_Kr"]
    e["Kc"] = P["L2_Kc"]
    ix["iL2"] = L2["i_pow"]
    dmask = P["F2"] - L2["thickness"] + P["MASK_TRIM"]
    ix["iSEAT"] = b.add_reference(dmask, "Seat")
    FL = b.add_lens(P["D_MASK_FL"], P["FL_F"], P["FL_D"], mode="focus", n=P["N_GLASS"], name="FL", Kc=P["FL_Kc"])
    ix["iFL"] = FL["i_pow"]
    if conj_elt is not None:
        s_o = b.elt(L2["i_pow"])["s"] - b.elt(conj_elt)["s"]
        s_i1 = _div(1, _div(1, P["F2"]) - _div(1, s_o))
        d12 = b.elt(FL["i_pow"])["s"] - b.elt(L2["i_pow"])["s"]
        s_o2 = d12 - s_i1
        s_i2 = _div(1, _div(1, P["FL_F"]) - _div(1, s_o2))
        det_leg = s_i2 - FL["thickness"] + P["DET_TRIM"]
    ix["iDET"] = b.add_detector(det_leg, "Detector")
    return ix, det_leg


def psri_chief_opl(b, iend):
    """Optical path of the chief from the source to element IEND: segment lengths between consecutive vertices times
    the index of the medium the segment runs in (`indref` of element k = the index after element k)."""
    opl = 0.0
    p = b.src_pos
    n = 1.0
    for k in range(1, int(iend) + 1):
        q = b.elt(k)["vpt"]
        opl = opl + n * norm3(q - p)
        p = q
        n = b.elt(k)["indref"]
    return opl
