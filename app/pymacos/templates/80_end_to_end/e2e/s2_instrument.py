"""s2_instrument.py  (templates/80_end_to_end/e2e/ -- stage 2 of 6)
=====================================================================
 E2E STAGE 2 -- IMAGING INSTRUMENT: a bench relay widens the
 corrected field, solved JOINTLY with the telescope.
=====================================================================
 Consumes s1_telescope.json (written by s1_telescope.py).  The stage-1
 telescope is perfect at its design field point and hands over a PURE
 field-differential residual across the patch; this stage adds the
 optics that correct it:
   [1] rebuild the s1 chain (solved conics carried via 'conic',
       freeform figures re-applied) and append the relay: for
       P['inst']['type'] == 'offner' a concentric ring-field 1:1 Offner
       relay behind a flat routing fold M4 (M4 flat corrector / M5
       concave / M6 convex stop mirror / M7 concave), for 'zigzag' the
       THREE-mirror bench relay (M4 weak corrector at an intermediate
       conjugate / M5 collimator / M6 camera, zigzagged across the bench
       by fold tilts).  Field correction = freeform at staggered
       intermediate conjugates; NO active control in this part of the
       telescope.  Probed and rejected: a per-field patch corrector at
       a focus (global-Zernike rank collapse) and a 4th weak mirror
       near the relayed pupil (acts common-mode);
   [2] baseline: the +-2' ladder of telescope + bare relay;
   [3] M5/M7 conic+ROC solve at the bias point (zigzag; the Offner
       spheres are the design and are only measured) -- FP aligned first
       (the s1 lesson: mm-scale defocus poisons the solve; the weak
       correctors are HELD -- with ROC+conic free they turn into
       K~-2000 pathologies);
       (Note of the port: the zigzag relay solves M5 and M6, its two
       camera mirrors; M7 exists only in the Offner relay, where nothing
       is solved.)
   [4] field-zone lMon over the +-2' set (M2/M3 zones GROW with the
       wider field) + JOINT freeform field solve (CALIB on the powered
       set, SVD engine on the weak correctors + polish + M1 common
       mode over the full field set);
       Sections [2]-[4e] run inside a 2-pass field-center loop
       ([4g]): pass 1 solves at the starting shift, maps +-3' and finds
       the centroid of the <0.02-waves region; if the chief is off it
       by >0.15', pass 2 re-solves there.
       [4h] then places the detector (M1 hole re-check, focal-plane
       alignment) and closes with a light-damped polish on it, so the
       reported figures are those of the deck;
   [5] clearance;
   [6] standard views + WFE field map at +-3' (0.02 contour, science
       patch, chief + centroid markers) + FP curvature map;
   [7] deliverables (s2_instrument.in/.json) + standalone reload;
   [8] design report + stage-2 addendum -> s2_report.txt.

 Run AFTER s1_telescope.py:
   $ python s2_instrument.py --s1 FILE --out DIR [--no-figures]
 (FILE is the s1_telescope.json a run of s1_telescope.py wrote; DIR is created and must be new or empty; the deck, the
 spec file, the report and the figures are written there, nothing beside this file.)
 `main(out_dir, s1_json, *, figures=True, **overrides)` returns `ws`, the variables the MATLAB script leaves;
 `overrides` replace top-level fields of the parameter dict of e2e_params.py by name.
=====================================================================
"""
import copy
import json
import math
import os
import sys
import warnings

import numpy as np

# this repository's app/pymacos/src (PYMACOS_SRC names another build's), first on the path
_SRC = os.environ.get("PYMACOS_SRC") or os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                                                     os.pardir, os.pardir, os.pardir, "src"))
if not sys.path or sys.path[0] != _SRC:
    sys.path.insert(0, _SRC)
_m = sys.modules.get("pymacos")
if _m is not None and getattr(_m, "__file__", None) is None:     # an empty namespace found by accident: not the package
    for _k in [k for k in sys.modules if k == "pymacos" or k.startswith("pymacos.")]:
        del sys.modules[_k]
_HERE = os.path.dirname(os.path.abspath(__file__))
if _HERE not in sys.path:
    sys.path.append(_HERE)

from e2e_params import e2e_params  # noqa: E402
from pymacos.design import geometry, session  # noqa: E402
from pymacos.design.errors import DesignWarning  # noqa: E402
from pymacos.design.fields import field_grid  # noqa: E402
from pymacos.design.fieldzone import field_zone_lmon  # noqa: E402
from pymacos.design.mlab import linspace, lsq, mmean, msum_dim, mtimes  # noqa: E402
from pymacos.design.mltext import mat2str, mmax, mmin, sprintf  # noqa: E402
from pymacos.design.offner import offner_layout  # noqa: E402
from pymacos.design.reports import design_report, wfe_field_diag  # noqa: E402
from pymacos.design.telescope import Telescope, specio  # noqa: E402
from pymacos.design.telescope.mlinalg import cross3, dot3, norm3, normv  # noqa: E402
from pymacos.design.zernsolve import zern_jacobian_solve  # noqa: E402

# what stage 1's JSON holds beside `spec` (the variables of MATLAB's s1_telescope.mat)
_S1_NAMES = ('P', 'R', 'tsp', 'lay', 'bias', 'r3', 'r4', 'lz', 'fa', 'rpt', 'pm', 'r_hole')


def main(out_dir, s1_json, *, figures=True, **overrides):
    """Run the stage; write its files into `out_dir`; return `ws`, the variables MATLAB's script leaves.  `s1_json`
    is the path of the `s1_telescope.json` of a run of s1_telescope.py.  `overrides` replace top-level fields of the
    parameter dict `P` of `e2e_params()` by name (an unknown name is a TypeError)."""
    P = e2e_params()
    for k_ in overrides:
        if k_ not in P:
            raise TypeError("s2_instrument.main() got an unexpected parameter %r" % k_)
    P.update(overrides)
    s1_json = str(s1_json)
    if not os.path.isfile(s1_json):
        raise FileNotFoundError("stage 1's output %s does not exist: run s1_telescope.py first" % s1_json)

    exdir = str(out_dir)
    os.makedirs(exdir, exist_ok=True)
    D = P['D_m']
    LAM = P['lambda_m']
    s1 = load_s1_(s1_json)
    imodes = P['inst']['modes']
    if np.size(imodes) == 0:
        imodes = P['modes']

    print('====================================================================')
    print(sprintf(" E2E stage 2: imaging instrument | 3-mirror relay | field +-%g' -> +-%g'",
                  P['fov_arcmin'], P['inst']['fov_arcmin']))
    print('====================================================================')

    # -- [1] rebuild telescope + append the relay -------------------------
    e1 = s1['spec']['elt']
    i3 = s1['pm'][-1]                                       # M3 in the s1 chain
    ifp = float(max(k + 1 for k, x in enumerate(e1) if x['kind'] == 'FocalPlane'))     # find(..., 1, 'last')
    b = norm3(np.asarray(e1[int(ifp) - 1]['Vpt'], dtype=float).reshape(-1)
              - np.asarray(e1[int(i3) - 1]['Vpt'], dtype=float).reshape(-1))      # M3 -> telescope focus
    K1 = np.array([e1[int(k) - 1]['Kc'] for k in s1['pm']], dtype=float)
    zf = P['fold_frac'] * D
    r_fold = P['fold_margin'] * (zf - s1['lay']['int_focus_z']) / (2 * P['primary_fnum'] * P['secondary_mag'])
    is_offner = str(P['inst']['type']).lower() == 'offner'
    zig = {}                                                # variables only the zigzag relay with R_m empty makes
    br4e = {}                                               # variables only the [4e] solve branch makes
    dpast = P['inst']['dpast_m']
    if is_offner:
        # Concentric ring-field 1:1 Offner: concave R (twice) + convex R/2 at the stop, chief-path legs/tilts from the
        # closed geometry.  M4 = a FLAT routing fold + corrector station inside the object leg (flat => zero tilt
        # astigmatism at any routing angle).
        olegs, otilts, og = offner_layout(P['inst']['offner_R'], P['inst']['offner_h'], fno=P['system_fnum'])
        olegs = np.asarray(olegs, dtype=float).reshape(-1)
        otilts = np.asarray(otilts, dtype=float).reshape(-1)
        Rrel = np.array([1e6, P['inst']['offner_R'], P['inst']['offner_R'] / 2, P['inst']['offner_R']])
        rlegs = np.array([olegs[0] - dpast, olegs[1], olegs[2]])
        rtilts = np.concatenate([[np.asarray(P['inst']['tilt_deg'], dtype=float).reshape(-1)[0]], otilts])
    else:
        Rrel = np.asarray(P['inst']['R_m'], dtype=float).reshape(-1)
        if Rrel.size == 0:
            # zigzag relay: collimator f5 = its distance from the telescope focus (exact whatever the telescope
            # conjugates); camera f6 = f5 (unit magnification); M4 stays weak.
            f5 = dpast + np.asarray(P['inst']['legs_m'], dtype=float).reshape(-1)[0]
            zig = {'f5': float(f5)}
            Rrel = np.array([20, 2 * f5, 2 * f5], dtype=float)
        rlegs = np.asarray(P['inst']['legs_m'], dtype=float).reshape(-1)
        rtilts = np.asarray(P['inst']['tilt_deg'], dtype=float).reshape(-1)
    t = Telescope(family='TMA', aperture_diameter_m=D, wavelength_m=LAM,
                  model_size=P['model_size'], grid_npts=P['grid_npts'])
    t.add_mirror('M1', radius_m=s1['R'][0], spacing_after_m=s1['tsp'][0], conic=K1[0])
    t.add_mirror('M2', radius_m=s1['R'][1], spacing_after_m=s1['tsp'][1], convex=True, conic=K1[1])
    t.add_mirror('M3', radius_m=s1['R'][2], spacing_after_m=b + dpast, conic=K1[2])
    t.add_mirror('M4', radius_m=Rrel[0], spacing_after_m=rlegs[0], tilt_deg=rtilts[0], conic=0)
    t.add_mirror('M5', radius_m=Rrel[1], spacing_after_m=rlegs[1], tilt_deg=rtilts[1], conic=0)
    if is_offner:
        t.add_mirror('M6', radius_m=Rrel[2], spacing_after_m=rlegs[2], tilt_deg=rtilts[2], convex=True, conic=0)
        t.add_mirror('M7', radius_m=Rrel[3], spacing_after='derive', tilt_deg=rtilts[3], conic=0)
    else:
        t.add_mirror('M6', radius_m=Rrel[2], spacing_after='derive', tilt_deg=rtilts[2], conic=0)
    t.add_focal_plane('FP', ap_r=P['fp_body_r'])
    # Science-field-center shift: re-center the instrument stage's field at the sweet spot of its WFE map.  The shifted
    # bias becomes the artifact's chief ray, so stages 3-6 inherit the re-centered field.  Clearance is re-checked in
    # [5]; the [4f] center scan below guides further tuning.
    bias2 = s1['bias'] + P['inst']['field_dy_arcmin']
    t.set_field_bias(bias2)
    print(sprintf("    field center: s1 bias %g' %+g' shift -> %g'", s1['bias'], P['inst']['field_dy_arcmin'], bias2))
    t.add_fold('FM', after='M2', dist_m=s1['tsp'][0] + zf, to=[1, 0, 0], ap_r=r_fold)
    t.set_hole('M1', s1['r_hole'])
    t.build()
    # re-apply the s1 telescope freeform figures (same modes/lmon contract)
    ff = None
    k = 0.0
    for k in s1['pm']:
        ff = e1[int(k) - 1].get('freeform')
        if isinstance(ff, dict) and len(ff) > 0 and 'modes' in ff:
            t.set_freeform(int(k), ff['modes'], ff['coef'], type=ff['type'], lmon=ff['lmon'])
    t.build('', init=False)
    t.center_focal_plane()
    e = copy.deepcopy(t.spec['elt'])
    pm = powered_(t)
    print(sprintf('\n[1] chain (telescope + bench relay; M3->M4 = %.3f m):', b + dpast))
    for k in range(1, len(e) + 1):
        print(sprintf('    %-4s %-10s Vpt=[%8.3f %8.3f %8.3f]', e[k - 1]['name'], e[k - 1]['kind'], e[k - 1]['Vpt']))
    k = float(len(e))

    # -- field-center passes: solve, map the sweet spot, recenter once ----
    # Point the nominal chief at the CENTROID of the WFE < 0.02-waves region, not a hand-picked shift.  Pass 1 solves at
    # the P['inst']['field_dy_arcmin'] starting guess and measures the region on a +-3' map ([4g]); if the y-centroid is
    # off by > 0.15', pass 2 re-solves with the chief there (sections [2]-[4e] run once per pass; pass-2 solves start
    # from the pass-1 figures -- a refinement, and the [4f] scan validates the final center).
    dx_c = dy_c = 0.0
    for fc_pass in (1, 2):
        if fc_pass > 1:
            bias2 = bias2 + dy_c
            t.set_field_bias(bias2)
            t.build('', init=False)
            t.center_focal_plane()
            print(sprintf("\n==== field-center pass 2: chief re-pointed %+.2f' -> bias %g' ====", dy_c, bias2))

        # -- [2] baseline: the +-2' ladder with the bare relay ----------------
        h2 = P['inst']['fov_arcmin']
        base = np.array([[1.0, 0.0], [0.0, 1.0], [0.0, -1.0], [1.0, 1.0], [1.0, -1.0]])
        F2 = np.vstack([(h2 / 2) * base, h2 * base]) * math.pi / 180 / 60
        w2 = np.concatenate([[1.0], 1.0 + (F2[:, 0] > 0)])
        # DENSE field grid for the SVD stages + final scoring (more field points smooth the OPD between solve samples).
        # CALIB is capped at 12 FOVs; the SVD engine traces its own fields with no cap.
        F2s = field_grid(h2, P['inst']['nfield_svd'], units='arcmin')
        d0 = wfe_field_diag(t, F2, quiet=True)
        print(sprintf("\n[2] baseline over +-%g': worst %.3f raw / %.3f -tilt waves",
                      h2, mmax(d0['rms_raw'])[0], mmax(d0['rms_tilt'])[0]))

        # -- [3] M5/M6 conic+ROC solve at the bias point ----------------------
        # The weak correctors (M4/M6) are HELD OUT: with ROC+conic free a corrector turns into a strongly-powered
        # K~-2000 surface (conic abused as high-order sag) and drags the first order off spec.  Their correction budget
        # is the freeform in [4].
        if is_offner:
            # pm = [M1 M2 M3 M4 M5 M6 M7]; the convex stop mirror M6 is pupil-conjugate (M1-degenerate) and stays OUT
            # of the solves.
            relay = pm[3:7]
            cams = np.zeros(0)
            weak = pm[3]
            strong = pm[[1, 2, 4, 6]]
            polishset = pm[[1, 2, 3, 4, 6]]
        else:
            relay = pm[3:6]
            cams = pm[[4, 5]]
            weak = pm[3]
            strong = pm[[1, 2, 4, 5]]
            polishset = pm[1:6]
        t.align_focal_plane(grid=3, span_arcmin=h2 / 2)
        if cams.size == 0:
            # Offner: the spheres ARE the design -- no ROC/conic solve (a solve here would un-Offner the
            # concentricity).  Measure only.
            t.align_focal_plane(grid=3, span_arcmin=h2 / 2)
            _, _, wp = t.wavefront()
            wfe_pt = wp / LAM                               # exit pupil, tilt out
            r3 = {'wfe_before': wfe_pt * LAM, 'wfe_after': wfe_pt * LAM}
            print(sprintf('\n[3] Offner relay held (concentric spheres by design): bias point %.4f waves', wfe_pt))
        else:
            t.optimize(fields_arcmin=np.zeros(0), elts=cams, dofs=[0, 0, 0, 0, 0, 0, 1, 1], max_iters=P['max_iters'])
            t.align_focal_plane(grid=3, span_arcmin=h2 / 2)
            r3 = t.optimize(fields_arcmin=np.zeros(0), elts=cams, dofs=[0, 0, 0, 0, 0, 0, 1, 1],
                            max_iters=P['max_iters'])
            _, _, wp = t.wavefront()
            wfe_pt = wp / LAM                               # exit pupil, tilt out
            print(sprintf('\n[3] M5/M6 conic+ROC @ bias point (FP aligned, correctors held): %.4f -> %.4f waves',
                          mmax(np.asarray(r3['wfe_before'], dtype=float))[0] / LAM, wfe_pt))
        print(sprintf('    relay R = %s m, K = %s',
                      mat2str(np.array([abs(e_now(t, k_)['Kr']) for k_ in relay]), 4),
                      mat2str(np.array([e_now(t, k_)['Kc'] for k_ in relay]), 4)))

        # -- [4] joint freeform field solve over +-2' -------------------------
        lz = field_zone_lmon(t, pm, F2)
        print(sprintf('\n[4] field-zone lMon (m): %s', mat2str(lz, 3)))
        print(sprintf('    (s1 zones were %s -- M2/M3 grow with the wider field)', mat2str(s1['lz'], 3)))
        # [4a] joint CALIB FIELD solve on the powered set (M1 out: pupil-degenerate with the relayed stop; the weak
        # correctors get the SVD engine next -- CALIB's FD-LM goes singular on their sparser support).
        si = ismember_(strong, pm)
        r4 = t.optimize_freeform(strong, modes=imodes, type=P['ztype'], fields=F2, weights=w2,
                                 lmon=lz[si.astype(int) - 1], max_iters=P['inst']['max_iters_ff'])
        print(sprintf('    [4a] joint field solve (elts %s): worst %.4f -> %.4f waves',
                      mat2str(strong), mmax(np.asarray(r4['wfe_before'], dtype=float))[0] / LAM,
                      mmax(np.asarray(r4['wfe_after'], dtype=float))[0] / LAM))
        # [4b] the weak correctors at their intermediate conjugates (SVD engine: truncated SVD + damping + line search
        # on the true multi-field merit -- rank-safe where CALIB blows up).
        r4w = zern_jacobian_solve(t, weak, modes=imodes, type=P['ztype'], lmon=lz[3], fields=F2s, iters=2)
        print(sprintf('    [4b] M4 corrector (SVD rank %d): worst %.4f -> %.4f -tilt waves',
                      r4w['rank'], mmax(r4w['wfe'][0, :])[0] / LAM, mmax(last_wfe_(r4w))[0] / LAM))
        # [4c] SVD polish of the full instrument+telescope set.
        ci = ismember_(polishset, pm)
        r4c = zern_jacobian_solve(t, polishset, modes=imodes, type=P['ztype'], lmon=lz[ci.astype(int) - 1], fields=F2s, iters=2)
        print(sprintf('    [4c] SVD polish (elts %s): worst %.4f -> %.4f -tilt waves',
                      mat2str(polishset), mmax(r4c['wfe'][0, :])[0] / LAM, mmax(last_wfe_(r4c))[0] / LAM))
        # [4d] M1 common mode over the FULL field set (the single-field CALIB null wandered -- tilt is a gauge at one
        # field -- and traded worst-field 0.72 -> 3.6; the SVD engine projects the gauge out).
        r4b = zern_jacobian_solve(t, pm[0], modes=P['modes'], type=P['ztype'], lmon=lz[0], fields=F2s, iters=2)
        d4 = wfe_field_diag(t, F2s, quiet=True)             # scored on the DENSE grid
        wfe_ff = mmax(d4['rms_raw'])[0]
        wfe_ft = mmax(d4['rms_tilt'])[0]
        print(sprintf("    [4d] M1 common mode (SVD): worst %.4f -> %.4f -tilt; final +-%g'': %.4f raw / %.4f -tilt -> %s",
                      mmax(r4b['wfe'][0, :])[0] / LAM, mmax(last_wfe_(r4b))[0] / LAM, h2, wfe_ff, wfe_ft,
                      ternary(wfe_ft < P['dl_waves'], 'DIFFRACTION-LIMITED', 'residual')))
        cmax = np.array([coef_max_(t, k_) for k_ in pm])
        print(sprintf('    coefficient sanity: max|coef| = %s m', mat2str(cmax, 2)))
        if np.any(cmax > 1e-2):
            warnings.warn(DesignWarning('e2e:s2:coef', 'metre/cm-scale Zernike coefficients -- the '
                                        'canceling-pair pathology; revisit lMon / staging.'))

        # -- [4e] distortion: M4 as the reflective field corrector ------------
        # The raw-vs-tilt gap is relay DISTORTION: per-field chief-ray landing error after the best AFFINE map
        # (magnification / rotation / anamorphism are plate-scale calibration, not distortion).  Detector tilt cannot
        # correct it -- but M4, near the focus, bends each field's chief individually: its per-field-tilt channel
        # (useless for blur, which is why its blur rank collapsed) is exactly the distortion knob.  Linear solve: poke
        # each M4 mode, build the chief-displacement Jacobian (affine part projects out inside the metric), damped
        # LSQ, verify the blur is untouched.
        dx0, _ = distortion_(t, F2s)
        DIST_TOL = 1e-4                                     # m at the detector; below this, correction is not
        if dx0 < DIST_TOL:                                  # worth ANY blur trade
            dx1 = dx0
            d4e = d4
            a_pick = 0.0
            print(sprintf('\n[4e] distortion %.1f um already below the %.0f um bar -- M4 corrector stands down',
                          dx0 * 1e6, DIST_TOL * 1e6))
        else:
            i4 = int(pm[3])
            ff4 = copy.deepcopy(t.spec['elt'][i4 - 1]['freeform'])
            c0 = np.asarray(ff4['coef'], dtype=float).reshape(-1)
            ds = 2e-7
            _, r0 = distortion_(t, F2s)
            J = np.zeros((r0.size, c0.size))
            for j in range(1, c0.size + 1):
                cj = c0.copy()
                cj[j - 1] = cj[j - 1] + ds
                t.set_freeform(i4, ff4['modes'], cj, type=ff4['type'], lmon=ff4['lmon'])
                t.build('', init=False)
                _, rj = distortion_(t, F2s)
                J[:, j - 1] = (rj.reshape(-1, order='F') - r0.reshape(-1, order='F')) / ds
            br4e.update({'i4': float(i4), 'ff4': ff4, 'c0': c0, 'ds': ds, 'r0': r0, 'J': J, 'j': float(c0.size), 'cj': cj,
                         'rj': rj})
            # numpy's routines, not MATLAB's `norm(J)` and `\`: no function of the package reproduces MATLAB's last
            # bit for a 2-norm of a matrix or a 15 x 15 solve, and no recorded run takes this branch.  The products
            # and the square are the package's and MATLAB's.
            lamd = 1e-3 * np.linalg.norm(J, 2)
            r0f = r0.reshape(-1, order='F')
            dc = -np.linalg.solve(mtimes(J.T, J) + lamd * lamd * np.eye(c0.size), mtimes(J.T, r0f))
            # BLUR-GUARDED step: an unguarded full step fixed the mapping 4x but cost 6 waves of blur (large
            # tilt-channel excursions carry within-patch structure).  Scan the step scale and take the best distortion
            # whose blur cost stays within BLUR_TOL of the pre-solve state.
            BLUR_TOL = 0.02                                 # waves, allowed blur cost
            alphas = [1, 0.5, 0.25, 0.1, 0.05, 0.02]
            dx1 = dx0
            d4e = d4
            a_pick = 0.0
            br4e.update({'lamd': lamd, 'dc': dc, 'BLUR_TOL': BLUR_TOL, 'alphas': np.array(alphas, dtype=float)})
            for a in alphas:
                br4e['a'] = float(a)
                t.set_freeform(i4, ff4['modes'], c0 + a * dc, type=ff4['type'], lmon=ff4['lmon'])
                t.build('', init=False)
                da = wfe_field_diag(t, F2s, quiet=True)
                br4e['da'] = da
                if mmax(da['rms_tilt'])[0] <= wfe_ft + BLUR_TOL:
                    dxa, _ = distortion_(t, F2s)
                    br4e['dxa'] = dxa
                    if dxa < dx1:
                        dx1 = dxa
                        d4e = da
                        a_pick = float(a)
                    break                                   # largest guarded step wins
            t.set_freeform(i4, ff4['modes'], c0 + a_pick * dc, type=ff4['type'], lmon=ff4['lmon'])
            t.build('', init=False)
            print(sprintf('\n[4e] M4 distortion solve (blur-guarded, alpha %.2f): rms %.1f -> %.1f um '
                          '(%.3f -> %.3f arcsec); blur worst %.4f -> %.4f -tilt waves',
                          a_pick, dx0 * 1e6, dx1 * 1e6, dx0 / (P['system_fnum'] * D) * 206265,
                          dx1 / (P['system_fnum'] * D) * 206265, wfe_ft, mmax(d4e['rms_tilt'])[0]))
        wfe_ff = mmax(d4e['rms_raw'])[0]
        wfe_ft = mmax(d4e['rms_tilt'])[0]

        # -- [4g] the <0.02-waves region on a +-3' map + centroid --------------
        h3 = P['inst']['map_fov_arcmin']
        Fw = field_grid(h3, P['inst']['map_n'], units='arcmin')
        dw = wfe_field_diag(t, Fw, quiet=True)
        thw = Fw * 180 * 60 / math.pi                       # arcmin, relative to the chief
        mr = np.asarray(dw['rms_raw'], dtype=float).reshape(-1) < P['inst']['field_center_thresh']
        mt = np.asarray(dw['rms_tilt'], dtype=float).reshape(-1) < P['inst']['field_center_thresh']
        dx_c = 0.0
        dy_c = 0.0
        if np.any(mr):
            dx_c = mmean(thw[mr, 0])
            dy_c = mmean(thw[mr, 1])
        nmap = P['inst']['map_n']
        print(sprintf("\n[4g] <%g-waves region on the +-%g' map (%dx%d):",
                      P['inst']['field_center_thresh'], h3, nmap, nmap))
        print(sprintf("     raw:   %3d/%d pts, centroid [%+.2f %+.2f]'", int(np.count_nonzero(mr)), mr.size, dx_c, dy_c))
        print(sprintf("     -tilt: %3d/%d pts, centroid [%+.2f %+.2f]'", int(np.count_nonzero(mt)), mt.size,
                      ternary(np.any(mt), mmean(thw[mt, 0]), 0), ternary(np.any(mt), mmean(thw[mt, 1]), 0)))
        auto = str(P['inst']['field_center']).lower() == 'auto'
        if auto and fc_pass == 1 and np.any(mr) and abs(dy_c) > 0.15:
            print(sprintf("     centroid %+.2f' off the chief -> pass 2 re-solves there", dy_c))
        else:
            if auto:
                print(sprintf("     chief within %.2f' of the sweet-spot centroid -- adopted", abs(dy_c)))
            break
    fc_pass = float(fc_pass)

    # -- [4h] the detector placed, then a closing polish on it ------------
    # Every solve above scored the wavefront on the detector as it stood, and balanced focus over the field.  The
    # alignment here refocuses on the field center.  Were it the LAST step ([5]), the report's figures would be those of
    # the state before it, and the deck's corners would pay for the refocus.  So the detector is placed here and the
    # figures re-balance ON it: the field corrector M4 alone, then every figured mirror, at LIGHT damping.  At the
    # solver's default damping M4 -- the one mirror that can flatten the field -- hardly moves.  The detector is NOT
    # aligned again afterwards.  (M1 hole: same SM-shadow floor as s1 [5].)
    r_hole = mmax([m1_hole_radius_(t, P['hole_margin']), P['hole_min_r_m']])[0]
    if math.isfinite(r_hole):
        t.set_hole('M1', r_hole)
    fa = t.align_focal_plane(grid=5, span_arcmin=min(0.5, h2 / 2))
    d5a = wfe_field_diag(t, F2s, quiet=True)
    r5w = zern_jacobian_solve(t, weak, modes=imodes, type=P['ztype'], fields=F2s, iters=2, lambda_rel=1e-4)
    cset = polishset                                        # M1 joins when it carries the same modes
    if np.array_equal(np.sort(np.asarray(imodes, dtype=float)), np.sort(np.asarray(P['modes'], dtype=float))):
        cset = np.concatenate([[pm[0]], polishset])
    r5c = zern_jacobian_solve(t, cset, modes=imodes, type=P['ztype'], fields=F2s, iters=4, lambda_rel=3e-4)
    d4e = wfe_field_diag(t, F2s, quiet=True)                # the state the deck carries
    wfe_ff = mmax(d4e['rms_raw'])[0]
    wfe_ft = mmax(d4e['rms_tilt'])[0]
    cmax = np.array([coef_max_(t, k_) for k_ in pm])        # ... and its coefficients
    dx2, _ = distortion_(t, F2s)                            # ... and its distortion
    print(sprintf('\n[4h] detector placed, closing polish on it (M4, then elts %s): '
                  'worst %.4f -> %.4f -tilt waves (%.4f raw) -> %s',
                  mat2str(cset), mmax(d5a['rms_tilt'])[0], wfe_ft, wfe_ff,
                  ternary(wfe_ft < P['dl_waves'], 'DIFFRACTION-LIMITED', 'residual')))

    # -- [4f] field-center scan (is the patch centered on the sweet spot?) -
    # Score the SOLVED system on the same +-2' patch recentered at a ladder of +y shifts -- the independent check that
    # the [4g] centroid pointing left us at the worst-field local optimum (if a nonzero shift wins by a margin, the two
    # criteria disagree; the table shows it).
    scan_dy = np.array([0.7, 0.35, 0.0, -0.35, -0.7])
    scan_w = np.zeros((scan_dy.size, 2))
    dq = None
    for q in range(1, scan_dy.size + 1):
        dq = wfe_field_diag(t, F2s + np.array([0.0, scan_dy[q - 1]]) * math.pi / 180 / 60, quiet=True)
        scan_w[q - 1, :] = [mmax(dq['rms_raw'])[0], mmax(dq['rms_tilt'])[0]]
    print(sprintf("\n[4f] field-center scan (relative to the adopted center %g'):", bias2))
    print("     dy'     worst raw   worst -tilt [waves]")
    for q in range(1, scan_dy.size + 1):
        print(sprintf('    %+5.2f     %8.4f    %8.4f%s', scan_dy[q - 1], scan_w[q - 1, :],
                      ternary(bool(np.all(scan_w[q - 1, 1] <= scan_w[:, 1])), '   <-- best', '')))
    q = float(scan_dy.size)

    # -- [5] clearance (the M1 hole and the detector were set in [4h]) ------
    t.build('', init=False)                                 # the design at its own field, as loaded
    rep = t.check_clipping(noload=True, quiet=True)
    bad = [r['name'] for r in rep if not r['ok']]
    print(sprintf('\n[5] M1 hole r = %.3f m; true FP: tilt %.3f deg, sag %+.1f..%+.1f um',
                  r_hole, fa['tilt_deg'], mmin(np.asarray(fa['sag_m'], dtype=float))[0] * 1e6,
                  mmax(np.asarray(fa['sag_m'], dtype=float))[0] * 1e6))
    print(sprintf('    clearance: %d/%d bodies clear%s', sum(1 for r in rep if r['ok']), len(rep),
                  ternary(len(bad) == 0, '', ' (' + ','.join(bad) + ')')))

    # -- [6] views --------------------------------------------------------
    if figures:
        try:
            from pymacos.view import view_std
            view_std(args={'show': 'beam'}, visible=False,
                     title=sprintf("e2e s2: +3-mirror imaging relay, field +-%g'", h2),
                     save=os.path.join(exdir, 's2_views.png'))
            print('\n[6] standard views: s2_views.png')
        except Exception as ME:
            print(sprintf('\n[6] view_std skipped (%s)', str(ME)))
    # +-3' map OF THE SAVED DESIGN, mapped again here, because the [4g] map is the one the field center was chosen on,
    # taken before [4h] placed the detector and polished.  Overlays = the 0.02-waves contour, the +-2' science patch, the
    # chief (+) and the centroid of this map's good region (o), when it has one.  MATLAB makes the four variables of the
    # map (`dwf`, `mrf`, `scan`, `aax`) inside its second try, with the figures.  They are no figure, so they are made with
    # and without figures (`ws` is the same); an error in them prints MATLAB's line, leaves the names out of `ws` and
    # the stage goes on.
    fm = {}
    try:
        fm['dwf'] = wfe_field_diag(t, Fw, quiet=True)
        fm['mrf'] = np.asarray(fm['dwf']['rms_raw'], dtype=float).reshape(-1) < P['inst']['field_center_thresh']
        fm['scan'] = {'fields': thw, 'wfe': np.asarray(fm['dwf']['rms_raw'], dtype=float).reshape(-1)}
        fm['nm'] = nmap
        fm['aax'] = linspace(-h3, h3, int(nmap))
        if figures:
            f1 = t.view_field_map(fm['scan'], kind='contour')
            ax = f1.axes[0]
            from matplotlib.patches import Rectangle
            ax.contour(fm['aax'], fm['aax'],
                       np.asarray(fm['dwf']['rms_raw'], dtype=float).reshape(-1).reshape(int(nmap), int(nmap), order='F'),
                       levels=[P['inst']['field_center_thresh']], colors='k', linestyles='--', linewidths=1.2)
            ax.add_patch(Rectangle((-h2, -h2), 2 * h2, 2 * h2, fill=False, edgecolor='w', linestyle=':', linewidth=1.1))
            ax.plot(0, 0, 'w+', markersize=10, markeredgewidth=1.5)
            if np.any(fm['mrf']):
                ax.plot(mmean(thw[fm['mrf'], 0]), mmean(thw[fm['mrf'], 1]), 'wo', markersize=8, markerfacecolor='none',
                        markeredgewidth=1.5)
            f1.savefig(os.path.join(exdir, 's2_wfe_field.png'))
            import matplotlib
            matplotlib.use('Agg')
            import matplotlib.pyplot as plt
            fg = plt.figure(figsize=(7.0, 5.5))
            ax2 = fg.add_subplot(1, 1, 1)
            cs = ax2.contourf(np.asarray(fa['map']['thx_arcmin'], dtype=float),
                              np.asarray(fa['map']['thy_arcmin'], dtype=float),
                              np.asarray(fa['map']['sag_m'], dtype=float) * 1e6, 15)
            ax2.set_aspect('equal')
            cb = fg.colorbar(cs, ax=ax2)
            cb.set_label(r'focus sag from fitted FP  [$\mu$m]')
            ax2.set_xlabel(r'$\theta_x$  [arcmin]')
            ax2.set_ylabel(r'$\theta_y$  [arcmin]')
            ax2.set_title(sprintf('field curvature (FP tilt %.3f$^\\circ$)', fa['tilt_deg']))
            fg.savefig(os.path.join(exdir, 's2_fpmap.png'))
            plt.close(fg)
            print('    field maps: s2_wfe_field.png + s2_fpmap.png')
    except Exception as ME:
        print(sprintf('    field maps skipped (%s)', str(ME)))

    # -- [7] deliverables + standalone verification -----------------------
    t.add_pupil(len(t.spec['elt']))
    rxfile = os.path.join(exdir, 's2_instrument.in')
    matfile = os.path.join(exdir, 's2_instrument.json')
    t.save(rxfile)
    t.save_spec(matfile)
    print(sprintf('\n[7] saved: %s\n           + %s', rxfile, matfile))
    session.restart(int(P['model_size']))                   # macos.init(P.model_size)
    m = session.engine()
    with session.quiet():
        nv = m.load(rxfile)                                 # macos.load_rx
        rms_, nrays_, _npts = m.trace_rays(nv)              # macos.trace
        sv = {'nRays': int(nrays_), 'rmsWFE': float(rms_)}
        pos, dr, opl, ok_trace, ok_pass = m.getRayInfo(sv['nRays'])      # macos.get_ray_info
    rv = {'pos': np.asarray(pos, dtype=float), 'dir': np.asarray(dr, dtype=float),
          'opl': np.asarray(opl, dtype=float).reshape(-1),
          'ok_trace': np.asarray(ok_trace, dtype=bool).reshape(-1),
          'ok_pass': np.asarray(ok_pass, dtype=bool).reshape(-1)}
    npass = int(np.count_nonzero(rv['ok_pass'] & rv['ok_trace']))
    print(sprintf('    standalone reload: %d elts, %d/%d rays pass -> %s', nv, npass, sv['nRays'],
                  ternary(npass > 0.9 * sv['nRays'], 'VERIFIED', '** BROKEN **')))
    t.build('', init=False)

    # -- [8] the design report (+ stage-2 addendum) -----------------------
    print('\n[8] design report:')
    rpt = design_report(t, rings_arcmin=np.array([0.5, 1.0, 1.5, h2]), align=fa)
    relay_R = mat2str(np.array([abs(e_now(t, k_)['Kr']) for k_ in relay]), 4)
    relay_K = mat2str(np.array([e_now(t, k_)['Kc'] for k_ in relay]), 4)
    add = [
        ' -- stage-2 addendum: the imaging instrument --',
        sprintf('   relay: M4 corrector %.2f m past the telescope focus / M5 collimator / M6 corrector / M7 camera',
                dpast),
        sprintf('   relay R = %s m, K = %s (M5/M7 solved at the bias point)', relay_R, relay_K),
        sprintf('   joint solve: CALIB M2/M3/M5/M6 (11 pts) + SVD M4 + polish M2..M6 + M1 common mode (%dx%d grid)',
                P['inst']['nfield_svd'], P['inst']['nfield_svd']),
        sprintf('   then the detector placed and a closing polish on it: %.4f -> %.4f -tilt waves',
                mmax(d5a['rms_tilt'])[0], wfe_ft),
        sprintf('   field-zone lMon (m): %s  (s1: %s)', mat2str(lz, 3), mat2str(s1['lz'], 3)),
        sprintf("   baseline +-%g': %.3f -tilt -> after joint solve %.4f raw / %.4f -tilt waves (%s)",
                h2, mmax(d0['rms_tilt'])[0], wfe_ff, wfe_ft, ternary(wfe_ft < P['dl_waves'], 'DL', 'residual')),
        sprintf('   bias point %.4f -tilt waves | max|coef| %s m', bias_pt_wfe_(d4e, F2s), mat2str(cmax, 2)),
        sprintf("   field center (%s): s1 bias %g' start %+g' -> adopted %g' "
                "(chief at the <%g-waves-region centroid; residual [%+.2f %+.2f]'); "
                "center scan [dy' raw -tilt]:",
                str(P['inst']['field_center']), s1['bias'], P['inst']['field_dy_arcmin'], bias2,
                P['inst']['field_center_thresh'], dx_c, dy_c),
        sprintf('     %s', ''.join(sprintf('%+.2f/%.3f/%.3f  ', scan_dy[j], scan_w[j, 0], scan_w[j, 1])
                                   for j in range(scan_dy.size)).strip()),
        sprintf('   distortion at the detector, um rms: %.1f after the joint solve -> %.1f after the M4 '
                'field-corrector solve -> %.1f after the closing polish', dx0 * 1e6, dx1 * 1e6, dx2 * 1e6),
        '=======================================================']
    addtxt = ''.join(x + '\n' for x in add)                 # sprintf('%s\n', add{:})
    print(addtxt, end='')
    with open(os.path.join(exdir, 's2_report.txt'), 'w', newline='') as fid:
        fid.write(rpt['text'] + addtxt)
    print('    report: s2_report.txt')

    # save(matfile, 'P', 'r3', ... '-append'): the spec file of save_spec, and the same variables beside `spec`
    with open(matfile, 'r', encoding='utf-8') as fh:
        doc = json.load(fh)
    saved = {'P': P, 'r3': r3, 'r4': r4, 'r4b': r4b, 'lz': lz, 'fa': fa, 'rpt': rpt, 'pm': pm, 'relay': relay,
             'r4w': r4w, 'r4c': r4c, 'r_hole': r_hole, 'd0': d0, 'd4': d4, 'd4e': d4e, 'dx0': dx0, 'dx1': dx1,
             'dx2': dx2, 'r5w': r5w, 'r5c': r5c, 'd5a': d5a}
    for k_, v_ in saved.items():
        doc[k_] = json_plain_(v_)
    with open(matfile, 'w', encoding='utf-8') as fh:
        json.dump(doc, fh, indent=1, allow_nan=False)
        fh.write('\n')
    print('\nStage 2 complete.  Next: s3_segmentation.py.')

    ws = {'exdir': exdir, 'P': P, 'D': D, 'LAM': LAM, 's1': s1, 'imodes': imodes, 'e1': e1, 'i3': float(i3),
          'ifp': ifp, 'b': b, 'K1': K1, 'zf': zf, 'r_fold': r_fold, 'is_offner': is_offner, 'Rrel': Rrel,
          'rlegs': rlegs, 'rtilts': rtilts, 't': t, 'ff': ff, 'k': k, 'e': e, 'pm': pm, 'fc_pass': fc_pass,
          'h2': h2, 'F2': F2, 'w2': w2, 'F2s': F2s, 'd0': d0, 'relay': relay, 'cams': cams, 'weak': float(weak),
          'strong': strong, 'polishset': polishset, 'wp': wp, 'wfe_pt': wfe_pt, 'r3': r3, 'lz': lz, 'si': si,
          'r4': r4, 'r4w': r4w, 'ci': ci, 'r4c': r4c, 'r4b': r4b, 'd4': d4, 'cmax': cmax, 'dx0': dx0,
          'DIST_TOL': DIST_TOL, 'dx1': dx1, 'd4e': d4e, 'a_pick': a_pick, 'h3': h3, 'Fw': Fw, 'dw': dw, 'thw': thw,
          'mr': mr, 'mt': mt, 'dx_c': dx_c, 'dy_c': dy_c, 'r_hole': r_hole, 'fa': fa, 'd5a': d5a, 'r5w': r5w,
          'cset': cset, 'r5c': r5c, 'dx2': dx2, 'wfe_ff': wfe_ff, 'wfe_ft': wfe_ft, 'scan_dy': scan_dy,
          'scan_w': scan_w, 'dq': dq, 'q': q, 'rep': rep, 'bad': bad, 'rxfile': rxfile, 'matfile': matfile,
          'nv': float(nv), 'sv': sv, 'rv': rv, 'np': float(npass), 'rpt': rpt, 'add': add, 'addtxt': addtxt,
          'bias2': bias2}
    if is_offner:
        ws.update({'olegs': olegs, 'otilts': otilts, 'og': og})
    ws.update(zig)                                          # f5: the zigzag relay with R_m empty
    ws.update(br4e)                                         # the [4e] solve branch's variables, where it ran
    ws.update(fm)                                           # dwf, mrf, scan, nm, aax: those that were made
    return ws


# ---- helpers --------------------------------------------------------
def load_s1_(path):
    """MATLAB's `load('s1_telescope.mat')`: the struct of stage 1's saved variables, read from its JSON file: `spec` (the
    telescope's spec as the class reads it) and the variables beside it (`_S1_NAMES`), as MATLAB reads them."""
    spec = specio.read_spec(path)
    with open(path, 'r', encoding='utf-8') as fh:
        doc = json.load(fh)
    s1 = {'spec': spec}
    for n in _S1_NAMES:
        if n not in doc:
            raise ValueError("%s holds no variable %s: it is not the output of s1_telescope.py" % (path, n))
        s1[n] = geometry._from_json(doc[n])
    return s1


def json_plain_(v):
    """A Python or numpy value as JSON-ready, as `pymacos.design.geometry.write_geometry` writes one: a dict an object,
    a list or array a list, a bool `true`/`false`, a NaN or an infinity the strings "NaN", "Infinity", "-Infinity"."""
    if isinstance(v, dict):
        return {str(k): json_plain_(x) for k, x in v.items()}
    if isinstance(v, (list, tuple)):
        return [json_plain_(x) for x in v]
    if isinstance(v, np.ndarray):
        return json_plain_(v.tolist())
    if isinstance(v, (bool, np.bool_)):
        return bool(v)
    if isinstance(v, (int, np.integer)):
        return int(v)
    if isinstance(v, (float, np.floating)):
        v = float(v)
        if math.isnan(v):
            return 'NaN'
        if math.isinf(v):
            return 'Infinity' if v > 0 else '-Infinity'
        return v
    return v


def ismember_(a, s):
    """The second output of MATLAB's `ismember(a, s)`: for each element of `a`, the 1-based position of its first match
    in `s` (0 where there is none), as an array of doubles (MATLAB's)."""
    s = np.asarray(s, dtype=float).reshape(-1)
    out = np.zeros(np.size(a))
    for i, x in enumerate(np.asarray(a, dtype=float).reshape(-1)):
        hit = np.flatnonzero(s == x)
        out[i] = float(hit[0] + 1) if hit.size else 0.0
    return out


def e_now(t, k):
    """MATLAB's local function: element k (1-based) of the telescope's spec."""
    return t.spec['elt'][int(k) - 1]


def coef_max_(t, k):
    """COEF_MAX_  Max |freeform coef| of elt k; 0 when it carries no figure (e.g. the Offner convex, held out of every
    solve)."""
    ff = t.spec['elt'][int(k) - 1].get('freeform')
    if isinstance(ff, dict) and len(ff) > 0 and 'coef' in ff and np.size(ff['coef']) > 0:
        return mmax(np.abs(np.asarray(ff['coef'], dtype=float)))[0]
    return 0.0


def distortion_(t, F):
    """DISTORTION_  Chief-ray mapping error over field set F: landing points in the detector plane minus their best AFFINE
    map of field angle (residual = true distortion).  Returns the rms (m) and the 2xN residual matrix."""
    e = t.spec['elt']
    ifp = max(k + 1 for k, x in enumerate(e) if x['kind'] == 'FocalPlane')          # find(..., 1, 'last')
    ps = np.asarray(e[ifp - 1]['psi'], dtype=float).reshape(-1)
    vpt = np.asarray(e[ifp - 1]['Vpt'], dtype=float).reshape(-1)
    _, i0 = mmin(np.abs(ps))
    u = np.zeros(3)
    u[i0 - 1] = 1.0
    u1 = u - ps * dot3(ps, u)
    u1 = u1 / norm3(u1)
    u2 = cross3(ps, u1)
    n = F.shape[0]
    Pp = np.zeros((2, n))
    m = session.engine()
    for i in range(n):
        t.trace_at_field(F[i, :])
        with session.quiet():
            _rms, nrays, _npts = m.trace_rays(int(ifp))     # macos.trace(ifp)
            pos, _dr, _opl, _okt, _okp = m.getRayInfo(int(nrays))
        q = np.asarray(pos, dtype=float)[:, 0] - vpt        # ray 1 = the chief
        Pp[:, i] = [dot3(u1, q), dot3(u2, q)]
    t.trace_at_field(None)
    A = np.column_stack([F, np.ones(n)])
    C = lsq(A, Pp.T).T                                      # (A \ Pp.').'
    res = Pp - mtimes(C, A.T)
    rms_m = math.sqrt(mmean(msum_dim(res ** 2, 1)))
    return rms_m, res


def last_wfe_(r):
    """LAST_WFE_  Last APPLIED wfe row of a zern_jacobian_solve result (a pass that found no improving step leaves later
    rows zero)."""
    w = np.asarray(r['wfe'], dtype=float)
    i = np.flatnonzero(np.any((w != 0) & ~np.isnan(w), axis=1))[-1]       # MATLAB's any(w, 2): a NaN counts as false
    return w[i, :]


def bias_pt_wfe_(d, F):
    """BIAS_PT_WFE_  Tilt-removed WFE (waves) at the field point nearest the bias center in a wfe_field_diag result over
    field set F."""
    _, i0 = mmin(np.array([normv(F[j, :]) for j in range(F.shape[0])]))
    return np.asarray(d['rms_tilt'], dtype=float).reshape(-1)[i0 - 1]


def powered_(t):
    """POWERED_  Element indices (MATLAB's, 1-based, as floats) of the powered Reflectors (skips the flat FM)."""
    return np.array([k + 1.0 for k, x in enumerate(t.spec['elt'])
                     if x['kind'] == 'Reflector' and abs(x['Kr']) < 1e21])


def m1_hole_radius_(t, margin):
    """M1_HOLE_RADIUS_  Largest crossing radius of any post-M2 beam leg through the M1 plane (see s1_telescope.py).  NaN
    when nothing crosses."""
    m = session.engine()
    with session.quiet():
        m.ray_hist('on')
        _rms, nrays, _npts = m.trace_rays(int(m.num_elt()))    # macos.trace()
        hh = m.ray_pos_hist(int(nrays))
        m.ray_hist('off')
    HP = np.asarray(hh['P'], dtype=float)
    HK = np.asarray(hh['ok'], dtype=bool)
    p0 = np.asarray(t.spec['elt'][0]['Vpt'], dtype=float).reshape(-1)
    ps = np.asarray(t.spec['elt'][0]['psi'], dtype=float).reshape(-1)
    r = float('nan')
    hit = []
    nslot = HP.shape[2]
    for leg in range(3, nslot):                             # MATLAB: leg = 3:size(hh.P,3)-1 (slot 3 = M2)
        A = HP[:, :, leg - 1]                               # MATLAB's slot k is Python's k-1
        B = HP[:, :, leg]
        ok = HK[:, leg - 1] & HK[:, leg]
        for i in np.flatnonzero(ok):
            d = B[:, i] - A[:, i]
            dn = dot3(ps, d)
            if abs(dn) < 1e-12:
                continue
            sfr = dot3(ps, p0 - A[:, i]) / dn
            if sfr > 0 and sfr < 1:
                q = A[:, i] + sfr * d
                hit.append(norm3(q - p0 - ps * dot3(ps, q - p0)))
    if len(hit) > 0:
        r = margin * mmax(hit)[0]
    return r


def ternary(c, a, b):
    """MATLAB's local function: a if c else b."""
    return a if c else b


if __name__ == '__main__':
    import argparse
    ap = argparse.ArgumentParser(description='End-to-end example, stage 2: the imaging instrument.')
    ap.add_argument('--s1', required=True, help="stage 1's s1_telescope.json (written by s1_telescope.py)")
    ap.add_argument('--out', required=True, help='folder for the deck, the spec file, the report and the figures '
                                                 '(new or empty)')
    ap.add_argument('--no-figures', action='store_true', help='do not draw the figures')
    a = ap.parse_args()
    if not os.path.isfile(a.s1):
        sys.stderr.write(sprintf('s2_instrument: --s1 %s is not a file (run s1_telescope.py first)\n', a.s1))
        sys.exit(2)
    if os.path.exists(a.out) and (not os.path.isdir(a.out) or os.listdir(a.out)):
        sys.stderr.write(sprintf('s2_instrument: --out %s exists and is not an empty folder\n', a.out))
        sys.exit(2)
    os.makedirs(a.out, exist_ok=True)
    main(a.out, a.s1, figures=not a.no_figures)
