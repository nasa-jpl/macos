"""s1_telescope.py  (templates/80_end_to_end/e2e/ -- stage 1 of 6)
=====================================================================
 E2E STAGE 1 -- TELESCOPE DESIGN (TMA + freeform, on-axis taken
 slightly off-axis, back end FOLDED behind the primary) with views
 and a thorough design report.
=====================================================================
 From the BASIC telescope parameters in e2e_params.py (aperture, both
 f/#s, feed magnification, packaging fractions) this runner:
   [1] derives the first-order Korsch layout (pymacos.design.tma_layout
       -- closed-form Cassegrain feed + M3 relay, f/#s are FREE
       inputs, the radii come out);
   [2] adds the 90-deg FOLD after M2 (2026-07-17): the feed is
       folded into +x at a station just behind M1, so M3, the image,
       and the focal plane all sit on a flat bench BEHIND the
       primary.  Then SWEEPS the off-axis field bias: the image walk
       (bias x EFL) is what separates the M3->FP return from the
       fold body and the detector from the beams, so the LEAST bias
       whose folded design fully clears (only M2's accepted central
       obscuration remains) wins -- aberration grows ~bias^2;
   [3] solves the conics at the recommended bias (CALIB multi-field);
   [4] refines with FREEFORM Zernike departures on the three powered
       mirrors (the "+FF"), with per-mirror field-zone normalization
       radii (field_zone_lmon -- the sphere+Zernike solve doctrine)
       and a coefficient-sanity verification;
   [5] re-sizes the M1 central hole from the measured beam and fits
       the TRUE focal plane from a grid of field foci;
   [6] draws the standard views (pymacos.view.view_std) + WFE field map +
       field-curvature map;
   [7] saves the deliverables (s1_telescope.in/.json) and verifies the
       saved prescription standalone;
   [8] emits the design report (design_report + a stage-1 addendum:
       requested-vs-achieved first order, bias sweep, fold/bench
       geometry, solve provenance) to s1_report.txt.
 Stage 2 (s2_instrument.py) consumes s1_telescope.json and adds the
 imaging relay that widens the corrected field.

 Run:  $ python s1_telescope.py --out DIR [--no-figures]
 (DIR is created and must be new or empty; the deck, the spec file, the
 report and the figures are written there, nothing beside this file.)
 `main(out_dir, *, figures=True, **overrides)` returns `ws`, the variables the MATLAB script leaves; `overrides`
 replace top-level fields of the parameter dict of e2e_params.py by name.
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
from pymacos.design import session  # noqa: E402
from pymacos.design.errors import DesignWarning  # noqa: E402
from pymacos.design.fields import field_grid  # noqa: E402
from pymacos.design.fieldzone import field_zone_lmon  # noqa: E402
from pymacos.design.mltext import mat2str, mmax, mmin, sprintf  # noqa: E402
from pymacos.design.reports import design_report, wfe_field_diag  # noqa: E402
from pymacos.design.seeds import tma_layout  # noqa: E402
from pymacos.design.telescope import Telescope  # noqa: E402
from pymacos.design.telescope.mlinalg import dot3, norm3  # noqa: E402


def main(out_dir, *, figures=True, **overrides):
    """Run the stage; write its files into `out_dir`; return `ws`, the variables MATLAB's script leaves.
    `overrides` replace top-level fields of the parameter dict `P` of `e2e_params()` by name (an unknown name is a
    TypeError)."""
    P = e2e_params()
    for k_ in overrides:
        if k_ not in P:
            raise TypeError("s1_telescope.main() got an unexpected parameter %r" % k_)
    P.update(overrides)

    exdir = str(out_dir)
    os.makedirs(exdir, exist_ok=True)
    D = P['D_m']
    LAM = P['lambda_m']
    max_iters = P['max_iters']

    print('====================================================================')
    print(sprintf(' E2E stage 1: telescope | D=%.2f m | primary f/%.3g | system f/%.3g | %g nm',
                  D, P['primary_fnum'], P['system_fnum'], LAM * 1e9))
    print('====================================================================')

    # -- [1] first-order layout from the basics (f/#s are free inputs) ----
    R, tsp, lay = tma_layout(D, P['primary_fnum'], P['system_fnum'],
                             secondary_mag=P['secondary_mag'],
                             int_focus_m=P['int_focus_frac'] * D,
                             m3_behind_m=P['m3_behind_frac'] * D)
    fno_int = P['primary_fnum'] * P['secondary_mag']
    print(sprintf('\n[1] layout: R=[%.4f %.4f %.4f] m  t=[%.4f %.4f] m  EFL=%.2f m (f/%.2f)',
                  R[0], R[1], R[2], tsp[0], tsp[1], lay['EFL'], lay['fnum']))
    print(sprintf('    intermediate focus z=%+.3f m (f/%.1f cone -- field stop / met injection); M3 z=%+.3f m',
                  lay['int_focus_z'], fno_int, lay['m3_z']))
    print(sprintf('    fold FM at z=%+.3f m folds the feed into +x: back end behind M1', P['fold_frac'] * D))

    # -- [2] bias sweep: least bias whose FOLDED design fully clears ------
    # Clearance judge per candidate: measure the M1 through-hole from the
    # ray history, declare it, then require every body EXCEPT M2 (the
    # accepted central obscuration) clear of every beam.
    print('\n[2] bias sweep (on-axis design taken slightly off-axis):')
    print('      bias(arcmin)   RMS WFE(waves)   clears (fold+FP)?')
    bias_sweep = np.asarray(P['bias_sweep_arcmin'], dtype=float).reshape(-1)
    nb = bias_sweep.size
    wfe = np.full(nb, np.nan)
    clr = np.zeros(nb, dtype=bool)
    pick = 0
    for i in range(nb):
        bias = bias_sweep[i]
        ti = build_tma_(R, tsp, lay, P, bias)
        pm = powered_(ti)
        ti.optimize(fields_arcmin=np.zeros(0),              # bias point only
                    dofs=[0, 0, 0, 0, 0, 0, 0, 1], max_iters=max_iters)
        _, _, wi = ti.wavefront()
        wfe[i] = wi / LAM                                   # exit pupil, tilt out
        rh = m1_hole_radius_(ti, P['hole_margin'])
        if math.isfinite(rh):
            ti.set_hole('M1', rh)
        rep = ti.check_clipping(noload=True, quiet=True)
        bad = [r['name'] for r in rep if not r['ok']]
        clr[i] = all(b == 'M2' for b in bad)                # only M2 may obstruct
        print(sprintf('      %8.1f       %10.4f       %s', bias, wfe[i],
                      ternary(clr[i], 'YES', 'no  (' + ','.join(bad) + ')')))
    i = float(nb)                                           # MATLAB's loop variable keeps its last value
    # Among the CLEARING biases, pick the one whose solved WFE is BEST --
    # not simply the least bias: with the M3 extraction tilt the tilt/bias
    # interplay is non-monotonic (the tilt astigmatism dominates at small
    # bias and a too-small bias lands the conic solve in a bad basin).
    ic = (np.flatnonzero(clr) + 1).astype(float)            # MATLAB's find(clr): 1-based
    if ic.size != 0:
        _, jj = mmin(wfe[ic.astype(int) - 1])
        pick = float(ic[jj - 1])
    else:
        _, pick = mmin(wfe + 1e3 * (~clr))
        pick = float(pick)
        print('    (no bias fully cleared -- taking the best candidate; inspect!)')
    bias = bias_sweep[int(pick) - 1]
    print(sprintf("    RECOMMENDED bias = %g' (best solved WFE among clearing biases)", bias))

    # -- [3] conic solve AT THE BIAS POINT (annular-field anastigmat) -----
    # Three conics null spherical + coma + astig at ONE field radius (the
    # bias); the spread across the science field is stage [4]'s freeform
    # job.  Radii stay FIXED so the requested f/# holds.
    t = build_tma_(R, tsp, lay, P, bias)
    pm = powered_(t)                                        # powered mirrors (FM is flat)
    # BIAS CONTINUATION: the conic solve at a small bias (where the M3
    # extraction-tilt astigmatism dominates) repeatably lands in a BAD LM
    # basin (K3 -> -3..-4).  Seed it by solving first at the sweep's
    # best-conditioned bias, then walking the bias to the picked value and
    # re-solving from those conics.
    _, ib = mmin(wfe)
    ib = float(ib)
    bias_seed = bias_sweep[int(ib) - 1]
    if bias_seed != bias:
        t.set_field_bias(bias_seed)
        t.build('', init=False)
        t.optimize(fields_arcmin=np.zeros(0),
                   dofs=[0, 0, 0, 0, 0, 0, 0, 1], max_iters=max_iters)
        t.set_field_bias(bias)
        t.build('', init=False)
        print(sprintf("    (conics seeded by continuation from bias %g')", bias_seed))
    r3 = t.optimize(fields_arcmin=np.zeros(0),
                    dofs=[0, 0, 0, 0, 0, 0, 0, 1], max_iters=max_iters)
    # the FP still sits at the ON-AXIS paraxial focus; the biased field
    # focuses mm away (pure defocus in the merit).  Put the detector at the
    # TRUE biased focus and re-null the conics there.
    t.align_focal_plane(grid=3, span_arcmin=P['fov_arcmin'] / 2)
    r3 = t.optimize(fields_arcmin=np.zeros(0),
                    dofs=[0, 0, 0, 0, 0, 0, 0, 1], max_iters=max_iters)
    _, _, wc = t.wavefront()
    wfe_con = wc / LAM                                      # exit pupil, tilt out
    K = np.array([t.spec['elt'][int(k) - 1]['Kc'] for k in pm], dtype=float)
    print(sprintf("\n[3] conics @ bias %g' (bias point, FP aligned): %.0f -> %.4f waves (K=[%.4f %.4f %.4f])",
                  bias, mmax(np.asarray(r3['wfe_before'], dtype=float))[0] / LAM, wfe_con, K))

    # -- [4] freeform refinement (the "+FF"), doctrine-compliant ----------
    # Per-mirror FIELD-ZONE Zernike normalization radii, fixed ONCE before
    # the solve; the joint solve is a FIELD solve (2-D set, mirror-symmetric
    # weights about the y-z plane).  Coefficient sanity is verified after.
    h = P['fov_arcmin']
    base = np.array([[1.0, 0.0], [0.0, 1.0], [0.0, -1.0], [1.0, 1.0], [1.0, -1.0]])
    F = np.vstack([(h / 2) * base, h * base]) * math.pi / 180 / 60
    w = np.concatenate([[1.0], 1.0 + (F[:, 0] > 0)])        # thx>0 sampled once, weighted x2
    lz = field_zone_lmon(t, pm, F)
    print(sprintf('\n[4] freeform refinement: field-zone lMon = [%.3f %.3f %.3f] m', lz))
    # [4a] joint FIELD solve on all powered mirrors.  (Seeding this from a
    # pre-nulled bias point lands in a WORSE basin -- solve from the conic
    # state, then clean up.)
    r4 = t.optimize_freeform(pm, modes=P['modes'], type=P['ztype'],
                             fields=F, weights=w, lmon=lz,
                             max_iters=P['max_iters_ff'])
    print(sprintf('    [4a] joint field solve: worst %.4f -> %.4f waves',
                  mmax(np.asarray(r4['wfe_before'], dtype=float))[0] / LAM,
                  mmax(np.asarray(r4['wfe_after'], dtype=float))[0] / LAM))
    # [4b] common-mode null on the STOP (M1): a stop-surface figure
    # subtracts the SAME pupil map from every field point, so nulling the
    # remaining bias-point residual there makes the telescope essentially
    # perfect at its design field point and hands stage 2 a PURE
    # field-differential residual -- the clean interface for the imaging
    # instrument, whose field-conjugate mirrors correct exactly that.
    # (The corners pay a little: the common mode partially canceled the
    # differential there.  The patch spread itself is architecture-limited
    # at this bias -- widening the corrected field is stage 2's job.)
    ff1_pre = copy.deepcopy(t.spec['elt'][int(pm[0]) - 1].get('freeform'))   # for the guard below
    r4b = t.optimize_freeform(int(pm[0]), modes=P['modes'], type=P['ztype'],
                              fields_arcmin=np.zeros(0), lmon=lz[0],
                              max_iters=max_iters)
    d4 = wfe_field_diag(t, F, quiet=True)
    # GUARD: the common-mode null trades bias-point perfection against the
    # corners; when the joint solve left a larger residual the trade can
    # LOSE.  Revert the M1 figure if the worst-field degraded.
    if mmax(d4['rms_tilt'])[0] > 1.2 * mmax(np.asarray(r4['wfe_after'], dtype=float))[0] / LAM:
        if isinstance(ff1_pre, dict) and len(ff1_pre) > 0 and 'modes' in ff1_pre:
            t.set_freeform(int(pm[0]), ff1_pre['modes'], ff1_pre['coef'],
                           type=ff1_pre['type'], lmon=ff1_pre['lmon'])
        else:
            t.set_freeform(int(pm[0]), P['modes'], np.zeros(np.size(P['modes'])),
                           type=P['ztype'], lmon=lz[0])
        t.build('', init=False)
        d4 = wfe_field_diag(t, F, quiet=True)
        print('    [4b] M1 null REVERTED (worst-field degraded; guard)')
    wfe_ff = mmax(d4['rms_raw'])[0]
    wfe_ft = mmax(d4['rms_tilt'])[0]
    print(sprintf('    [4b] M1 common-mode null: bias point %.4f -> %.4f waves; '
                  "worst-field %.4f raw / %.4f -tilt -> %s",
                  np.asarray(r4b['wfe_before'], dtype=float).reshape(-1)[0] / LAM,
                  np.asarray(r4b['wfe_after'], dtype=float).reshape(-1)[0] / LAM, wfe_ff, wfe_ft,
                  ternary(wfe_ft < P['dl_waves'], 'DIFFRACTION-LIMITED', 'residual')))
    cmax = np.zeros(pm.size)
    c3 = np.zeros(pm.size)
    i3 = np.zeros(0)
    for j in range(1, pm.size + 1):
        ff = t.spec['elt'][int(pm[j - 1]) - 1]['freeform']
        cmax[j - 1] = mmax(np.abs(np.asarray(ff['coef'], dtype=float)))[0]
        hit3 = np.flatnonzero(np.asarray(ff['modes'], dtype=float) == 3)
        i3 = np.array(float(hit3[0] + 1)) if hit3.size else np.zeros(0)       # find(ff.modes == 3, 1)
        if i3.size != 0:
            c3[j - 1] = np.asarray(ff['coef'], dtype=float).reshape(-1)[int(i3) - 1]
    print(sprintf('    coefficient sanity: max|coef| = [%.2e %.2e %.2e] m, '
                  'tilt mode = [%.1e %.1e %.1e] m', cmax, c3))
    if np.any(cmax > 1e-2):
        warnings.warn(DesignWarning('e2e:s1:coef', 'metre/cm-scale Zernike coefficients -- the '
                                    'canceling-pair pathology; revisit lMon / staging.'))

    # -- [5] M1 hole + the true focal plane + clearance -------------------
    # hole = max(beam-derived, the SM-shadow floor P.hole_min_r_m): the SM
    # obscures that much anyway and the aft MET leg routes through the hole
    r_hole = mmax([m1_hole_radius_(t, P['hole_margin']), P['hole_min_r_m']])[0]
    if math.isfinite(r_hole):
        t.set_hole('M1', r_hole)
        print(sprintf('\n[5] M1 central hole: r = %.3f m (max of %.1fx the '
                      'through-beam and the %.3f m SM-shadow floor)',
                      r_hole, P['hole_margin'], P['hole_min_r_m']))
    else:
        print('\n[5] no beam crosses the M1 plane -- no hole needed')
    fa = t.align_focal_plane(grid=5, span_arcmin=min(0.25, h / 2))
    sag = np.asarray(fa['sag_m'], dtype=float)
    print(sprintf('    true FP from 5x5 field foci: tilt %.3f deg, defocus removed '
                  '%+.3f mm,\n    field-curvature sag %+.1f to %+.1f um',
                  fa['tilt_deg'], fa['defocus_m'] * 1e3, mmin(sag)[0] * 1e6, mmax(sag)[0] * 1e6))
    rep = t.check_clipping(noload=True, quiet=True)
    bad = [r['name'] for r in rep if not r['ok']]
    print(sprintf('    clearance: %d/%d bodies clear%s', sum(1 for r in rep if r['ok']), len(rep),
                  ternary(len(bad) == 0, '', ' (' + ','.join(bad) + ' -- M2 central obscuration is the design)')))

    # -- [6] views --------------------------------------------------------
    if figures:
        try:
            from pymacos.view import view_std
            view_std(args={'show': 'beam'}, visible=False,
                     title=sprintf("e2e s1: D=%.1f m f/%.0f folded Korsch TMA, bias %g'",
                                   D, P['system_fnum'], bias),
                     save=os.path.join(exdir, 's1_views.png'))
            print('\n[6] standard views: s1_views.png')
        except Exception as ME:
            print(sprintf('\n[6] view_std skipped (%s)', str(ME)))
    # MATLAB makes these three inside its second try, with the field-map and field-curvature figures.  They are no figure,
    # so they are made with and without figures (`ws` is the same); an error in them prints MATLAB's line, leaves the
    # names out of `ws` and the stage goes on.
    fm = {}
    try:
        fm['Fmap'] = field_grid(h, 7, units='arcmin')
        fm['dmap'] = wfe_field_diag(t, fm['Fmap'], quiet=True)
        fm['scan'] = {'fields': fm['Fmap'] * 180 * 60 / math.pi,
                      'wfe': np.asarray(fm['dmap']['rms_raw'], dtype=float).reshape(-1)}
        if figures:
            f1 = t.view_field_map(fm['scan'], kind='contour')
            f1.savefig(os.path.join(exdir, 's1_wfe_field.png'))
            import matplotlib
            matplotlib.use('Agg')
            import matplotlib.pyplot as plt
            fg = plt.figure(figsize=(7.0, 5.5))
            ax = fg.add_subplot(1, 1, 1)
            cs = ax.contourf(np.asarray(fa['map']['thx_arcmin'], dtype=float),
                             np.asarray(fa['map']['thy_arcmin'], dtype=float),
                             np.asarray(fa['map']['sag_m'], dtype=float) * 1e6, 15)
            ax.set_aspect('equal')
            cb = fg.colorbar(cs, ax=ax)
            cb.set_label(r'focus sag from fitted FP  [$\mu$m]')
            ax.set_xlabel(r'$\theta_x$  [arcmin]')
            ax.set_ylabel(r'$\theta_y$  [arcmin]')
            ax.set_title(sprintf('field curvature (FP tilt %.3f$^\\circ$)', fa['tilt_deg']))
            fg.savefig(os.path.join(exdir, 's1_fpmap.png'))
            plt.close(fg)
            print('    field maps: s1_wfe_field.png + s1_fpmap.png')
    except Exception as ME:
        print(sprintf('    field maps skipped (%s)', str(ME)))

    # -- [7] deliverables + standalone verification -----------------------
    t.add_pupil(len(t.spec['elt']))                         # EP emits PropType=FarField
    rxfile = os.path.join(exdir, 's1_telescope.in')
    matfile = os.path.join(exdir, 's1_telescope.json')
    t.save(rxfile)
    t.save_spec(matfile)
    print(sprintf('\n[7] saved: %s\n           + %s', rxfile, matfile))
    # macos.init(P.model_size): the session's restart (see freeform_unobscured.py)
    session.restart(int(P['model_size']))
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
    t.build('', init=False)                                 # back to the session model

    # -- [8] the design report (+ stage-1 addendum) -----------------------
    print('\n[8] design report:')
    rpt = design_report(t, rings_arcmin=np.array([0.25, 0.5, h, P['inst']['fov_arcmin']]), align=fa)
    e = copy.deepcopy(t.spec['elt'])
    im3 = int(pm[-1])
    ifp = max(k + 1 for k, x in enumerate(e) if x['kind'] == 'FocalPlane')     # find(..., 1, 'last')
    add = [
        ' -- stage-1 addendum: requested vs achieved --',
        sprintf('   requested: D %.2f m | primary f/%.4g | system f/%.4g | m2 %.4g',
                D, P['primary_fnum'], P['system_fnum'], P['secondary_mag']),
        sprintf('   first-order: EFL %.2f m (f/%.2f); achieved live EFL %.2f m (f/%.2f)',
                lay['EFL'], lay['fnum'], rpt['EFL_m'], rpt['fno_fp']),
        sprintf('   fold FM at z=%+.3f m -> bench behind M1: M3 [%.2f %.2f %.2f], FP [%.2f %.2f %.2f]',
                P['fold_frac'] * D, e[im3 - 1]['Vpt'], e[ifp - 1]['Vpt']),
        sprintf("   bias sweep %s' -> recommended %g' (least whose folded design clears)",
                mat2str(P['bias_sweep_arcmin']), bias),
        sprintf('   conic solve (bias point): K = [%.5f %.5f %.5f], %.4f waves',
                K, wfe_con),
        sprintf('   freeform:  lMon = [%.3f %.3f %.3f] m (field-zone), max|coef| = [%.1e %.1e %.1e] m',
                lz, cmax),
        sprintf("   bias point %.4f waves (DL); worst-field @ +-%g': %.4f raw / "
                '%.4f -tilt waves @ %g nm',
                np.asarray(r4b['wfe_after'], dtype=float).reshape(-1)[0] / LAM, h, wfe_ff, wfe_ft, LAM * 1e9),
        sprintf("   the +-%g' spread is the telescope's field differential -- "
                "stage 2's instrument widens toward +-%g'", h, P['inst']['fov_arcmin']),
        sprintf('   M1 hole r %.3f m | intermediate focus f/%.1f at z=%+.3f m',
                r_hole, fno_int, lay['int_focus_z']),
        '=======================================================']
    addtxt = ''.join(x + '\n' for x in add)                 # sprintf('%s\n', add{:})
    print(addtxt, end='')
    with open(os.path.join(exdir, 's1_report.txt'), 'w', newline='') as fid:
        fid.write(rpt['text'] + addtxt)
    print('    report: s1_report.txt')

    # save(matfile, 'P', 'R', ... '-append'): the spec file of save_spec, and the same variables beside `spec`
    with open(matfile, 'r', encoding='utf-8') as fh:
        doc = json.load(fh)
    saved = {'P': P, 'R': R, 'tsp': tsp, 'lay': lay, 'bias': bias, 'r3': r3, 'r4': r4, 'lz': lz, 'fa': fa,
             'rpt': rpt, 'pm': pm, 'r_hole': r_hole}
    for k_, v_ in saved.items():
        doc[k_] = json_plain_(v_)
    with open(matfile, 'w', encoding='utf-8') as fh:
        json.dump(doc, fh, indent=1, allow_nan=False)
        fh.write('\n')
    # the next stage's Python file (MATLAB's line names s2_instrument.m)
    print('\nStage 1 complete.  Next: s2_instrument.py (widen the field).')

    ws = {'exdir': exdir, 'P': P, 'D': D, 'LAM': LAM, 'R': R, 'tsp': tsp, 'lay': lay, 'fno_int': fno_int,
          'nb': float(nb), 'wfe': wfe, 'clr': clr, 'pick': pick, 'i': i, 'bias': bias, 'ti': ti, 'pm': pm,
          'wi': wi, 'rh': rh, 'rep': rep, 'bad': bad, 'ic': ic}
    ws.update({'t': t, 'ib': ib, 'bias_seed': bias_seed, 'r3': r3, 'wc': wc, 'wfe_con': wfe_con, 'K': K, 'h': h,
               'F': F, 'w': w, 'lz': lz, 'r4': r4, 'ff1_pre': ff1_pre, 'r4b': r4b, 'd4': d4, 'wfe_ff': wfe_ff,
               'wfe_ft': wfe_ft, 'cmax': cmax, 'c3': c3, 'j': float(pm.size), 'ff': ff, 'i3': i3,
               'r_hole': r_hole, 'fa': fa, 'rxfile': rxfile,
               'matfile': matfile, 'nv': float(nv), 'sv': sv, 'rv': rv, 'np': float(npass), 'rpt': rpt, 'e': e,
               'im3': float(im3), 'ifp': float(ifp), 'add': add, 'addtxt': addtxt})
    ws.update(fm)                                           # Fmap, dmap, scan: those that were made
    return ws


# ---- helpers --------------------------------------------------------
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


def build_tma_(R, tsp, lay, P, bias):
    """BUILD_TMA_  Fresh folded, field-biased Korsch TMA (K=0 seed) from the
    first-order layout.  The 90-deg fold FM sits P.fold_frac*D behind M1
    in the M2->M3 feed and turns it into +x (fold normal in the X-Z
    plane), so M3 + image + FP land on a flat bench behind the primary."""
    D = P['D_m']
    zf = P['fold_frac'] * D
    r_fold = P['fold_margin'] * (zf - lay['int_focus_z']) / (2 * P['primary_fnum'] * P['secondary_mag'])
    t = Telescope(family='TMA',
                  aperture_diameter_m=D, wavelength_m=P['lambda_m'],
                  model_size=P['model_size'], grid_npts=P['grid_npts'])
    t.add_mirror('M1', radius_m=R[0], spacing_after_m=tsp[0])
    t.add_mirror('M2', radius_m=R[1], spacing_after_m=tsp[1], convex=True)
    t.add_mirror('M3', radius_m=R[2], spacing_after='derive',
                 tilt_deg=P['m3_tilt_deg'])                 # extraction tilt: return off the feed axis
    t.add_focal_plane('FP', ap_r=P['fp_body_r'])
    t.set_field_bias(bias)
    t.add_fold('FM', after='M2', dist_m=tsp[0] + zf, to=[1, 0, 0],
               ap_r=r_fold)
    t.build()
    t.center_focal_plane()                                  # detector onto the walked image
    return t


def powered_(t):
    """POWERED_  Element indices (MATLAB's, 1-based, as floats) of the powered Reflectors (skips the flat FM)."""
    return np.array([k + 1.0 for k, x in enumerate(t.spec['elt'])
                     if x['kind'] == 'Reflector' and abs(x['Kr']) < 1e21])


def m1_hole_radius_(t, margin):
    """M1_HOLE_RADIUS_  Radius the M1 perforation needs: the largest crossing
    radius of ANY post-M2 beam leg (M2->FM, FM->M3, ...) through the M1
    plane, from the engine ray history.  NaN when nothing crosses."""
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
    ap = argparse.ArgumentParser(description='End-to-end example, stage 1: the telescope.')
    ap.add_argument('--out', required=True, help='folder for the deck, the spec file, the report and the figures '
                                                 '(new or empty)')
    ap.add_argument('--no-figures', action='store_true', help='do not draw the figures')
    a = ap.parse_args()
    if os.path.exists(a.out) and (not os.path.isdir(a.out) or os.listdir(a.out)):
        sys.stderr.write(sprintf('s1_telescope: --out %s exists and is not an empty folder\n', a.out))
        sys.exit(2)
    os.makedirs(a.out, exist_ok=True)
    main(a.out, figures=not a.no_figures)
