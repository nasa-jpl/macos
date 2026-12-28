"""Ports of macos.design.rx_blocks, append_rx and add_exit_pupil: prescription (.in) text handling, and the
exit-pupil pair that needs the engine.

Units: lengths of a prescription are in its BaseUnits (the text says which); the number of an element is the
engine's, 1-BASED.  Files are read and written without any change of line ends or bytes."""
import math
import os
import re
import warnings

import numpy as np

from . import session
from .errors import DesignError
from .mlmath import cos as ml_cos, sin as ml_sin
from .mltext import sprintf
from .telescope.mlinalg import dot3, norm3

_M = re.M | re.A          # MATLAB (?m); \s is ASCII white space as in MATLAB


def _read(path):
    with open(path, 'r', newline='', encoding='utf-8', errors='surrogateescape') as f:
        return f.read()


def _write_text(path, txt, who):
    try:
        with open(path, 'w', newline='', encoding='utf-8', errors='surrogateescape') as f:
            f.write(txt)
    except OSError:
        raise ValueError('%s: cannot write %s' % (who, path))


def _sub_once(pattern, repl_fn, text, flags=_M):
    return re.sub(pattern, repl_fn, text, count=1, flags=flags)


def _trim_end(s):
    """regexprep(s, '\\s+$', ''): MATLAB's $ without (?m) is the end of the text only."""
    return re.sub(r'\s+\Z', '', s, flags=re.A)


def _renumber(blk, k):
    """regexprep(blk, '(?m)^(\\s*iElt=\\s*)\\S+', sprintf('$1 %d', k), 'once')."""
    return _sub_once(r'^(\s*iElt=\s*)\S+', lambda m: m.group(1) + ' %d' % k, blk)


def _str2double(s):
    """MATLAB str2double on a token: NaN when it is not a number (a D exponent is read as E)."""
    try:
        return float(re.sub(r'[dD]', 'e', s))
    except ValueError:
        return math.nan


# =====================================================================
def rx_blocks(path, who):
    """Port of +macos/+design/private/rx_blocks.m.  Split a prescription's text into header, element blocks and
    terminator.  Returns a dict: units (the BaseUnits= value, '' if none), header (text before the first iElt=
    line, trailing white space removed), elts (list of str, one per element block, trailing white space removed),
    tail (the '% Output Coordinate System' / nOutCord terminator block from its first line on).  who names the
    caller in the error identifiers (append_rx, add_exit_pupil).  Text only, no engine.
    Raises DesignError macos:design:<who>:terminator or :noelts."""
    txt = _read(path)
    m = re.search(r'^\s*BaseUnits=\s*(\S+)', txt, _M)
    units = m.group(1) if m else ''

    m = re.search(r'^%\s*Output Coordinate System', txt, _M)
    if m is None:
        m = re.search(r'^\s*nOutCord=', txt, _M)
    if m is None:
        raise DesignError('macos:design:' + who + ':terminator',
                          '%s: %s has no nOutCord terminator block -- the parser needs it as the element-list '
                          'end marker (without it SMACOS loads nElt = 0).' % (who, path))
    iTail = m.start()
    body = txt[:iTail]
    tail = txt[iTail:]

    st = [mm.start() for mm in re.finditer(r'^\s*iElt=', body, _M)]
    if not st:
        raise DesignError('macos:design:' + who + ':noelts', '%s: %s declares no elements' % (who, path))
    header = _trim_end(body[:st[0]])
    elts = []
    for k in range(len(st)):
        e = body[st[k]:st[k + 1]] if k < len(st) - 1 else body[st[k]:]
        elts.append(_trim_end(e))
    return dict(units=units, header=header, elts=elts, tail=tail)


# =====================================================================
def append_rx(base_in, add_in, out_in, drop_base_tail=0, drop_add_head=0, rename=''):
    """Port of +macos/+design/append_rx.m.  Write out_in: the base deck's header and source, its elements, then the
    add deck's elements renumbered to follow, then the base's terminator.  The add deck's own header and source are
    dropped.  Both decks must declare the same BaseUnits (case-insensitive); lengths are not converted, and the
    geometry (the add-on's first element on the base's exit chief ray) is NOT checked here: trace the result.
    drop_base_tail: number of the base's trailing elements to drop; drop_add_head: number of the add deck's
    leading elements to drop; rename: prefix applied (with '_') to every appended EltName (taken literally).
    Returns a dict n_base, n_add, n_out, baseunits, out.
    Raises FileNotFoundError for a missing input, DesignError macos:design:append_rx:units (and the rx_blocks
    errors), ValueError where MATLAB's assert or arguments block refuses."""
    for nm, v in (('drop_base_tail', drop_base_tail), ('drop_add_head', drop_add_head)):
        if np.ndim(v) != 0 or float(v) != round(float(v)) or float(v) < 0:
            raise ValueError('%s must be a nonnegative integer' % nm)
    drop_base_tail = int(round(float(drop_base_tail)))
    drop_add_head = int(round(float(drop_add_head)))
    if not isinstance(rename, str):
        raise ValueError('rename must be text')
    if not os.path.isfile(base_in):
        raise FileNotFoundError('append_rx: %s not found' % base_in)
    if not os.path.isfile(add_in):
        raise FileNotFoundError('append_rx: %s not found' % add_in)

    B = rx_blocks(base_in, 'append_rx')
    A = rx_blocks(add_in, 'append_rx')

    if B['units'].lower() != A['units'].lower():
        raise DesignError('macos:design:append_rx:units',
                          'BaseUnits differ: %s declares "%s", %s declares "%s".  Build the add-on in the '
                          "base's units (Bench takes 'baseunits'); append_rx will not convert."
                          % (base_in, B['units'], add_in, A['units']))

    eb = list(B['elts'])
    ea = list(A['elts'])
    if drop_base_tail > 0:
        if not len(eb) > drop_base_tail:
            raise ValueError('append_rx: drop_base_tail %d >= base element count %d' % (drop_base_tail, len(eb)))
        eb = eb[:len(eb) - drop_base_tail]
    if drop_add_head > 0:
        if not len(ea) > drop_add_head:
            raise ValueError('append_rx: drop_add_head %d >= add element count %d' % (drop_add_head, len(ea)))
        ea = ea[drop_add_head:]
    if rename:
        for k in range(len(ea)):
            ea[k] = _sub_once(r'^(\s*EltName=\s*)', lambda m: m.group(1) + rename + '_', ea[k])

    all_e = eb + ea
    n = len(all_e)
    for k in range(n):
        all_e[k] = _renumber(all_e[k], k + 1)

    hdr = _sub_once(r'^(\s*nElt=\s*)\S+', lambda m: m.group(1) + ' %d' % n, B['header'])
    txt = hdr + '\n' + '\n'.join(all_e) + '\n' + B['tail']
    _write_text(out_in, txt, 'append_rx')
    return dict(n_base=len(eb), n_add=len(ea), n_out=n, baseunits=B['units'], out=out_in)


# =====================================================================
def add_exit_pupil(rx_in, rx_out='', stop_elt=None, stop_offset=(0.0, 0.0), field_rad=0.0, mode=None,
                   model_size=128, init=True, verbose=True):
    """Port of +macos/+design/add_exit_pupil.m.  Write rx_out: rx_in with two Return elements inserted
    immediately before its terminal FocalPlane -- [nElt] FP_return, a flat Return at the focal-plane vertex facing
    the arriving beam, and [nElt+1] ExitPupil, a spherical Return at the exit pupil (radius = chief-ray distance
    FP to EP, psi = -unit(FP -> EP)) -- the original FocalPlane kept at nElt+2.  The exit pupil is found by the
    engine's FEX; the artifact is reloaded and traced.  Lengths are in the deck's BaseUnits; element numbers are
    the engine's, 1-BASED.
    rx_out '' gives <rx_in without extension>_xp.in beside the input.  stop_elt: 1-based element declared as the
    stop when the deck has no ApStop= (None = the deck's own); stop_offset: (dx, dy) local offset for stop_elt;
    field_rad: probe field in radians off the deck's chief direction (the source is restored after; the field is
    set BEFORE the stop); mode: FEX axis, 1 chief ray, 0 centroid, None = the session's; model_size, init: True
    starts the engine once per process at model_size (session.macos), False uses the running session
    (session.engine()); verbose: print the result.
    Returns a dict rx_out, n_in, n_out, img_elt, ep_elt, fp_elt, ep_vpt (3,), ep_psi (3,), ep_radius, nrays_in,
    nrays_out, rms_ep (the engine's rmsWFE of the trace to the pupil element, WaveUnits as the engine reports it,
    the quantity MATLAB's tep.rmsWFE is), chief_miss_fp, stop (str), units.
    Raises FileNotFoundError for a missing input, DesignError macos:design:add_exit_pupil:{noOptic, notFP,
    hasPupil, load, noStop, reload, terminator, noelts}, ValueError where the MATLAB arguments block refuses a
    value.  init=True does not restart an engine that is already running, so a session mode set earlier (the
    exit-pupil finder's axis, read when mode=None) persists, where MATLAB's macos.init resets it.  A ray loss at the focal plane is a warning (warnings.warn)."""
    if stop_elt is not None and (np.ndim(stop_elt) != 0 or float(stop_elt) != round(float(stop_elt))
                                 or float(stop_elt) < 1):
        raise ValueError('stop_elt must be an integer of 1 or more, or None')
    stop_offset = np.asarray(stop_offset, dtype=float)
    if stop_offset.shape != (2,):
        raise ValueError('stop_offset must have 2 elements')
    if np.ndim(field_rad) != 0 or not float(field_rad) >= 0:
        raise ValueError('field_rad must be a nonnegative scalar')
    field_rad = float(field_rad)
    if mode is not None and mode not in (0, 1):
        raise ValueError('mode must be 0, 1 or None')
    if np.ndim(model_size) != 0 or float(model_size) != round(float(model_size)) or not float(model_size) > 0:
        raise ValueError('model_size must be a positive integer')
    model_size = int(round(float(model_size)))
    if not os.path.isfile(rx_in):
        raise FileNotFoundError('add_exit_pupil: %s not found' % rx_in)
    if not rx_out:
        d, base = os.path.split(rx_in)
        nm = os.path.splitext(base)[0]
        rx_out = os.path.join(d, nm + '_xp.in')
    opts = dict(stop_elt=stop_elt, stop_offset=stop_offset)

    def say(s):
        if verbose:
            print(s, end='')

    # ---- the text -------------------------------------------------------
    R = rx_blocks(rx_in, 'add_exit_pupil')
    n = len(R['elts'])
    if n < 2:
        raise DesignError('macos:design:add_exit_pupil:noOptic',
                          'add_exit_pupil: %s has %d element(s); need an optic before the focal plane.'
                          % (rx_in, n))
    fp_blk = R['elts'][n - 1]
    if re.search(r'^\s*Element=\s*FocalPlane\b', fp_blk, _M) is None:
        raise DesignError('macos:design:add_exit_pupil:notFP',
                          'add_exit_pupil: the last element of %s is not a FocalPlane (%s).  The pair goes '
                          'before a terminal FocalPlane; an afocal deck takes a Reference terminal instead '
                          '(Telescope.add_exit_reference).' % (rx_in, blk_kind_(fp_blk)))
    if re.search(r'^\s*Element=\s*(Return|Reference)\b', R['elts'][n - 2], _M) is not None \
            and abs(blk_kr_(R['elts'][n - 2])) < 1e21:
        raise DesignError('macos:design:add_exit_pupil:hasPupil',
                          'add_exit_pupil: element %d of %s is already a curved %s before the focal plane -- '
                          'the deck carries an exit pupil.' % (n - 1, rx_in, blk_kind_(R['elts'][n - 2])))

    # ---- the engine: load, stop, baseline ----------------------------------
    m = session.macos(model_size) if init else session.engine()
    with session.quiet():
        m.load(rx_in)
    if not m.has_rx() or m.num_elt() != n:
        raise DesignError('macos:design:add_exit_pupil:load',
                          'add_exit_pupil: the engine loaded %d elements from %s, the text has %d.'
                          % (m.num_elt(), rx_in, n))
    stop_how = set_stop_(m, R, opts, rx_in)
    with session.quiet():
        _, nr0, _ = m.trace_rays(n)
        pos0, dir0, _opl, _ok, _okp = m.getRayInfo(int(nr0))
        FP_Vpt = np.asarray(m.elt_vpt(n), float).ravel()
    uIn = np.asarray(dir0, float)[:, 0]
    uIn = uIn / norm3(uIn)                 # the chief ray arriving at the FP
    chief_miss = norm3(np.asarray(pos0, float)[:, 0] - FP_Vpt)

    # ---- pass 1: the seed pair, so FEX writes into the pupil slot ----------
    with session.quiet():
        prev_vpt = np.asarray(m.elt_vpt(n - 1), float).ravel()
    rSeed = norm3(prev_vpt - FP_Vpt)
    if rSeed <= 0:
        rSeed = 1.0
    ind_line = blk_line_(fp_blk, 'IndRef', '           IndRef=   1.0000000000000000E+00')
    ext_line = blk_line_(fp_blk, 'Extinc', '           Extinc=   0.0000000000000000E+00')
    flat = ret_block_('FP_return', 'Flat', -1.0e22, -uIn, FP_Vpt, ind_line, ext_line, rSeed)
    sph = ret_block_('ExitPupil', 'Conic', -rSeed, uIn, FP_Vpt - rSeed * uIn, ind_line, ext_line, rSeed)
    write_(rx_out, R, R['elts'][:n - 1] + [flat, sph] + [R['elts'][n - 1]])
    with session.quiet():
        m.load(rx_out)
    nE = n + 2

    # ---- FEX: on the deck's chief ray, or on a probe field about it --------
    with session.quiet():
        cur_dist, cur_pos, cur_dir, _fin = m.src_fov()
    cur_dist = float(cur_dist)
    cur_pos = np.array(cur_pos, float).ravel()
    cur_dir = np.array(cur_dir, float).ravel()
    if field_rad > 0:
        d0 = cur_dir / norm3(cur_dir)
        px = np.array([1.0, 0.0, 0.0])
        if abs(dot3(px, d0)) > 0.9:
            px = np.array([0.0, 1.0, 0.0])
        px = px - dot3(px, d0) * d0
        px = px / norm3(px)
        with session.quiet():
            m.src_fov(cur_pos.copy(), d0 * ml_cos(field_rad) + px * ml_sin(field_rad), cur_dist)
    set_stop_(m, R, opts, rx_in)                    # AFTER the field: re-aims the chief through the stop
    with session.quiet():
        m.trace_rays(nE)
        if mode is None:
            m.fex()
        else:
            m.fex(mode)
        EP_Vpt, _EP_psi, _EP_rad = m.xp()           # MATLAB's xp_get after xp_fnd, as macos.fex does
    if field_rad > 0:
        with session.quiet():                       # MATLAB set_src_fov('src_dir', ..) keeps the CURRENT pos, zSrc
            now_dist, now_pos, _nd, _nf = m.src_fov()
            m.src_fov(np.array(now_pos, float).ravel(), cur_dir.copy(), float(now_dist))
    EP_Vpt = np.array(EP_Vpt, float).ravel()

    # ---- pass 2: the pair per the add_pupil contract -----------------------
    d = EP_Vpt - FP_Vpt
    radius = norm3(d)
    psi = -d / radius
    flat = ret_block_('FP_return', 'Flat', -1.0e22, -uIn, FP_Vpt, ind_line, ext_line, radius)
    sph = ret_block_('ExitPupil', 'Conic', -radius, psi, EP_Vpt, ind_line, ext_line, radius)
    write_(rx_out, R, R['elts'][:n - 1] + [flat, sph] + [R['elts'][n - 1]])

    # ---- validate the artifact by reload + trace ---------------------------
    with session.quiet():
        m.load(rx_out)
    set_stop_(m, R, opts, rx_in)
    with session.quiet():
        ie = m.elt_info(nE - 1)
    if ie['elt_id'] not in (3, 8):
        raise DesignError('macos:design:add_exit_pupil:reload',
                          'add_exit_pupil: element %d of %s reloaded as %s, not a Return.'
                          % (nE - 1, rx_out, ie['type']))
    with session.quiet():
        _, nr1, _ = m.trace_rays(nE)
        rms_ep, _nrep, _ = m.trace_rays(nE - 1)
    nr0 = int(nr0)
    nr1 = int(nr1)
    if nr1 != nr0:
        warnings.warn('add_exit_pupil: %s traces %d rays to the focal plane, the input %d -- the pupil pair '
                      'costs rays (a backward step onto the flat return?).  Inspect.' % (rx_out, nr1, nr0))

    info = dict(rx_out=rx_out, n_in=n, n_out=nE, img_elt=n, ep_elt=nE - 1, fp_elt=nE, ep_vpt=EP_Vpt, ep_psi=psi,
                ep_radius=radius, nrays_in=nr0, nrays_out=nr1, rms_ep=float(rms_ep), chief_miss_fp=chief_miss,
                stop=stop_how, units=R['units'])
    say(sprintf('add_exit_pupil: %s -> %s: %d -> %d elements; EP vertex [%.6g %.6g %.6g] %s, radius %.6g %s;\n',
                rx_in, rx_out, n, nE, EP_Vpt[0], EP_Vpt[1], EP_Vpt[2], R['units'], radius, R['units']))
    say(sprintf('  rays at the focal plane %d -> %d; OPD rms at the pupil %.3g (WaveUnits); stop: %s\n',
                nr0, nr1, float(rms_ep), stop_how))
    return info


# =========================================================================
def set_stop_(m, R, opts, rx_in):
    """Port of set_stop_ in add_exit_pupil.m.  Set the engine's stop from the deck's own ApStop= (the element
    form, then the header form), else from opts['stop_elt'] (1-based) with opts['stop_offset'].  Returns the text
    saying how.  Raises DesignError macos:design:add_exit_pupil:noStop."""
    if opts['stop_elt'] is not None:
        with session.quiet():
            m.stop(int(opts['stop_elt']), np.asarray(opts['stop_offset'], float))
        return 'stop_elt %d' % int(opts['stop_elt'])
    for k in range(len(R['elts'])):
        t = re.search(r'^\s*ApStop=\s*(\S+)\s+(\S+)', R['elts'][k], _M)
        if t is not None:
            with session.quiet():
                m.stop(k + 1, np.array([_str2double(t.group(1)), _str2double(t.group(2))]))
            return 'ApStop= on element %d' % (k + 1)
    t = re.search(r'^\s*ApStop=\s*(\S+)\s+(\S+)\s+(\S+)', R['header'], _M)
    if t is not None:
        with session.quiet():
            m.stop_obj(_str2double(t.group(1)), _str2double(t.group(2)), _str2double(t.group(3)))
        return 'header ApStop= position'
    raise DesignError('macos:design:add_exit_pupil:noStop',
                      "add_exit_pupil: %s declares no ApStop= and no 'stop_elt' was given; FEX needs a stop to "
                      "aim the chief ray." % rx_in)


def ret_block_(name, surf, kr, psi, vpt, ind_line, ext_line, zElt):
    """Port of ret_block_ in add_exit_pupil.m.  The text of one Return element block: name, surface ('Flat' or
    'Conic'), KrElt kr, psi (3,) direction, vpt (3,) vertex (also RptElt), the IndRef and Extinc lines, zElt."""
    def v3(v):
        return sprintf('%24.16E%24.16E%24.16E', v[0], v[1], v[2])     # the converter's column layout
    L = ['             iElt=  0',
         '          EltName=  ' + name,
         '          Element=  Return',
         '          Surface=  ' + surf,
         sprintf('            KrElt=%24.16E', kr),
         '            KcElt=   0.0000000000000000E+00',
         '           psiElt=' + v3(psi),
         '           VptElt=' + v3(vpt),
         '           RptElt=' + v3(vpt),
         ind_line, ext_line,
         '             nObs=  0',
         '           ApType=  None',
         '         PropType=  Geometric',
         sprintf('             zElt=%24.16E', zElt),
         '          nECoord=  -6']
    return '\n'.join(L)


def write_(rx_out, R, elts):
    """Port of write_ in add_exit_pupil.m.  Write the deck: the header with nElt= set, the elements renumbered
    from 1, the terminator; blocks are separated by a blank line."""
    n = len(elts)
    elts = [_renumber(e, k + 1) for k, e in enumerate(elts)]
    hdr = _sub_once(r'^(\s*nElt=\s*)\S+', lambda m: m.group(1) + ' %d' % n, R['header'])
    txt = hdr + '\n\n' + '\n\n'.join(elts) + '\n' + R['tail']
    _write_text(rx_out, txt, 'add_exit_pupil')


def blk_kind_(blk):
    """Port of blk_kind_ in add_exit_pupil.m.  The Element= word of a block, '?' if none."""
    t = re.search(r'^\s*Element=\s*(\S+)', blk, _M)
    return '?' if t is None else t.group(1)


def blk_kr_(blk):
    """Port of blk_kr_ in add_exit_pupil.m.  The KrElt= value of a block (the radius as MACOS stores it), -1e22 if
    none."""
    t = re.search(r'^\s*KrElt=\s*(\S+)', blk, _M)
    return -1e22 if t is None else _str2double(t.group(1))


def blk_line_(blk, key, default):
    """Port of blk_line_ in add_exit_pupil.m.  The first line of a block that starts with <key>=, as text from
    the start of the match (leading white space included) to the line's end; `default` if none."""
    t = re.search(r'^\s*' + key + r'=[^\n]*', blk, _M)
    return default if t is None else t.group(0)
