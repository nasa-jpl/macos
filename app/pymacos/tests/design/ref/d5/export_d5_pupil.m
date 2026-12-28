function export_d5_pupil(outdir, mmroot)
%EXPORT_D5_PUPIL  Known answers for slice S5 of step D5 of the design port (the Telescope class's exit pupil and
%   wavefront: add_pupil, wavefront and its session forms, wavefront_rms, align_exit_reference, exit_pupil).
%   This export RUNS THE ENGINE (each case at its own model size).
%
%   export_d5_pupil(OUTDIR, MMROOT) writes OUTDIR/d5_pupil.mat (one variable REF, format v7, no machine path).
%   MMROOT is the library's folder (app/mmacos of a macos checkout).  The telescopes are those of d5_case.m.
%
%   A "state" below is a struct .spec (the object's spec without rx_path), .txt (the text of the deck the object
%   last wrote, spec.rx_path) and .fov (macos.get_src_fov(): zSrc, src_pos, src_dir, src_finite).
%
%   FOCAL cases, REF.(name), the calls in this order on ONE object (fxy = REF.(name).fxy, a field offset in rad):
%     1. [W, M, rms] = t.wavefront()                              .w0: W M rms, state
%     2. t.wavefront_rms(W, M, what), what = piston, tilt, focus  .w0.rms_piston .rms_tilt .rms_focus
%     3. [W, M, rms] = t.wavefront('remove', 'piston')            .w1: W M rms, state
%     4. [W, M, rms] = t.wavefront('field', fxy, 'remove', 'focus')   .w2: W M rms, state
%     5. tok = t.wavefront_open()                                 .open: tok, state
%        [W, M] = t.wavefront_loaded()                            .open.W .M
%        t.wavefront_close(tok)                                   .close: state
%     6. t.add_pupil()                                            .pupil: state
%     7. [W, M, rms] = t.wavefront()                              .w3: W M rms, state
%     8. [W, M, rms] = t.wavefront('field', fxy)                  .w4: W M rms, state
%     9. tok = t.wavefront_open(); t.wavefront_close(tok)         .open2: tok, state (after the close)
%   and on a SECOND object of the same case:
%    10. the identifier of the error of t.add_pupil() on the new object (for an N-mirror telescope its layout is
%        not resolved yet, and add_pupil does not resolve it; '' where it raised none)      .err_unresolved
%        (library of 2026-12-27 and later: add_pupil resolves the layout first, so '' everywhere), the state
%        after it (.pupil_unresolved) and the identifier of a SECOND t.add_pupil() (.err_second), then on a NEW
%        object:
%        t.build(), then t.add_pupil(-1, 'stop_elt', 2, 'field_rad', 1e-3, 'mode', 0)       .pupil_opts: state
%    11. [W, M, rms] = t.wavefront()                              .w5: W M rms, state
%   and on a THIRD:
%    12. t.build(), then the identifiers of the errors of t.add_pupil(1), t.align_exit_reference(),
%        t.exit_pupil()                                           .err (cell of 3)
%
%   AFOCAL cases, REF.(name), on ONE object:
%     1. [W, M, rms] = t.wavefront()                              .w0: W M rms, state
%     2. [W, M, rms] = t.wavefront('field', fxy, 'remove', 'focus')   .w2: W M rms, state
%     3. res = t.align_exit_reference()                           .align: res, state
%     4. res = t.exit_pupil()                                     .xp: res, state
%     5. [W, M, rms] = t.wavefront()                              .w3: W M rms, state
%     6. res = t.exit_pupil('place', true, 'field_rad', 5e-4)     .xp_place: res, state
%     7. [W, M, rms] = t.wavefront()                              .w4: W M rms, state
%     8. the identifier of the error of t.add_pupil()             .err (cell of 1)
    run(fullfile(mmroot, 'mmacos_setup.m'));
    focal  = {'tma_fp', 'tma_bias_decenter', 'tma_fold', 'cass', 'cass_hole', 'cass_bias', 'sz_tma', 'four_mirror', 'tma'};
    afocal = {'mersenne', 'mersenne_dist', 'mersenne_bias'};
    REF = struct();
    fxy = [2e-4 -3e-4];
    for i = 1:numel(focal)
        REF.(focal{i}) = focal_(focal{i}, fxy);
        fprintf('export_d5_pupil: %-18s rms %.6e m (tilt removed), with its own pupil %.6e m\n', focal{i}, ...
                REF.(focal{i}).w0.rms, REF.(focal{i}).w3.rms);
    end
    for i = 1:numel(afocal)
        REF.(afocal{i}) = afocal_(afocal{i}, fxy);
        fprintf('export_d5_pupil: %-18s rms %.6e m, magnification traced %.9f\n', afocal{i}, ...
                REF.(afocal{i}).w0.rms, REF.(afocal{i}).xp.res.mag);
    end
    save(fullfile(outdir, 'd5_pupil.mat'), 'REF', '-v7');
    fprintf('export_d5_pupil: %d cases saved\n', numel(fieldnames(REF)));
end

% =========================================================================
function R = focal_(name, fxy)
    [t, how] = d5_case(name);
    R = struct('how', how, 'fxy', fxy, 'afocal', false);

    [W, M, rms] = t.wavefront();
    R.w0 = wf_(t, W, M, rms);
    R.w0.rms_piston = t.wavefront_rms(W, M, 'piston');
    R.w0.rms_tilt   = t.wavefront_rms(W, M, 'tilt');
    R.w0.rms_focus  = t.wavefront_rms(W, M, 'focus');
    [W, M, rms] = t.wavefront('remove', 'piston');
    R.w1 = wf_(t, W, M, rms);
    [W, M, rms] = t.wavefront('field', fxy, 'remove', 'focus');
    R.w2 = wf_(t, W, M, rms);

    tok = t.wavefront_open();
    R.open = state_(t);  R.open.tok = tok;
    [R.open.W, R.open.M] = t.wavefront_loaded();
    t.wavefront_close(tok);
    R.close = state_(t);

    t.add_pupil();
    R.pupil = state_(t);
    [W, M, rms] = t.wavefront();
    R.w3 = wf_(t, W, M, rms);
    [W, M, rms] = t.wavefront('field', fxy);
    R.w4 = wf_(t, W, M, rms);
    tok = t.wavefront_open();  t.wavefront_close(tok);
    R.open2 = state_(t);  R.open2.tok = tok;

    t = d5_case(name);
    R.err_unresolved = id_(@() t.add_pupil());     % a new object: its layout is not resolved yet.  Since the
                                                   % library's fix of 2026-12-27 add_pupil resolves it first
                                                   % and adds the pair, so this is '' and the state is kept:
    R.pupil_unresolved = state_(t);
    R.err_second = id_(@() t.add_pupil());         % a second add_pupil is refused while the first pair is in
                                                   % the layout (the same fix)
    t = d5_case(name);                             % a new object: the options case must start without a pair
    t.build();
    t.add_pupil(-1, 'stop_elt', 2, 'field_rad', 1e-3, 'mode', 0);
    R.pupil_opts = state_(t);
    [W, M, rms] = t.wavefront();
    R.w5 = wf_(t, W, M, rms);

    t = d5_case(name);
    t.build();
    R.err = {id_(@() t.add_pupil(1)), id_(@() t.align_exit_reference()), id_(@() t.exit_pupil())};
end

function R = afocal_(name, fxy)
    [t, how] = d5_case(name);
    R = struct('how', how, 'fxy', fxy, 'afocal', true);

    [W, M, rms] = t.wavefront();
    R.w0 = wf_(t, W, M, rms);
    [W, M, rms] = t.wavefront('field', fxy, 'remove', 'focus');
    R.w2 = wf_(t, W, M, rms);

    res = t.align_exit_reference();
    R.align = state_(t);  R.align.res = res;
    res = t.exit_pupil();
    R.xp = state_(t);  R.xp.res = res;
    [W, M, rms] = t.wavefront();
    R.w3 = wf_(t, W, M, rms);
    res = t.exit_pupil('place', true, 'field_rad', 5e-4);
    R.xp_place = state_(t);  R.xp_place.res = res;
    [W, M, rms] = t.wavefront();
    R.w4 = wf_(t, W, M, rms);
    R.err = {id_(@() t.add_pupil())};
end

function S = wf_(t, W, M, rms)
    S = state_(t);
    S.W = W;  S.M = M;  S.rms = rms;
end

function S = state_(t)
%STATE_  The spec without rx_path, the text of the deck last written, and the engine's source.
    sp = t.spec;
    S = struct('txt', '');
    if isfield(sp, 'rx_path')
        if ~isempty(sp.rx_path), S.txt = fileread(sp.rx_path); end
        sp = rmfield(sp, 'rx_path');
    end
    S.spec = sp;
    S.fov  = macos.get_src_fov();
end

function id = id_(f)
%ID_  The identifier of the error F raises ('' when it raises none).
    id = '';
    try
        f();
    catch ME
        id = ME.identifier;
    end
end
