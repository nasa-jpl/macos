function export_d5_offaxis(outdir, mmroot, only)
%EXPORT_D5_OFFAXIS  Known answers for slice S8 of step D5 of the design port (the Telescope class's
%   check_clipping, set_offaxis with its clearance search, align_focal_plane, and build with 'check').
%   This export RUNS THE ENGINE.
%
%   export_d5_offaxis(OUTDIR, MMROOT) writes OUTDIR/d5_offaxis.mat (one variable REF, format v7, no machine
%   path).  MMROOT is the library's folder (app/mmacos of a macos checkout).  ONLY (optional): a cell of names.
%
%   A "state" is .spec (the object's spec without rx_path) and .txt (the deck the object last wrote).
%
%   REF.clip.(name): check_clipping on a telescope of d5_case.m, the calls in this order on ONE object:
%     .prep         what was done first, as text: '' nothing; 'pupil' = t.build(), t.add_pupil()
%     1. rep = t.check_clipping('quiet', true)                    .rep (struct array), .state
%     2. the text t.check_clipping() prints                      .printed
%     3. rep = t.check_clipping('noload', true, 'quiet', true, 'tol', 1e-3)    .rep_tol
%     4. the two fans check_clipping reads, taken again after it: macos.draw_rays('YZ', 0, nE) and ('XZ', 0, nE)
%                                                                 .byz .bxz (U, V, elt, nper, nray, plane)
%     5. t.build('', 'check', true): the identifier of the LAST warning ('' when none)    .check_warn
%
%   REF.off.(run): set_offaxis, on a telescope of d5_case.m, ONE call:
%     .base .clear .args      the telescope, the first argument (text or cell), the name-value arguments (cell)
%     .err                    '' or the identifier of the error raised
%     .warn                   the identifier of the LAST warning ('' when none)
%     .d                      what it returned
%     .state                  after the call
%     .rep                    t.check_clipping('quiet', true) after it
%     .w                      [W, M, rms] = t.wavefront() after that: .W .M .rms
%
%   REF.afp.(run): align_focal_plane, ONE call:
%     .base .prep .args       prep: '' nothing; 'pupil' = t.build(), t.add_pupil(); 'bias' = t.set_field_bias(20)
%     .err .warn              as above
%     .res                    what it returned
%     .state                  after the call
%     .w                      the wavefront after it
    run(fullfile(mmroot, 'mmacos_setup.m'));
    if nargin < 3, only = {}; end
    want = @(n) isempty(only) || any(strcmp(n, only));
    REF = struct('clip', struct(), 'off', struct(), 'afp', struct());

    clip = {
        'cass',              ''
        'cass_hole',         ''
        'tma_fp',            ''
        'tma_fold',          ''
        'tma_two_folds',     ''
        'tma_bias_decenter', ''
        'sz_tma',            ''
        'four_mirror',       ''
        'mersenne',          ''
        'tma',               'pupil'
        };
    for i = 1:size(clip, 1)
        nm = clip{i,1};  if ~isempty(clip{i,2}), nm = [nm '_' clip{i,2}]; end %#ok<AGROW>
        if ~want(nm), continue; end
        REF.clip.(nm) = clip_(clip{i,1}, clip{i,2});
        fprintf('export_d5_offaxis: clip %-22s ok = %s, check warning %s\n', nm, mat2str(double([REF.clip.(nm).rep.ok])), REF.clip.(nm).check_warn);
    end

    off = {
        's01_m2',        'tma_fp',   'M2',           {}
        's02_all',       'tma_fp',   'all',          {}
        's03_two',       'tma_fp',   {{'M2','M3'}},  {'margin', 0.1}
        's04_none',      'tma_fp',   'none',         {}
        's05_dist',      'tma_fp',   'none',         {'dist', 0.4}
        's06_dist_m2',   'tma_fp',   'M2',           {'dist', 0.9}
        's07_max',       'tma_fp',   'all',          {'max_dist', 0.3}
        's08_fold',      'tma_fold', 'all',          {}
        's09_four',      'four_mirror', 'all',       {}
        's10_cass',      'cass',     'M2',           {}
        's11_fp',        'tma_fp',   'FP',           {'margin', 0.02}
        's12_decentered','tma_bias_decenter', 'none', {}
        's13_ALL',       'tma_fp',   'ALL',          {'margin', 0}
        };
    for i = 1:size(off, 1)
        if ~want(off{i,1}), continue; end
        cl = off{i,3};  if iscell(cl) && numel(cl) == 1 && iscell(cl{1}), cl = cl{1}; end
        REF.off.(off{i,1}) = off_(off{i,2}, cl, off{i,4});
        R = REF.off.(off{i,1});
        if isempty(R.err)
            fprintf('export_d5_offaxis: off %-15s d = %.6f m, ok = %s, rms %.4e m, warn %s\n', off{i,1}, R.d, mat2str(double([R.rep.ok])), R.w.rms, R.warn);
        else
            fprintf('export_d5_offaxis: off %-15s ERROR %s\n', off{i,1}, R.err);
        end
    end

    afp = {
        'a01_default',   'tma_fp',            '',      {}
        'a02_grid2',     'tma_fp',            '',      {'grid', 2, 'span_arcmin', 0.5}
        'a03_grid3',     'tma_fp',            '',      {'grid', 3, 'span_arcmin', 2}
        'a04_fields',    'tma_fp',            '',      {'fields', [3e-4 0; 0 3e-4; -2e-4 -1e-4]}
        'a05_bias',      'tma_fp',            'bias',  {'grid', 2, 'span_arcmin', 0.5}
        'a06_bias_dec',  'tma_bias_decenter', '',      {}
        'a07_fold',      'tma_fold',          '',      {}
        'a08_cass',      'cass',              '',      {'span_arcmin', 1}
        'a09_sz',        'sz_tma',            '',      {}
        'a10_pupil',     'tma_fp',            'pupil', {}
        'a11_allow',     'tma_fp',            'pupil', {'allow_pupil', true}
        'a12_afocal',    'mersenne',          '',      {}
        'a13_one_field', 'tma_fp',            '',      {'fields', [3e-4 0]}
        'a14_collinear', 'tma_fp',            '',      {'fields', [1e-4 0; 2e-4 0; 3e-4 0]}
        'a15_hole',      'cass_hole',         '',      {}
        };
    for i = 1:size(afp, 1)
        if ~want(afp{i,1}), continue; end
        REF.afp.(afp{i,1}) = afp_(afp{i,2}, afp{i,3}, afp{i,4});
        R = REF.afp.(afp{i,1});
        if isempty(R.err)
            fprintf('export_d5_offaxis: afp %-14s tilt %.6f deg, defocus %.4e m, fit %.3e m, warn %s\n', afp{i,1}, R.res.tilt_deg, R.res.defocus_m, R.res.fit_rms_m, R.warn);
        else
            fprintf('export_d5_offaxis: afp %-14s ERROR %s\n', afp{i,1}, R.err);
        end
    end
    save(fullfile(outdir, 'd5_offaxis.mat'), 'REF', '-v7');
    fprintf('export_d5_offaxis: saved\n');
end

% =========================================================================
function R = clip_(base, prep)
    t = d5_case(base);
    R = struct('base', base, 'prep', prep);
    if strcmp(prep, 'pupil'), t.build();  t.add_pupil(); end
    R.rep     = t.check_clipping('quiet', true);
    R.state   = state_(t);
    R.printed = evalc('t.check_clipping();');
    R.rep_tol = t.check_clipping('noload', true, 'quiet', true, 'tol', 1e-3);
    nE = numel(t.spec.elt);
    R.byz = macos.draw_rays('YZ', 0, nE);
    R.bxz = macos.draw_rays('XZ', 0, nE);
    lastwarn('', '');
    t.build('', 'check', true);
    [~, R.check_warn] = lastwarn();
end

function R = off_(base, clear, args)
    t = d5_case(base);
    R = struct('base', base, 'clear', {clear}, 'args', {args}, 'err', '', 'warn', '');
    t.build();
    lastwarn('', '');
    try
        R.d = t.set_offaxis(clear, args{:});
    catch ME
        R.err = ME.identifier;
        return
    end
    [~, R.warn] = lastwarn();
    R.state = state_(t);
    R.rep   = t.check_clipping('quiet', true);
    [W, M, rms] = t.wavefront();
    R.w = struct('W', W, 'M', M, 'rms', rms);
end

function R = afp_(base, prep, args)
    t = d5_case(base);
    R = struct('base', base, 'prep', prep, 'args', {args}, 'err', '', 'warn', '');
    switch prep
        case ''
        case 'pupil', t.build();  t.add_pupil();
        case 'bias',  t.set_field_bias(20);
    end
    lastwarn('', '');
    try
        R.res = t.align_focal_plane(args{:});
    catch ME
        R.err = ME.identifier;
        return
    end
    [~, R.warn] = lastwarn();
    R.state = state_(t);
    [W, M, rms] = t.wavefront();
    R.w = struct('W', W, 'M', M, 'rms', rms);
end

function S = state_(t)
    sp = t.spec;
    S = struct('txt', '');
    if isfield(sp, 'rx_path')
        if ~isempty(sp.rx_path), S.txt = fileread(sp.rx_path); end
        sp = rmfield(sp, 'rx_path');
    end
    S.spec = sp;
end
