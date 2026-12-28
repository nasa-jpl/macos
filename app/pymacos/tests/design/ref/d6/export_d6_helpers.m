function export_d6_helpers(outdir, mmroot, only, part)
%EXPORT_D6_HELPERS  Known answers for the design-library functions the telescope templates call:
%   wfe_field_diag, aoi_report, packaging_report, fold_station_report, field_zone_lmon, design_report,
%   macos.pupil_quality, tma_conic_recipe, linear_astig_fold, confocal_start, confocal_fold.
%   This export RUNS THE ENGINE.
%
%   export_d6_helpers(OUTDIR, MMROOT) writes OUTDIR/d6_helpers.mat (one variable REF, format v7, no machine
%   path).  MMROOT is the library's folder (app/mmacos of a macos checkout).  ONLY (optional): a cell of the
%   names of the parts to run: 'rep_<telescope>', 'pup_<telescope>', 'recipe', 'fold', 'confocal'.
%   The telescopes are those of ref/d5/d5_case.m (add that folder to the path first).
%
%   A warning's text is in .printed without its links (they hold machine paths); the line numbers in its
%   stack are those of the library and of this file on the day of the run.
%   A "call" is a struct: .out (a cell: the outputs, made plain as in export_d5_template.m: a Telescope is a
%   struct class, spec), .printed (the text the call printed), .err (the error's identifier, '' if none),
%   .msg (its message); and, where the first output is a Telescope, .state (its state) and .w (its wavefront).
%   A part that stops on an error outside a call is REF.(part).fatal (the identifier) and .fatal_msg.
%   A "state" is .spec (the object's spec without rx_path) and .txt (the deck the object last wrote).
%   A "wavefront" is [W, M, rms] = t.wavefront(): .W .M .rms.
%
%   REF.F3 = [0 0; 3e-4 0; 0 -3e-4; -2e-4 2e-4] (rad); REF.ring = macos.design.field_ring(1.0,'units','arcmin').
%
%   REF.rep_<telescope>, for tma_fp, sz_tma, cass, tma_bias_decenter, tma_fold, four_mirror; t = d5_case(name),
%   t.build(), then these calls in this order on that ONE object (mir = the element numbers of its Reflectors):
%     .mir, .state0
%     .wfd       wfe_field_diag(t, F3)
%     .wfd_opt   wfe_field_diag(t, ring, 'lambda', 2e-6, 'quiet', true)
%     .state_wfd
%     .aoi       aoi_report(t)
%     .aoi_opt   aoi_report(t, 'fields', F3(2:end,:), 'limit_deg', 5, 'quiet', true)
%     .state_aoi
%     .pack      packaging_report(t)
%     .lz        field_zone_lmon(t, mir, F3(2:end,:))
%     .lz_foot   field_zone_lmon(t, mir(2), zeros(0,2), 'margin', 1)
%     .state_lz
%     .fold      fold_station_report(t)
%     .fold_m2   fold_station_report(t, 'mirror', 'M2', 'quiet', true, 'noload', true)
%     .fold_z    fold_station_report(t, 'z', Z, 'quiet', true), Z = .fold_zlist: three of the stations .fold
%                returned (the first, the middle, the last), each moved by +0.01 m; skipped if .fold failed
%                or returned no station
%     .fold_bad  fold_station_report(t, 'mirror', 'NoSuch', 'quiet', true)
%     .state_fold
%     .dr        design_report(t)                        (no pupil in the deck)
%     .align     t.align_focal_plane()
%     .dr_align  design_report(t, 'align', FA, 'rings_arcmin', [0.5 1], 'yardstick_m', 2e-6, 'dl_waves', 0.05,
%                'strehl', false, 'quiet', true), FA = .align's output; skipped if .align failed
%     .state_dr
%     .real      t.realize_apertures('quiet', true)
%     .pack_real packaging_report(t, 'quiet', true)
%     .state_end, .w_end (the wavefront at the end)
%
%   REF.pup_<telescope>, for tma_fp, sz_tma, tma_bias_decenter; t = d5_case(name), t.build(),
%   t.add_pupil(numel(t.spec.elt)), then:
%     .state0
%     .pq        macos.pupil_quality(numel(t.spec.elt)-1)
%     .pq_def    macos.pupil_quality()                    (the default element; prints again)
%     .pq_quiet  macos.pupil_quality(numel(t.spec.elt)-1, 'quiet', true)
%     .w_pq      the wavefront after
%     .dr        design_report(t)
%     .dr_file   design_report(t, 'rings_arcmin', [0.25 1], 'file', F, 'quiet', true); .dr_file_text = the text
%                of the file F it wrote
%     .state_end, .w_end
%
%   REF.recipe: .centered = [t, res] = tma_conic_recipe('model', 128, 'max_iters', 40);
%     .section = tma_conic_recipe('section', true, 'model', 128, 'max_iters', 40,
%     'fields', macos.design.field_ring(0.5, 'units', 'arcmin')); each a call, with .args.
%
%   REF.fold: linear_astig_fold on the layouts REF.fold.lay (a struct array), each with k = 1, 2, 3:
%     .res(i,k) a call ([tilt, info]).
%
%   REF.confocal: the layout .lay (the sz_tma template's) and options 'model_size', 128, 'grid_npts', 21:
%     .start        [t, info] = confocal_start(lay, opts{:})            (prints)
%     .start_opt    confocal_start(lay, opts{:}, 'modes', [3 4 5 9 10], 'field_arcmin', 2, 'zone_margin', 1.2,
%                   'max_iters', 30, 'quiet', true)
%     .fold         [tilt, info] = confocal_fold(lay, 2, opts{:}, 'max_steps', 4)
%     .fold_opt     confocal_fold(lay, 3, opts{:}, 'step_deg', 0.25, 'tol_waves', 0.05, 'max_steps', 2,
%                   'quiet', true)
%     .bad_two      confocal_start of a two-mirror layout (refused)
%     .bad_len      confocal_start with one spacing too many (refused)
    run(fullfile(mmroot, 'mmacos_setup.m'));
    if nargin < 3, only = {}; end
    if nargin >= 4 && part == 2
        part2_(outdir);
        return
    end
    F3   = [0 0; 3e-4 0; 0 -3e-4; -2e-4 2e-4];
    ring = macos.design.field_ring(1.0, 'units', 'arcmin');
    REF = struct();
    REF.F3 = F3;  REF.ring = ring;

    tels = {'tma_fp', 'sz_tma', 'cass', 'tma_bias_decenter', 'tma_fold', 'four_mirror'};
    for i = 1:numel(tels)
        key = ['rep_' tels{i}];
        if skip_(only, key), continue; end
        tic;
        try
            REF.(key) = reports_(tels{i}, F3, ring);
        catch ME
            REF.(key) = struct('fatal', ME.identifier, 'fatal_msg', ME.message);
            fprintf('export_d6_helpers: %s FATAL %s\n', key, ME.message);
        end
        fprintf('export_d6_helpers: %-24s %.0f s\n', key, toc);
    end

    tels = {'tma_fp', 'sz_tma', 'tma_bias_decenter'};
    for i = 1:numel(tels)
        key = ['pup_' tels{i}];
        if skip_(only, key), continue; end
        tic;
        try
            REF.(key) = pupil_(tels{i}, outdir);
        catch ME
            REF.(key) = struct('fatal', ME.identifier, 'fatal_msg', ME.message);
            fprintf('export_d6_helpers: %s FATAL %s\n', key, ME.message);
        end
        fprintf('export_d6_helpers: %-24s %.0f s\n', key, toc);
    end

    if ~skip_(only, 'recipe')
        tic;
        REF.recipe.centered = recipe_({'model', 128, 'max_iters', 40});
        REF.recipe.section  = recipe_({'section', true, 'model', 128, 'max_iters', 40, ...
                                       'fields', macos.design.field_ring(0.5, 'units', 'arcmin')});
        fprintf('export_d6_helpers: %-24s %.0f s\n', 'recipe', toc);
    end

    lay_sz = struct('D', 8.0, 'wavelength', 1e-6, 'R', [51.534, 8.871, 6.0], 'spacing', [22.0, 31.0], ...
                    'tilt_deg', [-7.2, 7.06, -4.0], 'convex', [false true false]);
    if ~skip_(only, 'fold')
        lays = lay_sz;
        lays(2) = lay_sz;  lays(2).R(3) = 3.0;  lays(2).spacing(2) = 28.0;  lays(2).tilt_deg = [-7.2, 8.46, 12.0];
        lays(3) = lay_sz;  lays(3).convex = [false false false];  lays(3).tilt_deg = [5.0, -3.0, 2.0];
        lays(4) = struct('D', 1.0, 'wavelength', 0.5e-6, 'R', [8.0 2.0 4.0 0.8], 'spacing', [3.0 4.5 2.6], ...
                         'tilt_deg', [-5 6 -4 3], 'convex', [false true false false]);
        REF.fold.lay = lays;
        for a = 1:numel(lays)
            for k = 1:3
                l = lays(a);
                REF.fold.res(a, k) = rec_(@() linear_astig_fold(l, k), 2);
            end
        end
        fprintf('export_d6_helpers: %-24s done\n', 'fold');
    end

    if ~skip_(only, 'confocal')
        tic;
        C = struct();
        C.lay = lay_sz;
        o = {'model_size', 128, 'grid_npts', 21};
        C.start = rec_(@() confocal_start(lay_sz, o{:}), 2);
        C.start_opt = rec_(@() confocal_start(lay_sz, o{:}, 'modes', [3 4 5 9 10], 'field_arcmin', 2, ...
                                              'zone_margin', 1.2, 'max_iters', 30, 'quiet', true), 2);
        C.fold = rec_(@() confocal_fold(lay_sz, 2, o{:}, 'max_steps', 4), 2);
        C.fold_opt = rec_(@() confocal_fold(lay_sz, 3, o{:}, 'step_deg', 0.25, 'tol_waves', 0.05, ...
                                            'max_steps', 2, 'quiet', true), 2);
        l2 = lay_sz;  l2.R = l2.R(1:2);  l2.spacing = l2.spacing(1);  l2.tilt_deg = l2.tilt_deg(1:2);  l2.convex = l2.convex(1:2);
        C.bad_two = rec_(@() confocal_start(l2, o{:}, 'quiet', true), 2);
        l3 = lay_sz;  l3.spacing = [22.0 31.0 5.0];
        C.bad_len = rec_(@() confocal_start(l3, o{:}, 'quiet', true), 2);
        REF.confocal = C;
        fprintf('export_d6_helpers: %-24s %.0f s\n', 'confocal', toc);
    end

    save(fullfile(outdir, 'd6_helpers.mat'), 'REF', '-v7');
    fprintf('export_d6_helpers: %d entries saved\n', numel(fieldnames(REF)));
end

function part2_(outdir)
%PART2_  export_d6_helpers(OUTDIR, MMROOT, {}, 2) writes OUTDIR/d6_helpers2.mat: branches part 1 does not reach
%   (found by the reviews of the ports).  REF, every entry a "call" as in part 1:
%     .lay8                  the sz_tma template's layout with tilt_deg(2) = 8 (off the confocal fold)
%     .fold_secant           [tilt, info] = confocal_fold(lay8, 2, o{:}, 'max_steps', 4)   o = model_size 128, grid_npts 21
%     .fold_secant_q         confocal_fold(lay8, 2, o{:}, 'max_steps', 3, 'step_deg', 0.25, 'tol_waves', 0.002, 'quiet', true)
%     .fold_cap              confocal_fold(lay8, 2, o{:}, 'max_steps', 1, 'quiet', true)     (stops at the cap; .warn)
%     .dr_afocal             design_report(t) for d5_case('mersenne') built (no focal plane)
%     .dr_lost               design_report(t, 'rings_arcmin', [0.5 40]) for tma_fp built, with a pupil added
%                            (the outer ring's fields are lost)
%     .wfd_lost              wfe_field_diag(t, [0 0; 0 0.02; 3e-4 0]) for tma_fp built (the second field is lost)
%     .aoi_tight             aoi_report(t, 'limit_deg', 0.5) for tma_fold built (rows over the limit)
%     .fold_overlap          fold_station_report(t, 'z', [50 60], 'quiet', true) for tma_fp built
%     .fold_nodaylight       fold_station_report(t, 'mirror', 'M3') for d5_case('tma') built (no field bias: the
%                            legs ride the same axis)
%     .pack_afocal           packaging_report(t) for mersenne built
%   Each call also has .warn: the identifier of the last warning raised during it ('' if none).
    lay8 = struct('D', 8.0, 'wavelength', 1e-6, 'R', [51.534, 8.871, 6.0], 'spacing', [22.0, 31.0], ...
                  'tilt_deg', [-7.2, 8.0, -4.0], 'convex', [false true false]);
    o = {'model_size', 128, 'grid_npts', 21};
    REF = struct();
    REF.lay8 = lay8;
    REF.fold_secant   = recw_(@() confocal_fold(lay8, 2, o{:}, 'max_steps', 4), 2);
    REF.fold_secant_q = recw_(@() confocal_fold(lay8, 2, o{:}, 'max_steps', 3, 'step_deg', 0.25, 'tol_waves', 0.002, 'quiet', true), 2);
    REF.fold_cap      = recw_(@() confocal_fold(lay8, 2, o{:}, 'max_steps', 1, 'quiet', true), 2);
    fprintf('export_d6_helpers: part 2, folds done\n');
    t = d5_case('mersenne');  t.build();
    REF.dr_afocal   = recw_(@() design_report(t), 1);
    REF.pack_afocal = recw_(@() packaging_report(t), 1);
    t = d5_case('tma_fp');  t.build();
    REF.wfd_lost     = recw_(@() wfe_field_diag(t, [0 0; 0 0.02; 3e-4 0]), 1);
    REF.fold_overlap = recw_(@() fold_station_report(t, 'z', [50 60], 'quiet', true), 1);
    t.add_pupil(numel(t.spec.elt));
    REF.dr_lost = recw_(@() design_report(t, 'rings_arcmin', [0.5 40]), 1);
    t = d5_case('tma_fold');  t.build();
    REF.aoi_tight = recw_(@() aoi_report(t, 'limit_deg', 0.5), 1);
    t = d5_case('tma');  t.build();
    REF.fold_nodaylight = recw_(@() fold_station_report(t, 'mirror', 'M3'), 1);
    save(fullfile(outdir, 'd6_helpers2.mat'), 'REF', '-v7');
    fprintf('export_d6_helpers: part 2, %d entries saved\n', numel(fieldnames(REF)));
end

function R = recw_(f, nout)
    lastwarn('', '');
    R = rec_(f, nout);
    [~, id] = lastwarn();
    R.warn = id;
end

function tf = skip_(only, key)
    tf = ~isempty(only) && ~any(strcmp(key, only));
end

function R = reports_(name, F3, ring)
    t = d5_case(name);  t.build();
    R = struct();
    R.mir = find(strcmp({t.spec.elt.kind}, 'Reflector'));
    mir = R.mir;
    R.state0    = state_(t);
    R.wfd       = rec_(@() wfe_field_diag(t, F3), 1);
    R.wfd_opt   = rec_(@() wfe_field_diag(t, ring, 'lambda', 2e-6, 'quiet', true), 1);
    R.state_wfd = state_(t);
    R.aoi       = rec_(@() aoi_report(t), 1);
    R.aoi_opt   = rec_(@() aoi_report(t, 'fields', F3(2:end,:), 'limit_deg', 5, 'quiet', true), 1);
    R.state_aoi = state_(t);
    R.pack      = rec_(@() packaging_report(t), 1);
    R.lz        = rec_(@() field_zone_lmon(t, mir, F3(2:end,:)), 1);
    R.lz_foot   = rec_(@() field_zone_lmon(t, mir(2), zeros(0,2), 'margin', 1), 1);
    R.state_lz  = state_(t);
    R.fold      = rec_(@() fold_station_report(t), 1);
    R.fold_m2   = rec_(@() fold_station_report(t, 'mirror', 'M2', 'quiet', true, 'noload', true), 1);
    R.fold_zlist = [];
    if isempty(R.fold.err) && isstruct(R.fold.out{1}) && isfield(R.fold.out{1}, 'z')
        zs = [R.fold.out{1}.z];
        R.fold_zlist = zs(unique([1, ceil(numel(zs)/2), numel(zs)])) + 0.01;
        Z = R.fold_zlist;
        R.fold_z = rec_(@() fold_station_report(t, 'z', Z, 'quiet', true), 1);
    end
    R.fold_bad   = rec_(@() fold_station_report(t, 'mirror', 'NoSuch', 'quiet', true), 1);
    R.state_fold = state_(t);
    R.dr        = rec_(@() design_report(t), 1);
    R.align     = rec_(@() t.align_focal_plane(), 1);
    if isempty(R.align.err)
        fa = t_align_again_(R.align);
        R.dr_align = rec_(@() design_report(t, 'align', fa, 'rings_arcmin', [0.5 1], 'yardstick_m', 2e-6, ...
                                            'dl_waves', 0.05, 'strehl', false, 'quiet', true), 1);
    end
    R.state_dr  = state_(t);
    R.real      = rec_(@() t.realize_apertures('quiet', true), 1);
    R.pack_real = rec_(@() packaging_report(t, 'quiet', true), 1);
    R.state_end = state_(t);
    R.w_end     = wf_try_(t);
end

function fa = t_align_again_(call)
%T_ALIGN_AGAIN_  The align_focal_plane result as design_report takes it: the call's first output (already
%   plain: it holds numbers and text only).
    fa = call.out{1};
end

function R = pupil_(name, outdir)
    t = d5_case(name);  t.build();
    t.add_pupil(numel(t.spec.elt));
    R = struct();
    R.state0   = state_(t);
    n = numel(t.spec.elt) - 1;
    R.ep_elt   = n;
    R.pq       = rec_(@() macos.pupil_quality(n), 1);
    R.pq_def   = rec_(@() macos.pupil_quality(), 1);
    R.pq_quiet = rec_(@() macos.pupil_quality(n, 'quiet', true), 1);
    R.w_pq     = wf_try_(t);
    R.dr       = rec_(@() design_report(t), 1);
    f = fullfile(outdir, ['dr_' name '.txt']);
    if exist(f, 'file'), delete(f); end
    R.dr_file  = rec_(@() design_report(t, 'rings_arcmin', [0.25 1], 'file', f, 'quiet', true), 1);
    R.dr_file_text = '';
    if exist(f, 'file'), R.dr_file_text = fileread(f); end
    R.state_end = state_(t);
    R.w_end     = wf_try_(t);
end

function R = recipe_(args)
    R = rec_(@() tma_conic_recipe(args{:}), 2);
    R.args = plain_(args);
end

function R = rec_(f, nout)
%REC_  One call: its outputs made plain, what it printed, and its error's identifier.
    R = struct('out', {{}}, 'printed', '', 'err', '', 'msg', '', 'state', [], 'w', []);
    out = cell(1, nout);
    try
        R.printed = evalc('[out{1:nout}] = f();');
        % a warning's stack is printed with links that hold the files' paths: keep the words, drop the links
        R.printed = regexprep(R.printed, '<a href="[^"]*"[^>]*>|</a>', '');
        R.out = plain_(out);
        if isa(out{1}, 'macos.design.Telescope')
            R.state = state_(out{1});
            R.w = wf_try_(out{1});
        end
    catch ME
        R.err = ME.identifier;
        R.msg = ME.message;
    end
end

function S = wf_try_(t)
    S = struct('W', [], 'M', [], 'rms', NaN, 'err', '');
    try
        [W, M, rms] = t.wavefront();
        S.W = W;  S.M = M;  S.rms = rms;
    catch ME
        S.err = ME.identifier;
    end
end

function S = state_(t)
    sp = t.spec;
    S = struct('txt', '');
    if isfield(sp, 'rx_path')
        if ~isempty(sp.rx_path) && exist(sp.rx_path, 'file'), S.txt = fileread(sp.rx_path); end
        sp = rmfield(sp, 'rx_path');
    end
    S.spec = sp;
end

function p = plain_(v)
%PLAIN_  A value as numbers, text, cells and structs only (see export_d5_template.m).
    if isa(v, 'macos.design.Telescope')
        sp = v.spec;
        if isfield(sp, 'rx_path'), sp = rmfield(sp, 'rx_path'); end
        p = struct('class', 'Telescope', 'spec', sp);
    elseif ischar(v)
        p = v;
    elseif isnumeric(v) || islogical(v)
        if issparse(v), v = full(v); end
        p = v;
    elseif isstring(v)
        if isscalar(v), p = char(v); else, p = cellstr(v); end
    elseif iscell(v)
        p = cell(size(v));
        for k = 1:numel(v), p{k} = plain_(v{k}); end
    elseif isstruct(v)
        f = fieldnames(v);
        if isempty(f) || isempty(v)
            p = struct();
            p.xx_empty_struct = [size(v), numel(f)];
            return
        end
        p = v;
        for k = 1:numel(v)
            for j = 1:numel(f)
                if strcmp(f{j}, 'rx_path')
                    p(k).(f{j}) = '';
                else
                    p(k).(f{j}) = plain_(v(k).(f{j}));
                end
            end
        end
    elseif isa(v, 'function_handle')
        p = func2str(v);
    else
        p = ['<' class(v) '>'];
    end
end
