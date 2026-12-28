function export_d5_optimize(outdir, mmroot, only)
%EXPORT_D5_OPTIMIZE  Known answers for slice S6 of step D5 of the design port (the Telescope class's `optimize`,
%   the engine's own optimizer CALIB, with hold_image_, chief_at_detector_, image_moved_, enclosing_radius_).
%   This export RUNS THE ENGINE (each case at its own model size).
%
%   export_d5_optimize(OUTDIR, MMROOT) writes OUTDIR/d5_optimize.mat (one variable REF, format v7, no machine
%   path).  MMROOT is the library's folder (app/mmacos of a macos checkout).  ONLY (optional) is a cell of run
%   names, to make a few of them.
%
%   REF.(run), one telescope of d5_case.m and ONE call of optimize on it:
%     .base        the name of the telescope in d5_case.m
%     .prep        what was done to the new object before the solve, as text ('' = nothing):
%                  'build' = t.build(); 'bias2' = t.set_field_bias(2.0), t.build(); 'pupil' = t.build(), t.add_pupil()
%     .args        the name-value arguments of optimize, a cell (names and values in order)
%     .args_note   where an argument was made from a trace of the telescope, how (text)
%     .err         '' or the identifier of the error optimize raised (then only .before is stored besides)
%     .before      state before the call (after .prep): .spec (without rx_path), .txt (the deck last written, ''
%                  when none), .fov (macos.get_src_fov(), [] when no deck is loaded)
%     .res         what optimize returned
%     .warn        the identifier of the LAST warning raised during the call ('' when none)
%     .opt_txt     the text of the deck optimize wrote for the solve (the one with the optimizer's block)
%     .after       state after the call: .spec, .txt, .fov
%     .w           [W, M, rms] = t.wavefront() after the solve: .W .M .rms
%     .T           t.image_points([0 0; 0 4e-4]) after the solve
%
%   REF.errors: a struct array .args (cell) .id: calls of optimize on 'tma_fp' (after t.build()) that are refused,
%   and the identifier of each refusal.
    run(fullfile(mmroot, 'mmacos_setup.m'));
    f   = [0, deg2rad(2.4/60)];
    crs = [0 0; 3e-4 0; -3e-4 0; 0 3e-4; 0 -3e-4];
    perM = [0 0 0 0 0 0 0 1; 1 0 0 0 1 0 0 1; 1 0 0 0 1 0 0 1];
    %        run            base                 prep      args
    runs = {
        'o01_default',     'tma_fp',            '',       {'fields_arcmin',[1.2 2.4], 'max_iters',60}
        'o02_cass',        'cass',              '',       {'fields_arcmin',[0.5 1.0], 'max_iters',150}
        'o03_cross',       'tma_fp',            '',       {'fields',crs, 'weights',[2 1 1 1 1], 'tol',1e-13, 'max_iters',20}
        'o04_per_elt',     'tma',               'bias2',  {'fields_arcmin',[1 2], 'max_iters',30, 'dofs',perM}
        'o05_elts',        'tma_fp',            'build',  {'fields_arcmin',[0.5 1.0], 'dofs',[0 0 0 0 0 0 0 1], 'elts',[1 3], 'max_iters',40}
        'o06_free',        'tma_fp',            '',       {'fields',f, 'dofs',[0 0 0 0 0 0 1 1], 'elts',[2 3], 'max_iters',25, 'hold_image',false}
        'o07_held',        'tma_fp',            '',       {'fields',f, 'dofs',[0 0 0 0 0 0 1 1], 'elts',[2 3], 'max_iters',25}
        'o08_held_true',   'tma_fp',            '',       {'fields',f, 'dofs',[0 0 0 0 0 0 1 1], 'elts',[2 3], 'max_iters',25, 'hold_image',true}
        'o09_targets',     'tma_fp',            'build',  {'fields',f, 'dofs',[0 0 0 0 0 0 1 1], 'elts',[2 3], 'max_iters',25, 'beam_pos_fov','IMAGE_POINTS', 'beam_wt',100}
        'o10_fpa',         'tma_fp',            '',       {'fields',f, 'max_iters',3, 'fpa_dofs',[0 0 0 0 0 1 0 0]}
        'o11_beam_dir',    'tma_fp',            'build',  {'fields_arcmin',1, 'elts',3, 'dofs',[1 1 0 0 0 0 0 0], 'max_iters',40, 'beam_dir','CHIEF_8DEG', 'hold_image',false}
        'o12_asph',        'tma_fp',            '',       {'fields_arcmin',[3 6], 'asph_elts',1, 'asph_terms',[1 2], 'max_iters',20}
        'o13_bias_dec',    'tma_bias_decenter', '',       {'fields_arcmin',[1.2 2.4], 'max_iters',20}
        'o14_own_pupil',   'tma_fp',            'pupil',  {'fields_arcmin',[1.2 2.4], 'max_iters',60}
        'o15_afocal',      'mersenne',          '',       {'fields_arcmin',[1.2 2.4], 'max_iters',20}
        'o16_hole',        'cass_hole',         '',       {'fields_arcmin',[0.5 1.0], 'max_iters',20}
        'o17_fold',        'tma_fold',          '',       {'fields_arcmin',[1.2 2.4], 'max_iters',20}
        'o18_far',         'sz_tma',            '',       {'fields_arcmin',[1.2 2.4], 'max_iters',10}
        'o19_scale',       'tma_fp',            'build',  {'fields',f, 'dofs',[0 0 0 0 0 0 1 0], 'elts',[2 3], 'beam_pos_fov','IMAGE_POINTS_115', 'beam_wt',100, 'max_iters',40}
        'o20_one_field',   'tma_fp',            '',       {'fields_arcmin',[], 'max_iters',10}
        };
    REF = struct();
    for i = 1:size(runs, 1)
        if nargin >= 3 && ~isempty(only) && ~any(strcmp(runs{i,1}, only)), continue; end
        REF.(runs{i,1}) = run_(runs{i,2}, runs{i,3}, runs{i,4});
        R = REF.(runs{i,1});
        if isempty(R.err)
            fprintf('export_d5_optimize: %-14s %-9s %2d iterations, wfe %s -> %s nm, warn %s\n', runs{i,1}, ...
                    R.res.stop, R.res.n_iter, mat2str(round(1e9*R.res.wfe_before, 3)), mat2str(round(1e9*R.res.wfe_after, 3)), R.warn);
        else
            fprintf('export_d5_optimize: %-14s ERROR %s\n', runs{i,1}, R.err);
        end
    end

    if nargin < 3 || isempty(only)
        T2 = zeros(3, 2);
        bad = {
            {'dofs', [0 0 0 0 0 0 0 2]}
            {'engine', 'fmincon'}
            {'elts', 99, 'max_iters', 10}
            {'dofs', ones(2, 8), 'max_iters', 10}
            {'weights', [1 1], 'max_iters', 2}
            {'fpa_dofs', [0 0 0 0 0 1 0 0; 0 0 0 0 0 1 0 0], 'max_iters', 2}
            {'fpa_dofs', [0 0 0 0 0 1 1 0], 'max_iters', 2}
            {'fields_arcmin', 30, 'asph_elts', 4, 'max_iters', 5}
            {'fields_arcmin', 30, 'asph_elts', 1, 'asph_terms', 10, 'max_iters', 5}
            {'fields_arcmin', 1, 'beam_dir', [0; 0; 0], 'max_iters', 2}
            {'fields_arcmin', 1, 'beam_dir', [0 0; 0 0; 1 1], 'max_iters', 2}
            {'fields', f, 'hold_image', true, 'beam_pos_fov', T2}
            {'fields', f, 'hold_image', true, 'fpa_dofs', [0 0 0 0 0 1 0 0]}
            {'fields_arcmin', [1 2], 'beam_pos_fov', T2, 'max_iters', 2}
            {'max_iters', 0}
            {'tol', -1}
            };
        E = struct('args', {}, 'id', {});
        for i = 1:numel(bad)
            t = d5_case('tma_fp');  t.build();
            id = '';
            try
                t.optimize(bad{i}{:});
            catch ME
                id = ME.identifier;
            end
            E(end+1) = struct('args', {bad{i}}, 'id', id); %#ok<AGROW>
            fprintf('export_d5_optimize: refused %2d: %s\n', i, id);
        end
        REF.errors = E;
    end
    save(fullfile(outdir, 'd5_optimize.mat'), 'REF', '-v7');
    fprintf('export_d5_optimize: %d entries saved\n', numel(fieldnames(REF)));
end

% =========================================================================
function R = run_(base, prep, args)
    t = d5_case(base);
    R = struct('base', base, 'prep', prep, 'args_note', '', 'err', '');
    switch prep
        case ''
        case 'build', t.build();
        case 'bias2', t.set_field_bias(2.0);  t.build();
        case 'pupil', t.build();  t.add_pupil();
        otherwise, error('export_d5_optimize:prep', 'unknown prep %s', prep);
    end
    % arguments made from a trace of the telescope as it stands
    for j = 2:2:numel(args)
        if ischar(args{j}) && strcmp(args{j}, 'IMAGE_POINTS')
            args{j} = t.image_points([0 0; 0, deg2rad(2.4/60)]);
            R.args_note = 'beam_pos_fov = t.image_points([0 0; 0 deg2rad(2.4/60)]) of the telescope before the solve';
        elseif ischar(args{j}) && strcmp(args{j}, 'IMAGE_POINTS_115')
            P = t.image_points([0 0; 0, deg2rad(2.4/60)]);
            args{j} = [P(:,1), P(:,1) + 1.15*(P(:,2) - P(:,1))];
            R.args_note = 'beam_pos_fov = [c, c + 1.15*(p - c)], c and p the columns of t.image_points([0 0; 0 deg2rad(2.4/60)]) before the solve';
        elseif ischar(args{j}) && strcmp(args{j}, 'CHIEF_8DEG')
            nE = numel(t.spec.elt);
            s = macos.trace(nE);  ri = macos.get_ray_info(s.nRays);
            u = ri.dir(:,1) / norm(ri.dir(:,1));
            e = [1; 0; 0] - u(1)*u;  e = e / norm(e);
            args{j} = cosd(8)*u + sind(8)*e;
            R.args_note = 'beam_dir = cosd(8)*u + sind(8)*e, u the unit direction of ray 1 at the last element (trace of the built telescope), e = unit([1;0;0] - u(1)*u)';
        end
    end
    R.args   = args;
    R.before = state_(t);
    if isempty(prep), R.before.fov = []; end      % no deck of THIS telescope is loaded yet
    known = tempdecks_();
    lastwarn('', '');
    try
        res = t.optimize(args{:});
    catch ME
        R.err = ME.identifier;
        return
    end
    [~, R.warn] = lastwarn();
    R.res     = res;
    R.opt_txt = optdeck_(known);
    R.after   = state_(t);
    [W, M, rms] = t.wavefront();
    R.w = struct('W', W, 'M', M, 'rms', rms);
    R.T = t.image_points([0 0; 0 4e-4]);
end

function S = state_(t)
%STATE_  The spec without rx_path, the text of the deck last written, and the engine's source.
    sp = t.spec;
    S = struct('txt', '', 'fov', []);
    if isfield(sp, 'rx_path')
        if ~isempty(sp.rx_path), S.txt = fileread(sp.rx_path); end
        sp = rmfield(sp, 'rx_path');
    end
    S.spec = sp;
    if macos.has_rx(), S.fov = macos.get_src_fov(); end
end

function names = tempdecks_()
    d = dir(fullfile(tempdir, '*.in'));
    names = {d.name};
end

function txt = optdeck_(known)
%OPTDECK_  The deck with the optimizer's block among the temporary decks written since KNOWN was listed.
    d = dir(fullfile(tempdir, '*.in'));
    txt = '';
    for i = 1:numel(d)
        if any(strcmp(d(i).name, known)), continue; end
        s = fileread(fullfile(tempdir, d(i).name));
        if contains(s, 'OptTarget')
            if ~isempty(txt), error('export_d5_optimize:twoDecks', 'more than one new deck has the optimizer''s block'); end
            txt = s;
        end
    end
end
