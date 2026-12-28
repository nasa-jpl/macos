function export_d5_freeform(outdir, mmroot, only)
%EXPORT_D5_FREEFORM  Known answers for slice S7 of step D5 of the design port (the Telescope class's
%   set_freeform, optimize_freeform (the engine's optimizer CALIB on Zernike coefficients) and optimize_aspheres
%   (MATLAB's fminsearch on even asphere terms)).  This export RUNS THE ENGINE.
%
%   export_d5_freeform(OUTDIR, MMROOT) writes OUTDIR/d5_freeform.mat (one variable REF, format v7, no machine
%   path).  MMROOT is the library's folder (app/mmacos of a macos checkout).  ONLY (optional): a cell of run names.
%
%   REF.(run) for the runs f01 .. (optimize_freeform) and a01 .. (optimize_aspheres), one telescope of d5_case.m
%   and ONE call on it:
%     .base .prep     the telescope's name in d5_case.m; what was done to the new object first, as text:
%                     '' nothing; 'build' = t.build(); 'seed' = t.build('', 'validate', false),
%                     t.set_freeform(2, [5 6], [1e-8 0], 'lmon', 0.31)
%     .method         'optimize_freeform' or 'optimize_aspheres'
%     .elts .args     the first argument and the name-value arguments (a cell)
%     .args_note      where an argument was made from a trace of the telescope, how (text)
%     .err            '' or the identifier of the error raised (then only .before is stored besides)
%     .before         .spec (without rx_path) and .txt (the deck last written, '' when none) before the call
%     .res            what the method returned
%     .warn           the identifier of the LAST warning raised during the call ('' when none)
%     .opt_txt        optimize_freeform only: the deck written for the solve (the one with the optimizer's block)
%     .n_decks        optimize_aspheres only: the number of decks written during the call (one per evaluation
%                     of the merit that was inside the bound, and those of the pupil's set-up and removal)
%     .after          .spec, .txt after the call
%     .w              [W, M, rms] = t.wavefront() after the call: .W .M .rms
%
%   REF.errors: struct array .method .elts .args .id: calls on 'tma_fp' (after t.build()) that are refused.
%   REF.set_freeform_errors: struct array .args (cell: elt, modes, coef, ...) .id, on 'tma_fp' after t.build().
%
%   REF.nm: MATLAB's fminsearch itself, with no telescope, for the Python Nelder-Mead of optimize_aspheres:
%   a struct array, one entry per (function, start, options):
%     .fun            the function's name: 'rosen' 100*(x2-x1^2)^2+(1-x1)^2; 'quad6' sum over i of i*(x_i-0.1*i)^2
%                     (six variables); 'bound3' as quad over three variables but 1e3 where any |x_i| > 0.25;
%                     'step2' floor(10*x1)^2 + floor(10*x2)^2 + 0.01*((x1-0.3)^2 + (x2+0.2)^2) (flat terraces);
%                     'mck' McKinnon's function with tau 2, theta 6, phi 60
%     .x0             the start
%     .opt            .MaxFunEvals .MaxIter .TolFun .TolX as given to optimset
%     .x .fval .exitflag .iterations .funcCount     what fminsearch returned
%     .hist           one row per call of the output function with state 'iter': .iteration .funccount .fval
%                     .procedure (text) .x (the best point, a row)
    run(fullfile(mmroot, 'mmacos_setup.m'));
    f   = [0, deg2rad(2.4/60)];
    crs = [0 0; 3e-4 0; -3e-4 0; 0 3e-4; 0 -3e-4];
    %        run               base                 prep     method                elts     args
    runs = {
        'f01_m3',          'tma_fp',            '',      'optimize_freeform',  3,       {'modes',[5 6], 'fields_arcmin',[1.2 2.4], 'max_iters',3}
        'f02_two',         'tma_fp',            '',      'optimize_freeform',  [2 3],   {'modes',[5 6 7 8], 'fields_arcmin',[2 4], 'max_iters',20, 'lmon',[0.2 0.3]}
        'f03_default',     'tma_fp',            'build', 'optimize_freeform',  3,       {}
        'f04_seed',        'tma_fp',            'seed',  'optimize_freeform',  2,       {'modes',[5 6 7], 'max_iters',5}
        'f05_dir',         'tma_fp',            'build', 'optimize_freeform',  3,       {'modes',[5 6 7 8], 'fields_arcmin',1, 'max_iters',10, 'beam_dir','CHIEF', 'hold_image',false}
        'f06_targets',     'tma_fp',            'build', 'optimize_freeform',  [2 3],   {'modes',[5 6 7 8], 'fields',f, 'max_iters',10, 'beam_pos_fov','IMAGE_POINTS', 'beam_wt',10}
        'f07_repeat',      'tma_fp',            '',      'optimize_freeform',  [3 3 2], {'modes',[5 6], 'max_iters',5, 'lmon',[0.25 0.9 0.2]}
        'f08_afocal',      'mersenne',          '',      'optimize_freeform',  1,       {'modes',[5 6 7 8], 'fields_arcmin',[1.2 2.4], 'max_iters',5}
        'f09_cross',       'tma_fp',            '',      'optimize_freeform',  [1 2 3], {'modes',[4 5 6 7 8 9 10 11], 'fields',crs, 'weights',[2 1 1 1 1], 'max_iters',10, 'type','Fringe'}
        'f10_bias_dec',    'tma_bias_decenter', '',      'optimize_freeform',  3,       {'modes',[5 6 7 8], 'fields_arcmin',[1.2 2.4], 'max_iters',10}
        'f11_far',         'sz_tma',            '',      'optimize_freeform',  [1 2 3], {'modes',[4 5 6 7 8 9 10 11], 'fields_arcmin',[1.2 2.4], 'max_iters',10, 'type','BornWolf'}
        'f12_free',        'tma_fp',            '',      'optimize_freeform',  3,       {'modes',[5 6 7 8], 'fields_arcmin',[2 4], 'max_iters',20, 'hold_image',false}
        'f13_cass',        'cass',              '',      'optimize_freeform',  2,       {'modes',[5 6 7 8], 'fields_arcmin',[2 4], 'max_iters',10}
        'a01_m1',          'tma_fp',            '',      'optimize_aspheres',  1,       {'nterms',2, 'max_evals',60}
        'a02_two',         'tma_fp',            '',      'optimize_aspheres',  [1 3],   {'nterms',3, 'max_evals',40}
        'a03_cass',        'cass',              '',      'optimize_aspheres',  2,       {'nterms',1, 'max_evals',30}
        'a04_default',     'four_mirror',       '',      'optimize_aspheres',  2,       {}
        'a05_own_pupil',   'tma_fp',            'pupil', 'optimize_aspheres',  3,       {'nterms',2, 'max_evals',25, 'xmax',0.5}
        };
    REF = struct();
    for i = 1:size(runs, 1)
        if nargin >= 3 && ~isempty(only) && ~any(strcmp(runs{i,1}, only)), continue; end
        R = run_(runs{i,2}, runs{i,3}, runs{i,4}, runs{i,5}, runs{i,6});
        REF.(runs{i,1}) = R;
        if ~isempty(R.err)
            fprintf('export_d5_freeform: %-14s ERROR %s\n', runs{i,1}, R.err);
        elseif strcmp(R.method, 'optimize_freeform')
            fprintf('export_d5_freeform: %-14s %-9s %2d iterations, wfe %s -> %s nm, warn %s\n', runs{i,1}, ...
                    R.res.stop, R.res.n_iter, mat2str(round(1e9*R.res.wfe_before, 3)), mat2str(round(1e9*R.res.wfe_after, 3)), R.warn);
        else
            fprintf('export_d5_freeform: %-14s %.6f -> %.6f waves, %d decks\n', runs{i,1}, R.res.wfe_before, R.res.wfe_after, R.n_decks);
        end
    end

    if nargin < 3 || isempty(only)
        bad = {
            'optimize_freeform', [2 3], {'lmon', [0.1 0.2 0.3]}
            'optimize_freeform', 4,     {}
            'optimize_freeform', 9,     {}
            'optimize_freeform', 3,     {'weights', [1 1]}
            'optimize_freeform', 3,     {'fields_arcmin', [1 2], 'beam_pos_fov', zeros(3, 2), 'max_iters', 2}
            'optimize_freeform', 3,     {'fields_arcmin', 1, 'beam_dir', [0; 0; 0], 'max_iters', 2}
            'optimize_freeform', 3,     {'fields_arcmin', 1, 'beam_dir', [0 0; 0 0; 1 1], 'max_iters', 2}
            'optimize_freeform', 3,     {'fields', f, 'hold_image', true, 'beam_pos_fov', zeros(3, 2)}
            'optimize_freeform', 0,     {}
            'optimize_freeform', 2.5,   {}
            };
        E = struct('method', {}, 'elts', {}, 'args', {}, 'id', {});
        for i = 1:size(bad, 1)
            t = d5_case('tma_fp');  t.build();
            id = '';
            try
                t.(bad{i,1})(bad{i,2}, bad{i,3}{:});
            catch ME
                id = ME.identifier;
            end
            E(end+1) = struct('method', bad{i,1}, 'elts', bad{i,2}, 'args', {bad{i,3}}, 'id', id); %#ok<AGROW>
            fprintf('export_d5_freeform: refused %2d: %s\n', i, id);
        end
        REF.errors = E;

        badsf = {
            {2, [5 6], [1e-8 0 0]}
            {9, [5 6]}
            {4, [5 6]}
            {0, [5 6]}
            {2, [5.5 6]}
            {2, [0 6]}
            };
        E = struct('args', {}, 'id', {});
        for i = 1:numel(badsf)
            t = d5_case('tma_fp');  t.build();
            id = '';
            try
                t.set_freeform(badsf{i}{:});
            catch ME
                id = ME.identifier;
            end
            E(end+1) = struct('args', {badsf{i}}, 'id', id); %#ok<AGROW>
            fprintf('export_d5_freeform: set_freeform refused %d: %s\n', i, id);
        end
        REF.set_freeform_errors = E;

        REF.nm = nm_();
    end
    save(fullfile(outdir, 'd5_freeform.mat'), 'REF', '-v7');
    fprintf('export_d5_freeform: %d entries saved\n', numel(fieldnames(REF)));
end

% =========================================================================
function R = run_(base, prep, method, elts, args)
    t = d5_case(base);
    R = struct('base', base, 'prep', prep, 'method', method, 'elts', elts, 'args_note', '', 'err', '');
    switch prep
        case ''
        case 'build', t.build();
        case 'seed',  t.build('', 'validate', false);  t.set_freeform(2, [5 6], [1e-8 0], 'lmon', 0.31);
        case 'pupil', t.build();  t.add_pupil();
        otherwise, error('export_d5_freeform:prep', 'unknown prep %s', prep);
    end
    for j = 2:2:numel(args)
        if ischar(args{j}) && strcmp(args{j}, 'IMAGE_POINTS')
            args{j} = t.image_points([0 0; 0, deg2rad(2.4/60)]);
            R.args_note = 'beam_pos_fov = t.image_points([0 0; 0 deg2rad(2.4/60)]) of the telescope before the solve';
        elseif ischar(args{j}) && strcmp(args{j}, 'CHIEF')
            nE = numel(t.spec.elt);
            s = macos.trace(nE);  ri = macos.get_ray_info(s.nRays);
            args{j} = ri.dir(:,1) / norm(ri.dir(:,1));
            R.args_note = 'beam_dir = the unit direction of ray 1 at the last element (trace of the built telescope)';
        end
    end
    R.args   = args;
    R.before = state_(t);
    known = tempdecks_();
    lastwarn('', '');
    try
        res = t.(method)(elts, args{:});
    catch ME
        R.err = ME.identifier;
        return
    end
    [~, R.warn] = lastwarn();
    R.res = res;
    if strcmp(method, 'optimize_freeform')
        R.opt_txt = optdeck_(known);
    else
        R.n_decks = numel(setdiff(tempdecks_(), known));
    end
    R.after = state_(t);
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

function names = tempdecks_()
    d = dir(fullfile(tempdir, '*.in'));
    names = {d.name};
end

function txt = optdeck_(known)
    d = dir(fullfile(tempdir, '*.in'));
    txt = '';
    for i = 1:numel(d)
        if any(strcmp(d(i).name, known)), continue; end
        s = fileread(fullfile(tempdir, d(i).name));
        if contains(s, 'OptTarget')
            if ~isempty(txt), error('export_d5_freeform:twoDecks', 'more than one new deck has the optimizer''s block'); end
            txt = s;
        end
    end
end

% =========================================================================
function N = nm_()
%NM_  fminsearch on closed-form functions, its path recorded through the documented output function.
    cls = struct('MaxFunEvals', 300, 'MaxIter', 300, 'TolFun', 1e-4, 'TolX', 1e-3);    % optimize_aspheres' own
    fin = struct('MaxFunEvals', 2000, 'MaxIter', 2000, 'TolFun', 1e-10, 'TolX', 1e-10);
    few = struct('MaxFunEvals', 25, 'MaxIter', 300, 'TolFun', 1e-4, 'TolX', 1e-3);
    fit = struct('MaxFunEvals', 300, 'MaxIter', 7, 'TolFun', 1e-4, 'TolX', 1e-3);
    list = {
        'rosen',  [-1.2 1],            cls
        'rosen',  [-1.2 1],            fin
        'rosen',  [0 0],               cls
        'quad6',  zeros(1, 6),         cls
        'quad6',  zeros(1, 6),         fin
        'quad6',  [1 0 -2 0 0.5 0],    cls
        'bound3', zeros(1, 3),         cls
        'bound3', zeros(1, 3),         fin
        'step2',  [0.55 -0.45],        fin
        'step2',  [0 0],               cls
        'mck',    [1 1],               fin
        'mck',    [(1+sqrt(33))/8, (1-sqrt(33))/8], fin
        'rosen',  [-1.2 1],            few
        'rosen',  [-1.2 1],            fit
        };
    N = struct('fun', {}, 'x0', {}, 'opt', {}, 'x', {}, 'fval', {}, 'exitflag', {}, 'iterations', {}, 'funcCount', {}, 'hist', {});
    H = [];                                   % shared with rec, the output function
    for i = 1:size(list, 1)
        o = list{i,3};
        H = struct('iteration', {}, 'funccount', {}, 'fval', {}, 'procedure', {}, 'x', {});
        opt = optimset('MaxFunEvals', o.MaxFunEvals, 'MaxIter', o.MaxIter, 'TolFun', o.TolFun, 'TolX', o.TolX, ...
                       'Display', 'off', 'OutputFcn', @rec);
        fh = fun_(list{i,1});
        [x, fval, flag, out] = fminsearch(fh, list{i,2}(:), opt);
        N(end+1) = struct('fun', list{i,1}, 'x0', list{i,2}, 'opt', o, 'x', x(:).', 'fval', fval, 'exitflag', flag, ...
                          'iterations', out.iterations, 'funcCount', out.funcCount, 'hist', H); %#ok<AGROW>
        procs = unique({H.procedure});
        fprintf('export_d5_freeform: fminsearch %-7s %4d iterations, %4d evaluations, flag %d, steps: %s\n', ...
                list{i,1}, out.iterations, out.funcCount, flag, strjoin(procs, ', '));
    end

    function stop = rec(x, v, state)
        stop = false;
        if strcmp(state, 'iter')
            H(end+1) = struct('iteration', v.iteration, 'funccount', v.funccount, 'fval', v.fval, ...
                              'procedure', v.procedure, 'x', x(:).');
        end
    end
end

function fh = fun_(name)
    switch name
        case 'rosen',  fh = @(x) 100*(x(2) - x(1)*x(1))*(x(2) - x(1)*x(1)) + (1 - x(1))*(1 - x(1));
        case 'quad6',  fh = @quad_;
        case 'bound3', fh = @bound_;
        case 'step2',  fh = @(x) floor(10*x(1))*floor(10*x(1)) + floor(10*x(2))*floor(10*x(2)) ...
                                 + 0.01*((x(1) - 0.3)*(x(1) - 0.3) + (x(2) + 0.2)*(x(2) + 0.2));
        case 'mck',    fh = @mck_;
    end
end

function v = quad_(x)
    v = 0;
    for i = 1:numel(x), v = v + i*(x(i) - 0.1*i)*(x(i) - 0.1*i); end
end

function v = bound_(x)
    if any(abs(x) > 0.25), v = 1e3; return; end
    v = quad_(x);
end

function v = mck_(x)
%MCK_  McKinnon's function (1998), tau 2, theta 6, phi 60.
    if x(1) <= 0
        v = 6*60*x(1)*x(1) + x(2) + x(2)*x(2);
    else
        v = 6*x(1)*x(1) + x(2) + x(2)*x(2);
    end
end
