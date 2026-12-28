function export_d7(outdir, rxdir, d5dir, part)
%EXPORT_D7  Known answers for step D7 of the design port: the class macos.design.System.
%   export_d7(OUTDIR, RXDIR, D5DIR) writes OUTDIR/d7_ref.mat (one variable REF, format v7) and OUTDIR/decks/
%   (the prescriptions the record was made from).  RXDIR holds the two fixtures Rx_Cass_FarField.in and
%   e5hex1.in (with flat.txt, which e5hex1.in names); D5DIR holds d5_case.m (the telescopes of step D5).
%   export_d7(OUTDIR, RXDIR, D5DIR, 'tel') is the second part, to be run in a NEW MATLAB process after the
%   first: it adds REF.tel to the file (the telescope has its own engine model size, and a change of model
%   size inside one process is avoided).
%   The path must already hold the library (mmacos_setup).  Run once by the lead; the Python tests read the
%   files and never start MATLAB.  No machine path is stored: rx_path is kept as a base name.
%
%   REF.cass   Rx_Cass_FarField.in at model size 128 (the fixture of tDesignSystem and tDesignVary):
%              .spec .n_elt .describe (the printed text) .vary (a cell: .args .vars .warn) .accum (.vars
%              .describe) .errors (a cell: .call .id .msg)
%   REF.e5     e5hex1.in at model size 128 (the fixture of tDesignOptimize and tDesignSensitivities):
%              .spec .describe .ev1 (one variable; .x a list, .out a cell of evaluate's results) .ev2 (seven
%              variables in every unit; .vars .x .out) .opt1 .opt2 .opt0 (optimize: .args .res) .errors
%              .sens (the reduced call of tDesignSensitivities) .sens_rigid (all six, rigid only) .sens_none
%              .sens_srs (one translation, fp_mode none and srs) .sens_zern (zern only) .sens_grid
%   REF.tel    (second part) the Cassegrain of d5_case('cass'), built: .deck (base name) .model_size .a (from the object
%              just built, 'init' false) .b (from the stored deck, a new init): each .spec .base .bad .res
%   REF.units  every unit name unit_factor_ knows (a cell: .dof .unit .x .out, or .err where evaluate refuses:
%              a unit given as '' is stored 1 x 0; it matched no case until the library's fix of 2026-12-27, and is the bare SI unit since), element 2 of e5; REF.e5.default_unit the same
%              for a variable declared with no unit at all
    addpath(d5dir);
    dk = fullfile(outdir, 'decks');
    if ~isfolder(dk), mkdir(dk); end
    for f = {'Rx_Cass_FarField.in', 'e5hex1.in', 'flat.txt'}
        copyfile(fullfile(rxdir, f{1}), fullfile(dk, f{1}));
    end
    if isempty(which('fmincon')), error('export_d7:noFmincon', 'fmincon is not on the path'); end
    S = @macos.design.System.from_rx;
    if nargin > 3 && strcmp(part, 'tel')
        L = load(fullfile(outdir, 'd7_ref.mat'), 'REF');  REF = L.REF;
        t = d5_case('cass');
        built = t.build();
        T = struct();
        T.deck = 'tel_cass.in';
        copyfile(built, fullfile(dk, T.deck));
        T.model_size = t.spec.model_size;
        s = S(built, 'model_size', T.model_size, 'init', false);
        T.a = tel_(s);
        s = S(fullfile(dk, T.deck), 'model_size', T.model_size);
        T.b = tel_(s);
        REF.tel = T;
        REF = strip_paths_(REF, [dk filesep]);
        save(fullfile(outdir, 'd7_ref.mat'), 'REF', '-v7');
        fprintf('export_d7: tel model size %d; a base %.17g bad %.17g x_opt %.17g merit_opt %.17g exitflag %d\n', ...
                T.model_size, T.a.base.merit, T.a.bad.merit, T.a.res.x_opt, T.a.res.merit_opt, T.a.res.exitflag);
        fprintf('export_d7: tel b base %.17g bad %.17g x_opt %.17g merit_opt %.17g exitflag %d\n', ...
                T.b.base.merit, T.b.bad.merit, T.b.res.x_opt, T.b.res.merit_opt, T.b.res.exitflag);
        return
    end
    REF = struct();
    REF.made = char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm'));
    REF.matlab = version;

    % ================= cass: import, describe, vary =================
    rx = fullfile(dk, 'Rx_Cass_FarField.in');
    s = S(rx, 'model_size', 128);
    C = struct();
    C.spec = spec_(s);
    C.n_elt = s.n_elt();
    C.describe = evalc('s.describe()');
    V = { {2, 'Tz', 'unit', 'mm'}, {2, 'despace'}, {3, 'tilt', 'bounds', [-1e-3 1e-3], 'unit', 'mrad'}, ...
          {1, 'decenter', 'unit', 'um', 'role', 'compensator'}, {2, 'zern', 'mode', 5}, ...
          {2, 'rx'}, {2, 'RY', 'bounds', [-2 3]}, {4, 'rz', 'unit', 'arcsec'}, {5, 'tx'}, {6, 'TY'}, ...
          {2, 'conic'}, {3, 'asphere', 'bounds', [0 1]}, {2, 'Tz', 'bounds', [NaN 1]}, ...
          {2, 'DeSpace', 'unit', 'MM'}, {2, 'zern', 'mode', 7, 'bounds', [-1e-7 1e-7], 'unit', 'm'} };
    fprintf('STAGE cass vary\n');
    C.vary = cell(1, numel(V));
    for i = 1:numel(V)
        s.clear_vars();
        lastwarn('', '');
        ws = warning('off', 'macos:design:System:noChannel');
        s.vary(V{i}{:});
        warning(ws);
        [~, wid] = lastwarn();
        C.vary{i} = struct('args', {V{i}}, 'vars', s.design_vars(), 'warn', wid);
    end
    s.clear_vars();
    C.cleared_is_empty = isempty(s.design_vars());
    s.vary(2, 'despace', 'bounds', [-1 1], 'unit', 'mm');
    s.vary(3, 'tilt', 'unit', 'urad');
    s.vary(2, 'zern', 'mode', 5, 'role', 'compensator');
    C.accum = struct('vars', s.design_vars(), 'describe', evalc('s.describe()'));
    fprintf('STAGE cass errors\n');
    E = {};
    s.clear_vars();
    E{end+1} = err_('vary(2, zern)',                      @() s.vary(2, 'zern'));
    E{end+1} = err_('vary(7, Tz)',                        @() s.vary(7, 'Tz'));
    E{end+1} = err_('vary(2, wobble)',                    @() s.vary(2, 'wobble'));
    E{end+1} = err_('vary(2, Tz, bounds [2 -2])',         @() s.vary(2, 'Tz', 'bounds', [2 -2]));
    E{end+1} = err_('vary(2, Tz, bounds [1 1])',          @() s.vary(2, 'Tz', 'bounds', [1 1]));
    E{end+1} = err_('vary(2.5, Tz)',                      @() s.vary(2.5, 'Tz'));
    E{end+1} = err_('vary(0, Tz)',                        @() s.vary(0, 'Tz'));
    E{end+1} = err_('vary(2, Tz, role spare)',            @() s.vary(2, 'Tz', 'role', 'spare'));
    E{end+1} = err_('evaluate(0) with no variables',      @() s.evaluate(0));
    E{end+1} = err_('optimize() with no variables',       @() s.optimize());
    E{end+1} = err_('sensitivities(dofs {Rq})',           @() s.sensitivities('families', {'rigid'}, 'dofs', {'Rq'}));
    C.vars_after_errors_empty = isempty(s.design_vars());
    E{end+1} = err_('from_rx(no_such_file.in)',           @() S(fullfile(dk, 'no_such_file.in'), 'model_size', 128));
    C.errors = E;
    REF.cass = C;

    % ================= e5: evaluate, optimize, sensitivities =================
    rx = fullfile(dk, 'e5hex1.in');
    s = S(rx, 'model_size', 128);
    Q = struct();
    Q.spec = spec_(s);
    Q.describe = evalc('s.describe()');
    s.vary(2, 'despace', 'bounds', [-1 1], 'unit', 'mm');
    fprintf('STAGE e5 ev1\n');
    Q.ev1 = evals_(s, {0, 0.10, -0.25, 0.5, 0, 1e-6});
    fprintf('STAGE e5 opt1\n');
    Q.opt1 = opt_(s, {'x0', 0.10, 'MaxIter', 25});
    Q.ev1_after_opt = s.evaluate(0);
    fprintf('STAGE e5 opt0\n');
    Q.opt0 = opt_(s, {});
    fprintf('STAGE e5 opt_clamped\n');
    Q.opt_clamped = opt_(s, {'x0', 3, 'MaxIter', 5});
    E = {};
    E{end+1} = err_('evaluate([0 0]) with one variable', @() s.evaluate([0 0]));
    s.vary(2, 'zern', 'mode', 5);
    E{end+1} = err_('evaluate with a zern variable',     @() s.evaluate([0 0]));
    s.clear_vars();
    s.vary(2, 'Tz', 'unit', 'mm');
    E{end+1} = err_('optimize with NaN bounds',          @() s.optimize());
    s.clear_vars();
    s.vary(2, 'Tz', 'unit', 'furlong');
    E{end+1} = err_('evaluate with unit furlong',        @() s.evaluate(1));
    s.clear_vars();
    s.vary(2, 'Rx', 'unit', 'mm');
    E{end+1} = err_('evaluate, a rotation in mm',        @() s.evaluate(1));
    Q.errors = E;

    s.clear_vars();
    s.vary(2, 'tilt',     'bounds', [-50 50],    'unit', 'urad');
    s.vary(2, 'decenter', 'bounds', [-0.1 0.1],  'unit', 'mm');
    s.vary(3, 'Rz',       'bounds', [-10 10],    'unit', 'arcsec');
    s.vary(3, 'Tz',       'bounds', [-5 5],      'unit', 'um');
    s.vary(2, 'Tz',       'bounds', [-500 500],  'unit', 'nm');
    fprintf('STAGE e5 ev2\n');
    Q.ev2 = evals_(s, {zeros(1, 7), [20 -10 0.03 -0.02 4 1.5 250], [-50 50 -0.1 0.1 -10 5 -500], ...
                       [0 0 0 0 0 0 250], [1 0 0 0 0 0 0], [0 0 0 0 0 1.5 0]});
    Q.ev2.vars = s.design_vars();
    s.clear_vars();
    s.vary(2, 'tilt', 'bounds', [-50 50], 'unit', 'urad');
    fprintf('STAGE e5 opt2\n');
    Q.opt2 = opt_(s, {'x0', [20 -10], 'MaxIter', 40});

    fprintf('STAGE units\n');
    U = {'Rx', '', 'Rx', 'rad', 'Rx', 'mrad', 'Rx', 'urad', 'Rx', 'arcsec', 'Rx', 'arcmin', 'Rx', 'deg', ...
         'Tz', '', 'Tz', 'm', 'Tz', 'mm', 'Tz', 'um', 'Tz', 'micron', 'Tz', 'micrometer', 'Tz', 'nm', 'Tz', 'MM'};
    X1  = [1e-6, 1e-6, 1e-3, 1, 0.2, 0.01, 1e-4, 1e-4, 1e-4, 0.1, 100, 100, 100, 1e5, 0.1];
    REF.units = cell(1, numel(X1));
    for i = 1:numel(X1)
        s.clear_vars();
        s.vary(2, U{2*i-1}, 'unit', U{2*i});
        u = struct('dof', U{2*i-1}, 'unit', U{2*i}, 'x', X1(i), 'out', [], 'err', '', 'unit_size', []);
        dv = s.design_vars();  u.unit_size = size(dv(1).unit);
        try
            u.out = s.evaluate(X1(i));
        catch me
            u.err = me.identifier;
        end
        REF.units{i} = u;
    end

    s.clear_vars();
    s.vary(2, 'Tz');                                   % no unit given: the default
    dv = s.design_vars();
    Q.default_unit = struct('unit_size', size(dv(1).unit), 'err', err_('evaluate, the default unit', @() s.evaluate(1e-4)));
    s.clear_vars();
    fprintf('STAGE sens\n');
    Q.sens       = clean_(s.sensitivities('dofs', {'Rx', 'Tz'}, 'zmode_start', 4, 'n_zcoef', 5));
    fprintf('STAGE sens_rigid\n');
    Q.sens_rigid = clean_(s.sensitivities('families', {'rigid'}));
    fprintf('STAGE sens_none\n');
    Q.sens_none  = clean_(s.sensitivities('families', {'rigid'}, 'dofs', {'Tx'}, 'fp_mode', 'none'));
    fprintf('STAGE sens_srs\n');
    Q.sens_srs   = clean_(s.sensitivities('families', {'rigid'}, 'dofs', {'Tx'}, 'fp_mode', 'srs'));
    fprintf('STAGE sens_zern\n');
    Q.sens_zern  = clean_(s.sensitivities('families', {'zern'}, 'zmode_start', 4, 'n_zcoef', 6, ...
                                          'delta_zern', 2e-6));
    fprintf('STAGE sens_grid\n');
    Q.sens_grid  = clean_(s.sensitivities('families', {'rigid'}, 'dofs', {'Tz'}, 'ngridpts', 31, ...
                                          'delta_rigid', 2e-8));
    fprintf('STAGE ev_after_sens\n');
    Q.ev_after_sens = one_(s, 2, 0.10);
    REF.e5 = Q;

    fprintf('STAGE save\n');
    REF = strip_paths_(REF, [dk filesep]);
    save(fullfile(outdir, 'd7_ref.mat'), 'REF', '-v7');
    fprintf('export_d7: cass %d vary cases, %d errors; e5 %d + %d evaluations, %d errors; %d units\n', ...
            numel(REF.cass.vary), numel(REF.cass.errors), numel(REF.e5.ev1.out), numel(REF.e5.ev2.out), ...
            numel(REF.e5.errors), numel(REF.units));
    fprintf('export_d7: e5 opt1 x_opt %.17g merit0 %.17g merit_opt %.17g exitflag %d iterations %d funcCount %d\n', ...
            REF.e5.opt1.res.x_opt, REF.e5.opt1.res.merit0, REF.e5.opt1.res.merit_opt, REF.e5.opt1.res.exitflag, ...
            REF.e5.opt1.res.output.iterations, REF.e5.opt1.res.output.funcCount);
end

function sp = spec_(s)
    sp = s.spec;
    [~, n, e] = fileparts(sp.rx_path);
    sp.rx_path = [n e];
end

function o = evals_(s, X)
    o = struct('x', {X}, 'out', {cell(1, numel(X))});
    for i = 1:numel(X)
        o.out{i} = s.evaluate(X{i});
    end
end

function o = one_(s, elt, x)
    s.clear_vars();
    s.vary(elt, 'despace', 'bounds', [-1 1], 'unit', 'mm');
    o = s.evaluate(x);
    s.clear_vars();
end

function o = opt_(s, args)
    o = struct('args', {args}, 'res', [], 'err', '');
    try
        r = s.optimize(args{:});
    catch me
        o.err = me.identifier;
        return
    end
    out = r.output;
    keep = struct('iterations', out.iterations, 'funcCount', out.funcCount, 'algorithm', out.algorithm, ...
                  'message', out.message, 'constrviolation', out.constrviolation, 'stepsize', out.stepsize, ...
                  'firstorderopt', out.firstorderopt);
    r.output = keep;
    o.res = r;
end

function o = tel_(s)
    o = struct();
    o.spec = spec_(s);
    s.vary(2, 'despace', 'bounds', [-2 2], 'unit', 'mm');
    o.base = s.evaluate(0);
    o.bad  = s.evaluate(0.5);
    o.res  = getfield(opt_(s, {'x0', 0.5, 'MaxIter', 40}), 'res'); %#ok<GFLD>
    o.again = s.evaluate(0);
end

function e = err_(what, f)
    e = struct('call', what, 'id', '', 'msg', '');
    try
        f();
    catch me
        e.id = me.identifier;
        e.msg = me.message;
    end
end

function y = clean_(x)
%CLEAN_  Keep what a v7 file and scipy can read: numbers, logicals, text, cells and structs of those.
    if isstruct(x)
        y = x;
        f = fieldnames(x);
        for k = 1:numel(x)
            for i = 1:numel(f)
                y(k).(f{i}) = clean_(x(k).(f{i}));
            end
        end
    elseif iscell(x)
        y = cellfun(@clean_, x, 'UniformOutput', false);
    elseif isnumeric(x) || islogical(x) || ischar(x)
        y = x;
    elseif isstring(x)
        y = cellstr(x);
    else
        y = ['<' class(x) '>'];
    end
end

function y = strip_paths_(x, folder)
%STRIP_PATHS_  No machine path in the record: a text that names a file in a folder keeps its base name only
%   (the fields rx_path of the sensitivity results, and any other text that holds a file separator).
    if isstruct(x)
        y = x;
        f = fieldnames(x);
        for k = 1:numel(x)
            for i = 1:numel(f)
                y(k).(f{i}) = strip_paths_(x(k).(f{i}), folder);
            end
        end
    elseif iscell(x)
        y = cellfun(@(c) strip_paths_(c, folder), x, 'UniformOutput', false);
    elseif ischar(x) && contains(x, folder)
        y = strrep(x, folder, '');               % a printed line or a message that names a deck of this record
    elseif ischar(x) && isrow(x) && any(x == filesep) && ~any(x == newline) && endsWith(x, '.in')
        [~, n, e] = fileparts(x);
        y = [n e];
    else
        y = x;
    end
end
