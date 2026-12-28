function export_d8(outdir)
%EXPORT_D8  Known answers for step D8 of the design port: the lens and camera functions of macos.design
%   (glass, lens_catalog, Lens, lens_pupils, lens_emit, lens_eval, cass_camera, camera_emit).
%   export_d8(OUTDIR) writes OUTDIR/d8_ref.mat (one variable REF, format v7).  The path must already hold the
%   library (mmacos_setup).  Run once by the lead; the Python tests read the file and never start MATLAB.
%   Emitted prescriptions are kept as text inside the record; no machine path is stored (a path in a message
%   or a field is cut to its base name).  Engine model size 128 throughout.
%
%   Lengths in mm, wavelengths in nm, angles in degrees unless a field says otherwise (the library's own units).
%
%   REF.glass    .table (.names .coef .file: the engine's table as the function's own textscan reads it)
%                .lams .n_all (every table glass at .lams) .cases (a cell: .name .lam .opts .n .S or .err)
%                .tables (a cell of small test tables: .text .names .coef or .err, and .cases)
%   REF.catalog  .parts .info0 .part (a cell: .name .L .info) .files (a cell of test catalogues: .text .call
%                .L .info or .err)
%   REF.lens     .keys, and one field per key: .args (the constructor's arguments) and what the methods return
%                (.props .curv .names .powered .index .paraxial .sag .edge0 .edge_s .edge_v .flip .scale ...)
%                .plano (a cell: .args .L or .err) .iodc (a cell: .Li .L or .err) .errors
%   REF.pupils   a cell: .lens .lam .opts .P or .err
%   REF.emit     a cell: .lens .lam .pup .opts .text .E .warn or .err
%   REF.eval     a cell: .lens .lam .pup .opts .text .E .steps (a cell in call order: .theta .opts .F or .err)
%   REF.cam      .cases (a cell: .args .C .warn or .err) .emit (a cell: .cam .opts .text .E or .err)
%                .eval (a cell: .cam .opts .text .steps)
    tmp = tempname;  mkdir(tmp);
    REF = struct();
    REF.made = char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm'));
    REF.matlab = version;
    REF.macos_home_set = ~isempty(getenv('MACOS_HOME'));
    Lens = @macos.design.Lens;

    % ================= glass =================
    fprintf('export_d8: glass\n');
    [~, S0] = macos.design.glass('N-BK7', 587.5618);
    fid = fopen(S0.file, 'r');
    Cc = textscan(fid, '%s %f %f %f %f %f %f %*[^\n]');
    fclose(fid);
    names = Cc{1};  coef = [Cc{2:7}];
    ok = ~cellfun(@isempty, names) & all(isfinite(coef), 2);
    G = struct();
    G.table = struct('names', {names(ok)}, 'coef', coef(ok, :), 'file', S0.file, 'n_lines', numel(names));
    G.lams = [404.6561 486.1327 546.074 587.5618 656.2725 852.11 1064 1550];
    nn = numel(G.table.names);
    G.n_all = zeros(nn, numel(G.lams));
    G.n_all_real = true;
    for i = 1:nn
        v = macos.design.glass(G.table.names{i}, G.lams);
        G.n_all_real = G.n_all_real && isreal(v);
        G.n_all(i, :) = real(v);
    end
    row = struct('name', 'TESTGLASS', 'B', [1.39757037 0.159201403 1.2686543], ...
                 'C', [0.00995906143 0.0546931752 119.248346]);
    rowc = struct('name', 'COLS', 'B', [1.1; 0.2; 0.9], 'C', [0.006; 0.02; 100]);
    GC = { {'N-BK7', 587.5618}, {'n-bk7', 587.5618}, {'N-SF6', [486.1327 587.5618 656.2725]}, ...
           {'SK16', [486.1327; 587.5618; 656.2725]}, {'CaF2', 1064}, {1.5, [500 600]}, {1, 700}, ...
           {1.61783, 700}, {'air', 500}, {'AIR', [500 600; 700 800]}, {row, 587.5618}, {row, [500 600 700]}, ...
           {rowc, 632.8}, {'BK', 587.5618}, {'N-BK', 587.5618}, {'', 587.5618}, {0.5, 500}, {[1.5 1.6], 500}, ...
           {struct('name', 'x', 'B', [1 2 3]), 500}, {struct('name', 'x', 'B', [1 2], 'C', [1 2 3]), 500}, ...
           {'N-BK7', 0}, {'N-BK7', -500}, {{'N-BK7'}, 500}, {'N-BK7', 587.5618, 'file', fullfile(tmp, 'no_such_table.txt')} };
    G.cases = cell(1, numel(GC));
    for i = 1:numel(GC)
        G.cases{i} = glass_case_(GC{i});
    end
    T = { sprintf(['GLA  1.1 0.2 0.9 0.006 0.02 100  trailing words here\n', ...
                   'GLB  1.2 0.3 0.8 0.007 0.03 110\n', ...
                   'gla  2.0 0.2 0.9 0.006 0.02 100\n', ...
                   'N-X1 1.3 0.1 0.7 0.008 0.04 120 # note\n']), ...
          sprintf(['GLA  1.1 0.2 0.9 0.006 0.02 100\n', ...
                   '\n', ...
                   'GLB  1.2 0.3 0.8 0.007 0.03 110']), ...
          sprintf(['GLA  1.1 0.2 0.9 0.006 0.02 100\n', ...
                   'SHORT 1.0 2.0\n', ...
                   'GLB  1.2 0.3 0.8 0.007 0.03 110\n']), ...
          sprintf(['%% a comment line\n', ...
                   'GLA  1.1 0.2 0.9 0.006 0.02 100\n']), ...
          sprintf(['GLA  1.1 0.2 0.9 0.006 0.02 100\n', ...
                   'GLN  1.1 0.2 NaN 0.006 0.02 100\n', ...
                   'GLI  1.1 0.2 Inf 0.006 0.02 100\n', ...
                   'GLB  1.2D0 0.3 0.8 0.007 0.03 110\n', ...
                   'GLC  1.2e0 0.3 0.8 0.007 0.03 110\n']) };
    G.tables = cell(1, numel(T));
    for i = 1:numel(T)
        f = fullfile(tmp, sprintf('table%d.txt', i));
        fid = fopen(f, 'w');  fwrite(fid, T{i});  fclose(fid);
        o = struct('text', T{i}, 'file', sprintf('table%d.txt', i), 'cases', {{}});
        for nm = {'GLA', 'gla', 'GLB', 'N-X1', 'SHORT', 'GLN', 'GLI', 'GLC', '%', 'N-BK7'}
            o.cases{end + 1} = glass_case_({nm{1}, 600, 'file', f});
        end
        G.tables{i} = o;
    end
    REF.glass = G;

    % ================= lens_catalog =================
    fprintf('export_d8: lens_catalog\n');
    K = struct();
    [K.parts, K.info0] = macos.design.lens_catalog();
    K.part = cell(1, numel(K.parts));
    for i = 1:numel(K.parts)
        [L, info] = macos.design.lens_catalog(K.parts{i});
        K.part{i} = struct('name', K.parts{i}, 'L', lens_(L), 'info', info);
    end
    [L, info] = macos.design.lens_catalog(lower(K.parts{1}));
    K.lower = struct('name', lower(K.parts{1}), 'L', lens_(L), 'info', info);
    gl = 'glass | TESTGLASS | 1.39757037 0.159201403 1.2686543 0.00995906143 0.0546931752 119.248346 | 1.7 | a test row';
    p1 = 'part | TP1 | ACME | 140.890;-101.720;-454.867 | 14.5;4.0 | N-BK7;TESTGLASS | 76.2 | 250 | 240.1 | 589 | sheet 1';
    p2 = 'part  |  TP2  |  ACME  |  Inf ; -51.5  |  3.5  |  testglass  |  25.4  |  100  |  97.7  |  587.6  |  sheet 2, rev | B';
    p3 = 'PART | TP3 | ACME | 60;-60 | 4 | N-BK7 | 25 | 58 | 56 | 589 | sheet 3';
    CF = { {sprintf('# a test catalogue\n\n%s\n%s\n%s\n', gl, p1, p3), {}}, ...
           {sprintf('# a test catalogue\n\n%s\n%s\n%s\n', gl, p1, p3), {'TP1'}}, ...
           {sprintf('# a test catalogue\n\n%s\n%s\n%s\n', gl, p1, p3), {'tp3'}}, ...
           {sprintf('%s\r\n   # indented comment\r\n%s\r\n', p1, p3), {'TP1'}}, ...
           {sprintf('%s\n%s\n', p1, gl), {'TP1'}}, ...
           {sprintf('%s\n%s\n', gl, p1), {'NOPE'}}, ...
           {sprintf('%s\n%s\n', gl, p2), {'TP2'}}, ...
           {sprintf('%s\nlens | X | Y\n', p1), {'TP1'}}, ...
           {sprintf('glass | G1 | 1 2 3 4 5 6 | 1.5\n%s\n', p1), {'TP1'}}, ...
           {sprintf('glass | G1 | 1 2 3 4 5 | 1.5 | src\n%s\n', p1), {'TP1'}}, ...
           {sprintf('glass | G1 | 1 2 3 4 5 six | 1.5 | src\n%s\n', p1), {'TP1'}}, ...
           {sprintf('part | TP9 | ACME | 60;-60 | 4 | N-BK7 | 25 | 58 | 56 | 589\n'), {'TP9'}}, ...
           {sprintf('part | TP8 | ACME | 60;x;-60 | 4;2 | N-BK7;N-SF6 | 25 | 58 | 56 | 589 | s\n'), {'TP8'}}, ...
           {sprintf('part | TP7 | ACME | 60;-60 | 4 | N-BK7 | abc | f | b | l | s\n'), {'TP7'}}, ...
           {'', {}}, ...
           {sprintf('%s\npart | TP5 | ACME | 60;-60 | 4 | testglass | 25 | 58 | 56 | 589 | sheet 5\n', gl), {'TP5'}}, ...
           {sprintf('%s\npart | TP6 | ACME | 60;-40;-90 | 4;2 | n-bk7;TestGlass | 25 | 58 | 56 | 589 | sheet 6\n', gl), {'tp6'}} };
    K.files = cell(1, numel(CF));
    for i = 1:numel(CF)
        f = fullfile(tmp, sprintf('catalog%d.txt', i));
        fid = fopen(f, 'w');  fwrite(fid, CF{i}{1});  fclose(fid);
        o = struct('text', CF{i}{1}, 'file', sprintf('catalog%d.txt', i), 'call', {CF{i}{2}}, 'L', [], 'info', [], ...
                   'err', []);
        try
            a = [CF{i}{2}, {'file', f}];
            if isempty(CF{i}{2}), a = [{''}, a]; end %#ok<AGROW>
            [L, info] = macos.design.lens_catalog(a{:});
            if isa(L, 'macos.design.Lens'), o.L = lens_(L); else, o.L = L; end
            o.info = info;
        catch me
            o.err = struct('id', me.identifier, 'msg', me.message);
        end
        K.files{i} = o;
    end
    K.nofile = err_('lens_catalog(file missing)', @() macos.design.lens_catalog('X', 'file', fullfile(tmp, 'no_such.txt')));
    REF.catalog = K;

    % ================= Lens =================
    fprintf('export_d8: Lens\n');
    A = lens_args_(row);
    keys = fieldnames(A);
    Q = struct();
    Q.keys = keys;
    lams = [486.1327 587.5618 656.2725 1064];
    LL = struct();
    for i = 1:numel(keys)
        a = A.(keys{i});
        L = make_(a);
        LL.(keys{i}) = L;
        o = struct();
        o.args = a;
        o.props = lens_(L);
        o.curv = L.curv();
        o.names = L.names();
        o.powered = L.powered();
        o.lams = lams;
        o.index = zeros(numel(lams), L.N - 1);
        for q = 1:numel(lams), o.index(q, :) = L.index(lams(q)); end
        o.paraxial = {try_(@() L.paraxial(587.5618)), try_(@() L.paraxial(852.11))};
        dd = L.D;  if isnan(dd), dd = 20; end
        o.sag_r = [0 0.5 1 3.3 dd / 2 0.75 * dd];
        o.sag = zeros(L.N, numel(o.sag_r));
        for k = 1:L.N, o.sag(k, :) = L.sag(k, o.sag_r); end
        o.sag_col = L.sag(1, o.sag_r(:));
        o.edge0 = L.edge_thickness();
        o.edge_s_r = 0.4 * dd;
        o.edge_s = L.edge_thickness(o.edge_s_r);
        o.edge_v_r = (0.3 + 0.02 * (1:L.N)) * dd;
        o.edge_v = L.edge_thickness(o.edge_v_r);
        Lf = L.flip();
        o.flip = lens_(Lf);
        o.flip_paraxial = try_(@() Lf.paraxial(587.5618));
        o.flip_flip = lens_(Lf.flip());
        Ls = L.scale(2.5);
        o.scale = lens_(Ls);
        o.scale_paraxial = try_(@() Ls.paraxial(587.5618));
        o.scale_small = lens_(L.scale(0.1));
        Q.(keys{i}) = o;
    end
    PL = { {100, 25}, {250, 30, 'mode', 'collimate', 'n', 1.5168, 'name', 'L1'}, ...
           {50, 40, 'Kc', -0.6, 'thickness', 12, 'edge_margin', 1}, {10, 40, 'Kc', 0}, ...
           {80, 20, 'mode', 'focus', 'n', 1.7, 'edge_margin', 0.5}, {80, 20, 'mode', 'collimate', 'Kc', -1.2}, ...
           {100, 25, 'thickness', 0.1}, {-100, 25}, {100, 0}, {100, 25, 'mode', 'both'}, {100, 25, 'n', 1}, ...
           {100, 25, 'edge_margin', 0} };
    Q.plano = cell(1, numel(PL));
    for i = 1:numel(PL)
        o = struct('args', {PL{i}}, 'L', [], 'err', []);
        try
            o.L = lens_(macos.design.Lens.plano(PL{i}{:}));
        catch me
            o.err = struct('id', me.identifier, 'msg', me.message);
        end
        Q.plano{i} = o;
    end
    IO = { struct('N', 3, 'Rk', [50 -40 -120], 't', [5 2 95], 'glass', {{'N-BK7', 'N-SF6', 'air'}}, ...
                  'name', 'g1', 'semidia', [12 12 12]), ...
           struct('N', 3, 'R', [50 40 0], 'sgn', [1 -1 0], 't', [5 2 95], 'glass', {{'N-BK7', 1.7, 'air'}}, ...
                  'name', 'g2', 'semidia', [12 NaN 12]), ...
           struct('N', 3, 'R', [50 40 120], 'sgn', -1, 't', [5 2 95], 'glass', {{'N-BK7', 1.7, 'air'}}, ...
                  'name', 'g3'), ...
           struct('N', 2, 'Rk', [], 'R', [50; 40], 'sgn', [1 -1], 't', [5 95], 'glass', {{'N-BK7', 'air'}}, ...
                  'name', 'g4', 'semidia', []), ...
           struct('N', 2, 'Rk', [50 -40], 't', [5 95], 'glass', {{'N-BK7', 'air'}}), ...
           struct('N', 2, 'R', 51.95, 'sgn', [1 0], 't', [8 NaN], 'glass', {{'N-BK7', 'air'}}, ...
                  'name', 'green2', 'semidia', [], 'Rk', []), ...
           struct('N', 4, 'R', 40, 'sgn', [1 -1 0 -1], 't', [6 2 3 90], 'glass', {{'N-BK7', 'N-SF6', 1.6, 'air'}}, ...
                  'name', 'green4', 'semidia', [11 11 10 10]) };
    Q.iodc = cell(1, numel(IO));
    for i = 1:numel(IO)
        o = struct('Li', IO{i}, 'L', [], 'err', []);
        try
            o.L = lens_(macos.design.Lens.from_iodc(IO{i}));
        catch me
            o.err = struct('id', me.identifier, 'msg', me.message);
        end
        Q.iodc{i} = o;
    end
    L0 = LL.sing;
    Q.errors = { err_('Lens(R=[50])', @() Lens('R', 50)), ...
        err_('Lens(R=[50 0])', @() Lens('R', [50 0])), ...
        err_('Lens(R=[50 -50],K=[0])', @() Lens('R', [50 -50], 'K', 0)), ...
        err_('Lens(R=[50 -50],t=[1 2])', @() Lens('R', [50 -50], 't', [1 2])), ...
        err_('Lens(R=[50 -50],t=0)', @() Lens('R', [50 -50], 't', 0)), ...
        err_('Lens(R=[50 -50 60],t=[1 2])', @() Lens('R', [50 -50 60], 't', [1 2])), ...
        err_('Lens(R=[50 -50],glass={0.9})', @() Lens('R', [50 -50], 'glass', {0.9})), ...
        err_('Lens(R=[50 -50],glass={[1.5 1.6]})', @() Lens('R', [50 -50], 'glass', {[1.5 1.6]})), ...
        err_('Lens(R=[50 -50],glass={struct(name)})', @() Lens('R', [50 -50], 'glass', {struct('name', 'x')})), ...
        err_('Lens(R=[50 -50],semidia=[5])', @() Lens('R', [50 -50], 'semidia', 5)), ...
        err_('Lens(R=[50 -50],semidia=[5 -5])', @() Lens('R', [50 -50], 'semidia', [5 -5])), ...
        err_('Lens(R=[50 -50],surf_names={a})', @() Lens('R', [50 -50], 'surf_names', {'a'})), ...
        err_('Lens(R=[50 -50],glass={NOPE}).index', @() index_(Lens('R', [50 -50], 'glass', {'NOPE'}))), ...
        err_('Lens().paraxial', @() paraxial_(Lens())), ...
        err_('sing.scale(0)', @() L0.scale(0)), ...
        err_('sing.scale(-1)', @() L0.scale(-1)), ...
        err_('sing.sag(3,1)', @() L0.sag(3, 1)) };
    Ld = Lens();
    Q.default = lens_(Ld);
    REF.lens = Q;

    % ================= lens_pupils =================
    fprintf('export_d8: lens_pupils\n');
    LL.part = macos.design.lens_catalog('PAC095AR.14');
    lam = 587.5618;
    PU = {};
    for kk = {'sing', 'doub', 'trip', 'relay', 'row', 'part'}
        L = LL.(kk{1});  z = L.z;
        zs = [-10, 0, z(2), z(1) + 0.5 * L.t(1), z(end), z(end) + 5];
        for iz = 1:numel(zs)
            for obj = [Inf 300]
                PU{end + 1} = pup_(LL, kk{1}, lam, struct('stop', [zs(iz) 4], 'object', obj)); %#ok<AGROW>
                PU{end + 1} = pup_(LL, kk{1}, lam, struct('stop', [zs(iz) NaN], 'epd', 10, 'object', obj)); %#ok<AGROW>
            end
        end
    end
    PU{end + 1} = pup_(LL, 'sing', lam, struct('stop', [-10 4], 'image', 97.5));
    PU{end + 1} = pup_(LL, 'doub', 486.1327, struct('stop', [2 3], 'object', 150, 'image', 400));
    PU{end + 1} = pup_(LL, 'trip', 656.2725, struct('stop', [8 NaN], 'epd', 12.5));
    PU{end + 1} = pup_(LL, 'sing', lam, struct('stop', [-10 NaN]));
    PU{end + 1} = pup_(LL, 'sing', lam, struct('stop', [-10 NaN], 'epd', -5));
    PU{end + 1} = pup_(LL, 'sing', lam, struct('stop', [-10 4], 'object', -20));
    PU{end + 1} = pup_(LL, 'sing', lam, struct('stop', [-10 4], 'object', 0));
    PU{end + 1} = pup_(LL, 'sing', lam, struct('epd', 10));
    PU{end + 1} = pup_(LL, 'sing', 0, struct('stop', [-10 4]));
    Pf = LL.sing.paraxial(lam);
    PU{end + 1} = pup_(LL, 'sing', lam, struct('stop', [-Pf.ffl 4]));               % stop at the front focus
    PU{end + 1} = pup_(LL, 'sing', lam, struct('stop', [-10 4], 'object', Pf.ffl));  % object at the front focus
    PU{end + 1} = pup_(LL, 'sing', lam, struct('stop', [LL.sing.z(end) + Pf.bfl, 4])); % stop at the rear focus
    REF.pupils = PU;

    % ================= lens_emit =================
    fprintf('export_d8: lens_emit\n');
    zd = LL.doub.z;  zt = LL.trip.z;  zp = LL.part.z;
    cal1 = struct('fields_deg', [0 2 5], 'var_R', [1 3], 'var_pos', 2, 'var_fp', true);
    cal2 = struct('max_iters', 50, 'tol', 1e-9, 'ray_grid', 21, 'fov_weights', [1 2 3], 'fields_deg', [0 2 5], ...
                  'fex', false);
    cal3 = struct('wavelengths_nm', [486.1327 587.5618 656.2725]);
    cal4 = struct('var_fp', false);
    cal5 = struct('var_R', [2 3 5], 'var_pos', [1 6], 'fields_deg', [5 0 2.5]);
    EM = { {'sing', lam, struct('stop', [-10 NaN], 'epd', 20), struct()}, ...
           {'sing', lam, struct('stop', [-10 NaN], 'epd', 20), struct('nGridpts', 33, 'standoff', 50, 'title', 'my title', 'stop_clips', true)}, ...
           {'sing', lam, struct('stop', [-10 4], 'image', 97.5), struct()}, ...
           {'sing', lam, struct('stop', [-10 NaN], 'epd', 20), struct('apertures', true)}, ...
           {'sing', lam, struct('stop', [-10 NaN], 'epd', 10, 'object', 300), struct()}, ...
           {'sing', lam, struct('stop', [-10 NaN], 'epd', 10, 'object', 300), struct('calib', struct('var_R', 1, 'var_fp', true))}, ...
           {'sing', lam, struct('stop', [-10 NaN], 'epd', 10, 'object', 300), struct('calib', struct('fields_deg', [0 1]))}, ...
           {'sing', lam, struct('stop', [-10 NaN], 'epd', 10, 'object', 5), struct()}, ...
           {'sing', lam, struct('stop', [-10 NaN], 'epd', 20), struct('calib', struct('var_R', 2))}, ...
           {'sing', lam, struct('stop', [-10 NaN], 'epd', 20), struct('calib', struct('var_q', 2))}, ...
           {'doub', lam, struct('stop', [0 NaN], 'epd', 20), struct()}, ...
           {'doub', lam, struct('stop', [zd(2) 5]), struct()}, ...
           {'doub', lam, struct('stop', [zd(2) 5]), struct('stop_after', 1)}, ...
           {'doub', lam, struct('stop', [zd(2) 5]), struct('stop_after', 2)}, ...
           {'doub', lam, struct('stop', [zd(3) NaN], 'epd', 20), struct()}, ...
           {'doub', lam, struct('stop', [zd(3) NaN], 'epd', 20), struct('stop_after', 2)}, ...
           {'doub', lam, struct('stop', [zd(3) NaN], 'epd', 20), struct('stop_after', 1)}, ...
           {'doub', lam, struct('stop', [zd(3) NaN], 'epd', 20), struct('stop_after', 1.5)}, ...
           {'doub', lam, struct('stop', [zd(3) NaN], 'epd', 20), struct('stop_after', 4)}, ...
           {'doub', lam, struct('stop', [zd(3) NaN], 'epd', 20), struct('stop_after', -1)}, ...
           {'doub', lam, struct('stop', [1 5]), struct()}, ...
           {'doub', lam, struct('stop', [-5 NaN], 'epd', 20), struct('calib', cal1)}, ...
           {'doub', lam, struct('stop', [-5 NaN], 'epd', 20), struct('calib', cal2)}, ...
           {'doub', lam, struct('stop', [-5 NaN], 'epd', 20), struct('calib', cal3)}, ...
           {'doub', 486.1327, struct('stop', [-5 NaN], 'epd', 20), struct('calib', cal3)}, ...
           {'doub', lam, struct('stop', [-5 NaN], 'epd', 20), struct('calib', cal4)}, ...
           {'doub', lam, struct('stop', [-5 NaN], 'epd', 20), struct('calib', struct('fields_deg', [0 2], 'fov_weights', [1 2 3]))}, ...
           {'doub', lam, struct('stop', [-5 NaN], 'epd', 20), struct('calib', struct('fields_deg', [0 2], 'fov_weights', [1 0]))}, ...
           {'doub', lam, struct('stop', [-5 NaN], 'epd', 20), struct('standoff', 5, 'calib', struct('var_pos', 1))}, ...
           {'trip', lam, struct('stop', [zt(2) + 3, 6]), struct()}, ...
           {'trip', lam, struct('stop', [zt(2) + 3, 6]), struct('apertures', false)}, ...
           {'trip', lam, struct('stop', [zt(2) + 3, 6]), struct('stop_clips', true, 'nGridpts', 21)}, ...
           {'trip', lam, struct('stop', [zt(2), 6]), struct()}, ...
           {'trip', lam, struct('stop', [zt(3), 6]), struct()}, ...
           {'trip', lam, struct('stop', [zt(2) + 3, 6]), struct('calib', cal5)}, ...
           {'row', lam, struct('stop', [-5 NaN], 'epd', 20), struct()}, ...
           {'relay', 700, struct('stop', [1 2]), struct()}, ...
           {'conic', lam, struct('stop', [-3 5]), struct('title', 'conic faces')}, ...
           {'named', lam, struct('stop', [4 NaN], 'epd', 8), struct()}, ...
           {'part', 632.8, struct('stop', [zp(end) NaN], 'epd', 60), struct('nGridpts', 63, 'stop_clips', true)}, ...
           {'part', 632.8, struct('stop', [zp(end) NaN], 'epd', 60), struct('nGridpts', 63, 'stop_clips', true, 'stop_after', 2)}, ...
           {'part', 632.8, struct('stop', [0 NaN], 'epd', 60), struct('stop_after', 0)}, ...
           {'part', 632.8, struct('stop', [0 NaN], 'epd', 60), struct('stop_after', 1)}, ...
           {'part', 632.8, struct('stop', [zp(2) NaN], 'epd', 60), struct()}, ...
           {'sing', lam, struct('stop', [-10 NaN], 'epd', 10, 'object', 40), struct()}, ...
           {'doub', lam, struct('stop', [-2 3], 'object', 25), struct('nGridpts', 21)} };
    REF.emit = cell(1, numel(EM));
    for i = 1:numel(EM)
        REF.emit{i} = emit_(LL, EM{i}, fullfile(tmp, sprintf('emit%d.in', i)));
    end
    REF.emit_badpath = emit_(LL, EM{1}, fullfile(tmp, 'no_such_folder', 'x.in'));

    % ================= lens_eval =================
    fprintf('export_d8: lens_eval\n');
    macos.init(128);
    g33 = struct('nGridpts', 33);
    th = {{0}, {2}, {5}, {0}};
    EV = { {{'sing', lam, struct('stop', [-10 NaN], 'epd', 20), g33}, th}, ...
           {{'sing', lam, struct('stop', [3 NaN], 'epd', 20), g33}, th}, ...
           {{'sing', lam, struct('stop', [20 NaN], 'epd', 20), g33}, th}, ...
           {{'sing', lam, struct('stop', [-10 4], 'image', 97.5), g33}, {{0}, {3}}}, ...
           {{'doub', lam, struct('stop', [0 NaN], 'epd', 20), g33}, ...
              {{0}, {2}, {2, 'lambda_nm', 486.1327}, {2, 'standoff', 500}, {2, 'standoff', 1}, {5, 'lambda_nm', 656.2725, 'standoff', 300}}}, ...
           {{'trip', lam, struct('stop', [zt(2) + 3, 6]), struct('nGridpts', 33, 'stop_clips', true)}, {{0}, {4}, {8}, {12}}}, ...
           {{'trip', lam, struct('stop', [zt(2) + 3, 9]), struct('nGridpts', 33)}, {{0}, {8}, {20}}}, ...
           {{'row', lam, struct('stop', [-5 NaN], 'epd', 20), g33}, th}, ...
           {{'relay', 700, struct('stop', [1 2]), g33}, {{0}, {1}}}, ...
           {{'part', 632.8, struct('stop', [zp(end) NaN], 'epd', 60), struct('nGridpts', 63, 'stop_clips', true)}, {{0}, {5}}}, ...
           {{'part', 632.8, struct('stop', [zp(end) NaN], 'epd', 60), struct('nGridpts', 63, 'stop_clips', true, 'stop_after', 2)}, {{0}, {5}}}, ...
           {{'sing', lam, struct('stop', [-10 NaN], 'epd', 10, 'object', 300), g33}, {{0}, {0, 'lambda_nm', 500}, {1}, {0}}}, ...
           {{'doub', lam, struct('stop', [-5 NaN], 'epd', 20), struct('nGridpts', 33, 'calib', cal1)}, {{0}, {5}}}, ...
           {{'sing', lam, struct('stop', [-150 NaN], 'epd', 20), g33}, {{0}, {2}, {0}}}, ...
           {{'sing', lam, struct('stop', [-300 NaN], 'epd', 20), g33}, {{0}, {2}}}, ...
           {{'doub', lam, struct('stop', [-200 NaN], 'epd', 20), g33}, {{0}, {1}, {3}}}, ...
           {{'sing', lam, struct('stop', [-99 NaN], 'epd', 20), g33}, {{0}, {2}}}, ...
           {{'named', lam, struct('stop', [4 NaN], 'epd', 8), g33}, {{0}, {2}}} };
    REF.eval = cell(1, numel(EV));
    for i = 1:numel(EV)
        f = fullfile(tmp, sprintf('eval%d.in', i));
        o = emit_(LL, EV{i}{1}, f);
        o.steps = steps_(f, o.Eraw, o.P, EV{i}{2});
        REF.eval{i} = rmfield(o, {'Eraw', 'P'});
    end
    for i = 1:numel(REF.emit), REF.emit{i} = rmfield(REF.emit{i}, {'Eraw', 'P'}); end
    REF.emit_badpath = rmfield(REF.emit_badpath, {'Eraw', 'P'});

    % ================= cass_camera, camera_emit =================
    fprintf('export_d8: cass_camera\n');
    MR = struct('R1', 933.7886403, 'K1', -1.009724001, 'R2', 156.59354, 'K2', -1.932283999, 'sep', 400.25416);
    MRn = MR;  MRn.R1 = -MR.R1;  MRn.R2 = -MR.R2;
    MRbad = rmfield(MR, 'K2');
    MRfar = MR;  MRfar.sep = 500;
    relA = Lens('R', [-42.41546 31.5595 553.32376], 't', [1.50114 3.9497], 'glass', {1.61783, 1.657863}, 'name', 'RA');
    relB = Lens('R', [-42.4 31.6 553], 't', [1.5 3.95], 'glass', {'SK10', 'SF19'}, 'name', 'RB');
    relC = Lens('R', [Inf -80], 't', 3, 'glass', {'N-BK7'}, 'name', 'RC', 'surf_names', {'c_flat', 'c_pow'});
    relW = Lens('R', [-42.4 31.6 553], 't', [1.5 3.95], 'glass', {1.6, 1.65}, 'name', 'RW');
    CA = struct();
    CA.c_cass = {'family', 'cassegrain', 'D', 350, 'primary_fnum', 1.334, 'telescope_fnum', 9, 'bfd', 47, 'obscuration', 0.27};
    CA.c_rc = {'family', 'rc', 'D', 350, 'primary_fnum', 1.334, 'telescope_fnum', 9, 'bfd', 47, 'obscuration', 0.27};
    CA.c_rc0 = {'primary_fnum', 1.5, 'telescope_fnum', 8, 'bfd', 60};
    CA.c_relay = {'mirrors', MR, 'relay', {relA, 39.88054}, 'obscuration', 0.27};
    CA.c_glass = {'mirrors', MR, 'relay', {relB, 40}, 'obscuration', 0.27};
    CA.c_opts = {'mirrors', MRn, 'relay', {relB, 40}, 'K1', -1.02, 'K2', -2.1, 'image', 120, 'field_deg', 0.2, ...
                 'name', 'cam5', 'lambda_nm', 550, 'D', 300, 'obscuration', 0.3};
    CA.c_two = {'mirrors', MR, 'relay', {relA, 39.88054; relC, 60}, 'obscuration', 0.27, 'name', 'two'};
    CA.c_hole = {'mirrors', MR, 'relay', {relW, 40}, 'obscuration', 0.005, 'field_deg', 0.2};
    CA.c_K1only = {'family', 'cassegrain', 'D', 200, 'primary_fnum', 2, 'telescope_fnum', 12, 'bfd', 30, 'K1', -1.1};
    CA.e_nofnum = {'D', 350, 'primary_fnum', 1.334};
    CA.e_field = {'mirrors', MRbad};
    CA.e_sep = {'mirrors', MRfar};
    CA.e_relay3 = {'mirrors', MR, 'relay', {relA, 40, 1}};
    CA.e_notlens = {'mirrors', MR, 'relay', {struct('R', 1), 40}};
    CA.e_overlap = {'mirrors', MR, 'relay', {relA, 40; relC, 42}};
    CA.e_front = {'mirrors', MR, 'relay', {relA, -5}};
    CA.e_obs = {'mirrors', MR, 'obscuration', 1};
    CA.e_D = {'mirrors', MR, 'D', -1};
    CA.e_family = {'family', 'gregorian', 'D', 350, 'primary_fnum', 1.334, 'telescope_fnum', 9, 'bfd', 47};
    ck = fieldnames(CA);
    CAM = struct();  CC = struct();
    CAM.keys = ck;
    CAM.cases = cell(1, numel(ck));
    for i = 1:numel(ck)
        o = struct('key', ck{i}, 'args', {cam_args_(CA.(ck{i}))}, 'C', [], 'warn', [], 'err', []);
        lastwarn('', '');
        ws = warning('off', 'macos:design:cass_camera:hole');
        try
            a = CA.(ck{i});
            C = macos.design.cass_camera(a{:});
            CC.(ck{i}) = C;
            o.C = cam_(C);
        catch me
            o.err = struct('id', me.identifier, 'msg', me.message);
        end
        warning(ws);
        [wm, wid] = lastwarn();
        o.warn = struct('id', wid, 'msg', wm);
        CAM.cases{i} = o;
    end
    fprintf('export_d8: camera_emit\n');
    k1 = struct('fields_deg', [0 0.2], 'var_K', 2, 'var_sep', true, 'var_R', [1 3], 'var_fp', true);
    k2 = struct('var_K', [1 2], 'var_pos', 2, 'max_iters', 100, 'tol', 1e-10, 'ray_grid', 31, 'fov_weights', [1 1.5], ...
                'fields_deg', [0 0.2], 'fex', false, 'wavelengths_nm', [500 700 900]);
    CE = { {'c_cass', struct()}, {'c_cass', struct('nGridpts', 129)}, {'c_rc', struct('standoff', 250, 'title', 'a title')}, ...
           {'c_rc0', struct()}, {'c_relay', struct('nGridpts', 17)}, {'c_glass', struct()}, {'c_opts', struct()}, ...
           {'c_two', struct()}, {'c_hole', struct()}, {'c_K1only', struct()}, ...
           {'c_glass', struct('calib', k1)}, {'c_glass', struct('calib', k2)}, ...
           {'c_glass', struct('calib', struct('var_fp', false))}, ...
           {'c_cass', struct('calib', struct('var_K', [1 2], 'var_sep', true, 'var_fp', true))}, ...
           {'c_two', struct('calib', struct('var_R', [1 5], 'var_pos', [2 4], 'fields_deg', [0.1 0 0.2]))}, ...
           {'c_glass', struct('calib', struct('var_R', 2, 'var_pos', 2))}, ...
           {'c_glass', struct('calib', struct('var_R', 4))}, ...
           {'c_glass', struct('calib', struct('var_pos', 0))}, ...
           {'c_glass', struct('calib', struct('var_K', 3))}, ...
           {'c_glass', struct('calib', struct('var_q', 1))}, ...
           {'c_glass', struct('calib', struct('fields_deg', [0 0.2], 'fov_weights', 1))}, ...
           {'c_two', struct('calib', struct('var_R', 4))}, ...
           {'c_cass', struct('calib', struct('var_R', 1))}, ...
           {'c_cass', struct('nGridpts', 0)}, {'c_cass', struct('nGridpts', 2.5)}, {'c_cass', struct('standoff', 0)} };
    CAM.emit = cell(1, numel(CE));
    for i = 1:numel(CE)
        CAM.emit{i} = cemit_(CC, CE{i}, fullfile(tmp, sprintf('cam%d.in', i)));
    end
    CAM.emit_badpath = cemit_(CC, CE{1}, fullfile(tmp, 'no_such_folder', 'x.in'));
    fprintf('export_d8: lens_eval on the cameras\n');
    g63 = struct('nGridpts', 63);
    CV = { {'c_cass', g63, {{0}, {0.005}, {0.05}}}, {'c_rc', g63, {{0}, {0.005}, {0.05}}}, ...
           {'c_relay', struct('nGridpts', 17), {{0}, {0.002}}}, {'c_glass', g63, {{0}, {0.1}, {0.2}, {0.2, 'lambda_nm', 500}}}, ...
           {'c_two', g63, {{0}, {0.1}}}, {'c_opts', g63, {{0}, {0.2}}} };
    CAM.eval = cell(1, numel(CV));
    for i = 1:numel(CV)
        f = fullfile(tmp, sprintf('cameval%d.in', i));
        o = cemit_(CC, CV{i}(1:2), f);
        o.steps = steps_(f, o.Eraw, o.Eraw.P, CV{i}{3});
        CAM.eval{i} = rmfield(o, 'Eraw');
    end
    for i = 1:numel(CAM.emit), CAM.emit{i} = rmfield(CAM.emit{i}, 'Eraw'); end
    CAM.emit_badpath = rmfield(CAM.emit_badpath, 'Eraw');
    REF.cam = CAM;

    REF = strip_(clean_(REF), tmp, fileparts(fileparts(S0.file)));
    REF = strip_(REF, tmp, fileparts(which('macos.design.lens_catalog')));
    save(fullfile(outdir, 'd8_ref.mat'), 'REF', '-v7');
    d = dir(fullfile(outdir, 'd8_ref.mat'));
    fprintf('export_d8: wrote d8_ref.mat, %d bytes\n', d.bytes);
    fprintf('export_d8: glass table %d names of %d lines, all real %d\n', numel(REF.glass.table.names), ...
            REF.glass.table.n_lines, REF.glass.n_all_real);
    fprintf('export_d8: pupils %d cases, %d refused\n', numel(REF.pupils), nnz(cellfun(@(c) ~isempty(c.err), REF.pupils)));
    fprintf('export_d8: emit %d cases, %d refused, %d warned\n', numel(REF.emit), ...
            nnz(cellfun(@(c) ~isempty(c.err), REF.emit)), nnz(cellfun(@(c) ~isempty(c.warn.id), REF.emit)));
    nv = 0;  ns = 0;  nl = 0;
    for i = 1:numel(REF.eval)
        for j = 1:numel(REF.eval{i}.steps)
            s = REF.eval{i}.steps{j};  ns = ns + 1;
            if isempty(s.err), nv = nv + s.F.xp_virtual;  nl = nl + (s.F.nLost > 0); end
        end
    end
    fprintf('export_d8: eval %d steps, %d with a virtual exit pupil, %d with lost rays\n', ns, nv, nl);
    fprintf('export_d8: cameras %d cases, %d refused; emit %d cases, %d refused\n', numel(REF.cam.cases), ...
            nnz(cellfun(@(c) ~isempty(c.err), REF.cam.cases)), numel(REF.cam.emit), ...
            nnz(cellfun(@(c) ~isempty(c.err), REF.cam.emit)));
    fprintf('export_d8: DONE\n');
end

% ---------------------------------------------------------------------------------------------------------
function o = glass_case_(a)
    o = struct('name', {a{1}}, 'lam', a{2}, 'opts', {a(3:end)}, 'n', [], 'S', [], 'err', []);
    try
        [n, S] = macos.design.glass(a{:});
        o.n = n;  o.S = S;
    catch me
        o.err = struct('id', me.identifier, 'msg', me.message);
    end
end

function A = lens_args_(row)
    A = struct();
    A.sing = struct('R', [51.68 Inf], 't', 5, 'glass', {{'N-BK7'}}, 'D', 25, 'name', 'sing');
    A.doub = struct('R', [61.47 -44.64 -129.94], 't', [6 2.5], 'glass', {{'N-BK7', 'N-SF6'}}, 'D', 25, 'name', 'doub');
    A.trip = struct('R', [40 -200 -45 38 150 -42], 'K', [0 -0.5 0 0.3 0 -1.2], 't', [5 6 1.5 7 5], ...
        'glass', {{'SK16', 'air', 'F4', 'AIR', 'SK16'}}, 'D', 20, 'semidia', [10 10 8 8 9.5 9.5], ...
        'surf_names', {{'a1', 'a2', 'b1', 'b2', 'c1', 'c2'}}, 'name', 'trip', 'source', 'a test triplet');
    A.relay = struct('R', [-42.41546 31.5595 553.32376], 't', [1.50114 3.9497], 'glass', {{1.61783, 1.657863}}, ...
        'D', 12, 'name', 'relay');
    A.row = struct('R', [80 -60], 't', 4, 'glass', {{row}}, 'D', 30, 'semidia', [15 14]);
    A.conic = struct('R', [20 -25], 'K', [-2.3 4.0], 't', 9, 'glass', {{'N-BK7'}}, 'D', 30, 'name', 'conic');
    A.bare = struct('R', [30 -30], 't', 3);
    A.named = struct('R', [Inf 35 -35 Inf], 't', [2 3 2], 'glass', {{'F4', 1, 'CaF2'}}, 'D', 18, 'name', 'named');
end

function L = make_(a)
    f = fieldnames(a);
    c = cell(1, 2 * numel(f));
    for i = 1:numel(f), c{2 * i - 1} = f{i};  c{2 * i} = a.(f{i}); end
    L = macos.design.Lens(c{:});
end

function s = lens_(L)
    s = struct('R', L.R, 'K', L.K, 't', L.t, 'glass', {L.glass}, 'D', L.D, 'semidia', L.semidia, ...
        'surf_names', {L.surf_names}, 'name', L.name, 'source', L.source, 'N', L.N, 'z', L.z, 'span', L.span);
end

function n = index_(L), n = L.index(500); end
function p = paraxial_(L), p = L.paraxial(500); end

function o = try_(f)
    o = struct('out', [], 'err', []);
    try
        o.out = f();
    catch me
        o.err = struct('id', me.identifier, 'msg', me.message);
    end
end

function c = nv_(s)
    f = fieldnames(s);
    c = cell(1, 2 * numel(f));
    for i = 1:numel(f), c{2 * i - 1} = f{i};  c{2 * i} = s.(f{i}); end
end

function o = pup_(LL, key, lam, opts)
    o = struct('lens', key, 'lam', lam, 'opts', opts, 'P', [], 'err', []);
    try
        a = nv_(opts);
        o.P = macos.design.lens_pupils(LL.(key), lam, a{:});
    catch me
        o.err = struct('id', me.identifier, 'msg', me.message);
    end
end

function o = emit_(LL, c, path)
    o = struct('lens', c{1}, 'lam', c{2}, 'pup', c{3}, 'opts', c{4}, 'text', '', 'E', [], 'Eraw', [], 'P', [], ...
               'warn', [], 'err', []);
    lastwarn('', '');
    ws = warning('off', 'macos:design:lens_emit:stopSide');
    try
        a = nv_(c{3});
        o.P = macos.design.lens_pupils(LL.(c{1}), c{2}, a{:});
        a = nv_(c{4});
        E = macos.design.lens_emit(LL.(c{1}), o.P, path, a{:});
        o.Eraw = E;
        o.E = E;  o.E.path = 'DECK';
        o.text = fileread(path);
    catch me
        o.err = struct('id', me.identifier, 'msg', me.message);
        if isfile(path), o.text = fileread(path); end       % what was written before the refusal
    end
    warning(ws);
    [wm, wid] = lastwarn();
    o.warn = struct('id', wid, 'msg', wm);
end

function o = cemit_(CC, c, path)
    o = struct('cam', c{1}, 'opts', c{2}, 'text', '', 'E', [], 'Eraw', [], 'err', []);
    try
        a = nv_(c{2});
        E = macos.design.camera_emit(CC.(c{1}), path, a{:});
        o.Eraw = E;
        o.E = E;  o.E.path = 'DECK';
        o.text = fileread(path);
    catch me
        o.err = struct('id', me.identifier, 'msg', me.message);
        if isfile(path), o.text = fileread(path); end
    end
end

function st = steps_(deck, E, P, calls)
    st = cell(1, numel(calls));
    if isempty(E), return; end
    macos.load_rx(deck);
    for j = 1:numel(calls)
        a = calls{j};
        s = struct('theta', a{1}, 'opts', {a(2:end)}, 'F', [], 'err', []);
        try
            s.F = macos.design.lens_eval(E, P, a{:});
        catch me
            s.err = struct('id', me.identifier, 'msg', me.message);
        end
        st{j} = s;
    end
end

function a = cam_args_(a)
    for i = 2:2:numel(a)
        if strcmp(a{i - 1}, 'relay')
            r = a{i};
            for j = 1:size(r, 1)
                if isa(r{j, 1}, 'macos.design.Lens'), r{j, 1} = lens_(r{j, 1}); end
            end
            a{i} = r;
        end
    end
end

function C = cam_(C)
    r = C.relay;
    for j = 1:size(r, 1), r{j, 1} = lens_(r{j, 1}); end
    C.relay = r;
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
    elseif isa(x, 'macos.design.Lens')
        y = lens_(x);
    else
        y = ['<' class(x) '>'];
    end
end

function y = strip_(x, tmp, datadir)
%STRIP_  No machine path in the record: the temporary folder and the folder above the glass table are cut out
%   of every text (a file name keeps its base name; the glass table reads 'data/macos_glass_list.txt').  A second
%   call cuts the library's own folder, so the lens catalogue reads 'lens_catalog.txt'.
    if isstruct(x)
        y = x;
        f = fieldnames(x);
        for k = 1:numel(x)
            for i = 1:numel(f)
                y(k).(f{i}) = strip_(x(k).(f{i}), tmp, datadir);
            end
        end
    elseif iscell(x)
        y = cellfun(@(c) strip_(c, tmp, datadir), x, 'UniformOutput', false);
    elseif ischar(x) && isrow(x)
        y = strrep(strrep(x, [tmp filesep], ''), [datadir filesep], '');
    else
        y = x;
    end
end
