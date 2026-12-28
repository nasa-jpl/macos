function export_d9b(outdir)
%EXPORT_D9B  Known answers for step D9 of the design port, the small functions that need no engine:
%   macos.design.thinfilm_rt, pbs_macneille, ideal_lens, ideal_lens_emit.
%   export_d9b(OUTDIR) writes OUTDIR/d9b_ref.mat (one variable REF, format v7).  The path must already hold the
%   library (mmacos_setup).  Run once by the lead; the Python tests read the file and never start MATLAB.
%   Lengths in the prescription's unit (mm in every case here), angles in degrees, a layer's index N = n - 1i*k.
%
%   REF.thinfilm  a cell: .layers (L x 2, complex) .n_inc .n_sub .aoi .lambda .out (the function's struct) or .err
%   REF.pbs       a cell: .args (name-value) .S (the function's struct, with .rt) or .err
%   REF.ideal     a cell: .args .L or .err
%   REF.emit      a cell: .lens (index into REF.ideal, 1-based) .args (what follows L in the call) .text or .err
    REF = struct();
    REF.made = char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm'));
    REF.matlab = version;
    lam = 6.328e-4;
    P0 = macos.design.pbs_macneille();
    Pq = macos.design.pbs_macneille('design', 'qw');
    Pk = macos.design.pbs_macneille('kH', 1e-3, 'kL', 5e-4);
    stack = @(S) [S.layers(:, 1) - 1i * S.layers(:, 2), S.thk];
    mgf2 = [1.38, lam / (4 * 1.38)];
    metal = [0.2 - 3.4i, 50e-6];
    gap = [1.0, 2e-4];
    two = [2.35, lam / (4 * 2.35); 1.38, lam / (4 * 1.38)];
    lossy = [2.35 - 0.01i, 1.1e-4; 1.45 - 0.002i, 0.9e-4; 2.35 - 0.01i, 1.1e-4];
    TF = {};
    for aoi = [0 30 56.309932474020215 80]
        TF{end + 1} = {zeros(0, 2), 1.0, 1.5, aoi, lam}; %#ok<AGROW>
    end
    for aoi = [0 20 45 70]
        TF{end + 1} = {mgf2, 1.0, 1.5168, aoi, lam}; %#ok<AGROW>
        TF{end + 1} = {two, 1.0, 1.5168, aoi, lam}; %#ok<AGROW>
        TF{end + 1} = {metal, 1.0, 1.5, aoi, lam}; %#ok<AGROW>
        TF{end + 1} = {lossy, 1.0, 1.52, aoi, 5.5e-4}; %#ok<AGROW>
    end
    for aoi = [40 44 45 46 50]
        TF{end + 1} = {stack(P0), P0.n_glass, P0.n_glass, aoi, lam}; %#ok<AGROW>
        TF{end + 1} = {stack(Pq), Pq.n_glass, Pq.n_glass, aoi, lam}; %#ok<AGROW>
        TF{end + 1} = {stack(Pk), Pk.n_glass, Pk.n_glass, aoi, lam}; %#ok<AGROW>
    end
    for l2 = [5.0e-4 6.0e-4 7.0e-4]
        TF{end + 1} = {stack(P0), P0.n_glass, P0.n_glass, 45, l2}; %#ok<AGROW>
    end
    TF{end + 1} = {zeros(0, 2), 1.5, 1.0, 30, lam};          % glass to air below the critical angle
    TF{end + 1} = {zeros(0, 2), 1.5, 1.0, 60, lam};          % total internal reflection
    TF{end + 1} = {gap, 1.5, 1.5, 60, lam};                  % frustrated total internal reflection
    TF{end + 1} = {gap, 1.5, 1.5, 30, lam};
    TF{end + 1} = {mgf2, 1.0, 1.5 - 0.3i, 0, lam};           % an absorbing substrate
    TF{end + 1} = {mgf2, 1.0, 1.5 - 0.3i, 45, lam};
    TF{end + 1} = {[1.38, 0], 1.0, 1.5, 30, lam};            % a layer of no thickness
    TF{end + 1} = {mgf2, 1.0, 1.5, 90, lam};                 % grazing
    TF{end + 1} = {[1.38 1e-4 0], 1.0, 1.5, 0, lam};         % refused: three columns
    TF{end + 1} = {mgf2, 1.0, 1.5, 0, 0};                    % refused: no wavelength
    TF{end + 1} = {mgf2, 1.0, 1.5, 0, -lam};
    REF.thinfilm = cell(1, numel(TF));
    for i = 1:numel(TF)
        a = TF{i};
        o = struct('layers', complex(a{1}), 'n_inc', complex(a{2}), 'n_sub', complex(a{3}), 'aoi', a{4}, ...
                   'lambda', a{5}, 'layers_isreal', isreal(a{1}), 'out', [], 'err', []);
        try
            o.out = macos.design.thinfilm_rt(a{:});
        catch me
            o.err = struct('id', me.identifier, 'msg', me.message);
        end
        REF.thinfilm{i} = o;
    end

    PB = { {}, {'design', 'qw'}, {'design', 'symmetric'}, {'nperiod', 1}, {'nperiod', 2}, {'nperiod', 3}, ...
           {'nperiod', 4, 'design', 'qw'}, {'nperiod', 1, 'design', 'qw'}, {'nH', 2.4, 'nL', 1.38}, ...
           {'nH', 2.1, 'nL', 1.46, 'nperiod', 3}, {'kH', 1e-3, 'kL', 5e-4}, {'kH', 0.02}, {'aoi', 40}, {'aoi', 50}, ...
           {'aoi', 45.5, 'design', 'qw'}, {'n_glass', 1.6}, {'n_glass', 1.85}, {'n_glass', 1.5168, 'nperiod', 2}, ...
           {'lambda', 5.0e-4}, {'lambda', 1.064e-3, 'nperiod', 3, 'nH', 2.25, 'nL', 1.45}, ...
           {'nH', 1.3, 'nL', 1.4}, {'nH', 2.0, 'nL', 2.0}, {'nperiod', 5}, {'nperiod', 5, 'design', 'qw'}, ...
           {'n_glass', 2.2}, {'aoi', 80, 'n_glass', 1.9}, {'nperiod', 2.5}, {'nperiod', 0}, {'design', 'other'}, ...
           {'nH', -2}, {'kH', -1}, {'aoi', 0}, {'lambda', 0} };
    REF.pbs = cell(1, numel(PB));
    for i = 1:numel(PB)
        o = struct('args', {PB{i}}, 'S', [], 'err', []);
        try
            a = PB{i};
            o.S = macos.design.pbs_macneille(a{:});
        catch me
            o.err = struct('id', me.identifier, 'msg', me.message);
        end
        REF.pbs{i} = o;
    end

    IL = { {100, 25}, {-100, 25}, {250, 30, 'type', 'spherical'}, {250, 30, 'mode', 'collimate'}, ...
           {80, 20, 'n', 1.7}, {80, 20, 'n', 1.7, 'type', 'spherical', 'mode', 'collimate', 'name', 'L1'}, ...
           {50, 40, 'thickness', 12}, {50, 40, 'thickness', 12, 'edge_margin', 0}, {100, 25, 'edge_margin', 0}, ...
           {10, 40}, {10, 40, 'type', 'spherical'}, {500, 60, 'n', 1.5, 'name', 'collimator'}, ...
           {100, 25, 'thickness', 0.1}, {0, 25}, {100, 0}, {100, -5}, {100, 25, 'type', 'aspheric'}, ...
           {100, 25, 'mode', 'both'}, {100, 25, 'n', 1}, {100, 25, 'n', -1.5}, {NaN, 25}, {100, 25, 'thickness', -1} };
    REF.ideal = cell(1, numel(IL));
    LL = cell(1, numel(IL));
    for i = 1:numel(IL)
        o = struct('args', {IL{i}}, 'L', [], 'err', []);
        try
            a = IL{i};
            LL{i} = macos.design.ideal_lens(a{:});
            o.L = LL{i};
        catch me
            o.err = struct('id', me.identifier, 'msg', me.message);
        end
        REF.ideal{i} = o;
    end
    EM = { {1, {1, [0 0 0]}}, {1, {1, [0 0 0], [0 0 1]}}, {1, {5, [1 2 3], [0 1 1]}}, {2, {3, [0 0 -50], [0 0 1]}}, ...
           {3, {10, [10.5 -2.25 300], [1 0 0], 'fmt', '%.6E'}}, {6, {2, [0; 0; 12.5], [0; 0; 2]}}, ...
           {7, {1, [0 0 0], [0 0 1], 'fmt', '%.16E'}}, {10, {7, [0 0 0], [0.6 0 0.8]}}, {12, {1, [-3 4 1e3]}}, ...
           {1, {0, [0 0 0]}}, {1, {1.5, [0 0 0]}}, {1, {1, [0 0]}}, {1, {1, [0 0 0], [0 0 0]}}, ...
           {1, {1, 5}}, {1, {1, [0 0 0], 2}}, {2, {4, -2.5, -1}} };     % a scalar is expanded to three numbers
    REF.emit = cell(1, numel(EM));
    for i = 1:numel(EM)
        o = struct('lens', EM{i}{1}, 'args', {EM{i}{2}}, 'text', '', 'err', []);
        try
            a = EM{i}{2};
            o.text = macos.design.ideal_lens_emit(LL{EM{i}{1}}, a{:});
        catch me
            o.err = struct('id', me.identifier, 'msg', me.message);
        end
        REF.emit{i} = o;
    end
    save(fullfile(outdir, 'd9b_ref.mat'), 'REF', '-v7');
    d = dir(fullfile(outdir, 'd9b_ref.mat'));
    nr = @(c) nnz(cellfun(@(x) ~isempty(x.err), c));
    fprintf('export_d9b: wrote d9b_ref.mat, %d bytes\n', d.bytes);
    fprintf('export_d9b: thinfilm %d cases, %d refused; pbs %d, %d refused; ideal %d, %d refused; emit %d, %d refused\n', ...
            numel(REF.thinfilm), nr(REF.thinfilm), numel(REF.pbs), nr(REF.pbs), numel(REF.ideal), nr(REF.ideal), ...
            numel(REF.emit), nr(REF.emit));
    fprintf('export_d9b: DONE\n');
end
