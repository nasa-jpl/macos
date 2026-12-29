function export_e2e_s2_helpers(outfile, mmroot, s1mat)
%EXPORT_E2E_S2_HELPERS  Known answers for the two library functions the end-to-end example's stage 2 adds to
%   what stage 1 needs: offner_layout (pure geometry) and zern_jacobian_solve (a Zernike figure solve on a
%   built telescope).
%
%   export_e2e_s2_helpers(OUTFILE, MMROOT, S1MAT): MMROOT is the library's folder (app/mmacos of a macos
%   checkout); S1MAT is the file stage 1 saved (s1_telescope.mat, with its deck beside it under the name the
%   spec holds).  Writes OUTFILE with one variable REF (format v7, no machine path):
%     REF.offner(k)   .R .h .fno, and either .legs .tilts .geom or .err (the error's identifier)
%     REF.zjs(k)      .name .elts .args (the option list as a cell) .out (what the function returned)
%                     .text (what it printed) .freeform (after the call: for each element of .elts the
%                     telescope's spec.elt(e).freeform) .seconds
%   Each zern_jacobian_solve case starts from the stage-1 telescope loaded anew.  Run once; the Python tests
%   read the file and never start MATLAB.
    run(fullfile(mmroot, 'mmacos_setup.m'));
    addpath(fullfile(mmroot, 'design', 'src'));
    REF = struct();

    % ---- offner_layout
    k = 0;
    for R = [2.0 1.0 3.5 0.8]
        for hr = [0.125 0.05 0.3 0.45]
            for fno = [18 8 30]
                k = k + 1;
                REF.offner(k) = offner_(R, hr * R, fno);
            end
        end
    end
    for c = {[2.0 1.0 18], [2.0 1.2 18], [1.0 0.4999 18], [2.0 1e-3 18], [2.0 0.25 2]}
        k = k + 1;
        REF.offner(k) = offner_(c{1}(1), c{1}(2), c{1}(3));
    end

    % ---- zern_jacobian_solve on the stage-1 telescope
    S = load(s1mat);
    am = pi / 180 / 60;
    F5 = 1.0 * am * [0 0; 1 0; -1 0; 0 1; 0 -1];
    F9 = 1.5 * am * [0 0; 1 0; -1 0; 0 1; 0 -1; 1 1; -1 -1; 1 -1; -1 1];
    pm = S.pm(:).';  lz = S.lz(:).';
    cases = { ...
        {'m1_default', pm(1), {'modes', S.P.modes, 'type', char(S.P.ztype), 'lmon', lz(1), 'fields', F5, 'iters', 2}}, ...
        {'m3_one_pass', pm(end), {'modes', S.P.modes, 'type', char(S.P.ztype), 'lmon', lz(end), 'fields', F5, 'iters', 1}}, ...
        {'all_few_modes', pm, {'modes', [4 5 9 10 11], 'type', char(S.P.ztype), 'lmon', lz, 'fields', F5, 'iters', 2}}, ...
        {'all_nine_fields', pm, {'modes', [3 4 5 9 10 11 12 13], 'type', char(S.P.ztype), 'lmon', lz, 'fields', F9, 'iters', 2, ...
                                 'lambda_rel', 1e-4, 'svd_rel', 1e-6}}, ...
        {'weights_alphas', pm(2:end), {'modes', [4 5 9 10 11 12 13], 'type', char(S.P.ztype), 'lmon', lz(2:end), 'fields', F5, ...
                                       'weights', [2 1 1 1 1], 'alphas', [1 0.5], 'iters', 2, 'dstep', 2.5e-7}}, ...
        {'quiet', pm(1), {'modes', [4 5 9 10 11], 'type', char(S.P.ztype), 'lmon', lz(1), 'fields', F5(1:3, :), 'iters', 1, 'quiet', true}} };
    for k = 1:numel(cases)
        c = cases{k};
        t = macos.design.Telescope.load_spec(s1mat);
        t.build();
        t0 = tic;
        txt = evalc('out = zern_jacobian_solve(t, c{2}, c{3}{:});');
        r = struct('name', c{1}, 'elts', c{2}, 'args', {c{3}}, 'out', out, 'text', txt, 'seconds', toc(t0));
        ff = cell(1, numel(c{2}));
        for j = 1:numel(c{2}), ff{j} = t.spec.elt(c{2}(j)).freeform; end
        r.freeform = ff;
        REF.zjs(k) = r;
        fprintf('zjs case %s: %.0f s, rank %d\n', c{1}, r.seconds, out.rank);
    end
    save(outfile, 'REF', '-v7');
    fprintf('export_e2e_s2_helpers: %d offner cases, %d solve cases, saved\n', numel(REF.offner), numel(REF.zjs));
end

function r = offner_(R, h, fno)
    r = struct('R', R, 'h', h, 'fno', fno, 'legs', [], 'tilts', [], 'geom', [], 'err', '');
    try
        [r.legs, r.tilts, r.geom] = offner_layout(R, h, 'fno', fno);
    catch ME
        r.err = ME.identifier;
    end
end
