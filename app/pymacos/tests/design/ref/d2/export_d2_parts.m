function export_d2_parts(refdir, mmroot)
%EXPORT_D2_PARTS  More known answers for step D2 of the design port, computed by the MATLAB library from the
%   states that export_d2 stored (REFDIR/d2a/d2a_run.mat and REFDIR/d2c/d2c_run.mat, and the stage decks beside
%   them).  Writes REFDIR/d2_parts.mat with one variable REF (format v7, no machine path).
%
%   export_d2_parts(REFDIR, MMROOT): MMROOT is the library's folder (app/mmacos of a macos checkout).
%
%   REF.(run).(stage), run = d2a | d2c, stage = s1 .. s5 (the stored deck text and the stored G of that stage):
%     .solve_fields   oi_fieldset(P, offset, P.nsolve)
%     .sc_center      oi_score(txt, G, solve_fields, 'anchor','center', 'resid',true)   (the solver's call)
%     .sc_rays        oi_score(txt, G, [0 offset], 'rays',true): the per-element ray states of the box centre
%     .clear_hull     oi_clear with P.clear_footprint = 'hull': .dmin, .d
%   REF.(run).s3.sc_newton   oi_score(txt, G, solve_fields, 'aiming','newton')
%   REF.(run).zseed          oi_zern_seed(s4.X, P): .zern, .asph;  .zseed_modes the same with 'modes',[4 13 25]
%   REF.(run).s3_start       the two start candidates of stage 3 (the driver's start_qmean_): .q_carry, .q_fresh
%   REF.(run).one.(stage)    ONE iteration of oi_solve (P.gn_iters = 1) from the state the driver gave that
%                            stage: .Xe (entry state), .X1 (returned state), .hist, and for comparison the full
%                            run's .rms0_run and .rms1_run (hist.rms0 and hist.rms_path(2) of the stored run).
%                            d2c: all five stages.  d2a: s2 and s3.
%
%   pose_ and start_qmean_ below are copies of the driver's local functions pose_stop_once_ and start_qmean_
%   (offset_imager.m): the driver does not export them.  All the optics is done by the library's own functions.
    run(fullfile(mmroot, 'mmacos_setup.m'));
    addpath(fullfile(mmroot, 'templates', '10_telescopes', 'offset_imager'));
    REF = struct();
    for tag = {'d2a', 'd2c'}
        t = tag{1};
        S = load(fullfile(refdir, t, [t '_run.mat']), 'OUT');
        OUT = S.OUT;  P = OUT.P;
        macos.init(P.model);
        R = struct();
        for k = 1:5
            sid = sprintf('s%d', k);
            st = OUT.(sid);
            off = P.offset_deg;  if k == 1, off = 0; end
            txt = fileread(fullfile(refdir, t, sprintf('%s_%s.in', t, sid)));
            F = oi_fieldset(P, off, P.nsolve);
            Q = struct();
            Q.offset_deg = off;
            Q.solve_fields = F;
            Q.sc_center = rmfield(oi_score(txt, st.G, F, 'anchor','center', 'resid',true), 'rays');
            sr = oi_score(txt, st.G, [0 off], 'rays', true);
            Q.sc_rays = sr.rays{1};
            Ph = P;  Ph.clear_footprint = 'hull';
            [dmin, d] = oi_clear(st.X, st.G, Ph, off);
            Q.clear_hull = struct('dmin', dmin, 'd', d);
            if k == 3
                Q.sc_newton = rmfield(oi_score(txt, st.G, F, 'aiming','newton'), 'rays');
            end
            R.(sid) = Q;
            fprintf('export_d2_parts: %s %s scores done\n', t, sid);
        end

        % the Zernike seed of stage 5
        Z = oi_zern_seed(OUT.s4.X, P);
        R.zseed = struct('zern', {Z.zern}, 'asph', Z.asph);
        Zm = oi_zern_seed(OUT.s4.X, P, 'modes', [4 13 25]);
        R.zseed_modes = struct('zern', {Zm.zern}, 'asph', Zm.asph);

        % the two start candidates of stage 3 (offset_imager.m, stage S3)
        Xc = OUT.s2.X;  Xc.fpa_refit = [0 0];  Xc.eliminate = 'R2R3';
        Xf = Xc;  Xs = oi_seed(P);
        Xf.K = Xs.K;  Xf.asph = Xs.asph;  Xf.R = Xs.R;
        R.s3_start = struct('q_carry', start_qmean_(Xc, P), 'q_fresh', start_qmean_(Xf, P));
        fprintf('export_d2_parts: %s stage-3 start candidates: carry %.6f nm, fresh %.6f nm\n', ...
                t, R.s3_start.q_carry, R.s3_start.q_fresh);

        % one iteration of each stage's solve from the driver's entry state
        P1 = P;  P1.gn_iters = 1;
        nowall = @(Xa, Ga) false;
        if strcmp(t, 'd2c'), todo = 1:5; else, todo = 2:3; end
        one = struct();
        for k = todo
            sid = sprintf('s%d', k);
            try
                switch k
                    case 1
                        Xe = oi_seed(P);  Xe.eliminate = 'R2R3';
                        [X1, h1] = oi_solve(Xe, P1, 'S1', 'offset', 0, 'target', P.s1_target_nm);
                    case 2
                        Xe = OUT.s1.X;  Xe.fpa_refit = [0 0];
                        Xe = pose_(Xe, P);
                        [X1, h1] = oi_solve(Xe, P1, 'fpa');
                    case 3
                        Xe = pose_(Xc, P);          % both stored runs started stage 3 from the carried design
                        [X1, h1] = oi_solve(Xe, P1, 'S3');
                    case 4
                        Xe = OUT.s3.X;  Xe.eliminate = 'R3';
                        [X1, h1] = oi_solve(Xe, P1, 'S4', 'walls', nowall, 'clear', true);
                    case 5
                        Xe = oi_zern_seed(OUT.s4.X, P);
                        [X1, h1] = oi_solve(Xe, P1, 'S5', 'walls', nowall, 'clear', true);
                end
                hr = OUT.(sid).hist;
                one.(sid) = struct('Xe', Xe, 'X1', X1, 'hist', h1, ...
                                   'rms0_run', hr.rms0, 'rms1_run', hr.rms_path(2));
                fprintf(['export_d2_parts: %s %s one iteration: rms0 %.9g (run %.9g), ' ...
                         'after %.9g (run %.9g), accepted %d\n'], t, sid, h1.rms0, hr.rms0, ...
                         h1.rms_path(end), hr.rms_path(2), h1.accepted);
            catch ME
                one.(sid) = struct('error', ME.message);
                fprintf('export_d2_parts: %s %s one iteration FAILED: %s\n', t, sid, ME.message);
            end
        end
        R.one = one;
        REF.(t) = R;
    end
    save(fullfile(refdir, 'd2_parts.mat'), 'REF', '-v7');
    fprintf('export_d2_parts: saved d2_parts.mat\n');
end

% =========================================================================
function X = pose_(X, P)
%POSE_  Copy of pose_stop_once_ (offset_imager.m), without its message.
    old = [];
    if isfield(X,'stopC') && ~isempty(X.stopC), old = X.stopC; end
    X.stop_fixed = false;
    [X, ~] = oi_close(X, P, 'offset_deg', P.offset_deg);
    X.stop_fixed = true;
    span = max(1e-3, abs(X.spacings(1)) + abs(X.spacings(3)));
    if ~isempty(old) && norm(X.stopC - old) > 2*span
        fprintf('export_d2_parts: pose_ kept the carried pose\n');
        X.stopC = old;
    end
end

function q = start_qmean_(X, P)
%START_QMEAN_  Copy of start_qmean_ (offset_imager.m).
    try
        [Xc, G] = oi_close(X, P, 'offset_deg', P.offset_deg);
        Xc.fpa = oi_apply_fpa(Xc);  G.fpa = Xc.fpa;
        D = Xc;
        D.EPD_m = P.EPD_m;  D.WL_m = P.lambda_m;
        D.sampling = P.sampling;  D.name = P.name;
        if isfield(P,'solve_sampling') && ~isempty(P.solve_sampling)
            D.sampling = P.solve_sampling;
        end
        sc = oi_score(oi_deck(D), G, oi_fieldset(P, P.offset_deg, P.nsolve), 'anchor','center');
        w = sc.wfe_cen_nm;
        q = sqrt(mean(w(isfinite(w)).^2));
        if ~isfinite(q), q = 1e9; end
    catch
        q = 1e9;
    end
end
