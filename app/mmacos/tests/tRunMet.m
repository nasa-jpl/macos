classdef tRunMet < matlab.unittest.TestCase
    % MET stage runner (design/runners/run_met) + the shape-class
    % layout optimizer (macos.design.met_layout_opt) + the .in-file
    % rehydrator (macos.design.seg_from_rx), on the e5 PIE fixture
    % (center hexagon + 6 wedges = TWO shape classes).
    %
    % Checks:
    %   (1) seg_from_rx rebuilds frames/tiling from the .in alone
    %       (== the segment_rx in-memory struct)
    %   (2) met_layout_opt discovers the two boundary-congruence
    %       classes and REPLICATES one pattern per class: each wedge's
    %       launchers are IDENTICAL in its own face frame (Dave's
    %       shape-class rule -- congruent hardware)
    %   (3) run_met end-to-end (as-built + optimize with a trimmed
    %       grid): artifacts on disk, engine-FD == analytic dldx gate,
    %       Monte-Carlo == analytic merit
    properties
        seg
        jac
    end

    methods (TestClassSetup)
        function make(tc)
            here = fileparts(mfilename('fullpath'));
            res_root = repo_root_();   % the repository root
            addpath(fullfile(res_root, 'app', 'mmacos', 'design', 'runners'));
            tin = fullfile(res_root, 'tools', 'segmirmaker', 'test_in');
            bin = segmirmaker_bin();      % any built tree, not ifx only
            tc.assumeTrue(isfile(bin), 'SegMirMaker not built');
            macos.init(512);
            tc.seg = macos.design.segment_rx(fullfile(tin, 'e5mono.in'), ...
                'elt', 1, 'rings', 1, 'grid', 'Pie', 'gap', 50, ...
                'dofs', 6, 'meas_config', 1);
            % synthetic sensitivities .mat: a dw_dx_multi-shaped struct
            % (random but fixed) -- the runner's merit/products path is
            % pure linear algebra over it, so this exercises the code
            % without a multi-field harvest
            rng(11);
            elts = [tc.seg.seg_elts, 8, 11];      % m2 hub, fpa aft
            dofs = {'Rx','Ry','Rz','Tx','Ty','Tz'};
            cn = {};
            for k = [elts, 9]                      % +1 unsensed element
                for d = 1:6, cn{end+1} = sprintf('Elt %d %s', k, dofs{d}); end
            end
            ox = struct('dwdxall', randn(400, numel(cn)), ...
                        'channel_names', {cn});
            ox.dwdxall(3, :) = NaN;                % a masked field row
            % per-field blocks so run_met's tilt/non-tilt split runs:
            % one 20x20 field, column-major pixel order == row order
            ox.per_field_dwdx = {ox.dwdxall};
            ox.per_field_w_nom_2d = {zeros(20, 20)};
            ox.per_field_mask_2d = {true(20, 20)};   % every pixel carries a ray
            tc.jac = ox;
        end
    end

    methods (Test)
        function test_seg_from_rx_rehydrates(tc)
            old = cd(tc.seg.run.workdir); restore = onCleanup(@() cd(old));
            rh = macos.design.seg_from_rx(tc.seg.in, 'hx', tc.seg.hx);
            tc.verifyEqual(rh.nseg, tc.seg.nseg);
            tc.verifyEqual(rh.seg_elts, tc.seg.seg_elts);
            tc.verifyEqual(rh.grid, tc.seg.grid);
            tc.verifyEqual(rh.width, tc.seg.width, 'RelTol', 1e-12);
            tc.verifyEqual(rh.gap, tc.seg.gap, 'RelTol', 1e-12);
            for s = 1:rh.nseg
                tc.verifyEqual(rh.frames(s).rpt, tc.seg.frames(s).rpt, ...
                    'AbsTol', 1e-9);
                tc.verifyEqual(rh.frames(s).xhat, tc.seg.frames(s).xhat, ...
                    'AbsTol', 1e-12);
                tc.verifyEqual(rh.frames(s).zhat, tc.seg.frames(s).zhat, ...
                    'AbsTol', 1e-12);
                tc.verifyEqual(rh.frames(s).lmon, tc.seg.frames(s).lmon, ...
                    'RelTol', 1e-9);
            end
        end

        function test_layout_opt_shape_classes(tc)
            old = cd(tc.seg.run.workdir); restore = onCleanup(@() cd(old));
            macos.load_rx(tc.seg.in);
            nb = tc.seg.nseg + 2;
            rng(3);
            D = randn(200, 6*nb);
            E = zeros(1, 6*nb);          % gauge-only sensing suffices here
            X = 1e-12*eye(6*nb);
            % min_sep 30: this fixture's corner launchers sit ~40 mm
            % apart under the trimmed [30 90 150] grid -- 50 mm has NO
            % feasible layout here (that infeasible path is exercised
            % by the optimizer's warning; run_met keeps as-built)
            out = macos.design.met_layout_opt(tc.seg, D, E, X, ...
                'hub', 8, 'aft', 11, 'r_extra', 100, ...
                'sig_edge', 1e-9, 'sig_met', 1e-9, ...
                'edge_off', 5, 'min_sep', 30, ...
                'families', "spread", ...
                'phi_grid', deg2rad([30 90 150]), 'nf_grid', 3, ...
                'fclk_coarse', 0, 'fclk_fine', deg2rad([0 30]), ...
                'nrefine', 2, 'topk', 2, 'verbose', false);
            % (2a) two classes: the center hexagon + the 6 wedges
            tc.verifyEqual(numel(out.classes), 2);
            nm = sort(cellfun(@numel, out.classes));
            tc.verifyEqual(nm, [1 6]);
            % (2b) shape-class replication: every wedge's launchers are
            % the SAME points in its own face frame (congruent parts).
            % Tolerance = the classifier's own congruence scale
            % (1e-3 of the boundary radius): tilted member frames
            % projected onto the flat tiling plane pick up physically
            % real cos(tilt) terms at the ~0.1 mm level on this
            % fixture -- congruent hardware, not an error.
            wc = out.classes{cellfun(@numel, out.classes) == 6};
            q0 = [];
            for s = wc(:).'
                f = tc.seg.frames(s);
                q = [f.xhat, f.yhat].' * (out.launch_pts{s} - f.rpt);
                if isempty(q0)
                    q0 = q;
                    tol = 1e-3 * max(vecnorm(q0));
                else
                    tc.verifyEqual(q, q0, 'AbsTol', tol, ...
                        'wedge patterns must be congruent in the segment frames');
                end
            end
            % (2c) the optimizer never loses to its own baseline
            tc.verifyLessThanOrEqual(out.rb, out.r0*(1 + 1e-12));
            % (2d) launcher separation gate holds on the winner
            tc.verifyTrue(isfinite(out.rb), 'a feasible layout must exist');
            LP = [out.launch_pts{:}];
            n = size(LP, 2);
            Dm = squeeze(vecnorm(reshape(LP,3,1,n) - reshape(LP,3,n,1)));
            Dm(1:n+1:end) = inf;
            tc.verifyGreaterThanOrEqual(min(Dm(:)), 30);
            % (2e) preset round-trip: the scale-free export re-applied
            % to the SAME build must reproduce the winner exactly
            ap = macos.design.met_layout_opt(tc.seg, 'apply', out.preset, ...
                'hub', 8, 'aft', 11, 'r_extra', 100, 'edge_off', 5, ...
                'min_sep', 30, 'verbose', false);
            tc.verifyEqual([ap.launch_pts{:}], LP, 'AbsTol', 1e-9, ...
                'preset apply must reproduce the winner launchers');
            tc.verifyEqual(ap.best.rfid, out.best.rfid, 'RelTol', 1e-12);
            tc.verifyEqual(ap.src_aft, out.src_aft, 'AbsTol', 1e-9);
        end

        function test_run_met_end_to_end(tc)
            wd = tempname; mkdir(wd);
            cwd = onCleanup(@() rmdir(wd, 's'));
            here = fileparts(mfilename('fullpath'));
            res_root = repo_root_();   % the repository root
            copyfile(tc.seg.in, fullfile(wd, 'pie.in'));
            copyfile(tc.seg.hx, fullfile(wd, 'pieHx.m'));
            copyfile(fullfile(res_root, 'tools', 'segmirmaker', 'test_in', ...
                'flat.txt'), fullfile(wd, 'flat.txt'));
            art = run_met(fullfile(wd, 'pie.in'), ...
                'hx', fullfile(wd, 'pieHx.m'), 'jac', tc.jac, ...
                'hub', 8, 'aft', 11, 'r_extra', 100, ...
                'min_sep', 30, ...
                'sig_rot', 1e-6, 'sig_trans', 1e-6, ...
                'sig_edge', 1e-9, 'sig_met', 1e-9, ...
                'mc', 50, 'verbose', false, ...
                'opt', struct('families', "spread", ...
                    'phi_grid', deg2rad([30 90 150]), 'nf_grid', 3, ...
                    'fclk_coarse', 0, 'fclk_fine', deg2rad([0 30]), ...
                    'nrefine', 2, 'topk', 2));
            % artifacts on disk
            tc.verifyTrue(isfile(art.met_in));
            tc.verifyTrue(isfile(art.metopt_in));
            tc.verifyTrue(isfile(art.mat));
            tc.verifyTrue(isfile(art.report));
            for k = 1:numel(art.figs)
                tc.verifyTrue(isfile(art.figs{k}), art.figs{k});
            end
            % engine-FD == analytic dldx gate
            tc.verifyLessThan(art.gate, 5e-3);
            % merit sanity: sensing helps, optimizer never hurts
            tc.verifyLessThan(art.merits.edge_met, art.merits.prior);
            tc.verifyLessThanOrEqual(art.opt.rb, art.opt.r0*(1 + 1e-12));
            % engine-FD merit validation of the winner is tight
            tc.verifyLessThan(abs(art.rfd - art.opt.rb)/art.opt.rb, 0.02);
            % Monte-Carlo acceptance vs the analytic trace
            Hn = [art.dedx; art.dldx_opt];
            Rn = blkdiag(art.Re, 1e-18*eye(size(art.dldx_opt, 1)));
            Dk = art.dwdx(art.keep, :);
            Kn = (art.X*Hn') / (Hn*art.X*Hn' + Rn);
            ana = sqrt(trace((art.X - Kn*Hn*art.X)*(Dk'*Dk))/nnz(art.keep));
            tc.verifyLessThan(abs(art.mc - ana)/ana, 0.15);
            % named products dimensioned for the compare/simulate stages
            tc.verifySize(art.dxde, [6*9, size(art.dedx, 1)]);
            tc.verifySize(art.dwdl, [nnz(art.keep), size(art.dldx, 1)]);
            % PLAN 1.2 (hhh), ruled 2026-10-26: the metric chart prints
            % every row -- its log axis floor sits below the smallest bar
            % (the 'edge+MET opt' bar fell under it on e2e), and the
            % values it draws are in the artefact and the report.
            mt = art.metric;
            tc.verifyEqual(numel(mt.labels), numel(mt.values));
            tc.verifyTrue(any(strcmp(mt.labels, 'edge+MET opt')));
            tc.verifyLessThan(mt.ylim(1), min(mt.values));
            tc.verifyGreaterThan(mt.ylim(2), max(mt.values));
            txt = fileread(art.report);
            for k = 1:numel(mt.labels)
                tc.verifySubstring(txt, sprintf('%-13s %.4g', ...
                    mt.labels{k}, mt.values(k)));
            end
        end

        function test_infeasible_layout_keeps_the_as_built_truss(tc)
            % No launcher pattern satisfies an impossible separation gate: the
            % optimizer reports NO feasible layout and run_met must still finish
            % with the as-built truss, its merits, report and figures.  Before
            % 2026-11-04 the optimized-layout figure block referenced the truss
            % that was never built ('am2' undefined) and the runner died after
            % the Monte-Carlo (the Zemax Cassegrain template, min_sep 50 mm on
            % 167 mm segments).
            wd = tempname; mkdir(wd);
            cwd = onCleanup(@() rmdir(wd, 's'));
            here = fileparts(mfilename('fullpath'));
            res_root = repo_root_();   % the repository root
            copyfile(tc.seg.in, fullfile(wd, 'pie.in'));
            copyfile(tc.seg.hx, fullfile(wd, 'pieHx.m'));
            copyfile(fullfile(res_root, 'tools', 'segmirmaker', 'test_in', ...
                'flat.txt'), fullfile(wd, 'flat.txt'));
            art = run_met(fullfile(wd, 'pie.in'), ...
                'hx', fullfile(wd, 'pieHx.m'), 'jac', tc.jac, ...
                'hub', 8, 'aft', 11, 'r_extra', 100, ...
                'min_sep', 1e9, 'mc', 0, 'verbose', false, ...
                'opt', struct('families', "spread", ...
                    'phi_grid', deg2rad([30 90 150]), 'nf_grid', 3, ...
                    'fclk_coarse', 0, 'fclk_fine', 0, 'nrefine', 1, 'topk', 1));
            tc.verifyFalse(isfinite(art.opt.rb), 'an impossible gate must leave no winner');
            tc.verifyEmpty(art.metopt_in);
            tc.verifyTrue(isfile(art.met_in));
            tc.verifyTrue(isfile(art.report));
            tc.verifySubstring(fileread(art.report), 'NO feasible layout');
            for k = 1:numel(art.figs)
                tc.verifyTrue(isfile(art.figs{k}), art.figs{k});
            end
            tc.verifyFalse(any(contains(string(art.figs), '_metopt_layout')));
            tc.verifyLessThan(art.merits.edge_met, art.merits.prior);
        end

        function test_budget_met_stage_reproduces_run_met(tc)
            % The error budget's metrology stage (macos.budget.project_met
            % via cov_budget's 'met' option) on run_met's OWN products
            % (its dwdx, prior X, H = [dedx; dldx], R = blkdiag(Re, Rl)),
            % every body state actuated: the post-metrology total IS
            % run_met's merits.edge_met and the pre total merits.prior,
            % to 1e-10 -- the refactor-safety gate for the lifted kernel.
            wd = tempname; mkdir(wd);
            cwd = onCleanup(@() rmdir(wd, 's'));
            here = fileparts(mfilename('fullpath'));
            res_root = repo_root_();   % the repository root
            copyfile(tc.seg.in, fullfile(wd, 'pie.in'));
            copyfile(tc.seg.hx, fullfile(wd, 'pieHx.m'));
            copyfile(fullfile(res_root, 'tools', 'segmirmaker', 'test_in', ...
                'flat.txt'), fullfile(wd, 'flat.txt'));
            art = run_met(fullfile(wd, 'pie.in'), 'hx', fullfile(wd, 'pieHx.m'), ...
                'jac', tc.jac, 'hub', 8, 'aft', 11, 'r_extra', 100, ...
                'min_sep', 30, 'optimize', false, 'mc', 0, 'verbose', false);
            Jk = art.dwdx(art.keep, :);  nz = size(Jk, 2);
            M = struct('G', Jk'*Jk, 'nw', nnz(art.keep), 'Jk', Jk, 'cbm', 1);
            cm = struct('type', 'full', 'Sigma', art.X, 'class', 'length_si', ...
                'var', NaN, 'sigma_native', sqrt(mean(diag(art.X))), ...
                'sampler', @() sqrt(diag(art.X)) .* randn(nz, 1));
            spec = struct('groups', struct('name', 'bodies', 'cols', true(nz, 1), 'cm', cm));
            met = struct('drift', spec, 'H', [art.dedx; art.dldx], ...
                'R', blkdiag(art.Re, art.Rl));
            rc = macos.budget.cov_budget(M, spec, 'control', true(nz, 1), 'met', met);
            tc.verifyEqual(rc.met.total_post, art.merits.edge_met, 'RelTol', 1e-10);
            tc.verifyEqual(rc.met.total_pre, art.merits.prior, 'RelTol', 1e-10);
            % and the estimator in the loop agrees (Monte-Carlo)
            rm = macos.budget.mc_met(M, spec, met.H, met.R, ...
                'control', true(nz, 1), 'ndraw', 2000, 'seed', 3);
            tc.verifyEqual(rm.total_post, rc.met.total_post, 'RelTol', 0.06);
            fprintf(['[met stage] post %.15g vs run_met edge_met %.15g (rel %.2e); ' ...
                'pre %.15g vs prior %.15g (rel %.2e); MC %.6g (%d draws)\n'], ...
                rc.met.total_post, art.merits.edge_met, ...
                abs(rc.met.total_post/art.merits.edge_met - 1), rc.met.total_pre, ...
                art.merits.prior, abs(rc.met.total_pre/art.merits.prior - 1), ...
                rm.total_post, rm.ndraw);
        end

        function test_base_and_legacy_si_jac_give_the_same_merits(tc)
            % run_met's merit trace(X*Gdt) takes X in SI (sig_trans m), so
            % it converts the harvest with dwdx_trans_per_metre.  A 'base'
            % twin of the synthetic jac (translation columns x cbm, the
            % e5mono mm deck: 1e-3) must give the SAME merits and the same
            % exported dwdx as the legacy per-metre struct.  Without the
            % adapter the translation block of G drops by cbm^2 = 1e-6.
            wd = tempname; mkdir(wd);
            cwd = onCleanup(@() rmdir(wd, 's'));
            here = fileparts(mfilename('fullpath'));
            res_root = repo_root_();   % the repository root
            copyfile(tc.seg.in, fullfile(wd, 'pie.in'));
            copyfile(tc.seg.hx, fullfile(wd, 'pieHx.m'));
            copyfile(fullfile(res_root, 'tools', 'segmirmaker', 'test_in', ...
                'flat.txt'), fullfile(wd, 'flat.txt'));
            lg = tc.jac;
            dof = mod(0:numel(lg.channel_names)-1, 6).';   % Rx..Tz per elt
            cbm = 1e-3;
            jb = lg;  jb.dof_idx = dof;  jb.cbm = cbm;  jb.trans_output = 'base';
            t = dof >= 3;
            jb.dwdxall(:, t) = jb.dwdxall(:, t) * cbm;
            jb.per_field_dwdx{1}(:, t) = jb.per_field_dwdx{1}(:, t) * cbm;
            a = {'hx', fullfile(wd, 'pieHx.m'), 'hub', 8, 'aft', 11, ...
                'r_extra', 100, 'min_sep', 30, 'optimize', false, 'mc', 0, ...
                'verbose', false};
            al = run_met(fullfile(wd, 'pie.in'), a{:}, 'jac', lg, 'name', 'lg');
            ab = run_met(fullfile(wd, 'pie.in'), a{:}, 'jac', jb, 'name', 'bu');
            tc.verifyEqual(ab.dwdx, al.dwdx, 'RelTol', 1e-12);
            f = fieldnames(al.merits);
            tc.assertNotEmpty(f, 'the merit struct must be populated');
            for k = 1:numel(f)
                tc.verifyEqual(ab.merits.(f{k}), al.merits.(f{k}), ...
                    'RelTol', 1e-10, f{k});
            end
        end

        function test_wavefront_columns_are_meters_on_a_mm_deck(tc)
            % The Jacobian's OPD numerator is in the deck's BaseUnits (mm
            % here) while the prior, the noises, dedx and dldx are SI, so
            % run_met puts the numerator in meters on load: the exported
            % dwdx is the fixture's columns x cbm, and the prior merit is
            % the SI trace formula on THOSE columns.  Unconverted, both
            % read 1/cbm = 1000 times too large.  (Piston kept, so the
            % columns are the fixture's, not mean-subtracted.)
            wd = tempname; mkdir(wd);
            cwd = onCleanup(@() rmdir(wd, 's'));
            res_root = repo_root_();   % the repository root
            copyfile(tc.seg.in, fullfile(wd, 'pie.in'));
            copyfile(tc.seg.hx, fullfile(wd, 'pieHx.m'));
            copyfile(fullfile(res_root, 'tools', 'segmirmaker', 'test_in', ...
                'flat.txt'), fullfile(wd, 'flat.txt'));
            sr = 2e-6;  st = 3e-6;
            art = run_met(fullfile(wd, 'pie.in'), ...
                'hx', fullfile(wd, 'pieHx.m'), 'jac', tc.jac, ...
                'hub', 8, 'aft', 11, 'r_extra', 100, 'min_sep', 30, ...
                'sig_rot', sr, 'sig_trans', st, 'piston', 'keep', ...
                'optimize', false, 'mc', 0, 'verbose', false);
            cbm = mmacos('base_unit_to_metres');
            tc.assertEqual(cbm, 1e-3, 'RelTol', 1e-12, 'the fixture deck is in mm');
            nb = tc.seg.nseg + 2;
            Dm = tc.jac.dwdxall(:, 1:6*nb) * cbm;
            tc.verifyEqual(art.dwdx, Dm, 'RelTol', 1e-12);
            kp = all(isfinite(Dm), 2);
            X = diag(repmat([sr^2*ones(1, 3), st^2*ones(1, 3)], 1, nb));
            Dk = Dm(kp, :);
            tc.verifyEqual(art.merits.prior, sqrt(trace(X*(Dk'*Dk))/nnz(kp)), ...
                'RelTol', 1e-9);
            % the fixture's pupil map matches its rows: a true pupil split
            tc.verifyEqual(art.merits.tilt_split, 'pupil');
            % the per-field blocks (the tilt split's Grams) carry the same
            % units as dwdxall (the full Gram): every Gram is linear in
            % them and G = Gdt + Gt row for row here, so the full WEM
            % squares to the sum of the tilt and non-tilt ones only if
            % both are in meters
            mt = art.merits;
            tc.verifyEqual(mt.wem^2, mt.wem_tilt^2 + mt.wem_dt^2, 'RelTol', 1e-9);
            % the run states its units: SI numbers on this mm deck, in the
            % artifact and at the head of the report
            un = art.units;
            tc.verifyEqual(un.convention, 'si');
            tc.verifyEqual(un.opd, 'm');
            tc.verifyEqual(un.translation, 'm');
            tc.verifyEqual(un.base_unit, 'mm');
            tc.verifyEqual(un.base_unit_m, 1e-3, 'RelTol', 1e-12);
            txt = fileread(art.report);
            tc.verifySubstring(txt, 'UNITS ----');
            tc.verifySubstring(txt, 'wavefront (OPD)      m, printed as nm');
            tc.verifySubstring(txt, 'geometry options     mm');
            tc.verifySubstring(txt, 'trace parity rmsWFE');
            tc.verifyEqual(un.wave_unit, 'mm');
        end

        function test_tilt_split_on_a_pupil_inside_its_canvas(tc)
            % The real case: the pupil is a disk inside the map's canvas and
            % the map reads 0 outside it, so the rows' pixels come from the
            % valid-ray mask.  Columns that are pure tilt over that disk must
            % land in the tilt part, and columns with no piston or tilt in the
            % non-tilt part.  (Counting the map's finite pixels gave the whole
            % canvas, the split fell back to piston-only, and the tilt columns
            % were counted as non-tilt.)
            wd = tempname; mkdir(wd);
            cwd = onCleanup(@() rmdir(wd, 's'));
            res_root = repo_root_();   % the repository root
            copyfile(tc.seg.in, fullfile(wd, 'pie.in'));
            copyfile(tc.seg.hx, fullfile(wd, 'pieHx.m'));
            copyfile(fullfile(res_root, 'tools', 'segmirmaker', 'test_in', ...
                'flat.txt'), fullfile(wd, 'flat.txt'));
            % the pupil: an ellipse off the canvas centre, so a wrong pixel
            % order (row-major, or the transposed map's) spans other columns
            [I, J] = ndgrid(1:24, 1:24);
            M = ((I - 10.5) / 8).^2 + ((J - 14.5) / 5).^2 <= 1;
            tc.assertFalse(isequal(M, M.'), 'the mask must not be symmetric');
            ri = I(M);  ci = J(M);  nr = nnz(M);       % column-major, as the rows
            T = [ones(nr, 1), ri - mean(ri), ci - mean(ci)];
            nc = size(tc.jac.dwdxall, 2);
            rng(5);
            Bt = T(:, 2:3) * randn(2, nc);             % pure tilt
            Bn = randn(nr, nc);  Bn = Bn - T * (T \ Bn); % no piston, no tilt
            % cases 3 and 4: the same harvest delivered with orient 'xy' (the
            % maps transposed, the rows still in the raw order)
            names = {'tilt', 'nontilt', 'tilt_xy', 'nontilt_xy'};
            B = {Bt, Bn, Bt, Bn};
            ws = warning('error', 'run_met:detiltFallback');
            restore = onCleanup(@() warning(ws));
            for kk = 1:4
                k = 2 - mod(kk, 2);                    % 1 tilt, 2 non-tilt
                jb = tc.jac;
                jb.dwdxall = B{kk};
                jb.per_field_dwdx = {B{kk}};
                jb.per_field_w_nom_2d = {zeros(24, 24)};
                jb.per_field_mask_2d = {M};
                if kk > 2
                    jb.opd_orient = 'xy';
                    jb.per_field_mask_2d = {M.'};
                end
                run_met(fullfile(wd, 'pie.in'), ...
                    'hx', fullfile(wd, 'pieHx.m'), 'jac', jb, ...
                    'hub', 8, 'aft', 11, 'r_extra', 100, 'min_sep', 30, ...
                    'optimize', false, 'mc', 0, 'verbose', false, 'name', names{kk});
                S = load(fullfile(wd, [names{kk} '_met.mat']), 'merits');
                mt = S.merits;
                tc.verifyEqual(mt.tilt_split, 'pupil', names{kk});
                tc.verifyGreaterThan(mt.prior, 0, names{kk});
                if k == 1
                    tc.verifyEqual(mt.prior_tilt, mt.prior, 'RelTol', 1e-9);
                    tc.verifyLessThan(mt.prior_dt, 1e-9 * mt.prior);
                else
                    tc.verifyEqual(mt.prior_dt, mt.prior, 'RelTol', 1e-9);
                    tc.verifyLessThan(mt.prior_tilt, 1e-9 * mt.prior);
                end
            end
        end

        function test_tilt_split_fallback_is_reported(tc)
            % A harvest whose pupil map cannot give one coordinate per
            % Jacobian row (100 pixels for 400 rows) leaves only the piston-only removal: run_met says so
            % in a warning and records it in the merits.
            wd = tempname; mkdir(wd);
            cwd = onCleanup(@() rmdir(wd, 's'));
            res_root = repo_root_();   % the repository root
            copyfile(tc.seg.in, fullfile(wd, 'pie.in'));
            copyfile(tc.seg.hx, fullfile(wd, 'pieHx.m'));
            copyfile(fullfile(res_root, 'tools', 'segmirmaker', 'test_in', ...
                'flat.txt'), fullfile(wd, 'flat.txt'));
            jb = tc.jac;
            jb.per_field_w_nom_2d = {zeros(10, 10)};
            jb.per_field_mask_2d = {true(10, 10)};
            tc.verifyWarning(@() run_met(fullfile(wd, 'pie.in'), ...
                'hx', fullfile(wd, 'pieHx.m'), 'jac', jb, ...
                'hub', 8, 'aft', 11, 'r_extra', 100, 'min_sep', 30, ...
                'optimize', false, 'mc', 0, 'verbose', false, 'name', 'fb'), ...
                'run_met:detiltFallback');
            S = load(fullfile(wd, 'fb_met.mat'), 'merits');
            tc.verifyEqual(S.merits.tilt_split, 'piston-only');
        end
    end
end
