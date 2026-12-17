classdef tDmgJoin < matlab.unittest.TestCase
%TDMGJOIN  The DM-gauge bench with a joined reference beam (templates/40_benches/dmg_join):
%   its parameter sheet regenerates the whole bench, and the small bench passes its own checks.
%
%   Gates:
%     G1  no engine: for four parameter sets (the DM's size and actuator count, its incidence,
%         the f-numbers, the camera's sampling) the layout keeps its rules: focal lengths from
%         the f-numbers, the DM at the objective's front focus, the scale the camera asks for,
%         the reference on the test beam's line at the join (1e-9 mm, 1e-9 rad) and reflecting
%         off the combiner's own far face, and ONE set of shared optics in the two files
%     G2  no engine: what cannot be built is said: an objective shorter than the legs before it,
%         an even number of rays, a parameter that is not on the sheet
%     G3  no engine: two files that differ in a shared element are told apart
%     G4  through the engine, a 16 x 16 DM at model size 128: every check of the runner passes;
%         a poke is read at the same camera point to a thousandth of its size
%     G5  through the engine: the tilt test finds the DM's image.  With the camera put a known
%         distance past the image, check i measures that distance (5 %) and, beyond what a
%         ripple of one actuator's period allows, fails
    properties (Constant)
        ModelSize = 128
    end
    methods (TestClassSetup)
        function paths(testCase)
            here = fileparts(mfilename('fullpath'));
            for d = {fullfile(here, '..', 'templates', '40_benches', 'dmg_join'), fullfile(here, '..', 'templates', '40_benches', 'dm_gauge_lib')}
                testCase.assertTrue(isfolder(d{1}));
                addpath(d{1});  testCase.addTeardown(@() rmpath(d{1}));
            end
        end
    end
    methods (Test)
        function test_G1_the_sheet_regenerates_the_bench(testCase)
            sets = {{}, ...
                    {'dm.nact', 32, 'dm.pitch', 0.4, 'aoi_deg', 10, 'src.fno', 20, 'relay.fno', 30, 'cam.ppa', 12}, ...
                    {'dm.nact', 48, 'dm.pitch', 2.0, 'aoi_deg', 30, 'src.fno', 8, 'relay.fno', 8, 'ref.fno', 8, 'cam.pixel_um', 6.5, 'cam.ppa', 6}, ...
                    {'dm.nact', 96, 'dm.grid_per_act', 3, 'aoi_deg', 0.5, 'overfill', 1.02, 'ref.fill', 1.5, 'comb.aoi_deg', 30, 'model_size', 1024}};
            for k = 1:numel(sets)
                P = dmgj_params(sets{k}{:});
                dir_ = fullfile(tempdir, sprintf('tDmgJoin_%d_%d', k, feature('getpid')));
                G = dmgj_build(P, dir_);  f = G.first;
                clean = onCleanup(@() rmdir(dir_, 's'));
                rt = P.overfill * P.dm.stop_frac * P.dm.nact * P.dm.pitch / 2;
                testCase.verifyEqual([f.f_collimator, f.f_objective, f.f_ref_collimator], [P.src.fno, P.relay.fno, P.ref.fno * P.ref.fill] * 2 * rt, 'RelTol', 1e-12);
                testCase.verifyEqual(f.scale, P.cam.ppa * P.cam.pixel_um * 1e-3 / P.dm.pitch, 'RelTol', 1e-12);
                testCase.verifyEqual(f.f_field / f.f_objective, f.scale, 'RelTol', 1e-12, 'an afocal relay: the scale is the two focal lengths'' ratio');
                testCase.verifyEqual(f.pixels_per_actuator, P.cam.ppa * [cosd(P.aoi_deg) 1], 'RelTol', 1e-12);
                testCase.verifyEqual(f.dm_to_objective_reduced, f.f_objective, 'RelTol', 1e-12, 'the DM at the objective''s front focus');
                testCase.verifyLessThan([f.join_miss_mm, f.join_turn_rad, f.plate_off_mm, f.plate_turn_rad], 1e-9);
                testCase.verifyEqual(f.shared_blocks, 7);
                % the DM is met at the incidence asked, and sends the beam along -x
                E = G.bt.E;  dm = E(G.T.DM);
                came = (dm.vpt - E(G.T.Fold).vpt) / norm(dm.vpt - E(G.T.Fold).vpt);
                testCase.verifyEqual(acosd(-came.' * dm.psi), P.aoi_deg, 'AbsTol', 1e-9);
                testCase.verifyEqual(E(G.T.BC(1)).vpt(2), 0, 'AbsTol', 1e-9);
                % the reference's file ends in the test file's own elements
                for j = 0:6
                    testCase.verifyEqual(G.br.E(G.R.Join + j).vpt, E(G.T.Join + j).vpt);
                    testCase.verifyEqual(G.br.E(G.R.Join + j).name, E(G.T.Join + j).name);
                end
                testCase.verifyEqual(G.dm.n, P.dm.nact * P.dm.grid_per_act);
            end
        end

        function test_G2_what_cannot_be_built_is_said(testCase)
            testCase.verifyError(@() dmgj_build(dmgj_params('relay.fno', 4)), ?MException);
            try
                dmgj_build(dmgj_params('relay.fno', 4));
            catch err
                testCase.verifySubstring(err.message, 'is shorter than the legs before it');
            end
            testCase.verifyError(@() dmgj_build(dmgj_params('rays', 246)), ?MException);
            testCase.verifyError(@() dmgj_params('dm.actuators', 64), ?MException);
            testCase.verifyError(@() dmgj_run('stages', 'polish'), ?MException);
        end

        function test_G3_two_files_that_differ_in_a_shared_element_are_told_apart(testCase)
            dir_ = fullfile(tempdir, sprintf('tDmgJoin_same_%d', feature('getpid')));
            G = dmgj_build(dmgj_params('name', 'same'), dir_);
            clean = onCleanup(@() rmdir(dir_, 's'));
            a = fullfile(dir_, G.files.test);  b = fullfile(dir_, G.files.ref);
            [alike, n] = dmgj_same_tail(a, b, G.T.Join, G.R.Join);
            testCase.verifyTrue(alike && n == 7);
            testCase.verifyFalse(dmgj_same_tail(a, b, G.T.Join - 1, G.R.Join));
            text = fileread(b);
            k = regexp(text, 'EltName=  L3pow.*?KrElt=\s*(\S+)', 'tokenExtents', 'once');
            text = [text(1:k(1) - 1), '9', text(k(1) + 1:end)];           % one digit of the field lens's radius
            fid = fopen(b, 'w');  fwrite(fid, text);  fclose(fid);
            [alike, ~, why] = dmgj_same_tail(a, b, G.T.Join, G.R.Join);
            testCase.verifyFalse(alike);
            testCase.verifySubstring(why, 'KrElt');
        end

        function test_G4_the_small_bench_passes_its_own_checks(testCase)
            dir_ = fullfile(tempdir, sprintf('tDmgJoin_run_%d', feature('getpid')));
            clean = onCleanup(@() rmdir(dir_, 's'));
            % session modes survive a load: leave one on, as an earlier test class may have, and the runner must turn it off
            small = {'name', 'mini', 'model_size', testCase.ModelSize, 'rays', 63, 'dm.nact', 16, 'dm.pitch', 2.0};
            G = dmgj_build(dmgj_params(small{:}), dir_);
            macos.init(testCase.ModelSize);
            was = cd(dir_);  macos.load_rx(G.files.test);  cd(was);       % a mode is set with a prescription loaded
            macos.polarization('on');  macos.vector_diffraction(true);
            testCase.addTeardown(@() macos.polarization('off'));
            R = dmgj_run('outdir', dir_, 'name', 'mini', 'model_size', testCase.ModelSize, 'rays', 63, ...
                         'dm.nact', 16, 'dm.pitch', 2.0, 'cam.ppa', 30, 'read.work_nm', 5, ...
                         'src.fno', 60, 'relay.fno', 60, 'ref.fno', 60);        % slow lenses: on 63 rays a beam must be smooth to be read between rays to 1 pm
            testCase.verifyTrue(R.pass, 'checks a, b, c, e, f, g, i');
            for c = 'abcefgi'
                testCase.verifyTrue(R.check.(c).pass, sprintf('check %s', c));
            end
            testCase.verifyEqual(R.check.c.pixels_per_actuator, R.first.pixels_per_actuator, 'RelTol', 0.01);
            p = R.read.poke;
            testCase.verifyEqual(p.byray.gain, 1, 'AbsTol', 2e-3, 'a poke read at the same camera point is twice the surface times cos(incidence)');
            testCase.verifyLessThan(p.byray.left_share, 0.02);
            testCase.verifyTrue(all(isfile(fullfile(dir_, {'mini_test.in', 'mini_ref.in', 'mini_dm.txt', 'mini_report.txt', 'mini.mat', 'mini_layout.png', 'mini_read.png'}))));
            report = fileread(fullfile(dir_, 'mini_report.txt'));
            testCase.verifySubstring(report, 'check    a, b, c, e, f, g, i: all PASS');
            testCase.verifySubstring(report, 'the session came with');
            md = macos.modes();
            testCase.verifyFalse(md.vecdif || md.pol);
        end

        function test_G5_a_camera_off_the_dms_image_is_measured_and_refused(testCase)
            dir_ = fullfile(tempdir, sprintf('tDmgJoin_img_%d', feature('getpid')));
            clean = onCleanup(@() rmdir(dir_, 's'));
            mini = {'outdir', dir_, 'name', 'mini', 'model_size', testCase.ModelSize, 'rays', 63, 'dm.nact', 16, 'dm.pitch', 2.0, ...
                    'cam.ppa', 30, 'src.fno', 60, 'relay.fno', 60, 'ref.fno', 60, 'stages', {'build', 'check'}};
            R0 = dmgj_run(mini{:});
            allowed = R0.check.i.allowed_mm;
            testCase.verifyTrue(R0.check.i.pass);
            testCase.verifyLessThan(abs(R0.check.i.image_offset_mm), 0.2 * allowed, 'the layout''s first-order image is the rays'' image');
            for off = [0.5 -0.5 3 -3] * allowed
                R = dmgj_run(mini{:}, 'cam.off_image_mm', off);
                % the camera OFF beyond the image is the image -OFF beyond the camera
                testCase.verifyEqual(R.check.i.image_offset_mm - R0.check.i.image_offset_mm, -off, 'RelTol', 0.05);
                testCase.verifyEqual(R.check.i.pass, abs(off) < allowed, sprintf('%.3f mm off, %.3f allowed', off, allowed));
                testCase.verifyEqual(R.pass, abs(off) < allowed, 'the run''s verdict follows check i');
                testCase.verifyTrue(R.check.c.pass, 'check c does not see the camera off the image: the relay''s scale is the same there');
            end
        end
    end
end
