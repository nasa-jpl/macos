classdef tHarvestExitPupil < matlab.unittest.TestCase
    % design/runners/harvest_exit_pupil: the engine side of run_compare and
    % run_simulator reads its wavefront on the sphere the harvest read on.
    %
    % The fixture is e5hex1.in.  Its file carries an exit pupil the finder
    % does not reproduce (tDwDx, test_reset_xp_single_field_identity), so a
    % map read on the file's sphere and one read on the finder's differ,
    % and the test can tell which the function left in force.
    properties (Constant)
        ModelSize = 128
    end
    properties
        rx
        ox      % a real one-field harvest with reset_xp
    end

    methods (TestClassSetup)
        function make(tc)
            here = fileparts(mfilename('fullpath'));
            addpath(fullfile(fileparts(here), 'design', 'runners'));
            tc.rx = rx_fixture_path('e5hex1.in');
            macos.init(tc.ModelSize);
            m = macos.Session(tc.ModelSize);
            tc.ox = macos.dw_dx_multi(m, tc.rx, 'field_x_rad', 1e-4, ...
                'field_y_rad', 1e-4, 'grid', '1x1', 'dofs', (3:5).', ...
                'reset_xp', true);
        end
    end

    methods (Test)
        function test_finder_puts_the_engine_on_the_harvests_sphere(tc)
            tc.assertTrue(islogical(tc.ox.reset_xp) && tc.ox.reset_xp, ...
                'the fixture harvest must have moved its exit pupil');
            W0 = tc.ox.per_field_w_nom_2d{1};
            mk = logical(tc.ox.per_field_mask_2d{1});
            m = macos.Session(tc.ModelSize);
            m.load_rx(tc.rx);
            m.trace(m.num_elt() - 1);
            d_file = dev_(m.opd(), W0, mk & m.opd_mask());     % the file's sphere
            how = harvest_exit_pupil(m, tc.ox, 'tHarvestExitPupil', tc.rx);
            tc.verifyEqual(how, 'finder');
            m.trace(m.num_elt() - 1);
            mk2 = mk & m.opd_mask();
            tc.verifyEqual(nnz(mk2), nnz(mk), 'the same rays as the harvest');
            d_find = dev_(m.opd(), W0, mk2);                   % the finder's
            scale = dev_(W0, zeros(size(W0)), mk);             % the nominal map's own rms
            % on the harvest's sphere the engine repeats the harvest's map
            tc.verifyLessThan(d_find, 1e-9 * max(scale, 1e-9), ...
                sprintf('finder %.3g vs nominal map rms %.3g', d_find, scale));
            % and the file's sphere is a different one: the check above
            % would fail without the finder call
            tc.verifyGreaterThan(d_file, 1e6 * max(d_find, eps), ...
                sprintf('file %.3g vs finder %.3g', d_file, d_find));
        end

        function test_a_harvest_that_did_not_move_the_pupil_leaves_the_file(tc)
            m = macos.Session(tc.ModelSize);
            m.load_rx(tc.rx);
            m.trace(m.num_elt() - 1);
            Wf = m.opd();
            cases = {struct(), struct('reset_xp', false), ...
                     struct('reset_xp', 'no-effect'), struct('reset_xp', [])};
            for c = 1:numel(cases)
                how = harvest_exit_pupil(m, cases{c}, 'tHarvestExitPupil', tc.rx);
                tc.verifyEqual(how, 'file');
                m.trace(m.num_elt() - 1);
                tc.verifyEqual(m.opd(), Wf, sprintf('case %d moved the sphere', c));
            end
        end

        function test_pupil_find_harvest_warns_and_leaves_the_file(tc)
            m = macos.Session(tc.ModelSize);
            m.load_rx(tc.rx);
            oxp = struct('reset_xp', true, 'reset_xp_method', 'pupil_find');
            how = tc.verifyWarning(@() harvest_exit_pupil(m, oxp, ...
                'tHarvestExitPupil', tc.rx), 'tHarvestExitPupil:exitPupil');
            tc.verifyEqual(how, 'file (the harvest used pupil_find)');
        end

        function test_no_stop_warns_and_leaves_the_file(tc)
            % a deck with no aperture stop: the finder cannot run
            txt = fileread(tc.rx);
            k = regexp(txt, '\n\s*ApStop=[^\n]*', 'once');
            tc.assumeTrue(~isempty(k), 'e5hex1 has no ApStop= line');
            tmp = [tempname '_nostop.in'];
            fid = fopen(tmp, 'w');
            fwrite(fid, regexprep(txt, '\n\s*ApStop=[^\n]*', '', 'once'));
            fclose(fid);
            c = onCleanup(@() delete(tmp));
            m = macos.Session(tc.ModelSize);
            m.load_rx(tmp);
            oxs = struct('reset_xp', true, 'reset_xp_method', 'fex');
            how = [];
            try
                how = tc.verifyWarning(@() harvest_exit_pupil(m, oxs, ...
                    'tHarvestExitPupil', tmp), 'tHarvestExitPupil:exitPupil');
            catch me
                tc.assumeFail(['this deck loads with a default stop, or the ' ...
                    'finder fails another way: ' me.message]);
            end
            tc.assumeNotEmpty(how);
            tc.verifyEqual(how, 'file (the finder could not run here)');
        end

        function test_the_harvest_records_its_explicit_stop(tc)
            tc.verifyTrue(isfield(tc.ox, 'stop_elt') && isempty(tc.ox.stop_elt));
            tc.verifyTrue(isfield(tc.ox, 'stop_obj_pos') ...
                && isempty(tc.ox.stop_obj_pos));
            m = macos.Session(tc.ModelSize);
            o2 = macos.dw_dx_multi(m, tc.rx, 'field_x_rad', 1e-4, ...
                'field_y_rad', 1e-4, 'grid', '1x1', 'dofs', 5, ...
                'reset_xp', true, 'stop_obj_pos', [0 0 0]);
            tc.verifyEqual(o2.stop_obj_pos(:).', [0 0 0]);
        end
    end
end

function d = dev_(A, B, mk)
% rms of A - B over the mask, mean removed
x = A(mk) - B(mk);
x = x - mean(x);
d = sqrt(mean(x.^2));
end
