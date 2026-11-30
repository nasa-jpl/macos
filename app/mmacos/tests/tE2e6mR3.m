classdef tE2e6mR3 < matlab.unittest.TestCase
%TE2E6MR3  The 6 m end-to-end telescope, round 3: the committed deck meets its gates.
%   templates/80_end_to_end/e2e6m_r3 (2026-11-29).  Round 1's stage 1 could not be regenerated on the current
%   library and nothing said so: no test ran it, and the suite stayed green while its solve went from 0.07 to 5.3
%   waves.  This class is the standing check on round 3's product, cheap enough for the fast group: it reads the
%   COMMITTED deck, not a rerun of the solve.
%     (a) the saved deck loads alone and passes every ray;
%     (b) its focal ratio is inside the campaign's band, where the layout put it;
%     (c) its wavefront, read on the exit pupil's sphere with piston and tilt out, is far inside the
%         diffraction limit at the center and the four corners of the design field;
%     (d) the parameter file is consistent with itself: M3's fold is the fold that leaves no astigmatism linear
%         in field, and the collimator keeps round 1's pupil at this focal ratio.
%   Measured 2026-11-29: f/16.66, 0.0001 to 0.0003 waves over +-0.35 arcmin.

    properties (Constant)
        ModelSize = 128
        Lam       = 500e-9
        Fov       = 0.35          % arcmin, the design half-field
    end
    properties
        dir3
        rx
    end

    methods (TestClassSetup)
        function setup(tc)
            here = fileparts(mfilename('fullpath'));
            root = fileparts(here);
            addpath(fullfile(root, 'src'));
            addpath(fullfile(root, 'design', 'src'));
            tc.dir3 = fullfile(root, 'templates', '80_end_to_end', 'e2e6m_r3');
            tc.rx   = fullfile(tc.dir3, 's1_telescope.in');
            tc.assumeTrue(isfile(tc.rx), 'e2e6m_r3/s1_telescope.in not present');
            addpath(tc.dir3);
        end
    end

    methods (Test)
        function test_the_saved_deck_meets_its_gates(tc)
            macos.init(tc.ModelSize);
            n = macos.load_rx(tc.rx);
            tc.verifyEqual(n, 6, 'three mirrors, the exit-pupil pair, the detector');
            macos.stop_obj(0, 0, 0);
            s = macos.trace(n);
            r = macos.get_ray_info(s.nRays);
            tc.verifyEqual(nnz(logical(r.ok_pass) & logical(r.ok_trace)), s.nRays, ...
                'the saved deck loses rays on a standalone reload');
            fo = macos.first_order_properties(n);
            P = e2e6m_r3_params();
            tc.verifyGreaterThanOrEqual(fo.fno, P.fno_band(1), 'focal ratio below the band');
            tc.verifyLessThanOrEqual(fo.fno, P.fno_band(2), 'focal ratio above the band');
            tc.verifyEqual(fo.fno, P.r3.fno_first, 'RelTol', 2e-3, ...
                'the figured design does not keep the layout''s first-order focal ratio');

            h = tc.Fov;
            F = h*[0 0; 1 1; 1 -1; -1 1; -1 -1];
            for j = 1:size(F,1)
                a = deg2rad(F(j,:)/60);
                macos.set_src_fov('src_dir', [sin(a(1)); sin(a(2)); sqrt(1 - sin(a(1))^2 - sin(a(2))^2)]);
                macos.stop_obj(0, 0, 0);
                macos.trace(n);  macos.fex(1);  macos.trace(n - 1);
                W = macos.opd();
                M = logical(macos.opd_mask()) & isfinite(W) & (abs(W) < 1e30);
                [iy, ix] = find(M);
                A = [ones(nnz(M),1), ix - mean(ix), iy - mean(iy)];
                e = W(M) - A*(A\W(M));
                tc.verifyGreaterThan(nnz(M), 0.99*s.nRays, sprintf('field (%+.2f, %+.2f)'': rays lost', F(j,:)));
                tc.verifyLessThan(std(e,1)/tc.Lam, 0.005, sprintf( ...
                    'field (%+.2f, %+.2f)'': %.4f waves rms on the exit pupil', F(j,:), std(e,1)/tc.Lam));
            end
        end

        function test_the_parameters_are_consistent(tc)
            P = e2e6m_r3_params();
            lay = struct('D',P.D_m, 'wavelength',P.lambda_m, 'R',P.tel.R_m, 'spacing',P.tel.T_m, ...
                         'tilt_deg',P.tel.tilt_deg, 'convex',P.tel.convex);
            [t3, li] = linear_astig_fold(lay, 3);
            tc.verifyEqual(P.tel.tilt_deg(3), t3, 'AbsTol', 1e-3, ...
                'M3''s fold in the parameter file is not the fold tied to the other two');
            tc.verifyEqual(li.efl_m/P.D_m, P.r3.fno_first, 'AbsTol', 0.01, ...
                'the first-order focal ratio typed in the parameter file is not the layout''s');
            tc.verifyEqual(P.bk.f_oap1/P.r3.fno_first, P.r3.pupil_m, 'RelTol', 5e-3, ...
                'the collimator does not keep round 1''s collimated pupil');
            P1 = e2e6m_params();
            tc.verifyEqual(rmfield(P, {'tel','bk','outdir','r1dir','r3'}), ...
                           rmfield(P1, {'tel','bk','outdir'}), ...
                'round 3 changes something of round 1 besides the telescope and the collimator');
            bk = P.bk;  bk.f_oap1 = P1.bk.f_oap1;
            tc.verifyEqual(bk, P1.bk, 'round 3 changes more of the back end than the collimator');
        end
    end
end
