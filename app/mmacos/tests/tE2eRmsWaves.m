classdef tE2eRmsWaves < matlab.unittest.TestCase
%TE2ERMSWAVES  e2e stages 1 and 2 score a wavefront at the exit pupil, and that score counts every ray the engine wrote.
%
%   Two things went wrong here in turn.  Until 2026-10-26 each script's
%   local rms_waves(W, lam) found the pupil as W ~= 0, which under the
%   chief-ray OPD reference (the engine default since 2026-10-10) drops
%   any valid ray whose path equals the chief's -- the value of an empty
%   pixel (PLAN_CONSOLIDATION 1.2 (uuu) / (vvv), Dave 2026-10-26).  And
%   until 2026-11-30 that helper read the engine's OPD at the FOCAL
%   PLANE, which is not the wavefront (Telescope.wavefront's header):
%   stage 1 chose its field bias by it and both stages printed it, while
%   every solve beside them ran on the exit pupil's sphere.
%
%   The gate: neither script keeps a focal-plane score of its own, each
%   reads Telescope.wavefront, and that read's rms (WAVEFRONT_RMS) counts
%   a valid ray whose value is exactly zero, on that stage's committed
%   deck.

    properties
        e2e_
    end

    properties (TestParameter)
        stage = struct('s1', {{'s1_telescope'}}, 's2', {{'s2_instrument'}});
    end

    methods (TestClassSetup)
        function setup(tc)
            h = fileparts(mfilename('fullpath'));
            run(fullfile(fileparts(h), 'mmacos_setup.m'));
            tc.e2e_ = fullfile(fileparts(h), 'templates', '80_end_to_end', 'e2e');
        end
    end

    methods (Test)
        function test_the_stage_scores_the_pupil_wavefront(tc, stage)
            src = fileread(fullfile(tc.e2e_, [stage{1} '.m']));
            code = regexprep(src, '%[^\n]*', '');           % comments may name the old helper
            tc.verifyEmpty(regexp(code, 'rms_waves', 'once'), ...
                [stage{1} '.m still carries the focal-plane helper rms_waves']);
            tc.verifyEmpty(regexp(code, 'macos\.opd\(\)', 'once'), ...
                [stage{1} '.m reads the engine''s OPD itself; a wavefront figure goes through Telescope.wavefront']);
            tc.verifyNotEmpty(regexp(code, '\.wavefront\(\)', 'once'), ...
                [stage{1} '.m does not read Telescope.wavefront']);
        end

        function test_a_zero_valued_ray_is_counted(tc, stage)
            macos.init(256);
            n = macos.load_rx(fullfile(tc.e2e_, [stage{1} '.in']));
            macos.trace(n);
            W = macos.opd();  M = macos.opd_mask();
            tc.assertGreaterThan(nnz(M), 100);
            k = find(M & W ~= 0, 1);            % a valid pixel, set to the chief's value
            W(k) = 0;
            want = std(W(M & isfinite(W)));
            t = macos.design.Telescope('family', 'TMA', 'aperture_diameter_m', 1.0);
            tc.verifyEqual(t.wavefront_rms(W, M, 'piston'), want, 'RelTol', 1e-12, ...
                'wavefront_rms must count a valid ray whose OPD is exactly 0 (macos.opd_mask, not W ~= 0)');
        end
    end
end
