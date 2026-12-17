classdef tDmgReader < matlab.unittest.TestCase
%TDMGREADER  Two beams at common camera points (dm_gauge_lib: dmg_at_points,
%   dmg_onto_cells, dmg_change), on made-up beams with known answers.  Pure
%   MATLAB, no engine.
%
%   A cell of the engine's field array is a RAY of the prescription traced,
%   and two prescriptions' rays do not land at the same camera points; one
%   prescription's rays MOVE when its deformable mirror changes.  These
%   functions read beams at points both share.  Gates:
%     G1  a curved, tilted wave of millions of waves of path, given on a
%         stretched lattice of rays, is read between the rays to 1e-6 wave
%         on 247 rays across, and the error falls as the square of the
%         rays' spacing
%     G2  the amplitude read is the root of power per area: it follows the
%         rays' crowding
%     G3  one wave traced on two different ray grids is ONE wave at common
%         points, though no ray of one is a ray of the other; a tilt
%         between two beams is read as its fringes
%     G4  a change at fixed camera points: rays that move on a curved beam
%         carry a path change that is NOT the change at a fixed point; the
%         by-ray reading recovers it to second order in the shift (slope,
%         a pure number, times shift, a length; plus the local curvature);
%         a shift that is not small is warned of
    properties (Constant)
        LAM = 632.8e-6
    end
    methods (TestClassSetup)
        function paths(testCase)
            ldir = fullfile(fileparts(mfilename('fullpath')), '..', 'templates', '40_benches', 'dm_gauge_lib');
            testCase.assertTrue(isfolder(ldir));
            addpath(ldir);  testCase.addTeardown(@() rmpath(ldir));
        end
    end
    methods (Static)
        function p = path_(x, y, focus, tilt, wave)
            p = 2000 + tilt(1) * x + tilt(2) * y;
            if ~isempty(focus), p = p + sqrt(x.^2 + y.^2 + focus^2) - focus; end
            if ~isempty(wave),  p = p + tDmgReader.LAM * wave(x, y); end
        end
        function b = beam_(n, half, focus, tilt, wave, stretch, shift)
            % n x n rays on a lattice stretched along x (a ray at u lands at u (1 + stretch u)), leaving a point
            % `focus` behind the plane z = 0 ([]: parallel rays), tilted, with a wave error in waves
            if nargin < 7, shift = [0 0]; end
            r = (n - 1) / 2;  g = (-r:r).';
            [a, bb] = ndgrid(g, g);  a = a(:);  bb = bb(:);
            st = half / r;  u = a * st;  v = bb * st;
            x = u .* (1 + stretch * u) + shift(1);  y = v + shift(2);
            pos = [x, y, zeros(size(x))].';
            % a ray's direction is the slope of the path across the plane (its direction cosines along it)
            h = 1e-4;
            tx = (tDmgReader.path_(x + h, y, focus, tilt, wave) - tDmgReader.path_(x - h, y, focus, tilt, wave)) / (2 * h);
            ty = (tDmgReader.path_(x, y + h, focus, tilt, wave) - tDmgReader.path_(x, y - h, focus, tilt, wave)) / (2 * h);
            d = [tx, ty, sqrt(1 - tx.^2 - ty.^2)].';
            area = st^2 * (1 + 2 * stretch * u);
            N = 2 * n;  cell = [N/2 - a + 1, N/2 - bb + 1];
            b = struct('pos', pos, 'dir', d, 'opl', tDmgReader.path_(x, y, focus, tilt, wave), 'amp', ones(n * n, 1) / n, ...
                       'area', area, 'ok', true(n * n, 1), 'lam', tDmgReader.LAM, 'cell', cell, 'field', zeros(N), 'u', u);
        end
    end
    methods (Test)
        function test_G1_a_steep_beam_is_read_between_its_rays(testCase)
            rng(5);
            r = 4.5 * sqrt(rand(400, 1));  t = 2 * pi * rand(400, 1);
            pts = [r .* cos(t), r .* sin(t), zeros(400, 1)];
            truth = tDmgReader.path_(pts(:, 1), pts(:, 2), 60, [2e-3 -1e-3], []) / testCase.LAM;
            worst = zeros(1, 2);  ns = [61 247];
            for k = 1:2
                b = tDmgReader.beam_(ns(k), 5.0, 60, [2e-3 -1e-3], [], 0.01);
                [~, w, reach] = dmg_at_points(b, pts);
                testCase.verifyTrue(all(reach));
                worst(k) = max(abs(w - truth));
            end
            steep = max(abs(diff(reshape(tDmgReader.beam_(61, 5.0, 60, [2e-3 -1e-3], [], 0.01).opl, 61, 61), 1, 1)), [], 'all') / testCase.LAM;
            testCase.verifyGreaterThan(steep, 20, 'the path runs tens of waves from one ray to the next');
            testCase.verifyGreaterThan(min(truth), 3e6, 'millions of waves of path');
            testCase.verifyLessThan(worst(2), 1e-6, sprintf('read to a millionth of a wave on 247 rays across (off by %.2e)', worst(2)));
            testCase.verifyGreaterThan(worst(1) / worst(2), 6, 'the error falls with the rays'' spacing: far worse on 61 across');
            % outside the outline of the rays the beam is not known
            [~, ~, reach] = dmg_at_points(b, [9 0 0; 0 0 0]);
            testCase.verifyEqual(reach, [false; true]);
        end

        function test_G2_the_amplitude_is_power_per_area(testCase)
            b = tDmgReader.beam_(121, 5.0, [], [0 0], [], 0.01);
            pts = [linspace(-4, 4, 41).', zeros(41, 2)];
            amp = dmg_at_points(b, pts);
            u = (-1 + sqrt(1 + 4 * 0.01 * pts(:, 1))) / (2 * 0.01);      % the lattice place that lands at x
            want = (1 / 121) ./ sqrt((5 / 60)^2 * (1 + 2 * 0.01 * u));
            testCase.verifyEqual(amp, want, 'RelTol', 1e-3, 'where the rays thin out the amplitude falls as the root of their crowding');
        end

        function test_G3_one_wave_on_two_ray_grids_is_one_wave_at_common_points(testCase)
            wave = @(x, y) 0.2 * (x.^2 - y.^2) / 25 + 0.1 * x / 5;
            t = tDmgReader.beam_(41, 4.0, [], [0 0], wave, 0.01);
            wide = tDmgReader.beam_(121, 5.5, [], [0 0], wave, -0.008);
            wide.amp = wide.amp * (5.5 / 4.0) * (121 / 41);              % the same power per area as the first, before the stretches
            [field, known, between] = dmg_onto_cells(t, wide);
            lin = sub2ind(size(known), t.cell(:, 1), t.cell(:, 2));
            testCase.verifyTrue(all(known(lin)) && nnz(known) == 41^2, 'the wider beam covers every ray of the other');
            testCase.verifyLessThan(max(abs(between(lin))), 1e-5, 'nothing between the two (0.3 wave of astigmatism and tilt on 121 rays), though no ray of one is a ray of the other');
            per_area = ((5.5 / 4.0) * (121 / 41) / 121)^2 ./ ((5.5 / 60)^2 * (1 - 2 * 0.008 * (-1 + sqrt(1 - 4 * 0.008 * t.pos(1, :).')) / (2 * -0.008)));
            testCase.verifyEqual(abs(field(lin)), sqrt(per_area .* t.area), 'RelTol', 3e-3, 'the power the wider beam puts in each cell');
            by_cell = (reshape(t.opl, 41, 41) - subsref(reshape(wide.opl, 121, 121), substruct('()', {41:81, 41:81}))) / testCase.LAM;
            testCase.verifyGreaterThan(max(by_cell(:)) - min(by_cell(:)), 0.05, 'cell by cell the two arrays are NOT one wave');
            % a narrower beam is known only where it reaches
            narrow = tDmgReader.beam_(41, 2.0, [], [0 0], wave, 0);
            [~, known, between] = dmg_onto_cells(t, narrow);
            share = mean(known(lin));
            testCase.verifyTrue(share > 0.2 && share < 0.3 && all(isnan(between(lin(~known(lin))))));
            % a tilt of 3 waves across 8 mm is 3 fringes
            tilted = tDmgReader.beam_(121, 5.5, [], [3 * testCase.LAM / 8, 0], wave, -0.008);
            [~, ~, between] = dmg_onto_cells(t, tilted);
            g = [ones(41^2, 1), t.pos(1, :).', t.pos(2, :).'];
            c = g \ between(lin);
            testCase.verifyEqual(c(2) * 8, -3, 'AbsTol', 1e-4);
            testCase.verifyLessThan(abs(c(3)) * 8, 1e-4);
        end

        function test_G4_a_change_at_fixed_points(testCase)
            % a beam leaving a point 60 mm behind the camera: its path runs tens of waves a ray.  State B: the same
            % wave with a bump of 0.03 wave, 1.4 mm across, and every ray moved 2 microns along x (as a mirror's slope
            % moves them).  The truth is the bump where each ray landed FIRST.
            bump = @(x, y) 0.03 * exp(-((x - 1).^2 + y.^2) / 0.5);
            a = tDmgReader.beam_(121, 5.0, 60, [0 0], [], 0);
            b = tDmgReader.beam_(121, 5.0, 60, [0 0], bump, 0, [2e-3 0]);
            c = dmg_change(a, b);
            truth = testCase.LAM * bump(a.pos(1, :).', a.pos(2, :).');
            inner = abs(a.pos(1, :).') < 4.5 & abs(a.pos(2, :).') < 4.5;      % a ray on the edge has a neighbor on one side only
            waves = @(v) max(abs(v(inner))) / testCase.LAM;
            testCase.verifyGreaterThan(waves(c.cells - truth), 0.2, 'the cells'' own change is off by a quarter wave: the rays moved on a steep beam');
            testCase.verifyGreaterThan(waves(c.cells - c.first - truth), 3e-5, 'first order alone leaves the beam''s curvature times the shift squared');
            testCase.verifyLessThan(waves(c.same - truth), 3e-6, 'with the local curvature, the change at the fixed point');
            testCase.verifyEqual(c.shift, 2e-3 * ones(121^2, 1), 'AbsTol', 1e-12);
            testCase.verifyEqual(c.second(inner), 0.5 * (2e-3)^2 / 60 + 0 * c.second(inner), 'RelTol', 0.2, 'mostly the sphere''s own curvature, 1 / 60 per mm');
            testCase.verifyTrue(all(c.use) && c.no_neighbors == 0);
            % the units: a slope (no units) times a shift (mm) is mm of path
            testCase.verifyEqual(c.first(inner), b.dir(1, inner).' * 2e-3, 'AbsTol', 1e-15);
            % a shift no longer small against the beam's structure is said
            far = tDmgReader.beam_(121, 5.0, 60, [0 0], bump, 0, [0.5 0]);
            testCase.verifyWarning(@() dmg_change(a, far), 'dmg_change:largeShift');
            lost = b;  lost.ok(7) = false;
            c = dmg_change(a, lost);
            testCase.verifyTrue(~c.use(7) && isnan(c.same(7)));
            testCase.verifyError(@() dmg_change(a, tDmgReader.beam_(41, 5.0, 60, [0 0], [], 0)), ?MException);
        end
    end
end
