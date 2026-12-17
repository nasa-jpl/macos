classdef tConfocalStart < matlab.unittest.TestCase
%TCONFOCALSTART  The start of a sphere+Zernike (freeform) design: each mirror figured alone, and the fold that
%   leaves no astigmatism linear in field (design/src/confocal_start.m, confocal_fold.m; 2026-11-28).
%
%   The layout is templates/10_telescopes/freeform_unobscured's: 8 m, three tilted spheres, 500 nm.  Solved all
%   at once from the spheres it ended at 0.16 waves on axis with a 272 m coefficient on a mirror 0.15 m across,
%   and 0.8 to 7 waves in the field.  The known answers held here:
%     * each mirror alone reaches a sharp axial image (under 0.001 waves) with millimetre coefficients;
%     * what is left in the field is astigmatism LINEAR in field, the same read along x and along y, in
%       proportion to the tangent of the last mirror's fold (a 1:1 mirror adds 2 tan(i)) and turning its sign
%       with it;
%     * one other fold removes it, and the field then needs no more than a polish.
%     * what is left after that is quadratic in field, and the last mirror's radius sets it (sz_tma, 2026-11-29).
    properties (Constant)
        ModelSize = 128
        GridNpts  = 21
        Lam       = 0.5e-6
    end
    properties
        T12        % the confocal start with the folds [-7.2 8.46 12]
        C12
    end
    methods (Access = private)
        function lay = layout_(tc, tilt)
            lay = struct('D',8.0, 'wavelength',tc.Lam, 'R',[51.534 8.871 3.0], 'spacing',[22.0 28.0], ...
                         'tilt_deg',tilt, 'convex',[false true false]);
        end
        function a = args_(tc)
            a = {'model_size',tc.ModelSize, 'grid_npts',tc.GridNpts, 'quiet',true};
        end
    end
    methods (TestClassSetup)
        function start_(tc)
            macos.init(tc.ModelSize);
            addpath(design_src_path());
            a = tc.args_();
            [tc.T12, tc.C12] = confocal_start(tc.layout_([-7.2 8.46 12]), a{:});
        end
    end
    methods (Test)
        function test_each_mirror_alone_makes_its_own_image_sharp(tc)
            c = tc.C12;  lam = tc.Lam;
            tc.verifyGreaterThan(c.before/lam, [1000 100 10], 'the spheres start hundreds of waves out, mirror by mirror');
            tc.verifyLessThan(c.after/lam, 1e-3, 'each single-mirror solve reaches a sharp axial image');
            [~, ~, r] = tc.T12.wavefront();
            tc.verifyLessThan(r/lam, 1e-3, 'and the three together, in the full layout, are sharp on axis');
            % the normalization radius is the zone the beams use: 4 m, 0.6 m, 0.15 m (NOT the 4 m body radius
            % on all three that made a 272 m coefficient)
            tc.verifyEqual(c.zone(:,1).', [4.03 0.594 0.0716], 'RelTol', 0.03, 'the beam radii at the axial field');
            tc.verifyEqual(c.zone(:,2).', [4.03 0.602 0.149],  'RelTol', 0.05, 'the zones over a field of 1 arcmin');
            tc.verifyEqual(c.lmon, 1.05*c.zone(:,2).', 'RelTol', 1e-12);
            for k = 1:3
                ff = tc.T12.spec.elt(k).freeform;
                tc.verifyEqual(ff.lmon, c.lmon(k), 'RelTol', 1e-12, 'the radius goes with the departure');
                tc.verifyLessThan(max(abs(ff.coef)), 3e-3, sprintf('M%d: millimetre coefficients', k));
            end
        end

        function test_what_is_left_is_astigmatism_linear_in_field(tc)
            lam = tc.Lam;  a = tc.args_();
            la = tc.C12.linear_astig_m / lam;
            tc.verifyEqual(la(1), la(2), 'RelTol', 0.02, 'the x-field and the y-field read the same linear astigmatism');
            tc.verifyEqual(abs(mean(la)), 11.5, 'RelTol', 0.05, '11.5 waves per arcminute at 500 nm with M3 folded 12 deg');
            % the field's error IS that astigmatism: with it fitted out, under a tenth of a wave is left
            d = wfe_field_diag(tc.T12, deg2rad([1 0; 0 1; 0 -1]/60), 'quiet', true);
            tc.verifyGreaterThan(min(d.rms_tilt), 4, 'over four waves rms at 1 arcmin');
            tc.verifyLessThan(max(d.rms_astig), 0.1, 'and under a tenth with the astigmatism out');
            % a 1:1 mirror adds in proportion to the tangent of its fold, and the sign turns with the fold
            [~, c6] = confocal_start(tc.layout_([-7.2 8.46 6]),   a{:});
            [~, cm] = confocal_start(tc.layout_([-7.2 8.46 -12]), a{:});
            tc.verifyEqual(mean(la) / (mean(c6.linear_astig_m)/lam), tand(12)/tand(6), 'RelTol', 0.02);
            tc.verifyEqual(mean(cm.linear_astig_m)/lam, -mean(la), 'RelTol', 0.02);
        end

        function test_the_fold_that_removes_it_is_found(tc)
            lam = tc.Lam;  a = tc.args_();
            lay = tc.layout_([-7.2 9.0 -4]);          % two degrees and five waves from the answer
            [tilt, fi] = confocal_fold(lay, 2, 'tol_waves',0.02, a{:});
            tc.verifyTrue(fi.converged);
            tc.verifyLessThanOrEqual(numel(fi.tilts), 5, 'a secant search: the astigmatism is near linear in the fold');
            tc.verifyLessThanOrEqual(abs(fi.linear_astig_m(end))/lam, 0.02, 'it stops at its tolerance, not before');
            tc.verifyEqual(tilt, 7.063, 'AbsTol', 0.02, 'M2''s fold for M1 at -7.2 deg and M3 at -4 deg');
            tc.verifyGreaterThan(abs(fi.linear_astig_m(1))/lam, 3, 'the search must start well away from the answer');
            tc.verifyGreaterThan(min(abs(fi.linear_astig_m(1:end-1)))/lam, 0.02, 'and must have needed its last step');
            lay.tilt_deg(2) = tilt;
            [t, c] = confocal_start(lay, a{:});
            tc.verifyLessThan(abs(mean(c.linear_astig_m))/lam, 0.02);
            d = wfe_field_diag(t, deg2rad([1 0; 0 1; 0 -1]/60), 'quiet', true);
            tc.verifyLessThan(max(d.rms_tilt), 0.35, 'the field at 1 arcmin, before any polish (4.5 waves with the folds as they were)');
        end

        function test_a_longer_last_mirror_flattens_the_field(tc)
            % templates/10_telescopes/sz_tma, 2026-11-29 (1 um, 2 arcmin).  With the linear astigmatism out of
            % the layout, what a confocal start leaves in the field is QUADRATIC in field -- field curvature
            % and astigmatism -- and the last mirror's radius sets it: 0.52 waves rms with M3 at 3 m, 0.31 at
            % 6 m (the polished designs: 0.12 and 0.035).  The fold that removes the linear term does not move
            % with the radius, and the zone each surface is sized for follows the field asked for.
            a = tc.args_();  lam = 1e-6;  R3 = [3 6];  r = zeros(1,2);
            f = deg2rad([2 0; 0 2; 0 -2]/60);
            zone3 = [0.225 0.309];                 % M3's zone over 2 arcmin (0.149 m at 1 arcmin with R3 = 3)
            for j = 1:2
                lay = struct('D',8.0, 'wavelength',lam, 'R',[51.534 8.871 R3(j)], 'spacing',[22.0 25.0+R3(j)], ...
                             'tilt_deg',[-7.2 7.065 -4], 'convex',[false true false]);
                [t, c] = confocal_start(lay, a{:}, 'field_arcmin', 2);
                tc.verifyLessThan(c.after/lam, 1e-3, 'each single-mirror solve is sharp on axis');
                tc.verifyLessThan(abs(mean(c.linear_astig_m))/lam, 0.05, ...
                    sprintf('M3 at %g m: no linear astigmatism at the same fold of 7.065 deg', R3(j)));
                tc.verifyEqual(c.zone(3,2), zone3(j), 'RelTol', 0.05, 'M3''s zone is sized for the 2 arcmin field');
                d = wfe_field_diag(t, f, 'quiet', true);
                tc.verifyEqual(d.rms_tilt(2), d.rms_tilt(3), 'RelTol', 0.05, 'even in field: +y and -y read the same');
                tc.verifyLessThan(max(d.rms_astig), 0.06, 'with focus and astigmatism fitted out, a few hundredths are left');
                r(j) = max(d.rms_tilt);
            end
            tc.verifyEqual(r, [0.52 0.31], 'RelTol', 0.06, 'the field''s error at 2 arcmin, M3 at 3 m and at 6 m');
            tc.verifyLessThan(r(2), 0.65*r(1), 'the longer mirror leaves the flatter field');
        end

        function test_the_first_order_fold_is_the_fold_the_engine_finds(tc)
            % linear_astig_fold ties a fold from the base radii, the
            % spacings and the other folds alone (no trace), so a layout
            % search can afford it for every candidate.  It has to be the
            % fold the engine finds.  Two layouts with the two cases of the
            % last mirror: a REAL object at M3 (this class's layout: M3 a
            % radius past the intermediate image) and a VIRTUAL one (the
            % 6 m end-to-end layout: M3 inside the converging beam, its
            % magnification of the other sign).
            %   (a) the formula's fold for M2 here is the engine's 7.063 deg
            %       (the test above finds that from two degrees away);
            %   (b) at the formula's fold the engine reads no linear
            %       astigmatism, on both layouts;
            %   (c) not vacuous: two degrees off that fold it reads waves;
            %   (d) the first-order focal length is the figured design's.
            lam = tc.Lam;  a = tc.args_();
            lay = tc.layout_([-7.2 0 -4]);
            [t2, li] = linear_astig_fold(lay, 2);
            tc.verifyEqual(t2, 7.063, 'AbsTol', 0.02, 'M2''s fold, real object at M3');
            tc.verifyEqual(li.m(3), 1, 'AbsTol', 0.01, 'M3 images 1:1, a real object');
            lay.tilt_deg(2) = t2;
            [~, c] = confocal_start(lay, a{:});
            tc.verifyLessThan(abs(mean(c.linear_astig_m))/lam, 0.05, ...
                'the engine reads linear astigmatism at the formula''s fold (real object)');

            l6 = struct('D',6.0, 'wavelength',lam, 'R',[38.4 3.8 4.0], 'spacing',[17.5 14.5], ...
                        'tilt_deg',[-5.6 5.7 0], 'convex',[false true false]);
            [t3, l6i] = linear_astig_fold(l6, 3);
            tc.verifyLessThan(l6i.m(3), 0, 'M3 sits inside the converging beam: a virtual object');
            f6 = [a, {'field_arcmin', 0.35}];
            l6.tilt_deg(3) = t3;
            [T6, c6] = confocal_start(l6, f6{:});
            tc.verifyLessThan(abs(mean(c6.linear_astig_m))/lam, 0.02, ...
                'the engine reads linear astigmatism at the formula''s fold (virtual object)');
            l6.tilt_deg(3) = t3 + 2;
            [~, c6b] = confocal_start(l6, f6{:});
            tc.verifyGreaterThan(abs(mean(c6b.linear_astig_m))/lam, 0.1, ...
                'two degrees off the tied fold must show (measured 0.140 waves): this check is vacuous otherwise');
            T6.build('', 'init', false);
            nE = numel(T6.spec.elt);  macos.trace(nE);
            fo = macos.first_order_properties(nE);
            tc.verifyEqual(fo.efl_baseunits, l6i.efl_m, 'RelTol', 0.005, ...
                'the figured design keeps the base spheres'' first-order focal length');
        end

        function test_a_layout_that_cannot_be_figured_this_way_is_refused_by_name(tc)
            a = tc.args_();
            lay = tc.layout_([-7.2 8.46 12]);  lay.convex = [true true false];
            tc.verifyError(@() confocal_start(lay, a{:}), 'macos:design:confocal_start:noRealImage');
            lay = tc.layout_([-7.2 8.46 12]);  lay.spacing = 22.0;
            tc.verifyError(@() confocal_start(lay, a{:}), 'macos:design:confocal_start:layout');
        end
    end
end
