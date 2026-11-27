classdef tWavefrontAtPupil < matlab.unittest.TestCase
%TWAVEFRONTATPUPIL  The design layer reads its wavefront on the exit pupil's reference sphere (2026-11-27).
%
%   Dave's ruling of 2026-09-08 (the wavefront is read at the pupil) reached the sensitivities then; the design
%   layer's own figures and optimizer merits were still taken at the focal plane, where the engine's OPD is the
%   path to each ray's landing point: for a wavefront W over pupil radius rho, W - rho dW/drho.  These gates hold
%   the reader (Telescope.wavefront), the two engine fixes it needed, and the contract that a design with no
%   pupil is handed back as it came.
%
%   The known answer is a mirror's own sag (Fermat): a change dK of the conic constant of a mirror of radius R
%   at the stop changes the sag at height r by dK r^4 / (8 R^3), and the reflected path by twice that, shorter
%   for a concave mirror: a rho^4 term of -2 dK (D/2)^4 / (8 R^3) at the pupil's edge.
    properties (Constant)
        ModelSize = 128
        GridNpts  = 41
    end
    methods (Access = private)
        function t = tma_(tc, k1)
            % the coaxial TMA of tDesignTelescope; K1 (optional) sets M1's conic outright
            t = macos.design.Telescope('family','TMA', 'aperture_diameter_m',1.0, ...
                'model_size',tc.ModelSize, 'grid_npts',tc.GridNpts);
            if nargin < 2
                t.add_mirror('M1','radius_m',8.0,'spacing_after_m',3.0);
            else
                t.add_mirror('M1','radius_m',8.0,'spacing_after_m',3.0, 'conic',k1);
            end
            t.add_mirror('M2','radius_m',2.0,'spacing_after_m',4.5);
            t.add_mirror('M3','radius_m',4.0,'spacing_after','derive');
            t.build();
        end
        function r = fit_(~, t, W, M, what)
            % the class's own fit of a given map (a private method, reached through the object)
            r = t.wavefront_rms(W, M, what);
        end
        function c4 = rho4_(~, dW, M)
            % the rho^4 coefficient of a wavefront change, piston, tilt and focus fitted beside it
            [n1, n2] = size(dW);
            [X, Y] = meshgrid(linspace(-1,1,n2), linspace(-1,1,n1));
            x = X(M);  y = Y(M);  x = x - mean(x);  y = y - mean(y);
            s = max(hypot(x, y));  x = x/s;  y = y/s;  r2 = x.^2 + y.^2;
            c = [ones(size(x)), x, y, r2, r2.^2] \ dW(M);
            c4 = c(5);
        end
    end
    methods (TestClassSetup)
        function setupClass(tc)
            macos.init(tc.ModelSize);
        end
    end
    methods (Test)
        function test_a_conic_change_reads_as_the_mirrors_sag(tc)
            R = 8.0;  D = 1.0;  dK = 2e-3;
            t0 = tc.tma_();  k1 = t0.spec.elt(1).Kc;
            [W0, M0] = t0.wavefront('remove','piston');
            t1 = tc.tma_(k1 + dK);
            tc.assertEqual(t1.spec.elt(1).Kc, k1 + dK, 'AbsTol', 1e-15, 'the fixture must carry the changed conic');
            [W1, M1] = t1.wavefront('remove','piston');
            M = M0 & M1;
            sag = -2*dK*(D/2)^4/(8*R^3);                       % metres at the pupil's edge
            got = tc.rho4_(W1 - W0, M);
            tc.verifyEqual(got, sag, 'RelTol', 0.05, ...
                sprintf('at the pupil a conic change must read as the mirror''s sag: %.4g nm against %.4g nm', got*1e9, sag*1e9));
            % the bite: the same change read at the focal plane is the wavefront times (1 - 4) = -3
            nE = numel(t0.spec.elt);
            t0.trace_at_field([]);  macos.trace(nE);  F0 = macos.opd();  Mf0 = logical(macos.opd_mask());
            t1.trace_at_field([]);  macos.trace(nE);  F1 = macos.opd();  Mf1 = logical(macos.opd_mask());
            fp = tc.rho4_(F1 - F0, Mf0 & Mf1);
            tc.verifyEqual(fp/got, -3, 'AbsTol', 0.3, ...
                sprintf('the focal-plane read of the same change must be about -3 times it (the reason for this class): %.3f', fp/got));
        end
        function test_a_pupil_beyond_the_image_keeps_its_rays(tc)
            % This fixture's exit pupil lies 1.23 m BEYOND its focal plane.  Until 2026-11-27 FEX pointed the
            % reference sphere's normal away from the image there, the sphere was centred on the far side, and
            % every ray missed it: no wavefront, and CALIB's OptFEX solve failed (calib_run failed).
            t = tc.tma_();
            t.add_pupil();
            nE = numel(t.spec.elt);
            ep = t.spec.elt(nE-1).Vpt(:);  fp = t.spec.elt(nE).Vpt(:);  m3 = t.spec.elt(nE-3).Vpt(:);
            tc.assertGreaterThan(dot(ep - fp, fp - m3), 0, 'the fixture must have its exit pupil beyond the image');
            for f = [0, 1, 2.4]                                % arcmin, +y
                [~, M, rms] = t.wavefront('field', [0, deg2rad(f/60)]);
                tc.verifyGreaterThan(nnz(M), 1000, sprintf('field %.1f arcmin: the rays must reach the pupil (%d did)', f, nnz(M)));
                tc.verifyTrue(isfinite(rms) && rms < 1e-6, sprintf('field %.1f arcmin: a finite wavefront (%.3g m)', f, rms));
                psi = macos.get_elt_psi(nE-1);  v = macos.get_elt_vpt(nE-1);
                tc.verifyGreaterThan(dot(psi(:), fp - v(:)), 0, 'after FEX the pupil''s normal must point at the image');
            end
            res = t.optimize('fields_arcmin',[1.2 2.4], 'max_iters',60);
            tc.verifyTrue(res.converged, 'the exit-pupil merit must solve on a pupil beyond the image');
            tc.verifyLessThan(max(res.wfe_after), 5e-9, sprintf('and reach the fixture''s nm-level optimum: %s nm', mat2str(res.wfe_after*1e9, 4)));
        end
        function test_a_design_without_a_pupil_is_handed_back_as_it_came(tc)
            t = tc.tma_();
            rx0 = t.save([tempname '.in']);  txt0 = fileread(rx0);  delete(rx0);
            n0 = numel(t.spec.elt);
            [W, M, rms] = t.wavefront();
            tc.verifyEqual(size(W), size(M));  tc.verifyTrue(isfinite(rms));
            tc.verifyEqual(numel(t.spec.elt), n0, 'wavefront() must not leave its pupil in the design');
            tc.verifyFalse(isfield(t.spec, 'pupil'));
            tc.verifyEqual(macos.num_elt(), n0, 'and the engine must hold the design as it came');
            scan = t.realize_apertures('fields_arcmin', [0 1], 'quiet', true);
            tc.verifyEqual(numel(t.spec.elt), n0, 'realize_apertures must not leave its pupil in the design');
            tc.verifyTrue(all(isfinite(scan.wfe)));
            t2 = tc.tma_();                                    % apertures aside, the deck is the same text
            t2.wavefront('field', [0, deg2rad(1/60)]);
            rx1 = t2.save([tempname '.in']);  txt1 = fileread(rx1);  delete(rx1);
            tc.verifyEqual(txt1, txt0, 'a read at a field must leave the emitted deck unchanged');
            res = t2.optimize('fields_arcmin',[1.2 2.4], 'max_iters',10);
            tc.verifyEqual(numel(t2.spec.elt), n0, 'optimize must not leave its pupil in the design');
            tc.verifyTrue(all(res.var_elts <= n0));
        end
        function test_the_three_removals_are_ordered_and_agree_with_the_scan(tc)
            t = tc.tma_();
            f = [0, deg2rad(2.4/60)];
            [~, ~, rp] = t.wavefront('field', f, 'remove','piston');
            [~, ~, rt] = t.wavefront('field', f, 'remove','tilt');
            [~, ~, rf] = t.wavefront('field', f, 'remove','focus');
            tc.verifyGreaterThanOrEqual(rp, rt);  tc.verifyGreaterThanOrEqual(rt, rf);
            tc.verifyGreaterThan(rp, 1.5*rf, 'off axis, on the seed, tilt and focus must be a real part of the piston-only figure');
            lam = t.spec.wavelength;
            sg = t.realize_apertures('fields_arcmin', 2.4, 'quiet', true, 'metric','global');
            tc.verifyEqual(sg.wfe*lam, rt, 'RelTol', 1e-9, 'the scan''s global metric is the tilt-removed read');
            % each removal against a fit made here, on a map given a tilt and a focus of known size on top of
            % the design's own (the fixture alone has too little tilt for a wrong basis to show)
            [W, M] = t.wavefront('field', f, 'remove','piston');
            [n1, n2] = size(W);
            [X, Y] = meshgrid(linspace(-1,1,n2), linspace(-1,1,n1));
            x = X(M);  y = Y(M);  x = x - mean(x);  y = y - mean(y);
            s = max(hypot(x, y));  x = x/s;  y = y/s;
            w = W(M) + 40e-9*x - 25e-9*y + 30e-9*(2*(x.^2 + y.^2) - 1);
            own = @(B) std(w - B*(B\w));
            ep = own(ones(size(x)));  et = own([ones(size(x)), x, y]);  ef = own([ones(size(x)), x, y, 2*(x.^2+y.^2)-1]);
            tc.assertGreaterThan(ep, 1.2*et);  tc.assertGreaterThan(et, 1.2*ef);    % the added terms must matter
            Wg = W;  Wg(M) = w;
            got = @(what) tc.fit_(t, Wg, M, what);
            tc.verifyEqual(got('piston'), ep, 'RelTol', 1e-9);
            tc.verifyEqual(got('tilt'),   et, 'RelTol', 1e-9, 'tilt removal must remove the tilt');
            tc.verifyEqual(got('focus'),  ef, 'RelTol', 1e-9, 'focus removal must remove the focus');
        end
        function test_every_optimizers_merit_is_the_pupil_wavefront(tc)
            % The seed's wavefront on axis is 1.2 nm rms at the pupil and reads 6.2 nm at the focal plane, so a
            % merit taken at the wrong element shows as a factor of five in the solve's own starting figure.
            t = tc.tma_();
            nE = numel(t.spec.elt);
            [~, ~, pupil] = t.wavefront('remove','piston');
            t.trace_at_field([]);  macos.trace(nE);  F = macos.opd();  Mf = logical(macos.opd_mask());
            tc.assertGreaterThan(std(F(Mf)), 3*pupil, 'the fixture must tell the two reads apart');
            res = t.optimize('fields_arcmin',[1.2 2.4], 'max_iters',3);
            tc.verifyEqual(res.wfe_before(1), pupil, 'RelTol', 0.1, ...
                sprintf('optimize: CALIB''s starting merit on axis must be the pupil wavefront (%.3g against %.3g nm)', res.wfe_before(1)*1e9, pupil*1e9));
            t = tc.tma_();
            rf = t.optimize_freeform(3, 'modes', [5 6], 'fields_arcmin', [1.2 2.4], 'max_iters', 3);
            tc.verifyEqual(rf.wfe_before(1), pupil, 'RelTol', 0.1, ...
                sprintf('optimize_freeform: the same (%.3g against %.3g nm)', rf.wfe_before(1)*1e9, pupil*1e9));
            tc.verifyEqual(numel(t.spec.elt), nE, 'optimize_freeform must not leave its pupil in the design');
            t = tc.tma_();
            [~, ~, tilt] = t.wavefront('remove','tilt');
            ra = t.optimize_aspheres(1, 'nterms', 1, 'max_evals', 4);
            tc.verifyEqual(ra.wfe_before*t.spec.wavelength, tilt, 'RelTol', 1e-6, 'optimize_aspheres: its starting figure is the tilt-removed pupil read');
            tc.verifyEqual(numel(t.spec.elt), nE, 'optimize_aspheres must not leave its pupil in the design');
            tc.verifyEqual(macos.num_elt(), nE, 'and the engine must hold the design as it came');
        end
    end
end
