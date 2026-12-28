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
        function S = strehl_of_(~, W, M, lam)
            % the report's Strehl of a given map: coherent sum over the valid rays, piston and tilt fitted out
            m = logical(M) & isfinite(W) & (abs(W) < 1e30);
            [ry, rx] = find(m);
            A = [ones(nnz(m),1), rx - mean(rx), ry - mean(ry)];
            S = abs(mean(exp(1i*2*pi/lam*(W(m) - A*(A\W(m))))))^2;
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
        function test_the_design_helpers_read_the_pupil_too(tc)
            % design/src's field diagnostic and the report's Strehl took macos.opd() after a trace to the LAST
            % element, the focal plane, until 2026-11-27 (the Strehl's own header said "exit-pupil-referenced").
            % Both now go through Telescope.wavefront, with or without a pupil in the design.
            addpath(design_src_path());
            t = tc.tma_();  lam = t.spec.wavelength;  nE = numel(t.spec.elt);
            f = [0, deg2rad(2.4/60)];
            [~, ~, rp] = t.wavefront('field', f, 'remove','piston');
            [~, ~, rt] = t.wavefront('field', f, 'remove','tilt');
            [~, ~, rf] = t.wavefront('field', f, 'remove','focus');
            % the fixture must tell the two reads apart
            t.trace_at_field(f);  F = macos.opd();  Mf = logical(macos.opd_mask());  t.trace_at_field([]);
            tc.assertGreaterThan(abs(std(F(Mf)) - rp), 0.05*rp, 'the fixture must tell the focal plane from the pupil');
            d = wfe_field_diag(t, f, 'quiet', true);
            tc.verifyEqual(d.rms_raw*lam,   rp, 'RelTol', 1e-9, 'wfe_field_diag: raw is the piston-removed pupil read');
            tc.verifyEqual(d.rms_tilt*lam,  rt, 'RelTol', 1e-9, 'wfe_field_diag: -tilt is the tilt-removed pupil read');
            tc.verifyEqual(d.rms_focus*lam, rf, 'RelTol', 1e-9, 'wfe_field_diag: -focus is the best-focus pupil read');
            tc.verifyEqual(numel(t.spec.elt), nE, 'wfe_field_diag must hand the design back as it came');
            tc.verifyFalse(isfield(t.spec, 'trace_field'), 'and at its own field');

            % the report's Strehl: the coherent sum over the tilt-removed PUPIL wavefront at the ring's worst point
            t = macos.design.Telescope('family','TMA', 'aperture_diameter_m',1.0, ...
                'model_size',tc.ModelSize, 'grid_npts',tc.GridNpts);
            t.add_mirror('M1','radius_m',8.0,'spacing_after_m',3.0);
            t.add_mirror('M2','radius_m',2.0,'spacing_after_m',4.5);
            t.add_mirror('M3','radius_m',4.0,'spacing_after','derive');
            t.add_focal_plane('FP');  t.build();  t.add_pupil();
            lam = t.spec.wavelength;
            ring = macos.design.field_ring(2.4, 'units','arcmin');
            dr = wfe_field_diag(t, ring, 'quiet', true);
            [~, iw] = max(dr.rms_raw);
            [W, M] = t.wavefront('field', ring(iw,:));
            want = tc.strehl_of_(W, M, lam);
            t.trace_at_field(ring(iw,:));  F = macos.opd();  Mf = logical(macos.opd_mask());  t.trace_at_field([]);
            atfp = tc.strehl_of_(F, Mf, lam);
            tc.assertGreaterThan(abs(atfp - want), 1e-4, 'the fixture''s Strehl must tell the focal plane from the pupil');
            rep = design_report(t, 'rings_arcmin', 2.4, 'quiet', true);
            tc.verifyEqual(rep.strehl(2), want, 'AbsTol', 1e-9, 'design_report: the Strehl is taken on the exit pupil''s sphere');
            tc.verifyEqual(rep.wfe_raw(2), max(dr.rms_raw), 'RelTol', 1e-9);
            % the peak to valley beside each rms is over the same rays of the same wavefront
            wv = W(M);
            tc.verifyEqual(dr.rms_raw(iw), std(wv)/lam, 'RelTol', 1e-9);
            tc.verifyEqual(dr.pv_raw(iw), (max(wv) - min(wv))/lam, 'RelTol', 1e-9, 'wfe_field_diag: pv_raw is max - min over the rays of rms_raw');
            tc.verifyEqual(rep.wfe_pv_raw(2), dr.pv_raw(iw), 'RelTol', 1e-9, 'design_report: the PV of the ring''s worst point by raw rms');
            [~, it] = max(dr.rms_tilt);
            tc.verifyEqual(rep.wfe_pv_tilt(2), dr.pv_tilt(it), 'RelTol', 1e-9);
            % all four rungs of the ladder, rms and peak to valley, against a fit written here in the
            % map's own pixel coordinates (wfe_field_diag fits in centered, scaled ones; the spans are
            % the same, so the residuals are): a swap of two columns, or a PV taken on another
            % residual than its rms, fails here
            [ny, nx] = size(W);  [Xp, Yp] = meshgrid(1:nx, 1:ny);
            xp = Xp(M) - (nx + 1)/2;  yp = Yp(M) - (ny + 1)/2;   % about the grid's center
            Bt = [ones(size(xp)), xp, yp];  Bf = [Bt, xp.^2 + yp.^2];  Ba = [Bf, xp.^2 - yp.^2, xp.*yp];
            res = [wv, wv - Bt*(Bt\wv), wv - Bf*(Bf\wv), wv - Ba*(Ba\wv)] / lam;
            got_rms = [dr.rms_raw(iw), dr.rms_tilt(iw), dr.rms_focus(iw), dr.rms_astig(iw)];
            got_pv  = [dr.pv_raw(iw),  dr.pv_tilt(iw),  dr.pv_focus(iw),  dr.pv_astig(iw)];
            tc.verifyEqual(got_rms, std(res, 0, 1), 'RelTol', 1e-7, 'the four rms rungs');
            tc.verifyEqual(got_pv, max(res, [], 1) - min(res, [], 1), 'RelTol', 1e-7, 'the four PV rungs, each over its own rms''s residual');
            % the rungs must differ by far more than the comparison's tolerance (1e-7), or a swap could not be seen
            tc.assertGreaterThan(min(abs(diff(got_pv)) ./ got_pv(1:3)), 1e-5, 'the fixture''s four PV values must differ by 100 times the tolerance');
            tc.assertGreaterThan(min(abs(diff(got_rms)) ./ got_rms(1:3)), 1e-5, 'and its four rms values too');
            tc.verifySubstring(rep.text, 'PV: the');
            hdr = regexp(rep.text, 'field\s+raw\s+PV\s+-tilt\s+PV', 'once');
            tc.verifyNotEmpty(hdr, 'the field table carries a PV column beside each rms');
        end
        function test_a_solve_says_what_it_did_to_the_image(tc)
            % The pupil merit is taken about each field's own chief ray and does not hold the image in place
            % (sz_tma, 2026-11-27: 0.07 waves with the image 5 m across the detector).  Every CALIB solve of the
            % class now reports the chief ray's move and turn at the detector, and warns past 5 degrees.
            t = tc.tma_();
            res = tc.verifyWarningFree(@() t.optimize('fields_arcmin',[1.2 2.4], 'max_iters',3));
            tc.verifyLessThan(res.chief_turn_deg, 0.01, 'conics on a coaxial design cannot turn the axial chief ray');
            tc.verifyLessThan(res.chief_shift_m, 1e-6);
            tc.verifyLessThan(res.chief_off_normal_deg, 0.01);
            tc.verifyEqual(res.fnum_after, res.fnum_before, 'RelTol', 0.01, 'conics alone leave the focal ratio alone');
            tc.verifyEqual(res.fnum_before, t.spec.derived.fnum, 'RelTol', 0.02, 'the cone''s focal ratio is the design''s');
            t = tc.tma_();
            rf = t.optimize_freeform(3, 'modes', [5 6], 'fields_arcmin', [1.2 2.4], 'max_iters', 3);
            tc.verifyTrue(isfinite(rf.chief_turn_deg) && isfinite(rf.chief_shift_m), 'optimize_freeform reports it too');
            tc.verifyLessThan(rf.chief_turn_deg, 5);
            % a solve TOLD to turn the beam (a direction row 8 degrees off, M3's tip and tilt free) must say so
            t = tc.tma_();
            nE = numel(t.spec.elt);
            s = macos.trace(nE);  ri = macos.get_ray_info(s.nRays);
            u = ri.dir(:,1) / norm(ri.dir(:,1));  e = null(u.');
            v = cosd(8)*u + sind(8)*e(:,1);
            rt = tc.verifyWarning(@() t.optimize('fields_arcmin',[], 'dofs',[1 1 0 0 0 0 0 0], 'elts',3, ...
                                                 'beam_dir',v, 'hold_image',false, 'max_iters',40), 'macos:design:Telescope:imageMoved');
            tc.verifyGreaterThan(rt.chief_turn_deg, 5, sprintf('the solve turned the chief ray %.2f deg', rt.chief_turn_deg));
            tc.verifyGreaterThan(rt.chief_shift_m, 0.01);
            % and a solve told to change the plate scale (position rows 15 % further out, M2 and M3 radii free)
            t = tc.tma_();
            f = [0, deg2rad(2.4/60)];
            s = macos.trace(nE);  ri = macos.get_ray_info(s.nRays);  c = ri.pos(:,1);
            t.trace_at_field(f);  s = macos.trace(nE);  ri = macos.get_ray_info(s.nRays);  p = ri.pos(:,1);  t.trace_at_field([]);
            rs = tc.verifyWarning(@() t.optimize('fields', f, 'dofs',[0 0 0 0 0 0 1 0], 'elts',[2 3], ...
                                                 'beam_pos_fov',[c, c + 1.15*(p - c)], 'beam_wt', 100, 'max_iters',40), ...
                                  'macos:design:Telescope:focalRatioMoved');
            tc.verifyGreaterThan(abs(rs.fnum_after/rs.fnum_before - 1), 0.05, sprintf('f/%.2f to f/%.2f', rs.fnum_before, rs.fnum_after));
        end
        function test_hold_image_holds_each_fields_image(tc)
            % 'hold_image' takes each field's chief-ray landing from the design entering the solve (image_points)
            % and gives them to CALIB as its image-position rows.  It is ON unless set false (Dave, 2026-11-27:
            % "Default should be on as a legitimate constraint").
            f = [0, deg2rad(2.4/60)];
            t = tc.tma_();  nE = numel(t.spec.elt);
            T = t.image_points([0 0; f]);
            tc.verifySize(T, [3 2]);
            s = macos.trace(nE);  ri = macos.get_ray_info(s.nRays);
            tc.verifyEqual(T(:,1), ri.pos(:,1), 'AbsTol', 1e-12, 'the nominal field''s image point is its chief ray''s landing');
            t.trace_at_field(f);  s = macos.trace(nE);  ri = macos.get_ray_info(s.nRays);  t.trace_at_field([]);
            tc.verifyEqual(T(:,2), ri.pos(:,1), 'AbsTol', 1e-12, 'and so is an off-axis field''s');
            tc.verifyGreaterThan(norm(T(:,2) - T(:,1)), 1e-3, 'the two fields land apart');
            tc.verifyFalse(isfield(t.spec, 'trace_field'), 'image_points must leave the design at its own field');
            tc.verifyEqual(numel(t.spec.elt), nE);
            tc.verifyError(@() t.optimize('fields', f, 'hold_image', true, 'beam_pos_fov', T), 'macos:design:Telescope:holdImage');
            % the same solve, radii and conics of M2 and M3 free over two fields, without and with the hold
            go = @(tt, varargin) tt.optimize('fields', f, 'dofs',[0 0 0 0 0 0 1 1], 'elts',[2 3], 'max_iters',25, varargin{:});
            ws = warning('off', 'macos:design:Telescope:focalRatioMoved');  restore = onCleanup(@() warning(ws));
            t0 = tc.tma_();  r0 = go(t0, 'hold_image', false);  T0 = t0.image_points([0 0; f]);
            t1 = tc.tma_();  r1 = go(t1);                       T1 = t1.image_points([0 0; f]);   % not said: held
            tc.verifyFalse(r0.image_held);  tc.verifyTrue(r1.image_held, 'a solve that does not say is held');
            t4 = tc.tma_();  r4 = go(t4, 'hold_image', true);
            tc.verifyTrue(r4.image_held);
            tc.verifyEqual(r4.wfe_after, r1.wfe_after, 'RelTol', 1e-9, 'said true and not said are the same solve');
            t5 = tc.tma_();  r5 = go(t5, 'beam_pos_fov', T);
            tc.verifyTrue(r5.image_held, 'the caller''s own targets hold it');
            t6 = tc.tma_();  r6 = t6.optimize('fields', f, 'max_iters', 3, 'fpa_dofs', [0 0 0 0 0 1 0 0]);
            tc.verifyFalse(r6.image_held, 'a solve for the detector''s own place is not held unless told');
            % the held image's own weight: a plate-scale change of 0.1 % weighs like one wave (not the engine's 1,
            % at which a micron on the detector weighs like a micron of wavefront)
            h = max(norm(T(:,2) - T(:,1)), r1.fnum_before * 1.0 * tan(pi/180/60));
            tc.verifyEqual(r1.beam_wt, (t1.spec.wavelength / (1e-3*h))^2, 'RelTol', 1e-3, 'the hold''s weight is (lambda / (0.001 h))^2');
            tc.verifyLessThan(r1.beam_wt, 0.5, 'and on this fixture that is well under 1');
            tc.verifyEqual(r5.beam_wt, 1, 'the caller''s own targets keep the weight of before');
            t7 = tc.tma_();  r7 = go(t7, 'beam_wt', 0.5);
            tc.verifyEqual(r7.beam_wt, 0.5, 'a weight that is said is used');
            tc.verifyEqual(r0.beam_wt, 1, 'no beam rows: the engine''s default');
            % what the solve did to the plate scale, by the image points themselves
            tc.verifyTrue(isnan(r0.plate_scale_change), 'no image points held: no plate scale to report');
            tc.verifyLessThan(r1.plate_scale_change, 1e-4, sprintf('held: the plate scale moved %.3g', r1.plate_scale_change));
            want = abs(norm(T1(:,2) - T1(:,1)) / norm(T(:,2) - T(:,1)) - 1);
            tc.verifyEqual(r1.plate_scale_change, want, 'AbsTol', 1e-9, 'it is the image distance''s relative change against the targets''');
            free = norm((T0(:,2) - T0(:,1)) - (T(:,2) - T(:,1)));  held = norm((T1(:,2) - T1(:,1)) - (T(:,2) - T(:,1)));
            tc.assertGreaterThan(free, 2e-6, sprintf('the fixture''s free solve must move the field''s image (%.3g um)', free*1e6));
            tc.verifyLessThan(held, 0.1*free, sprintf('held %.3g um against free %.3g um', held*1e6, free*1e6));
            tc.verifyEqual(r1.fnum_after, r1.fnum_before, 'RelTol', 0.01, 'the held solve keeps the focal ratio');
            tc.verifyLessThan(max(r1.wfe_after), max(r1.wfe_before), 'and still improves the wavefront');
            % and the freeform solve: low-order departures on M3 (tilts among them) over the same two fields
            gf = @(tt, varargin) tt.optimize_freeform(3, 'modes',[2 3 4 5 6], 'fields', f, 'max_iters',15, varargin{:});
            t2 = tc.tma_();  gf(t2, 'hold_image', false);  A = t2.image_points([0 0; f]);
            t3 = tc.tma_();  rg = gf(t3);                  B = t3.image_points([0 0; f]);      % not said: held
            tc.verifyTrue(rg.image_held);
            freeF = max(vecnorm(A - T));  heldF = max(vecnorm(B - T));
            tc.assertGreaterThan(freeF, 2e-6, sprintf('the fixture''s free freeform solve must move an image (%.3g um)', freeF*1e6));
            tc.verifyLessThan(heldF, 0.1*freeF, sprintf('freeform: held %.3g um against free %.3g um', heldF*1e6, freeF*1e6));
            fprintf('hold_image freeform fixture: free %.3g um, held %.3g um\n', freeF*1e6, heldF*1e6);
            fprintf('hold_image fixture: free %.3g um (f/%.3f to f/%.3f, worst %.4g nm), held %.3g um (f/%.3f to f/%.3f, worst %.4g nm)\n', ...
                free*1e6, r0.fnum_before, r0.fnum_after, max(r0.wfe_after)*1e9, held*1e6, r1.fnum_before, r1.fnum_after, max(r1.wfe_after)*1e9);
        end

        function test_image_points_resolves_an_unbuilt_layout(tc)
            % image_points on a telescope never built counts its elements after resolving the layout
            t0 = tc.tma_();  nE = numel(t0.spec.elt);
            T0 = t0.image_points([0 0]);
            t = macos.design.Telescope('family','TMA', 'aperture_diameter_m',1.0, ...
                'model_size',tc.ModelSize, 'grid_npts',tc.GridNpts);
            t.add_mirror('M1','radius_m',8.0,'spacing_after_m',3.0);
            t.add_mirror('M2','radius_m',2.0,'spacing_after_m',4.5);
            t.add_mirror('M3','radius_m',4.0,'spacing_after','derive');
            tc.assertEmpty(t.spec.elt, 'fixture: layout not resolved yet');
            T = t.image_points([0 0]);
            tc.verifyEqual(numel(t.spec.elt), nE);
            tc.verifyTrue(all(isfinite(T)), 'the chief ray must land on the detector');
            tc.verifyEqual(T, T0, 'AbsTol', 1e-12, 'the same design, built or not, lands in the same place');
        end

        function test_hold_image_true_with_fpa_dofs_is_refused(tc)
            % the image targets would pin the detector that is being solved for: said true, it is an
            % error (not said, it is only declined, as test_hold_image_holds_each_fields_image holds).
            f = [0, deg2rad(2.4/60)];
            t = tc.tma_();
            tc.verifyError(@() t.optimize('fields', f, 'max_iters', 3, 'hold_image', true, ...
                'fpa_dofs', [0 0 0 0 0 1 0 0]), 'macos:design:Telescope:holdImage');
        end
    end
end
