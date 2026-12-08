classdef tBeamFocus < matlab.unittest.TestCase
%TBEAMFOCUS  macos.beam_focus, macos.design.place_collimated, macos.beam_focus_between (model 128).
%   Benches built here with macos.design.Bench: a point source, plano-convex singlets with spherical faces, a
%   camera.  The figures tested are the engine's own rays', read by least squares over the beam.
%   What must be SEEN: a lens at its paraxial focus is not collimated; a lens slid by a known length changes the
%   defocus by the length's worth; a lens placed by the search leaves none; behind an objective the paraxial place
%   is wrong and the wavefront at the camera says so.

    properties (Constant)
        ModelSize = 128
        LAM = 6.328e-4          % mm
    end

    properties
        tmp
    end

    methods (TestClassSetup)
        function setupClass(tc)
            macos.init(tc.ModelSize);
            tc.tmp = tempname;  mkdir(tc.tmp);
        end
    end

    methods (TestClassTeardown)
        function teardown(tc)
            if isfolder(tc.tmp), rmdir(tc.tmp, 's'); end
        end
    end

    methods (Test)

        function test_a_singlet_at_its_paraxial_focus_is_not_collimated(tc)
            % f 100 at f/4, its flat face to the source: the paraxial place leaves eleven waves of defocus
            [L, iCam] = tc.one_lens(0);
            m = macos.beam_focus(L.i_pow, tc.LAM);
            tc.verifyEqual(m.defocus, 11.04, 'AbsTol', 0.1);
            tc.verifyFalse(m.collimated);
            tc.verifyEqual(m.radius, 100 * tan(deg2rad(14.25) / 2), 'RelTol', 0.02);
            tc.verifyEqual(m.to_focus, m.radius^2 / (2 * tc.LAM * m.defocus), 'RelTol', 1e-12);
            % the focus is left in the wavefront: it is the root of what is not focus and the focus, squared and summed
            tc.verifyGreaterThan(m.rms, m.rms_focus_out);
            tc.verifyEqual(m.rms, hypot(m.rms_focus_out, m.defocus / (2 * sqrt(3))), 'RelTol', 0.05);
            tc.verifyGreaterThan(m.pv, 3 * m.rms);
            % the beam goes on unchanged to the camera: the same wave is read there, on a flat plane
            c = macos.beam_focus(iCam, tc.LAM);
            tc.verifyEqual(c.defocus, m.defocus, 'RelTol', 0.02);
            tc.verifyEqual(c.rms, m.rms, 'RelTol', 0.02);
        end

        function test_a_lens_slid_changes_the_defocus_by_the_slides_worth(tc)
            % a lens moved by d along the beam: R^2 d / (2 f^2 wavelength) more waves at the edge, + when it goes from the source
            L = tc.one_lens(0);
            m0 = macos.beam_focus(L.i_pow, tc.LAM);
            for d = [0.5, -0.5]
                L = tc.one_lens(d);
                m = macos.beam_focus(L.i_pow, tc.LAM);
                tc.verifyEqual(m.defocus - m0.defocus, m0.radius^2 * d / (2 * 100^2 * tc.LAM), 'RelTol', 0.08);     % 6 waves; the formula is the paraxial one
            end
        end

        function test_a_lens_is_slid_to_where_the_beam_leaves_it_collimated(tc)
            L = tc.one_lens(0);
            elts = [L.i_flat L.i_pow];
            v0 = [macos.get_elt_vpt(elts(1)), macos.get_elt_vpt(elts(2))];
            out = macos.design.place_collimated(elts, tc.LAM);
            tc.verifyLessThan(abs(out.after.defocus), 1e-6);
            tc.verifyTrue(out.after.collimated);
            tc.verifyEqual(out.before.defocus, 11.04, 'AbsTol', 0.1);
            % nearer the source than the paraxial focus, by the lens's own spherical aberration
            tc.verifyLessThan(out.shift, -0.6);  tc.verifyGreaterThan(out.shift, -1.2);
            tc.verifyEqual(out.along, [1; 0; 0], 'AbsTol', 1e-12);
            % both faces moved, by the same vector; and the wavefront fell to what is not focus
            v1 = [macos.get_elt_vpt(elts(1)), macos.get_elt_vpt(elts(2))];
            tc.verifyEqual(v1 - v0, out.shift * [out.along, out.along], 'AbsTol', 1e-12);
            tc.verifyEqual(out.after.rms, out.before.rms_focus_out, 'RelTol', 0.05);
            tc.verifyLessThan(out.after.rms, out.before.rms / 3);
            % the script that builds the bench keeps the place by adding the shift to its own distance
            L = tc.one_lens(out.shift);
            m = macos.beam_focus(L.i_pow, tc.LAM);
            tc.verifyLessThan(abs(m.defocus), 1e-4);
        end

        function test_behind_an_objective_the_paraxial_place_is_wrong_and_the_camera_says_so(tc)
            % a collimator, a spherical objective at f/10, a relay singlet behind its focus, a camera
            [F, iCam, S] = tc.relay();
            macos.design.place_collimated([S.i_flat S.i_pow], tc.LAM);       % the collimator first, as a bench is aligned
            m0 = macos.beam_focus(F.i_pow, tc.LAM);
            c0 = macos.beam_focus(iCam, tc.LAM);
            tc.verifyEqual(m0.defocus, 0.463, 'AbsTol', 0.02);              % at the place its focal length gives: nearly half a wave
            tc.verifyFalse(m0.collimated);
            out = macos.design.place_collimated([F.i_flat F.i_pow], tc.LAM);
            c1 = macos.beam_focus(iCam, tc.LAM);
            tc.verifyLessThan(abs(out.after.defocus), 1e-6);
            tc.verifyLessThan(out.shift, 0);                                % toward the objective's focus
            % the wavefront at the camera, its focus left in: over Marechal's 0.07 before, under it after
            tc.verifyEqual(c0.rms, 0.142, 'AbsTol', 0.01);
            tc.verifyEqual(c1.rms, 0.055, 'AbsTol', 0.005);
            % with the focus taken out the two places read alike: that figure cannot tell them apart
            tc.verifyEqual(c0.rms_focus_out, c1.rms_focus_out, 'RelTol', 0.05);
            % the two beams, one against the other at the camera: nearly half a wave of round fringes
            b = macos.beam_focus_between(c0, c1);
            tc.verifyEqual(b.difference, 0.46, 'AbsTol', 0.03);
            tc.verifyFalse(b.alike);
        end

        function test_a_part_of_a_beam_is_read_by_itself(tc)
            % the relay at the place its focal length gives.  The beam at the camera is W rho^4 + a rho^2: W from
            % what is left with the focus out (W / (6 sqrt 5) rms), and W + a its defocus over the whole width.  Over
            % the inner 0.7 of the radius the defocus is W x 0.7^4 + a x 0.7^2: NOT (W + a) x 0.7^2, which is what
            % bringing the whole beam's figure down by the square of the radii gives.
            [F, iCam, S] = tc.relay();
            macos.design.place_collimated([S.i_flat S.i_pow], tc.LAM);
            all_ = macos.beam_focus(iCam, tc.LAM);
            part = macos.beam_focus(iCam, tc.LAM, 'within', 0.7 * all_.radius);
            tc.verifyEqual(part.radius, 0.7 * all_.radius, 'RelTol', 1e-12);
            tc.verifyLessThan(part.rays, 0.55 * all_.rays);  tc.verifyGreaterThan(part.rays, 0.43 * all_.rays);
            W = all_.rms_focus_out * 6 * sqrt(5);  a = all_.defocus - W;
            tc.verifyGreaterThan(W, 0.6);  tc.verifyLessThan(a, -0.2);
            tc.verifyEqual(part.defocus, W * 0.7^4 + a * 0.7^2, 'AbsTol', 0.01);
            tc.verifyGreaterThan(all_.defocus * 0.7^2 - part.defocus, 0.15);
            % two beams on one camera, read within one radius: their difference needs no bringing down
            macos.design.place_collimated([F.i_flat F.i_pow], tc.LAM);
            placed = macos.beam_focus(iCam, tc.LAM, 'within', part.radius);
            b = macos.beam_focus_between(part, placed);
            tc.verifyEqual(b.difference, part.defocus - placed.defocus, 'AbsTol', 1e-12);
            tc.verifyEqual(b.radius, part.radius, 'RelTol', 1e-12);
        end

        function test_two_beams_are_compared_at_the_smaller_beams_edge(tc)
            wide   = struct('defocus', 0.216, 'radius', 7.309);
            narrow = struct('defocus', 0.003, 'radius', 5.577);
            b = macos.beam_focus_between(wide, narrow);
            tc.verifyEqual(b.difference, 0.216 * (5.577 / 7.309)^2 - 0.003, 'AbsTol', 1e-12);
            tc.verifyEqual(b.radius, 5.577);
            tc.verifyTrue(b.alike);
            back = macos.beam_focus_between(narrow, wide);
            tc.verifyEqual(back.difference, -b.difference, 'AbsTol', 1e-12);
            % one curvature and two radii: no fringes, though the two figures differ
            same = macos.beam_focus_between(struct('defocus', 2.0, 'radius', 10), struct('defocus', 0.98, 'radius', 7));
            tc.verifyEqual(same.difference, 0, 'AbsTol', 1e-12);
            tight = macos.beam_focus_between(wide, narrow, 'allowed', 0.1);
            tc.verifyFalse(tight.alike);
        end

        function test_a_focus_has_no_wave_to_read(tc)
            [~, ~, ~, iFocus] = tc.relay();
            tc.verifyError(@() macos.beam_focus(iFocus, tc.LAM), 'macos:beam_focus:spot');
            % what counts as a spot is the caller's to say: the collimated beam, 5 mm in radius, called one
            [F, ~] = tc.relay();
            tc.verifyError(@() macos.beam_focus(F.i_pow, tc.LAM, 'min_radius', 50), 'macos:beam_focus:spot');
        end

        function test_the_beam_from_the_source_is_a_true_sphere(tc)
            % before any lens the rays come from one point, 100 mm back: a perfect wave, at f/4.  With its sphere
            % taken out NOTHING is left (a plain x^2 + y^2 fit would leave a third of a wave: the sphere's own
            % fourth-order term), and the sphere's centre is where the source is.
            b = macos.design.Bench('bf_src', 'aperture', deg2rad(14.25), 'ngridpts', 63);
            iB = b.add_baffle(b.zsource + 100, 30);
            b.add_detector(40, 'Cam');
            f = fullfile(tc.tmp, 'bf_src.in');  b.emit(f);  macos.load_rx(f);
            m = macos.beam_focus(iB, tc.LAM);
            R = 100 * tan(deg2rad(14.25) / 2);
            tc.verifyEqual(m.radius, R, 'RelTol', 1e-6);
            tc.verifyLessThan(m.rms_focus_out, 1e-5);
            tc.verifyEqual(1 / m.curvature, -100, 'RelTol', 1e-6);            % behind the plane: the beam opens
            tc.verifyEqual(m.defocus, -R^2 / (2 * 100 * tc.LAM), 'RelTol', 0.01);
            tc.verifyEqual(m.rms, abs(m.defocus) / (2 * sqrt(3)), 'RelTol', 0.02);
            tc.verifyEqual(m.index, 1, 'AbsTol', 1e-9);
            tc.verifyGreaterThan(R^4 / (8 * 100^3 * tc.LAM) / (6 * sqrt(5)), 0.3);   % what a parabola would have left
        end

        function test_a_face_that_leads_into_glass_is_read_in_the_glass(tc)
            % the objective's curved front face: the beam is read INSIDE the glass (n 1.5).  A collimated beam
            % refracted at a sphere of radius 50 closes on a point n R / (n - 1) = 150 mm on, so on the plane the
            % path falls by n r^2 / (2 x 150): the defocus is n times that of the same cone in air.  The rays are
            % carried to the plane through the glass; counted as air, the face's own sag would read as focus.
            [~, ~, S] = tc.relay();
            macos.design.place_collimated([S.i_flat S.i_pow], tc.LAM);
            iO = S.i_pow + 1;                                               % the objective's powered face follows the collimator
            m = macos.beam_focus(iO, tc.LAM);
            tc.verifyEqual(m.index, 1.5, 'AbsTol', 1e-6);
            tc.verifyEqual(m.defocus, 1.5 * m.radius^2 / (2 * 150 * tc.LAM), 'RelTol', 0.02);
            tc.verifyEqual(m.to_focus, 150 / 1.5, 'RelTol', 0.02);
            tc.verifyEqual(m.curvature, 1.5 / 150, 'RelTol', 0.02);
            air = macos.beam_focus(iO, tc.LAM, 'index', 1);
            tc.verifyGreaterThan(abs(air.defocus - m.defocus), 50);         % the face's sag, 0.25 mm at the edge, read as focus
        end

        function test_a_place_that_is_not_found_leaves_the_lens_where_it_was(tc)
            L = tc.one_lens(0);
            elts = [L.i_flat L.i_pow];
            v0 = [macos.get_elt_vpt(elts(1)), macos.get_elt_vpt(elts(2))];
            p0 = [macos.get_elt_rpt(elts(1)), macos.get_elt_rpt(elts(2))];
            tc.verifyError(@() macos.design.place_collimated(elts, tc.LAM, 'tol', 1e-300), 'macos:place_collimated:noPlace');
            tc.verifyEqual([macos.get_elt_vpt(elts(1)), macos.get_elt_vpt(elts(2))], v0);
            tc.verifyEqual([macos.get_elt_rpt(elts(1)), macos.get_elt_rpt(elts(2))], p0);
            m = macos.beam_focus(L.i_pow, tc.LAM);
            tc.verifyEqual(m.defocus, 11.04, 'AbsTol', 0.1);                % and the engine traces it there again
        end

        function test_too_few_rays_are_refused(tc)
            b = macos.design.Bench('bf_pin', 'aperture', deg2rad(14.25), 'ngridpts', 63);
            iB = b.add_baffle(b.zsource + 100, 0.3);                        % a pinhole: a handful of rays pass
            b.add_detector(40, 'Cam');
            f = fullfile(tc.tmp, 'bf_pin.in');  b.emit(f);  macos.load_rx(f);
            tc.verifyError(@() macos.beam_focus(iB, tc.LAM, 'min_radius', 1e-9), 'macos:beam_focus:tooFew');
        end

    end

    methods
        function [L, iCam] = one_lens(tc, moved)
            % a point source and one plano-convex singlet, f 100, 30 across, 6 thick, at f/4; MOVED from its paraxial place
            b = macos.design.Bench('bf_one', 'aperture', deg2rad(14.25), 'ngridpts', 63);
            L = b.add_lens(b.zsource + 100 + 6 * (1 - 1 / 1.5) + moved, 100, 30, 'mode', 'collimate', 'n', 1.5, 'thickness', 6, 'name', 'S');
            iCam = b.add_detector(40, 'Cam');
            f = fullfile(tc.tmp, 'bf_one.in');
            b.emit(f);
            macos.load_rx(f);
        end

        function [F, iCam, S, iFocus] = relay(tc)
            % collimator S (f 100), objective O (f 100, its curved face first, a sphere), relay F (f 60) behind O's
            % focus at its paraxial place, camera 40 on; the cone is f/10
            b = macos.design.Bench('bf_relay', 'aperture', deg2rad(5.72), 'ngridpts', 63);
            S = b.add_lens(b.zsource + 100 + 6 * (1 - 1 / 1.5), 100, 30, 'mode', 'collimate', 'n', 1.5, 'thickness', 6, 'name', 'S');
            O = b.add_lens(40, 100, 30, 'mode', 'focus', 'n', 1.5, 'Kc', 0, 'thickness', 6, 'name', 'O');     %#ok<NASGU>
            iFocus = b.add_reference(100 - 6 / 1.5, 'Focus');
            F = b.add_lens(60 + 6 * (1 - 1 / 1.5), 60, 30, 'mode', 'collimate', 'n', 1.5, 'thickness', 6, 'name', 'F');
            iCam = b.add_detector(40, 'Cam');
            f = fullfile(tc.tmp, 'bf_relay.in');
            b.emit(f);
            macos.load_rx(f);
        end
    end
end
