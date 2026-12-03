classdef tApertureFrame < matlab.unittest.TestCase
%TAPERTUREFRAME  Clear apertures must be sized in the ELEMENT's own frame.
%
%   MACOS reads ApVec(2:3) as an offset from VptElt along the element
%   aperture triad (elemsub.F ChkRayTrans: rho = intersection - VptElt,
%   px = xObs.rho, py = yObs.rho), with the triad built in
%   tracesub.F/propsub.F as zObs = psiElt, yObs = unit(zObs x xObs),
%   xObs = yObs x zObs, seeded -- when the deck declares no xObs, which is
%   the case for every deck the design layer emits -- by the ChkDf2 default
%   xObs = (psi_z, psi_x, psi_y).
%
%   Telescope.aperture_full_field used to measure the footprint box in
%   GLOBAL x,y and hand it back as a LOCAL ApVec offset: correct only for
%   an element at the global origin with psi = (0,0,-1), and catastrophic
%   on a TILTED FOLD, where the emitted stop lands metres off the beam.
%   The failure is invisible in-session (the object still holds the right
%   geometry) and total on RELOAD -- so the gate here is a round trip.
%
%   Fixture: a small tilted-fold three-mirror telescope, built here rather
%   than loaded, so the test is independent of any committed artifact.
%
%   NON-VACUITY: test_global_frame_numbers_would_break_the_reload emits the
%   PRE-FIX quantity (the global-XY beam centre) and shows the reload loses
%   the beam -- if that ever stops failing, this gate has stopped testing.
%
%   READERS of the stored centre (2026-11-29).  The frame fix of 2026-10-29
%   changed what spec.elt.ap MEANS, and two readers went on taking the pair
%   as global x,y: the layout viewer drew every mirror off the global axis
%   at the axis, metres from its rays, and packaging_report counted such a
%   mirror as its radius alone.  Both now go through
%   Telescope.aperture_center; the two tests at the end hold them.  With
%   them, one test of the clearance check after add_pupil: a detector is
%   not charged with its own pupil-retrace legs, and design_report prints
%   its own verdict only.

    properties (Constant)
        ModelSize = 128
    end
    properties
        t
        nbase
    end

    methods (TestClassSetup)
        function build_fixture(tc)
            here = fileparts(mfilename('fullpath'));
            addpath(fullfile(fileparts(here), 'design', 'src'));
            macos.init(tc.ModelSize);
            tc.t = macos.design.Telescope('family','TMA', ...
                'aperture_diameter_m',1.0, 'model_size',tc.ModelSize, ...
                'wavelength_m',500e-9, 'grid_npts',21);
            tc.t.set_base_sphere(true);
            % a genuinely TILTED fold: every mirror off the global axis, so
            % local and global aperture frames differ at every element
            tc.t.add_mirror('M1','radius_m',6.4,'spacing_after_m',2.9, ...
                            'tilt_deg',-5.6);
            tc.t.add_mirror('M2','radius_m',0.633,'spacing_after_m',2.33, ...
                            'tilt_deg',5.9,'convex',true);
            tc.t.add_mirror('M3','radius_m',0.583,'spacing_after','derive', ...
                            'tilt_deg',8.0);
            tc.t.add_focal_plane('FP');
            tc.t.build();
            s = macos.trace(numel(tc.t.spec.elt));
            r = macos.get_ray_info(s.nRays);
            tc.nbase = nnz(logical(r.ok_pass) & logical(r.ok_trace));
            tc.assumeGreaterThan(tc.nbase, 0.9*s.nRays, ...
                'fixture does not trace cleanly with apertures off');
        end
    end

    methods (Test)

        function test_centres_are_element_local_not_global(tc)
            % The tell: a tilted mirror sits METRES off the global axis, so
            % its GLOBAL beam centre is metres from zero while its LOCAL
            % in-plane offset is a small residual.  Report the local one.
            rep = tc.t.aperture_full_field('quiet', true);
            for k = 1:numel(rep)
                e = tc.t.spec.elt(k);
                if norm(e.Vpt) < 1e-9, continue; end     % M1 is at the origin
                tc.verifyLessThan(norm(rep(k).center), 0.25*norm(e.Vpt), ...
                    sprintf(['%s aperture centre (%.4f m) is the scale of ' ...
                             'its GLOBAL station (%.4f m) -- the global-XY ' ...
                             'frame defect'], e.name, norm(rep(k).center), ...
                             norm(e.Vpt)));
            end
        end

        function test_frame_matches_the_engine_construction(tc)
            % obs_frame_ must reproduce tracesub.F exactly: orthonormal,
            % right-handed, z along psi, seeded by the ChkDf2 default.
            for k = 1:numel(tc.t.spec.elt)
                psi = tc.t.spec.elt(k).psi(:);
                [xo, yo, zo] = frame_of(tc.t, psi);
                tc.verifyEqual(norm(xo), 1, 'AbsTol', 1e-12);
                tc.verifyEqual(norm(yo), 1, 'AbsTol', 1e-12);
                tc.verifyEqual(xo.'*yo, 0, 'AbsTol', 1e-12);
                tc.verifyEqual(zo, psi/norm(psi), 'AbsTol', 1e-12);
                tc.verifyEqual(cross(xo, yo), zo, 'AbsTol', 1e-12);
                % the seed IS the engine default, so the frame is pinned
                seed = [zo(3); zo(1); zo(2)];
                yref = cross(zo, seed);  yref = yref/norm(yref);
                tc.verifyEqual(yo, yref, 'AbsTol', 1e-12);
            end
        end

        function test_applied_apertures_survive_a_standalone_reload(tc)
            % The gate that matters: emit the stops, save, reload in a
            % fresh engine, count rays.
            tc.t.apply_full_field_apertures('margin', 0.10, 'quiet', true, ...
                                            'skip', {'FP'});
            n_in = pass_count(numel(tc.t.spec.elt));
            tc.verifyGreaterThan(n_in, 0.98*tc.nbase, ...
                'apertures clip the beam in session');
            f = [tempname '.in'];
            c = onCleanup(@() delete_if(f));
            tc.t.save(f);
            macos.init(tc.ModelSize);
            n = macos.load_rx(f);
            s = macos.trace(n);
            r = macos.get_ray_info(s.nRays);
            n_re = nnz(logical(r.ok_pass) & logical(r.ok_trace));
            tc.verifyGreaterThan(n_re, 0.98*tc.nbase, ...
                sprintf(['the SAVED deck lost the beam: %d/%d rays pass on ' ...
                         'reload against %d with apertures off'], ...
                        n_re, s.nRays, tc.nbase));
            tc.t.build('', 'init', false);
        end

        function test_realized_apertures_survive_a_standalone_reload(tc)
            % realize_apertures (the field-scan sizer every template calls)
            % carried the same global-XY defect until 2026-10-29: sz_tma's
            % saved deck lost every ray at M2 on reload (PLAN_CONSOLIDATION
            % 1.2 (ffff)).  Same round trip as above, through that path, FP
            % included (its Rectangular stop is emitted in the same frame).
            % The bar is 0.9, not 0.98: realize_apertures keeps its two-fan
            % box sizing (the rodgers1 baselines are scored through it), and
            % on this fixture's fast M3 the footprint is D-shaped, so the fans
            % miss its corners and the stop clips 16 edge rays -- measured
            % 2026-10-29: 261/277 in session AND on reload with the frame fix,
            % 0/277 on reload without it.  aperture_full_field sizes to the
            % farthest ray of the full grid and clips none (test above).
            tc.t.realize_apertures('margin', 0.10, 'quiet', true);
            nE = numel(tc.t.spec.elt);
            n_in = pass_count(nE);
            tc.verifyGreaterThan(n_in, 0.9*tc.nbase, ...
                'realized apertures clip the beam in session');
            f = [tempname '.in'];
            c = onCleanup(@() delete_if(f));
            tc.t.save(f);
            macos.init(tc.ModelSize);
            n = macos.load_rx(f);
            s = macos.trace(n);
            r = macos.get_ray_info(s.nRays);
            n_re = nnz(logical(r.ok_pass) & logical(r.ok_trace));
            tc.verifyEqual(n_re, n_in, ...
                'the saved deck must trace as the session does (the frame round trip)');
            tc.verifyGreaterThan(n_re, 0.9*tc.nbase, ...
                sprintf(['the SAVED deck lost the beam through realize_apertures: ' ...
                         '%d/%d rays pass on reload against %d with apertures off'], ...
                        n_re, s.nRays, tc.nbase));
            tc.t.clear_realized_apertures();
        end

        function test_realized_apertures_pass_the_scan_edge_field(tc)
            % realize_apertures read the DRAW fan's projected (U,V) as global
            % (Z,Y) until 2026-11-18.  DRAW projects each crossing on the
            % SOURCE axes, which the field angle rotates about the global
            % origin, so every footprint came out displaced by
            % -z_elt*tan(field): nothing on axis or for an element at z = 0,
            % but on this on-axis RC (focal plane 0.3 m behind M1, focal
            % length 10 m) the focal-plane square was sized 3% short, and the
            % scan-edge field -- 4 arcmin, the field rc_onaxis balances at --
            % lost every ray on it.  The sizer now reads draw_rays3d (global
            % x,y,z).  The gate: after a field-scan realize_apertures, every
            % scan field still passes the rays it passed with apertures off.
            % NON-VACUITY, measured 2026-11-18 with this test on the unfixed
            % sizer: the 4-arcmin field passes 0 of 1185 rays (the other six
            % pass all of theirs).
            t2 = macos.design.Telescope('family','RC', ...
                'aperture_diameter_m',1.0, 'primary_fnum',2.0, ...
                'system_fnum',10.0, 'BFD_m',0.30, 'wavelength_m',633e-9, ...
                'model_size',tc.ModelSize);
            tc.addTeardown(@() tc.t.build());      % hand the session back to the class fixture
            fov = linspace(0, 4.0, 7).';           % arcmin, +y
            F = [zeros(numel(fov),1), deg2rad(fov/60)];
            t2.set_field_points(F);
            t2.build();
            nE = numel(t2.spec.elt);
            n_off = zeros(1, size(F,1));
            for j = 1:size(F,1)
                t2.trace_at_field(F(j,:));
                n_off(j) = pass_count(nE);
            end
            tc.assumeGreaterThan(min(n_off), 0, ...
                'fixture loses a scan field with apertures off');
            t2.realize_apertures('fields', F, 'margin', 0.05, 'quiet', true);
            for j = 1:size(F,1)
                t2.trace_at_field(F(j,:));
                n = pass_count(nE);
                tc.verifyGreaterThanOrEqual(n, 0.98*n_off(j), sprintf( ...
                    ['field %.2f arcmin: %d rays pass the realized apertures ' ...
                     'against %d with apertures off'], fov(j), n, n_off(j)));
            end
        end

        function test_global_frame_numbers_would_break_the_reload(tc)
            % NON-VACUITY.  Take the deck the FIXED sizer emits and patch
            % each ApVec centre to the PRE-FIX quantity -- the GLOBAL x,y
            % beam centre, which is what the old code returned -- then
            % reload.  A text patch, deliberately: it reproduces exactly
            % what the old emitter wrote, without resurrecting it.
            nE = numel(tc.t.spec.elt);
            tc.t.apply_full_field_apertures('margin', 0.10, 'quiet', true, ...
                                            'skip', {'FP'});
            f = [tempname '.in'];
            c = onCleanup(@() delete_if(f));
            tc.t.save(f);
            macos.trace(nE);
            b = macos.draw_rays('XY', 0, nE);
            gc = nan(nE, 2);
            for k = 1:nE
                m = (b.elt == k);
                if ~any(m(:)), continue; end
                gc(k,:) = [(min(b.U(m))+max(b.U(m)))/2, ...
                           (min(b.V(m))+max(b.V(m)))/2];
            end
            tc.assumeGreaterThan(max(abs(gc(:,2))), 0.5, ...
                'fixture has no element far enough off axis to discriminate');
            patch_apvec_centres(f, gc);
            macos.init(tc.ModelSize);
            n = macos.load_rx(f);
            s = macos.trace(n);
            r = macos.get_ray_info(s.nRays);
            n_re = nnz(logical(r.ok_pass) & logical(r.ok_trace));
            tc.verifyLessThan(n_re, 0.5*tc.nbase, ...
                ['the global-XY aperture centres did NOT break the reload -- ' ...
                 'this gate is vacuous on this fixture']);
            tc.t.clear_realized_apertures();
        end

        function test_the_layout_draws_a_realized_aperture_on_its_rays(tc)
            % The viewer draws each optic about its beam footprint when no
            % aperture is realized, and about the realized aperture when
            % one is.  The two are the same place (the aperture was sized
            % on that beam), so a surface must not move when the apertures
            % are set.  Reading the stored centre as global x,y moved M2,
            % M3 and the detector to the global axis: measured 2026-11-29
            % on this fixture with the centre read the old way, M2 0.662 m,
            % M3 0.744 m and the detector 0.490 m from where their rays
            % meet them (allowed here: a fifth of the aperture radius plus
            % 1 mm; the radii are 0.052, 0.037 and 0.007 m).
            cl = onCleanup(@() close('all','force'));  %#ok<NASGU>
            tc.t.clear_realized_apertures();
            c0 = drawn_centres(tc.t.view_layout('YZ', 'nrays',9, 'visible',false));
            tc.t.realize_apertures('margin', 0.10, 'quiet', true);
            c1 = drawn_centres(tc.t.view_layout('YZ', 'nrays',9, 'visible',false));
            nE = numel(tc.t.spec.elt);
            hw = zeros(nE,1);
            for k = 1:nE, [~, hw(k)] = tc.t.aperture_center(k); end
            tc.t.clear_realized_apertures();
            tc.assertEqual(size(c0,1), nE, 'one drawn surface per element, footprint view');
            tc.assertEqual(size(c1,1), nE, 'one drawn surface per element, aperture view');
            d = vecnorm(c1 - c0, 2, 2);
            far = vecnorm(c0, 2, 2);        % (z,y) of each surface in the drawing
            tc.assumeGreaterThan(nnz(abs(c0(:,2)) > 0.25), 1, ...
                'fixture has no surface far enough off the axis to tell');
            for k = 1:nE
                tc.verifyLessThan(d(k), 0.2*hw(k) + 1e-3, sprintf( ...
                    ['%s is drawn %.4f m from its rays once its aperture ' ...
                     '(radius %.4f m) is set; it sits %.3f m from the origin'], ...
                    tc.t.spec.elt(k).name, d(k), hw(k), far(k)));
            end
        end

        function test_the_envelope_counts_each_body_where_it_sits(tc)
            % packaging_report: a body sized on its beam with a margin
            % reaches at least as far from the axis as that beam does.
            % With the centre read as global x,y the body sat on the axis
            % and reached its own radius only: measured 2026-11-29 on this
            % fixture with the centre read the old way, M2 0.056 m against
            % a beam at 0.611 m, M3 0.059 against 0.633, the detector 0.015
            % against 0.523 (so the envelope fell back to the on-axis beam).
            tc.t.clear_realized_apertures();
            tc.t.realize_apertures('margin', 0.10, 'quiet', true);
            pk = packaging_report(tc.t, 'quiet', true);
            hasap = false(1, numel(pk.elts));
            for k = 1:numel(pk.elts)
                hasap(k) = ~isempty(tc.t.aperture_center(k));
            end
            tc.t.clear_realized_apertures();
            tc.assertGreaterThan(nnz(hasap), 2, 'the fixture realized no apertures');
            for k = find(hasap)
                tc.verifyGreaterThan(pk.elts(k).r_body, pk.elts(k).r_beam - 1e-3, sprintf( ...
                    '%s: body reaches %.4f m from the axis, its own beam %.4f m', ...
                    pk.elts(k).name, pk.elts(k).r_body, pk.elts(k).r_beam));
            end
            tc.verifyGreaterThanOrEqual(pk.shroud_radius_m, max([pk.elts(hasap).r_body]));
        end

        function test_a_detector_is_not_charged_with_its_own_pupil_legs(tc)
            % add_pupil puts two Return surfaces before the detector; the
            % legs to and from them start on the detector's own image.
            % check_clipping counted them as foreign beams cutting the
            % detector ("CLIP", clearance -6e-7 m) on a design with nothing
            % in any beam, and design_report printed that table above its
            % own "every body CLEAR".  The verdict on every body must be
            % the same before and after the pupil is added.
            t2 = fixture_layout(tc.ModelSize);
            tc.addTeardown(@() tc.t.build());      % hand the session back to the class fixture
            t2.build();
            r0 = t2.check_clipping('noload', true, 'quiet', true);
            t2.add_pupil(numel(t2.spec.elt));
            r1 = t2.check_clipping('noload', true, 'quiet', true);
            k0 = find(strcmp({r0.kind}, 'FocalPlane'));
            k1 = find(strcmp({r1.kind}, 'FocalPlane'));
            tc.assertEqual(numel(r1), numel(r0) + 2, 'add_pupil adds the two return surfaces');
            tc.verifyEqual(r1(k1).obstructs, r0(k0).obstructs, ...
                'the detector''s count changed when the pupil pair was added');
            body = ismember({r1.kind}, {'Reflector','FocalPlane'});
            tc.verifyEqual([r1(body).obstructs], [r0.obstructs], ...
                'a body''s count changed when the pupil pair was added');
            txt = evalc('rep = design_report(t2, ''strehl'', false);');
            tc.verifyEmpty(strfind(txt, 'check_clipping  ('), ...
                'design_report prints the clearance check''s table above its own verdict');
            tc.verifyEmpty(strfind(txt, 'CLIP'), 'design_report prints a CLIP flag');
            tc.verifyEqual(rep.clear_ok, all([r1.obstructs] == 0));

            % The same for a mirror, when the exit pupil lies farther from
            % the image than the last mirror does: the leg from the image
            % return to the pupil sphere then runs back through that
            % mirror, and it was charged with its own beam retraced (the
            % 6 m round-3 layout, on its base spheres here).
            t6 = macos.design.Telescope('family','TMA', ...
                'aperture_diameter_m',6.0, 'model_size',tc.ModelSize, ...
                'wavelength_m',500e-9, 'grid_npts',21);
            t6.set_base_sphere(true);
            t6.add_mirror('M1','radius_m',38.4,'spacing_after_m',17.5,'tilt_deg',-5.6);
            t6.add_mirror('M2','radius_m',3.8,'spacing_after_m',14.5, ...
                          'tilt_deg',5.7,'convex',true);
            t6.add_mirror('M3','radius_m',4.0,'spacing_after','derive','tilt_deg',5.75);
            t6.add_focal_plane('FP');
            t6.build();
            q0 = t6.check_clipping('noload', true, 'quiet', true);
            t6.add_pupil(numel(t6.spec.elt));
            q1 = t6.check_clipping('noload', true, 'quiet', true);
            e6 = t6.spec.elt;
            tc.assumeGreaterThan(norm(e6(5).Vpt - e6(6).Vpt), norm(e6(3).Vpt - e6(6).Vpt), ...
                'fixture: the exit pupil is not farther from the image than M3 is');
            b6 = ismember({q1.kind}, {'Reflector','FocalPlane'});
            tc.verifyEqual([q1(b6).obstructs], [q0.obstructs], ...
                'a mirror''s count changed when the pupil pair was added (its own beam, retraced)');
        end
    end
end

% ---- helpers (outside the class: they poke private/protected surface) ----
function [xo, yo, zo] = frame_of(t, psi)
%FRAME_OF  The element aperture triad, recomputed here from the ENGINE's
%   construction rather than read back from Telescope -- so the test is an
%   independent statement of the convention, not a mirror of the code.
    zo = psi(:)/norm(psi);
    seed = [zo(3); zo(1); zo(2)];          % iosub.inc ChkDf2 default
    yo = cross(zo, seed);  yo = yo/norm(yo);
    xo = cross(yo, zo);
end

function patch_apvec_centres(f, gc)
%PATCH_APVEC_CENTRES  Rewrite each element's ApVec (x,y) to gc(k,:),
%   keeping its radius -- the pre-fix emission, reproduced textually.
    txt = fileread(f);
    parts = regexp(txt, '(?m)^\s*iElt=', 'split');
    heads = regexp(txt, '(?m)^\s*iElt=', 'match');
    for k = 2:numel(parts)
        if k-1 > size(gc,1) || ~all(isfinite(gc(k-1,:))), continue; end
        parts{k} = regexprep(parts{k}, ...
            '(ApVec=\s*)(\S+)(\s+)(\S+)(\s+)(\S+)', ...
            sprintf('$1$2$3%.16E$5%.16E', gc(k-1,1), gc(k-1,2)), 'once');
    end
    out = parts{1};
    for k = 2:numel(parts), out = [out heads{k-1} parts{k}]; end %#ok<AGROW>
    fid = fopen(f, 'w');  fprintf(fid, '%s', out);  fclose(fid);
end

function c = drawn_centres(fig)
%DRAWN_CENTRES  [u v] centre of each surface the layout viewer drew, in
%   element order (the surfaces are the thick lines, drawn in that order).
    h = flipud(findall(fig, 'Type','line', 'LineWidth',2.4));   % findall: the viewer hides its handles
    c = zeros(numel(h), 2);
    for i = 1:numel(h)
        x = get(h(i),'XData');  y = get(h(i),'YData');
        c(i,:) = [0.5*(min(x)+max(x)), 0.5*(min(y)+max(y))];
    end
    close(fig);
end

function t = fixture_layout(model)
%FIXTURE_LAYOUT  The class fixture's tilted fold, as a separate object (for
%   a test that adds a pupil, which the shared fixture must not carry).
    t = macos.design.Telescope('family','TMA', ...
        'aperture_diameter_m',1.0, 'model_size',model, ...
        'wavelength_m',500e-9, 'grid_npts',21);
    t.set_base_sphere(true);
    t.add_mirror('M1','radius_m',6.4,'spacing_after_m',2.9,'tilt_deg',-5.6);
    t.add_mirror('M2','radius_m',0.633,'spacing_after_m',2.33, ...
                 'tilt_deg',5.9,'convex',true);
    t.add_mirror('M3','radius_m',0.583,'spacing_after','derive','tilt_deg',8.0);
    t.add_focal_plane('FP');
end

function n = pass_count(nE)
    s = macos.trace(nE);
    r = macos.get_ray_info(s.nRays);
    n = nnz(logical(r.ok_pass) & logical(r.ok_trace));
end

function delete_if(p), if exist(p,'file'), delete(p); end, end
