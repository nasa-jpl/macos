function rep = packaging_report(t, opts)
%PACKAGING_REPORT  Launch-shroud envelope of a design -- the packaging
%   metric (Dave, 2026-07-04): a space telescope must fit a CYLINDRICAL
%   launch shroud, so what matters is the radial extent of every body
%   and beam about the INCOMING-BEAM axis (keep M2 close to the
%   incoming beam as the PM-SM separation grows), plus the train
%   length.  Compactness trades directly against the coronagraph AOI
%   preference (see aoi_report) -- report both.
%
%   rep = packaging_report(t) measures, about the incoming chief-ray
%   axis (x=0, y=aperture decenter, direction +z):
%     .shroud_radius_m   max radial extent over all beams + bodies
%     .shroud_over_D     2*shroud_radius / D  (shroud diameter in D)
%     .length_m          axial extent (z span) of bodies + beams
%     .elts              per-element [name, r_body, r_beam] table
%
%   Beams come from the two DRAW meridian fans (data-only); bodies from
%   the realized clear apertures (spec.elt.ap, set by realize_apertures)
%   when present, else the element beam footprint.  Run
%   realize_apertures first for honest body sizes.
%
%   Name-value: 'quiet' (default false).
%
%   See also aoi_report, wfe_field_diag.
    arguments
        t
        opts.quiet (1,1) logical = false
    end
    nE = numel(t.spec.elt);
    dy = 0;
    if isfield(t.spec,'aperture_decenter'), dy = t.spec.aperture_decenter; end

    byz = macos.draw_rays('YZ', 0, nE);   % V=Y, U=Z (x ~ 0 for the section)
    bxz = macos.draw_rays('XZ', 0, nE);   % V=X, U=Z (y ~ per-elt center)

    % per-element beam center (for the x-fan's off-plane y)
    cy = zeros(1,nE);
    for k = 1:nE
        my = (byz.elt == k);
        if any(my(:)), cy(k) = mean(byz.V(my)); end
    end

    % beams: radial extent about the axis (x=0, y=dy)
    r_beam = zeros(1,nE);  zlo = inf;  zhi = -inf;
    for k = 1:nE
        my = (byz.elt == k);  mx = (bxz.elt == k);
        r = 0;
        if any(my(:))
            r = max(r, max(abs(byz.V(my) - dy)));            % x ~ 0
            zlo = min(zlo, min(byz.U(my)));  zhi = max(zhi, max(byz.U(my)));
        end
        if any(mx(:))
            r = max(r, max(hypot(bxz.V(mx), cy(k) - dy)));
            zlo = min(zlo, min(bxz.U(mx)));  zhi = max(zhi, max(bxz.U(mx)));
        end
        r_beam(k) = r;
    end

    % bodies: the realized clear aperture -- a disc of radius hw, or the
    % detector's square of half-width hw -- about its centre in SPACE.
    % Its radial extent is the farthest rim point (the square's corners)
    % from the axis, taken on the rim itself so a tilted fold counts for
    % what it spans.  Centre and axes come from Telescope.aperture_center:
    % spec.elt.ap holds the centre as an offset in the element's own
    % aperture frame, and reading that pair as global x,y (what this did
    % until 2026-11-29) put every body on the axis, so a mirror metres
    % off it counted as its radius alone and the envelope fell back to
    % the on-axis beam.  Where no aperture is realized: the beam footprint.
    r_body = zeros(1,nE);
    a = linspace(0, 2*pi, 73);
    for k = 1:nE
        [c, hw, xo, yo] = t.aperture_center(k);
        if isempty(c)
            r_body(k) = r_beam(k);
            continue
        end
        if strcmp(t.spec.elt(k).kind, 'FocalPlane')
            rim = c + hw*(xo*[1 1 -1 -1] + yo*[1 -1 1 -1]);
        else
            rim = c + hw*(xo*cos(a) + yo*sin(a));
        end
        r_body(k) = max(hypot(rim(1,:), rim(2,:) - dy));
    end

    D  = t.spec.in.D;
    rs = max([r_beam, r_body]);
    rep = struct('shroud_radius_m',rs, 'shroud_over_D',2*rs/D, ...
                 'length_m',zhi - zlo, ...
                 'elts',struct('name',{t.spec.elt.name}, ...
                               'r_body',num2cell(r_body), ...
                               'r_beam',num2cell(r_beam)));
    if ~opts.quiet
        fprintf('\npackaging_report  (axis at y=%.3f m; D=%.3f m)\n', dy, D);
        fprintf('  %-8s %12s %12s\n','element','r_body(m)','r_beam(m)');
        for k = 1:nE
            fprintf('  %-8s %12.3f %12.3f\n', t.spec.elt(k).name, ...
                    r_body(k), r_beam(k));
        end
        fprintf(['  shroud radius %.3f m (diameter %.2f x D), train length' ...
                 ' %.2f m\n'], rs, rep.shroud_over_D, rep.length_m);
    end
end
