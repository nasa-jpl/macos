function [t, info] = confocal_start(lay, opts)
%CONFOCAL_START  A tilted-sphere N-mirror layout with each mirror figured ALONE
%   to make its own image of the axial point sharp: the start a sphere+Zernike
%   (freeform) design is polished from.
%
%   [t, info] = confocal_start(lay) builds the all-sphere tilted-fold layout
%   LAY and figures its mirrors one at a time, in the light's order: M1 for
%   its own focus, M2 (with M1 figured) for the image it forms, and so on to
%   the last mirror and the focal plane.  Each solve is ONE mirror at ONE
%   field (Telescope.optimize_freeform, the mirror's Zernike departure), so
%   it is well posed and takes seconds; the chain of sharp intermediate
%   images it leaves is the confocal chain of off-axis conics, written as
%   sphere + Zernike.  T is the N-mirror macos.design.Telescope, built, with
%   the departures set.
%
%   LAY (struct):
%     .D            aperture diameter (m)
%     .wavelength   (m)
%     .R            |radius| of each mirror (m), 1xN, N >= 3
%     .spacing      mirror k -> k+1 along the folded chief ray (m), 1x(N-1)
%     .tilt_deg     fold tilt of each mirror about x (deg), 1xN
%     .convex       1xN logical (default all concave)
%
%   Options (name/value):
%     'modes'        Zernike modes of every departure (default: the
%                    plane-symmetric BornWolf set through radial order 6)
%     'type'         'BornWolf'
%     'field_arcmin' half-field the surfaces' zones are sized for (1)
%     'zone_margin'  normalization radius / measured zone (1.05)
%     'model_size'   256      'grid_npts'  41      'max_iters'  200
%     'quiet'        false
%
%   INFO: .before, .after  rms wavefront error of each single-mirror solve
%                          (m, tilt removed)
%         .zone            Nx2: the beam's radius at the axial field and the
%                          radius of the zone the fields use (m)
%         .lmon            the normalization radius given each mirror (m)
%         .linear_astig_m  [x-field, y-field] astigmatism LINEAR in field at
%                          'field_arcmin' (m, Zernike coefficient; see below)
%         .stop, .n_iter   per solve
%
%   WHY (measured 2026-11-28 on templates/10_telescopes/freeform_unobscured,
%   8 m, 500 nm).  Solving all the mirrors at once from the all-sphere layout
%   starts 4,500 waves from anything and ended at 0.16 waves on axis with a
%   coefficient of 272 m on a mirror 0.15 m across.  Mirror by mirror the
%   same layout reaches 0.0001 waves on axis in six seconds with
%   millimetre coefficients.  What is LEFT in the field is then one thing:
%   astigmatism linear in field, the signature of the fold angles (the
%   confocal chain's linear-astigmatism condition).  INFO.linear_astig_m
%   reads it; CONFOCAL_FOLD finds the fold that removes it.  A freeform
%   polish can only trade it for a tilted image (33 deg and climbing, with
%   1 wave left), so it is removed in the LAYOUT, before any polish.
%
%   NORMALIZATION RADIUS.  Each mirror's Zernike radius is the zone its
%   beams use over the field (FIELD_ZONE_LMON, by rays, on the stage where
%   the mirrors before it are already figured: an unfigured mirror upstream
%   spreads the rays over ten times the true beam), times 'zone_margin'.  A
%   radius far larger than the beam is what made the 272 m coefficient.
%
%   THE STAND-IN FLATS.  The builder lays out three or more mirrors.  While
%   mirror k is figured, the mirrors after it are FLAT folds set inside the
%   converging beam, so the focal plane sits at mirror k's own image.  A
%   mirror's frame depends only on what is before it, so its departure goes
%   over to the full layout unchanged.  Every mirror must leave a REAL
%   image (a converging beam); a layout with a diverging or collimated leg
%   is refused.
%
%   See also CONFOCAL_FOLD, FIELD_ZONE_LMON, WFE_FIELD_DIAG, macos.design.Telescope/optimize_freeform.
    arguments
        lay (1,1) struct
        opts.modes (1,:) double {mustBeInteger,mustBePositive} = [3 4 5 9 10 11 12 13 19 20 21 22 23 24 25]
        opts.type (1,:) char = 'BornWolf'
        opts.field_arcmin (1,1) double {mustBePositive} = 1
        opts.zone_margin (1,1) double {mustBeGreaterThanOrEqual(opts.zone_margin,1)} = 1.05
        opts.model_size (1,1) double = 256
        opts.grid_npts (1,1) double = 41
        opts.max_iters (1,1) double = 200
        opts.quiet (1,1) logical = false
    end
    N = numel(lay.R);
    if N < 3 || numel(lay.spacing) ~= N-1 || numel(lay.tilt_deg) ~= N
        error('macos:design:confocal_start:layout', ...
            'layout: R and tilt_deg for N >= 3 mirrors and N-1 spacings (got %d, %d, %d).', ...
            N, numel(lay.tilt_deg), numel(lay.spacing));
    end
    if ~isfield(lay,'convex') || isempty(lay.convex), lay.convex = false(1,N); end
    lay.convex = logical(lay.convex);
    sImg = image_distances_(lay);                 % each mirror's image, m after it
    bad = find(~(sImg > 0), 1);
    if ~isempty(bad)
        error('macos:design:confocal_start:noRealImage', ...
            ['mirror %d leaves no real image (paraxial image %.4g m after it): it cannot be ' ...
             'figured alone for a sharp image.'], bad, sImg(bad));
    end
    h = deg2rad(opts.field_arcmin/60);
    edge = h*[1 0; -1 0; 0 1; 0 -1; 1 1; 1 -1; -1 1; -1 -1];
    lam = lay.wavelength;
    FF = cell(1,N);
    info = struct('before',zeros(1,N),'after',zeros(1,N),'zone',zeros(N,2), ...
                  'lmon',zeros(1,N),'n_iter',zeros(1,N),'stop',{cell(1,N)}, ...
                  'linear_astig_m',[NaN NaN]);
    % A single-mirror solve from a sphere starts with a beam hundreds of waves out:
    % the cone its rays make is not a focal ratio, and the solve's report that the
    % focal ratio "moved" compares that with the true one.  Silenced for these
    % solves only; the polish that follows is not run here.
    ws = warning('off', 'macos:design:Telescope:focalRatioMoved');
    restore = onCleanup(@() warning(ws));
    for k = 1:N
        t = build_(lay, k, FF, sImg, opts);
        info.zone(k,:) = [field_zone_lmon(t, k, zeros(0,2), 'margin',1), ...
                          field_zone_lmon(t, k, edge, 'margin',1)];
        info.lmon(k)   = opts.zone_margin * info.zone(k,2);
        r = t.optimize_freeform(k, 'modes',opts.modes, 'type',opts.type, ...
                'fields_arcmin',[], 'max_iters',opts.max_iters, 'lmon',info.lmon(k));
        FF{k} = t.spec.elt(k).freeform;
        info.before(k) = r.wfe_before;  info.after(k) = r.wfe_after;
        info.n_iter(k) = r.n_iter;      info.stop{k}  = r.stop;
        if ~opts.quiet
            fprintf(['    M%d alone: %9.1f -> %.5f waves (%s, %d iterations); beam radius %.4f m, ' ...
                     'zone %.4f m, largest coefficient %.3g mm\n'], k, r.wfe_before/lam, ...
                    r.wfe_after/lam, r.stop, r.n_iter, info.zone(k,:), 1e3*max(abs(FF{k}.coef)));
        end
    end
    % astigmatism LINEAR in field: the part of the astigmatism coefficient that
    % is odd in the field.  A field along x shows it in the 45-degree term, a
    % field along y in the 0-degree term (the two agree for a plane-symmetric
    % layout); the EVEN part (quadratic astigmatism, field curvature) is not it.
    d = wfe_field_diag(t, h*[1 0; -1 0; 0 1; 0 -1], 'quiet', true);
    info.linear_astig_m = [(d.z56(1,2) - d.z56(2,2))/2, (d.z56(3,1) - d.z56(4,1))/2];
    if ~opts.quiet
        fprintf(['    astigmatism linear in field at %g arcmin: %+.3f waves (x field), %+.3f waves ' ...
                 '(y field)\n'], opts.field_arcmin, info.linear_astig_m/lam);
    end
end

% ------------------------------------------------------------------------
function s = image_distances_(lay)
%IMAGE_DISTANCES_  Paraxial image distance after each mirror (m; > 0 = a real
%   image ahead of the light), the object at infinity, the chain unfolded.
    N = numel(lay.R);  s = zeros(1,N);
    obj = Inf;                                    % object distance before mirror k
    for k = 1:N
        f = lay.R(k)/2;  if lay.convex(k), f = -f; end
        s(k) = 1/(1/f - 1/obj);
        if k < N, obj = lay.spacing(k) - s(k); end
    end
end

function t = build_(lay, k, FF, sImg, opts)
%BUILD_  The layout with mirrors 1..k as given (their departures FF set) and
%   the mirrors after k replaced by flat folds inside mirror k's converging
%   beam, so that the derived focal plane is mirror k's own image.
    N = numel(lay.R);
    R = lay.R;  sp = lay.spacing;  cvx = lay.convex;
    if k < N
        R(k+1:N) = 1e9;  cvx(k+1:N) = false;
        sp(k:N-1) = sImg(k) / (N - k + 1);        % equal steps toward the image
    end
    t = macos.design.Telescope('family','TMA', 'aperture_diameter_m',lay.D, ...
            'model_size',opts.model_size, 'wavelength_m',lay.wavelength, 'grid_npts',opts.grid_npts);
    t.set_base_sphere(true);
    for j = 1:N
        a = {'radius_m',R(j), 'tilt_deg',lay.tilt_deg(j)};
        if cvx(j), a = [a, {'convex',true}]; end                       %#ok<AGROW>
        if j < N,  a = [a, {'spacing_after_m',sp(j)}];                 %#ok<AGROW>
        else,      a = [a, {'spacing_after','derive'}];                %#ok<AGROW>
        end
        t.add_mirror(sprintf('M%d',j), a{:});
    end
    t.add_focal_plane('FP');
    if k < N
        % the builder's conic seed inverts a matrix that a flat (R = 1e9 m) makes
        % near-singular; the seed is not used (base spheres), so its warning is
        % noise here and only here
        ws = warning('off', 'MATLAB:nearlySingularMatrix');
        restore = onCleanup(@() warning(ws));
    end
    t.build();
    did = false;
    for j = 1:min(k, numel(FF))
        if ~isempty(FF{j})
            t.set_freeform(j, FF{j}.modes, FF{j}.coef, 'type',FF{j}.type, 'lmon',FF{j}.lmon);
            did = true;
        end
    end
    if did, t.build(); end
end
