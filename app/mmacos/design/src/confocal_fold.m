function [tilt, info] = confocal_fold(lay, k, opts)
%CONFOCAL_FOLD  The fold tilt of mirror K for which a tilted-mirror layout has
%   NO astigmatism linear in field.
%
%   [tilt, info] = confocal_fold(lay, k) varies lay.tilt_deg(k) (deg) until
%   the confocal start of the layout (CONFOCAL_START: each mirror figured
%   alone for a sharp axial image) shows no field-linear astigmatism, and
%   returns that tilt.  A secant search from lay.tilt_deg(k): the
%   astigmatism is close to linear in a fold's tangent, so three or four
%   confocal starts settle it.
%
%   WHY THE LAYOUT AND NOT THE FREEFORM.  In a chain of mirrors that each
%   image the axial point sharply, the field aberration of lowest order is
%   astigmatism linear in field, and it is set by the fold angles and the
%   mirrors' magnifications alone (for confocal conics, the sum over the
%   mirrors of (1 + m_k) tan(i_k) times the magnifications after k).  Two
%   mirrors can be paired to cancel it; a third mirror at 1:1 conjugates
%   adds 2 tan(i_3) whatever else is done, and one of the folds has to
%   answer for it.  Measured on templates/10_telescopes/freeform_unobscured
%   (2026-11-28): M3's fold of 12 deg left 11.5 waves per arcminute at
%   500 nm; with M2's fold moved to cancel it the same mirrors are
%   diffraction limited over the field after one polish.
%
%   Options: 'step_deg' first secant step (0.5), 'tol_waves' (0.01, at
%   'field_arcmin'), 'max_steps' (8), and CONFOCAL_START's 'modes', 'type',
%   'field_arcmin', 'model_size', 'grid_npts', 'quiet'.
%
%   INFO: .tilts, .linear_astig_m  every trial (deg; m, mean of the x-field
%         and y-field readings), .converged.
%
%   The move of a fold moves every mirror after it: read the packaging
%   (design_report, check_clipping) of the layout this returns.
    arguments
        lay (1,1) struct
        k (1,1) double {mustBeInteger,mustBePositive}
        opts.step_deg (1,1) double = 0.5
        opts.tol_waves (1,1) double {mustBePositive} = 0.01
        opts.max_steps (1,1) double = 8
        opts.modes (1,:) double {mustBeInteger,mustBePositive} = [3 4 5 9 10 11 12 13 19 20 21 22 23 24 25]
        opts.type (1,:) char = 'BornWolf'
        opts.field_arcmin (1,1) double {mustBePositive} = 1
        opts.model_size (1,1) double = 256
        opts.grid_npts (1,1) double = 41
        opts.quiet (1,1) logical = false
    end
    lam = lay.wavelength;
    function la = read_(x)
        L = lay;  L.tilt_deg(k) = x;
        [~, ci] = confocal_start(L, 'modes',opts.modes, 'type',opts.type, ...
            'field_arcmin',opts.field_arcmin, 'model_size',opts.model_size, ...
            'grid_npts',opts.grid_npts, 'quiet',true);
        la = mean(ci.linear_astig_m);
        if ~opts.quiet
            fprintf('    M%d fold %9.4f deg: astigmatism linear in field %+9.4f waves at %g arcmin\n', ...
                    k, x, la/lam, opts.field_arcmin);
        end
    end
    x = lay.tilt_deg(k);  y = read_(x);
    info = struct('tilts',x, 'linear_astig_m',y, 'converged',abs(y) <= opts.tol_waves*lam);
    xn = x + opts.step_deg;
    while ~info.converged && numel(info.tilts) < opts.max_steps
        yn = read_(xn);
        info.tilts(end+1) = xn;  info.linear_astig_m(end+1) = yn;
        if abs(yn) <= opts.tol_waves*lam, info.converged = true;  break, end
        x0 = info.tilts(end-1);  y0 = info.linear_astig_m(end-1);
        if yn == y0, break, end
        xn = xn - yn*(xn - x0)/(yn - y0);
    end
    [~, best] = min(abs(info.linear_astig_m));
    tilt = info.tilts(best);
    if ~info.converged
        warning('macos:design:confocal_fold:notConverged', ...
            'M%d fold: %.3g waves of linear astigmatism left at %.4f deg after %d trials.', ...
            k, abs(info.linear_astig_m(best))/lam, tilt, numel(info.tilts));
    end
end
