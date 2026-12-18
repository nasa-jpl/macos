function [tilt, info] = linear_astig_fold(lay, k)
%LINEAR_ASTIG_FOLD  First-order fold tilt of mirror K for which a chain of
%   tilted mirrors has no astigmatism linear in field.
%
%   tilt = linear_astig_fold(lay, k) returns lay.tilt_deg(k) (deg) solved
%   from the confocal condition, the other folds as given:
%
%       sum over mirrors k of  (1 + m_k) tan(t_k) prod_{j>k} m_j  =  0
%
%   m_k = s'_k / s_k is mirror k's paraxial magnification (object at
%   infinity: m_1 = 0), from the base radii and spacings alone, a virtual
%   object counted negative.  No trace: it costs nothing, so a layout
%   search can tie one fold for every candidate.  CONFOCAL_FOLD finds the
%   same fold from the engine (each mirror figured alone, the astigmatism
%   read off the field); use this as its start.
%
%   Checked against CONFOCAL_FOLD (2026-11-29), fold found by the engine /
%   this formula: freeform_unobscured with M3 at -3, -4, -5, -6 deg: 7.41 /
%   7.413, 7.06 / 7.062, 6.71 / 6.709, 6.36 / 6.355; sz_tma with M3's
%   radius 3, 4.5, 6 m: 7.0665 / 7.0618, 7.0650 / 7.0628, 7.0645 / 7.0632;
%   the 6 m end-to-end layout (a virtual object at M3): 4.2431 / 4.2343.
%
%   LAY: .R (|radii|, m), .spacing (m, one fewer than the mirrors),
%   .tilt_deg, .convex (logical).  INFO: .m (magnifications), .efl_m (the
%   first-order focal length), .image_m (image distance after each mirror),
%   .weights (the coefficient of each tan(t)).
%
%   See also CONFOCAL_FOLD, CONFOCAL_START.
    arguments
        lay (1,1) struct
        k (1,1) double {mustBeInteger,mustBePositive}
    end
    R = lay.R(:).';  n = numel(R);
    if k > n
        error('linear_astig_fold:mirror', 'mirror %d of %d.', k, n);
    end
    sp = lay.spacing(:).';
    cvx = false(1,n);
    if isfield(lay,'convex') && ~isempty(lay.convex), cvx = logical(lay.convex(:).'); end
    f = R/2;  f(cvx) = -f(cvx);
    m = zeros(1,n);  si = zeros(1,n);
    si(1) = f(1);                              % object at infinity
    for j = 2:n
        s = sp(j-1) - si(j-1);                 % > 0: a real object
        si(j) = 1/(1/f(j) - 1/s);
        m(j)  = si(j)/s;
    end
    w = zeros(1,n);
    for j = 1:n
        w(j) = (1 + m(j))*prod(m(j+1:n));
    end
    if abs(w(k)) < 1e-12
        error('linear_astig_fold:noLever', ...
            'mirror %d has no lever on the linear astigmatism (weight %.2g).', k, w(k));
    end
    tt = tand(lay.tilt_deg(:).');
    o = setdiff(1:n, k);
    tilt = atand(-sum(w(o).*tt(o))/w(k));
    info = struct('m',m, 'efl_m',abs(f(1)*prod(m(2:n))), 'image_m',si, 'weights',w);
end
