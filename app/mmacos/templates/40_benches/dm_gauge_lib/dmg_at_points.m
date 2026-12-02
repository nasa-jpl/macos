function [amp, waves, reach] = dmg_at_points(b, pts)
%DMG_AT_POINTS  A beam read at any points of its camera plane, between its rays.
%   [AMP, WAVES, REACH] = DMG_AT_POINTS(B, PTS) reads the beam B (from
%   dmg_beam, or any struct with .pos .dir .opl .amp .area .ok .lam) at the
%   points PTS (M x 3, global, on the camera plane):
%
%     AMP    M x 1  the root of power per unit area there
%     WAVES  M x 1  the path there, in waves (a real number: nothing is wrapped)
%     REACH  M x 1  true where the beam's rays surround the point
%
%   HOW.  Where a beam converges or diverges its path runs many waves
%   from one ray to the next, so it cannot be read between rays as it
%   stands.  A smooth wave the rays themselves define is taken off first:
%   a plane wave along the rays when they are parallel, else a sphere
%   about the point their lines come nearest to.  What is left is read by
%   a cubic fit over the triangles of the rays' places, and the wave is
%   put back at the points asked for.  A path of meters is millions of
%   waves, which a double holds to about 1e-9 wave: the fit is made on the
%   path less its mean and less the smooth wave, where the numbers are
%   small, and those are added back last.
%
%   The error of the reading falls as the SQUARE of the rays' spacing:
%   about 1e-7 wave rms on 247 rays across a smooth beam, sixteen times
%   that on 61.  A point outside the outline of the rays is not reached.
%
%   AMP is power per AREA to the half: a ray's amplitude over the root of
%   the area it stands for.  To lay it in cells or pixels, multiply by the
%   root of the cell's or pixel's area (dmg_onto_cells does).
%
%   See also: dmg_beam, dmg_onto_cells.
arguments
    b   (1,1) struct
    pts (:,3) double
end
use = b.ok & isfinite(b.area) & b.area > 0;
here = b.pos(:, use).';
o = mean(here, 1);
[~, ~, V] = svd(here - o, 'econ');
e1 = V(:, 1);  e2 = V(:, 2);
ref = reference_(here, b.dir(:, use).', b.lam);
base = mean(b.opl(use));
smooth = (b.opl(use) - base) / b.lam - ref(here);
x = (here - o) * e1;  y = (here - o) * e2;
qx = (pts - o) * e1;  qy = (pts - o) * e2;
% a CUBIC fit over the triangles of the rays' places.  (A natural-neighbor fit is exact only for a tilt: on 247
% rays across it left 1e-5 wave on a third of a wave of focus, measured against a cubic fit, 2026-12.)
waves = griddata(x, y, smooth, qx, qy, 'cubic') + ref(pts) + base / b.lam;
amp = griddata(x, y, b.amp(use) ./ sqrt(b.area(use)), qx, qy, 'cubic');
reach = isfinite(waves) & isfinite(amp);
waves(~reach) = 0;  amp(~reach) = 0;
end

% ---------------------------------------------------------------------
function ref = reference_(p, d, lam)
% a smooth wave the rays nearly are, in WAVES of path from the beam's middle
mid = mean(p, 1);
m = mean(d, 1);  m = m / norm(m);
S = zeros(3);  v = zeros(3, 1);
for k = 1:size(d, 1)
    Mk = eye(3) - d(k, :).' * d(k, :);
    S = S + Mk;  v = v + Mk * p(k, :).';
end
if cond(S) < 1e9
    c = (S \ v).';
    far = norm(mid - c);
    if far < 1e5
        sgn = sign(mean(sum((p - c) .* d, 2)));
        ref = @(x) sgn * (sqrt(sum((x - c).^2, 2)) - far) / lam;
        return
    end
end
ref = @(x) ((x - mid) * m.') / lam;
end
