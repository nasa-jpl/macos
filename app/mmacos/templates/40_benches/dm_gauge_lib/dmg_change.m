function c = dmg_change(a, b)
%DMG_CHANGE  The change of one prescription's beam between two states, at FIXED camera points.
%   C = DMG_CHANGE(A, B), with A and B the same prescription traced in two states (dmg_beam: a
%   deformable mirror flat and poked, say), returns for every ray both states carry:
%
%     C.same    the change of path at the place where the ray landed in state A (BaseUnits)
%     C.cells   the change of the ray's own path: what the field array's cell reads
%     C.first   the first-order term taken off:  t . D
%     C.second  the second-order term put back:  D' H D / 2
%     C.shift   how far the ray moved on the camera, |D|
%     C.use     which rays (K x 1 logical)
%
%   WHY.  When the mirror changes, a ray lands at a slightly different place on the camera, and
%   its cell of the field array goes with it.  A camera pixel does not move.  The path the ray
%   carries in state B belongs to its NEW place; the path of beam B at its OLD place is
%
%       S_B(old) = S_B(new) - t . D + D' H D / 2
%
%   D  the ray's shift along the camera surface, new place less old (a length);
%   t  the part along the camera surface of the ray's unit direction vector as it ARRIVES in
%      state B (direction cosines: no units).  It is the slope of beam B's path across the
%      camera, path per unit of sideways step, so t . D is a length;
%   H  how that slope changes across the camera (per length), found for each ray from the
%      directions of its neighbors on the ray lattice.
%   So  same = cells - t . D + D' H D / 2.
%
%   NOTHING HERE ASSUMES WHERE THE RAY WAS TURNED.  The engine has traced the changed ray from
%   the source through the mirror and every optic after it; its place, its direction and its
%   path at the camera are the engine's own.  What the formula assumes is that beam B is smooth
%   over the distance D.  The mirror's actuator-scale structure, imaged on the camera, is what
%   bends beam B most sharply there, and that is what H carries: it is found ray by ray, not
%   from the beam as a whole.  A warning is given when the second-order term reaches 0.01
%   wave: the shift is then no longer small against the beam's structure, and two states are
%   better brought to common points with dmg_onto_cells.
%
%   It needs no reading of PATH between rays, so it holds for structure as fine as a few rays,
%   where a fit between rays does not.  It compares two states of ONE prescription; two
%   different beams are brought together with dmg_onto_cells.
%
%   Measured, 2026-12, on a 96 x 96 gauge deck whose camera beam runs 4 waves from one cell to
%   the next: a 30 nm rms working surface read by cells was 18 % rms off twice the surface, and
%   2 % at the same point.  On a bench whose camera sits in a collimated beam at the mirror's
%   image (dmg_join) the cells are already right to a fraction of a percent.
%
%   See also: dmg_beam, dmg_onto_cells.
arguments
    a (1,1) struct
    b (1,1) struct
end
K = numel(a.opl);
assert(K == numel(b.opl), 'dmg_change: the two states are not the same rays (%d and %d).', K, numel(b.opl));
use = a.ok & b.ok;
% the camera surface's own two axes, from where state A's rays land
p0 = mean(a.pos(:, use), 2);
[U, ~, ~] = svd(a.pos(:, use) - p0, 'econ');
E = U(:, 1:2);
xa = (a.pos - p0).' * E;   xb = (b.pos - p0).' * E;          % K x 2: places along the camera
t = b.dir.' * E;                                             % K x 2: the slope of beam B's path there (no units)
D = xb - xa;
cells = b.opl - a.opl;
first = sum(t .* D, 2);
% H for each ray: how t changes with place, from the ray's neighbors on the lattice
N = max(max(b.cell(:))) + 1;
M = zeros(N + 2);
idx = find(use);
M(sub2ind(size(M), b.cell(idx, 1) + 1, b.cell(idx, 2) + 1)) = idx;
[dx1, dt1] = diff_(M, b.cell, idx, xb, t, 1, 0);
[dx2, dt2] = diff_(M, b.cell, idx, xb, t, 0, 1);
second = zeros(K, 1);
det_ = dx1(:, 1) .* dx2(:, 2) - dx1(:, 2) .* dx2(:, 1);
good = isfinite(det_) & abs(det_) > 0;
% H = [dt1 dt2] / [dx1 dx2], a 2 x 2 for each ray; made symmetric (it is a second derivative)
i11 =  dx2(:, 2) ./ det_;  i12 = -dx2(:, 1) ./ det_;  i21 = -dx1(:, 2) ./ det_;  i22 = dx1(:, 1) ./ det_;
h11 = dt1(:, 1) .* i11 + dt2(:, 1) .* i21;   h12 = dt1(:, 1) .* i12 + dt2(:, 1) .* i22;
h21 = dt1(:, 2) .* i11 + dt2(:, 2) .* i21;   h22 = dt1(:, 2) .* i12 + dt2(:, 2) .* i22;
hs = 0.5 * (h12 + h21);
Dg = D(idx, :);
q = 0.5 * (h11 .* Dg(:, 1).^2 + 2 * hs .* Dg(:, 1) .* Dg(:, 2) + h22 .* Dg(:, 2).^2);
q(~good) = 0;                                               % a ray with no neighbors keeps the first-order reading
second(idx) = q;
same = cells - first + second;
worst = max(abs(second(use)));
if worst > 0.01 * b.lam
    warning('dmg_change:largeShift', 'the second-order term reaches %.2g wave (the rays move up to %.3g): the shift is no longer small against the beam''s structure. Read at common points with dmg_onto_cells.', ...
        worst / b.lam, max(sqrt(sum(D(use, :).^2, 2))));
end
same(~use) = NaN;  cells(~use) = NaN;  first(~use) = NaN;  second(~use) = NaN;
c = struct('same', same, 'cells', cells, 'first', first, 'second', second, 'shift', sqrt(sum(D.^2, 2)), 'use', use, ...
           'no_neighbors', nnz(~good));
end

% ---------------------------------------------------------------------
function [dx, dt] = diff_(M, cell, idx, x, t, di, dj)
% the difference of place and of slope across a ray, along one lattice axis: both neighbors where it has them,
% else the one it has (NaN where it has none)
fore = M(sub2ind(size(M), cell(idx, 1) + 1 + di, cell(idx, 2) + 1 + dj));
aft  = M(sub2ind(size(M), cell(idx, 1) + 1 - di, cell(idx, 2) + 1 - dj));
n = numel(idx);  dx = nan(n, 2);  dt = nan(n, 2);
both = fore > 0 & aft > 0;   f1 = fore > 0 & ~both;   a1 = aft > 0 & ~both;
dx(both, :) = x(fore(both), :) - x(aft(both), :);   dt(both, :) = t(fore(both), :) - t(aft(both), :);
dx(f1, :) = x(fore(f1), :) - x(idx(f1), :);         dt(f1, :) = t(fore(f1), :) - t(idx(f1), :);
dx(a1, :) = x(idx(a1), :) - x(aft(a1), :);          dt(a1, :) = t(idx(a1), :) - t(aft(a1), :);
end
