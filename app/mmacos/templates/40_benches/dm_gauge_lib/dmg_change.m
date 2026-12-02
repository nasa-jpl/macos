function c = dmg_change(a, b)
%DMG_CHANGE  The change of one prescription's beam between two states, at FIXED camera points.
%   C = DMG_CHANGE(A, B), with A and B the same prescription traced in two states (dmg_beam: a
%   deformable mirror flat and poked, say), returns for every ray both states carry:
%
%     C.same    the change of path at the place where the ray landed in state A (BaseUnits)
%     C.cells   the change of the ray's own path: what the field array's cell reads
%     C.shift   how far the ray moved on the camera
%     C.use     which rays (K x 1 logical)
%     C.next    the size of the next term, shift^2 / (2 x the wavefront's radius), at most
%
%   WHY.  When the mirror changes, a ray lands at a slightly different place on the camera, and
%   its cell of the field array goes with it.  A camera pixel does not move.  Where the beam is
%   curved at the camera, the path the ray carries differs from the path at its old place by the
%   beam's slope times the shift:
%
%       same = cells - (the ray's direction . its shift)
%
%   It is exact to first order in the shift and needs no reading between rays, so it holds for
%   structure as fine as the rays themselves, where a fit between rays (dmg_onto_cells) does
%   not.  It is NOT for large shifts: the next term grows as the shift squared (C.next says how
%   large it is; a warning is given above a hundredth of a picometer-scale wave, 1e-5 wave), and
%   it compares two states of ONE prescription only.  Two different beams are brought to common
%   points with dmg_onto_cells.
%
%   Measured, 2026-12, on a 96 x 96 gauge deck whose camera beam runs 4 waves from one cell to
%   the next: a 30 nm rms working surface read by cells was 18 % rms off twice the surface, and
%   2 % by this.  On a bench whose camera sits in a collimated beam at the mirror's image
%   (dmg_join) the two agree to a fraction of a percent: there the cells are already right.
%
%   See also: dmg_beam, dmg_onto_cells.
arguments
    a (1,1) struct
    b (1,1) struct
end
assert(numel(a.opl) == numel(b.opl), 'dmg_change: the two states are not the same rays (%d and %d).', numel(a.opl), numel(b.opl));
use = a.ok & b.ok;
shift = b.pos - a.pos;
cells = b.opl - a.opl;
slope = sum(b.dir .* shift, 1).';
same = cells - slope;
% the next term: shift^2 / (2 R), with 1/R the beam's curvature at the camera from its rays' directions
d = b.dir(:, use);  p = b.pos(:, use);
dm = d - mean(d, 2);  pm = p - mean(p, 2);
curv = sqrt(sum(dm(:).^2) / max(sum(pm(:).^2), realmin));            % 1 / R: spread of direction over spread of place
sh = sqrt(sum(shift(:, use).^2, 1));
next = max(sh)^2 * curv / 2;
if next > 1e-5 * b.lam
    warning('dmg_change:largeShift', 'the rays move up to %.3g and the beam''s radius there is %.3g: the next term is %.2g wave. Read at common points with dmg_onto_cells.', max(sh), 1 / curv, next / b.lam);
end
same(~use) = NaN;  cells(~use) = NaN;
c = struct('same', same, 'cells', cells, 'shift', sqrt(sum(shift.^2, 1)).', 'use', use, 'next', next);
end
