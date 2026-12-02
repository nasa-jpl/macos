function [field, known, between] = dmg_onto_cells(b, other)
%DMG_ONTO_CELLS  One beam read at another's rays' places, laid in that one's array.
%   [FIELD, KNOWN, BETWEEN] = DMG_ONTO_CELLS(B, OTHER) reads the beam OTHER
%   at the places where the rays of B meet the camera, and lays the answer
%   in B's own field array:
%
%     FIELD    N x N complex  OTHER in B's cells: the power OTHER puts in
%                             each cell, and its phase there
%     KNOWN    N x N logical  where OTHER reaches
%     BETWEEN  N x N          B's path less OTHER's there, in waves (NaN
%                             where not known): what the fringes between
%                             the two show, tilt and all
%
%   B.field + FIELD is then the sum of the two beams AT THE SAME POINTS,
%   which the two prescriptions' own arrays, added cell by cell, are not.
%   For a change of one prescription (a deformable mirror moved), B the
%   state before and OTHER the state after: -BETWEEN is the change of path
%   at fixed camera points.
%
%   See also: dmg_beam, dmg_at_points.
arguments
    b     (1,1) struct
    other (1,1) struct
end
N = size(b.field, 1);
use = b.ok & isfinite(b.area);
[amp, waves, reach] = dmg_at_points(other, b.pos(:, use).');
lin = sub2ind([N N], b.cell(use, 1), b.cell(use, 2));
field = zeros(N);  known = false(N);  between = nan(N);
v = amp .* sqrt(b.area(use)) .* exp(2i*pi*waves);
v(~reach) = 0;
field(lin) = v;
known(lin) = reach;
d = b.opl(use) / b.lam - waves;
d(~reach) = NaN;
between(lin) = d;
end
