function b = dmg_beam(iElt, lam, opts)
%DMG_BEAM  The loaded prescription's beam at an element, RAY BY RAY.
%   b = DMG_BEAM(IELT, LAM) traces the loaded prescription to element IELT
%   (a camera plane) and returns, for every ray of the source grid:
%
%     .pos   3 x K   where the ray meets the element (global, BaseUnits)
%     .dir   3 x K   its unit direction vector arriving there (direction cosines: no units)
%     .opl   K x 1   its path length from the source (BaseUnits)
%     .amp   K x 1   its amplitude in the engine's field array
%     .area  K x 1   the area it stands for at the element (NaN: none)
%     .ok    K x 1   it reaches the element and is not stopped on the way
%     .cell  K x 2   its cell [i j] of the field array
%     .field N x N   the engine's complex field there (macos.complex_field)
%     .lam           the wavelength, BaseUnits
%     .cells_off     the most a ray's path differs from its cell's phase, waves
%
%   WHY THIS EXISTS.  On a geometric leg a cell of the engine's field array
%   is a RAY of the prescription that was traced, and its phase is that
%   ray's whole path length.  Two prescriptions' rays do not land at the
%   same points of a camera (a reference beam that overfills is spread
%   over a wider patch), and one prescription's rays MOVE on the camera
%   when its deformable mirror changes.  So two field arrays are not added
%   or differenced cell by cell: each beam is read at points both share
%   (dmg_at_points, dmg_onto_cells).  Measured on a 96 x 96 gauge deck,
%   2026-12: a 30 nm rms working surface read cell by cell was 18 % rms
%   off twice the surface; read at the same camera points, 2 %.
%
%   LAM is the wavelength in the prescription's BaseUnits.
%
%   The cell of each ray comes from the order the engine numbers its rays
%   in (ray 1 is the chief ray; the others are the lattice points inside a
%   circle, from the top row down, each row from its far side).  It is
%   CHECKED for every ray against the field's own phase, and the call
%   stops if a ray's cell does not hold that ray's path within TOL waves.
%
%   Name-value:
%     'tol'  1e-6   waves, for the check above
%
%   See also: dmg_at_points, dmg_onto_cells, macos.complex_field,
%   macos.get_ray_info.
arguments
    iElt (1,1) double {mustBeInteger, mustBePositive}
    lam  (1,1) double {mustBePositive}
    opts.tol (1,1) double {mustBePositive} = 1e-6
end
md = macos.modes();
assert(~md.vecdif, ['dmg_beam: the session is in VECTOR diffraction (left on by an earlier run: session modes survive load_rx). ' ...
    'This reads one scalar field: turn it off with macos.vector_diffraction(false) and macos.polarization(''off'').']);
F = macos.complex_field(iElt);
macos.modify();
t = macos.trace(iElt);
K = t.nRays;
r = macos.get_ray_info(K);
across = macos.get_src_sampling();
[a, bb] = lattice_by_number_(across, K);
N = size(F, 1);
ci = N/2 - a + 1;  cj = N/2 - bb + 1;          % an index FALLS as the place along the source's axis rises
ok = r.ok_trace & r.ok_pass;
ok(1) = false;                                 % ray 1 is the chief ray: the lattice's middle ray is it again
assert(all(ci(ok) >= 1 & ci(ok) <= N & cj(ok) >= 1 & cj(ok) <= N), 'dmg_beam: rays fall outside the field array.');
lin = sub2ind([N N], min(max(ci, 1), N), min(max(cj, 1), N));
amp = abs(F(lin));  amp(~ok) = 0;
ok = ok & amp > 0;
off = angle(F(lin(ok)) .* exp(-2i*pi*r.opl(ok)/lam)) / (2*pi);
off = off - angle(mean(exp(2i*pi*off))) / (2*pi);       % a whole piston between the two traces is no concern of the cells
cells_off = max(abs(off));
assert(~isempty(off) && cells_off <= opts.tol, ...
    'dmg_beam: a ray''s cell of the field array does not hold that ray''s path (off by up to %.2e wave): the cells are not the rays''.', cells_off);
assert(nnz(abs(F) > 0) == nnz(ok), 'dmg_beam: %d cells of the field are lit and %d rays reach the element.', nnz(abs(F) > 0), nnz(ok));

[o, e1, e2] = plane_(r.pos(:, ok));
xy = [(r.pos - o).' * e1, (r.pos - o).' * e2];
b = struct('pos', r.pos, 'dir', r.dir, 'opl', r.opl, 'amp', amp, 'area', areas_(xy, a, bb, ok), 'ok', ok, ...
           'cell', [ci cj], 'field', F, 'lam', lam, 'cells_off', cells_off, 'across', across, ...
           'chief_pos', r.pos(:, 1), 'chief_dir', r.dir(:, 1), 'origin', o, 'e1', e1, 'e2', e2, 'xy', xy);
end

% ---------------------------------------------------------------------
function [a, b] = lattice_by_number_(across, count)
% each ray's place on the source's lattice from its NUMBER (the engine's own order)
r = (across - 1) / 2;
assert(r == floor(r), 'dmg_beam: an even number of rays across (%d) has no middle ray.', across);
g = r:-1:-r;
[P, Q] = ndgrid(g, g);                 % P varies fastest: within a row (fixed Q) from the far side
sq = P.^2 + Q.^2;
s = sort(sq(:));
assert(count >= 2 && count - 1 <= numel(s), 'dmg_beam: %d rays do not fit a lattice of %d across.', count, across);
edge = s(count - 1);                   % the circle's edge is where the count comes out right
in = sq(:) <= edge;
assert(nnz(in) == count - 1, 'dmg_beam: %d rays beside the chief ray, and a circle of %d lattice points across holds %d.', count - 1, across, nnz(in));
a = [0; P(in)];  b = [0; Q(in)];
end

function [o, e1, e2] = plane_(p)
o = mean(p, 2);
[U, ~, ~] = svd(p - o, 'econ');
e1 = U(:, 1);  e2 = U(:, 2);
end

function A = areas_(xy, a, b, ok)
% the area each ray stands for, from its neighbors on the lattice
K = numel(a);  off = max(abs([a; b])) + 2;  M = zeros(2*off + 1);
idx = find(ok);
M(sub2ind(size(M), a(idx) + off + 1, b(idx) + off + 1)) = idx;
A = nan(K, 1);
du = step_(xy, M, a, b, off, idx, 1, 0);
dv = step_(xy, M, a, b, off, idx, 0, 1);
A(idx) = abs(du(:, 1) .* dv(:, 2) - du(:, 2) .* dv(:, 1));
end

function d = step_(xy, M, a, b, off, idx, da, db)
fore = M(sub2ind(size(M), a(idx) + da + off + 1, b(idx) + db + off + 1));
aft  = M(sub2ind(size(M), a(idx) - da + off + 1, b(idx) - db + off + 1));
d = nan(numel(idx), 2);
both = fore > 0 & aft > 0;   f1 = fore > 0 & aft == 0;   a1 = aft > 0 & fore == 0;
d(both, :) = 0.5 * (xy(fore(both), :) - xy(aft(both), :));
d(f1, :)   = xy(fore(f1), :) - xy(idx(f1), :);
d(a1, :)   = xy(idx(a1), :) - xy(aft(a1), :);
end
