function m = beam_focus(elt, lam, opts)
%MACOS.BEAM_FOCUS  The focus of the beam that leaves an element, from the engine's rays: is it collimated?
%   m = macos.beam_focus(ELT, LAM) traces the loaded prescription to element ELT and reads the wave that leaves it
%   against a PLANE wave along the chief ray.  LAM is the wavelength in the prescription's BaseUnits (6.328e-4 for a
%   HeNe laser in a prescription in mm).
%
%   The wave is read on the plane through the chief ray's point on ELT and square to the chief ray.  Each ray is
%   carried to that plane along its own line, so the shape of the surface the rays were met on (a lens's curved
%   face, a tilted mirror) is not read as wavefront.  Every figure is a least-squares fit over all the rays that
%   reach ELT.
%
%   m.defocus       how far the beam is from collimated, in waves at the beam's edge: the x^2 + y^2 term of the rays'
%                   paths, fitted with piston and tilt.  Positive when the beam closes toward a focus ahead.
%                   A lens that an alignment has set for a collimated beam leaves 0 here.
%   m.radius        the beam's radius on that plane (the farthest ray from the chief ray), BaseUnits.
%   m.rms, m.pv     the wavefront against the plane wave, waves: piston and tilt taken out and nothing else.  The
%                   beam's focus is LEFT IN: where a beam is meant to be collimated (a camera at a pupil's image),
%                   the focus it has is part of its error.
%   m.rms_focus_out, m.pv_focus_out
%                   the same with the best-fitting sphere taken out too: how much of the error is not focus.  A figure
%                   beside m.rms, not a measure of the beam.  NaN if no sphere was settled on.
%   m.to_focus      the distance from the plane to the focus that m.defocus alone stands for, BaseUnits: positive
%                   ahead; Inf for no defocus.  m.curvature: one over the distance to the centre of the best-fitting
%                   sphere, per BaseUnit, positive when it lies ahead.  (Both are in air.  In glass of index n they
%                   are the distance over n, and n over the distance.)
%   m.index         the refractive index of the medium the beam is read in, behind ELT.
%   m.collimated    true when abs(m.defocus) <= m.allowed.  'allowed' (default 0.25, the quarter wave of Rayleigh's
%                   rule) is in waves at the beam's edge.
%   m.rays          the rays used.  m.chief_pos, m.chief_dir: the chief ray's point on ELT and its direction.
%
%   Why not the point where the rays cross?  With spherical aberration the rays have no one crossing point.  The
%   point their lines come nearest to is pulled by the outer rays, so a beam set there is not the beam with the
%   least defocus; and a solve that makes the spread of ray directions least stops at a third focus again.  For
%   W rho^4 with a defocus a rho^2 (waves, rho = 1 at the edge): m.defocus is W + a, zero at a = -W; the spread of
%   ray directions is least at a = -4 W / 3; and m.rms is sqrt((W / (6 sqrt 5))^2 + ((W + a) / (2 sqrt 3))^2),
%   least where m.defocus is zero.
%
%   The medium behind ELT.  The rays are carried to the plane through the medium behind ELT, so the carry counts
%   times that medium's index.  It is found from the trace: the chief ray's optical path from ELT to the next
%   element that stands off from it, over the length between them.  It is taken as 1 when there is no such element
%   (ELT is the last, or the chief ray goes no farther).  'index' gives it outright; m.index says what was used.
%
%   The session's prescription is not changed.  macos.modify() is called first, so a change made to the
%   prescription since the last trace is seen; the session's last trace is left at ELT.
%
%   Options:
%     'allowed'      the defocus within which m.collimated is true, waves at the beam's edge.  Default 0.25.
%     'index'        the index of the medium behind ELT.  Default: found from the trace.
%     'min_radius'   a beam of smaller radius than this is called a spot, BaseUnits.  Default 1000 wavelengths.
%     'within'       read only the part of the beam inside this radius of the chief ray, BaseUnits: every figure is
%                    then of that part, and m.radius is this radius (the beam's own, if that is the smaller).  For
%                    two beams of different widths on one
%                    camera, read each within the smaller beam's radius (see macos.beam_focus_between).
%
%   Errors:
%     macos:beam_focus:noChief    the chief ray does not reach ELT
%     macos:beam_focus:tooFew     fewer than 6 rays reach ELT
%     macos:beam_focus:spot       the rays are a spot on ELT (a focus): there is no wave to read on a plane
%     macos:beam_focus:tooWide    a ray runs more than 78 degrees from the chief ray
%
%   See also: macos.design.place_collimated, macos.beam_focus_between, macos.get_ray_info.
arguments
    elt (1,1) double {mustBeInteger, mustBePositive}
    lam (1,1) double {mustBePositive}
    opts.allowed (1,1) double {mustBePositive} = 0.25
    opts.index (1,1) double = NaN
    opts.min_radius (1,1) double = NaN
    opts.within (1,1) double {mustBePositive} = Inf
end
macos.modify();
index = opts.index;
t = macos.trace(elt);
r = macos.get_ray_info(t.nRays);
if isnan(index)
    % the chief ray's optical path to the next element that stands off from ELT, over the length between them
    index = 1;
    if r.ok_trace(1)
        for k = elt + 1:macos.num_elt()
            % the engine does not evaluate at these; they are passed over
            if any(strcmp(macos.get_elt_info(k).type, {'Segment', 'NSRefractor', 'NSReflector'})), continue; end
            t = macos.trace(k);
            nxt = macos.get_ray_info(t.nRays);
            if ~nxt.ok_trace(1), break; end
            leg = norm(nxt.pos(:, 1) - r.pos(:, 1));
            if leg > 1e-9 * max(1, norm(r.pos(:, 1)))
                index = abs(nxt.opl(1) - r.opl(1)) / leg;
                break;
            end
        end
        t = macos.trace(elt);                    % the session's last trace is left at ELT
        r = macos.get_ray_info(t.nRays);
    end
end
assert(r.ok_trace(1), 'macos:beam_focus:noChief', 'beam_focus: the chief ray does not reach element %d.', elt);
ok = r.ok_trace(:) & r.ok_pass(:);
ok(1) = false;                                   % ray 1 is the chief ray; the middle ray of the source's grid is it again
assert(nnz(ok) >= 6, 'macos:beam_focus:tooFew', 'beam_focus: %d rays reach element %d: too few to read a wave from.', nnz(ok), elt);
c_pos = r.pos(:, 1);
c_dir = r.dir(:, 1) / norm(r.dir(:, 1));
d = r.dir(:, ok);  d = d ./ vecnorm(d);
rel = r.pos(:, ok) - c_pos;
along = c_dir.' * d;                             % 1 x K: each ray's direction cosine to the chief ray
assert(min(along) > 0.2, 'macos:beam_focus:tooWide', 'beam_focus: at element %d a ray runs more than 78 degrees from the chief ray.', elt);
carry = -(c_dir.' * rel) ./ along;               % how far each ray goes on, along itself, to the plane
met = rel + carry .* d;
e1 = cross(c_dir, [0; 0; 1]);
if norm(e1) < 1e-9, e1 = [1; 0; 0]; end
e1 = e1 / norm(e1);  e2 = cross(c_dir, e1);
x = (e1.' * met).';  y = (e2.' * met).';
r2 = x.^2 + y.^2;
radius = sqrt(max(r2));
if opts.within < radius                          % a part of the beam only: the rays inside that radius
    in = r2 <= (opts.within * (1 + 1e-9))^2;
    assert(nnz(in) >= 6, 'macos:beam_focus:tooFew', 'beam_focus: %d rays of element %d lie within %.4g of the chief ray: too few to read a wave from.', nnz(in), elt, opts.within);
    x = x(in);  y = y(in);  r2 = r2(in);  carry = carry(in);
    keep = find(ok);  ok(keep(~in)) = false;
    radius = opts.within;
end
least = opts.min_radius;
if isnan(least), least = 1e3 * lam; end
assert(radius > least, 'macos:beam_focus:spot', 'beam_focus: the rays are a spot on element %d (%.3g across, %.3g wavelengths): there is no wave to read on a plane.', elt, 2*radius, 2*radius/lam);
path = (r.opl(ok) - mean(r.opl(ok)) + index * carry.') / lam;       % waves, against a plane wave along the chief ray
path = path - mean(path);
one = ones(numel(x), 1);

g3 = [one, x, y];
left = path - g3 * (g3 \ path);
m.rms = std(left, 1);
m.pv = max(left) - min(left);

g4 = [g3, r2];
c4 = g4 \ path;
m.defocus = -c4(4) * radius^2;

% the best-fitting sphere, exactly: a wave that closes on a point L ahead has the path -(sqrt(L^2 + r^2) - L) on
% the plane.  Its r^2 term is fitted, the exact sphere of that curvature taken out, and the fit made again.
kappa = 0;  found = false;                       % kappa: one over the distance to the sphere's centre, in the medium
for pass = 1:40                                  %#ok<NASGU>
    rest = path + index * kappa * r2 ./ (sqrt(1 + kappa^2 * r2) + 1) / lam;
    c = g4 \ rest;
    kappa = kappa - 2 * lam * c(4) / index;
    if abs(c(4)) * max(r2) < 1e-10, found = true; break; end
end
if found
    rest = rest - g4 * c;
    m.rms_focus_out = std(rest, 1);
    m.pv_focus_out = max(rest) - min(rest);
else                                             % no sphere was settled on: say so, and do not give a figure
    m.rms_focus_out = NaN;  m.pv_focus_out = NaN;  kappa = NaN;
end

m.radius = radius;
m.curvature = kappa * index;                     % as in air: n over the distance in the medium
m.index = index;
if abs(m.defocus) > 1e-6, m.to_focus = radius^2 / (2 * lam * m.defocus); else, m.to_focus = Inf; end
m.allowed = opts.allowed;
m.collimated = abs(m.defocus) <= opts.allowed;
m.rays = nnz(ok);
m.elt = elt;
m.lam = lam;
m.chief_pos = c_pos;
m.chief_dir = c_dir;
end
