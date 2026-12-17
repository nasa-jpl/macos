function out = place_collimated(elts, lam, opts)
%MACOS.DESIGN.PLACE_COLLIMATED  Slide a lens along the beam to where the beam leaves it collimated.
%   out = macos.design.place_collimated(ELTS, LAM) moves the elements ELTS of the loaded prescription (all the
%   surfaces of one lens, or of one group) together along the chief ray, until the beam that leaves the last of them
%   has no defocus (macos.beam_focus).  LAM is the wavelength in the prescription's BaseUnits.
%
%   This is what an alignment on a bench does to a collimator, or to a relay lens behind an objective's focus: the
%   lens is slid until the beam comes out collimated.  It is the way to place a BOUGHT lens, whose surfaces cannot be
%   changed.  A place worked out from the lens's focal length is the paraxial one, and a real beam is not collimated
%   there: the lens's own spherical aberration, and that of every lens before it, moves the place.  (A plano-convex
%   singlet at f/4 leaves eleven waves of defocus at its paraxial focus.  A relay singlet behind a singlet objective
%   at f/10 leaves nearly half a wave, and the wavefront at a camera behind it is twice Marechal's 0.07 wave rms;
%   slid to its place it is under it.  The error grows as the fourth power of the beam's size.)
%
%   The search is made through the engine's own rays, so every part before the lens takes part in it.
%
%   out.shift       how far the lens was moved, BaseUnits: positive along the beam.
%   out.along       the direction it was moved along (the chief ray's, where it reaches the lens).
%   out.before      macos.beam_focus at the place it had; out.after: at the place it has now.
%   out.steps       the traces the search took.
%
%   The loaded prescription is CHANGED: the lens is left at its new place (macos.save_rx writes it), and no other
%   element is moved.  To keep the place in a script that builds the bench with macos.design.Bench, add out.shift to
%   the distance the script gives the lens, AND take it from the distance it gives the next element: Bench places
%   each element from the one before, so a longer distance to the lens alone would carry everything after it along.
%
%   What is moved: the vertex and the reference point of each element (VptElt, RptElt), by one vector.  That is all
%   that a lens's faces have to be moved by.  It is NOT enough for an element with a figure error on a grid or in
%   Zernike terms placed in global coordinates, with metrology points, or with linked children: move such an
%   element with macos.perturb, which keeps those in step.
%
%   Options:
%     'tol'         the defocus to stop at, waves at the beam's edge.  Default 1e-6.
%     'step'        the first trial move, BaseUnits.  Default: a hundredth of the beam's radius.
%     'allowed'     passed to macos.beam_focus for out.before and out.after.  Default 0.25.
%
%   Errors (the lens is put back where it was first):
%     macos:place_collimated:noPlace     the search did not reach 'tol' in 40 traces
%     and those of macos.beam_focus, when the beam cannot be read where it leaves the lens.
%
%   See also: macos.beam_focus, macos.design.Bench.
arguments
    elts (1,:) double {mustBeInteger, mustBePositive, mustBeNonempty}
    lam (1,1) double {mustBePositive}
    opts.tol (1,1) double {mustBePositive} = 1e-6
    opts.step (1,1) double = NaN
    opts.allowed (1,1) double {mustBePositive} = 0.25
end
elts = sort(elts);
last = elts(end);
before = macos.beam_focus(last, lam, 'allowed', opts.allowed);
% the direction of the slide: the chief ray's where it reaches the lens
if elts(1) > 1
    macos.modify();
    t = macos.trace(elts(1) - 1);
    r = macos.get_ray_info(t.nRays);
    along = r.dir(:, 1) / norm(r.dir(:, 1));
else
    along = macos.get_elt_psi(elts(1));  along = along / norm(along);
    if along.' * before.chief_dir < 0, along = -along; end
end
v0 = zeros(3, numel(elts));  p0 = v0;
for k = 1:numel(elts)
    v0(:, k) = macos.get_elt_vpt(elts(k));
    p0(:, k) = macos.get_elt_rpt(elts(k));
end
step = opts.step;
if isnan(step) || step == 0, step = 0.01 * before.radius; end
try
    a = 0;  fa = before.defocus;
    b = step;  fb = at_(b);
    steps = 2;
    while abs(fb) > opts.tol
        assert(steps < 40 && fb ~= fa, 'macos:place_collimated:noPlace', ...
            'place_collimated: no place leaves the beam collimated within %.1e wave (%.2e wave left after %d traces).', opts.tol, fb, steps);
        c = b - fb * (b - a) / (fb - fa);
        a = b;  fa = fb;
        b = c;  fb = at_(b);
        steps = steps + 1;
    end
catch err
    put_(0);
    macos.modify();
    rethrow(err);
end
out.shift = b;
out.along = along;
out.before = before;
out.after = macos.beam_focus(last, lam, 'allowed', opts.allowed);
out.steps = steps;
out.elts = elts;

    function f = at_(slide)
        put_(slide);
        m = macos.beam_focus(last, lam);
        f = m.defocus;
    end

    function put_(slide)
        for kk = 1:numel(elts)
            macos.set_elt_vpt(elts(kk), v0(:, kk) + slide * along);
            macos.set_elt_rpt(elts(kk), p0(:, kk) + slide * along);
        end
    end
end
