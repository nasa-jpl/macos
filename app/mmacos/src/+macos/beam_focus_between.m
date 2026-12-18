function b = beam_focus_between(m1, m2, opts)
%MACOS.BEAM_FOCUS_BETWEEN  The focus of one beam against another's, where the two meet on one camera.
%   b = macos.beam_focus_between(M1, M2) takes two results of macos.beam_focus, one for each beam at the camera
%   they share (each from its own prescription), and gives the difference of their defocus.
%
%   A test beam and a reference beam that meet on a camera make round fringes by the DIFFERENCE of their focus.
%   Each beam's own figures (macos.beam_focus) say nothing of that: two beams may each be near collimated and
%   still differ.
%
%   b.difference    M1's defocus less M2's, in waves at the edge of the SMALLER beam, where both have light.
%                   A beam's defocus is given at its own edge and goes as the radius squared, so each is brought
%                   to the smaller radius first.  Positive when M1 closes faster than M2.
%   b.radius        that smaller radius, BaseUnits.
%   b.alike         true when abs(b.difference) <= b.allowed.  'allowed' (default 0.25) is in waves.
%
%   What is taken for granted.  The two beams share an axis and a centre at the camera: a tilt between them is
%   straight fringes, and is not read here.  And the wider beam's defocus is brought to the smaller radius as a
%   pure focus, by the square of the radii.  If the wider beam carries spherical aberration W (waves at its own
%   edge), its least-squares defocus over the smaller disc of relative size s differs from that by W (s^4 - s^2):
%   a quarter of W at s = 0.76.  So where the beams differ in width and carry aberration, read EACH with
%   macos.beam_focus(..., 'within', R) at one radius R, the smaller beam's: the two figures are then of the same
%   part of the camera, and their difference here needs no bringing down.
%
%   See also: macos.beam_focus.
arguments
    m1 (1,1) struct
    m2 (1,1) struct
    opts.allowed (1,1) double {mustBePositive} = 0.25
end
rad = min(m1.radius, m2.radius);
b.difference = m1.defocus * (rad / m1.radius)^2 - m2.defocus * (rad / m2.radius)^2;
b.radius = rad;
b.allowed = opts.allowed;
b.alike = abs(b.difference) <= opts.allowed;
end
