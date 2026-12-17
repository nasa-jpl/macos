function G = dmgj_build(P, outdir)
%DMGJ_BUILD  The DM-gauge bench with a joined reference beam, from its parameter sheet.
%   G = DMGJ_BUILD(P) lays out both beams of the bench of dmgj_params with the Bench builder and
%   returns them; G = DMGJ_BUILD(P, OUTDIR) also writes NAME_test.in, NAME_ref.in and the flat
%   DM grid NAME_dm.txt into OUTDIR.  No engine is needed.  Lengths in mm; the beams run in the
%   x-y plane; the DM is at the origin and sends the test beam along -x.
%
%   EVERY PLACE IS FOUND, NOT TYPED:
%     - focal lengths from the f-numbers and the beam they are quoted at;
%     - each collimator's place from its focal length and thickness (the beam leaves collimated);
%     - the objective so that the DM is at its front focus, and the field lens ONE FOCAL LENGTH
%       past the objective's focus: an AFOCAL relay.  Its scale is the two focal lengths' ratio,
%       the beam is collimated at the camera, and no lens is fast;
%     - the field lens's focal length from the camera pixels wanted per actuator;
%     - the camera at the DM's image (dmgj_run's check i then proves it by rays: tilt the DM, and
%       no ray moves on the camera);
%     - the reference source back along the line that reflects, off the combiner's far face,
%       onto the test beam's line.
%   THE SHARED OPTICS ARE ONE RECORD.  The reference beam's file gets the test beam's elements
%   from the join plane to the camera, copied; the two files are then compared there character
%   for character, and the build stops if they differ.
%
%   G.bt, G.br   the two macos.design.Bench objects (test, reference)
%   G.T, G.R     element numbers in each file: .DM .BC (2) .Join .Obj (2) .Focus .FL (2) .Cam
%   G.first      first-order numbers: focal lengths, beam radii, the scale, pixels per actuator ...
%   G.dm         the DM's grid: .n .dx .file, its stop radius, and its own axes in the bench
%   G.files      the files written
%
%   See also: dmgj_params, dmgj_run, macos.design.Bench.
if nargin < 2, outdir = ''; end
B = 'macos.design.Bench';
u  = @(deg) [cosd(deg); sind(deg); 0];
n  = P.lens.n;
Rdm = P.dm.stop_frac * P.dm.nact * P.dm.pitch / 2;          % the stop's radius on the DM
rt  = P.overfill * Rdm;                                     % the test beam's radius, collimated
rr  = P.ref.fill * rt;                                      % the reference beam's
F1 = P.src.fno * 2 * rt;   F2 = P.relay.fno * 2 * rt;   Fr = P.ref.fno * 2 * rr;
scale = P.cam.ppa * P.cam.pixel_um * 1e-3 / P.dm.pitch;     % camera mm per DM mm, across the beam
F3 = scale * F2;
assert(mod(P.rays, 2) == 1 && P.rays <= P.model_size, 'dmgj_build: rays is odd and at most the model size.');
assert(P.aoi_deg >= 0 && P.aoi_deg < 60, 'dmgj_build: the DM''s incidence is from 0 to under 60 degrees.');

% ---- directions (headings from +x toward +y): the DM sends the beam along -x
h_out = 180;  h_in = -2 * P.aoi_deg;  h_0 = h_in - 180 + 2 * P.fold.aoi_deg;
d_out = u(h_out);  d_in = u(h_in);  d_0 = u(h_0);

% ---- lenses: diameter, thickness (the sag at the edge plus 2), and where the powered face goes
lens = @(f, D, mode, kc) lens_(f, D, mode, kc, n);
L1 = lens(F1, 2 * P.lens.margin * rt, 'collimate', P.lens.Kc_coll);
L2 = lens(F2, 2 * P.lens.margin * rr, 'focus',     P.lens.Kc_obj);
L3 = lens(F3, max(4, 2 * P.lens.margin * (rr + Rdm) * scale + 2), 'collimate', P.lens.Kc_coll);
Lr = lens(Fr, 2 * P.lens.margin * rr, 'collimate', P.lens.Kc_coll);

% ---- the test beam: placed backward from the DM at the origin
p_fold = -P.leg.fold_dm * d_in;
p_L1   = p_fold - P.leg.coll_fold * d_0;                    % the collimator's powered face
src    = p_L1 - L1.from_point * d_0;                        % the point the rays leave
bt = feval(B, [P.name '_test'], 'pos', src - P.zsource * d_0, 'dir', d_0, 'wavelen', P.lam, ...
           'aperture', 2 * atan(rt / F1), 'ngridpts', P.rays, 'zsource', P.zsource);
c1 = bt.add_lens(P.zsource + L1.from_point, F1, L1.D, 'mode', 'collimate', 'n', n, 'Kc', L1.Kc, 'thickness', L1.t, 'name', 'L1');
T.L1 = [c1.i_flat c1.i_pow];
T.Fold = bt.add_fold(P.leg.coll_fold, d_in, 'name', 'Fold');
dm = struct('n', P.dm.nact * P.dm.grid_per_act, 'dx', P.dm.pitch / P.dm.grid_per_act, 'file', [P.name '_dm.txt'], 'stop', Rdm);
T.DM = bt.add_mirror(P.leg.fold_dm, 'out', d_out, 'name', 'DM', 'aprad', Rdm, 'grid_file', dm.file, 'grid_n', dm.n, 'grid_dx', dm.dx);
assert(norm(bt.E(T.DM).vpt) < 1e-9, 'dmgj_build: the DM is not at the origin.');
s_dm = bt.E(T.DM).s;
n_c = u(h_out + P.comb.aoi_deg);                            % the plate's normal, along the test beam's travel
tok = bt.plate(P.leg.dm_comb, n_c, 'thickness', P.comb.t, 'n', P.comb.n, 'name', 'BC');
T.BC = bt.add_bs_transmit(tok);
T.Join = bt.add_reference(P.leg.comb_join, 'Join');
glass = bt.E(T.BC(2)).s - bt.E(T.BC(1)).s;                   % the path in the plate
reduced = (bt.E(T.Join).s - s_dm) - glass + glass / P.comb.n;
to_obj = F2 - reduced;                                       % the DM at the objective's front focus
assert(to_obj > 1, 'dmgj_build: the objective (f = %.1f) is shorter than the legs before it (%.1f from the DM to the join): lengthen relay.fno or shorten the legs.', F2, reduced);
c2 = bt.add_lens(to_obj, F2, L2.D, 'mode', 'focus', 'n', n, 'Kc', L2.Kc, 'thickness', L2.t, 'name', 'L2');
T.Obj = [c2.i_pow c2.i_flat];
T.Focus = bt.add_reference(F2 - L2.t / n, 'Focus');          % the back focal distance, from the flat face
c3 = bt.add_lens(L3.from_point, F3, L3.D, 'mode', 'collimate', 'n', n, 'Kc', L3.Kc, 'thickness', L3.t, 'name', 'L3');
T.FL = [c3.i_flat c3.i_pow];
T.Cam = bt.add_detector(F3 + P.cam.off_image_mm, 'Camera');  % the DM's image: one focal length behind the field lens

% ---- the reference beam: back along the line that reflects off the plate's far face onto the test beam's
p_exit = bt.E(T.BC(2)).vpt;
d_r = d_out - 2 * (d_out.' * n_c) * n_c;                     % the direction it arrives along
src_r = p_exit - (Lr.from_point + P.ref.leg) * d_r;
br = feval(B, [P.name '_ref'], 'pos', src_r - P.zsource * d_r, 'dir', d_r, 'wavelen', P.lam, ...
           'aperture', 2 * atan(rr / Fr), 'ngridpts', P.rays, 'zsource', P.zsource);
cr = br.add_lens(P.zsource + Lr.from_point, Fr, Lr.D, 'mode', 'collimate', 'n', n, 'Kc', Lr.Kc, 'thickness', Lr.t, 'name', 'Lr');
R.Lr = [cr.i_flat cr.i_pow];
R.BC = br.add_mirror(P.ref.leg, 'out', d_out, 'name', 'BCrefl');
face = bt.E(T.BC(2));
plate_off = abs((br.E(R.BC).vpt - face.vpt).' * face.psi);
plate_turn = acos(min(1, abs(br.E(R.BC).psi.' * face.psi)));
% ---- the join: from here on the reference beam's elements ARE the test beam's
own = numel(br.E);
tail = bt.E(T.Join:end);
shift = br.path_len + norm(bt.E(T.Join).vpt - br.pos) - bt.E(T.Join).s;
for k = 1:numel(tail), tail(k).s = tail(k).s + shift; end
miss = norm(br.pos + ((bt.E(T.Join).vpt - br.pos).' * br.dir) * br.dir - bt.E(T.Join).vpt);
turn = acos(min(1, br.dir.' * d_out));
br.E = [br.E, tail];
br.pos = bt.pos;  br.dir = bt.dir;  br.path_len = bt.path_len + shift;
off = own - (T.Join - 1);
R.Join = T.Join + off;  R.Obj = T.Obj + off;  R.Focus = T.Focus + off;  R.FL = T.FL + off;  R.Cam = T.Cam + off;

% ---- the DM's own axes in the bench (as the builder writes the grid's frame), and first-order numbers
psi = bt.E(T.DM).psi;  xd = feval([B '.perp'], psi);  yd = cross(psi, xd);
dm.x = xd;  dm.y = yd;  dm.normal = psi;
ppa = P.cam.ppa * [cosd(P.aoi_deg) 1];
pupil = 2 * Rdm * scale / (P.cam.pixel_um * 1e-3) * [cosd(P.aoi_deg) 1];
first = struct('stop_radius', Rdm, 'beam_test', rt, 'beam_ref', rr, 'f_collimator', F1, 'f_objective', F2, 'f_field', F3, ...
               'f_ref_collimator', Fr, 'scale', scale, 'pixels_per_actuator', ppa, 'pupil_pixels', pupil, ...
               'fits', all(pupil <= P.cam.pixels), 'fno_field_lens', F3 / (2 * rr * scale), ...
               'beam_at_field_lens', rr * scale, 'dm_to_objective_reduced', reduced + to_obj, ...
               'join_miss_mm', miss, 'join_turn_rad', turn, 'plate_off_mm', plate_off, 'plate_turn_rad', plate_turn, ...
               'shared_elements', numel(tail), 'table_mm', span_(bt, br));
G = struct('P', P, 'bt', bt, 'br', br, 'T', T, 'R', R, 'first', first, 'dm', dm, 'lenses', struct('L1', L1, 'L2', L2, 'L3', L3, 'Lr', Lr));
G.files = struct('test', [P.name '_test.in'], 'ref', [P.name '_ref.in'], 'dm', dm.file);
if ~isempty(outdir)
    if ~exist(outdir, 'dir'), mkdir(outdir); end
    bt.emit(fullfile(outdir, G.files.test));
    br.emit(fullfile(outdir, G.files.ref));
    macos.write_grid_file(fullfile(outdir, dm.file), zeros(dm.n));
    [alike, nblk, why] = dmgj_same_tail(fullfile(outdir, G.files.test), fullfile(outdir, G.files.ref), T.Join, R.Join);
    assert(alike, 'dmgj_build: the two files differ in a shared element (%s): the two beams would not see one bench.', why);
    G.first.shared_blocks = nblk;
end
end

% ---------------------------------------------------------------------
function L = lens_(f, D, mode, kc, n)
% a plano singlet as Bench.add_lens makes it: its conic, its thickness, and how far its POWERED face is from
% the point it collimates (flat face first: f + t (1 - 1/n))
if isnan(kc)
    if strcmp(mode, 'focus'), kc = -n^2; else, kc = 0; end
end
sag = macos.design.Bench.conic_sag((n - 1) * f, kc, D / 2);
t = sag + 2.0;
L = struct('f', f, 'D', D, 'Kc', kc, 't', t, 'mode', mode, 'from_point', f + t * (1 - 1 / n));
end

function w = span_(bt, br)
% the table the bench needs: the extent of every element's place, x and y
p = [bt.src_pos, br.src_pos];
for k = 1:numel(bt.E), p(:, end + 1) = bt.E(k).vpt; end %#ok<AGROW>
for k = 1:numel(br.E), p(:, end + 1) = br.E(k).vpt; end %#ok<AGROW>
w = [max(p(1, :)) - min(p(1, :)), max(p(2, :)) - min(p(2, :))];
end
