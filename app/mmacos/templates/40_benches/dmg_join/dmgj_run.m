function R = dmgj_run(varargin)
%DMGJ_RUN  Build, check and read the DM-gauge bench with a joined reference beam.
%   R = DMGJ_RUN() runs the default bench of dmgj_params through three stages and writes, into
%   runs/NAME/ beside this file: the two prescriptions and the DM's grid, NAME_report.txt,
%   NAME.mat, NAME_layout.png and NAME_read.png.
%
%   R = DMGJ_RUN('dm.nact', 96, 'aoi_deg', 15, 'relay.fno', 20, 'name', 'big', ...) changes any
%   parameter of the sheet by its dotted name: a new bench is one line.  Other name-values:
%     'stages'  {'build','check','read'}  which to run, in this order
%     'outdir'  ''                        where to write (default runs/NAME beside this file)
%
%   STAGES
%     build   no engine.  Lays out both beams (dmgj_build), prints the first-order table (focal
%             lengths, f-numbers, the scale, camera pixels per actuator, the table the bench
%             needs), writes the files, and checks that the two files hold ONE set of optics
%             from the join to the camera.
%     check   through the engine, each line with its gate and a verdict:
%               a  the chief ray meets every element where the layout put it (1 micron)
%               b  the DM's stop, and nothing else, limits the test beam
%               c  the DM is imaged on the camera at the first-order scale, both ways (1 %),
%                  and how far the image departs from one scale (0.5 % of its radius)
%               d  the beam at the camera: how flat (reported)
%               e  the two files' chief rays on every shared element (1e-6 mm)
%               f  the reference beam covers the test beam at the camera, by where rays land (95 %)
%               g  the reference read between its rays, from two ray grids (1 pm rms)
%               h  what the fringes between the two beams show, at common points, beside what
%                  the two files' arrays give cell by cell (reported)
%               i  the camera is at the DM's image, by rays: the DM is tilted and no ray may
%                  move on the camera.  From how far the rays near the axis do move, where the
%                  image lies; gate: a ripple of one actuator's period reads no more than 1 %
%                  low at the camera (it keeps cos(pi lam z / pitch^2) of its phase a distance
%                  z from focus as the DM sees it).  The image's place by zone of the pupil,
%                  axis to edge, is reported: singlets image the DM's edge nearer than its middle
%     read    a poke and a working surface on the DM, each read three ways and scored against
%             twice the DM's surface times cos(incidence) where each ray met the DM:
%               cells   the test file's own cells (a cell is a ray, and a ray moves)
%               by ray  the change at the same camera point, from each ray's direction cosines,
%                       its shift along the camera and the beam's local curvature (dmg_change:
%                       second order in the shift, at any fineness)
%               fitted  the change at the same camera points, read between rays
%                       (dmg_onto_cells: any shift, limited by the rays per actuator)
%
%   The verdicts are R.check.(letter).pass; R.pass is all of them.
%
%   See also: dmgj_params, dmgj_build, dmg_beam, dmg_at_points, dmg_onto_cells.
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', 'dm_gauge_lib'));
addpath(fullfile(here, '..', '..', '90_polarization', 'tg_psi_dm'));     % dm_influence_map
addpath(fullfile(here, '..', '..', '..', 'src'));
[stages, outdir, over] = options_(varargin);
P = dmgj_params(over{:});
if isempty(outdir), outdir = fullfile(here, 'runs', P.name); end
if ~exist(outdir, 'dir'), mkdir(outdir); end
log = fopen(fullfile(outdir, [P.name '_report.txt']), 'w');
closer = onCleanup(@() fclose(log));
say = @(varargin) say_(log, varargin{:});
R = struct('P', P, 'outdir', outdir, 'pass', true);
say('=== %s: a DM of %d x %d actuators at %.3g mm (%.4g mm across), met at %.4g degrees ===', P.name, P.dm.nact, P.dm.nact, P.dm.pitch, P.dm.nact * P.dm.pitch, P.aoi_deg);

% ------------------------------------------------------------------ build
G = dmgj_build(P, outdir);
f = G.first;  R.first = f;  R.files = G.files;  R.T = G.T;  R.Rr = G.R;
if any(strcmp(stages, 'build'))
    say('build  focal lengths: collimator %.1f (f/%.3g), objective %.1f (f/%.3g at the test beam), field lens %.2f, reference collimator %.1f (f/%.3g)', ...
        f.f_collimator, P.src.fno, f.f_objective, P.relay.fno, f.f_field, f.f_ref_collimator, P.ref.fno);
    say('build  beams: stop radius %.2f on the DM; test beam %.2f (overfill %.3g); reference beam %.2f (%.3g of the test beam); at the field lens %.2f, f/%.3g there', ...
        f.stop_radius, f.beam_test, P.overfill, f.beam_ref, P.ref.fill, f.beam_at_field_lens, f.fno_field_lens);
    say('build  relay: afocal, scale %.5f (field lens / objective); DM to objective %.1f (its front focus); camera %s', f.scale, f.dm_to_objective_reduced, ...
        tern_(P.cam.off_image_mm == 0, 'at the DM''s image (first order; check i tests it by rays)', sprintf('%.4g mm BEYOND the DM''s image (cam.off_image_mm)', P.cam.off_image_mm)));
    say('build  camera: %.3g micron pixels: %.2f pixels per actuator along +x (shortened by cos of the incidence) and %.2f along +y; the pupil is %.0f x %.0f of %d x %d pixels: %s', ...
        P.cam.pixel_um, f.pixels_per_actuator, f.pupil_pixels, P.cam.pixels, tern_(f.fits, 'the detector holds it', 'it does NOT fit the detector'));
    say('build  DM grid: %d x %d points at %.4g mm (%d per actuator); %d rays across each beam; model size %d', G.dm.n, G.dm.n, G.dm.dx, P.dm.grid_per_act, P.rays, P.model_size);
    say('build  the reference joins at the plane ''Join'': its chief ray %.1e mm from the test beam''s there and %.1e rad from its direction; the face it reflects from %.1e mm off the plate''s far face', ...
        f.join_miss_mm, f.join_turn_rad, f.plate_off_mm);
    say('build  the %d element blocks from Join to the camera are the same in both files, character for character', f.shared_blocks);
    say('build  the table this needs: %.0f x %.0f mm; files: %s, %s, %s', f.table_mm, G.files.test, G.files.ref, G.files.dm);
    layout_(G, fullfile(outdir, [P.name '_layout.png']));
    say('build  drawn: %s_layout.png', P.name);
end

% ------------------------------------------------------------------ the engine
engine = any(ismember({'check', 'read'}, stages));
if engine
    was = cd(outdir);  back = onCleanup(@() cd(was));
    macos.init(P.model_size);
    md = macos.modes();                                    % session modes survive a load: an earlier run's are still in force
    if md.vecdif || md.pol
        if md.vecdif, macos.vector_diffraction(false); end
        macos.polarization('off');
        say('engine   the session came with %s in force: turned off (this bench is traced scalar, unpolarized)', strjoin(md.in_force, ', '));
    end
    assert(G.dm.n <= macos.grid_size_max(), 'dmgj_run: the DM''s grid (%d points) is more than this model size holds (%d): use a larger model_size, fewer dm.grid_per_act, or fewer actuators.', G.dm.n, macos.grid_size_max());
    [Tb, Th] = beam_(G.files.test, G.T.Cam, P.lam, []);
end

% ------------------------------------------------------------------ check
if any(strcmp(stages, 'check'))
    C = struct();
    % a  the chief ray
    miss = zeros(1, numel(G.bt.E));
    for k = 1:numel(G.bt.E), miss(k) = norm(Th.P(:, 1, k + 1) - G.bt.E(k).vpt); end
    [m, k] = max(miss);
    C.a = struct('worst_mm', m, 'at', G.bt.E(k).name, 'pass', m <= 1e-3);
    say('check a  the engine''s chief ray meets every element where the layout put it: at most %.3f microns off (at %s); 1 micron asked  -> %s', m * 1e3, G.bt.E(k).name, word_(C.a.pass));
    % b  the stop
    Pdm = Th.P(:, :, G.T.DM + 1);
    uv = [(Pdm - G.bt.E(G.T.DM).vpt).' * G.dm.x, (Pdm - G.bt.E(G.T.DM).vpt).' * G.dm.y];
    rad = hypot(uv(:, 1), uv(:, 2));
    reach_dm = Th.ok(:, G.T.DM + 1);  reach_dm(1) = false;
    lost_elsewhere = nnz(reach_dm & rad < f.stop_radius & ~Tb.ok);
    edge = max(rad(Tb.ok));  spacing = 2 * f.beam_test / (P.rays - 1) / cosd(P.aoi_deg);
    C.b = struct('lost_share', 1 - nnz(Tb.ok) / (numel(Tb.ok) - 1), 'edge_mm', edge, 'lost_inside_the_stop', lost_elsewhere, ...
                 'pass', lost_elsewhere == 0 && edge <= f.stop_radius && edge >= f.stop_radius - 1.5 * spacing);
    say('check b  the DM''s stop takes %.1f %% of the rays and nothing else takes any (%d lost inside it); the pupil''s edge on the DM is at %.3f mm (%.4g asked, rays %.3f apart there)  -> %s', ...
        100 * C.b.lost_share, lost_elsewhere, edge, f.stop_radius, spacing, word_(C.b.pass));
    % c  the DM on the camera
    ok = Tb.ok;
    A = [uv(ok, :), ones(nnz(ok), 1)] \ Tb.xy(ok, :);
    sv = svd(A(1:2, :));
    want = f.scale * [1, cosd(P.aoi_deg)];
    res = Tb.xy(ok, :) - [uv(ok, :), ones(nnz(ok), 1)] * A;
    rpx = max(hypot(Tb.xy(ok, 1) - mean(Tb.xy(ok, 1)), Tb.xy(ok, 2) - mean(Tb.xy(ok, 2))));
    dist = max(hypot(res(:, 1), res(:, 2))) / rpx;
    C.c = struct('scale', sv.', 'scale_first_order', want, 'pixels_per_actuator', fliplr(sv.') * P.dm.pitch / (P.cam.pixel_um * 1e-3), ...
                 'off_one_scale', dist, 'pass', all(abs(sv.' ./ want - 1) <= 0.01) && dist <= 0.005);
    say('check c  the DM on the camera, by rays: scale %.5f and %.5f (first order %.5f and %.5f: off by %+.3f and %+.3f %%): %.2f and %.2f camera pixels per actuator along +x and +y; the image departs from one scale by %.3f %% of its radius at most (1 %% and 0.5 %% asked)  -> %s', ...
        sv(2), sv(1), want(2), want(1), 100 * (sv(2) / want(2) - 1), 100 * (sv(1) / want(1) - 1), C.c.pixels_per_actuator, 100 * dist, word_(C.c.pass));
    % d  the beam at the camera
    w = Tb.opl(ok) / P.lam;  x = Tb.xy(ok, 1) - mean(Tb.xy(ok, 1));  y = Tb.xy(ok, 2) - mean(Tb.xy(ok, 2));
    g3 = [ones(nnz(ok), 1), x, y];  g4 = [g3, (x.^2 + y.^2) / rpx^2];
    c4 = g4 \ w;  a3 = w - g3 * (g3 \ w);  a4 = w - g4 * c4;
    C.d = struct('rms_waves', std(a3), 'pv_waves', max(a3) - min(a3), 'focus_at_edge_waves', c4(4), 'less_focus_rms_waves', std(a4), 'less_focus_pv_waves', max(a4) - min(a4));
    say('check d  the test beam at the camera (flat DM), piston and tilt out: %.4f wave rms, %.3f peak to valley; focus at the pupil''s edge %+.3f wave; without it %.4f rms, %.3f peak to valley (reported)', ...
        C.d.rms_waves, C.d.pv_waves, c4(4), C.d.less_focus_rms_waves, C.d.less_focus_pv_waves);
    % e  the shared elements
    [Ob, Oh] = beam_(G.files.ref, G.R.Cam, P.lam, []);
    gap = zeros(1, f.shared_elements);
    for k = 1:f.shared_elements
        gap(k) = norm(Th.P(:, 1, G.T.Join + k) - Oh.P(:, 1, G.R.Join + k));
    end
    [m, k] = max(gap);
    C.e = struct('apart_mm', m, 'at', G.bt.E(G.T.Join + k - 1).name, 'pass', m <= 1e-6);
    say('check e  the two files'' chief rays pass within %.1e mm of each other on every shared element (the most at %s); 1e-6 asked  -> %s', m, C.e.at, word_(C.e.pass));
    % f, h  the reference at the test beam's own points
    [field, known, between] = dmg_onto_cells(Tb, Ob);
    tl = sub2ind(size(known), Tb.cell(ok, 1), Tb.cell(ok, 2));
    C.f = struct('share', nnz(known(tl)) / nnz(ok), 'pass', nnz(known(tl)) / nnz(ok) >= 0.95);
    say('check f  the reference beam reaches %.1f %% of the test beam''s rays at the camera, counted by where the rays land (95 %% asked)  -> %s', 100 * C.f.share, word_(C.f.pass));
    % g  read between rays: the reference on fewer rays
    fewer = bitor(floor(0.8 * P.rays), 1);
    Ob2 = beam_(G.files.ref, G.R.Cam, P.lam, [], fewer);
    [~, known2, between2] = dmg_onto_cells(Tb, Ob2);
    both = known & known2;  d = between2(both) - between(both);
    C.g = struct('rays', [P.rays fewer], 'rms_pm', sqrt(mean(d.^2)) * P.lam * 1e9, 'pv_pm', (max(d) - min(d)) * P.lam * 1e9, 'pass', sqrt(mean(d.^2)) * P.lam * 1e9 <= 1);
    say('check g  the reference read between its rays: traced on %d rays across against %d, at the same %d points: %.3f pm rms, %.2f peak to valley (1 pm rms asked)  -> %s', ...
        fewer, P.rays, nnz(both), C.g.rms_pm, C.g.pv_pm, word_(C.g.pass));
    % h  the fringes
    kk = known(tl);  bt_ = between(tl);
    gt = [ones(nnz(kk), 1), Tb.xy(ok & known_(Tb, known), :)];
    left = bt_(kk) - gt * (gt \ bt_(kk));
    slope = gt \ bt_(kk);
    grid_t = nan(size(known));  grid_o = nan(size(known));
    grid_t(tl) = Tb.opl(ok) / P.lam;
    grid_o(sub2ind(size(known), Ob.cell(Ob.ok, 1), Ob.cell(Ob.ok, 2))) = Ob.opl(Ob.ok) / P.lam;
    cc = isfinite(grid_t) & isfinite(grid_o);
    [ci, cj] = find(cc);  dv = grid_t(cc) - grid_o(cc);
    gc = [ones(numel(ci), 1), ci, cj];  cell_left = dv - gc * (gc \ dv);
    C.h = struct('common_pv_waves', max(left) - min(left), 'common_rms_waves', std(left), 'tilt_fringes', norm(slope(2:3)) * 2 * rpx, ...
                 'cells_pv_waves', max(cell_left) - min(cell_left), 'cells_rms_waves', std(cell_left));
    say('check h  between the two beams at the camera, tilt out: at common points %.4f wave peak to valley, %.4f rms (a tilt of %.3f fringes across the beam); the two files'' arrays taken cell by cell: %.4f peak to valley, %.4f rms (reported)', ...
        C.h.common_pv_waves, C.h.common_rms_waves, C.h.tilt_fringes, C.h.cells_pv_waves, C.h.cells_rms_waves);
    % i  the camera at the DM's image
    C.i = image_(G, P, f, Tb, Th, A, rpx);
    say('check i  the camera at the DM''s image, by rays (the DM tilted %.0f microradians about each of its axes): the image lies %.4f mm %s the camera by the rays near the axis (%.4f and %.4f by the two tilts), %.2f mm as the DM sees it: a ripple of one actuator''s period reads %.4f %% low (1 %% asked: the camera within %.3f mm of the image); -> %s.  Reported: by zone of the pupil''s radius, axis to edge, the image''s place is %+.3f %+.3f %+.3f %+.3f %+.3f mm by one tilt and %+.3f %+.3f %+.3f %+.3f %+.3f by the other (+ is beyond the camera; every ray: %+.3f to %+.3f); in the outer zone the ripple reads %.3f %% low', ...
        C.i.tilt_rad * 1e6, abs(C.i.image_offset_mm), tern_(C.i.image_offset_mm >= 0, 'beyond', 'before'), C.i.each_tilt_mm, abs(C.i.at_dm_mm), 100 * C.i.ripple_low, C.i.allowed_mm, word_(C.i.pass), C.i.zones_mm(1, :), C.i.zones_mm(2, :), C.i.over_pupil_mm, 100 * C.i.ripple_low_at_edge);
    R.check = C;
    R.pass = C.a.pass && C.b.pass && C.c.pass && C.e.pass && C.f.pass && C.g.pass && C.i.pass;
    say('check    a, b, c, e, f, g, i: %s (d and h are reported only)', tern_(R.pass, 'all PASS', 'NOT all pass'));
    R.reference_at_test = struct('field', field, 'known', known, 'between_waves', between);
end

% ------------------------------------------------------------------ read
if any(strcmp(stages, 'read'))
    dmap = @(A) dm_influence_map(G.dm.n, G.dm.dx, 'nact', P.dm.nact, 'pitch', P.dm.pitch, 'width', P.dm.width, 'act', A);
    xact = ((1:P.dm.nact) - (P.dm.nact + 1) / 2) * P.dm.pitch;
    [XA, YA] = ndgrid(xact, xact);
    lit = hypot(XA, YA) <= f.stop_radius;
    at = round((P.dm.nact + 1) / 2 + P.read.poke_at * P.dm.nact / 2);
    poke = zeros(P.dm.nact);  poke(at(1), at(2)) = P.read.poke_nm * 1e-6;
    rng(P.read.seed);  work = zeros(P.dm.nact);  work(lit) = P.read.work_nm * 1e-6 * randn(nnz(lit), 1);
    Pdm = Th.P(:, :, G.T.DM + 1);
    uv = [(Pdm - G.bt.E(G.T.DM).vpt).' * G.dm.x, (Pdm - G.bt.E(G.T.DM).vpt).' * G.dm.y];
    Bp = beam_(G.files.test, G.T.Cam, P.lam, {G.T.DM, G.dm.dx, dmap(poke)});
    Bw = beam_(G.files.test, G.T.Cam, P.lam, {G.T.DM, G.dm.dx, dmap(work)});
    Bwp = beam_(G.files.test, G.T.Cam, P.lam, {G.T.DM, G.dm.dx, dmap(work + poke)});
    frame = frame_(uv, G.dm, dmap(poke), Tb, Bp);
    say('read     the DM''s grid on the DM, found by the poke: %s', frame.words);
    surf = @(M) 2 * cosd(P.aoi_deg) * 1e6 * frame.at(M);         % twice the surface times cos(incidence), nm, where each ray met the DM
    R.read.poke = change_(say, sprintf('a %g nm poke of one actuator, flat DM', P.read.poke_nm), Tb, Bp, surf(dmap(poke)), P.lam);
    R.read.work = change_(say, sprintf('the working surface (%g nm rms commands over %d lit actuators)', P.read.work_nm, nnz(lit)), Tb, Bw, surf(dmap(work)), P.lam);
    R.read.poke_on_work = change_(say, 'the same poke on the working surface', Bw, Bwp, surf(dmap(poke)), P.lam);
    figure_(R.read.work, Tb, fullfile(outdir, [P.name '_read.png']), sprintf('%s: the working surface (%g nm rms commands) read at the camera', P.name, P.read.work_nm));
    say('read     drawn: %s_read.png', P.name);
end
if engine, clear back; end
save(fullfile(outdir, [P.name '.mat']), '-struct', 'R');
shown = outdir;                                              % inside this folder: said from here, so a report names no one's disk
if strncmp(outdir, [here filesep], numel(here) + 1), shown = outdir(numel(here) + 2:end); end
say('written: %s', shown);
end

% =====================================================================
function [stages, outdir, over] = options_(args)
stages = {'build', 'check', 'read'};  outdir = '';  over = {};
assert(mod(numel(args), 2) == 0, 'dmgj_run: name-value pairs.');
for k = 1:2:numel(args)
    switch args{k}
        case 'stages', stages = cellstr(args{k + 1});
        case 'outdir', outdir = args{k + 1};
        otherwise,     over(end + 1:end + 2) = args(k:k + 1); %#ok<AGROW>
    end
end
assert(all(ismember(stages, {'build', 'check', 'read'})), 'dmgj_run: stages are build, check, read.');
end

function say_(log, varargin)
line = sprintf(varargin{:});
fprintf('%s\n', line);  fprintf(log, '%s\n', line);
end

function w = word_(ok), if ok, w = 'pass'; else, w = 'FAIL'; end, end
function w = tern_(c, a, b), if c, w = a; else, w = b; end, end

function m = known_(b, known)
% which of a beam's rays lie in the cells given
m = false(size(b.ok));
idx = find(b.ok);
m(idx) = known(sub2ind(size(known), b.cell(idx, 1), b.cell(idx, 2)));
end

function [b, h] = beam_(file, cam, lam, grid, rays)
% a file loaded, its DM's surface set (grid = {element, step, map} or []), traced: the beam at the camera and,
% when asked for, every ray's place at every element
macos.load_rx(file);
if nargin > 4, macos.set_src_sampling(rays); end
if ~isempty(grid), macos.set_elt_grid(grid{:}); end
if nargout > 1
    macos.ray_hist('on');
    t = macos.trace(cam);
    h = macos.ray_hist(t.nRays);
    macos.ray_hist('off');
end
b = dmg_beam(cam, lam);
end

function I = image_(G, P, f, Tb, Th, A, rpx)
% The camera at the DM's image, by rays: the classic test (bench_layout's stage C, the trim of tg96's detector).
% The DM is tilted by a small angle about each of its own axes.  A ray that left one point of the DM then leaves it
% in another direction; at the DM's image it lands where it did.  If the image lies z beyond the camera, a ray whose
% direction along the camera changed by dt (direction cosines, no units) lands D = -z dt away (mm), so z = -D.dt / dt.dt.
% The tilt also moves the point where a ray meets the DM (by microns, at the edge); that part of D is taken out with
% check c's map of the DM onto the camera (A).  Gate: on the rays within 0.2 of the pupil's radius.
alpha = 2e-5;
E = [Tb.e1(:), Tb.e2(:)];
vdm = G.bt.E(G.T.DM).vpt;  nrm = G.dm.normal(:);  ax = {G.dm.x(:), G.dm.y(:)};
p0 = Th.P(:, :, G.T.DM + 1) - vdm;
uv0 = [p0.' * ax{1}, p0.' * ax{2}];
c0 = mean(Tb.xy(Tb.ok, :), 1);
near = hypot(Tb.xy(:, 1) - c0(1), Tb.xy(:, 2) - c0(2)) <= 0.2 * rpx;
rr = hypot(Tb.xy(:, 1) - c0(1), Tb.xy(:, 2) - c0(2)) / rpx;
zc = zeros(1, 2);  lo = inf;  hi = -inf;  zones = nan(2, 5);
for k = 1:2
    turn = @(v) v + alpha * cross(ax{k}, v);                 % a small rotation about this axis
    psi = turn(nrm);  psi = psi / norm(psi);
    macos.load_rx(G.files.test);
    macos.set_elt_psi(G.T.DM, psi);
    macos.ray_hist('on');
    t = macos.trace(G.T.Cam);
    h = macos.ray_hist(t.nRays);
    macos.ray_hist('off');
    b = dmg_beam(G.T.Cam, P.lam);
    p1 = h.P(:, :, G.T.DM + 1) - vdm;
    uv1 = [p1.' * turn(ax{1}), p1.' * turn(ax{2})];          % the same point of the DM is the same (u, v) on the tilted DM
    D = (b.pos - Tb.pos).' * E - (uv1 - uv0) * A(1:2, :);
    dt = (b.dir - Tb.dir).' * E;
    z = -sum(D .* dt, 2) ./ sum(dt.^2, 2);
    use = Tb.ok(:) & b.ok(:);
    assert(nnz(use & near) >= 5, 'dmgj_run: check i has %d rays near the axis: use more rays.', nnz(use & near));
    zc(k) = median(z(use & near));
    lo = min(lo, min(z(use)));  hi = max(hi, max(z(use)));
    for j = 1:5                                              % the image's place by zone of the pupil's radius, axis to edge
        in = use & rr > 0.2 * (j - 1) & rr <= 0.2 * j;
        if any(in), zones(k, j) = median(z(in)); end
    end
end
macos.load_rx(G.files.test);                                 % the DM as it was
z0 = mean(zc);  zdm = z0 / f.scale^2;                        % afocal: the magnification is the scale everywhere
arg = pi * P.lam * abs(zdm) / P.dm.pitch^2;
low = 1;  if arg < pi / 2, low = 1 - cos(arg); end
arge = pi * P.lam * max(abs(zones(:, 5))) / f.scale^2 / P.dm.pitch^2;
lowe = 1;  if arge < pi / 2, lowe = 1 - cos(arge); end
I = struct('tilt_rad', alpha, 'image_offset_mm', z0, 'each_tilt_mm', zc, 'at_dm_mm', zdm, 'ripple_low', low, ...
           'allowed_mm', acos(0.99) * P.dm.pitch^2 / (pi * P.lam) * f.scale^2, 'over_pupil_mm', [lo hi], 'zones_mm', zones, 'ripple_low_at_edge', lowe, 'pass', low <= 0.01);
end

function F = frame_(uv, dm, M, A, B)
% which way the grid's two indices run on the DM: the one of eight ways that the engine's own change follows
ax = ((1:dm.n) - (dm.n + 1) / 2) * dm.dx;
d = B.opl - A.opl;  use = A.ok & B.ok;  best = -1;
for su = [1 -1]
    for sv = [1 -1]
        for swap = [false true]
            a = su * uv(:, 1);  b = sv * uv(:, 2);
            if swap, [a, b] = deal(b, a); end
            h = interp2(ax, ax, M.', a, b, 'linear', 0);       % M(i, j) at (x_i, y_j)
            c = abs(h(use).' * d(use)) / sqrt((h(use).' * h(use)) * (d(use).' * d(use)));
            if c > best, best = c;  pick = [su sv swap]; end
        end
    end
end
F.pick = pick;  F.follows = best;
F.words = sprintf('signs %+d and %+d against the builder''s frame, indices %s (the engine''s change follows it to %.5f)', ...
    pick(1), pick(2), tern_(pick(3), 'swapped', 'as written'), best);
F.at = @(Mx) at_(Mx, ax, uv, pick);
end

function h = at_(M, ax, uv, pick)
a = pick(1) * uv(:, 1);  b = pick(2) * uv(:, 2);
if pick(3), [a, b] = deal(b, a); end
h = interp2(ax, ax, M.', a, b, 'linear', 0);
end

function out = change_(say, label, A, B, surf2, lam)
% a change of the DM read three ways, in nm of wavefront, over the rays both states carry
N = size(A.field, 1);
[~, known, between] = dmg_onto_cells(A, B);
use = A.ok & B.ok & isfinite(A.area);
lin = sub2ind([N N], A.cell(:, 1), A.cell(:, 2));
use(use) = known(lin(use));
ch = dmg_change(A, B);
cells = ch.cells(use) * 1e6;                                   % the file's own cells
byray = ch.same(use) * 1e6;                                    % at the same camera point, by each ray's direction and shift
same = -between(lin(use)) * lam * 1e6;                         % at the same camera points, read between rays
s2 = surf2(use);
shift = sqrt(sum((B.pos(:, use) - A.pos(:, use)).^2, 1));
q2 = ch.second(use) * 1e9;                                     % the by-ray reading's second-order term, pm
out = struct('surface_rms_nm', std(s2), 'surface_pv_nm', max(s2) - min(s2), 'ray_shift_rms_nm', sqrt(mean(shift.^2)) * 1e6, 'ray_shift_max_nm', max(shift) * 1e6, ...
             'second_order_rms_pm', sqrt(mean(q2.^2)), 'second_order_pv_pm', max(q2) - min(q2));
say('read     %s: twice the surface times cos(incidence) is %.3f nm rms, %.3f peak to valley; the rays move %.1f nm rms at the camera, %.1f at most', label, out.surface_rms_nm, out.surface_pv_nm, out.ray_shift_rms_nm, out.ray_shift_max_nm);
say('read        the by-ray reading''s second-order term (the beam''s local curvature times the shift squared): %.3f pm rms, %.2f peak to valley', out.second_order_rms_pm, out.second_order_pv_pm);
names = {'cells', 'byray', 'same'};  vals = {cells, byray, same};
words = {'the file''s own cells          ', 'the same point, by ray        ', 'the same points, between rays '};
for k = 1:3
    g = (s2.' * vals{k}) / (s2.' * s2);
    left = vals{k} - g * s2;  left = left - mean(left);
    out.(names{k}) = struct('gain', abs(g), 'left_rms_pm', std(left) * 1e3, 'left_pv_pm', (max(left) - min(left)) * 1e3, 'left_share', std(left) / std(s2));
    say('read        read by %s: gain %.5f; left over %10.2f pm rms, %11.2f peak to valley (%.3f %% rms)', words{k}, abs(g), out.(names{k}).left_rms_pm, out.(names{k}).left_pv_pm, 100 * out.(names{k}).left_share);
end
d = cells - byray;  e = same - byray;
out.cells_less_byray = struct('rms_pm', sqrt(mean(d.^2)) * 1e3, 'pv_pm', (max(d) - min(d)) * 1e3);
out.fitted_less_byray = struct('rms_pm', sqrt(mean(e.^2)) * 1e3, 'pv_pm', (max(e) - min(e)) * 1e3);
say('read        against the by-ray reading: the cells differ by %.2f pm rms, %.2f peak to valley; the fit between rays by %.2f pm rms, %.2f peak to valley', ...
    out.cells_less_byray.rms_pm, out.cells_less_byray.pv_pm, out.fitted_less_byray.rms_pm, out.fitted_less_byray.pv_pm);
out.maps = struct('lin', lin(use), 'N', N, 'byray_nm', byray, 'cells_less_byray_nm', d, 'fitted_less_byray_nm', e);
end

function figure_(r, A, file, name)
% the working surface at the camera: the change at the same points; what cell-by-cell adds; what is left of the same-point reading
m = r.maps;  [ii, jj] = ind2sub([m.N m.N], m.lin);
box = [min(ii) max(ii) min(jj) max(jj)];
fig = figure('Visible', 'off', 'Units', 'inches', 'Position', [0 0 16 5.0], 'PaperUnits', 'inches', 'PaperPosition', [0 0 16 5.0], 'PaperSize', [16 5.0], 'Color', 'w');
titles = {sprintf('the change at fixed camera points (by ray), nm: %.1f rms', std(m.byray_nm)), ...
          sprintf('own cells less by ray, nm: %.3f rms, %.2f PV', r.cells_less_byray.rms_pm / 1e3, r.cells_less_byray.pv_pm / 1e3), ...
          sprintf('fit between rays less by ray, nm: %.3f rms, %.2f PV', r.fitted_less_byray.rms_pm / 1e3, r.fitted_less_byray.pv_pm / 1e3)};
vals = {m.byray_nm, m.cells_less_byray_nm, m.fitted_less_byray_nm};
for k = 1:3
    img = nan(m.N);  img(m.lin) = vals{k};
    ax = axes(fig, 'Units', 'normalized', 'Position', [0.045 + (k - 1) * 0.33, 0.12, 0.25, 0.72]);      % placed by hand: subplot's margins leave the maps small
    h = imagesc(ax, box(3):box(4), box(1):box(2), img(box(1):box(2), box(3):box(4)));
    set(h, 'AlphaData', isfinite(img(box(1):box(2), box(3):box(4))));
    axis(ax, 'image');  colormap(ax, jet);
    cb = colorbar(ax);  set(ax, 'Position', [0.045 + (k - 1) * 0.33, 0.12, 0.25, 0.72]);  cb.Position(1) = 0.045 + (k - 1) * 0.33 + 0.255;
    xlabel(ax, 'second index of the model''s array (cell)');  ylabel(ax, 'first index (cell)');
    title(ax, titles{k}, 'FontSize', 10);
end
annotation(fig, 'textbox', [0 0.93 1 0.07], 'String', name, 'EdgeColor', 'none', 'HorizontalAlignment', 'center', 'FontSize', 11, 'Interpreter', 'none');
print(fig, file, '-dpng', '-r140');  close(fig);
A; %#ok<VUNUS>
end

function layout_(G, file)
% both beams' chief rays and every element, from above (+x right, +y up)
fig = figure('Visible', 'off', 'Units', 'inches', 'Position', [0 0 13 8], 'PaperUnits', 'inches', 'PaperPosition', [0 0 13 8], 'PaperSize', [13 8], 'Color', 'w');
ax = axes(fig);  hold(ax, 'on');
colors = {[0.12 0.47 0.71], [0.17 0.63 0.17]};  names = {'test beam', 'reference beam'};  hs = gobjects(1, 2);
benches = {G.bt, G.br};  parts = struct('name', {}, 'at', {});
for q = 1:2
    b = benches{q};
    p = b.src_pos + b.zsource * b.src_dir;
    for k = 1:numel(b.E), p(:, end + 1) = b.E(k).vpt; end %#ok<AGROW>
    hs(q) = plot(ax, p(1, :), p(2, :), '-', 'Color', colors{q}, 'LineWidth', 1.4 - 0.4 * (q == 2));
    plot(ax, p(1, 1), p(2, 1), 'p', 'Color', colors{q}, 'MarkerFaceColor', colors{q}, 'MarkerSize', 10);
    for k = 1:numel(b.E)
        e = b.E(k);
        part = regexprep(e.name, '(flat|pow|txf|txb|refl)$', '');
        t = [-e.psi(2); e.psi(1)];  half = 40;
        plot(ax, e.vpt(1) + half * t(1) * [-1 1], e.vpt(2) + half * t(2) * [-1 1], 'k-', 'LineWidth', 1.6);
        if ~any(strcmp({parts.name}, part)), parts(end + 1) = struct('name', part, 'at', e.vpt(1:2)); end %#ok<AGROW>
    end
end
% each part's name once, on a leader, the names of parts close together set at different heights
[~, order] = sort(arrayfun(@(q) q.at(1), parts));
rise = [130 -130 230 -230 330];  done = zeros(2, 0);
for k = order
    q = parts(k);
    step = nnz(hypot(done(1, :) - q.at(1), done(2, :) - q.at(2)) < 300);       % parts already named close by
    done(:, end + 1) = q.at; %#ok<AGROW>
    dy = rise(mod(step, numel(rise)) + 1);
    plot(ax, q.at(1) * [1 1], q.at(2) + [sign(dy) * 45, dy - sign(dy) * 28], '-', 'Color', [0.55 0.55 0.55], 'LineWidth', 0.5);
    text(ax, q.at(1), q.at(2) + dy, q.name, 'FontSize', 9, 'HorizontalAlignment', 'center', 'BackgroundColor', 'w', 'Margin', 1);
end
axis(ax, 'equal');  grid(ax, 'on');  box(ax, 'on');
xlabel(ax, 'x on the table (mm)');  ylabel(ax, 'y on the table (mm)');
xl = xlim(ax);  yl = ylim(ax);  xlim(ax, xl + [-150 150]);  ylim(ax, yl + [-150 250]);
legend(ax, hs, names, 'Location', 'southwest');
title(ax, sprintf('%s: the bench from above (+x right, +y up); stars are the sources', G.P.name), 'Interpreter', 'none');
print(fig, file, '-dpng', '-r140');  close(fig);
end
