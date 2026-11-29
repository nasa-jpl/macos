% sz_tma.m  (mmacos/templates/10_telescopes/sz_tma/)
% =====================================================================
%  SPHERE + ZERNIKE unobscured three-mirror telescope (e5mono-derived)
% =====================================================================
%  A design strategy where GEOMETRY and CORRECTION decouple:
%    * 0th-order layout = three BASE SPHERES (Kc=0).  The sphere radii
%      set first-order power (f/#, EFL); the fold tilts unobscure the
%      beam and keep it compact.  No conics -> none of the conic/
%      telecentric coupling that bogs down a Korsch search.
%    * CORRECTION = Zernike departures on each mirror (CALIB OptZern
%      through Telescope.optimize_freeform).
%
%  GEOMETRY (M1, M2 lifted from e5mono; M3 designed to replace its lens
%  relay).  M2 is a CONVEX secondary that slows -- but does not reverse
%  -- the M1 cone, forming a real f/21 intermediate image 25 m past M2
%  (the metrology-injection point).  M3 sits its own radius past that
%  image and reimages it 1:1 to a focal plane beside the intermediate
%  image.
%
%  HOW IT IS SOLVED (2026-11-29; the method is freeform_unobscured's,
%  and the README has the measurements):
%    [1] ONE FOLD IS FOUND, NOT TYPED.  A chain of tilted mirrors has
%        astigmatism LINEAR in field, set by the fold angles; the
%        freeforms cannot remove it without tilting the image, so M2's
%        fold is searched until it is gone (confocal_fold).
%    [2] THE START IS BUILT MIRROR BY MIRROR: each mirror figured ALONE
%        for a sharp image of the axial point (confocal_start).
%    [3] ONE POLISH OVER THE FIELD, the three mirrors together, each
%        field's image held where it is.
%  What is left after that is field curvature and astigmatism quadratic
%  in field, and M3's RADIUS sets both: 3 m leaves 0.12 waves at 2',
%  6 m leaves 0.035 (the README's table).  The radius is a layout knob.
%
%  Run interactively:  >> run('.../templates/10_telescopes/sz_tma/sz_tma.m')
%  (the design + figures land on disk; MATLAB stays open)
% =====================================================================

addpath(fullfile(fileparts(mfilename('fullpath')), '..', '..', '..', 'src'));
addpath(fullfile(fileparts(mfilename('fullpath')), '..', '..', '..', 'design', 'src'));
exdir = fileparts(mfilename('fullpath'));  if isempty(exdir), exdir = pwd; end

% ====================  KNOBS  ========================================
D          = 8.0;        % aperture diameter (m)  -- e5mono
LAM        = 1e-6;       % wavelength (m)         -- 1 um
MODEL      = 256;        % engine model size
GRIDN      = 41;         % circular ray-grid points (~1200 rays)
FOV_ARCMIN = 2.0;        % design HALF-field (arcmin)
DIFFRACTION_LIMIT = 0.07;% "well-corrected" RMS WFE (waves)

% --- 0th-order all-sphere layout (|radii| m, spacings m, fold tilts deg)
R3   = 6.0;                    % M3's radius: THE FIELD KNOB.  Longer =
                               % flatter field and a longer train
                               % (3 m: 0.12 waves at 2'; 4.5 m: 0.062;
                               % 6 m: 0.035)
R    = [51.534, 8.871, R3];    % M1 concave, M2 CONVEX, M3 concave
TBET = [22.0,   25.0 + R3];    % M1->M2; M2->M3 = the intermediate image
                               % (25 m past M2) + M3's radius, so M3
                               % images it 1:1
TILT = [-7.2,   7.06,  -4.0];  % fold about x.  M1: e5mono's.  M3: small,
                               % and turned so M3 comes IN beside M1.
                               % M2: a starting guess when FOLD_SOLVE = 2
FOLD_SOLVE = 2;                % the mirror whose fold is found for no
                               % linear astigmatism ([] = keep TILT as
                               % typed, and see what [2] reports)

% --- correction: e5mono's BornWolf Zernike set (piston dropped) = every
% term even across the fold plane, through radial order 6
MODES = [3 4 5 9 10 11 12 13 19 20 21 22 23 24 25];
ZTYPE = 'BornWolf';
ITERS = 200;
% =====================================================================

fprintf('====================================================================\n');
fprintf(' Sphere+Zernike unobscured TMA | D=%.1f m | lambda=%.2g um | e5mono-derived\n', D, LAM*1e6);
fprintf('====================================================================\n');
lay = struct('D',D, 'wavelength',LAM, 'R',R, 'spacing',TBET, 'tilt_deg',TILT, ...
             'convex',[false true false]);
copt = {'modes',MODES, 'type',ZTYPE, 'field_arcmin',FOV_ARCMIN, ...
        'model_size',MODEL, 'grid_npts',GRIDN};

%% -- [1] the fold that leaves no linear astigmatism --------------------
if ~isempty(FOLD_SOLVE)
    fprintf('\n[1] M%d''s fold for no astigmatism linear in field:\n', FOLD_SOLVE);
    [lay.tilt_deg(FOLD_SOLVE), fi] = confocal_fold(lay, FOLD_SOLVE, copt{:});
    fprintf('    -> fold tilts [%.2f  %.4f  %.2f] deg (%d confocal starts)\n', ...
            lay.tilt_deg, numel(fi.tilts));
else
    fprintf('\n[1] fold tilts as typed: [%.2f  %.4f  %.2f] deg\n', lay.tilt_deg);
end
TILT = lay.tilt_deg;

%% -- [2] the all-sphere layout, then each mirror figured alone ----------
t0 = macos.design.Telescope('family','TMA','aperture_diameter_m',D, ...
        'model_size',MODEL,'wavelength_m',LAM,'grid_npts',GRIDN);
t0.set_base_sphere(true);                    % hold base spheres (Kc=0)
t0.add_mirror('M1','radius_m',R(1),'spacing_after_m',TBET(1),'tilt_deg',TILT(1));
t0.add_mirror('M2','radius_m',R(2),'spacing_after_m',TBET(2),'tilt_deg',TILT(2), ...
              'convex',true);
t0.add_mirror('M3','radius_m',R(3),'spacing_after','derive','tilt_deg',TILT(3));
t0.add_focal_plane('FP');
t0.build();
wfe0 = wf_waves(t0, LAM);
fprintf(['\n[2] all-sphere baseline (Kc=0, no Zernikes): RMS WFE = %.0f waves ' ...
         '(uncorrected)\n    each mirror figured alone for a sharp axial image:\n'], wfe0);
[sz, ci] = confocal_start(lay, copt{:});
wfe_c = wf_waves(sz, LAM);
la = mean(ci.linear_astig_m)/LAM;
fprintf('    confocal start: %.5f waves on axis; linear astigmatism %+.3f waves at %g''\n', ...
        wfe_c, la, FOV_ARCMIN);
if abs(la) > 0.25
    fprintf(['    ** %.1f waves of astigmatism linear in field is in the LAYOUT: the polish ' ...
             'below can only\n       trade it for a tilted image.  Set FOLD_SOLVE.\n'], abs(la));
end

%% -- [3] one polish over the field, the three mirrors together ---------
% 2-D field samples spanning +-FOV in X AND Y.  The system is
% mirror-symmetric about the y-z (fold) plane, so thx >= 0 only is
% sampled and each thx > 0 point is weighted twice (it stands for its
% mirror image): an area-weighted merit over the square field.  Each
% mirror keeps the normalization radius [2] gave it, and every field's
% image is HELD where the confocal start puts it (Telescope's default
% hold: the wavefront merit is taken about each field's own chief ray and
% by itself leaves the image free to move over the detector).
amin_ = @(A) deg2rad(A/60);                           % arcmin -> rad
h  = FOV_ARCMIN;
F1 = (h/2)*[1 0; 0 1; 0 -1; 1 1; 1 -1];               % inner ring (h/2)
F2 =  h   *[1 0; 0 1; 0 -1; 1 1; 1 -1];               % outer ring (h)
Wt = @(Fam) [1, 1 + (Fam(:,1).' > 0)];                % on-axis 1; thx=0 ->1; thx>0 ->2
F = [F1; F2];  w = Wt(F);
fprintf('\n[3] field polish (waves RMS @ %g um), three mirrors, %d fields:\n', LAM*1e6, 1+size(F,1));
r2 = sz.optimize_freeform([1 2 3],'modes',MODES,'type',ZTYPE, ...
                          'fields',amin_(F),'weights',w,'max_iters',ITERS);
wfe   = r2.wfe_after(:).'/LAM;                         % per-field, waves
wfe_f = max(wfe);                                      % worst field
wfe_aw = sqrt(sum(w.*wfe.^2)/sum(w));                  % area-weighted RMS over the field
fprintf('    +-%g'': worst %.4f -> %.4f, area-wtd %.4f waves -> %s\n', ...
        FOV_ARCMIN, max(r2.wfe_before)/LAM, wfe_f, wfe_aw, ...
        ternary(wfe_f<DIFFRACTION_LIMIT,'DIFFRACTION-LIMITED','residual'));
fprintf('    image held at weight %.3g: plate scale %+.3f %%, chief ray turned %.3f deg\n', ...
        r2.beam_wt, 100*r2.plate_scale_change, r2.chief_turn_deg);
for k = 1:3
    ff = sz.spec.elt(k).freeform;
    fprintf('    M%d departure: largest coefficient %.4f mm on a radius of %.4f m\n', ...
            k, 1e3*max(abs(ff.coef)), ff.lmon);
end

%% -- [4] the detector, fitted to the field's foci ----------------------
fa = sz.align_focal_plane('grid',5, 'span_arcmin',FOV_ARCMIN);
fprintf(['\n[4] detector fitted to 5x5 field foci (+center): tilt %.3f deg to the chief ray,\n' ...
         '    defocus removed %+.3f mm, field-curvature sag %+.1f to %+.1f um\n'], ...
        fa.tilt_deg, fa.defocus_m*1e3, min(fa.sag_m)*1e6, max(fa.sag_m)*1e6);

%% -- [5] the wavefront by field: RMS and peak-to-valley -----------------
P = h*[0 0; 0.5 0; 0 0.5; 0 -0.5; 1 0; 0 1; 0 -1; 1 1; 1 -1];
fprintf(['\n[5] wavefront on the exit pupil''s sphere, piston and tilt fitted out ' ...
         '(waves @ %g um):\n      field (arcmin)      RMS      PV\n'], LAM*1e6);
for j = 1:size(P,1)
    [rj, pj] = rms_pv(sz, amin_(P(j,:)), LAM);
    fprintf('     (%+5.2f, %+5.2f)   %6.3f  %6.3f\n', P(j,1), P(j,2), rj, pj);
end

%% -- [6] the layout, drawn before any aperture is set -------------------
% (2026-11-29: the layout viewer misplaces the outline of a mirror that
% carries a realized aperture, by meters; the rays are right.  Until that
% is fixed the picture is taken here.)
try
    f2 = sz.view_orthoviews({'YZ','XZ'},'nrays',9);
    p2 = fullfile(exdir,'sz_tma_layout.png');  saveas(f2,p2);
    fprintf('\n[6] orthographic layout: %s\n', p2);
catch ME, fprintf('\n[6] layout skipped (%s)\n', ME.message); end

%% -- [7] field scan (WFE map + clear apertures), then clearance --------
fprintf('\n[7] field scan over +-%g'' -> WFE map + apertures\n', FOV_ARCMIN);
scan = sz.realize_apertures('fields', ...
        macos.design.field_grid(FOV_ARCMIN,7,'units','arcmin'), ...
        'margin',0.05,'quiet',true);
rep = sz.check_clipping('noload',true,'quiet',true);
fprintf('    clearance: %d/%d optics clear -> %s\n', sum([rep.ok]), numel(rep), ...
        ternary(all([rep.ok]),'UNOBSCURED','** OBSCURED (see check_clipping)'));

%% -- [8] exit pupil + save deliverable, checked on reload ---------------
sz.add_pupil(numel(sz.spec.elt));
rxfile  = fullfile(exdir,'sz_tma.in');
matfile = fullfile(exdir,'sz_tma.mat');
sz.save(rxfile);  sz.save_spec(matfile);
fprintf('\n[8] saved: %s\n           + %s\n', rxfile, matfile);
% the saved deck, loaded on its own (the session's model can be healthy
% while the file is not)
macos.init(MODEL);
nv = macos.load_rx(rxfile);  sv = macos.trace(nv);
rv = macos.get_ray_info(sv.nRays);
np = nnz(logical(rv.ok_pass) & logical(rv.ok_trace));
fprintf('    standalone reload: %d elts, %d/%d rays pass -> %s\n', ...
        nv, np, sv.nRays, ternary(np > 0.9*sv.nRays,'VERIFIED','** BROKEN **'));
sz.build('', 'init', false);                 % back to the session model

%% -- [9] the WFE field map ----------------------------------------------
try
    f1 = sz.view_field_map(scan,'kind','contour');
    p1 = fullfile(exdir,'sz_tma_wfe.png');  saveas(f1,p1);
    fprintf('\n[9] WFE field map: %s\n', p1);
catch ME, fprintf('\n[9] WFE map skipped (%s)\n', ME.message); end

%% -- [10] the design report (first order, field, focal plane, packaging)
fprintf('\n[10] design report:\n');
rpt = design_report(sz, 'rings_arcmin',[0.25 0.5 1.0 1.4]*FOV_ARCMIN, ...
        'align',fa, 'file',fullfile(exdir,'sz_tma_report.txt'));  %#ok<NASGU>
fprintf('    report: sz_tma_report.txt\n');

% ---- helpers --------------------------------------------------------
function w = wf_waves(t, lam)
%WF_WAVES  rms wavefront error (waves) of the design as it stands, read on
%   the exit pupil's reference sphere with piston and tilt removed
%   (Telescope.wavefront; NOT the focal plane, where the engine's path
%   differences are not the wavefront).
    [~, ~, r] = t.wavefront();  w = r / lam;
end
function [r, pv] = rms_pv(t, f, lam)
%RMS_PV  rms and peak-to-valley (waves) of the wavefront at field offset F
%   (rad), piston and tilt fitted out over the rays.
    [W, M] = t.wavefront('field', f);
    m = logical(M) & isfinite(W);
    [iy, ix] = find(m);
    A = [ones(nnz(m),1), ix - mean(ix), iy - mean(iy)];
    e = W(m) - A*(A\W(m));
    r = std(e,1)/lam;  pv = (max(e) - min(e))/lam;
end
function s = ternary(c,a,b), if c, s = a; else, s = b; end, end
