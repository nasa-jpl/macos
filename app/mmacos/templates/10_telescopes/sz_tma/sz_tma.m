% sz_tma.m
% =====================================================================
%  SPHERE + ZERNIKE unobscured three-mirror telescope (e5mono-derived)
% =====================================================================
%  A wide-field design strategy where GEOMETRY and CORRECTION fully
%  decouple:
%    * 0th-order layout = three BASE SPHERES (Kc=0).  The sphere radii
%      set first-order power (f/#, EFL); the fold tilts unobscure the
%      beam and keep it compact.  No conics -> none of the conic/
%      telecentric coupling that bogs down a Korsch search.
%    * CORRECTION = Zernike departures on each mirror, optimized by
%      MACOS's native multi-field design optimizer (CALIB OptZern).
%      Because the departures are tiny sag perturbations they don't move
%      the chief-ray geometry, so once the layout meets packaging the
%      optimizer cannot break it.
%
%  GEOMETRY (M1, M2 lifted from e5mono; M3 designed to replace its lens
%  relay).  M2 is a CONVEX secondary that slows -- but does not reverse
%  -- the M1 cone, forming a real f/21 intermediate image ~25 m past M2.
%  M3 sits 3 m past that image (a real focus BETWEEN M2 and M3 -- the
%  metrology-injection point) and reimages it to a focal plane folded
%  out of the beam.
%
%  THE METHOD (Bauer/Schiesser/Rolland 2018 + e5mono): leave the
%  rotationally-invariant 3rd-order aberration UNCORRECTED in the
%  spheres, then optimize the Zernikes in an order that meets
%  intermediate objectives -- center first, then widen the field:
%    [2] S0  on-axis      -> diffraction-limit the center
%    [3] S1  to FOV/2     -> hold the inner field
%    [4] S2  to full FOV  -> hold the full field
%
%  Run interactively:  >> run('.../templates/10_telescopes/sz_tma/sz_tma.m')
%  (the design + figures land on disk; MATLAB stays open)
% =====================================================================

addpath(fullfile(fileparts(mfilename('fullpath')), '..', '..', '..', 'src'));
exdir = fileparts(mfilename('fullpath'));  if isempty(exdir), exdir = pwd; end

% ====================  KNOBS  ========================================
D          = 8.0;        % aperture diameter (m)  -- e5mono
LAM        = 1e-6;       % wavelength (m)         -- 1 um
MODEL      = 256;        % engine model size
GRIDN      = 41;         % circular ray-grid points (-> ~1300 rays)
FOV_ARCMIN = 2.0;        % design HALF-field (arcmin)
DIFFRACTION_LIMIT = 0.07;% "well-corrected" RMS WFE (waves)

% --- 0th-order all-sphere layout (|radii| m, spacings m, fold tilts deg)
R    = [51.534, 8.871, 3.0];   % M1 concave, M2 convex, M3 concave
TBET = [22.0,   28.0];         % M1->M2, M2->M3 along the folded chief ray
TILT = [-7.2,   8.46,  12.0];  % fold about x (M1/M2 reproduce e5mono)

% --- correction: e5mono's BornWolf Zernike set (piston dropped) ------
MODES = [3 4 5 9 10 11 12 13 19 20 21 22 23 24 25];
ZTYPE = 'BornWolf';
ITERS = 200;
% =====================================================================

fprintf('====================================================================\n');
fprintf(' Sphere+Zernike unobscured TMA | D=%.1f m | lambda=%.2g um | e5mono-derived\n', D, LAM*1e6);
fprintf('====================================================================\n');

%% -- build the all-sphere 0th-order layout ---------------------------
sz = macos.design.Telescope('family','TMA','aperture_diameter_m',D, ...
        'model_size',MODEL,'wavelength_m',LAM,'grid_npts',GRIDN);
sz.set_base_sphere(true);                            % hold base spheres (Kc=0)
sz.add_mirror('M1','radius_m',R(1),'spacing_after_m',TBET(1),'tilt_deg',TILT(1));
sz.add_mirror('M2','radius_m',R(2),'spacing_after_m',TBET(2),'tilt_deg',TILT(2),'convex',true);
sz.add_mirror('M3','radius_m',R(3),'spacing_after','derive', 'tilt_deg',TILT(3));
sz.add_focal_plane('FP');
sz.build();  sz.describe();
nE = numel(sz.spec.elt);
d  = sz.spec.derived;
fprintf('\n  layout: EFL=%.1f m (f/%.1f), intermediate focus ~%.0f m past M2,\n', ...
        d.EFL, d.fnum, TBET(2)-R(3));
fprintf('          M2->M3 = %.0f m leaves a real focus between M2 and M3 (met injection)\n', TBET(2));

%% -- [1] all-sphere baseline (uncorrected) ---------------------------
wfe0 = wf_waves(sz, LAM);
fprintf('\n[1] all-sphere baseline (Kc=0, no Zernikes): RMS WFE = %.0f waves (uncorrected)\n', wfe0);

%% -- [2] S0 -- on-axis: diffraction-limit the center -----------------
% WHERE THE IMAGE BELONGS (2026-11-27).  The wavefront merit is taken on the
% exit pupil's sphere about each field's OWN chief ray, so by itself it
% leaves the image free to move over the detector.  From an all-sphere
% start (a spot of 180 mm rms) the solve then steered the beam away -- 5 m
% across the detector and 62 deg off its normal on sz_tma -- and lost whole
% fields.  Each field's image is therefore HELD where the all-sphere
% layout's chief ray puts it: CALIB's image-position rows
% ('beam_pos_fov'), one target per field, the on-axis field first.
% (Holding the chief ray's DIRECTION instead asks every field for the
% same direction, a telecentric image, and the field stages get worse.)
amin_ = @(A) deg2rad(A/60);                           % arcmin -> rad
h  = FOV_ARCMIN;
F1 = (h/2)*[1 0; 0 1; 0 -1; 1 1; 1 -1];               % inner ring (~h/2)
F2 =  h   *[1 0; 0 1; 0 -1; 1 1; 1 -1];               % outer ring (~h = FOV)
Wt = @(Fam) [1, 1 + (Fam(:,1).' > 0)];                % on-axis 1; thx=0 ->1; thx>0 ->2
TGT = sz.image_points([0 0; amin_([F1; F2])]);    % 3 x 11: on-axis, F1, F2
r0 = sz.optimize_freeform([1 2 3],'modes',MODES,'type',ZTYPE,'fields_arcmin',[],'max_iters',ITERS, ...
                          'beam_pos_fov',TGT(:,1));
wfe_c = r0.wfe_after/LAM;
fprintf('[2] S0 center      : %.0f -> %.4f waves -> %s\n', r0.wfe_before/LAM, wfe_c, ...
        ternary(wfe_c<DIFFRACTION_LIMIT,'DIFFRACTION-LIMITED','residual'));

% 2-D field samples spanning +-FOV in X AND Y at the FP.  The system is
% mirror-symmetric about the y-z (fold) plane, so we sample thx>=0 only and
% AREA-WEIGHT each thx>0 point x2 (it stands for its +-thx mirror image) --
% a true area-weighted merit over the square FOV without doubling the traces.
% (the field sets F1, F2 and their weights are defined above, with the
% image-position targets)

%% -- [3] S1 -- hold the inner 2-D field (area-weighted) --------------
r1 = sz.optimize_freeform([1 2 3],'modes',MODES,'type',ZTYPE, ...
                          'fields',amin_(F1),'weights',Wt(F1),'max_iters',ITERS, ...
                          'beam_pos_fov',TGT(:,1:1+size(F1,1)));
fprintf('[3] S1 inner 2-D    : worst %.3f -> %.4f waves\n', ...
        max(r1.wfe_before)/LAM, max(r1.wfe_after)/LAM);

%% -- [4] S2 -- hold the full +-FOV 2-D field (X and Y) ---------------
F = [F1; F2];  w = Wt(F);
r2 = sz.optimize_freeform([1 2 3],'modes',MODES,'type',ZTYPE, ...
                          'fields',amin_(F),'weights',w,'max_iters',ITERS, ...
                          'beam_pos_fov',TGT);
wfe   = r2.wfe_after(:).'/LAM;                         % per-field, waves
wfe_f = max(wfe);                                      % worst field
wfe_aw = sqrt(sum(w.*wfe.^2)/sum(w));                  % area-weighted RMS over FOV
fprintf('[4] S2 full 2-D +-%g'' : worst %.4f, area-wtd %.4f waves -> %s\n', ...
        FOV_ARCMIN, wfe_f, wfe_aw, ...
        ternary(wfe_f<DIFFRACTION_LIMIT,'DIFFRACTION-LIMITED','residual'));

%% -- [5] field scan: WFE map + clear apertures -----------------------
fprintf('\n[5] field scan over +-%g'' -> WFE map + apertures\n', FOV_ARCMIN);
scan = sz.realize_apertures('fields', ...
        macos.design.field_grid(FOV_ARCMIN,7,'units','arcmin'), ...
        'margin',0.05,'quiet',true);

%% -- [6] verify UNOBSCURED (+ FP out of beam) ------------------------
rep = sz.check_clipping('noload',true,'quiet',true);
fprintf('[6] clearance: %d/%d optics clear -> %s\n', sum([rep.ok]), numel(rep), ...
        ternary(all([rep.ok]),'UNOBSCURED','** OBSCURED (see check_clipping)'));

%% -- [7] exit pupil + save deliverable -------------------------------
sz.add_pupil(numel(sz.spec.elt));
rxfile  = fullfile(exdir,'sz_tma.in');
matfile = fullfile(exdir,'sz_tma.mat');
sz.save(rxfile);  sz.save_spec(matfile);
fprintf('[7] saved: %s\n           + %s\n', rxfile, matfile);

%% -- [8] design-report figures --------------------------------------
try
    f1 = sz.view_field_map(scan,'kind','contour');
    p1 = fullfile(exdir,'sz_tma_wfe.png');  saveas(f1,p1);
    fprintf('[8] WFE field map: %s\n', p1);
catch ME, fprintf('[8] WFE map skipped (%s)\n', ME.message); end
try
    f2 = sz.view_orthoviews({'YZ','XZ'},'nrays',9);
    p2 = fullfile(exdir,'sz_tma_layout.png');  saveas(f2,p2);
    fprintf('    orthographic layout: %s\n', p2);
catch ME, fprintf('    layout skipped (%s)\n', ME.message); end

%% -- summary ---------------------------------------------------------
fprintf('\n--------------------------------------------------------------------\n');
fprintf(' D=%.1f m | f/%.1f | %d spheres + Zernike departures (%d modes/mirror)\n', ...
        D, d.fnum, 3, numel(MODES));
fprintf(' RMS WFE: baseline %.0f -> center %.4f -> 2-D +-%g'' worst %.4f / area-wtd %.4f waves\n', ...
        wfe0, wfe_c, FOV_ARCMIN, wfe_f, wfe_aw);
fprintf(' real intermediate focus between M2 and M3 (metrology injection); FP out of beam\n');
fprintf('====================================================================\n');

% ---- helpers --------------------------------------------------------
function w = wf_waves(t, lam)
%WF_WAVES  rms wavefront error (waves) of the design as it stands, read on
%   the exit pupil's reference sphere with piston and tilt removed
%   (Telescope.wavefront; NOT the focal plane, where the engine's path
%   differences are not the wavefront).
    [~, ~, r] = t.wavefront();  w = r / lam;
end
function s = ternary(c,a,b), if c, s = a; else, s = b; end, end
