% freeform_unobscured.m  (mmacos/templates/10_telescopes/freeform_unobscured/)
% =====================================================================
%  SPHERE + ZERNIKE (freeform) UNOBSCURED TELESCOPE -- the visible-band
%  3+n front end (coronagraph + imager + spectrometer).
% =====================================================================
%  Dave 2026-07-06: the conic eccentric-pupil section approach
%  (../tma_unobscured) does not meet requirements -- its AOI-safe
%  sections are shroud-expensive and the conic/telecentric coupling
%  fights every repackaging move.  The SPHERE+ZERNIKE strategy
%  (../sz_tma, e5mono-derived) is the direction for 3+n mirrors:
%    * 0th-order layout = base SPHERES placed for packaging; the fold
%      TILTS unobscure the beam while M2 stays CLOSE to the source->M1
%      beam (the tilted-fold topology is the shroud-cheap alternative
%      the eccentric section can't reach);
%    * aberration correction = Zernike (freeform) departures on the
%      mirrors.
%  This example is the 3-mirror front end at 500 nm; the "+n" relay
%  mirrors (per-instrument coronagraph / imager / spectrometer feeds
%  off the shared field) are the roadmap stages that follow it.
%
%  HOW IT IS SOLVED (2026-11-28; the README has the measurements):
%    [1] ONE FOLD IS FOUND, NOT TYPED.  A chain of tilted mirrors has
%        astigmatism LINEAR in field, set by the fold angles and the
%        mirrors' magnifications.  The freeforms cannot remove it without
%        tilting the image by tens of degrees, so it is removed in the
%        layout: M2's fold is searched until it is gone (confocal_fold).
%    [2] THE START IS BUILT MIRROR BY MIRROR.  Each mirror is figured
%        ALONE for a sharp image of the axial point -- M1 for its focus,
%        M2 for the intermediate image, M3 for the final image
%        (confocal_start): seconds each, millimetre coefficients, each on
%        a normalization radius measured from its own beams.
%    [3] ONE POLISH OVER THE FIELD, all three mirrors together, with each
%        field's image held where it is.
%
%  Run AFTER building mmacos:
%    >> run('.../templates/10_telescopes/freeform_unobscured/freeform_unobscured.m')
% =====================================================================
addpath(fullfile(fileparts(mfilename('fullpath')), '..', '..', '..', 'src'));
addpath(fullfile(fileparts(mfilename('fullpath')), '..', '..', '..', 'design', 'src'));
exdir = fileparts(mfilename('fullpath'));  if isempty(exdir), exdir = pwd; end

% ====================  KNOBS  ========================================
D          = 8.0;        % aperture diameter (m)   -- e5mono heritage
LAM        = 0.5e-6;     % 500 nm center wavelength: VISIBLE telescope
MODEL      = 256;        % engine model size
GRIDN      = 41;         % circular ray-grid points (~1200 rays)
FOV_ARCMIN = 1.0;        % design HALF-field (arcmin); the visible
                         % diffraction limit is 35 nm RMS
DIFFRACTION_LIMIT = 0.071;

% --- 0th-order all-sphere layout (|radii| m, spacings m, fold tilts deg)
% M1 f/3.2 (slower than the centered j18's f/1.2 -- gentle AOI), convex
% M2 slows the cone to a real f/21 intermediate image between M2 and M3
% (the metrology-injection point), M3 reimages it 1:1 beside itself.
R    = [51.534, 8.871, 3.0];   % M1 concave, M2 CONVEX, M3 concave
TBET = [22.0,   28.0];         % M1->M2, M2->M3 along the folded chief
TILT = [-7.2,   7.06,  -4.0];  % fold about x.  M1: e5mono's.  M3: small,
                               % and turned so the fold found for M2
                               % brings M3 IN toward the axis (+4 or more
                               % sends it out: the envelope grows from
                               % 1.5 D to 2.0 D and beyond).  M2: a
                               % starting guess when FOLD_SOLVE = 2.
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
fprintf(' Freeform (sphere+Zernike) unobscured telescope | D=%.1f m | %g nm\n', ...
        D, LAM*1e9);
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
fprintf(['\n[2] all-sphere layout: real intermediate focus between M2 and ' ...
         'M3 (met injection);\n    uncorrected baseline %.0f waves @ %g nm\n' ...
         '    each mirror figured alone for a sharp axial image:\n'], wfe0, LAM*1e9);
[t, ci] = confocal_start(lay, copt{:});
nE = numel(t.spec.elt);
wfe_c = wf_waves(t, LAM);
la = mean(ci.linear_astig_m)/LAM;
fprintf('    confocal start: %.5f waves on axis; linear astigmatism %+.3f waves at %g''\n', ...
        wfe_c, la, FOV_ARCMIN);
if abs(la) > 0.25
    fprintf(['    ** %.1f waves of astigmatism linear in field is in the LAYOUT: the polish ' ...
             'below can only\n       trade it for a tilted image.  Set FOLD_SOLVE.\n'], abs(la));
end

%% -- [3] one polish over the field, the three mirrors together ---------
% Fields are 2-D area-weighted (mirror symmetry about the y-z fold plane:
% sample thx >= 0, weight thx > 0 twice).  Each mirror keeps the
% normalization radius [2] gave it.  Every field's image is HELD where the
% confocal start puts it (Telescope's default hold, at its own weight: the
% merit is taken about each field's own chief ray and by itself leaves the
% image free to move over the detector).
amin_ = @(A) deg2rad(A/60);
h  = FOV_ARCMIN;
F1 = (h/2)*[1 0; 0 1; 0 -1; 1 1; 1 -1];
F2 =  h   *[1 0; 0 1; 0 -1; 1 1; 1 -1];
Wt = @(Fam) [1, 1 + (Fam(:,1).' > 0)];
F = [F1; F2];  w = Wt(F);
fprintf('\n[3] field polish (waves RMS @ %g nm), three mirrors, %d fields:\n', LAM*1e9, 1+size(F,1));
r2 = t.optimize_freeform([1 2 3],'modes',MODES,'type',ZTYPE, ...
                         'fields',amin_(F),'weights',w,'max_iters',ITERS);
wfe   = r2.wfe_after(:).'/LAM;
wfe_f = max(wfe);  wfe_aw = sqrt(sum(w.*wfe.^2)/sum(w));
fprintf('    +-%g'': worst %.4f -> %.4f, area-wtd %.4f waves -> %s\n', ...
        FOV_ARCMIN, max(r2.wfe_before)/LAM, wfe_f, wfe_aw, ...
        ternary(wfe_f < DIFFRACTION_LIMIT,'DIFFRACTION-LIMITED','residual'));
fprintf('    image held at weight %.3g: plate scale %+.3f %%, chief ray turned %.3f deg\n', ...
        r2.beam_wt, 100*r2.plate_scale_change, r2.chief_turn_deg);
for k = 1:3
    ff = t.spec.elt(k).freeform;
    fprintf('    M%d departure: largest coefficient %.4f mm on a radius of %.4f m\n', ...
            k, 1e3*max(abs(ff.coef)), ff.lmon);
end

%% -- [3] the TRUE focal plane (grid of field foci) ---------------------
% 2x2 for prelim, 5x5 = final design (Dave 2026-07-06); the folded
% chain's FP is tilted wrt the chief.  Runs BEFORE add_pupil.
NGRID = 5;  SPAN = FOV_ARCMIN;
fa = t.align_focal_plane('grid',NGRID, 'span_arcmin',SPAN);
fprintf(['\n[3] true FP from %dx%d field foci (+center): tilt %.3f deg, ' ...
         'defocus removed %+.3f mm,\n    field-curvature sag %+.1f to ' ...
         '%+.1f um\n'], NGRID, NGRID, fa.tilt_deg, fa.defocus_m*1e3, ...
        min(fa.sag_m)*1e6, max(fa.sag_m)*1e6);

%% -- [4] field map + clearance ------------------------------------------
% NO apertures at this design stage (Dave 2026-07-06: run without
% apertures for the first design steps; add them once the design
% approaches its objectives).  This also sidesteps the
% realize_apertures frame bug on tilted-fold designs -- footprint
% centers measured in GLOBAL XY but emitted as LOCAL ApVec offsets, so
% the saved .in loses every ray on reload (sz_tma.in carries this
% latent; see Telescope.clear_realized_apertures).  The WFE field map
% comes straight from the field diagnostic instead.
Fmap = macos.design.field_grid(FOV_ARCMIN, 7, 'units','arcmin');
dmap = wfe_field_diag(t, Fmap, 'quiet',true);
scan = struct('fields', Fmap*180*60/pi, 'wfe', dmap.rms_raw(:));
rep = t.check_clipping('noload',true,'quiet',true);
fprintf('\n[4] clearance (bodies vs beams): %d/%d optics clear -> %s\n', ...
        sum([rep.ok]), numel(rep), ...
        ternary(all([rep.ok]),'UNOBSCURED','** OBSCURED **'));

%% -- [5] deliverables ---------------------------------------------------
t.add_pupil(numel(t.spec.elt));              % EP emits PropType=FarField
rxfile  = fullfile(exdir,'freeform_unobscured.in');
matfile = fullfile(exdir,'freeform_unobscured.mat');
t.save(rxfile);  t.save_spec(matfile);
fprintf('\n[5] saved: %s\n           + %s\n', rxfile, matfile);
% Standalone verification of the SAVE (the tma_centered_foldfp lesson:
% the in-session model can be healthy while the .in is not).
macos.init(256);
nv = macos.load_rx(rxfile);  sv = macos.trace(nv);
rv = macos.get_ray_info(sv.nRays);
np = nnz(logical(rv.ok_pass) & logical(rv.ok_trace));
fprintf('    standalone reload: %d elts, %d/%d rays pass -> %s\n', ...
        nv, np, sv.nRays, ternary(np > 0.9*sv.nRays,'VERIFIED','** BROKEN **'));
t.build('', 'init', false);                  % back to the session model
try
    f1 = t.view_field_map(scan,'kind','contour');
    saveas(f1, fullfile(exdir,'freeform_unobscured_wfe.png'));
    f2 = t.view_orthoviews({'YZ','XZ'},'nrays',9);
    saveas(f2, fullfile(exdir,'freeform_unobscured_layout.png'));
    fg = figure('Visible','off');
    contourf(fa.map.thx_arcmin, fa.map.thy_arcmin, fa.map.sag_m*1e6, ...
             15, 'LineColor','none');
    axis equal tight; colormap(parula); cb = colorbar;
    cb.Label.String = 'focus sag from fitted FP  [\mum]';
    xlabel('\theta_x  [arcmin]'); ylabel('\theta_y  [arcmin]');
    title(sprintf('field curvature (FP tilt %.3f\\circ)', fa.tilt_deg));
    saveas(fg, fullfile(exdir,'freeform_unobscured_fpmap.png')); close(fg);
    fprintf('    figures: wfe + layout + fpmap PNGs in the example dir\n');
catch ME, fprintf('    figures skipped (%s)\n', ME.message); end

%% -- [6] the design report ----------------------------------------------
fprintf('\n[6] design report:\n');
rpt = design_report(t, 'rings_arcmin',[0.25 0.5 1.0 1.4]*FOV_ARCMIN, ...
        'align',fa, ...
        'file',fullfile(exdir,'freeform_unobscured_report.txt'));  %#ok<NASGU>
fprintf('    report: freeform_unobscured_report.txt\n');

%% -- [7] roadmap (the "+n") ---------------------------------------------
fprintf(['\n[7] +n roadmap: relay mirrors feed each instrument a small ' ...
         'patch of the shared\n    field at the aligned FP -- coronagraph ' ...
         'at the FarField exit pupil, imager\n    and spectrometer ' ...
         'pickoffs; per-mirror AOI spread stays under the 15 deg\n    ' ...
         'polarization preference (see the report).  Next stages of this ' ...
         'example.\n']);

% ---- helpers --------------------------------------------------------
function w = wf_waves(t, lam)
%WF_WAVES  rms wavefront error (waves) of the design as it stands, read on
%   the exit pupil's reference sphere with piston and tilt removed
%   (Telescope.wavefront; NOT the focal plane, where the engine's path
%   differences are not the wavefront).
    [~, ~, r] = t.wavefront();  w = r / lam;
end
function s = ternary(c,a,b), if c, s = a; else, s = b; end, end
