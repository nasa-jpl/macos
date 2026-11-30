function OUT = s1r_telescope(over)
%S1R_TELESCOPE  e2e6m round 3, stage 1: the 6 m unobscured visible telescope.
%
%   The `freeform_unobscured` template's design flow (sphere+Zernike
%   tilted folds) at the e2e6m parameter set: D = 6 m, 500 nm, an
%   arcminute-class field, and the campaign's three hard gates -- OTA f/#
%   in [12, 20], an 8 m DEPLOYED shroud diameter, and an UNOBSCURED train.
%
%     [1] all-sphere 0th-order layout (picked by s1r_layout_search)
%     [2] the Zernike (freeform) correction, in three steps:
%         the fold that leaves no astigmatism linear in field, each
%         mirror figured alone for a sharp axial image, one polish over
%         the field with the three mirrors together
%     [3] the true focal plane from a grid of field foci
%     [4] dense WFE-vs-field map + clearance + AOI + packaging
%     [5] exit pupil, save, and the RELOAD RAY-COUNT GATE
%     [6] figures: layout, field map, focal-plane curvature, shroud fit
%     [7] the design report
%
%   WHY A ROUND 3.  Round 1's stage 1 (../e2e6m/s1_telescope) solved the
%   three mirrors at once from the spheres (centre, inner field, full
%   field).  That solve spent optical power -- the corrected focal ratio
%   was whichever basin it fell into (f/8.6 to f/29 for M3 radii a few
%   percent apart), so the f/# gate could not be met and the design of
%   record stands at f/25.4 -- and since the design layer reads the
%   wavefront on the exit pupil it no longer converges (5.3 waves).
%   Figured one mirror at a time the departures do not move the first
%   order: the focal ratio is the base spheres', and the f/# gate is met
%   by the layout.  What the layout must then carry is no astigmatism
%   LINEAR in field, a condition on the fold angles (linear_astig_fold,
%   confocal_fold): the layout search ties M3's fold to it.
%
%   The products keep round 1's names (s1_telescope.in, s1_run.mat, ...)
%   in THIS directory, so round 1's later-stage runners can be pointed
%   here unchanged (s1r_later_stages).
%
%   METRIC TAG, stated once and quoted with every number in this stage:
%   RMS wavefront error at 500 nm, referenced to the exit pupil that
%   `add_pupil` emits (PropType=FarField), measured on the stage's own
%   fitted focal plane; "raw" keeps tilt, "-tilt" removes piston and
%   tip/tilt.  This is the TELESCOPE-ONLY configuration, anchored at the
%   TELESCOPE's best-focus exit pupil.  Once the S3 back end is attached,
%   ultimate performance moves to the CORONAGRAPH's exit pupil and these
%   numbers stay as this configuration's record.
%
%   APERTURES ARE OFF (rule 1 of the four aperture rules; see
%   e2e6m_params).  The clearance verdict comes from `check_clipping`,
%   which measures beam footprints directly and needs no emitted stops.
%
%   OUT = S1R_TELESCOPE()      run at the default parameter set
%   OUT = S1R_TELESCOPE(OVER)  ... with e2e6m_r3_params overrides
%
%   See also E2E6M_R3_PARAMS, S1R_LAYOUT_SEARCH, S1R_LATER_STAGES,
%   LINEAR_ASTIG_FOLD, CONFOCAL_FOLD, CONFOCAL_START, FREEFORM_UNOBSCURED,
%   E2E6M_SHROUD_FIG.

    arguments
        over struct = struct()
    end
    here = fileparts(mfilename('fullpath'));
    setup_(here);
    P = e2e6m_r3_params(over);
    if isempty(P.outdir), P.outdir = here; end
    tag = fullfile(P.outdir, 's1');

    L = {};
    t0 = tic;

    L = say_(L, '==================== e2e6m round 3, S1 -- the 6 m unobscured telescope');
    L = say_(L, 'D = %.2f m | lambda = %g nm | model %d | grid %d', ...
             P.D_m, P.lambda_m*1e9, P.model, P.gridn);
    L = say_(L, 'metric: RMS WFE @ %g nm, exit-pupil referenced (add_pupil FarField),', ...
             P.lambda_m*1e9);
    L = say_(L, '        on the stage''s fitted focal plane; raw keeps tilt, -tilt removes');
    L = say_(L, '        piston+tip/tilt.  TELESCOPE-ONLY config, anchored at the');
    L = say_(L, '        TELESCOPE best-focus exit pupil.');
    L = say_(L, 'gates : f/# in [%g %g] | shroud <= %.1f m (deployed, diameter-only)', ...
             P.fno_band, P.shroud_D_m);
    L = say_(L, '        | UNOBSCURED | DL <= %.3f waves | AOI spread < %g deg (preference)', ...
             P.dl_waves, P.aoi_limit);
    L = say_(L, 'apertures OFF (rule 1); clearance from check_clipping footprints');

    % ================= [1] the all-sphere 0th-order layout ================
    t = macos.design.Telescope('family','TMA', ...
            'aperture_diameter_m',P.D_m, 'model_size',P.model, ...
            'wavelength_m',P.lambda_m, 'grid_npts',P.gridn);
    t.set_base_sphere(true);
    nm = {'M1','M2','M3'};
    for k = 1:3
        args = {'radius_m',P.tel.R_m(k), 'tilt_deg',P.tel.tilt_deg(k)};
        if k < 3, args = [args {'spacing_after_m',P.tel.T_m(k)}]; %#ok<AGROW>
        else,     args = [args {'spacing_after','derive'}];       %#ok<AGROW>
        end
        if P.tel.convex(k), args = [args {'convex',true}]; end %#ok<AGROW>
        t.add_mirror(nm{k}, args{:});
    end
    t.add_focal_plane('FP');
    t.build();
    [~, ~, r0] = t.wavefront();  wfe0 = r0/P.lambda_m;    % exit pupil, piston and tilt out
    L = say_(L, '\n[1] all-sphere layout  R = [%.3f %.3f %.3f] m, T = [%.3f %.3f] m,', ...
             P.tel.R_m, P.tel.T_m);
    L = say_(L, '    tilt = [%.2f %.2f %.2f] deg -> uncorrected %.0f waves', ...
             P.tel.tilt_deg, wfe0);

    % ================= [2] the freeform correction ========================
    % Fields are 2-D, area-weighted about the y-z fold plane (sample
    % thx >= 0, weight thx > 0 twice) -- the design is mirror-symmetric
    % in x.
    amin = @(A) deg2rad(A/60);
    h  = P.tel.fov_arcmin;
    F1 = (h/2)*[1 0; 0 1; 0 -1; 1 1; 1 -1];
    F2 =  h   *[1 0; 0 1; 0 -1; 1 1; 1 -1];
    wt = @(Fam) [1, 1 + (Fam(:,1).' > 0)];
    lay  = struct('D',P.D_m, 'wavelength',P.lambda_m, 'R',P.tel.R_m, ...
                  'spacing',P.tel.T_m, 'tilt_deg',P.tel.tilt_deg, ...
                  'convex',P.tel.convex);
    copt = {'modes',P.tel.modes, 'type',P.tel.ztype, 'field_arcmin',h, ...
            'model_size',P.model, 'grid_npts',P.gridn, 'quiet',true};
    L = say_(L, '\n[2] Zernike (freeform) correction, waves RMS @ %g nm:', ...
             P.lambda_m*1e9);
    L = say_(L, '    modes (%s): %s', P.tel.ztype, mat2str(P.tel.modes));

    % [2a] THE FOLD.  A chain of mirrors that each image the axial point
    % sharply is left with astigmatism linear in field, set by the fold
    % angles and the magnifications alone; no freeform polish removes
    % it (it can only be traded for a tilted image).  The layout search
    % ties one fold to the first-order condition; here the engine
    % confirms it and takes out what the formula leaves.
    kf = P.tel.fold_solve;
    if ~isempty(kf)
        t_first = linear_astig_fold(lay, kf);
        [lay.tilt_deg(kf), fi] = confocal_fold(lay, kf, copt{:}, 'step_deg',0.1);
        L = say_(L, ['    M%d''s fold for no astigmatism linear in field: %.4f deg ' ...
                     '(first order %.4f, layout %.4f; %d engine reading(s))'], ...
                 kf, lay.tilt_deg(kf), t_first, P.tel.tilt_deg(kf), numel(fi.tilts));
    end

    % [2b] EACH MIRROR ALONE.  M1 for its focus, M2 for the intermediate
    % image, M3 for the final one: one mirror and one field per solve, a
    % sharp axial image, and each mirror's Zernike radius the zone its
    % own beams use.  The departures add no power: the first order stays
    % the base spheres'.
    [t, ci] = confocal_start(lay, copt{:});
    nE = numel(t.spec.elt);
    [~, ~, rc] = t.wavefront();  wfe_c = rc/P.lambda_m;   % exit pupil, piston and tilt out
    la = mean(ci.linear_astig_m)/P.lambda_m;
    L = say_(L, '    each mirror alone   : %.0f -> %.5f waves on axis', wfe0, wfe_c);
    L = say_(L, '    Zernike radius = the zone the beams use (m): %.4f %.4f %.4f', ci.lmon);
    L = say_(L, '    astigmatism linear in field left in the layout: %+.4f waves at %g''', la, h);

    % [2c] ONE POLISH over the field, the three mirrors together, each
    % field's image held where [2b] put it (the wavefront merit alone
    % leaves the image free to move over the detector).
    F = [F1; F2];  w = wt(F);
    r2 = t.optimize_freeform([1 2 3], 'modes',P.tel.modes, 'type',P.tel.ztype, ...
             'fields',amin(F), 'weights',w, 'max_iters',P.tel.iters);
    wv = r2.wfe_after(:).'/P.lambda_m;
    wfe_worst = max(wv);
    wfe_aw = sqrt(sum(w.*wv.^2)/sum(w));
    L = say_(L, '    field polish +-%g'' : worst %.4f -> %.4f, area-weighted %.4f -> %s', ...
             h, max(r2.wfe_before)/P.lambda_m, wfe_worst, wfe_aw, ...
             tern_(wfe_worst < P.dl_waves, 'DIFFRACTION-LIMITED', 'residual'));
    L = say_(L, '    image held at weight %.3g: plate scale %+.3f %%, chief ray turned %.3f deg', ...
             r2.beam_wt, 100*r2.plate_scale_change, r2.chief_turn_deg);
    cmax = arrayfun(@(k) 1e3*max(abs(t.spec.elt(k).freeform.coef)), 1:3);
    L = say_(L, '    largest departure coefficient (mm): %.4f %.4f %.4f', cmax);

    efl_corr = efl_(t, nE);
    L = say_(L, '    EFL after correction %.3f m -> f/%.2f (first order of the spheres: %.3f m)', ...
             efl_corr, efl_corr/P.D_m, efl_first_(lay));

    % ================= [3] the true focal plane ===========================
    span = min(0.25, P.tel.fov_arcmin/2);
    fa = t.align_focal_plane('grid',P.tel.fp_grid, 'span_arcmin',span);
    L = say_(L, '\n[3] fitted FP from a %dx%d field-foci grid: tilt %.3f deg,', ...
             P.tel.fp_grid, P.tel.fp_grid, fa.tilt_deg);
    L = say_(L, '    defocus removed %+.3f mm, field-curvature sag %+.1f to %+.1f um', ...
             fa.defocus_m*1e3, min(fa.sag_m)*1e6, max(fa.sag_m)*1e6);

    % ================= [4] field map + the packaging gates =================
    Fmap = macos.design.field_grid(P.tel.fov_arcmin, P.tel.map_n, 'units','arcmin');
    dmap = wfe_field_diag(t, Fmap, 'quiet',true);
    scan = struct('fields', Fmap*180*60/pi, 'wfe', dmap.rms_raw(:));
    rep  = t.check_clipping('noload',true,'quiet',true);
    clear_ok = all([rep.ok]);
    pk  = packaging_report(t,'quiet',true);
    ao  = aoi_report(t,'quiet',true);
    efl = efl_(t, nE);  fno = efl/P.D_m;
    L = say_(L, '\n[4] first order + packaging');
    L = say_(L, '    EFL %.3f m -> f/%.2f  [%s]', efl, fno, ...
             gate_(fno >= P.fno_band(1) && fno <= P.fno_band(2)));
    L = say_(L, '    shroud %.3f m diameter (%.3f x D), train %.2f m  [%s]', ...
             2*pk.shroud_radius_m, pk.shroud_over_D, pk.length_m, ...
             gate_(2*pk.shroud_radius_m <= P.shroud_D_m));
    L = say_(L, '    clearance %d/%d bodies clear  [%s]', ...
             sum([rep.ok]), numel(rep), gate_(clear_ok));
    % The clearance check sizes a body by its own beam footprint, and a
    % detector's is its image, microns across: it cannot say whether the
    % detector itself fits beside the beams.  Give it its real size, the
    % half-diagonal of the design field at this focal length.
    kfp = find(strcmp({rep.kind}, 'FocalPlane'), 1, 'last');
    det_half = sqrt(2)*deg2rad(P.tel.fov_arcmin/60)*efl;
    det_gap  = rep(kfp).clearance - det_half;
    det_ok   = det_gap >= P.tel.fp_clear_m;
    L = say_(L, ['    detector: nearest foreign ray %.3f m from the image, half-diagonal ' ...
                 '%.3f m -> %.3f m clear (floor %.3f)  [%s]'], ...
             rep(kfp).clearance, det_half, det_gap, P.tel.fp_clear_m, gate_(det_ok));
    L = say_(L, '    dense %dx%d map over +-%g'': raw max %.4f, -tilt max %.4f waves  [%s]', ...
             P.tel.map_n, P.tel.map_n, P.tel.fov_arcmin, ...
             max(dmap.rms_raw), max(dmap.rms_tilt), ...
             gate_(max(dmap.rms_tilt) < P.dl_waves));
    L = say_(L, '    AOI spread per mirror: %s deg (preference < %g)', ...
             sprintf('%.1f ', [ao.aoi_spread_deg]), P.aoi_limit);
    rr = pairs_({t.spec.elt.name}, max([pk.elts.r_body],[pk.elts.r_beam]));
    L = say_(L, '    per-element radial extent (m): %s', ...
             sprintf('%s %.3f   ', rr{:}));

    % ================= [5] exit pupil, save, RELOAD GATE ===================
    t.add_pupil(numel(t.spec.elt));           % EP emits PropType=FarField
    rxfile  = [tag '_telescope.in'];
    matfile = [tag '_telescope.mat'];
    % Declare an aperture on the PRIMARY only (aperture rule 1: this
    % design is solved apertures-off).  Without this the emitter's
    % fallback stamps a vertex-centred Circular stop at each mirror's
    % design-phase BODY radius -- ~3 m on M2 and M3, whose beam
    % footprints are ~0.2 m.  Nothing clips at 15x the beam, so no ray
    % and no number moves; but view_rx draws declared apertures, so the
    % layout figures showed primary-sized domes where the secondaries
    % are, and segment_rx carried the fiction downstream into
    % s2_segmented.in.  Apertures enter this campaign at S2 (the
    % segmentation, for the PM) and at S3 (aperture_full_field, for the
    % rest) -- not here.
    t.declare_apertures({'M1'});
    t.save(rxfile);  t.save_spec(matfile);
    gate = reload_gate_(rxfile, P.model);
    L = say_(L, '\n[5] saved s1_telescope.in (+ .mat)');
    L = say_(L, '    RELOAD GATE (rule 3): %d elements, %d/%d rays pass  [%s]', ...
             gate.nelt, gate.npass, gate.nray, gate_(gate.ok));
    if ~gate.ok
        L = say_(L, '    ** the saved deck does not reproduce the in-session model.');
    end
    t.build('', 'init', false);                % back to the session model

    % ================= [6] figures =========================================
    figs = struct();
    try
        f1 = t.view_field_map(scan,'kind','contour');
        figs.map = [tag '_wfe_field.png'];  saveas(f1, figs.map);  close(f1);
        f2 = t.view_orthoviews({'YZ','XZ'},'nrays',9);
        figs.layout = [tag '_layout.png'];  saveas(f2, figs.layout);  close(f2);
        fg = figure('Visible','off');
        contourf(fa.map.thx_arcmin, fa.map.thy_arcmin, fa.map.sag_m*1e6, ...
                 15, 'LineColor','none');
        axis equal tight; colormap(parula); cb = colorbar;
        cb.Label.String = 'focus sag from the fitted FP  [\mum]';
        xlabel('\theta_x  [arcmin]'); ylabel('\theta_y  [arcmin]');
        title(sprintf('field curvature (FP tilt %.3f\\circ)', fa.tilt_deg));
        figs.fpmap = [tag '_fpmap.png'];  saveas(fg, figs.fpmap);  close(fg);
        sh = e2e6m_shroud_fig(t, [tag '_shroud.png'], ...
                'shroud_D_m',P.shroud_D_m, ...
                'title', sprintf('%s round 3, S1 -- launch-shroud fit (deployed, diameter-only)', P.name));
        figs.shroud = sh.png;
        L = say_(L, '\n[6] figures: layout, WFE field map, FP curvature, shroud fit');
        L = say_(L, '    shroud figure measures %.3f m against the %.1f m gate  [%s]', ...
                 sh.shroud_D_m, sh.gate_D_m, gate_(sh.pass));
    catch ME
        L = say_(L, '\n[6] figures FAILED: %s', ME.message);
    end

    % ================= [7] the design report ================================
    rings = unique([0.25 0.5 P.tel.fov_arcmin]);
    rpt = design_report(t, 'rings_arcmin',rings, 'align',fa, ...
            'dl_waves',P.dl_waves, 'quiet',true, ...
            'file',[tag '_design_report.txt']);
    L = say_(L, '\n[7] design report -> s1_design_report.txt');

    L = say_(L, '\nS1 DONE in %.1f min', toc(t0)/60);
    txt = strjoin(L, newline);
    fid = fopen([tag '_report.txt'],'w');  fprintf(fid,'%s\n',txt);  fclose(fid);
    fprintf('%s\n', txt);

    OUT = struct('P',P, 'wfe0_waves',wfe0, 'layout',lay, 'confocal',ci, ...
                 'polish',r2, 'wfe_start_waves',wfe_c, ...
                 'wfe_worst_waves',wfe_worst, 'wfe_aw_waves',wfe_aw, ...
                 'detector',struct('half_diag_m',det_half, 'clear_m',det_gap, 'ok',det_ok), ...
                 'map',dmap, 'scan',scan, 'align',fa, 'clip',rep, ...
                 'pack',pk, 'aoi',ao, 'EFL_m',efl, 'fno',fno, ...
                 'reload',gate, 'figs',figs, 'report',rpt, 'text',txt, ...
                 'rx',rxfile, 'mat',matfile, 'when',datestr(now,31)); %#ok<TNOW1,DATST>
    save([tag '_run.mat'],'OUT');
end

% =========================================================================
function setup_(here)
    run(fullfile(here,'..','..','..','mmacos_setup.m'));
end

function L = say_(L, varargin)
%SAY_  Append one report line and echo it.  A plain local function (not
%   nested): this file calls run() on mmacos_setup, which a static
%   workspace would forbid.
    s = sprintf(varargin{:});
    L{end+1} = s;
    fprintf('%s\n', s);
end

function g = reload_gate_(rxfile, model)
%RELOAD_GATE_  Rule 3: a save is only good if the SAVED deck reproduces
%   the in-session model.  Load it standalone and count rays -- this is
%   what catches the realize_apertures frame defect instantly (a
%   tilted-fold deck with global-XY aperture centres loses every ray).
    macos.init(model);
    n = macos.load_rx(rxfile);
    s = macos.trace(n);
    r = macos.get_ray_info(s.nRays);
    np = nnz(logical(r.ok_pass) & logical(r.ok_trace));
    g = struct('nelt',n, 'npass',np, 'nray',s.nRays, 'ok', np > 0.9*s.nRays);
end

function E = efl_(t, fk)
    del = 0.1*pi/180/60;
    t.trace_at_field([0  del]);  s = macos.trace(fk);
    b1 = macos.get_ray_info(s.nRays);
    t.trace_at_field([0 -del]);        macos.trace(fk);
    b2 = macos.get_ray_info(s.nRays);
    t.trace_at_field([]);
    E = norm(b1.pos(:,1) - b2.pos(:,1))/(2*del);
end

function E = efl_first_(lay)
%EFL_FIRST_  First-order focal length of the base spheres (the paraxial
%   chain LINEAR_ASTIG_FOLD walks).
    [~, li] = linear_astig_fold(lay, numel(lay.R));
    E = li.efl_m;
end

function c = pairs_(names, vals)
    c = cell(1, 2*numel(names));
    c(1:2:end) = names;
    c(2:2:end) = num2cell(vals);
end

function s = gate_(ok), if ok, s = 'PASS'; else, s = 'FAIL'; end, end
function s = tern_(c,a,b), if c, s = a; else, s = b; end, end
