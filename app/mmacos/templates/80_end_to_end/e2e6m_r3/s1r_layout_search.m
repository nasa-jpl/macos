function OUT = s1r_layout_search(opts)
%S1R_LAYOUT_SEARCH  Pick the 6 m unobscured 0th-order layout for e2e6m, round 3.
%
%   The e2e6m front end is a sphere+Zernike (freeform) unobscured
%   telescope -- the `freeform_unobscured` template's topology: three
%   base SPHERES placed for packaging, fold TILTS doing the
%   unobscuration, all correction living in Zernike departures that do
%   not move the first order.  The template's committed instance is
%   D = 8 m; this search picks the 0th-order layout for OUR instrument
%   against the campaign's three hard numbers:
%
%     f/# at the FP     in [12, 20]   (Dave 2026-08-24, the OTA band;
%                                      the pick is kept `fno_margin`
%                                      inside it)
%     shroud diameter   <= 8 m        (deployed, diameter-only:
%                                      packaging_report's radial extent
%                                      about the incoming-beam axis)
%     clearance         UNOBSCURED    (check_clipping: every body clear
%                                      of every foreign beam)
%
%   and reports the coronagraph AOI preference (< 15 deg spread per
%   mirror) as a soft score, since it trades directly against
%   compactness.
%
%   ONE FOLD IS TIED (2026-11-29).  A chain of mirrors that each image
%   the axial point sharply is left with astigmatism LINEAR in field,
%   set by the fold angles and the magnifications alone, and no freeform
%   polish removes it.  So the three folds are not three free packaging
%   knobs: two are swept and the third is the one that cancels the
%   linear term (LINEAR_ASTIG_FOLD, first order, no trace).  Round 1's
%   search (../e2e6m/s1_layout_search, 2026-08-24) swept all three; its
%   pick carried 1.24 waves of linear astigmatism over the 0.35' field.
%
%   TWO STAGES, because base spheres blur the beams after M2.
%     1  Every candidate on its base spheres: f/# (the first order, which
%        the mirror-by-mirror solve keeps), the radial extent of M1 and
%        M2, AOI spread, and M2's clearance.  M3 and the detector are NOT
%        judged here, for clearance or for the shroud: behind two
%        uncorrected spheres the beam at M3 and at the image is a blur
%        tens of centimetres wide, and the checks read that blur as the
%        body (measured: 7.72 m of shroud on spheres, 7.32 m figured).
%     2  The stage-1 survivors (up to `confirm`) are figured mirror by
%        mirror (CONFOCAL_START) and every body is judged on the sharp
%        beams, each clear of every foreign beam by `clear_m`.
%        The winner is the tightest shroud; among equals (the shroud is
%        set by M1's and M2's folds alone) the widest clearance.
%        The detector is given its real size there -- the half-diagonal
%        of the design field -- because the check sizes a body by its own
%        beam footprint, and a detector's is its image, microns across.
%
%   Why this designer and not the brief's offset_imager: the field-offset
%   form has an APERTURE CEILING.  Enumerating every first-order root of
%   that three-mirror chain at EPD 6 m (bisection, not the template's
%   Newton, so no root is missed) over L1 6-18 m, |R1|/L1 1.9-3.2,
%   L3/L1 0.2-2.0 and F/12-20 under EFL-exact + Petzval = 0: the compact
%   real-focus roots all have |R2| = 2.6-7 m, while unobscuration needs
%   >= ~8 deg of offset, which walks the beam 1.7+ m at M2 -- off the
%   edge of the sphere, so the offset box does not trace at all before
%   decenters open at S4.  (And the rodgers3 form itself has the
%   marginal ray at 2.837 entrance RADII on M3, i.e. a 17 m M3 at any
%   form-true 6 m scaling.)  Ratified by Dave 2026-08-24.
%
%   APERTURES ARE OFF throughout (Dave's 2026-07-06 doctrine).
%   Apertures enter the arc later, via the S2 segmentation machinery for
%   the PM and aperture_full_field for the rest of the train.
%
%   OUT = S1R_LAYOUT_SEARCH() runs the default search (about 15 minutes)
%   and writes s1r_layout_search.txt + .mat beside this file.  The winner
%   is typed into e2e6m_r3_params (P.tel) by hand: a layout is a decision.
%
%   See also LINEAR_ASTIG_FOLD, CONFOCAL_START, FREEFORM_UNOBSCURED,
%   PACKAGING_REPORT, AOI_REPORT, macos.design.Telescope/check_clipping.

    arguments
        opts.D_m        (1,1) double = 6.0
        opts.lambda_m   (1,1) double = 500e-9
        opts.fno_band   (1,2) double = [12 20]
        opts.shroud_D_m (1,1) double = 8.0
        opts.model      (1,1) double = 256
        opts.gridn      (1,1) double = 21
        opts.R1_m       (1,:) double = 38.4               % f/3.2 primary
        opts.T1_m       (1,:) double = 17.5               % M2 near the prime focus: a small M2
        opts.R2_m       (1,:) double = 3.8
        opts.T2_m       (1,:) double = [14.0 14.5 15.0]
        opts.R3_m       (1,:) double = [3.0 3.5 4.0]
        opts.tilt1_deg  (1,:) double = [-5.6 -5.8]        % M1's fold (swept).  At -5.4
                                                          % M2 stands 0.043 m from the
                                                          % entry beam, inside clear_m
        opts.tilt2_deg  (1,:) double = [5.5 5.7 5.9 6.1]  % M2's fold (swept).  At 5.3
                                                          % the detector stands 0.01 to
                                                          % 0.02 m from a beam
                                                          % M3's fold is TIED
        opts.fov_arcmin (1,1) double = 0.35               % design half-field
        opts.clear_m    (1,1) double = 0.05               % every body clear of every
                                                          % foreign beam by this much
        opts.fno_margin (1,1) double = 2                  % keep the pick this far inside
                                                          % the f/# band (a pick ON the
                                                          % band's edge is one tolerance
                                                          % from failing it)
        opts.confirm    (1,1) double = 60                 % stage-2 budget (confocal starts,
                                                          % about 25 s each)
        opts.modes      (1,:) double = [3 4 5 9 10 11 12 13 19 20 21 22 23 24 25]
        opts.ztype      (1,:) char   = 'BornWolf'
        opts.outdir     (1,:) char   = ''
        opts.verbose    (1,1) logical = true
    end
    here = fileparts(mfilename('fullpath'));
    setup_(here);   % NOT run() in this scope: this function has nested
                    % functions, so its workspace is STATIC and run()
                    % cannot introduce mmacos_setup's variables into it
    if isempty(opts.outdir), opts.outdir = here; end

    L = {};
    say = @(varargin) push_(varargin{:});
    function push_(varargin)
        s = sprintf(varargin{:});
        L{end+1} = s; %#ok<AGROW>
        if opts.verbose, fprintf('%s\n', s); end
    end

    say('==== e2e6m round 3: S1 layout search ====');
    say('D = %.2f m | lambda = %g nm | f/# band [%g %g], picked %g inside it | shroud <= %.1f m', ...
        opts.D_m, opts.lambda_m*1e9, opts.fno_band, opts.fno_margin, opts.shroud_D_m);
    say('apertures OFF (design doctrine); M3''s fold TIED for no astigmatism linear in field');

    % ---- stage 1: every candidate on its base spheres ----------------------
    [A,B,C,E,F,G,H] = ndgrid(opts.R1_m, opts.T1_m, opts.T2_m, opts.R2_m, ...
                             opts.R3_m, opts.tilt1_deg, opts.tilt2_deg);
    cand = [A(:) B(:) C(:) E(:) F(:) G(:) H(:)];
    say('\nstage 1: %d candidates on base spheres (f/#, radial extent of M1 and M2, AOI, M2 clearance)', size(cand,1));
    say('%s', hdr_());
    R1 = [];
    for i = 1:size(cand,1)
        r = score_one_(cand(i,:), opts);
        if isempty(R1), R1 = r; else, R1(end+1) = r; end %#ok<AGROW>
        say('%s', row_(r));
    end
    ord = rank_(R1);
    say('  (%d of %d pass stage 1)', numel(ord), numel(R1));

    % ---- stage 2: the best survivors, figured, every body judged -----------
    say('\nstage 2: up to %d survivors figured mirror by mirror;', opts.confirm);
    say('         every body clear of every foreign beam by %.3f m, the detector at its real size', opts.clear_m);
    say('%s', hdr2_());
    W = R1([]);
    for i = 1:min(opts.confirm, numel(ord))
        r = confirm_one_(R1(ord(i)), opts);
        R1(ord(i)) = r;
        say('%s', row2_(r));
        if r.ok_all, W(end+1) = r; end %#ok<AGROW>
    end
    if ~isempty(W)
        % tightest FIGURED shroud first (to the centimetre); among equals
        % the one whose tightest body stands farthest from a foreign
        % beam, then the one whose detector does
        cmin = arrayfun(@(x) min([x.clear(2:3), x.det_clear]), W);
        [~, o] = sortrows([round([W.shroud_m].', 2), -round(cmin(:), 2), -[W.det_clear].']);
        W = W(o);
    end

    say('\n==== survivors (f/# band + shroud + every body clear on the figured design),');
    say('     tightest shroud first, then the widest clearance ====');
    if isempty(W)
        say('NO candidate meets every gate -- widen the grid or raise `confirm`.');
    else
        say('%s', hdr2_());
        for i = 1:numel(W), say('%s', row2_(W(i))); end
        w = W(1);
        say('\nWINNER: R = [%.4f %.4f %.4f] m, T = [%.4f %.4f] m, tilt = [%.3f %.3f %.4f] deg', ...
            w.R1, w.R2, w.R3, w.T1, w.T2, w.tilt1, w.tilt2, w.tilt3);
        say('  EFL %.3f m -> f/%.2f | shroud %.3f m (%.3f D) | train %.2f m | AOI spread max %.1f deg', ...
            w.EFL, w.fno, w.shroud_m, w.shroud_over_D, w.train_m, w.aoi_max);
    end

    txt = strjoin(L, newline);
    fid = fopen(fullfile(opts.outdir,'s1r_layout_search.txt'),'w');
    fprintf(fid,'%s\n',txt); fclose(fid);
    OUT = struct('all',R1, 'rank',ord, 'survivors',W, 'opts',opts, 'text',txt, ...
                 'when',datestr(now,31)); %#ok<TNOW1,DATST>
    save(fullfile(opts.outdir,'s1r_layout_search.mat'),'OUT');
    fprintf('\nwrote s1r_layout_search.{txt,mat}\n');
end

% =========================================================================
function setup_(here)
    run(fullfile(here,'..','..','..','mmacos_setup.m'));
end

function lay = layout_(g, opts)
%LAYOUT_  The candidate as a layout struct, M3's fold tied to the two swept.
    lay = struct('D',opts.D_m, 'wavelength',opts.lambda_m, ...
                 'R',[g(1) g(4) g(5)], 'spacing',[g(2) g(3)], ...
                 'tilt_deg',[g(6) g(7) 0], 'convex',[false true false]);
    lay.tilt_deg(3) = linear_astig_fold(lay, 3);
end

function r = score_one_(g, opts)
%SCORE_ONE_  Stage 1: build one 0th-order layout on its base spheres and
%   measure what spheres can be trusted with.  Never throws: a geometry
%   that will not build is a scored failure, not a crash.
    r = struct('R1',g(1),'T1',g(2),'T2',g(3),'R2',g(4),'R3',g(5), ...
               'tilt1',g(6),'tilt2',g(7),'tilt3',NaN, ...
               'EFL',NaN,'fno',NaN,'shroud_m',NaN,'shroud_over_D',NaN, ...
               'train_m',NaN,'aoi_max',NaN,'nray_frac',NaN, ...
               'clear_m2',NaN, ...
               'ok_fno',false,'ok_shroud',false,'ok_m2',false,'ok_s1',false, ...
               'clear',nan(1,4),'det_half',NaN,'det_clear',NaN,'wfe_start',NaN, ...
               'ok_clear',false,'ok_all',false,'note','');
    try
        lay = layout_(g, opts);
        r.tilt3 = lay.tilt_deg(3);
        t = macos.design.Telescope('family','TMA', ...
            'aperture_diameter_m',opts.D_m, 'model_size',opts.model, ...
            'wavelength_m',opts.lambda_m, 'grid_npts',opts.gridn);
        t.set_base_sphere(true);
        t.add_mirror('M1','radius_m',g(1),'spacing_after_m',g(2),'tilt_deg',lay.tilt_deg(1));
        t.add_mirror('M2','radius_m',g(4),'spacing_after_m',g(3), ...
                     'tilt_deg',lay.tilt_deg(2),'convex',true);
        t.add_mirror('M3','radius_m',g(5),'spacing_after','derive','tilt_deg',lay.tilt_deg(3));
        t.add_focal_plane('FP');
        t.build();
        nE = numel(t.spec.elt);
        s  = macos.trace(nE);
        ri = macos.get_ray_info(s.nRays);
        r.nray_frac = nnz(logical(ri.ok_pass) & logical(ri.ok_trace))/s.nRays;
        if r.nray_frac < 0.99, r.note = 'rays lost'; return; end

        r.EFL = efl_(t, nE);
        r.fno = r.EFL/opts.D_m;

        % the envelope of M1 and M2 only: what base spheres can be
        % trusted with (the full shroud is read in stage 2)
        pk = packaging_report(t,'quiet',true);
        re = max([pk.elts.r_body], [pk.elts.r_beam]);
        r.shroud_m = 2*max(re(1:2));
        r.shroud_over_D = r.shroud_m/opts.D_m;
        r.train_m = pk.length_m;

        rep = t.check_clipping('noload',true,'quiet',true);
        r.clear_m2 = rep(2).clearance;

        ao = aoi_report(t,'quiet',true);
        r.aoi_max = max([ao.aoi_spread_deg]);

        r.ok_fno    = r.fno >= opts.fno_band(1) + opts.fno_margin && ...
                      r.fno <= opts.fno_band(2) - opts.fno_margin;
        r.ok_shroud = r.shroud_m <= opts.shroud_D_m;
        r.ok_m2     = rep(2).obstructs == 0 && rep(1).obstructs == 0 && ...
                      r.clear_m2 >= opts.clear_m;
        r.ok_s1     = r.ok_fno && r.ok_shroud && r.ok_m2;
    catch ME
        r.note = regexprep(ME.message,'\s+',' ');
        if numel(r.note) > 30, r.note = r.note(1:30); end
    end
end

function r = confirm_one_(r, opts)
%CONFIRM_ONE_  Stage 2: figure the candidate mirror by mirror and judge
%   every body on the sharp beams.  The shroud and the AOI are re-read on
%   the figured design (the blur is gone from M3 and the image).
    try
        g = [r.R1 r.T1 r.T2 r.R2 r.R3 r.tilt1 r.tilt2];
        lay = layout_(g, opts);
        [t, ci] = confocal_start(lay, 'modes',opts.modes, 'type',opts.ztype, ...
                     'field_arcmin',opts.fov_arcmin, 'model_size',opts.model, ...
                     'grid_npts',opts.gridn, 'quiet',true);
        t.build('', 'init', false);
        nE = numel(t.spec.elt);
        macos.trace(nE);
        r.wfe_start = ci.after(end);
        rep = t.check_clipping('noload',true,'quiet',true);
        r.clear = [rep(1:4).clearance];
        r.EFL = efl_(t, nE);  r.fno = r.EFL/opts.D_m;
        r.det_half  = sqrt(2)*deg2rad(opts.fov_arcmin/60)*r.EFL;
        r.det_clear = r.clear(4) - r.det_half;
        pk = packaging_report(t,'quiet',true);
        r.shroud_m = 2*pk.shroud_radius_m;
        r.shroud_over_D = pk.shroud_over_D;
        r.train_m = pk.length_m;
        ao = aoi_report(t,'quiet',true);
        r.aoi_max = max([ao.aoi_spread_deg]);
        r.ok_fno    = r.fno >= opts.fno_band(1) + opts.fno_margin && ...
                      r.fno <= opts.fno_band(2) - opts.fno_margin;
        r.ok_shroud = r.shroud_m <= opts.shroud_D_m;
        r.ok_clear  = all([rep.obstructs] == 0) && ...
                      all(r.clear(1:3) >= opts.clear_m) && r.det_clear >= opts.clear_m;
        r.ok_all    = r.ok_fno && r.ok_shroud && r.ok_clear;
    catch ME
        r.note = regexprep(ME.message,'\s+',' ');
        if numel(r.note) > 40, r.note = r.note(1:40); end
    end
end

function E = efl_(t, fk)
%EFL_  Live EFL: chief-ray image displacement per field angle (the
%   design_report measure).
    del = 0.1*pi/180/60;
    t.trace_at_field([0  del]);  s = macos.trace(fk);
    b1 = macos.get_ray_info(s.nRays);
    t.trace_at_field([0 -del]);        macos.trace(fk);
    b2 = macos.get_ray_info(s.nRays);
    t.trace_at_field([]);
    E = norm(b1.pos(:,1) - b2.pos(:,1))/(2*del);
end

function idx = rank_(R)
%RANK_  Stage-1 survivors, tightest M1+M2 envelope first, AOI spread as tiebreak.
    idx = find([R.ok_s1]);
    if isempty(idx), return; end
    key = [R(idx).shroud_over_D].' + 0.001*[R(idx).aoi_max].';
    [~,o] = sort(key);
    idx = idx(o);
end

function h = hdr_()
    h = sprintf('  %6s %6s %6s %6s %6s | %6s %6s %7s | %7s %6s %6s %6s %5s %7s', ...
                'R1','T1','T2','R2','R3','tilt1','tilt2','tilt3', ...
                'EFL','f/#','M1+M2','train','AOI','clrM2');
end

function s = row_(r)
    s = sprintf('  %6.2f %6.2f %6.2f %6.2f %6.2f | %6.2f %6.2f %7.3f | %7.2f %6.2f %6.3f %6.2f %5.1f %7.3f%s', ...
                r.R1, r.T1, r.T2, r.R2, r.R3, r.tilt1, r.tilt2, r.tilt3, ...
                r.EFL, r.fno, r.shroud_m, r.train_m, r.aoi_max, r.clear_m2, flags_(r));
end

function s = flags_(r)
%FLAGS_  Which stage-1 gate a row failed, so a barren grid says WHY.
    if ~isempty(r.note), s = ['  x ' r.note];  return; end
    s = '';
    if ~r.ok_fno,    s = [s ' fno'];    end
    if ~r.ok_shroud, s = [s ' M1+M2']; end
    if ~r.ok_m2,     s = [s ' M2'];     end
    if isempty(s),   s = '  <== stage 2'; else, s = ['  x' s]; end
end

function h = hdr2_()
    h = sprintf('  %6s %6s | %6s %6s %7s | %7s %6s %6s %5s | %7s %7s %7s %7s | %s', ...
                'T2','R3','tilt1','tilt2','tilt3','EFL','f/#','shroud','AOI', ...
                'clrM1','clrM2','clrM3','clrDet','verdict');
end

function s = row2_(r)
    if ~isempty(r.note)
        v = ['x ' r.note];
    elseif r.ok_all
        v = '<== MEETS';
    else
        v = 'x';
        if ~r.ok_fno,    v = [v ' fno'];    end
        if ~r.ok_shroud, v = [v ' shroud']; end
        if ~r.ok_clear,  v = [v ' clearance']; end
    end
    c = r.clear;  c(isinf(c)) = NaN;
    s = sprintf('  %6.2f %6.2f | %6.2f %6.2f %7.3f | %7.2f %6.2f %6.3f %5.1f | %7.3f %7.3f %7.3f %7.3f | %s', ...
                r.T2, r.R3, r.tilt1, r.tilt2, r.tilt3, r.EFL, r.fno, r.shroud_m, r.aoi_max, ...
                c(1), c(2), c(3), r.det_clear, v);
end
