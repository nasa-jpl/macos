function export_d5_layout(outdir, mmroot)
%EXPORT_D5_LAYOUT  More known answers for slices S2 and S3 of step D5 of the design port: N-mirror layouts that
%   the 19 cases of export_d5_emit do not reach (two folds in a chain, a fold on a tilted train, an afocal train
%   of three mirrors with a convex third, an interface distance that overrides a spacing, a focal plane with its
%   own body radius, base spheres with one conic given, five mirrors, a tilted train with one tilt of zero), and for
%   the deck writer: a field bias alone, a decentered aperture alone, a biased two-mirror, a hole set back to 0,
%   declare_apertures of none and of two, freeforms without a normalization radius, a bandwidth.  No ray is traced and the engine is not
%   started.
%
%   export_d5_layout(OUTDIR, MMROOT) writes OUTDIR/d5_layout.mat (one variable REF, format v7, no machine path)
%   and OUTDIR/decks/NAME.in.  MMROOT is the library's folder (app/mmacos of a macos checkout).
%   REF.(name): .txt (the deck text), .spec (the object's spec after the save; rx_path reduced to the file
%   name), .how (the calls, as text), .describe (the text `describe` prints).
    run(fullfile(mmroot, 'mmacos_setup.m'));
    if ~exist(fullfile(outdir, 'decks'), 'dir'), mkdir(fullfile(outdir, 'decks')); end
    T = @macos.design.Telescope;
    REF = struct();

    t = tma_();  t.add_focal_plane('FP');
    t.add_fold('FM1', 'after', 'M2', 'dist_m', 2.0);
    t.add_fold('FM2', 'after', 'FM1', 'dist_m', 1.0, 'to', [1 0 0], 'ap_r', 0.07);
    REF = put_(REF, outdir, 'tma_two_folds', t, 'tma_fp, add_fold(FM1, after M2, dist_m 2.0), add_fold(FM2, after FM1, dist_m 1.0, to [1 0 0], ap_r 0.07)');

    t = tma_();  t.add_focal_plane('Det', 'ap_r', 0.11);
    REF = put_(REF, outdir, 'tma_fp_apr', t, 'tma, add_focal_plane(Det, ap_r 0.11)');

    t = tma_();  t.add_focal_plane('FP');  t.set_base_sphere(true);
    REF = put_(REF, outdir, 'tma_base_sphere', t, 'tma_fp, set_base_sphere(true)');

    t = T('family','TMA', 'aperture_diameter_m',1.0, 'model_size',128, 'grid_npts',21);
    t.set_base_sphere(true);
    t.add_mirror('M1','radius_m',8.0,'spacing_after_m',3.0);
    t.add_mirror('M2','radius_m',2.0,'spacing_after_m',4.5,'conic',-0.7);
    t.add_mirror('M3','radius_m',4.0,'spacing_after','derive');
    REF = put_(REF, outdir, 'tma_base_sphere_conic', t, 'base spheres, conic -0.7 given on M2');

    t = T('family','TMA', 'aperture_diameter_m',8.0, 'model_size',128, 'grid_npts',21, 'wavelength_m',1e-6);
    t.set_base_sphere(true);
    t.add_mirror('M1','radius_m',51.534,'spacing_after_m',22.0,'tilt_deg',-7.2);
    t.add_mirror('M2','radius_m', 8.871,'spacing_after_m',28.0,'tilt_deg', 8.46,'convex',true);
    t.add_mirror('M3','radius_m', 3.0,  'spacing_after','derive','tilt_deg',12.0);
    t.add_focal_plane('FP');
    t.add_fold('FM', 'after', 'M2', 'dist_m', 10.0, 'to', [1 0 0]);
    REF = put_(REF, outdir, 'sz_fold', t, 'make_sz_tma_, add_fold(FM, after M2, dist_m 10.0, to [1 0 0])');

    t = T('family','TMA', 'aperture_diameter_m',1.0, 'model_size',128, 'grid_npts',21);
    t.add_mirror('M1','radius_m',8.0,'spacing_after_m',3.0,'tilt_deg',-5.0);
    t.add_mirror('M2','radius_m',2.0,'spacing_after_m',4.5,'tilt_deg',6.0);
    t.add_mirror('M3','radius_m',4.0,'spacing_after','derive','tilt_deg',-4.0,'conic',-0.3);
    REF = put_(REF, outdir, 'tma_tilted', t, 'tma radii and spacings, tilts -5 6 -4 deg, conic -0.3 given on M3, no base sphere');

    t = T('family','tma', 'aperture_diameter_m',1.0, 'wavelength_m',1e-6, 'grid_npts',21, 'model_size',256);
    t.add_mirror('M1','radius_m',4.0,'spacing_after_m',1.6,'conic',-1);
    t.add_mirror('M2','radius_m',0.8,'spacing_after_m',1.0,'conic',-1,'convex',true);
    t.add_exit_reference('ColdStop', 'dist_mm', 700, 'ap_r', 0.12);
    REF = put_(REF, outdir, 'mersenne_dist', t, 'mersenne_ with spacing 1.0 on M2, add_exit_reference(ColdStop, dist_mm 700, ap_r 0.12)');

    t = T('family','tma', 'aperture_diameter_m',1.0, 'wavelength_m',1e-6, 'grid_npts',21, 'model_size',256);
    t.add_mirror('M1','radius_m',4.0,'spacing_after_m',1.6,'conic',-1);
    t.add_mirror('M2','radius_m',0.8,'spacing_after_m',1.0,'conic',-1,'convex',true);
    t.add_mirror('M3','radius_m',3.0,'spacing_after_m',0.5,'convex',true);
    t.add_exit_reference('XP');
    REF = put_(REF, outdir, 'afocal3_convex', t, 'three mirrors R 4 0.8 3, M2 and M3 convex, spacings 1.6 1.0 0.5, add_exit_reference(XP)');

    t = T('family','TMA', 'aperture_diameter_m',1.0, 'model_size',128, 'grid_npts',21);
    t.add_mirror('M1','radius_m',8.0,'spacing_after_m',3.0,'conic',-0.98);
    t.add_mirror('M2','radius_m',2.0,'spacing_after_m',4.5,'convex',true,'conic',-0.81);
    t.add_mirror('M3','radius_m',4.0,'spacing_after_m',2.6,'conic',-0.03);
    t.add_mirror('M4','radius_m',0.8,'spacing_after_m',0.3,'conic',0,'convex',true);
    t.add_mirror('M5','radius_m',1.1,'spacing_after','derive','conic',0);
    t.add_focal_plane('FP5');
    REF = put_(REF, outdir, 'five_mirror', t, 'five mirrors R 8 2 4 0.8 1.1, spacings 3 4.5 2.6 0.3 derive, conics given, M2 and M4 convex');

    t = T('family','TMA', 'aperture_diameter_m',1.0, 'model_size',128, 'grid_npts',21);
    t.add_mirror('M1','radius_m',8.0,'spacing_after_m',3.0,'tilt_deg',-5.0);
    t.add_mirror('M2','radius_m',2.0,'spacing_after_m',4.5,'tilt_deg',0.0);
    t.add_mirror('M3','radius_m',4.0,'spacing_after','derive','tilt_deg',4.0);
    t.add_focal_plane('FP');
    REF = put_(REF, outdir, 'tma_tilt_one_zero', t, 'tma radii and spacings, tilts -5 0 4 deg (one mirror of a tilted train at normal incidence)');

    % ---- for the deck writer (slice S3): branches the cases above do not reach
    t = tma_();  t.add_focal_plane('FP');  t.set_field_bias(20);
    REF = put_(REF, outdir, 'tma_bias_only', t, 'tma_fp, set_field_bias(20)');
    t = tma_();  t.add_focal_plane('FP');  t.set_aperture_decenter(0.03);
    REF = put_(REF, outdir, 'tma_decenter_only', t, 'tma_fp, set_aperture_decenter(0.03)');
    t = T('family','Cassegrain', 'aperture_diameter_m',1.0, 'system_fnum',8.0, 'primary_fnum',2.0, ...
          'BFD_m',0.25, 'model_size',128, 'grid_npts',21);
    t.set_field_bias(-7.5);
    REF = put_(REF, outdir, 'cass_bias', t, 'make_(Cassegrain, 1.0, 8.0, 4.0, 0.125), set_field_bias(-7.5)');
    t = T('family','Cassegrain', 'aperture_diameter_m',1.0, 'system_fnum',8.0, 'primary_fnum',2.0, ...
          'BFD_m',0.25, 'model_size',128, 'grid_npts',21);
    t.set_hole('M1', 0.15);  t.set_hole('M2', 0.02);  t.set_hole('M1', 0);
    REF = put_(REF, outdir, 'cass_hole_zero', t, 'cass, set_hole(M1, 0.15), set_hole(M2, 0.02), set_hole(M1, 0)');
    t = tma_();  t.add_focal_plane('FP');  t.declare_apertures({});
    REF = put_(REF, outdir, 'tma_declare_none', t, 'tma_fp, declare_apertures({})');
    t = tma_();  t.add_focal_plane('FP');  t.declare_apertures({'M3','FP'});
    REF = put_(REF, outdir, 'tma_declare_two', t, 'tma_fp, declare_apertures({M3, FP})');
    t = tma_();  t.add_focal_plane('FP');  t.build('', 'validate', false);
    t.set_freeform(3, [4 7 8], [2e-9 0 -3e-9], 'type', 'BornWolf');
    t.set_freeform(1, [11], []);
    REF = put_(REF, outdir, 'tma_freeform_types', t, 'tma_fp, build without validation, set_freeform(3, [4 7 8], [2e-9 0 -3e-9], type BornWolf), set_freeform(1, [11], []) (no lmon in either)');
    t = tma_();  t.add_focal_plane('FP');  t.set_bandwidth([1.5e-6 2.0e-6]);  t.set_field_points([0 0; 1e-3 0]);
    REF = put_(REF, outdir, 'tma_bandwidth', t, 'tma_fp, set_bandwidth([1.5e-6 2.0e-6]), set_field_points([0 0; 1e-3 0])');

    save(fullfile(outdir, 'd5_layout.mat'), 'REF', '-v7');
    fprintf('export_d5_layout: %d cases saved\n', numel(fieldnames(REF)));
end

% =========================================================================
function t = tma_()
%TMA_  tests/tDesignTelescope.m make_tma_.
    t = macos.design.Telescope('family','TMA', 'aperture_diameter_m',1.0, 'model_size',128, 'grid_npts',21);
    t.add_mirror('M1','radius_m',8.0,'spacing_after_m',3.0);
    t.add_mirror('M2','radius_m',2.0,'spacing_after_m',4.5);
    t.add_mirror('M3','radius_m',4.0,'spacing_after','derive');
end

function REF = put_(REF, outdir, name, t, how)
%PUT_  Write the deck of T (no load, no trace) and keep its text, the spec and what describe prints.
    f = fullfile(outdir, 'decks', [name '.in']);
    t.save(f);
    sp = t.spec;
    if isfield(sp, 'rx_path') && ~isempty(sp.rx_path)
        [~, n, e] = fileparts(sp.rx_path);  sp.rx_path = [n e];
    end
    REF.(name) = struct('txt', fileread(f), 'spec', sp, 'how', how);
    REF.(name).describe = evalc('t.describe()');
    fprintf('export_d5_layout: %-22s %3d elements, %5d characters\n', name, numel(t.spec.elt), numel(REF.(name).txt));
end
