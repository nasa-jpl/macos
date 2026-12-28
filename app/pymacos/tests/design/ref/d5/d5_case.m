function [t, how] = d5_case(name)
%D5_CASE  One Telescope of the D5 reference cases, by name, made through the class's public methods.
%   [T, HOW] = d5_case(NAME) returns the object (its layout not yet resolved) and the calls as text.  The names
%   and the calls are those of export_d5_emit.m and export_d5_layout.m (the cases made there through a changed
%   spec are not here); the exports of the later slices (the ones that run the engine) build their cases with
%   this one function, so that a name means one telescope everywhere.  The Python twin is tests/d5_cases.py.
    T = @macos.design.Telescope;
    switch name
        case 'cass'
            t = make2_('Cassegrain', 1.0, 8.0, 4.0, 0.125);
            how = 'make_(Cassegrain, 1.0, 8.0, 4.0, 0.125)';
        case 'cass_hole'
            t = make2_('Cassegrain', 1.0, 8.0, 4.0, 0.125);  t.set_hole('M1', 0.15);
            how = 'cass, then set_hole(M1, 0.15)';
        case 'cass_bias'
            t = make2_('Cassegrain', 1.0, 8.0, 4.0, 0.125);  t.set_field_bias(-7.5);
            how = 'cass, then set_field_bias(-7.5)';
        case 'greg'
            t = make2_('Gregorian', 1.0, 10.0, 5.0, 0.2);
            how = 'make_(Gregorian, 1.0, 10.0, 5.0, 0.2)';
        case 'rc'
            t = make2_('RC', 1.0, 8.0, 4.0, 0.125);
            how = 'make_(RC, 1.0, 8.0, 4.0, 0.125)';
        case 'tma'
            t = tma_();
            how = 'make_tma_: D 1, M1 R 8 t 3, M2 R 2 t 4.5, M3 R 4 derive';
        case 'tma_fp'
            t = tma_();  t.add_focal_plane('FP');
            how = 'tma, then add_focal_plane(FP)';
        case 'tma_bias_decenter'
            t = tma_();  t.add_focal_plane('FP');  t.set_field_bias(20);  t.set_aperture_decenter(0.03);
            how = 'tma_fp, then set_field_bias(20), set_aperture_decenter(0.03)';
        case 'tma_bias_only'
            t = tma_();  t.add_focal_plane('FP');  t.set_field_bias(20);
            how = 'tma_fp, set_field_bias(20)';
        case 'tma_decenter_only'
            t = tma_();  t.add_focal_plane('FP');  t.set_aperture_decenter(0.03);
            how = 'tma_fp, set_aperture_decenter(0.03)';
        case 'tma_fold'
            t = tma_();  t.add_focal_plane('FP');  t.add_fold('FM', 'after', 'M2', 'dist_m', 2.0);
            how = 'tma_fp, then add_fold(FM, after M2, dist_m 2.0)';
        case 'tma_two_folds'
            t = tma_();  t.add_focal_plane('FP');
            t.add_fold('FM1', 'after', 'M2', 'dist_m', 2.0);
            t.add_fold('FM2', 'after', 'FM1', 'dist_m', 1.0, 'to', [1 0 0], 'ap_r', 0.07);
            how = 'tma_fp, add_fold(FM1, after M2, dist_m 2.0), add_fold(FM2, after FM1, dist_m 1.0, to [1 0 0], ap_r 0.07)';
        case 'tma_declare'
            t = tma_();  t.add_focal_plane('FP');  t.declare_apertures({'M1'});
            how = 'tma_fp, then declare_apertures({M1})';
        case 'tma_conics'
            t = T('family','TMA', 'aperture_diameter_m',1.0, 'model_size',128);
            t.add_mirror('M1','radius_m',8.0,'spacing_after_m',3.0,'conic',-0.5);
            t.add_mirror('M2','radius_m',2.0,'spacing_after_m',4.5);
            t.add_mirror('M3','radius_m',4.0,'spacing_after','derive','conic',-2.0);
            how = 'TMA with conic -0.5 on M1 and -2.0 on M3 given, default grid';
        case 'tma_freeform'
            t = tma_();  t.add_focal_plane('FP');  t.build('', 'validate', false);
            t.set_freeform(2, [5 6], [1e-8 0], 'lmon', 0.31);
            how = 'tma_fp, build without validation, set_freeform(2, [5 6], [1e-8 0], lmon 0.31)';
        case 'tma_bandwidth'
            t = tma_();  t.add_focal_plane('FP');  t.set_bandwidth([1.5e-6 2.0e-6]);  t.set_field_points([0 0; 1e-3 0]);
            how = 'tma_fp, set_bandwidth([1.5e-6 2.0e-6]), set_field_points([0 0; 1e-3 0])';
        case 'sz_tma'
            t = sz_();
            how = 'make_sz_tma_';
        case 'sz_fold'
            t = sz_();  t.add_fold('FM', 'after', 'M2', 'dist_m', 10.0, 'to', [1 0 0]);
            how = 'make_sz_tma_, add_fold(FM, after M2, dist_m 10.0, to [1 0 0])';
        case 'tma_tilted'
            t = T('family','TMA', 'aperture_diameter_m',1.0, 'model_size',128, 'grid_npts',21);
            t.add_mirror('M1','radius_m',8.0,'spacing_after_m',3.0,'tilt_deg',-5.0);
            t.add_mirror('M2','radius_m',2.0,'spacing_after_m',4.5,'tilt_deg',6.0);
            t.add_mirror('M3','radius_m',4.0,'spacing_after','derive','tilt_deg',-4.0,'conic',-0.3);
            how = 'tma radii and spacings, tilts -5 6 -4 deg, conic -0.3 given on M3, no base sphere';
        case 'mersenne'
            t = T('family','tma', 'aperture_diameter_m',1.0, 'wavelength_m',1e-6, 'grid_npts',21, 'model_size',256);
            t.add_mirror('M1','radius_m',4.0,'spacing_after_m',1.6,'conic',-1);
            t.add_mirror('M2','radius_m',0.8,'spacing_after_m',1.0,'conic',-1,'convex',true);
            t.add_exit_reference('ColdStop');
            how = 'mersenne_: R 4 and 0.8, separation 1.6, interface 1.0, add_exit_reference(ColdStop)';
        case 'mersenne_dist'
            t = T('family','tma', 'aperture_diameter_m',1.0, 'wavelength_m',1e-6, 'grid_npts',21, 'model_size',256);
            t.add_mirror('M1','radius_m',4.0,'spacing_after_m',1.6,'conic',-1);
            t.add_mirror('M2','radius_m',0.8,'spacing_after_m',1.0,'conic',-1,'convex',true);
            t.add_exit_reference('ColdStop', 'dist_mm', 700, 'ap_r', 0.12);
            how = 'mersenne_ with spacing 1.0 on M2, add_exit_reference(ColdStop, dist_mm 700, ap_r 0.12)';
        case 'mersenne_bias'
            t = T('family','tma', 'aperture_diameter_m',1.0, 'wavelength_m',1e-6, 'grid_npts',21, 'model_size',256);
            t.add_mirror('M1','radius_m',4.0,'spacing_after_m',1.6,'conic',-1);
            t.add_mirror('M2','radius_m',0.8,'spacing_after_m',1.0,'conic',-1,'convex',true);
            t.add_exit_reference('ColdStop');
            t.set_field_bias(5);
            how = 'mersenne, then set_field_bias(5)';
        case 'four_mirror'
            t = T('family','TMA', 'aperture_diameter_m',1.0, 'model_size',128, 'grid_npts',21);
            t.add_mirror('M1','radius_m',8.0,'spacing_after_m',3.0,'conic',-0.98);
            t.add_mirror('M2','radius_m',2.0,'spacing_after_m',4.5,'convex',true,'conic',-0.81);
            t.add_mirror('M3','radius_m',4.0,'spacing_after_m',2.6,'conic',-0.03);
            t.add_mirror('M4','radius_m',0.8,'spacing_after','derive','conic',0);
            t.add_focal_plane('FP2');
            how = 'four mirrors R 8 2 4 0.8, spacings 3 4.5 2.6 derive, conics given, M2 convex';
        otherwise
            error('d5_case:name', 'no case named %s', name);
    end
end

% =========================================================================
function t = make2_(family, D, f, mg, bt)
%MAKE2_  tests/tDesignTelescope.m make_: a two-mirror telescope from (D, f, m, beta).
    t = macos.design.Telescope('family', family, 'aperture_diameter_m', D, 'system_fnum', f/D, ...
        'primary_fnum', f/(mg*D), 'BFD_m', bt*f/mg, 'model_size', 128, 'grid_npts', 21);
end

function t = tma_()
%TMA_  tests/tDesignTelescope.m make_tma_.
    t = macos.design.Telescope('family','TMA', 'aperture_diameter_m',1.0, 'model_size',128, 'grid_npts',21);
    t.add_mirror('M1','radius_m',8.0,'spacing_after_m',3.0);
    t.add_mirror('M2','radius_m',2.0,'spacing_after_m',4.5);
    t.add_mirror('M3','radius_m',4.0,'spacing_after','derive');
end

function t = sz_()
%SZ_  The folded sphere-plus-Zernike three-mirror (tests' make_sz_tma_).
    t = macos.design.Telescope('family','TMA', 'aperture_diameter_m',8.0, 'model_size',128, 'grid_npts',21, 'wavelength_m',1e-6);
    t.set_base_sphere(true);
    t.add_mirror('M1','radius_m',51.534,'spacing_after_m',22.0,'tilt_deg',-7.2);
    t.add_mirror('M2','radius_m', 8.871,'spacing_after_m',28.0,'tilt_deg', 8.46,'convex',true);
    t.add_mirror('M3','radius_m', 3.0,  'spacing_after','derive','tilt_deg',12.0);
    t.add_focal_plane('FP');
end
