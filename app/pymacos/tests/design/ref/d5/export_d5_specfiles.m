function export_d5_specfiles(outdir, mmroot)
%EXPORT_D5_SPECFILES  Four spec files as MATLAB's own `Telescope.save_spec` writes them (a variable `spec`), for
%   the Python reader's test of a file MATLAB wrote.  No ray is traced and the engine is not started.
%
%   export_d5_specfiles(OUTDIR, MMROOT) writes OUTDIR/specfiles/NAME_spec.mat for: cass_hole (a two-mirror
%   family with a hole), tma_fold (resolved, one fold), mersenne (resolved, afocal), tma_declare (resolved,
%   declare_apertures of one name).  Each is the case of that name in export_d5_emit.m; the layout is resolved
%   by `build('', 'validate', false)` first and `rx_path` is then removed, so that no machine path is stored.
    run(fullfile(mmroot, 'mmacos_setup.m'));
    d = fullfile(outdir, 'specfiles');
    if ~exist(d, 'dir'), mkdir(d); end
    T = @macos.design.Telescope;

    t = T('family','Cassegrain', 'aperture_diameter_m',1.0, 'system_fnum',8.0, 'primary_fnum',2.0, ...
          'BFD_m',0.25, 'model_size',128, 'grid_npts',21);
    t.set_hole('M1', 0.15);
    put_(d, 'cass_hole', t);

    t = tma_();  t.add_focal_plane('FP');  t.add_fold('FM', 'after', 'M2', 'dist_m', 2.0);
    put_(d, 'tma_fold', t);

    t = T('family','tma', 'aperture_diameter_m',1.0, 'wavelength_m',1e-6, 'grid_npts',21, 'model_size',256);
    t.add_mirror('M1','radius_m',4.0,'spacing_after_m',1.6,'conic',-1);
    t.add_mirror('M2','radius_m',0.8,'spacing_after_m',1.0,'conic',-1,'convex',true);
    t.add_exit_reference('ColdStop');
    put_(d, 'mersenne', t);

    t = tma_();  t.add_focal_plane('FP');  t.declare_apertures({'M1'});
    put_(d, 'tma_declare', t);
    fprintf('export_d5_specfiles: done\n');
end

function t = tma_()
    t = macos.design.Telescope('family','TMA', 'aperture_diameter_m',1.0, 'model_size',128, 'grid_npts',21);
    t.add_mirror('M1','radius_m',8.0,'spacing_after_m',3.0);
    t.add_mirror('M2','radius_m',2.0,'spacing_after_m',4.5);
    t.add_mirror('M3','radius_m',4.0,'spacing_after','derive');
end

function put_(d, name, t)
%PUT_  Resolve the layout as `build` does (a temporary deck, not loaded), then save the spec as the class's own
%   save_spec does (`save(path, 'spec')`), with rx_path removed.
    f = [tempname '.in'];
    t.build(f, 'validate', false);
    delete(f);
    spec = t.spec;
    spec = rmfield(spec, 'rx_path');                 %#ok<NASGU>
    save(fullfile(d, [name '_spec.mat']), 'spec');
    fprintf('export_d5_specfiles: %s\n', name);
end
