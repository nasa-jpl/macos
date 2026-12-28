function export_d5_emit(outdir, mmroot, fixtures_json)
%EXPORT_D5_EMIT  Known answers for the first three slices of step D5 of the design port (the Telescope class's
%   description, layout and deck writer): for each case below, the class's `spec` after its layout is resolved and
%   the deck text it writes.  No ray is traced and the engine is not started: `save` writes the deck without
%   loading it.
%
%   export_d5_emit(OUTDIR, MMROOT, FIXTURES_JSON) writes OUTDIR/d5_emit.mat (one variable REF, format v7, no
%   machine path) and OUTDIR/decks/NAME.in for every case.  MMROOT is the library's folder (app/mmacos of a macos
%   checkout); FIXTURES_JSON is the repository's optical_design/fixtures/telescope_design_fixtures.json.
%
%   REF.(name): .txt (the deck text), .spec (the object's spec after the save; its rx_path reduced to the file
%   name), .how (the calls, as text), .describe (the text `describe` prints).
%   Cases built through the public methods: the five two-mirror fixtures (fx1 .. fx5), cass, cass_hole, tma,
%   tma_fp, tma_bias_decenter, tma_fold, tma_declare, tma_conics, tma_freeform, sz_tma, mersenne, four_mirror.
%   Cases that need a state only the optimizer or the aperture tools set, made by saving a spec, changing it in
%   the file, and reading it back with Telescope.load_spec (REF.(name).spec_in is the changed spec):
%   tma_asph (an asphere of 5 terms on M1, a rectangular aperture on M2, an off-centre circular aperture on M3)
%   and tma_pole (a surface normal and a pole on M2 that differ from its vertex frame, with a freeform of 8 terms).
    run(fullfile(mmroot, 'mmacos_setup.m'));
    if ~exist(fullfile(outdir, 'decks'), 'dir'), mkdir(fullfile(outdir, 'decks')); end
    T = @macos.design.Telescope;
    REF = struct();

    % ---- the two-mirror fixtures (tests/tDesignTelescope.m, make_)
    J = jsondecode(fileread(fixtures_json));
    for i = 1:numel(J.designs)
        fx = J.designs(i);  in = fx.inputs;
        t = make2_(fx.family, in.D_m, in.f_m, in.m, in.beta);
        REF = put_(REF, outdir, sprintf('fx%d', i), t, sprintf('%s: make_(%s, D %g, f %g, m %g, beta %g)', ...
                   fx.name, fx.family, in.D_m, in.f_m, in.m, in.beta));
    end
    t = make2_('Cassegrain', 1.0, 8.0, 4.0, 0.125);
    REF = put_(REF, outdir, 'cass', t, 'make_(Cassegrain, 1.0, 8.0, 4.0, 0.125)');
    t = make2_('Cassegrain', 1.0, 8.0, 4.0, 0.125);  t.set_hole('M1', 0.15);
    REF = put_(REF, outdir, 'cass_hole', t, 'cass, then set_hole(M1, 0.15)');

    % ---- the three-mirror fixture and its options
    t = tma_();
    REF = put_(REF, outdir, 'tma', t, 'make_tma_: D 1, M1 R 8 t 3, M2 R 2 t 4.5, M3 R 4 derive');
    t = tma_();  t.add_focal_plane('FP');
    REF = put_(REF, outdir, 'tma_fp', t, 'tma, then add_focal_plane(FP)');
    t = tma_();  t.add_focal_plane('FP');  t.set_field_bias(20);  t.set_aperture_decenter(0.03);
    REF = put_(REF, outdir, 'tma_bias_decenter', t, 'tma_fp, then set_field_bias(20), set_aperture_decenter(0.03)');
    t = tma_();  t.add_focal_plane('FP');  t.add_fold('FM', 'after', 'M2', 'dist_m', 2.0);
    REF = put_(REF, outdir, 'tma_fold', t, 'tma_fp, then add_fold(FM, after M2, dist_m 2.0)');
    t = tma_();  t.add_focal_plane('FP');  t.declare_apertures({'M1'});
    REF = put_(REF, outdir, 'tma_declare', t, 'tma_fp, then declare_apertures({M1})');
    t = T('family','TMA', 'aperture_diameter_m',1.0, 'model_size',128);
    t.add_mirror('M1','radius_m',8.0,'spacing_after_m',3.0,'conic',-0.5);
    t.add_mirror('M2','radius_m',2.0,'spacing_after_m',4.5);
    t.add_mirror('M3','radius_m',4.0,'spacing_after','derive','conic',-2.0);
    REF = put_(REF, outdir, 'tma_conics', t, 'TMA with conic -0.5 on M1 and -2.0 on M3 given, default grid');
    t = tma_();  t.add_focal_plane('FP');  t.build('', 'validate', false);
    t.set_freeform(2, [5 6], [1e-8 0], 'lmon', 0.31);
    REF = put_(REF, outdir, 'tma_freeform', t, 'tma_fp, build without validation, set_freeform(2, [5 6], [1e-8 0], lmon 0.31)');

    % ---- the folded sphere-plus-Zernike three-mirror (make_sz_tma_)
    t = T('family','TMA', 'aperture_diameter_m',8.0, 'model_size',128, 'grid_npts',21, 'wavelength_m',1e-6);
    t.set_base_sphere(true);
    t.add_mirror('M1','radius_m',51.534,'spacing_after_m',22.0,'tilt_deg',-7.2);
    t.add_mirror('M2','radius_m', 8.871,'spacing_after_m',28.0,'tilt_deg', 8.46,'convex',true);
    t.add_mirror('M3','radius_m', 3.0,  'spacing_after','derive','tilt_deg',12.0);
    t.add_focal_plane('FP');
    REF = put_(REF, outdir, 'sz_tma', t, 'make_sz_tma_');

    % ---- the afocal pair (tests/tDesignAfocal.m, mersenne_)
    t = T('family','tma', 'aperture_diameter_m',1.0, 'wavelength_m',1e-6, 'grid_npts',21, 'model_size',256);
    t.add_mirror('M1','radius_m',4.0,'spacing_after_m',1.6,'conic',-1);
    t.add_mirror('M2','radius_m',0.8,'spacing_after_m',1.0,'conic',-1,'convex',true);
    t.add_exit_reference('ColdStop');
    REF = put_(REF, outdir, 'mersenne', t, 'mersenne_: R 4 and 0.8, separation 1.6, interface 1.0, add_exit_reference(ColdStop)');

    % ---- four mirrors, conics given (the shape of tests/tDesignTelescope.m test_fourth_mirror_psi_parity)
    t = T('family','TMA', 'aperture_diameter_m',1.0, 'model_size',128, 'grid_npts',21);
    t.add_mirror('M1','radius_m',8.0,'spacing_after_m',3.0,'conic',-0.98);
    t.add_mirror('M2','radius_m',2.0,'spacing_after_m',4.5,'convex',true,'conic',-0.81);
    t.add_mirror('M3','radius_m',4.0,'spacing_after_m',2.6,'conic',-0.03);
    t.add_mirror('M4','radius_m',0.8,'spacing_after','derive','conic',0);
    t.add_focal_plane('FP2');
    REF = put_(REF, outdir, 'four_mirror', t, 'four mirrors R 8 2 4 0.8, spacings 3 4.5 2.6 derive, conics given, M2 convex');

    % ---- states set through a saved spec
    t = tma_();  t.add_focal_plane('FP');  t.build('', 'validate', false);
    sp = t.spec;
    sp.elt(1).asph = [1e-3 -2e-3 5e-4 1e-5 2e-6];
    sp.elt(2).ap_rect = [-0.11 0.12 -0.13 0.14];
    sp.elt(3).ap = [0.2 0.01 0.02];
    [t2, sp_in] = reload_(sp);
    REF = put_(REF, outdir, 'tma_asph', t2, 'tma_fp resolved; spec changed: elt(1).asph (5 terms), elt(2).ap_rect, elt(3).ap; Telescope.load_spec');
    REF.tma_asph.spec_in = nopath_(sp_in);

    t = tma_();  t.add_focal_plane('FP');  t.build('', 'validate', false);
    t.set_freeform(2, 4:11, (1:8)*1e-9, 'type', 'Fringe');
    sp = t.spec;
    sp.elt(2).nrm  = [0 sind(3) -cosd(3)];
    sp.elt(2).pole = sp.elt(2).Vpt + [0 0.05 0];
    [t2, sp_in] = reload_(sp);
    REF = put_(REF, outdir, 'tma_pole', t2, 'tma_fp resolved, set_freeform(2, 4:11, (1:8)*1e-9, Fringe); spec changed: elt(2).nrm, elt(2).pole; Telescope.load_spec');
    REF.tma_pole.spec_in = nopath_(sp_in);

    save(fullfile(outdir, 'd5_emit.mat'), 'REF', '-v7');
    fprintf('export_d5_emit: %d cases saved\n', numel(fieldnames(REF)));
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

function [t, spec] = reload_(spec)
%RELOAD_  A Telescope from a changed spec, by the class's own save_spec file form and load_spec.
    f = [tempname '.mat'];
    save(f, 'spec');
    t = macos.design.Telescope.load_spec(f);
    delete(f);
end

function REF = put_(REF, outdir, name, t, how)
%PUT_  Write the deck of T (no load, no trace) and keep its text and the spec.
    f = fullfile(outdir, 'decks', [name '.in']);
    t.save(f);
    REF.(name) = struct('txt', fileread(f), 'spec', nopath_(t.spec), 'how', how);
    REF.(name).describe = evalc('t.describe()');     % what `describe` prints, taken after the spec was stored
    fprintf('export_d5_emit: %-18s %3d elements, %5d characters\n', name, numel(t.spec.elt), numel(REF.(name).txt));
end

function sp = nopath_(sp)
%NOPATH_  The spec with its rx_path reduced to the file name (the folder is this machine's).
    if isfield(sp, 'rx_path') && ~isempty(sp.rx_path)
        [~, n, e] = fileparts(sp.rx_path);  sp.rx_path = [n e];
    end
end
