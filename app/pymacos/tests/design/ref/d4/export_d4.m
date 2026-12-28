function export_d4(outdir, mmroot, part)
%EXPORT_D4  Known answers for step D4 of the design port (the port's plan, a working note, not in this repository).
%   export_d4(OUTDIR, MMROOT) runs the MATLAB library's first-order tools on fixed cases and writes
%   OUTDIR/d4_ref.mat (one variable REF, format v7) and OUTDIR/decks/*.in (the input decks and the
%   decks MATLAB wrote).  MMROOT is the library's folder (app/mmacos of a macos checkout); the path
%   must already hold the library (mmacos_setup).  Run once by the lead; the Python tests read the
%   files and never start MATLAB.  No machine path is stored: file names are base names.
%
%   export_d4(OUTDIR, MMROOT, 'fop256') is the second part, to be run in a NEW MATLAB process after the
%   first: it adds REF.fop.far_* to the file, from the far-field fixture at engine model size 256.  That
%   deck's ray grid is 256, so it must not be read at model size 128 (the engine then traces a coarser
%   grid and the focal length it reports moves by 1e-6 relative); and a change of model size inside one
%   process is avoided.
%
%   Ported functions covered: seidel_seed, seidel_seed_nflip, tma_layout, field_grid, field_cross,
%   field_ring, first_order_properties, add_exit_pupil, append_rx (and their helper rx_blocks).
    dk = fullfile(outdir, 'decks');
    if ~isfolder(dk), mkdir(dk); end
    if nargin > 2 && strcmp(part, 'fop256')
        S = load(fullfile(outdir, 'd4_ref.mat'), 'REF');  REF = S.REF;
        far = fullfile(dk, 'Rx_Cass_FarField.in');
        macos.init(256);
        macos.load_rx(far);
        REF.fop.far_model = 256;
        REF.fop.far_default = macos.first_order_properties();
        REF.fop.far_det     = macos.first_order_properties(6);
        macos.intensity(6);
        REF.fop.far_det_after_int = macos.first_order_properties(6);
        save(fullfile(outdir, 'd4_ref.mat'), 'REF', '-v7');
        fprintf('export_d4: far-field first-order properties added at model size 256\n');
        return
    end
    REF = struct();
    REF.made = char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm'));
    REF.matlab = version;

    % ================= seidel_seed =================
    rc = @(f, m, beta) deal([2*f/m, 2*f*(1+beta)/(m^2-1)], (f/m)*(m-beta)/(m+1));
    [Rrc8, trc8]   = rc(8, 4, 0.125);
    [Rrc57, trc57] = rc(57.6, 10.4, 0.271);
    %      name              R                    t_between         D      convex ([] = not passed)  stop
    C = { 'korsch_f8',       [8 2 4],             [3 4.5],          1.0,   [],                       1
          'korsch_f8_stop2', [8 2 4],             [3 4.5],          1.0,   false(1,3),               2
          'korsch_f8_stop3', [8 2 4],             [3 4.5],          1.0,   false(1,3),               3
          'paraboloid',      2.0,                 zeros(1,0),       1.0,   false,                    1
          'rc_f8',           Rrc8,                trc8,             1.0,   [false true],             1
          'rc_f57',          Rrc57,               trc57,            1.0,   [false true],             1
          'rc_f8_3arg',      Rrc8,                trc8,             1.0,   [],                       1
          'rc_f8_stop2',     Rrc8,                trc8,             1.0,   [false true],             2
          'dyson5',          [0.700 0.125 0.152], [0.140 0.076],    0.070, [],                       1
          'neg_radius',      [8 -2 4],            [3 4.5],          1.0,   [],                       1
          'flags_ftt',       [8 2 4],             [3 4.5],          1.0,   [false true true],        1
          'flags_tff',       [8 2 4],             [3 4.5],          1.0,   [true false false],       1
          'four',            [8 2 4 3],           [3 4.5 1.0],      1.0,   [],                       1
          'four_stop2',      [8 2 4 3],           [3 4.5 1.0],      1.0,   false(1,4),               2
          'five',            [8 2 4 3 5],         [3 4.5 1.0 0.8],  1.0,   [],                       1
          'err_zeroR',       [8 0 4],             [3 4.5],          1.0,   [],                       1
          'err_dims',        [8 2 4],             3,                1.0,   [],                       1
          'err_convexdims',  [8 2 4],             [3 4.5],          1.0,   [true false],             1
          'err_stop',        [8 2 4],             [3 4.5],          1.0,   false(1,3),               4 };
    REF.seed = cell(1, size(C, 1));
    for i = 1:size(C, 1)
        s = struct('name', C{i,1}, 'R', C{i,2}, 't', C{i,3}, 'D', C{i,4}, ...
                   'convex_given', ~isempty(C{i,5}), 'convex', C{i,5}, 'stop', C{i,6}, 'err', '');
        try
            if isempty(C{i,5})
                [K, tf, EFL, S] = macos.design.seidel_seed(C{i,2}, C{i,3}, C{i,4});
            else
                [K, tf, EFL, S] = macos.design.seidel_seed(C{i,2}, C{i,3}, C{i,4}, C{i,5}, 'stop', C{i,6});
            end
            s.K = K;  s.t_focus = tf;  s.EFL = EFL;
            s.SI = S.SI;  s.SII = S.SII;  s.SIII = S.SIII;  s.SIV = S.SIV;
        catch ME
            s.err = ME.identifier;
        end
        REF.seed{i} = s;
    end

    % ================= seidel_seed_nflip =================
    C = { 'korsch_f8',  [8 2 4],             [3 4.5],        1.0,   []
          'dyson5',     [0.700 0.125 0.152], [0.140 0.076],  0.070, []
          'four',       [8 2 4 3],           [3 4.5 1.0],    1.0,   []
          'flags_ftf',  [8 2 4],             [3 4.5],        1.0,   [false true false]
          'flags_ftt',  [8 2 4],             [3 4.5],        1.0,   [false true true]
          'err_tooFew', [8 2],               3,              1.0,   []
          'err_dims',   [8 2 4],             3,              1.0,   [] };
    REF.nflip = cell(1, size(C, 1));
    for i = 1:size(C, 1)
        s = struct('name', C{i,1}, 'R', C{i,2}, 't', C{i,3}, 'D', C{i,4}, ...
                   'convex_given', ~isempty(C{i,5}), 'convex', C{i,5}, 'err', '');
        try
            if isempty(C{i,5})
                [K, tf, EFL] = macos.design.seidel_seed_nflip(C{i,2}, C{i,3}, C{i,4});
            else
                [K, tf, EFL] = macos.design.seidel_seed_nflip(C{i,2}, C{i,3}, C{i,4}, C{i,5});
            end
            s.K = K;  s.t_focus = tf;  s.EFL = EFL;
        catch ME
            s.err = ME.identifier;
        end
        REF.nflip{i} = s;
    end

    % ================= tma_layout =================
    Dd = 0.330/1.8;
    %      name             D     pfn   sfn     options (name-value cell)
    C = { 'default',        1.0,  2.0,  8.0,    {}
          'six_m',          6.0,  1.25, 20.0,   {}
          'dyson_default',  Dd,   1.0,  1.8,    {'secondary_mag',3.5,'int_focus_m',-0.125*Dd,'m3_behind_m',0.6*Dd}
          'dyson_tele_m1',  Dd,   1.0,  1.8,    {'secondary_mag',3.5,'int_focus_m',-0.125*Dd,'telecentric',true}
          'tele_m2_2p5',    Dd,   1.0,  1.8,    {'secondary_mag',2.5,'int_focus_m',-0.125*Dd,'telecentric',true,'stop','M2'}
          'tele_m2_3p5',    Dd,   1.0,  1.8,    {'secondary_mag',3.5,'int_focus_m',-0.125*Dd,'telecentric',true,'stop','M2'}
          'tele_m2_5',      Dd,   1.0,  1.8,    {'secondary_mag',5,'int_focus_m',-0.125*Dd,'telecentric',true,'stop','M2'}
          'tele_m2_8',      Dd,   1.0,  1.8,    {'secondary_mag',8,'int_focus_m',-0.125*Dd,'telecentric',true,'stop','M2'}
          'calib_parent',   0.2,  1.0,  1.7133, {'secondary_mag',3.5,'int_focus_m',-0.125*0.2,'telecentric',true}
          'stop_m2_plain',  1.0,  2.0,  8.0,    {'stop','M2'}
          'late_focus',     1.0,  1.5,  12.0,   {'secondary_mag',5,'int_focus_m',0.1,'m3_behind_m',0.9}
          'slow_feed',      1.0,  2.0,  30.0,   {'secondary_mag',12,'m3_behind_m',1.5}
          'probe_fast_sys', 1.0,  2.0,  0.5,    {}
          'probe_m3_close', 1.0,  2.0,  8.0,    {'m3_behind_m',-0.10}
          'tele_default',   1.0,  2.0,  8.0,    {'telecentric',true}
          'err_mag',        1.0,  2.0,  8.0,    {'secondary_mag',1}
          'err_cass',       1.0,  2.0,  8.0,    {'int_focus_m',100}
          'err_order',      1.0,  2.0,  8.0,    {'m3_behind_m',-1} };
    REF.tma = cell(1, size(C, 1));
    for i = 1:size(C, 1)
        o = C{i,5};
        s = struct('name', C{i,1}, 'D', C{i,2}, 'primary_fnum', C{i,3}, 'system_fnum', C{i,4}, 'err', '');
        s.opt_names = o(1:2:end);  s.opt_values = o(2:2:end);
        try
            [R, t, info] = macos.design.tma_layout(C{i,2}, C{i,3}, C{i,4}, o{:});
            s.R = R;  s.t = t;  s.info = info;
        catch ME
            s.err = ME.identifier;
        end
        REF.tma{i} = s;
    end

    % ================= field sets =================
    C = { 'grid',  {0.01},                                  % default n = 3
          'grid',  {0.01, 3, 'origin', false}
          'grid',  {1.0, 3, 'units', 'arcmin'}
          'grid',  {0.02, 5}
          'grid',  {0.02, 4}
          'grid',  {0.02, 1}
          'grid',  {2, 3, 'units', 'arcmin', 'origin', false}
          'grid',  {0.02, 2}
          'grid',  {0.02, 6}
          'grid',  {0.0123, 7}
          'grid',  {0.0371, 11}
          'grid',  {7.3, 13, 'units', 'arcmin'}
          'cross', {0.0123, 7}
          'cross', {0.0371, 10}
          'cross', {7.3, 15, 'units', 'arcmin', 'origin', false}
          'cross', {0.01}                                   % default n = 5
          'cross', {0.01, 3, 'origin', false}
          'cross', {2, 3, 'units', 'arcmin'}
          'cross', {0.01, 4}
          'cross', {0.01, 1}
          'ring',  {0.01}
          'ring',  {2.5, 'units', 'arcmin', 'inner', 0}
          'ring',  {0.01, 'n', 6, 'inner', 0.3, 'n_inner', 4}
          'ring',  {0.01, 'n_inner', 0}
          'ring',  {0.01, 'n', 1, 'n_inner', 1} };
    REF.field = cell(1, size(C, 1));
    for i = 1:size(C, 1)
        a = C{i,2};
        npos = find(cellfun(@ischar, a), 1) - 1;  if isempty(npos), npos = numel(a); end
        s = struct('kind', C{i,1}, 'err', '');
        s.pos = a(1:npos);  s.opt_names = a(npos+1:2:end);  s.opt_values = a(npos+2:2:end);
        try
            switch C{i,1}
                case 'grid',  s.F = macos.design.field_grid(a{:});
                case 'cross', s.F = macos.design.field_cross(a{:});
                case 'ring',  s.F = macos.design.field_ring(a{:});
            end
        catch ME
            s.err = ME.identifier;
        end
        REF.field{i} = s;
    end

    % ================= first_order_properties =================
    shared = fullfile(fileparts(mmroot), 'pymacos', 'tests', 'Rx');
    local  = fullfile(mmroot, 'tests', 'Rx');
    far  = fullfile(dk, 'Rx_Cass_FarField.in');   copyfile(fullfile(shared, 'Rx_Cass_FarField.in'), far);
    cass = fullfile(dk, 'Rx_Cass_Zemax.in');      copyfile(fullfile(local,  'Rx_Cass_Zemax.in'),    cass);
    two  = fullfile(dk, 'Rx_TwoSheetTMA.in');     copyfile(fullfile(local,  'Rx_TwoSheetTMA.in'),   two);
    macos.init(128);
    macos.load_rx(cass);                          % the far-field deck: see part 'fop256'
    REF.fop.cass_default = macos.first_order_properties();

    % ================= add_exit_pupil =================
    txt = fileread(cass);
    notfp  = fullfile(dk, 'cass_notfp.in');
    put_(notfp, regexprep(txt, '(?m)^(\s*Element=\s*)FocalPlane', '$1Reference', 'once'));
    nostop = fullfile(dk, 'cass_nostop.in');
    t = regexprep(txt, '(?m)^\s*ApStop=[^\n]*\n', '', 'once');
    assert(isempty(regexp(t, '(?m)^\s*ApStop=', 'once')));
    put_(nostop, t);
    noterm = fullfile(dk, 'cass_noterm.in');
    i = regexp(txt, '(?m)^%\s*Output Coordinate System', 'once');
    if isempty(i), i = regexp(txt, '(?m)^\s*nOutCord=', 'once'); end
    put_(noterm, txt(1:i-1));
    auto_in = fullfile(dk, 'cass_auto.in');  copyfile(cass, auto_in);
    %      name            input     output ('' = the default name)  options
    C = { 'default',       cass,     'xp_default.in',   {}
          'field',         cass,     'xp_field.in',     {'field_rad', 2.908882e-4}
          'mode0',         cass,     'xp_mode0.in',     {'mode', 0}
          'mode1',         cass,     'xp_mode1.in',     {'mode', 1}
          'stop_elt',      nostop,   'xp_stopelt.in',   {'stop_elt', 1}
          'auto_name',     auto_in,  '',                {}
          'two_sheet',     two,      'xp_twosheet.in',  {}
          'two_field',     two,      'xp_twofield.in',  {'field_rad', 2.908882e-4}
          'two_mode0',     two,      'xp_twomode0.in',  {'mode', 0}
          'two_mode1',     two,      'xp_twomode1.in',  {'mode', 1}
          'two_big_mode0', two,      'xp_twobig0.in',   {'field_rad', 5e-3, 'mode', 0}
          'two_big_mode1', two,      'xp_twobig1.in',   {'field_rad', 5e-3, 'mode', 1}
          'err_notFP',     notfp,    'xp_e1.in',        {}
          'err_hasPupil',  fullfile(dk, 'xp_default.in'), 'xp_e2.in', {}
          'err_noStop',    nostop,   'xp_e3.in',        {}
          'err_terminator', noterm,  'xp_e4.in',        {} };
    REF.xp = cell(1, size(C, 1));
    for i = 1:size(C, 1)
        o = C{i,4};
        [~, nm, ex] = fileparts(C{i,2});
        s = struct('name', C{i,1}, 'rx_in', [nm ex], 'rx_out', C{i,3}, 'err', '');
        s.opt_names = o(1:2:end);  s.opt_values = o(2:2:end);
        try
            if isempty(C{i,3})
                info = macos.design.add_exit_pupil(C{i,2}, '', o{:}, 'init', false, 'verbose', false);
            else
                info = macos.design.add_exit_pupil(C{i,2}, fullfile(dk, C{i,3}), o{:}, 'init', false, 'verbose', false);
            end
            [~, nm, ex] = fileparts(info.rx_out);
            info.rx_out = [nm ex];                 % base name only: no machine path in the file
            s.info = info;
        catch ME
            s.err = ME.identifier;
        end
        REF.xp{i} = s;
    end

    % ================= append_rx =================
    % The decks of tests/tAppendRx.m: a small three-mirror telescope (metres), a millimetre bench, and
    % a metre bench placed on the telescope's exit chief ray.
    macos.init(128);
    tel = macos.design.Telescope('family', 'TMA', 'aperture_diameter_m', 1.0, 'model_size', 128, ...
        'wavelength_m', 500e-9, 'grid_npts', 21);
    tel.set_base_sphere(true);
    tel.add_mirror('M1', 'radius_m', 6.4, 'spacing_after_m', 2.9, 'tilt_deg', -5.6);
    tel.add_mirror('M2', 'radius_m', 0.633, 'spacing_after_m', 2.33, 'tilt_deg', 5.9, 'convex', true);
    tel.add_mirror('M3', 'radius_m', 0.583, 'spacing_after', 'derive', 'tilt_deg', 8.0);
    tel.add_focal_plane('FP');
    tel.build();
    tel_in = fullfile(dk, 'ap_tel.in');  tel.save(tel_in);

    b = macos.design.Bench('mmbench', 'aperture', 0.05, 'ngridpts', 11);
    b.add_mirror(100, 'name', 'FoldA');  b.add_detector(100, 'DetA');
    mm_in = fullfile(dk, 'ap_mmbench.in');  b.emit(mm_in);

    macos.init(128);
    n0 = macos.load_rx(tel_in);
    s0 = macos.trace(n0);
    r0 = macos.get_ray_info(s0.nRays);
    REF.ap.base = struct('n', n0, 'nRays', s0.nRays, 'npass', nnz(logical(r0.ok_pass) & logical(r0.ok_trace)));
    p = r0.pos(:,1);  d = r0.dir(:,1);
    b = macos.design.Bench('back', 'baseunits', 'm', 'pos', p - 0.5*d, 'dir', d, ...
        'wavelen', 500e-9, 'aperture', 0.05, 'ngridpts', 11);
    b.add_reference(0.5, 'Relay');  b.add_detector(0.4, 'Science');
    back_in = fullfile(dk, 'ap_back.in');  b.emit(back_in);

    txt = fileread(tel_in);
    i = regexp(txt, '(?m)^%\s*Output Coordinate System', 'once');
    tel_noterm = fullfile(dk, 'ap_tel_noterm.in');  put_(tel_noterm, txt(1:i-1));

    %      name            base        add       output              options
    C = { 'spliced',       tel_in,     back_in,  'ap_spliced.in',    {'drop_base_tail', 1, 'rename', 'bk'}
          'plain',         tel_in,     back_in,  'ap_plain.in',      {}
          'drop_head',     tel_in,     back_in,  'ap_drophead.in',   {'drop_add_head', 1}
          'both_drops',    tel_in,     back_in,  'ap_bothdrops.in',  {'drop_base_tail', 1, 'drop_add_head', 1, 'rename', 'x'}
          'self',          tel_in,     tel_in,   'ap_self.in',       {'drop_base_tail', 1}
          'err_units',     tel_in,     mm_in,    'ap_e1.in',         {}
          'err_terminator', tel_noterm, tel_in,  'ap_e2.in',         {}
          'err_drop_tail', tel_in,     back_in,  'ap_e3.in',         {'drop_base_tail', 99}
          'err_drop_head', tel_in,     back_in,  'ap_e4.in',         {'drop_add_head', 99} };
    REF.ap.cases = cell(1, size(C, 1));
    for i = 1:size(C, 1)
        o = C{i,5};
        [~, nb, eb] = fileparts(C{i,2});  [~, na, ea] = fileparts(C{i,3});
        s = struct('name', C{i,1}, 'base', [nb eb], 'add', [na ea], 'out', C{i,4}, 'err', '', 'errmsg', '');
        s.opt_names = o(1:2:end);  s.opt_values = o(2:2:end);
        try
            info = macos.design.append_rx(C{i,2}, C{i,3}, fullfile(dk, C{i,4}), o{:});
            info.out = C{i,4};
            s.info = info;
            macos.init(128);
            n1 = macos.load_rx(fullfile(dk, C{i,4}));
            s1 = macos.trace(n1);
            r1 = macos.get_ray_info(s1.nRays);
            s.engine = struct('n', n1, 'nRays', s1.nRays, 'npass', nnz(logical(r1.ok_pass) & logical(r1.ok_trace)));
        catch ME
            s.err = ME.identifier;
            if isempty(ME.identifier), s.errmsg = 'assert'; end
        end
        REF.ap.cases{i} = s;
    end

    save(fullfile(outdir, 'd4_ref.mat'), 'REF', '-v7');
    fprintf('export_d4: wrote %s and %d decks\n', 'd4_ref.mat', numel(dir(fullfile(dk, '*.in'))));
end

function put_(f, txt)
    fid = fopen(f, 'w');  assert(fid > 0);  fprintf(fid, '%s', txt);  fclose(fid);
end
