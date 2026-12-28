function export_d5_apertures(outdir, mmroot, only)
%EXPORT_D5_APERTURES  Known answers for slice S9 of step D5 of the design port (the Telescope class's apertures:
%   aperture_full_field, apply_full_field_apertures, realize_apertures, aperture_center,
%   clear_realized_apertures, with obs_frame_).  This export RUNS THE ENGINE.
%
%   export_d5_apertures(OUTDIR, MMROOT) writes OUTDIR/d5_apertures.mat (one variable REF, format v7, no machine
%   path).  MMROOT is the library's folder (app/mmacos of a macos checkout).  ONLY (optional): a cell of run names.
%
%   A "state" is .spec (the object's spec without rx_path) and .txt (the deck the object last wrote).
%   A "wavefront" is [W, M, rms] = t.wavefront(): .W .M .rms.
%
%   REF.(run), a telescope of d5_case.m and these calls in this order on ONE object:
%     .base .prep       the telescope; what was done first, as text: '' nothing; 'fp3' = t.set_field_points(
%                       [0 0; 3e-4 0; 0 -3e-4]); 'fp3_pupil' = that, then t.build(), t.add_pupil()
%     .fields           the K x 2 field list given to the calls below that take 'fields' ([] = none given)
%     1. t.build()
%     2. rep = t.aperture_full_field('quiet', true)                        .aff.rep (struct array)
%        the text t.aperture_full_field() prints                          .aff.printed
%        rep = t.aperture_full_field('fields', F, 'margin', 0.1, 'quiet', true), F = .fields_abs (K x 2, absolute
%        angles as that method takes them); only where .fields is not []   .aff.rep_fields
%        the state after                                                  .aff.state
%     3. rep = t.apply_full_field_apertures('quiet', true)                 .apply.rep, .apply.state
%        [c, hw, xo, yo] = t.aperture_center(k) for every element k        .apply.center (struct array c hw xo yo;
%                                                                          each [] where the element has no aperture)
%        the wavefront after                                              .apply.w
%     4. rep = t.apply_full_field_apertures('quiet', true, 'skip', {'M2'}, 'only', {'M1','M2','M3'}, 'margin', 0.2)
%                                                                          .apply2.rep, .apply2.state
%     5. t.clear_realized_apertures()                                      .cleared.state
%     6. scan = t.realize_apertures('quiet', true)                         .real.scan, .real.state
%        the same for every element                                       .real.center
%        the wavefront after                                              .real.w
%     7. the text of scan = t.realize_apertures() (a second call: it starts from the clean design)
%                                                                          .real2.printed, .real2.scan, .real2.state
%     8. scan = t.realize_apertures('quiet', true, 'metric', 'refsphere', 'fields_arcmin', [0 1 2], 'margin', 0.1)
%                                                                          .real3.scan, .real3.state
%     9. scan = t.realize_apertures('quiet', true, 'fields', G), G = .fields_abs; only where .fields is not []
%                                                                          .real4.scan, .real4.state
%    10. t.clear_realized_apertures()                                      .cleared2.state, .cleared2.w (wavefront)
%   An error stops the run at its step: .err is its identifier and .err_step the step's number ('' and 0 else).
%
%   REF.frames: obs_frame_ is private; aperture_center returns its xo, yo.  For a list of surface normals PSI
%   (3 x N, not unit), a struct array .psi .xo .yo from a telescope whose first element's psi was set to each
%   in turn and given a circular aperture, through a saved spec read back (Telescope.load_spec).
    run(fullfile(mmroot, 'mmacos_setup.m'));
    if nargin < 3, only = {}; end
    F3 = [0 0; 3e-4 0; 0 -3e-4; -2e-4 2e-4];
    runs = {
        'p01_tma',       'tma_fp',            '',          []
        'p02_tma_fp3',   'tma_fp',            'fp3',       F3
        'p03_bias_dec',  'tma_bias_decenter', 'fp3',       F3
        'p04_fold',      'tma_fold',          'fp3',       F3
        'p05_sz',        'sz_tma',            '',          F3
        'p06_cass',      'cass',              'fp3',       []
        'p07_hole',      'cass_hole',         '',          F3
        'p08_afocal',    'mersenne',          'fp3',       F3
        'p09_pupil',     'tma_fp',            'fp3_pupil', []
        'p10_four',      'four_mirror',       '',          []
        };
    REF = struct();
    for i = 1:size(runs, 1)
        if ~isempty(only) && ~any(strcmp(runs{i,1}, only)), continue; end
        R = run_(runs{i,2}, runs{i,3}, runs{i,4});
        REF.(runs{i,1}) = R;
        if isempty(R.err)
            fprintf('export_d5_apertures: %-13s wfe %s waves; with apertures rms %.4e m\n', runs{i,1}, mat2str(R.real.scan.wfe, 5), R.real.w.rms);
        else
            fprintf('export_d5_apertures: %-13s ERROR at step %d: %s\n', runs{i,1}, R.err_step, R.err);
        end
    end
    if isempty(only)
        REF.frames = frames_();
    end
    save(fullfile(outdir, 'd5_apertures.mat'), 'REF', '-v7');
    fprintf('export_d5_apertures: %d entries saved\n', numel(fieldnames(REF)));
end

% =========================================================================
function R = run_(base, prep, F)
    t = d5_case(base);
    R = struct('base', base, 'prep', prep, 'fields', F, 'fields_abs', [], 'err', '', 'err_step', 0);
    if any(strcmp(prep, {'fp3', 'fp3_pupil'})), t.set_field_points([0 0; 3e-4 0; 0 -3e-4]); end
    step = 1;
    try
        t.build();
        if strcmp(prep, 'fp3_pupil'), t.add_pupil(); end
        by = 0;  if isfield(t.spec, 'field_bias'), by = t.spec.field_bias; end
        if ~isempty(F), R.fields_abs = [F(:,1), by + F(:,2)]; end
        nE = numel(t.spec.elt);

        step = 2;
        R.aff.rep     = t.aperture_full_field('quiet', true);
        R.aff.printed = evalc('t.aperture_full_field();');
        if ~isempty(F)
            R.aff.rep_fields = t.aperture_full_field('fields', R.fields_abs, 'margin', 0.1, 'quiet', true);
        end
        R.aff.state = state_(t);

        step = 3;
        R.apply.rep    = t.apply_full_field_apertures('quiet', true);
        R.apply.state  = state_(t);
        R.apply.center = centers_(t, nE);
        R.apply.w      = wf_(t);

        step = 4;
        R.apply2.rep   = t.apply_full_field_apertures('quiet', true, 'skip', {'M2'}, 'only', {'M1','M2','M3'}, 'margin', 0.2);
        R.apply2.state = state_(t);

        step = 5;
        t.clear_realized_apertures();
        R.cleared.state = state_(t);

        step = 6;
        R.real.scan   = t.realize_apertures('quiet', true);
        R.real.state  = state_(t);
        R.real.center = centers_(t, nE);
        R.real.w      = wf_(t);

        step = 7;
        [R.real2.printed, R.real2.scan] = evalc('t.realize_apertures()');
        R.real2.state = state_(t);

        step = 8;
        R.real3.scan  = t.realize_apertures('quiet', true, 'metric', 'refsphere', 'fields_arcmin', [0 1 2], 'margin', 0.1);
        R.real3.state = state_(t);

        step = 9;
        if ~isempty(F)
            R.real4.scan  = t.realize_apertures('quiet', true, 'fields', R.fields_abs);
            R.real4.state = state_(t);
        end

        step = 10;
        t.clear_realized_apertures();
        R.cleared2.state = state_(t);
        R.cleared2.w     = wf_(t);
    catch ME
        R.err = ME.identifier;  R.err_step = step;
        if isempty(R.err), R.err = ['(no identifier) ' ME.message]; end
    end
end

function C = centers_(t, nE)
    C = struct('c', {}, 'hw', {}, 'xo', {}, 'yo', {});
    for k = 1:nE
        [c, hw, xo, yo] = t.aperture_center(k);
        C(k) = struct('c', c, 'hw', hw, 'xo', xo, 'yo', yo);
    end
end

function S = wf_(t)
    [W, M, rms] = t.wavefront();
    S = struct('W', W, 'M', M, 'rms', rms);
end

function S = state_(t)
    sp = t.spec;
    S = struct('txt', '');
    if isfield(sp, 'rx_path')
        if ~isempty(sp.rx_path), S.txt = fileread(sp.rx_path); end
        sp = rmfield(sp, 'rx_path');
    end
    S.spec = sp;
end

function Fr = frames_()
%FRAMES_  obs_frame_ through aperture_center, for normals that reach each of its branches.
    PSI = [0 0 -1; 0 0 1; 1 0 0; -1 0 0; 0 1 0; 0 -1 0; 1 1 1; -1 -1 -1; 0.3 -0.2 0.9; 0 0.6 -0.8; ...
           2 0 0; 0.95 0.05 0; 1e-13 0 1; 0.1 0.2 -3].';
    Fr = struct('psi', {}, 'xo', {}, 'yo', {});
    t0 = d5_case('tma_fp');  t0.build('', 'validate', false);
    for i = 1:size(PSI, 2)
        spec = t0.spec;
        spec.elt(1).psi = PSI(:,i).';
        spec.elt(1).ap  = [0.2 0.01 0.02];
        f = [tempname '.mat'];  save(f, 'spec');
        t = macos.design.Telescope.load_spec(f);  delete(f);
        [~, ~, xo, yo] = t.aperture_center(1);
        Fr(i) = struct('psi', PSI(:,i).', 'xo', xo, 'yo', yo);
    end
end
