function export_d5_trace(outdir, mmroot, names)
%EXPORT_D5_TRACE  Known answers for slice S4 of step D5 of the design port (the Telescope class's load and
%   trace: build with its load, trace_at_field, ray_bundle, image_points, center_focal_plane).  This export RUNS
%   THE ENGINE (each case at its own model size).
%
%   export_d5_trace(OUTDIR, MMROOT) writes OUTDIR/d5_trace.mat (one variable REF, format v7, no machine path).
%   MMROOT is the library's folder (app/mmacos of a macos checkout).  NAMES (optional) is a cell of case names
%   of d5_case.m; the default is the list below.
%
%   REF.(name), in the order the calls were made on ONE object:
%     .how                      the calls that made the telescope, as text (d5_case)
%     .fxy, .F                  the field offset of step 3 (1 x 2, rad) and the fields of step 4 (K x 2, rad)
%     1. rx = t.build()
%     .build.txt .spec .nelt    the deck's text, the spec (without rx_path) and macos.num_elt()
%     .build.ray                macos.trace(nelt) then macos.get_ray_info: nRays, rmsWFE, pos, dir, opl,
%                               ok_trace, ok_pass
%     2. B = t.ray_bundle('fields', [0 0; fxy])
%     .bundle                   B as returned (nelt, fields, pos{f}, ok{f}, pup, nray)
%     .bundle_spec              the spec after it (without rx_path)
%     .bundle_ray               macos.get_ray_info(B.nray) with NO trace call: the state ray_bundle leaves
%     3. t.trace_at_field(fxy), then t.trace_at_field([])
%     .taf.txt .spec .ray       the deck it wrote, the spec, and get_ray_info with no trace call
%     .taf0.txt .spec .ray      the same after the restore
%     4. T = t.image_points(F)
%     .ip.T .spec               the landing points (3 x K, NaN where the chief is lost) and the spec after
%     .ip.ray                   macos.trace(nelt) then get_ray_info: the design image_points leaves loaded
%     5. d = t.center_focal_plane()
%     .cfp.err                  '' or the identifier of the error it raised
%     .cfp.d .spec              the offset and the spec after (absent when it raised)
%     .cfp.ray                  get_ray_info with no trace call (absent when it raised)
%     .cfp.txt                  the deck of t.build('', 'init', false) after it, and
%     .cfp.ray2                 macos.trace(nelt) then get_ray_info on that deck
    run(fullfile(mmroot, 'mmacos_setup.m'));
    if nargin < 3 || isempty(names)
        names = {'cass', 'cass_hole', 'cass_bias', 'tma_fp', 'tma_bias_decenter', 'tma_fold', 'tma_two_folds', ...
                 'tma_freeform', 'sz_tma', 'four_mirror', 'tma', 'mersenne'};
    end
    REF = struct();
    fxy = [2e-4 -3e-4];
    F   = [0 0; 2e-4 0; 0 -2e-4; 5e-4 5e-4; 0.4 0];
    for i = 1:numel(names)
        [t, how] = d5_case(names{i});
        REF.(names{i}) = one_(t, how, fxy, F);
        fprintf('export_d5_trace: %-18s %2d elements, %4d rays, center_focal_plane: %s\n', names{i}, ...
                REF.(names{i}).build.nelt, REF.(names{i}).build.ray.nRays, REF.(names{i}).cfp.err);
    end
    save(fullfile(outdir, 'd5_trace.mat'), 'REF', '-v7');
    fprintf('export_d5_trace: %d cases saved\n', numel(fieldnames(REF)));
end

% =========================================================================
function R = one_(t, how, fxy, F)
    R = struct('how', how, 'fxy', fxy, 'F', F);

    rx = t.build();
    R.build.txt  = fileread(rx);
    R.build.spec = nopath_(t.spec);
    R.build.nelt = macos.num_elt();
    R.build.ray  = traced_(R.build.nelt);

    B = t.ray_bundle('fields', [0 0; fxy]);
    R.bundle      = B;
    R.bundle_spec = nopath_(t.spec);
    R.bundle_ray  = info_(B.nray);

    t.trace_at_field(fxy);
    R.taf.txt  = fileread(t.spec.rx_path);
    R.taf.spec = nopath_(t.spec);
    R.taf.ray  = info_(B.nray);
    t.trace_at_field([]);
    R.taf0.txt  = fileread(t.spec.rx_path);
    R.taf0.spec = nopath_(t.spec);
    R.taf0.ray  = info_(B.nray);

    R.ip.T    = t.image_points(F);
    R.ip.spec = nopath_(t.spec);
    R.ip.ray  = traced_(numel(t.spec.elt));

    R.cfp = struct('err', '');
    try
        R.cfp.d    = t.center_focal_plane();
        R.cfp.spec = nopath_(t.spec);
        R.cfp.ray  = info_(B.nray);
    catch ME
        R.cfp.err = ME.identifier;
    end
    rx = t.build('', 'init', false);
    R.cfp.txt  = fileread(rx);
    R.cfp.ray2 = traced_(numel(t.spec.elt));
end

function r = traced_(k)
%TRACED_  macos.trace(k), then the rays.
    s = macos.trace(k);
    r = info_(s.nRays);
    r.nRays = s.nRays;  r.rmsWFE = s.rmsWFE;
end

function r = info_(n)
%INFO_  macos.get_ray_info(n) with no trace call before it.
    ri = macos.get_ray_info(n);
    r = struct('pos', ri.pos, 'dir', ri.dir, 'opl', ri.opl, 'ok_trace', ri.ok_trace, 'ok_pass', ri.ok_pass);
end

function sp = nopath_(sp)
%NOPATH_  The spec without rx_path (a temporary file's name, this machine's).
    if isfield(sp, 'rx_path'), sp = rmfield(sp, 'rx_path'); end
end
