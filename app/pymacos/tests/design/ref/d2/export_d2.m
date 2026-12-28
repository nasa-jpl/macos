function export_d2(outdir, mmroot, do_run)
%EXPORT_D2  Known answers for step D2 of the design port (the port's plan, a working note, not in this repository): two runs of the
%   library's offset imager (templates/10_telescopes/offset_imager), all five stages each.
%
%   export_d2(OUTDIR, MMROOT) runs both cases into OUTDIR/d2a and OUTDIR/d2c and then rewrites each
%   NAME_run.mat without machine paths (format v7).  MMROOT is the library's folder (app/mmacos of a macos
%   checkout).  export_d2(OUTDIR, MMROOT, false) skips the runs and only rewrites the two .mat files that
%   are already there.  Run once by the lead; the Python tests read the files and never start MATLAB.
%
%   Both cases are the small instance of the MATLAB test tests/tOffsetImager.m (aperture 0.2 m, F/2.5,
%   a 10 x 10 degree box 12 degrees off axis, spacings [-0.10 0 1.10] m), run through stages 1 to 5:
%     d2a  7 iterations a stage, a 5 x 5 map, no pinned exit direction
%     d2c  5 iterations a stage, a 3 x 3 map, the exit direction pinned to [0 0 -1]
    if nargin < 3, do_run = true; end
    if do_run
        run(fullfile(mmroot, 'mmacos_setup.m'));
        addpath(fullfile(mmroot, 'templates', '10_telescopes', 'offset_imager'));
        [A, C] = cases_();
        A.outdir = fullfile(outdir, 'd2a');  offset_imager(A);
        C.outdir = fullfile(outdir, 'd2c');  offset_imager(C);
    end
    for tag = {'d2a', 'd2c'}
        f = fullfile(outdir, tag{1}, [tag{1} '_run.mat']);
        S = load(f, 'OUT');
        OUT = strip_(S.OUT); %#ok<NASGU>
        save(f, 'OUT', '-v7');
        fprintf('export_d2: %s rewritten without paths\n', [tag{1} '_run.mat']);
    end
end

function [A, C] = cases_()
    base = struct('name','t4smoke', 'EPD_m',0.200, 'Fno',2.5, 'box_deg',[10 10], 'offset_deg',12, ...
        'z_m1_m',1.0, 'spacings_m',[-0.10 0 1.10], 'seed_R1_m',15, 'nsolve',3, 'sampling',21);
    A = base;  A.tag = 'd2a';  A.stages = 1:5;  A.gn_iters = 7;  A.map_n = 5;
    C = base;  C.tag = 'd2c';  C.stages = 1:5;  C.gn_iters = 5;  C.map_n = 3;  C.exit_dir = [0 0 -1];
end

function v = strip_(v)
%STRIP_  Every text value that holds a folder separator becomes its base name (file name with extension).
    if isstruct(v)
        fn = fieldnames(v);
        for k = 1:numel(v)
            for i = 1:numel(fn)
                v(k).(fn{i}) = strip_(v(k).(fn{i}));
            end
        end
    elseif iscell(v)
        for k = 1:numel(v), v{k} = strip_(v{k}); end
    elseif (ischar(v) || isstring(v)) && isscalar(string(v)) && contains(string(v), filesep)
        [~, n, e] = fileparts(char(v));
        v = [n e];
    end
end
