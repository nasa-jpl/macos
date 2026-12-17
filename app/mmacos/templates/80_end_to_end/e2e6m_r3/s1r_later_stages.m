function OUT = s1r_later_stages(opts)
%S1R_LATER_STAGES  Round 1's later stages, run on the round-3 telescope,
%   and what moved.
%
%   Round 3 changes the telescope and one back-end number (the
%   collimator's focal length, so the collimated pupil keeps round 1's
%   47.3 mm).  This runs round 1's own runners -- segmentation, the back
%   end and its APLC, the imager leg, the sensitivities, the drift time
%   series, the apodizer ladder -- pointed at THIS directory, where
%   s1r_telescope left s1_telescope.in and s1_run.mat under round 1's
%   names.  The runners are round 1's own, so a number that moves is the
%   telescope's.  Two defects in them had to be mended first, and neither
%   moves a round-1 number: s3_backend declared a local function twice
%   (a parse error), and s5_timeseries took its rows from the nonzero
%   pixels of the nominal map, which drops a valid pixel that reads
%   exactly zero (this telescope has six); it now reads the harvest's own
%   valid-ray mask, the same pixels wherever the old test passed.
%
%   Then it reads the same lines out of round 1's committed reports and
%   this run's, side by side, and writes s1r_later_stages.txt.
%
%   s3_train_fig (round 1's layout renders) is not run: it draws the
%   decks in its own directory.
%
%   OUT = S1R_LATER_STAGES()                       run all, then compare
%   OUT = S1R_LATER_STAGES('stages',{'s3_coro'})   run a subset
%   OUT = S1R_LATER_STAGES('compare_only',true)    re-read the reports
%
%   About 45 minutes (the sensitivities are 28 of them).  The coronagraph
%   stages run at model 1024: allow 16 GB for the whole run in one
%   session, or run the apodizer ladder ('stages',{'s3b_apodizer'}) in a
%   session of its own (14 GB was not enough for all of it at once).
%
%   See also S1R_TELESCOPE, E2E6M_R3_PARAMS, ../e2e6m/README.md.
    arguments
        opts.stages (1,:) cell = {'s2_segmentation','s3_coro','s3_imager', ...
                                  's4_sensitivities','s5_timeseries', ...
                                  's3b_pupil','s3b_apodizer'}
        opts.compare_only (1,1) logical = false
    end
    here = fileparts(mfilename('fullpath'));
    setup_(here);
    P = e2e6m_r3_params();
    f1 = fullfile(P.outdir, 's1_run.mat');
    assert(isfile(f1), 's1r_later_stages: run s1r_telescope first (no %s).', f1);
    S = load(f1);
    im = P.im;                                   % the imager report reprints S1's record
    im.s1_wfe_ref = round(max(S.OUT.map.rms_tilt), 4);
    over = struct('outdir',P.outdir, 'tel',P.tel, 'bk',P.bk, 'im',im);

    ran = struct('stage',{}, 'ok',{}, 'minutes',{}, 'message',{});
    if ~opts.compare_only
        for i = 1:numel(opts.stages)
            t0 = tic;  ok = true;  msg = '';
            try
                feval(opts.stages{i}, over);
            catch err
                ok = false;  msg = regexprep(err.message, '\s+', ' ');
            end
            close all force
            ran(end+1) = struct('stage',opts.stages{i}, 'ok',ok, ...
                                'minutes',toc(t0)/60, 'message',msg); %#ok<AGROW>
            fprintf('\n[later stages] %s: %s (%.1f min)%s\n', opts.stages{i}, ...
                    tern_(ok,'ran','FAILED'), toc(t0)/60, tern_(ok,'',[' -- ' msg]));
        end
    end

    % ---- the same lines, round 1 against round 3 -------------------------
    Q = { ...
      'S1  focal ratio',                       's1_report.txt',        'EFL [\d.]+ m -> f/([\d.]+)\s+\[', 1; ...
      'S1  f/# gate',                          's1_report.txt',        'EFL [\d.]+ m -> f/[\d.]+\s+\[(\w+)\]', 1; ...
      'S1  dense map, -tilt max (waves)',      's1_report.txt',        '-tilt max ([\d.]+) waves', 1; ...
      'S1  shroud (m)',                        's1_report.txt',        '^\s+shroud ([\d.]+) m diameter', 1; ...
      'S1  bodies clear',                      's1_report.txt',        'clearance (\d+/\d+) bodies clear', 1; ...
      'S2  rays through the bare segments',    's2_report.txt',        'bare segmented: \d+ src rays, (\d+) pass', 1; ...
      'S2  rays through the apertures',        's2_report.txt',        'physical apertures[^:]*: (\d+) pass', 1; ...
      'S2  one-segment poke gate',             's2_report.txt',        'ratio out/in \S+\s+\[(\w+)\]', 1; ...
      'S3  f/# fed to the back end',           's3_seg_report.txt',    'feeding f/([\d.]+)', 1; ...
      'S3  collimated pupil (m)',              's3_seg_report.txt',    'collimated pupil ([\d.]+) m', 1; ...
      'S3  rays through the full train',       's3_seg_report.txt',    '(\d+/\d+) rays pass \(telescope', 1; ...
      'S3  shroud, full train (m)',            's3_seg_report.txt',    'shroud on the full train: ([\d.]+) m', 1; ...
      'S3b dark zone mean, segmented',         's3_coro_report.txt',   'APLC dark zone 3-15 lambda/D: mean (\S+),', 1; ...
      'S3b dark zone mean, monolithic',        's3_coro_report.txt',   'APLC dark zone 3-15 lambda/D: mean (\S+),', 2; ...
      'S3b gap cost (ratio of the means)',     's3_coro_report.txt',   'dark-zone mean\s+segmented \S+\s+monolithic \S+\s+ratio ([\d.]+)x', 1; ...
      'S3c imager rms WFE (waves)',            's3_imager_report.txt', 'rms WFE ([\d.]+) waves', 1; ...
      'S3c imager Strehl',                     's3_imager_report.txt', 'Strehl ([\d.]+) \(exact', 1; ...
      'S3c shroud, both legs (m)',             's3_imager_report.txt', 'BOTH legs together ([\d.]+) m', 1; ...
      'S4  segment Jacobian condition',        's4_report.txt',        'segment-only: \S+\s+cond\+ (\S+)', 1; ...
      'S5  engine vs model, controlled DOFs',  's5_report.txt',        'worst over CONTROLLED DOFs\s+(\S+)\s+\[', 1; ...
      'S5  uncorrected contrast, start',       's5_report.txt',        'WFE \S+ -> \S+ waves; contrast (\S+) ->', 1; ...
      'S5  uncorrected contrast, end',         's5_report.txt',        'WFE \S+ -> \S+ waves; contrast \S+ -> (\S+)', 1; ...
      'S5  corrected contrast, end',           's5_report.txt',        'WFE \S+ -> \S+ waves; contrast \S+ -> (\S+)', 2; ...
      'S3b apodizer ladder, worst vs 3x bar',  's3b_report.txt',       'worst (\S+)x against a 3x bar', 1};
    L = {};
    L{end+1} = '==== e2e6m round 3: round 1''s later stages on the round-3 telescope ====';
    L{end+1} = sprintf('%-40s %14s %14s', 'quantity', 'round 1', 'round 3');
    T = cell(size(Q,1), 3);
    for i = 1:size(Q,1)
        a = grab_(fullfile(P.r1dir,  Q{i,2}), Q{i,3}, Q{i,4});
        b = grab_(fullfile(P.outdir, Q{i,2}), Q{i,3}, Q{i,4});
        T(i,:) = {Q{i,1}, a, b};
        L{end+1} = sprintf('%-40s %14s %14s', Q{i,1}, a, b); %#ok<AGROW>
    end
    reps = unique(Q(:,2), 'stable');
    L{end+1} = '';
    L{end+1} = sprintf('%-40s %14s %14s', 'gates printed [PASS] / [FAIL]', 'round 1', 'round 3');
    for i = 1:numel(reps)
        L{end+1} = sprintf('%-40s %14s %14s', reps{i}, ...
            gates_(fullfile(P.r1dir, reps{i})), gates_(fullfile(P.outdir, reps{i}))); %#ok<AGROW>
    end
    if ~isempty(ran)
        L{end+1} = '';
        for i = 1:numel(ran)
            L{end+1} = sprintf('ran %-18s %s%s', ran(i).stage, tern_(ran(i).ok,'ok','FAILED'), ...
                               tern_(ran(i).ok,'',[': ' ran(i).message])); %#ok<AGROW>
        end
    end
    txt = strjoin(L, newline);
    fprintf('\n%s\n', txt);
    fid = fopen(fullfile(P.outdir,'s1r_later_stages.txt'),'w');  fprintf(fid,'%s\n',txt);  fclose(fid);
    OUT = struct('ran',ran, 'table',{T}, 'text',txt);
end

% =========================================================================
function setup_(here)
    run(fullfile(here,'..','..','..','mmacos_setup.m'));
end

function v = grab_(file, pat, k)
%GRAB_  The K-th match of PAT's first token in FILE; 'no report' when the
%   file is missing, 'not printed' when the line is.
    if ~isfile(file), v = 'no report'; return; end
    tok = regexp(fileread(file), pat, 'tokens', 'lineanchors');
    if numel(tok) < k, v = 'not printed'; else, v = tok{k}{1}; end
end

function s = gates_(file)
    if ~isfile(file), s = 'no report'; return; end
    t = fileread(file);
    s = sprintf('%d / %d', numel(strfind(t,'[PASS]')), numel(strfind(t,'[FAIL]')));
end

function s = tern_(c,a,b), if c, s = a; else, s = b; end, end
