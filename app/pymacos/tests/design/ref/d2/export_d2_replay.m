function export_d2_replay(refdir, mmroot, instrdir)
%EXPORT_D2_REPLAY  The record of ONE solver iteration a stage, for a replay in Python (step D2 of the design
%   port).  Writes REFDIR/d2_replay.mat with one variable REF (format v7, no machine path).
%
%   export_d2_replay(REFDIR, MMROOT, INSTRDIR): MMROOT is the library's folder (app/mmacos of a macos checkout);
%   INSTRDIR holds INSTRUMENTED COPIES of two library files, put first on the path:
%     oi_score.m   the library's file with oi_score_log.diff applied: every call with the shared ('center')
%                  anchor appends that anchor to the global OI_ANCHOR_LOG
%     oi_solve.m   the library's file with oi_solve_log.diff applied: every residual call appends its trial
%                  point u, its wavefront quadratic mean rq, the length and the 2-norm of its residual vector,
%                  and the count of anchors logged so far, to the global OI_RES_LOG (the first call also keeps
%                  the whole residual vector)
%   The two copies add records only; they change no arithmetic.  This function checks that: each replayed solve
%   must return the same hist.rms_path and hist.lam, to the last bit, as the uninstrumented solve stored in
%   REFDIR/d2_parts.mat (REF.(run).one.(stage)), from whose entry state Xe it starts.
%
%   REF.(run).(stage), for d2c s1 .. s5 and d2a s2, s3:
%     .anchors   3 x N   the shared anchors in call order (m, global frame)
%     .calls     1 x M struct: u, rq, nr, norm_r, n_anchor (r in calls(1) only)
%     .hist      the solve's hist
%     .X1        the returned state
%     .same_as_parts   true if rms_path and lam equal the uninstrumented solve's exactly
    global OI_ANCHOR_LOG OI_RES_LOG %#ok<GVMIS>
    run(fullfile(mmroot, 'mmacos_setup.m'));
    addpath(fullfile(mmroot, 'templates', '10_telescopes', 'offset_imager'));
    addpath(instrdir, '-begin');
    w1 = which('oi_score');  w2 = which('oi_solve');
    assert(startsWith(w1, instrdir) && startsWith(w2, instrdir), 'the instrumented copies are not first on the path');
    Sp = load(fullfile(refdir, 'd2_parts.mat'), 'REF');
    PARTS = Sp.REF;
    REF = struct();
    nowall = @(Xa, Ga) false;
    for tag = {'d2a', 'd2c'}
        t = tag{1};
        S = load(fullfile(refdir, t, [t '_run.mat']), 'OUT');
        P = S.OUT.P;  P1 = P;  P1.gn_iters = 1;
        macos.init(P.model);
        one = PARTS.(t).one;
        sids = fieldnames(one);
        R = struct();
        for i = 1:numel(sids)
            sid = sids{i};
            Xe = one.(sid).Xe;
            OI_ANCHOR_LOG = zeros(3, 0);
            OI_RES_LOG = struct('u',{},'rq',{},'nr',{},'norm_r',{},'n_anchor',{},'r',{});
            switch sid
                case 's1', [X1, h1] = oi_solve(Xe, P1, 'S1', 'offset', 0, 'target', P.s1_target_nm);
                case 's2', [X1, h1] = oi_solve(Xe, P1, 'fpa');
                case 's3', [X1, h1] = oi_solve(Xe, P1, 'S3');
                case 's4', [X1, h1] = oi_solve(Xe, P1, 'S4', 'walls', nowall, 'clear', true);
                case 's5', [X1, h1] = oi_solve(Xe, P1, 'S5', 'walls', nowall, 'clear', true);
            end
            h0 = one.(sid).hist;
            same = isequal(h1.rms_path, h0.rms_path) && isequal(h1.lam, h0.lam);
            R.(sid) = struct('anchors', OI_ANCHOR_LOG, 'calls', OI_RES_LOG, 'hist', h1, 'X1', X1, ...
                             'same_as_parts', same);
            fprintf('export_d2_replay: %s %s: %d residual calls, %d anchors, rms %.12g -> %.12g, same as the uninstrumented solve: %d\n', ...
                    t, sid, numel(OI_RES_LOG), size(OI_ANCHOR_LOG, 2), h1.rms0, h1.rms_path(end), same);
        end
        REF.(t) = R;
    end
    save(fullfile(refdir, 'd2_replay.mat'), 'REF', '-v7');
    fprintf('export_d2_replay: saved d2_replay.mat\n');
end
