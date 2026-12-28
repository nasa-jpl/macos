% ch06b_simulate.m -- Chapter 6 (Closing the loop), part 2: the e2e flow's stage 7 in the thread
% directory (MMMAN_THREAD).  Stage 7 (design/runners/run_simulator.m) plays a 500 s disturbance
% history through the engine, uncorrected and corrected, twice: (A) a metrology-bias drift the loop
% cannot see, (B) a focus/astigmatism figure drift the rigid-body loop cannot sense; image-based
% wavefront control at 20 s, the metrology loop holding pose, a wavefront-maintenance recontrol at
% 400 s.  Seeded (rng(7)); run UNCHANGED (it writes only beside itself).  The chapter prints each
% scenario's setup ([0]-[3b]) and its final block ([5]), not the 51-row time table, and pins the
% corrected wavefront just before the recontrol (390 s), at it (400 s) and at the end (500 s).
% All pinned numbers are signals (printed): engine wavefronts of nanometres.

root = getenv('MMACOS_ROOT');
work = getenv('MMMAN_THREAD');
for f = ["e2e_pie.in" "e2e_pieHx.m" "s4_jacobians.mat" "e2e_pie_met.mat"]
    if ~isfile(fullfile(work, f))
        error('ch06b:thread', 'no %s in %s -- run ch03-ch05 first', f, work);
    end
end
copyfile(fullfile(root, 'templates', '80_end_to_end', 'e2e', 's7_simulate.m'), work);
copyfile(fullfile(root, 'templates', '80_end_to_end', 'e2e', 'e2e_params.m'), work);   % the stage's knobs as they are now (P.piston, 1.2 (www))
addpath(fullfile(root, 'src'));  addpath(fullfile(root, 'design', 'src'));
addpath(fullfile(root, 'design', 'runners'));

t0 = tic;
run(fullfile(work, 's7_simulate.m'));
fprintf('stage 7 wall time %.0f s\n', toc(t0));
work = getenv('MMMAN_THREAD');

for s = ["A" "B"]
    rep = fileread(fullfile(work, "s7" + s + "_report.txt"));
    assert(contains(rep, 'rms_unc(nm)  pv_unc(nm) rms_corr(nm) pv_corr(nm)'), ...
        'ch06b: the s7%s table is not the one with a PV beside each rms', s);
    assert(contains(rep, 'exit pupil: placed by the finder, as in the harvest'), ...
        'ch06b: run_simulator (s7%s) did not place the exit pupil with the finder', s);
    rep = mm_zero("ch06_" + lower(s) + "_base_rms", rep, '\n\s+(\S+) nm rms, \S+ nm PV \(mean removed', 1e-3);
    rep = mm_zero("ch06_" + lower(s) + "_base_pv",  rep, 'nm rms, (\S+) nm PV \(mean removed', 1e-2);
    k4 = strfind(rep, sprintf('\n[4] '));  k5 = strfind(rep, sprintf('\n[5] '));
    assert(numel(k4) == 1 && numel(k5) == 1, 'ch06b: s7%s report sections [4]/[5] not found once', s);
    mm_transcript("ch06_sim" + s, strtrim([rep(1:k4) rep(k5+1:end)]));
    for tt = [390 400 500]
        % the row: t, rms_unc, pv_unc, rms_corr, pv_corr, ... (a PV to the right of each rms)
        r = regexp(rep, sprintf('\\n\\s+%d\\s+\\S+\\s+\\S+\\s+(\\S+)\\s+(\\S+)\\s', tt), 'tokens', 'once');
        assert(~isempty(r), 'ch06b: no t=%d row in s7%s', tt, s);
        mm_pin(sprintf('ch06_%s_corr_%d', lower(s), tt), str2double(r{1}), 'printed', r{1});
        mm_pin(sprintf('ch06_%s_corr_pv_%d', lower(s), tt), str2double(r{2}), 'printed', r{2});
    end
    fr = struct('A', ["t039" "t390"], 'B', ["t050" "t500"]);   % [frame file, name]: A before the recontrol, B at the end
    mm_figure("ch06_sim" + s + "_" + fr.(s)(2), fullfile(work, "s7" + s + "_sim_frames", fr.(s)(1) + ".png"));
end
