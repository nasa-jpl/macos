function budget_ref_save_all(ox, T, act, wfs, art, refd)
%BUDGET_REF_SAVE_ALL  Save what the Python tests of the budget stage need, as plain -v7 files in REFD.
%   Called by the last line of the record's copy of run_budget_e5hex1.m (make_budget_ref.sh adds that line), with the
%   example's own variables: OX the dw_dx_multi harvest, T/ACT/WFS the spec returned by budget_spec_e5hex1,
%   ART the run_budget result.  Nothing here changes a number: it copies and, for the one derived array
%   (row_field), re-states a library formula (quoted at the line).  Function handles (cm.sampler) are dropped;
%   tables become structs of columns; strings become char.  In every text the scratch folder is written <OUT>.
%   Files (all -v7):
%     ref_harvest.mat  the harvest as run_budget received it (raw, piston kept, translations per BaseUnit)
%     ref_spec.mat     the group table as columns, ACT, WFS, the resolved spec (cols, selector, cm without sampler)
%     ref_model.mat    the assembled model M (J after assemble's unit and piston steps, G, keep, nw, meta ...; no Jk)
%     ref_cov.mat      cov_budget's rc (per group and noise rows), the control mask
%     ref_control.mat  project_control's pieces (Gp, idx, Gu, rank, T) and trace(Gu*pinv(Gu))
%     ref_mc.mat       mc_budget's rm (1000 draws, seed 1 default)
%     ref_outputs.mat  rollup table, coef struct, csv text, report text, the workbook's payload cell (derived)
%     ref_met.mat      a metrology leg (NOT in the library example; added here, see met_leg_): inputs and outputs
    if ~isfolder(refd), mkdir(refd); end
    fprintf('budget_ref_save_all: writing to %s\n', refd);

    % ---- harvest ------------------------------------------------------------------------------
    H = struct();
    fl = {'dwdxall', 'channel_names', 'iElt', 'dof_idx', 'kind', 'w0_stacked', 'cbm', 'base_units', ...
          'trans_output', 'opd_ref', 'opd_piston', 'field_table', 'field_names'};
    for k = 1:numel(fl)
        if isfield(ox, fl{k}), H.(fl{k}) = ox.(fl{k}); end
    end
    H.indxall_i = ox.indxall.i;  H.indxall_j = ox.indxall.j;
    m = ox.per_field_w_nom_2d;  if iscell(m), m = m{1}; end
    H.tile_n = size(m, 1);
    % macos.piston's private stacked_groups_ (src/+macos/piston.m:93-109), restated: field of each stacked row
    N = H.tile_n;
    tr = floor((ox.indxall.i(:) - 1) / N);
    tc = floor((ox.indxall.j(:) - 1) / N);
    g = zeros(numel(tr), 1);
    for f = 1:size(ox.field_table, 1)
        g(tr == ox.field_table(f, 3) & tc == ox.field_table(f, 4)) = f;
    end
    if any(g == 0), g = []; end
    H.row_field = g;
    tmp_ = scrub_(H, refd);  save(fullfile(refd, 'ref_harvest.mat'), '-struct', 'tmp_', '-v7');

    % ---- spec ---------------------------------------------------------------------------------
    S = struct();
    S.table = plain_(T);
    S.act = act;  S.wfs = wfs;
    S.spec = plain_(art.spec);
    tmp_ = scrub_(S, refd);  save(fullfile(refd, 'ref_spec.mat'), '-struct', 'tmp_', '-v7');

    % ---- assembled model ----------------------------------------------------------------------
    Mp = art.M;
    Mp = rmfield(Mp, {'Jk', 'per_field'});
    Mp = plain_(Mp);
    tmp_ = scrub_(Mp, refd);  save(fullfile(refd, 'ref_model.mat'), '-struct', 'tmp_', '-v7');

    % ---- covariance budget --------------------------------------------------------------------
    C = struct();
    C.rc = plain_(art.cov);
    C.control = art.control;
    C.total_nm = art.total_nm;
    tmp_ = scrub_(C, refd);  save(fullfile(refd, 'ref_cov.mat'), '-struct', 'tmp_', '-v7');

    % ---- control stage ------------------------------------------------------------------------
    [Gp, ctl] = macos.budget.project_control(art.M, art.control);
    P = struct('Gp', Gp, 'idx', ctl.idx, 'Gu', ctl.Gu, 'rank', ctl.rank, 'T', ctl.T, ...
        'trace_Gu_pinvGu', trace(ctl.Gu * pinv(ctl.Gu)));
    tmp_ = scrub_(P, refd);  save(fullfile(refd, 'ref_control.mat'), '-struct', 'tmp_', '-v7');

    % ---- Monte Carlo --------------------------------------------------------------------------
    R = struct('rm', plain_(art.mc));
    tmp_ = scrub_(R, refd);  save(fullfile(refd, 'ref_mc.mat'), '-struct', 'tmp_', '-v7');

    % ---- rollup, coef, csv, report, workbook payload cell ---------------------------------------
    O = struct();
    O.table = plain_(art.table);
    O.coef = plain_(art.coef);
    O.csv_text = fileread(art.csv);
    O.report_text = fileread(art.report);
    keys = art.coef.meta.order;
    sec = cellfun(@(k) art.coef.(k).section, keys, 'UniformOutput', false);
    n = numel(keys);  nsec = numel(unique(sec, 'stable'));
    % write_workbook.m:112 (r0 = 4), :153 (rl), :156 (r = rl + 2), :161-177: one row per section, Everything
    % Else, TOTAL, Design WFE, then Payload WFE
    rl = 4 + n - 1;  O.wb_payload_row = rl + 2 + nsec + 3;  O.wb_total_row = rl + 2 + nsec + 1;
    O.wb_payload_cell = sprintf('K%d', O.wb_payload_row);
    O.files = {art.xlsx, art.csv, art.mat, art.report, art.workbook};
    O.matlab_version = version;
    O.date = datestr(now, 31);
    tmp_ = scrub_(O, refd);  save(fullfile(refd, 'ref_outputs.mat'), '-struct', 'tmp_', '-v7');
    fprintf('budget_ref_save_all: main files written; total %.12g nm (pre-WFC %.12g nm)\n', art.coef.total, art.coef.total_pre_wfc);

    % ---- metrology leg: the example runs none, so one is added on the same model ----------------
    try
        met_leg_(art, refd);
    catch err
        fprintf(2, 'budget_ref_save_all: metrology leg FAILED: %s\n', err.message);
    end
    fprintf('budget_ref_save_all: done\n');
end

% =========================================================================
function met_leg_(art, refd)
% NOT part of the library example.  A drift table (same schema), a deterministic gauge Jacobian H (nm x Nz, a
% sine pattern, so a port needs no random numbers), gauge noise R = (1 nm)^2 I, through the library's own
% cov_budget(..., 'met'), mc_met, to_coef and rollup on the example's model, spec and control mask.
    M = art.M;  spec = art.spec;  ctrl = art.control;
    seg = '1 2 3 4 5 6 7';
    rows = { ...
      'PM Seg Tilt',     seg,       'tilt',     '', '', 'dwdx', 'normal',  5, 'nrad', NaN, NaN, 'iid', '', 'Primary Mirror'; ...
      'PM Seg Decenter', seg,       'decenter', '', '', 'dwdx', 'normal', 20, 'nm',   NaN, NaN, 'iid', '', 'Primary Mirror'; ...
      'SM Tilt',         '8',       'tilt',     '', '', 'dwdx', 'normal', 10, 'nrad', NaN, NaN, 'iid', '', 'Secondary Mirror'; ...
      'Lens Decenter',   '9 10',    'decenter', '', '', 'dwdx', 'normal', 50, 'nm',   NaN, NaN, 'iid', '', 'Lens'; ...
      'Truss Drift',     seg,       'despace',  '', '', 'dwdx', 'normal', 30, 'nm',   NaN, NaN, 'iid', '', 'Metrology'};
    D = cell2table(rows, 'VariableNames', {'Name','Elements','DOFs','Modes','Param','Channel','Dist', ...
        'Sigma','Units','Min','Max','Cov','Control','Section'});
    dspec = macos.budget.spec_from_table(D, M);
    nz = numel(M.meta.channel);  nm = 8;
    Hm = zeros(nm, nz);
    for i = 1:nm
        for j = 1:nz
            Hm(i, j) = sin(0.37 * i * j + 0.11 * j);
        end
    end
    Rm = (1e-9)^2 * eye(nm);
    mt = struct('drift', dspec, 'H', Hm, 'R', Rm, 'gauge_units', 'nm', 'gauge_per_eng', 1e-9);
    rc2 = macos.budget.cov_budget(M, spec, 'control', ctrl, 'met', mt);
    rmm = macos.budget.mc_met(M, dspec, Hm, Rm, 'control', ctrl, 'act', spec.act, 'ndraw', 400);
    coef2 = macos.budget.to_coef(rc2, M, spec, 'cbm', M.cbm);
    T2 = macos.budget.rollup(rc2, 'mc', art.mc, 'mc_met', rmm, 'cbm', M.cbm, 'coef', coef2, ...
        'design_wfe', 0, 'requirement', NaN);
    Q = struct();
    Q.drift_table = plain_(D);
    Q.H = Hm;  Q.R = Rm;  Q.gauge_units = 'nm';  Q.gauge_per_eng = 1e-9;  Q.ndraw = 400;
    Q.dspec = plain_(dspec);
    Q.rc = plain_(rc2);
    Q.mc_met = plain_(rmm);
    Q.coef = plain_(coef2);
    Q.table = plain_(T2);
    tmp_ = scrub_(Q, refd);  save(fullfile(refd, 'ref_met.mat'), '-struct', 'tmp_', '-v7');
    fprintf('budget_ref_save_all: metrology leg written: pre-MET %.6g nm, post-MET %.6g nm, MC %.6g nm, total_all %.6g nm\n', ...
        rc2.met.total_pre * M.cbm * 1e9, rc2.met.total_post * M.cbm * 1e9, rmm.total_post * M.cbm * 1e9, ...
        rc2.total_all * M.cbm * 1e9);
end

% =========================================================================
function p = plain_(x)
% structs (arrays too) without function handles; tables as structs of columns; strings as char
    if istable(x)
        p = struct();
        for v = x.Properties.VariableNames
            c = x.(v{1});
            if isstring(c), c = cellstr(c); end
            p.(v{1}) = c;
        end
    elseif isstruct(x)
        if isempty(x), p = x; return; end
        fn = fieldnames(x);
        keep = true(numel(fn), 1);
        for q = 1:numel(fn)
            keep(q) = ~isa(x(1).(fn{q}), 'function_handle');
        end
        fn = fn(keep);
        p = struct();
        for i = 1:numel(x)
            for q = 1:numel(fn)
                p(i).(fn{q}) = plain_(x(i).(fn{q}));
            end
        end
    elseif isstring(x)
        p = cellstr(x);
    else
        p = x;
    end
end

function p = scrub_(x, refd)
% no machine path in the record: in every text the scratch folder (the parent of REFD) is written <OUT>
    out = fileparts(char(refd));
    if ischar(x)
        p = strrep(x, out, '<OUT>');
    elseif iscellstr(x)
        p = strrep(x, out, '<OUT>');
    elseif iscell(x)
        p = x;
        for k = 1:numel(x), p{k} = scrub_(x{k}, refd); end
    elseif isstruct(x)
        p = x;
        fn = fieldnames(x);
        for i = 1:numel(x)
            for q = 1:numel(fn), p(i).(fn{q}) = scrub_(x(i).(fn{q}), refd); end
        end
    else
        p = x;
    end
end
