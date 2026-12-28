function export_d5_figures(outdir, mmroot, only, part)
%EXPORT_D5_FIGURES  Known answers for slice S10 of step D5 of the design port (the Telescope class's figures:
%   diagram, view_layout, view_orthoviews, view_field_map, with plane_list_, draw_plane_, beam_offplane_,
%   paraxial_heights_).  This export RUNS THE ENGINE.
%
%   export_d5_figures(OUTDIR, MMROOT) writes OUTDIR/d5_figures.mat (one variable REF, format v7, no machine
%   path) and, in OUTDIR/png/, the PNG of every figure (RUN_CALL.png, for the eye; not compared by number).
%   MMROOT is the library's folder (app/mmacos of a macos checkout).  ONLY (optional): a cell of run names.
%
%   A "figure" is what MATLAB DREW, read back from the figure's objects (every figure is made with
%   'visible', false):
%     .err            the error's identifier ('' if none); .msg its message
%     .position       the figure's Position (pixels)
%     .sgtitle        the title over a tiled layout ('' if none)
%     .ax             a cell, one struct an axes, in the order they were made:
%        .title .xlabel .ylabel .zlabel   texts (a cell of lines where the title has several)
%        .xlim .ylim .zlim .dar (DataAspectRatio) .view .xdir .ydir .color .xgrid .ygrid .box .hold_state
%        .obj         a cell, one struct a drawn object, in the order they were made: .type (line, text, patch,
%                     contour, surface, scatter, ...) and each of these properties the object has: XData YData
%                     ZData CData Color LineStyle LineWidth Marker MarkerSize MarkerFaceColor MarkerEdgeColor
%                     DisplayName HandleVisibility Position String FontSize FontWeight VerticalAlignment
%                     HorizontalAlignment Rotation Interpreter FaceColor EdgeColor FaceAlpha EdgeAlpha Vertices
%                     Faces LevelList Fill LineColor SizeData
%     .legend         a cell, one struct a legend: .strings (cell) .location
%     .colorbar       a cell, one struct a colorbar: .label .limits
%     .png            [width height] in pixels of the PNG the call saved with 'save' (the calls marked SAVE
%                     below); [] where the call saved none
%   A "state" is .spec (without rx_path) and .txt (the deck the object last wrote); a "wavefront" .W .M .rms.
%
%   REF.(run): a telescope of d5_case.m, .base; these calls in this order on ONE object (nE = the number of
%   elements, G = macos.design.field_grid(2, 3, 'units', 'arcmin'), 'visible', false in every call):
%     .diagram0      t.diagram()                      BEFORE t.build() (an N-mirror layout resolves itself)
%     then t.build();  .state0
%     .diagram       t.diagram()                                                              SAVE
%     .layout_yz     t.view_layout('YZ')                                                      SAVE
%     .layout_xz     t.view_layout('XZ', 'nrays', 11)
%     .layout_xy     t.view_layout('XY', 'nrays', 7)
%     .layout_opt    t.view_layout('YZ', 'hide', [1 nE], 'istart', 1, 'iend', nE-1, 'nrays', 5)
%     .layout_def    t.view_layout()                  (the default plane)
%     .ortho         t.view_orthoviews()                                                      SAVE
%     .ortho3        t.view_orthoviews('YZ XZ XY', 'nrays', 9)
%     .ortho_cell    t.view_orthoviews({'XZ'}, 'nrays', 9, 'hide', 2)
%     .ortho_zoom    t.view_orthoviews({'YZ','XZ'}, 'nrays', 9, 'zoom', {'YZ', R}), R = .zoom_rect: the last
%                    element's vertex in (z, y), a window of +-0.2 m in z and +-0.1 m in y about it
%     .ortho_zoom3   t.view_orthoviews({'YZ'}, 'nrays', 9, 'zoom', {'XY', [-0.3 0.3 -0.3 0.3], [2 nE]},
%                    'fans', 'x', 'zoom_fans', 'y')
%     .ortho_fans    t.view_orthoviews({'XY'}, 'nrays', 9, 'fans', 'y')
%     .ortho_badzoom t.view_orthoviews({'YZ'}, 'zoom', {'YZ', [0 1 2]})          (refused)
%     .ortho_badpl   t.view_orthoviews('')                                       (refused)
%     .state_views, .w_views      the state and the wavefront after the views
%     .scan_grid     scan = t.realize_apertures('fields', G, 'quiet', true)      (the scan itself)
%     .map           t.view_field_map(scan)                                                   SAVE
%     .map_surf      t.view_field_map(scan, 'kind', 'surf')
%     .scan_nan      scan with wfe(2) and wfe(end) set to NaN;  .map_nan = t.view_field_map(that)
%     .scan_line     scan = t.realize_apertures('quiet', true)  (the default fields: not a grid)
%     .map_scatter   t.view_field_map(scan)
%     .map_scatter_nan  the same scan with wfe(1) = NaN
%     .map_nometric  the grid scan without its field 'metric'
%     .map_badkind   t.view_field_map(scan, 'kind', 'image')                     (refused)
%     .state_end
%   PART 2.  export_d5_figures(OUTDIR, MMROOT, {}, 2) writes OUTDIR/d5_figures2.mat instead: what part 1 does
%   not reach (found by the review of the port).  REF.(run), for tma_fp, tma_bias_decenter, tma_fold, sz_tma
%   (runs h01 to h04), in this order on ONE object, 'visible', false in every call:
%     t.build();  t.add_pupil(numel(t.spec.elt))      (the deck now has Return elements)
%     .diagram_pupil   t.diagram()
%     .layout_pupil    t.view_layout('YZ', 'nrays', 9)
%     scan = t.realize_apertures('fields', G, 'quiet', true)   (.scan; the elements now have measured apertures)
%     .state_ap        the state after it
%     .layout_ap_yz    t.view_layout('YZ', 'nrays', 9)
%     .layout_ap_xz    t.view_layout('XZ', 'nrays', 9)
%     .layout_ap_xy    t.view_layout('XY', 'nrays', 9)
%     .ortho_ap        t.view_orthoviews({'YZ','XZ'}, 'nrays', 9)          (the templates' call)
%     .ortho_fans_x    t.view_orthoviews({'XY'}, 'nrays', 9, 'fans', 'x')
%     .ortho_zoom1     t.view_orthoviews({'YZ'}, 'nrays', 9, 'zoom', {'YZ', R, 2}), R = .zoom_rect as in part 1
%                      (a third zoom entry of ONE number)
%     .ortho_hide      t.view_orthoviews({'YZ','XZ'}, 'nrays', 9, 'hide', [2 3], 'istart', 2)
%     .map_const       t.view_field_map(s) with every s.wfe = 0.25
%     .map_allnan      ... with every s.wfe = NaN
%     .map_one         ... with every s.wfe = NaN but the fifth
%     .map_jitter      ... with s.fields moved by 3e-10 of the largest field angle, alternately up and down
%                      (.scan_jitter): uniquetol must still see the grid
%     .map_offgrid     ... with s.fields(2,1) moved by 1e-3 (.scan_offgrid): no longer a grid
%     .state_end, .w_end
%
%   An error of realize_apertures stops the maps: .map_err (its identifier; '' if none), .map_msg.
%   An error elsewhere outside a figure call stops the run: .fatal (identifier), .fatal_msg.
    run(fullfile(mmroot, 'mmacos_setup.m'));
    if nargin < 3, only = {}; end
    if nargin < 4, part = 1; end
    if ~exist(fullfile(outdir, 'png'), 'dir'), mkdir(fullfile(outdir, 'png')); end
    if part == 2
        runs2 = {'h01_tma', 'tma_fp'; 'h02_bias_dec', 'tma_bias_decenter'; 'h03_fold', 'tma_fold'; 'h04_sz', 'sz_tma'};
        REF = struct();
        for i = 1:size(runs2, 1)
            if ~isempty(only) && ~any(strcmp(runs2{i,1}, only)), continue; end
            tic;
            try
                R = run2_(runs2{i,1}, runs2{i,2}, outdir);
            catch ME
                R = struct('base', runs2{i,2}, 'fatal', ME.identifier, 'fatal_msg', ME.message);
                fprintf('export_d5_figures: %s FATAL %s\n', runs2{i,1}, ME.message);
            end
            REF.(runs2{i,1}) = R;
            fprintf('export_d5_figures: %-14s %.0f s\n', runs2{i,1}, toc);
            close all force;
        end
        save(fullfile(outdir, 'd5_figures2.mat'), 'REF', '-v7');
        fprintf('export_d5_figures: part 2, %d entries saved\n', numel(fieldnames(REF)));
        return
    end
    runs = {
        'g01_tma',      'tma_fp'
        'g02_sz',       'sz_tma'
        'g03_cass',     'cass'
        'g04_hole',     'cass_hole'
        'g05_bias_dec', 'tma_bias_decenter'
        'g06_fold',     'tma_fold'
        'g07_szfold',   'sz_fold'
        'g08_four',     'four_mirror'
        'g09_afocal',   'mersenne'
        'g10_rc',       'rc'
        };
    REF = struct();
    for i = 1:size(runs, 1)
        if ~isempty(only) && ~any(strcmp(runs{i,1}, only)), continue; end
        tic;
        try
            R = run_(runs{i,1}, runs{i,2}, outdir);
        catch ME
            R = struct('base', runs{i,2}, 'fatal', ME.identifier, 'fatal_msg', ME.message);
            fprintf('export_d5_figures: %s FATAL %s\n', runs{i,1}, ME.message);
        end
        REF.(runs{i,1}) = R;
        fprintf('export_d5_figures: %-14s %.0f s\n', runs{i,1}, toc);
        close all force;
    end
    save(fullfile(outdir, 'd5_figures.mat'), 'REF', '-v7');
    fprintf('export_d5_figures: %d entries saved\n', numel(fieldnames(REF)));
end

function R = run_(run, base, outdir)
    V = {'visible', false};
    png = @(c) fullfile(outdir, 'png', [run '_' c '.png']);
    R = struct('base', base);
    t = d5_case(base);
    R.diagram0 = fig_(@() t.diagram(V{:}), '', png('diagram0'));
    t.build();
    nE = numel(t.spec.elt);
    R.nE = nE;
    R.state0 = state_(t);
    R.diagram     = fig_(@(s) t.diagram(V{:}, 'save', s), 'save', png('diagram'));
    R.layout_yz   = fig_(@(s) t.view_layout('YZ', V{:}, 'save', s), 'save', png('layout_yz'));
    R.layout_xz   = fig_(@() t.view_layout('XZ', 'nrays', 11, V{:}), '', png('layout_xz'));
    R.layout_xy   = fig_(@() t.view_layout('XY', 'nrays', 7, V{:}), '', png('layout_xy'));
    R.layout_opt  = fig_(@() t.view_layout('YZ', 'hide', [1 nE], 'istart', 1, 'iend', nE-1, 'nrays', 5, V{:}), '', png('layout_opt'));
    R.layout_def  = fig_(@() t.view_layout(V{:}), '', png('layout_def'));
    R.ortho       = fig_(@(s) t.view_orthoviews(V{:}, 'save', s), 'save', png('ortho'));
    R.ortho3      = fig_(@() t.view_orthoviews('YZ XZ XY', 'nrays', 9, V{:}), '', png('ortho3'));
    R.ortho_cell  = fig_(@() t.view_orthoviews({'XZ'}, 'nrays', 9, 'hide', 2, V{:}), '', png('ortho_cell'));
    v = t.spec.elt(nE).Vpt;
    R.zoom_rect   = [v(3)-0.2, v(3)+0.2, v(2)-0.1, v(2)+0.1];
    zr = R.zoom_rect;
    R.ortho_zoom  = fig_(@() t.view_orthoviews({'YZ','XZ'}, 'nrays', 9, 'zoom', {'YZ', zr}, V{:}), '', png('ortho_zoom'));
    R.ortho_zoom3 = fig_(@() t.view_orthoviews({'YZ'}, 'nrays', 9, 'zoom', {'XY', [-0.3 0.3 -0.3 0.3], [2 nE]}, ...
                                               'fans', 'x', 'zoom_fans', 'y', V{:}), '', png('ortho_zoom3'));
    R.ortho_fans  = fig_(@() t.view_orthoviews({'XY'}, 'nrays', 9, 'fans', 'y', V{:}), '', png('ortho_fans'));
    R.ortho_badzoom = fig_(@() t.view_orthoviews({'YZ'}, 'zoom', {'YZ', [0 1 2]}, V{:}), '', '');
    R.ortho_badpl   = fig_(@() t.view_orthoviews('', V{:}), '', '');
    R.state_views = state_(t);
    R.w_views     = wf_try_(t);

    R.map_err = '';
    try
        G = macos.design.field_grid(2, 3, 'units', 'arcmin');
        scan = t.realize_apertures('fields', G, 'quiet', true);
        R.scan_grid   = scan;
        R.map         = fig_(@(s) t.view_field_map(scan, V{:}, 'save', s), 'save', png('map'));
        R.map_surf    = fig_(@() t.view_field_map(scan, 'kind', 'surf', V{:}), '', png('map_surf'));
        sn = scan;  sn.wfe(2) = NaN;  sn.wfe(end) = NaN;
        R.scan_nan    = sn;
        R.map_nan     = fig_(@() t.view_field_map(sn, V{:}), '', png('map_nan'));
        sl = t.realize_apertures('quiet', true);
        R.scan_line   = sl;
        R.map_scatter = fig_(@() t.view_field_map(sl, V{:}), '', png('map_scatter'));
        sl2 = sl;  sl2.wfe(1) = NaN;
        R.map_scatter_nan = fig_(@() t.view_field_map(sl2, V{:}), '', png('map_scatter_nan'));
        s3 = rmfield(scan, 'metric');
        R.map_nometric = fig_(@() t.view_field_map(s3, V{:}), '', png('map_nometric'));
        R.map_badkind  = fig_(@() t.view_field_map(scan, 'kind', 'image', V{:}), '', '');
    catch ME
        R.map_err = ME.identifier;
        R.map_msg = ME.message;
    end
    R.state_end   = state_(t);
end

function R = run2_(run, base, outdir)
    V = {'visible', false};
    png = @(c) fullfile(outdir, 'png', [run '_' c '.png']);
    R = struct('base', base);
    t = d5_case(base);
    t.build();
    t.add_pupil(numel(t.spec.elt));
    nE = numel(t.spec.elt);
    R.nE = nE;
    R.state0 = state_(t);
    R.diagram_pupil = fig_(@() t.diagram(V{:}), '', png('diagram_pupil'));
    R.layout_pupil  = fig_(@() t.view_layout('YZ', 'nrays', 9, V{:}), '', png('layout_pupil'));
    G = macos.design.field_grid(2, 3, 'units', 'arcmin');
    scan = t.realize_apertures('fields', G, 'quiet', true);
    R.scan = scan;
    R.state_ap = state_(t);
    R.layout_ap_yz = fig_(@() t.view_layout('YZ', 'nrays', 9, V{:}), '', png('layout_ap_yz'));
    R.layout_ap_xz = fig_(@() t.view_layout('XZ', 'nrays', 9, V{:}), '', png('layout_ap_xz'));
    R.layout_ap_xy = fig_(@() t.view_layout('XY', 'nrays', 9, V{:}), '', png('layout_ap_xy'));
    R.ortho_ap     = fig_(@() t.view_orthoviews({'YZ','XZ'}, 'nrays', 9, V{:}), '', png('ortho_ap'));
    R.ortho_fans_x = fig_(@() t.view_orthoviews({'XY'}, 'nrays', 9, 'fans', 'x', V{:}), '', png('ortho_fans_x'));
    v = t.spec.elt(nE).Vpt;
    R.zoom_rect = [v(3)-0.2, v(3)+0.2, v(2)-0.1, v(2)+0.1];
    zr = R.zoom_rect;
    R.ortho_zoom1 = fig_(@() t.view_orthoviews({'YZ'}, 'nrays', 9, 'zoom', {'YZ', zr, 2}, V{:}), '', png('ortho_zoom1'));
    R.ortho_hide  = fig_(@() t.view_orthoviews({'YZ','XZ'}, 'nrays', 9, 'hide', [2 3], 'istart', 2, V{:}), '', png('ortho_hide'));
    s = scan;  s.wfe(:) = 0.25;
    R.map_const  = fig_(@() t.view_field_map(s, V{:}), '', png('map_const'));
    s = scan;  s.wfe(:) = NaN;
    R.map_allnan = fig_(@() t.view_field_map(s, V{:}), '', png('map_allnan'));
    s = scan;  w5 = s.wfe(5);  s.wfe(:) = NaN;  s.wfe(5) = w5;
    R.map_one    = fig_(@() t.view_field_map(s, V{:}), '', png('map_one'));
    s = scan;  a = max(abs(s.fields(:)));
    sg = ones(size(s.fields));  sg(1:2:end) = -1;
    s.fields = s.fields + 3e-10 * a * sg;
    R.scan_jitter = s;
    R.map_jitter = fig_(@() t.view_field_map(s, V{:}), '', png('map_jitter'));
    s = scan;  s.fields(2,1) = s.fields(2,1) + 1e-3;
    R.scan_offgrid = s;
    R.map_offgrid = fig_(@() t.view_field_map(s, V{:}), '', png('map_offgrid'));
    R.state_end = state_(t);
    R.w_end = wf_try_(t);
end

function F = fig_(f, how, pngpath)
%FIG_  One figure call: what it drew.  HOW 'save': f takes the PNG's path and saves it itself; '' : f takes
%   nothing and the PNG (if PNGPATH is not empty) is printed here, for the eye only.
    F = struct('err', '', 'msg', '', 'position', [], 'sgtitle', '', 'ax', {{}}, 'legend', {{}}, ...
               'colorbar', {{}}, 'png', []);
    fig = [];
    try
        if strcmp(how, 'save')
            fig = f(pngpath);
            if exist(pngpath, 'file')
                q = imfinfo(pngpath);
                F.png = [q.Width q.Height];
            end
        else
            fig = f();
            if ~isempty(pngpath), print(fig, pngpath, '-dpng', '-r80'); end
        end
        F = dump_(fig, F);
    catch ME
        F.err = ME.identifier;
        F.msg = ME.message;
    end
    if ~isempty(fig) && isvalid(fig), close(fig); end
end

function F = dump_(fig, F)
    F.position = fig.Position;
    tl = findobj(fig, 'Type', 'tiledlayout');
    if ~isempty(tl), F.sgtitle = txt_(tl(1).Title.String); end
    ax = flipud(findobj(fig, 'Type', 'axes'));
    A = cell(1, numel(ax));
    for i = 1:numel(ax)
        a = ax(i);
        S = struct();
        S.title  = txt_(a.Title.String);   S.xlabel = txt_(a.XLabel.String);
        S.ylabel = txt_(a.YLabel.String);  S.zlabel = txt_(a.ZLabel.String);
        S.xlim = a.XLim;  S.ylim = a.YLim;  S.zlim = a.ZLim;
        S.dar = a.DataAspectRatio;  S.view = a.View;
        S.xdir = a.XDir;  S.ydir = a.YDir;  S.color = a.Color;
        S.xgrid = char(a.XGrid);  S.ygrid = char(a.YGrid);  S.box = char(a.Box);
        S.hold_state = char(a.NextPlot);
        ch = flipud(allchild(a));
        O = {};
        for j = 1:numel(ch)
            O = objs_(ch(j), O);
        end
        S.obj = O;
        A{i} = S;
    end
    F.ax = A;
    lg = flipud(findobj(fig, 'Type', 'legend'));
    L = cell(1, numel(lg));
    for i = 1:numel(lg)
        L{i} = struct('strings', {txt_(lg(i).String)}, 'location', char(lg(i).Location));
    end
    F.legend = L;
    cb = flipud(findobj(fig, 'Type', 'colorbar'));
    C = cell(1, numel(cb));
    for i = 1:numel(cb)
        C{i} = struct('label', {txt_(cb(i).Label.String)}, 'limits', cb(i).Limits);
    end
    F.colorbar = C;
end

function O = objs_(h, O)
%OBJS_  Append what one drawn object holds; a group's children follow it.
    props = {'XData','YData','ZData','CData','Color','LineStyle','LineWidth','Marker','MarkerSize', ...
             'MarkerFaceColor','MarkerEdgeColor','DisplayName','HandleVisibility','Position','String', ...
             'FontSize','FontWeight','VerticalAlignment','HorizontalAlignment','Rotation','Interpreter', ...
             'FaceColor','EdgeColor','FaceAlpha','EdgeAlpha','Vertices','Faces','LevelList','Fill', ...
             'LineColor','SizeData'};
    S = struct('type', char(h.Type));
    if strcmp(S.type, 'text') && isempty(h.String)
        return                              % the axes' own empty labels
    end
    for k = 1:numel(props)
        p = props{k};
        if isprop(h, p)
            v = h.(p);
            if isstring(v) || iscellstr(v) || ischar(v)
                v = txt_(v);
            elseif isnumeric(v) || islogical(v)
                v = double(v);
            else
                v = char(string(v));        % an on/off value and the like
            end
            S.(p) = v;
        end
    end
    O{end+1} = S;
    if any(strcmp(S.type, {'hggroup', 'hgtransform'}))
        ch = flipud(allchild(h));
        for j = 1:numel(ch), O = objs_(ch(j), O); end
    end
end

function s = txt_(v)
%TXT_  A text as a char row, or a cell of char rows where it has several lines.
    if isempty(v), s = '';  return;  end
    if ischar(v) && size(v, 1) == 1, s = v;  return;  end
    c = cellstr(v);
    if isscalar(c), s = c{1}; else, s = c(:).'; end
end

function S = wf_try_(t)
    S = struct('W', [], 'M', [], 'rms', NaN, 'err', '');
    try
        [W, M, rms] = t.wavefront();
        S.W = W;  S.M = M;  S.rms = rms;
    catch ME
        S.err = ME.identifier;
    end
end

function S = state_(t)
    sp = t.spec;
    S = struct('txt', '');
    if isfield(sp, 'rx_path')
        if ~isempty(sp.rx_path) && exist(sp.rx_path, 'file'), S.txt = fileread(sp.rx_path); end
        sp = rmfield(sp, 'rx_path');
    end
    S.spec = sp;
end
