% export_view_ref.m -- the reference for the Python port of macos.view_rx / macos.view_std (pymacos.view):
% every graphics object MATLAB draws (patch, line, text), in creation order, with each axes' camera: sixteen
% cases on five decks of this repository.  The .mat files beside this script were written by it on 2026-12-23;
% an export of 2026-12-24 (MATLAB R2026a, gfortran engine and mex built at dev 161dfd0b) gave the same numbers
% throughout.  tests/test_view.py compares the Python scene with them.
% The segmented cases need a macos.view_rx that does not step a trace to a Segment element; one that does stops
% on them with "trace_rays failed".
% Run from this folder, with the repository root in REPO:
%   REPO=<repository root> matlab -batch "run('export_view_ref.m')"
REPO = getenv('REPO');
MM   = fullfile(REPO, 'app', 'mmacos');
OUT  = fileparts(mfilename('fullpath'));
run(fullfile(MM, 'mmacos_setup.m'));
cass = fullfile(REPO, 'docs', 'macos-manual', 'examples', 'CassWithExitPupil.in');
cam  = fullfile(MM, 'templates', '36_cameras', 'small_camera', 'small_camera.in');
macos.init(256);

macos.load_rx(cass);
dump_(macos.view_rx('visible', false), fullfile(OUT, 'cass_default.mat'), '');
dump_(macos.view_rx('visible', false, 'returns', true), fullfile(OUT, 'cass_returns.mat'), '');
dump_(macos.view_rx('visible', false, 'bodies', 'outline', 'bundle', 'rim', 'nrays', 10), fullfile(OUT, 'cass_outline_rim.mat'), '');
dump_(macos.view_rx('visible', false, 'view', [0 0], 'nrings', 2, 'nspokes', 6), fullfile(OUT, 'cass_side_2x6.mat'), '');
dump_(macos.view_std('visible', false), fullfile(OUT, 'cass_std.mat'), '');

macos.load_rx(cam);  macos.stop(4);
dump_(macos.view_rx('visible', false, 'show', 'beam', 'labels', false, 'glass', 'solid'), fullfile(OUT, 'cam_solid.mat'), '');
dump_(macos.view_rx('visible', false, 'show', 'beam', 'labels', false, 'glass', 'section', 'view', [0 0]), fullfile(OUT, 'cam_section.mat'), '');
dump_(macos.view_std('visible', false, 'args', {'glass', 'section'}), fullfile(OUT, 'cam_std.mat'), '');

% ---- segmented, pie-segmented and metrology decks; the legacy modes; an element range
demo = fullfile(MM, 'templates', '60_visualization', 'view_rx_demo');
old = cd(demo);                                % the decks name a grid file beside them
macos.load_rx(fullfile(demo, 'e5hex1.in'));
dump_(macos.view_rx('visible', false), fullfile(OUT, 'seg_default.mat'), '');
dump_(macos.view_std('visible', false), fullfile(OUT, 'seg_std.mat'), '');
macos.load_rx(fullfile(demo, 'e5pie.in'));
dump_(macos.view_rx('visible', false), fullfile(OUT, 'pie_default.mat'), '');
macos.load_rx(fullfile(demo, 'e5mono_met.in'));
dump_(macos.view_rx('visible', false), fullfile(OUT, 'met_default.mat'), '');
dump_(macos.view_rx('visible', false, 'show', 'met'), fullfile(OUT, 'met_only.mat'), '');
dump_(macos.view_rx('visible', false, 'bodies', 'patch', 'bundle', 'fans', 'nrays', 7), fullfile(OUT, 'met_patch_fans.mat'), '');
cd(old);
macos.load_rx(cass);
dump_(macos.view_rx('visible', false, 'bodies', 'patch', 'bundle', 'fans'), fullfile(OUT, 'cass_patch_fans.mat'), '');
dump_(macos.view_rx('visible', false, 'elts', [2 5], 'hide', 3), fullfile(OUT, 'cass_elts_hide.mat'), '');
fprintf('EXPORT DONE\n');
exit(0);

function dump_(fig, matfile, png)
    drawnow;
    axs = flipud(findall(fig, 'Type', 'axes'));            % creation order
    A = cell(1, numel(axs));
    for ia = 1:numel(axs)
        ax = axs(ia);
        ch = flipud(allchild(ax));                         % creation order
        O = {};
        for i = 1:numel(ch)
            h = ch(i);  o = struct();  o.type = h.Type;
            switch h.Type
                case 'patch'
                    o.V = h.Vertices;  o.F = h.Faces;
                    o.face = cs_(h.FaceColor);  o.face_alpha = cs_(h.FaceAlpha);
                    o.edge = cs_(h.EdgeColor);  o.edge_alpha = cs_(h.EdgeAlpha);
                    o.lw = h.LineWidth;
                case 'line'
                    o.X = h.XData;  o.Y = h.YData;  o.Z = h.ZData;
                    o.color = h.Color;  o.lw = h.LineWidth;  o.ls = h.LineStyle;  o.marker = h.Marker;
                    o.msize = h.MarkerSize;  o.mface = cs_(h.MarkerFaceColor);
                case 'text'
                    o.pos = h.Position;  o.str = char(string(h.String));
                    if isempty(o.str), continue; end
                otherwise
                    continue
            end
            O{end+1} = o; %#ok<AGROW>
        end
        a = struct();
        a.objs = O;
        a.title = char(string(ax.Title.String));
        a.cam_pos = ax.CameraPosition;  a.cam_tgt = ax.CameraTarget;  a.cam_up = ax.CameraUpVector;
        a.cam_va = ax.CameraViewAngle;  a.view = ax.View;  a.proj = ax.Projection;
        a.xlim = ax.XLim;  a.ylim = ax.YLim;  a.zlim = ax.ZLim;
        A{ia} = a;
    end
    S = struct();  S.axes = {A};  S.name = fig.Name;  S.figpos = fig.Position;
    tl = findall(fig, 'Type', 'tiledlayout');
    if ~isempty(tl), S.suptitle = char(string(tl(1).Title.String)); else, S.suptitle = ''; end
    save(matfile, '-struct', 'S', '-v7');
    if ~isempty(png), print(fig, png, '-dpng', '-r150'); end
    close(fig);
    fprintf('wrote %s (%d axes)\n', matfile, numel(axs));
end

function v = cs_(x)
    if ischar(x) || isstring(x), v = char(x); else, v = double(x); end
end
