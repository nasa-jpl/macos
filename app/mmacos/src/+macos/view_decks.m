function out = view_decks(decks, opts)
%MACOS.VIEW_DECKS  Draw one prescription, or several that share parts, to scale: the whole layout, a close-up at each
%   station, and a table of the beam at each part.  For a detailed look at where the parts are and where the beams go.
%
%   out = macos.view_decks({'bench_test.in', 'bench_ref.in'}, 'save', 'out/bench')
%   out = macos.view_decks({'lens.in'}, 'save', 'out/lens')
%
%   Every deck is loaded and traced by the engine and drawn by macos.view_rx: the rays are the engine's and the
%   bodies are the prescription's.  This function adds what a reader needs to judge a layout: one color for each
%   deck's path, the parts' names in place of element numbers, a scale bar, a close-up at each station, and the
%   beam at each part as numbers.
%
%   It writes, with PREFIX the 'save' option:
%     PREFIX_layout.png          the whole layout, seen square-on to the plane its parts lie in (from the side, the
%                                light going to the right, when they lie on one line)
%     PREFIX_stations_pNN.png    a close-up at each station (parts close together), lenses in cross-section
%     PREFIX_beams.txt           for each deck and part: the beam's diameter there, the aperture's, how far toward
%                                the aperture's edge the arriving beam reaches (above 1: it is stopped), the beam's
%                                offset from the part's reference point (RptElt: the vertex in most decks, the pole
%                                of an off-axis section), and the rays stopped
%
%   How the parts are drawn: a lens or a plate as its cross-section, to scale; a mirror as a dark slab whose
%   thickness is a drawing's, not the mirror's (the reflecting face is the slab's face at the vertex, and for a
%   beamsplitter's face the slab can lie on the side the light comes from); a part with no aperture in the deck as
%   wide as the beam on it, so its drawn size says nothing of the real part's.
%
%   What to look for (a ray that an aperture stops is red along its whole length, from the source on, and ends at
%   the part that stopped it):
%     - does each path go through the middle of each part, and is each part as large as the beam there?
%     - where decks share parts, do the copies lie on top of one another?
%     - does the beam focus where the layout says it does, and is it collimated where it should be?
%     - does any part stand in a beam it does not belong to?
%
%   Options:
%     'save'        PREFIX of the files written (a folder and the start of a name).  Empty: nothing is written
%     'names'       a name for each deck's path (default: the file's name)
%     'link'        parts closer together than this make one station, in the deck's units (default: the larger of
%                   2 % of the layout's extent and the median diameter of the parts)
%     'model_size'  the engine's model size (default: the smallest power of two that holds every deck's nGridpts,
%                   and at least 128)
%     'visible'     show the figures (default false)
%
%   The engine's session is re-initialized for each deck: whatever was loaded before the call is gone after it.
%
%   The unit of length written on the pictures and in the table is the one the FIRST deck names (BaseUnits).  The
%   decks are taken to share it: nothing is converted.  A first deck that names none is drawn in its own numbers;
%   the layout's title and the table then say that it names none, and a scale bar shows a bare number.
%
%   out: .pictures   the files written
%        .station    one for each close-up: .name, .ctr (its middle), .half (its half-width), .D (the largest part's
%                    diameter), .parts (indices into .beam), .decks, .perp (the direction across the beam there)
%        .beam       the table, one for each part of each deck: .k (the element), .deck, .name, .type, .vpt (the
%                    vertex), .ctr (the beam's middle on the part), .psi (the part's axis), .D (the drawn diameter:
%                    the aperture's, or the beam's when the deck gives none), .beam_d, .ap_d and .ap_kind ('round',
%                    'none' or 'other'), .filled (the table's `reached`), .off (its `off centre`), .rays, .stopped,
%                    .perp
%        .stopped    one line for each part that stops rays
%        .shared, .apart, .turned   the names more than one deck holds, and how far apart their copies are in place
%                    and in direction
%        .summary    the six lines of counts
%        .normal, .up   the view;  .source   where each deck's rays start;  .link, .model_size   as used
%
%   Errors:
%     macos:view_decks:noDeck      no deck was given
%     macos:view_decks:names       'names' does not hold one name for each deck
%     macos:view_decks:notFound    a deck's file is not found
%     macos:view_decks:modelSize   'model_size' is smaller than a deck's nGridpts
%
%   The last six lines printed hold counts only (also in out.summary): RENDERED, RAYS STOPPED, BEAM NEAR AN EDGE,
%   BEAM OFF CENTRE, NO APERTURE IN THE DECK, SHARED PARTS.
%
%   See also: macos.view_rx, macos.view_std, macos.ray_hist, macos.get_elt_info.

arguments
    decks (1,:) cell
    opts.save (1,:) char = ''
    opts.names (1,:) cell = {}
    opts.link (1,1) double = 0
    opts.model_size (1,1) double = 0
    opts.visible (1,1) logical = false
end

nD = numel(decks);
if nD < 1, error('macos:view_decks:noDeck', 'give at least one deck'); end
if isempty(opts.names)
    opts.names = cell(1, nD);
    for d = 1:nD, [~, opts.names{d}] = fileparts(decks{d}); end
end
if numel(opts.names) ~= nD, error('macos:view_decks:names', 'give one name for each deck'); end

% ---- the decks as text: names of the parts, the grid, the units -----------------------------------------------
txt = cell(1, nD);  ng = 0;
for d = 1:nD
    if ~exist(decks{d}, 'file'), error('macos:view_decks:notFound', 'deck not found: %s', decks{d}); end
    txt{d} = fileread(decks{d});
    tok = regexp(txt{d}, '(?m)^\s*nGridpts=\s*(\d+)', 'tokens', 'once');
    if ~isempty(tok), ng = max(ng, str2double(tok{1})); end
end
% the unit of length is the one the first deck names.  A deck that names none is drawn in its own numbers, and the
% pictures say so: the engine's default for such a deck is not a fact about it
unit = regexp(txt{1}, '(?m)^\s*BaseUnits=\s*(\S+)', 'tokens', 'once');
if isempty(unit) || strcmpi(unit{1}, 'none'), unit = '';  said = 'the deck''s own units (it names none)'; else, unit = unit{1};  said = unit; end
ms = opts.model_size;
if ms == 0, ms = max(128, 2^nextpow2(max(ng, 1))); end
if ms < ng, error('macos:view_decks:modelSize', 'model_size %d is smaller than a deck''s nGridpts (%d)', ms, ng); end

% ---- pass 1: where the parts are, to find the plane they lie in ------------------------------------------------
C = zeros(3, 0);
for d = 1:nD
    macos.init(ms);
    nE = macos.load_rx(decks{d});
    for k = 1:nE, C(:, end+1) = macos.get_elt_vpt(k); end %#ok<AGROW>
end
[nrm, upv, flat] = plane_(C);
rgt = cross(upv, nrm);

% ---- pass 2: trace each deck, measure its beam at each part, draw it into one master axes ----------------------
cols = palette_(nD);
srcs = zeros(3, nD);                            % where each path's rays start
vis = 'off';  if opts.visible, vis = 'on'; end
figM = figure('Visible', 'off');
axM = axes('Parent', figM);  hold(axM, 'on');
P = struct('k', {}, 'deck', {}, 'name', {}, 'type', {}, 'vpt', {}, 'ctr', {}, 'psi', {}, 'D', {}, 'beam_d', {}, ...
           'ap_d', {}, 'ap_kind', {}, 'filled', {}, 'off', {}, 'rays', {}, 'stopped', {}, 'perp', {});
for d = 1:nD
    macos.init(ms);
    nE = macos.load_rx(decks{d});
    nm = regexp(txt{d}, '(?m)^\s*EltName=\s*(\S+)', 'tokens');
    nm = cellfun(@(c) c{1}, nm, 'UniformOutput', false);
    if numel(nm) ~= nE, nm = arrayfun(@(k) sprintf('E%d', k), 1:nE, 'UniformOutput', false); end
    [Pd, srcs(:, d)] = measure_(nE, nm, d, nrm); %#ok<AGROW>
    P = [P, Pd]; %#ok<AGROW>
    macos.view_rx('ax', axM, 'ray_color', cols(d, :), 'labels', false, 'glass', 'section', ...
                  'section_up', section_up_(Pd, nrm, upv), 'view', [0 90]);
end
title(axM, '');
P = P(~strcmp({P.type}, 'Return'));              % view_rx does not draw Return elements

% ---- stations: parts closer together than the link -------------------------------------------------------------
ctr = [P.ctr];
extent = max(vecnorm(ctr - mean(ctr, 2))) * 2;
Dall = [P.D];  Dall = Dall(isfinite(Dall) & Dall > 0);
link = opts.link;
if link <= 0, link = max([0.02 * extent, median(Dall), eps]); end
S = stations_(P, link, 0.15 * median(Dall));
segs = zeros(3, 2, 0);                          % each path's line from part to part: a label is kept off it
for d = 1:nD
    c = [srcs(:, d), P([P.deck] == d).ctr];
    for i = 1:size(c, 2) - 1, segs(:, :, end+1) = c(:, [i, i + 1]); end %#ok<AGROW>
end

% ---- the table of beams ----------------------------------------------------------------------------------------
[lines, stopped] = table_(P, opts.names, decks, said);
[shared, apart, turned] = shared_(P);

% ---- page 1: the whole layout ----------------------------------------------------------------------------------
pictures = {};
tagp = zeros(3, numel(S));
for s = 1:numel(S)
    tagp(:, s) = side_(S(s).ctr, S(s).perp, 0.5 * S(s).D + 0.035 * extent, segs, tagp(:, 1:s - 1));
end
box = [ctr, tagp, srcs];                         % what the page must hold, across and up
wide = max(rgt.' * box) - min(rgt.' * box);  tall = max(upv.' * box) - min(upv.' * box);
pw = 16;  ph = min(max(1.6 + 0.80 * pw * 1.12 * tall / max(1.12 * wide, eps), 6), 20);
fig1 = page_(pw, ph, vis);
ax1 = copyobj(axM, fig1);
set(ax1, 'Units', 'normalized', 'Position', [0.05 0.9 / ph, 0.80, 1 - 1.5 / ph]);
look_(ax1, nrm, upv);
for s = 1:numel(S)
    tag_(ax1, S(s).ctr, tagp(:, s), S(s).name, 9);
end
hold_(ax1, box, 0.06 * max(wide, tall), nrm);
hl = gobjects(1, nD);
for d = 1:nD
    hl(d) = plot3(ax1, NaN, NaN, NaN, '-', 'Color', cols(d, :), 'LineWidth', 2.5, 'DisplayName', opts.names{d});
end
hl(end+1) = plot3(ax1, NaN, NaN, NaN, '-', 'Color', [0.85 0.25 0.20], 'LineWidth', 2.5, ...
                  'DisplayName', 'a ray an aperture stops');
lg = legend(ax1, hl, 'Location', 'northeastoutside', 'Interpreter', 'none', 'FontSize', 10);
title(lg, 'paths');
title(ax1, {sprintf('%s   (%s; lengths in %s)', 'the whole layout', seen_(nrm, upv, flat), said), ' '}, ...
      'Interpreter', 'none', 'FontSize', 12);
if ~isempty(opts.save)
    pictures{end+1} = [opts.save, '_layout.png'];
    save_(fig1, pictures{end});
end

% ---- pages 2..: a close-up at each station ---------------------------------------------------------------------
nc = 3;  nr = 2;  per = nc * nr;
for pg = 1:ceil(numel(S) / per)
    rows = min(nr, ceil((numel(S) - (pg - 1) * per) / nc));     % a page is as tall as the rows it holds
    figP = page_(16, 5.3 * rows, vis);
    for j = 1:per
        s = (pg - 1) * per + j;
        if s > numel(S), break; end
        col = mod(j - 1, nc);  row = floor((j - 1) / nc);
        axp = copyobj(axM, figP);
        set(axp, 'Units', 'normalized', ...
            'Position', [0.045 + col * 0.325, (rows - 1 - row + 0.12) / rows, 0.275, 0.77 / rows]);
        look_(axp, nrm, upv);
        w = S(s).half;
        crop_(axp, S(s).ctr, w, nrm);
        seen = {};
        for i = S(s).parts
            key = sprintf('%s@%.0f,%.0f,%.0f', P(i).name, P(i).ctr / max(link / 20, eps));
            if any(strcmp(seen, key)), continue; end
            seen{end+1} = key; %#ok<AGROW>
            if numel(seen) == 1, placed = zeros(3, 0); end
            p = side_(P(i).ctr, P(i).perp, 0.5 * min(P(i).D, 1.2 * w) + 0.14 * w, segs, placed);
            placed(:, end+1) = p; %#ok<AGROW>
            tag_(axp, P(i).ctr, p, P(i).name, 9);
        end
        bar_(axp, S(s).ctr, w, rgt, upv, nrm, unit);
        title(axp, {sprintf('%s   (%s)', S(s).name, strjoin(opts.names(S(s).decks), ', ')), ' '}, ...
              'Interpreter', 'none', 'FontSize', 11);
    end
    if ~isempty(opts.save)
        pictures{end+1} = sprintf('%s_stations_p%02d.png', opts.save, pg); %#ok<AGROW>
        save_(figP, pictures{end});
    end
    if ~opts.visible, close(figP); end
end
if ~opts.visible, close(fig1); end
close(figM);

if ~isempty(opts.save)
    fid = fopen([opts.save, '_beams.txt'], 'w');
    fprintf(fid, '%s\n', lines{:});
    fclose(fid);
end

out = struct('pictures', {pictures}, 'station', S, 'beam', P, 'stopped', {stopped}, 'shared', {shared}, ...
             'apart', apart, 'turned', turned, 'summary', {{}}, 'normal', nrm, 'up', upv, 'link', link, 'model_size', ms, 'source', srcs);
hard = P(~ismember({P.type}, {'Reference', 'Return'}));          % the parts that are hardware
near = nnz([hard.filled] > 0.9);
wide = 0.01 * max([hard.beam_d, 0]);                             % a focus (a beam under 1 % of the widest) is not counted
off = nnz([hard.off] > 0.05 * [hard.beam_d] & [hard.beam_d] > wide);
bare = nnz(strcmp({hard.ap_kind}, 'none'));
moved = nnz(apart > 1e-6 | turned > 1e-6);
said = {sprintf('RENDERED: %d deck(s), %d parts, %d stations, %d picture(s)', nD, numel(P), numel(S), numel(pictures)), ...
        sprintf('RAYS STOPPED: at %d part(s)', numel(stopped)), ...
        sprintf('BEAM NEAR AN EDGE: at %d part(s) (the beam that arrives reaches over 0.9 of the aperture''s radius; a stop counts)', near), ...
        sprintf('BEAM OFF CENTRE: at %d part(s) (its middle is over 5 %% of its diameter from the part''s centre; a focus is not counted)', off), ...
        sprintf('NO APERTURE IN THE DECK: %d of %d parts (the model does not know their size)', bare, numel(hard))};
if isempty(shared)
    said{end+1} = 'SHARED PARTS: no name is in more than one path';
elseif moved == 0
    said{end+1} = sprintf('SHARED PARTS: %d names in more than one path, every copy in one place and direction', numel(shared));
else
    said{end+1} = sprintf('SHARED PARTS: %d names in more than one path, %d NOT in one place and direction', numel(shared), moved);
end
fprintf('%s\n', said{:});
out.summary = said;
end

% =====================================================================================================================
function [nrm, upv, flat] = plane_(C)
%PLANE_  The direction to look from (the normal of the plane the parts lie in) and the direction that is up in the
%   picture.  FLAT: 2 = the parts lie in one plane, 1 = on one line, 3 = neither (their best-fit plane is used).
[U, S, ~] = svd(C - mean(C, 2), 'econ');
s = diag(S);  s(end+1:3) = 0;
if size(U, 2) < 3, U = [U, null(U.')]; end
if s(1) == 0 || s(2) < 1e-6 * s(1)                 % on one line: a side view, the light going to the right
    flat = 1;
    a = U(:, 1);
    if s(1) == 0, a = [0; 0; 1]; end
    if dot(a, C(:, end) - C(:, 1)) < 0, a = -a; end
    [~, i] = min(abs(a));                          % the axis most square to the line (x before y before z)
    nrm = zeros(3, 1);  nrm(i) = 1;
    nrm = nrm - dot(nrm, a) * a;  nrm = nrm / norm(nrm);
    upv = up_(nrm);
    if dot(cross(upv, nrm), a) < 0, nrm = -nrm; upv = up_(nrm); end
else
    flat = 2 + (s(3) > 1e-3 * s(1));
    nrm = U(:, 3);
    [~, i] = max(abs(nrm));
    if nrm(i) < 0, nrm = -nrm; end                 % from above, for a table in the x-y plane
    nrm(abs(nrm) < 1e-9) = 0;  nrm = nrm / norm(nrm);
    upv = up_(nrm);
end
end

function upv = up_(nrm)
c = [0; 1; 0];
if abs(dot(c, nrm)) > 0.9, c = [0; 0; 1]; end
upv = c - dot(c, nrm) * nrm;  upv = upv / norm(upv);
end

function txt = seen_(nrm, upv, flat)
rgt = cross(upv, nrm);
if max(abs(nrm)) > 0.999
    txt = sprintf('seen from %s: %s to the right, %s up', axis_(nrm), axis_(rgt), axis_(upv));
else
    txt = sprintf('seen from the direction (%.2f %.2f %.2f)', nrm);
end
if flat == 3, txt = [txt, '; the parts do not lie in one plane, this is their best-fit plane']; end
end

function txt = axis_(v)
% the name of the axis a unit vector lies along, with its sign: +X, -Z
[~, i] = max(abs(v));
sg = '+-';  ax = 'XYZ';
txt = [sg(1 + (v(i) < 0)), ax(i)];
end

function [Pd, src] = measure_(nE, nm, d, nrm)
%MEASURE_  The beam at each element of the loaded deck, from ONE full trace: the crossings from the engine's
%   ray-position history, and the element whose aperture stopped each ray from the engine's own record of that trace
%   (macos.get_ray_status, as macos.view_rx reads it).  The history holds for every element type, and a trace cannot
%   be stepped to a Segment or a non-sequential element.  The stop record is the clipping element for a sequential
%   element and for a Segment; a ray stopped inside a non-sequential group is recorded at the group's last element.
macos.ray_hist('on');
t = macos.trace();
h = macos.ray_hist(t.nRays);
macos.ray_hist('off');
st = macos.get_ray_status(t.nRays);
clip = zeros(t.nRays, 1);
clip(st.status == 1) = double(st.fail_elt(st.status == 1));
if any(clip > nE)
    % the engine's end-of-trace stamp: the ray lost its light and no element was recorded for it (no case is known)
    warning('macos:view_decks:stopNotRecorded', ...
            'view_decks: %d stopped ray(s) have no recorded stopping element; they are counted as unstopped.', nnz(clip > nE));
end
lit = clip == 0;                                      % rays no aperture stops
Pd = struct('k', {}, 'deck', {}, 'name', {}, 'type', {}, 'vpt', {}, 'ctr', {}, 'psi', {}, 'D', {}, 'beam_d', {}, ...
            'ap_d', {}, 'ap_kind', {}, 'filled', {}, 'off', {}, 'rays', {}, 'stopped', {}, 'perp', {});
for k = 1:nE
    info = macos.get_elt_info(k);
    vp = macos.get_elt_vpt(k);  vp = vp(:);
    ps = macos.get_elt_psi(k);  ps = ps(:);
    if norm(ps) == 0, ps = [0; 0; 1]; else, ps = ps / norm(ps); end
    xa = info.x_obs(:);                               % the aperture's frame, as macos.view_rx builds it
    if norm(xa) < 1e-9, [~, i0] = min(abs(ps));  xa = zeros(3, 1);  xa(i0) = 1; end
    xa = xa - dot(xa, ps) * ps;  xa = xa / norm(xa);
    ya = cross(ps, xa);
    rp = mmacos('elt_rpt', double(k), zeros(3, 1), 0, 1);  rp = rp(:);   % where the prescription has the beam land:
    if any(~isfinite(rp)), rp = vp; end                                   % the vertex, but for an off-axis section
    m = h.ok(:, k + 1) & (lit | clip > k);            % the rays with light AFTER this part's aperture
    came = h.ok(:, k + 1) & (lit | clip >= k);        % ... and those that ARRIVE with light
    Q = reshape(h.P(:, m, k + 1), 3, []);
    A = reshape(h.P(:, came, k + 1), 3, []);
    r = struct('k', k, 'deck', d, 'name', nm{k}, 'type', info.type, 'vpt', vp, 'ctr', vp, 'psi', ps, 'D', NaN, ...
               'beam_d', NaN, 'ap_d', NaN, 'ap_kind', 'other', 'filled', NaN, 'off', NaN, 'rays', nnz(m), ...
               'stopped', nnz(clip == k), 'perp', [0; 0; 0]);
    if ~isempty(Q)
        Uq = [xa.'; ya.'] * (Q - vp);                 % the crossings in the aperture's plane, about the vertex
        r.ctr = mean(Q, 2);
        r.beam_d = 2 * max(vecnorm(Uq - mean(Uq, 2)));
        r.off = norm([xa.'; ya.'] * (mean(Q, 2) - rp));
    end
    reach = NaN;                                      % the farthest ARRIVING ray from the vertex: the engine's own
    if ~isempty(A), reach = max(vecnorm([xa.'; ya.'] * (A - vp))); end    % test of a Circular aperture is about the vertex
    if info.ap_type == 0
        r.ap_kind = 'none';
    elseif info.ap_type == 1 && info.ap_vec(1) > 0
        if isnan(reach) || info.ap_vec(1) < 50 * max(reach, eps)
            r.ap_kind = 'round';
            r.ap_d = 2 * info.ap_vec(1);              % Circular: ApVec(1) is the radius
            r.filled = reach / info.ap_vec(1);
        else
            r.ap_kind = 'none';                       % a radius over 50 times the beam: a placeholder, as view_rx takes it
        end
    end
    r.D = r.ap_d;
    if ~isfinite(r.D), r.D = r.beam_d; end
    if ~isfinite(r.D), r.D = 0; end
    Pd(end+1) = r; %#ok<AGROW>
end
% the direction across the beam at each part, in the plane of the picture: square to the line between its neighbors.
% A label is set off along it, so that it does not print on the rays.
src = mean(reshape(h.P(:, h.ok(:, 1), 1), 3, []), 2);   % slot 1 of the history is the source's plane
if any(~isfinite(src)), src = Pd(1).ctr; end
pts = [src, Pd.ctr];                                    % the path, point by point
far = 1e-3 * max(vecnorm(pts - mean(pts, 2)));          % two parts closer than this give no direction
for k = 1:numel(Pd)
    here = pts(:, k + 1);
    ia = find(vecnorm(pts(:, 1:k) - here) > far, 1, 'last');
    ib = k + 1 + find(vecnorm(pts(:, k + 2:end) - here) > far, 1, 'first');
    a = here;  b = here;
    if ~isempty(ia), a = pts(:, ia); end
    if ~isempty(ib), b = pts(:, ib); end
    tdir = b - a;
    if norm(tdir) < eps, tdir = Pd(k).psi; end
    perp = cross(tdir / norm(tdir), nrm);
    if norm(perp) < 1e-6, perp = cross(Pd(k).psi, nrm); end
    if norm(perp) < 1e-6, perp = up_(nrm); end
    Pd(k).perp = perp / norm(perp);
end
end

function up = section_up_(Pd, nrm, upv)
%SECTION_UP_  A direction in the plane of the picture that is along no lens's axis: macos.view_rx cuts each lens by
%   the plane through its axis and this direction, so the cut is then the plane of the picture.
rgt = cross(upv, nrm);
glass = Pd(strcmp({Pd.type}, 'Refractor') | strcmp({Pd.type}, 'NSRefractor'));
best = -1;  up = upv;
for ang = 0:179
    u = cosd(ang) * rgt + sind(ang) * upv;
    worst = 1;
    for g = 1:numel(glass)
        a = glass(g).psi - dot(glass(g).psi, nrm) * nrm;
        if norm(a) < 1e-6, continue; end
        worst = min(worst, norm(cross(u, a / norm(a))));
    end
    if worst > best, best = worst;  up = u; end
end
up = up(:).';
end

function S = stations_(P, link, floor_w)
%STATIONS_  Single-linkage groups of parts whose beam centres lie closer than LINK, in the order of the first path.
%   A close-up is at least FLOOR_W in half-width, so that a focus shows the cone that comes to it.
n = numel(P);
ctr = [P.ctr];
g = 1:n;
for i = 1:n
    for j = i + 1:n
        if norm(ctr(:, i) - ctr(:, j)) < link && g(i) ~= g(j)
            g(g == g(j)) = g(i);
        end
    end
end
[~, first] = unique(g, 'stable');
S = struct('name', {}, 'ctr', {}, 'half', {}, 'D', {}, 'parts', {}, 'decks', {}, 'perp', {});
for f = first(:).'
    ii = find(g == g(f));
    c = ctr(:, ii);
    lo = min(c, [], 2);  hi = max(c, [], 2);
    D = max([P(ii).D]);
    names = unique({P(ii).name}, 'stable');
    if numel(names) > 3, label = sprintf('%s .. %s', names{1}, names{end}); else, label = strjoin(names, ' '); end
    S(end+1) = struct('name', label, 'ctr', (lo + hi) / 2, 'half', max(norm(hi - lo) / 2 + 0.9 * D, floor_w), 'D', D, ...
                      'parts', ii, 'decks', unique([P(ii).deck]), 'perp', P(ii(1)).perp); %#ok<AGROW>
end
end

function [lines, stopped] = table_(P, names, decks, unit)
lines = {};  stopped = {};
for d = unique([P.deck])
    [~, f, e] = fileparts(decks{d});
    lines{end+1} = sprintf('BEAMS along path %s (deck %s%s), lengths in %s', names{d}, f, e, unit); %#ok<AGROW>
    lines{end+1} = sprintf('  %3s  %-14s %-12s %10s %10s %8s %10s %8s %8s', 'elt', 'name', 'kind', 'beam dia', ...
                           'apert dia', 'reached', 'off centre', 'rays', 'stopped'); %#ok<AGROW>
    for r = P([P.deck] == d)
        lines{end+1} = sprintf('  %3d  %-14s %-12s %10s %10s %8s %10s %8d %8d', r.k, r.name, r.type, num_(r.beam_d), ...
                               num_(r.ap_d), num_(r.filled), num_(r.off), r.rays, r.stopped); %#ok<AGROW>
        if r.stopped > 0
            stopped{end+1} = sprintf('path %s: %d rays stopped at %s (element %d, %s)', names{d}, r.stopped, ...
                                     r.name, r.k, r.type); %#ok<AGROW>
        end
    end
    lines{end+1} = ''; %#ok<AGROW>
end
[shared, apart, turned] = shared_(P);
lines{end+1} = sprintf('PARTS IN MORE THAN ONE PATH: %d names (their vertices and axes are compared, nothing else)', numel(shared));
for i = 1:numel(shared)
    lines{end+1} = sprintf('  %-14s its copies are %s apart in place, %s microradians in direction', shared{i}, ...
                           num_(apart(i)), num_(1e6 * turned(i))); %#ok<AGROW>
end
if ~isempty(shared)
    lines{end+1} = sprintf('  the largest: %s in place, %s microradians in direction', num_(max(apart)), num_(1e6 * max(turned)));
end
lines{end+1} = '';
lines{end+1} = 'beam dia: twice the largest distance of a ray with light from the middle of the beam, on the part, after its';
lines{end+1} = '    aperture.  One number: for a beam that is not round, the largest.';
lines{end+1} = 'apert dia: the diameter of a Circular aperture.  Blank for an aperture of another shape (this table does not';
lines{end+1} = '    measure those), for none, and for a radius over 50 times the beam (a placeholder, counted as none).';
lines{end+1} = 'reached: the farthest ray that ARRIVES at the part, as its distance from the vertex over the aperture''s radius.';
lines{end+1} = '    Above 1 the beam is larger than the part, and the part stops rays.';
lines{end+1} = 'off centre: the distance of the beam''s middle from the part''s reference point in the prescription (RptElt): the';
lines{end+1} = '    vertex in most decks, the pole of an off-axis section.  A deck that uses RptElt as a pivot somewhere else';
lines{end+1} = '    gets the distance from that pivot.';
lines{end+1} = 'rays: rays with light after the part''s aperture.  stopped: rays that this part''s aperture stopped.';
lines{end+1} = '';
if isempty(stopped)
    lines{end+1} = 'RAYS STOPPED: at no part';
else
    lines{end+1} = sprintf('RAYS STOPPED: at %d part(s)', numel(stopped));
    lines = [lines, cellfun(@(s) ['  ', s], stopped, 'UniformOutput', false)];
end
end

function [shared, apart, turned] = shared_(P)
%SHARED_  The names that more than one path holds, how far apart the copies' vertices are, and the largest angle
%   between the copies' axes (radians).  Nothing else of the copies is compared: not a radius, not a glass.
shared = {};  apart = [];  turned = [];
names = unique({P.name}, 'stable');
for i = 1:numel(names)
    q = P(strcmp({P.name}, names{i}));
    [~, first] = unique([q.deck], 'stable');           % one copy from each deck: two parts of one name in one deck are
    q = q(first);                                      % that deck's own affair, not a disagreement between paths
    if numel(q) < 2, continue; end
    v = [q.vpt];  w = [q.psi];
    far = 0;  ang = 0;
    for a = 1:size(v, 2)
        far = max(far, max(vecnorm(v - v(:, a))));
        ang = max(ang, max(acos(max(-1, min(1, w(:, a).' * w)))));
    end
    shared{end+1} = names{i};  apart(end+1) = far;  turned(end+1) = ang; %#ok<AGROW>
end
end

function s = num_(v)
if ~isfinite(v), s = '';  elseif v == 0, s = '0';  else, s = sprintf('%.4g', v); end
end

function c = palette_(n)
% no red and no orange: macos.view_rx draws a stopped ray in red
base = [0.00 0.55 0.10; 0.00 0.35 0.90; 0.55 0.20 0.75; 0.00 0.60 0.65; 0.50 0.45 0.00; 0.25 0.25 0.25];
c = base(mod(0:n - 1, size(base, 1)) + 1, :);
end

function fig = page_(wid, hgt, vis)
% a page of a known size in inches: print's default sizes a page from the screen (it clamps a tall figure)
fig = figure('Visible', vis, 'Color', 'w', 'Units', 'inches', 'Position', [0.5 0.5 wid hgt], ...
             'PaperUnits', 'inches', 'PaperPositionMode', 'manual', 'PaperSize', [wid hgt], ...
             'PaperPosition', [0 0 wid hgt]);
end

function save_(fig, file)
folder = fileparts(file);
if ~isempty(folder) && ~exist(folder, 'dir'), mkdir(folder); end
print(fig, file, '-dpng', '-r150');
end

function look_(ax, nrm, upv)
axis(ax, 'equal');  grid(ax, 'on');
view(ax, nrm(:).');
camup(ax, upv(:).');
set(ax, 'Projection', 'orthographic', 'FontSize', 9, 'Box', 'on');
end

function crop_(ax, c, w, nrm)
lim = {'XLim', 'YLim', 'ZLim'};
for i = 1:3
    if abs(nrm(i)) > 0.9, continue; end             % the axis looked along: keep everything in depth
    set(ax, lim{i}, c(i) + [-w, w]);
end
end

function p = side_(c, perp, off, segs, taken)
%SIDE_  Where a part's label goes: off the beam to one side or the other, whichever is clearer of every path's line
%   and of the labels already placed.
best = -1;  p = c + off * perp;
for sgn = [1, -1]
    q = c + sgn * off * perp;
    clear_of = inf;
    for i = 1:size(segs, 3)
        a = segs(:, 1, i);  b = segs(:, 2, i);
        t = max(0, min(1, dot(q - a, b - a) / max(dot(b - a, b - a), eps)));
        clear_of = min(clear_of, norm(q - (a + t * (b - a))));
    end
    if ~isempty(taken), clear_of = min(clear_of, min(vecnorm(taken - q))); end
    if clear_of > best, best = clear_of;  p = q; end
end
end

function hold_(ax, box, margin, nrm)
% limits that hold every point of BOX with a margin, but for the axis looked along
lim = {'XLim', 'YLim', 'ZLim'};
for i = 1:3
    if abs(nrm(i)) > 0.9, continue; end
    now = get(ax, lim{i});
    set(ax, lim{i}, [min(now(1), min(box(i, :)) - margin), max(now(2), max(box(i, :)) + margin)]);
end
end

function tag_(ax, c, p, txt, fs)
plot3(ax, [c(1) p(1)], [c(2) p(2)], [c(3) p(3)], '-', 'Color', [0.55 0.57 0.62], 'LineWidth', 0.5);
text(ax, p(1), p(2), p(3), txt, 'FontSize', fs, 'Color', [0.10 0.12 0.30], 'HorizontalAlignment', 'center', ...
     'VerticalAlignment', 'middle', 'Interpreter', 'none', 'BackgroundColor', [1 1 1], 'Margin', 1, 'Clipping', 'on');
end

function bar_(ax, c, w, rgt, upv, nrm, unit)
% a scale bar of a round length, about a quarter of the panel wide, at the lower left
len = 0.5 * w;
p10 = 10^floor(log10(len));
step = [1 2 5 10];
len = p10 * step(find(step * p10 <= len, 1, 'last'));
p0 = c - 0.88 * w * rgt - 0.88 * w * upv + 0 * nrm;
p1 = p0 + len * rgt;
plot3(ax, [p0(1) p1(1)], [p0(2) p1(2)], [p0(3) p1(3)], '-', 'Color', 'k', 'LineWidth', 3);
pt = (p0 + p1) / 2 + 0.07 * w * upv;
text(ax, pt(1), pt(2), pt(3), strtrim(sprintf('%g %s', len, unit)), 'FontSize', 9, 'HorizontalAlignment', 'center', ...
     'VerticalAlignment', 'bottom', 'BackgroundColor', [1 1 1], 'Margin', 1);
end
