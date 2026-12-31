function T = view_check(opts)
%MACOS.VIEW_CHECK  Test the outlines macos.view_rx draws against the rays.
%   T = macos.view_check() traces the LOADED prescription, draws nothing,
%   and returns a struct array, one entry for each element view_rx would
%   draw with its default options:
%     .k        element number
%     .name     names{k} of the 'names' option; '' without it (mmacos has
%               no element-name getter)
%     .type     element type name
%     .ap_type  aperture type code (macos.get_elt_info)
%     .n_pass   rays that reach the element and are not stopped at it
%     .inside   share of those inside the drawn outline (0 to 1)
%     .n_stopped_here  rays the engine stopped AT this element
%     .stopped_inside  share of those inside the outline (0 for an
%               aperture; an obscuration stops rays inside it)
%     .offset   distance of the outline's center from the passed rays'
%               center, in outline half-widths
%     .width_ratio  outline width over footprint width (width: the larger
%               of the x and y extents; footprint: all crossings)
%     .replaced true where the footprint hull is drawn in place of an
%               outline that lies off the surface (no real sag there, or a
%               reach from the vertex over 50 times the larger of 1
%               BaseUnit and the footprint's); a merely wide one is not
%               replaced
%   A share or distance with no ray to measure is NaN.
%
%   The geometry is view_rx's own (its 'geometry' option), not a copy.
%   A circular or elliptical aperture is a 48-sided polygon inscribed in
%   the true curve, so it leaves 0.2 % of the radius uncovered.  For .inside
%   that polygon is grown about its center by 1/cos(pi/48), to circumscribe
%   the curve; for .stopped_inside it is taken as drawn, inside the curve.
%   Other outlines are used as drawn.
%
%   macos.view_check('names', C): C is a cell of element names, one per
%   element, as for macos.view_rx.
%
%   See also: macos.view_rx, macos.get_ray_status.
arguments
    opts.names cell = {}
end

G = macos.view_rx('geometry', true, 'names', opts.names);
T = struct('k', {}, 'name', {}, 'type', {}, 'ap_type', {}, ...
           'n_pass', {}, 'inside', {}, 'n_stopped_here', {}, ...
           'stopped_inside', {}, 'offset', {}, 'width_ratio', {}, ...
           'replaced', {});
for e = 1:numel(G.E)
    k = G.E(e).k;  B = G.E(e).B;
    on   = G.h.ok(:, k+1);
    here = on & G.clipAt == k;
    pass = on & ~here;
    A  = [B.xa.'; B.ya.'];
    P  = A * (reshape(G.h.P(:, pass, k+1), 3, []) - B.vp);
    S  = A * (reshape(G.h.P(:, here, k+1), 3, []) - B.vp);
    c  = mean(B.B2, 2);
    Bg = B.B2;
    if any(B.ap_type == [1 3 4 5]) && ~B.replaced    % a curve's polygon
        Bg = c + (B.B2 - c)/cos(pi/48);
    end
    wr = NaN;
    if size(B.U, 2) >= 2, wr = extent_(B.B2) / extent_(B.U); end
    T(e).k       = k;
    T(e).name    = '';
    if ~isempty(opts.names) && ~isempty(opts.names{k})
        T(e).name = opts.names{k};
    end
    T(e).type    = B.type;
    T(e).ap_type = B.ap_type;
    T(e).n_pass  = nnz(pass);
    T(e).inside  = mean(inpolygon(P(1,:), P(2,:), Bg(1,:), Bg(2,:)));
    T(e).n_stopped_here = nnz(here);
    T(e).stopped_inside = mean(inpolygon(S(1,:), S(2,:), ...
                                         B.B2(1,:), B.B2(2,:)));
    T(e).offset      = norm(c - mean(P, 2)) / (extent_(B.B2)/2);
    T(e).width_ratio = wr;
    T(e).replaced    = B.replaced;
end
end

% ---------------------------------------------------------------------------
function w = extent_(P)
% the larger of the x and y extents of the points P (2 x M)
w = max(max(P, [], 2) - min(P, [], 2));
end
