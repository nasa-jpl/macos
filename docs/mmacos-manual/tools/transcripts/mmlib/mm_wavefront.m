function s = mm_wavefront(name, m_per_base)
%MM_WAVEFRONT  The loaded prescription's wavefront at its exit pupil: a figure, a listing, three pins.
%   s = mm_wavefront(NAME, M_PER_BASE) runs, on the prescription now loaded (n = its last element),
%       macos.modify;  macos.trace(n);  macos.fex;  macos.modify;  macos.trace(n - 1)
%   and reads macos.opd and macos.opd_mask.  FEX places the exit pupil at element n - 1 and centers
%   the reference sphere on the chief ray (the session's axis; chief unless CENTROID is in force),
%   so the map is the optical path difference against the chief ray on that sphere.  NOTHING is
%   fitted or removed from the map.  The numbers are over the rays of the mask: rms = the standard
%   deviation (N - 1 in the divisor, so about their mean), peak to valley = max - min, same rays.
%
%   M_PER_BASE is meters per BaseUnit of the loaded deck (the map is in BaseUnits).  It is checked
%   against macos.sys_units where that names the unit (1 m, 2 cm, 3 mm, 4 in); a mismatch is an error.
%
%   Handed to the regenerator: the figure NAME (src/media/NAME.png), the listing NAME (the calls and
%   what they printed), and the pins NAME_rms_nm, NAME_pv_nm ('printed': a number of this size sits
%   near the engine's rounding between machines, so it is held to its printed digits) and NAME_nrays.
%   s: rms_nm, pv_nm, nrays, W_nm (rows along y, columns along x), M.
%
%   The figure: columns run along the source grid's x axis and rows along its y axis
%   (macos.opd('orient','xy')), y increasing upward; pixels with no ray are white.  The colors are
%   put into the image directly (a mapped image does not always take its colormap in -batch).
%   The engine is left with the pupil FEX placed: reload the file before any other use.
fac = [1, 1e-2, 1e-3, 2.54e-2];
u = macos.sys_units();
if u.base_unit_id >= 1 && u.base_unit_id <= numel(fac) ...
        && abs(fac(u.base_unit_id) - m_per_base) > 1e-9 * m_per_base
    error('mm_wavefront:units', '%s: M_PER_BASE %g is not the loaded deck''s BaseUnits (%g m)', ...
          name, m_per_base, fac(u.base_unit_id));
end
n = macos.num_elt();
macos.modify();  macos.trace(n);  macos.fex();
macos.modify();  t = macos.trace(n - 1);
W = macos.opd('orient', 'xy');  M = logical(macos.opd_mask('orient', 'xy'));
to_nm = m_per_base * 1e9;
w = W(M) * to_nm;
if numel(w) < 2, error('mm_wavefront:norays', '%s: %d rays in the mask', name, numel(w)); end
s = struct('rms_nm', std(w), 'pv_nm', max(w) - min(w), 'nrays', numel(w), 'W_nm', W * to_nm, 'M', M);

txt = {
 '>> n = macos.num_elt();'
 '>> macos.modify();  macos.trace(n);  macos.fex();       % the exit pupil, sphere on the chief ray'
 '>> macos.modify();  macos.trace(n - 1);                 % to the exit pupil''s element'
 '>> W = macos.opd();  M = macos.opd_mask();'
 sprintf('>> w = W(M) * %g;                                   %% BaseUnits to nm', to_nm)
 '>> fprintf(''%d rays: rms %.3f nm, peak to valley %.3f nm\n'', nnz(M), std(w), max(w) - min(w))'
 sprintf('   %d rays: rms %.3f nm, peak to valley %.3f nm', s.nrays, s.rms_nm, s.pv_nm)};
mm_transcript(name, strjoin(string(txt), newline));
mm_pin([name '_rms_nm'], s.rms_nm, 'printed', sprintf('%.3f', s.rms_nm));
mm_pin([name '_pv_nm'],  s.pv_nm,  'printed', sprintf('%.3f', s.pv_nm));
mm_pin([name '_nrays'],  s.nrays,  'sig5',    sprintf('%d', s.nrays));
if t.nRays ~= s.nrays
    fprintf('mm_wavefront %s: trace reports %d rays, the mask holds %d\n', name, t.nRays, s.nrays);
end

% ---- the figure -------------------------------------------------------------------------------
lo = min(w);  hi = max(w);  if hi <= lo, hi = lo + 1; end
cm = parula(256);
idx = 1 + round((s.W_nm - lo) / (hi - lo) * 255);  idx(~M) = 1;  idx = min(max(idx, 1), 256);
rgb = reshape(cm(idx(:), :), [size(W) 3]);
for c = 1:3, p = rgb(:, :, c);  p(~M) = 1;  rgb(:, :, c) = p; end
sz = [5.4 4.6];                                   % inches; printed at 150 px/in on every machine
f = figure('Visible', 'off', 'Color', 'w', 'Units', 'inches', 'Position', [1 1 sz], ...
           'PaperUnits', 'inches', 'PaperPosition', [0 0 sz], 'PaperPositionMode', 'manual');
ax = axes(f);
image(ax, rgb);  axis(ax, 'xy');  axis(ax, 'equal');  axis(ax, 'tight');
colormap(ax, cm);  clim(ax, [lo hi]);
cb = colorbar(ax);  cb.Label.String = 'OPD against the chief ray (nm)';
xlabel(ax, 'source grid x (sample)');  ylabel(ax, 'source grid y (sample)');
png = fullfile(getenv('MMMAN_WORK'), [name '.png']);
print(f, png, '-dpng', '-r150');  close(f);
mm_figure(name, png);
end
