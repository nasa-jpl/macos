function how = harvest_exit_pupil(m, ox, who, rx_path)
%HARVEST_EXIT_PUPIL  Put the engine's reference sphere where the harvest's was.
%   how = harvest_exit_pupil(M, OX, WHO, RX_PATH) is called by run_compare
%   and run_simulator after each prescription load and before the baseline
%   trace.  M is the macos.Session, OX the harvest (dw_dx_multi and its
%   family), WHO the caller's name (the prefix of the warning identifier),
%   RX_PATH the prescription just loaded.
%
%   A harvest made with reset_xp (the default of run_sensitivities) reads
%   each field's wavefront on the exit-pupil sphere the finder (FEX) placed
%   for that field's chief ray, and holds the sphere while the optics are
%   poked.  The engine side of a comparison has to read on the same sphere.
%   Until 2026-12-25 it read on the sphere the prescription file carries,
%   which is the finder's only if the file was saved after a finder run.
%
%   The runners read the center field, which is the state a load leaves the
%   source in.  This function does what the harvest did for that field:
%   it re-issues the aperture stop, so the chief ray goes through it, and
%   calls the finder once.  The sphere is then held through the pokes.
%
%   The stop is the one the harvest set (OX.stop_elt or OX.stop_obj_pos,
%   stamped since 2026-12-25), else the prescription's own ApStop= line,
%   resolved as +macos/private/field_stop_reaim resolves it.
%
%   HOW says what was done, for the report:
%     'finder'  the finder placed the sphere, on the harvest's axis
%     'file'    the prescription's own sphere is used, because the harvest
%               did not move it: reset_xp false, 'no-effect', or no stamp
%     'file (...)'  the harvest moved it but this call could not: the
%               harvest used pupil_find, or the finder found no pupil
%               element or no stop here.  A warning says which
%               (WHO:exitPupil); the comparison then mixes two spheres.
how = 'file';
if ~isfield(ox, 'reset_xp') || isempty(ox.reset_xp), return; end
v = ox.reset_xp;
if ischar(v) || isstring(v)
    if strcmpi(string(v), 'no-effect'), return; end   % the harvest's finder wrote nothing
elseif ~logical(v)
    return
end
meth = 'fex';
if isfield(ox, 'reset_xp_method') && ~isempty(ox.reset_xp_method)
    meth = char(ox.reset_xp_method);
end
if strcmp(meth, 'pupil_find')
    how = 'file (the harvest used pupil_find)';
    warning([who ':exitPupil'], ['%s: the harvest placed its exit pupil ' ...
        'with pupil_find, which this runner does not repeat -- the ' ...
        'engine side reads on the prescription''s own sphere'], who);
    return
end
% the stop, re-issued as the harvest re-issued it for each field
if isfield(ox, 'stop_elt') && ~isempty(ox.stop_elt)
    m.stop(int32(ox.stop_elt));
elseif isfield(ox, 'stop_obj_pos') && ~isempty(ox.stop_obj_pos)
    p = double(ox.stop_obj_pos);
    m.stop_obj(p(1), p(2), p(3));
else
    tok = regexp(fileread(char(rx_path)), '^\s*ApStop=\s*([^\n%]*)', ...
                 'tokens', 'once', 'lineanchors');
    if ~isempty(tok)
        vals = sscanf(tok{1}, '%f');
        if numel(vals) >= 3                    % object-space form
            m.stop_obj(vals(1), vals(2), vals(3));
        elseif isscalar(vals) && vals == round(vals) && vals >= 1
            m.stop(int32(vals));               % element form
        end
    end
end
ax = 1;                                    % the chief-ray axis
if isfield(ox, 'fex_axis') && strcmp(char(ox.fex_axis), 'centroid'), ax = 0; end
m.modify();                                % the loaded state, no cached trace
try
    macos.fex(ax);
catch me
    if any(strcmp(me.identifier, {'macos:fex:noPupilElt', 'macos:fex:noStop'}))
        how = 'file (the finder could not run here)';
        warning([who ':exitPupil'], ['%s: the harvest read on the exit ' ...
            'pupil the finder placed, but the finder cannot run on this ' ...
            'prescription (%s) -- the engine side reads on the ' ...
            'prescription''s own sphere'], who, me.message);
        return
    end
    rethrow(me);
end
m.modify();                                % the moved sphere takes effect
how = 'finder';
end
