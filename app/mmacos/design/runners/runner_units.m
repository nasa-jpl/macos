function [u, lines] = runner_units(kind, cbm, trans_output, extra, rx_path)
%RUNNER_UNITS  The UNITS block a stage runner prints, and its record.
%   [u, lines] = runner_units(KIND, CBM, TRANS_OUTPUT, EXTRA, RX_PATH) says
%   which units a stage runner's numbers are in.  The runners use two
%   conventions:
%
%     KIND 'deck'  the sensitivities harvest: the wavefront (OPD) is in the
%                  deck's BaseUnits; translations are per BaseUnit
%                  (TRANS_OUTPUT 'base', the default) or per meter ('si');
%                  rotations per rad.  TRANS_OUTPUT 'n/a' leaves the two
%                  rigid-body rows out (a run with no rigid-body channel).
%     KIND 'si'    run_met, run_compare, run_simulator: the wavefront is
%                  in meters (printed as nm) on any deck; translations are
%                  per meter, rotations per rad.
%
%   CBM is meters per BaseUnit of the LOADED deck (each runner has it) and
%   is the number printed for BaseUnits.  The unit NAMES come from
%   macos.sys_units.  Its ids are the index of the spelling in the engine's
%   tables, modulo the table half (src/macos_api_mod.F90, subroutine
%   sys_units): BaseUnits 1 m, 2 cm, 3 mm, 4 in, 0 none; WaveUnits 1 m,
%   2 cm, 3 mm, 4 um, 5 nm, 6 A, 7 in, 0 none.  The factors are the ones
%   the Rx reader sets (src/msmacosio.inc: the BaseUnits branch sets CBM,
%   the WaveUnits branch sets CWM).
%
%   The block never names a unit it cannot stand behind.  The reader takes
%   a unit in any letter case, but sys_units knows only the all-lower and
%   all-upper spellings and reports every other spelling as id 1 (m).  So:
%     - a BaseUnits name whose factor is not CBM to 1e-9 relative is
%       printed as 'unknown'; the number is CBM either way.  Id 0 (the
%       deck says none) is printed as 'none';
%     - WaveUnits is named from the text of the deck RX_PATH: the value of
%       its last WaveUnits= line (the reader keeps the last), when that is
%       one of the spellings above in any letter case, or none.  Any other
%       spelling is printed as 'unknown' with no factor (wave_unit_m =
%       NaN).  When RX_PATH cannot be read the engine's id is used and the
%       block says so; id 1 is then 'unknown'.
%
%   EXTRA is an optional N-by-2 cell of {label, text} rows the runner adds
%   to the block after the translations row; '<BaseUnits>' in a text is
%   replaced by the BaseUnits name.
%
%   u: convention, base_unit, base_unit_m, wave_unit, wave_unit_m, opd,
%   rotation, translation, printed_wavefront, note.  lines: the block, one
%   row per cell, no newline -- print it with the runner's own say.
%
%   See also: run_sensitivities, run_met, run_compare, run_simulator,
%             macos.sys_units.

if nargin < 3 || isempty(trans_output), trans_output = 'base'; end
if nargin < 4, extra = {}; end
if nargin < 5, rx_path = ''; end
kind = char(kind);
trans_output = char(trans_output);

% ids from macos.sys_units; -1 = it could not be asked (no deck, no engine)
bid = -1;  wid = -1;
try
    s = macos.sys_units();
    bid = s.base_unit_id;  wid = s.wave_unit_id;
catch
end
bnames = {'m', 'cm', 'mm', 'in'};
bfac   = [1, 1e-2, 1e-3, 2.54e-2];
wnames = {'m', 'cm', 'mm', 'um', 'nm', 'A', 'in'};
wfac   = [1, 1e-2, 1e-3, 1e-6, 1e-9, 1e-10, 2.54e-2];

bname = 'unknown';
if bid >= 1 && bid <= numel(bnames) ...
        && abs(bfac(bid) - cbm) <= 1e-9 * abs(cbm)
    bname = bnames{bid};
elseif bid == 0 && abs(cbm - 1) <= 1e-9
    bname = 'none';                        % the deck says none: factor 1
end
% WaveUnits: from the deck's own text when RX_PATH can be read (id 1 is m
% OR a spelling sys_units does not know, and the engine may hold another
% deck than RX_PATH on a resumed run); else from the engine's id, and
% the block says so
wname = 'unknown';  wm = NaN;  wtxt = 'unknown';
spelled = deck_value_(rx_path, 'WaveUnits');
if ~isequal(spelled, -1)
    k = find(strcmpi(spelled, [wnames, {'none'}]), 1);
    if isempty(k)
        wtxt = sprintf('unknown (the deck spells it ''%s'')', spelled);
    elseif k > numel(wnames)
        wname = 'none';  wm = 1;           % the deck says none: factor 1
        wtxt = 'none (1 m)';
    else
        wname = wnames{k};  wm = wfac(k);
        wtxt = sprintf('%s (%g m)', wname, wm);
    end
elseif wid >= 2 && wid <= numel(wnames)
    wname = wnames{wid};  wm = wfac(wid);
    wtxt = sprintf('%s (%g m) (from the engine; the deck was not read)', ...
        wname, wm);
elseif wid == 1
    wtxt = 'unknown (the engine reports m; the deck was not read)';
elseif wid == 0
    wname = 'none';  wm = 1;
    wtxt = 'none (1 m) (from the engine; the deck was not read)';
end

u = struct('convention', kind, 'base_unit', bname, 'base_unit_m', cbm, ...
    'wave_unit', wname, 'wave_unit_m', wm, 'opd', '', 'rotation', 'rad', ...
    'translation', '', 'printed_wavefront', '', 'note', '');
row = @(lab, txt) sprintf('    %-21s%s', lab, txt);
bu_txt = sprintf('%s (the deck''s BaseUnits)', bname);
L = {sprintf('  UNITS %s', repmat('-', 1, 63))};
L{end+1} = row('deck', sprintf( ...
    'BaseUnits = %s (%g m), WaveUnits = %s', bname, cbm, wtxt));
for k = 1:size(extra, 1)
    extra{k, 2} = strrep(char(extra{k, 2}), '<BaseUnits>', bname);
end
if strcmp(kind, 'deck')
    u.opd = bname;
    u.translation = bname;
    trans_txt = sprintf('per %s', bu_txt);
    if strcmp(trans_output, 'si')
        u.translation = 'm';
        trans_txt = 'per m (trans_output = ''si'')';
    end
    u.note = ['run_met, run_compare and run_simulator convert this file ' ...
              'to SI on load and report in nm.'];
    L{end+1} = row('wavefront (OPD)', bu_txt);
    if strcmp(trans_output, 'n/a')
        u.rotation = '';  u.translation = '';
    else
        L{end+1} = row('rotations', 'per rad');
        L{end+1} = row('translations', trans_txt);
    end
    L = [L, extra_rows_(row, extra)];
else
    u.opd = 'm';
    u.translation = 'm';
    u.printed_wavefront = 'nm';
    u.note = ['The sensitivities file holds the OPD in the deck''s ' ...
              'BaseUnits; it is converted on load.'];
    L{end+1} = row('wavefront (OPD)', 'm, printed as nm (SI on any deck)');
    L{end+1} = row('rotations', 'rad');
    L{end+1} = row('translations', 'm');
    L = [L, extra_rows_(row, extra)];
end
L{end+1} = ['    ' u.note];
L{end+1} = ['  ' repmat('-', 1, 69)];
lines = L(:);
end

function R = extra_rows_(row, extra)
%EXTRA_ROWS_  The runner's own {label, text} rows, one block row each.
R = {};
for k = 1:size(extra, 1)
    R{end+1} = row(char(extra{k, 1}), char(extra{k, 2}));  %#ok<AGROW>
end
end

function v = deck_value_(rx_path, key)
%DECK_VALUE_  The value the deck's LAST "KEY= value" line gives, as text
%   (the Rx reader overwrites on each such line); -1 when the deck cannot be
%   read or has no such line.
v = -1;
if isempty(rx_path), return; end
try
    txt = fileread(char(rx_path));
catch
    return
end
tok = regexp(txt, ['^[ \t]*' key '[ \t]*=[ \t]*(\S*)'], 'tokens', ...
    'lineanchors', 'ignorecase');
if ~isempty(tok), v = tok{end}{1}; end
end
