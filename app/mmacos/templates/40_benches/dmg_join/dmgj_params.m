function P = dmgj_params(varargin)
%DMGJ_PARAMS  The parameter sheet of the DM-gauge bench with a joined reference beam.
%   P = DMGJ_PARAMS() returns the documented defaults; P = DMGJ_PARAMS('dm.nact', 96,
%   'aoi_deg', 15, ...) changes any of them by its dotted name.  Every number of the bench
%   follows from this sheet (dmgj_build); nothing else is typed.  Lengths in mm.
%
%   THE BENCH.  A point source is collimated, folded onto a deformable mirror met at an angle,
%   and the DM is imaged on a camera by an AFOCAL relay (objective, focus, field lens one focal
%   length past the focus).  A second beam (a local oscillator, or any reference) is collimated
%   wider than the first and JOINS it by reflection off the far face of a combiner plate the
%   first beam passes through; from the join on, the two beams share one relay and one camera.
%
%     source -> collimator -> fold -> DM (the stop) -> combiner -> | join -> objective -> focus -> field lens -> camera
%                          oscillator source -> collimator --------^
%
%   See also: dmgj_build, dmgj_run.
P = struct();
P.name = 'dmgj';                 % the bench's name: the files are NAME_test.in, NAME_ref.in, NAME_dm.txt
P.lam  = 632.8e-6;               % wavelength, mm
P.model_size = 512;              % the engine's model size (its DM grid holds 256 points at 512, 1024 at 1024)
P.rays = 247;                    % rays across each beam (odd; at most the model size)

% ---- the deformable mirror: its size is nact x pitch
P.dm.nact  = 64;                 % actuators across
P.dm.pitch = 1.0;                % actuator pitch, mm
P.dm.stop_frac = 1.0;            % the stop on the DM: its radius over half the DM's width
P.dm.grid_per_act = 4;           % points of the DM's surface grid per actuator (3 or more)
P.dm.width = 0.85;               % an influence function's 1/e radius, in pitches (dm_influence_map)
P.aoi_deg  = 20;                 % angle of incidence at the DM, from its normal, degrees

% ---- the test beam
P.overfill = 1.08;               % the beam's radius at the DM over the stop's: the DM's stop, not the source, sets the pupil
P.src.fno  = 15;                 % the collimator's f-number at the beam it makes: focal length / beam diameter
P.fold.aoi_deg = 10;             % incidence at the fold mirror before the DM
P.leg.coll_fold = 400;           % collimator to fold
P.leg.fold_dm   = 900;           % fold to DM
P.leg.dm_comb   = 300;           % DM to the combiner's first face
P.leg.comb_join = 30;            % combiner's far face to the join plane

% ---- the combiner: a plane plate the test beam passes through; the reference reflects off its far face
P.comb.aoi_deg = 45;             % the test beam's incidence on the plate
P.comb.t = 10;                   % thickness
P.comb.n = 1.5151;               % index (N-BK7 at 632.8 nm)

% ---- the relay to the camera (afocal: the DM at the objective's front focus, the field lens one focal length past the focus)
P.relay.fno = 15;                % the objective's f-number at the TEST beam
P.cam.pixel_um = 5.5;            % the camera's pixel, microns
P.cam.pixels   = [2048 2048];    % its format, along +x and +y of the display
P.cam.ppa      = 9;              % camera pixels per actuator wanted along +y (+x is shortened by cos(AOI)); sets the field lens
P.cam.off_image_mm = 0;          % the camera this far BEYOND the DM's image (0: at the image; other values are for trying check i)

% ---- the reference beam (local oscillator)
P.ref.fill = 1.2;                % its radius at the join over the test beam's: it overfills
P.ref.fno  = 15;                 % its collimator's f-number at its own beam
P.ref.leg  = 300;                % its collimator to the combiner

% ---- lenses (plano singlets from Bench.add_lens)
P.lens.n = 1.5;                  % index
P.lens.margin = 1.4;             % a lens's diameter over the widest beam it carries
P.lens.Kc_coll = NaN;            % conic of a collimating lens's curved face (NaN: the builder's seed)
P.lens.Kc_obj  = NaN;            % conic of the objective's curved face (NaN: the builder's seed)
P.zsource = 25;                  % the engine's zSource (the rays leave a point this far along the first leg)

% ---- test states of the DM for the reading stage
P.read.poke_nm = 10;             % a single actuator's poke, nm of surface
P.read.poke_at = [0.35 -0.25];   % which actuator: its place as a fraction of the DM's half width, [+x +y] of the DM
P.read.work_nm = 30;             % the working surface: white commands of this rms over the lit actuators
P.read.seed    = 7;

% ---- overrides, by dotted name
assert(mod(numel(varargin), 2) == 0, 'dmgj_params: name-value pairs.');
for k = 1:2:numel(varargin)
    key = strsplit(varargin{k}, '.');
    assert(isfield_(P, key), 'dmgj_params: no parameter ''%s''.', varargin{k});
    P = setfield(P, key{:}, varargin{k + 1}); %#ok<SFLD>
end
end

function tf = isfield_(S, key)
tf = true;
for k = 1:numel(key)
    if ~isstruct(S) || ~isfield(S, key{k}), tf = false; return, end
    S = S.(key{k});
end
end
