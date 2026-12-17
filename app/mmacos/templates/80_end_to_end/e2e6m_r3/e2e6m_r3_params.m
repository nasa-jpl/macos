function P = e2e6m_r3_params(over)
%E2E6M_R3_PARAMS  Round-3 knobs: the 6 m telescope redone; everything
%   unnamed inherits round 1.
%
%   Wraps ../e2e6m/e2e6m_params (round 1, FROZEN, read-only), the way
%   round 2 does, and changes one thing: the TELESCOPE.  Round 1's stage
%   1 solved the three mirrors at once from the spheres; that solve
%   spent optical power, its focal ratio was whichever basin it fell
%   into (the design of record came out at f/25.4 against the f/12-20
%   band), and on the current library it no longer converges.  Round 3
%   figures the mirrors one at a time (confocal_start) on a layout whose
%   third fold is tied for no astigmatism linear in field
%   (linear_astig_fold), then polishes once over the field.  The
%   departures add no power, so the focal ratio is the base spheres' and
%   the f/# gate is met by the layout.
%
%   The back end is round 1's, with ONE number changed: the collimator's
%   focal length, so that the collimated pupil keeps round 1's 47.3 mm
%   at the new focal ratio.  Every mask scale, the imager's camera and
%   the lambda/D bookkeeping downstream of that pupil then stand as
%   round 1 set them, and a difference in a later stage is the
%   telescope's.
%
%   P = E2E6M_R3_PARAMS()      defaults
%   P = E2E6M_R3_PARAMS(OVER)  with top-level field overrides
%
%   See also S1R_LAYOUT_SEARCH, S1R_TELESCOPE, S1R_LATER_STAGES,
%   ../e2e6m/e2e6m_params.

    arguments
        over struct = struct()
    end
    here  = fileparts(mfilename('fullpath'));
    r1dir = fullfile(here, '..', 'e2e6m');
    addpath(r1dir);
    P = e2e6m_params();
    P.outdir = here;               % round-3 artifacts land HERE
    P.r1dir  = r1dir;              % round-1 artifacts, READ-ONLY

    % ---- S1: the 0th-order unobscured layout ----------------------------
    % Picked by s1r_layout_search (s1r_layout_search.txt has the sweep).
    % M1's and M2's folds are the packaging knobs; M3's fold is TIED: it
    % is the fold that leaves no astigmatism linear in field, and
    % s1r_telescope confirms it with the engine.
    P.tel.R_m      = [38.400, 3.800, 4.000];  % M1 concave, M2 CONVEX, M3
    P.tel.T_m      = [17.500, 14.500];        % M1->M2, M2->M3 along the
                                              % folded chief
    P.tel.tilt_deg = [-5.60, 5.70, 5.7498];   % fold about x; M3's is the
                                              % first-order tied value
    P.tel.fold_solve = 3;          % the mirror whose fold the engine
                                   % refines for no linear astigmatism
                                   % ([] = keep tilt_deg as typed)
    P.tel.fp_clear_m = 0.05;       % the detector, at its real size (the
                                   % half-diagonal of the design field),
                                   % stands this far from every foreign
                                   % beam
    % round 1's solve knobs, which this solve does not have: the Zernike
    % radius is the zone each mirror's beams use, and there is no conic
    % pre-stage
    P.tel = rmfield(P.tel, {'lmon_mode','lmon_margin','conic_stage','conic_iters'});

    % ---- S3: the back end, at round 1's collimated pupil -----------------
    P.r3.pupil_m  = 0.0473;        % round 1: 1.20 m / f/25.39
    P.r3.fno_first = 16.66;        % this layout's first order (99.95 m / 6 m)
    P.bk.f_oap1   = 0.788;         % = pupil_m * fno_first: the collimator
                                   % that keeps the 47.3 mm pupil

    % ---- overrides ------------------------------------------------------
    fn = fieldnames(over);
    for i = 1:numel(fn)
        if ~isfield(P, fn{i})
            error('e2e6m_r3_params:unknown', 'unknown parameter "%s"', fn{i});
        end
        P.(fn{i}) = over.(fn{i});
    end
end
