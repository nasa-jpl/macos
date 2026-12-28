function s = trace(srf)
%MACOS.TRACE  Run a full ray trace through element SRF.
%   s = macos.trace(SRF) returns a struct with fields:
%       .nRays   number of successful rays
%       .rmsWFE  RMS wavefront error (WaveUnits)
%   SRF defaults to num_elt() (last element / image plane).
%
%   Required before opd / intensity / complex_field / dx_at queries.
%
%   SRF may not be a Segment, NSRefractor or NSReflector element: the engine
%   does not evaluate at one (error macos:trace:noEvaluation).  For the
%   crossings of every element, of any type: macos.ray_hist('on'), a trace to
%   a later element, then macos.ray_hist(nRays).
if nargin < 1
    srf = macos.num_elt();
end
validateattributes(srf, {'numeric'}, {'scalar','integer','positive'});
try
    [s.nRays, s.rmsWFE] = mmacos('trace_rays', srf);
catch err
    % name the one refusal that depends on the element's type; a trace that
    % succeeds pays nothing for this
    ty = '';
    try
        if srf <= macos.num_elt(), ty = macos.get_elt_info(srf).type; end
    catch
    end
    if any(strcmp(ty, {'Segment', 'NSRefractor', 'NSReflector'}))
        error('macos:trace:noEvaluation', ...
              ['macos.trace: element %d is a %s, and the engine does not evaluate at a Segment or ' ...
               'non-sequential element.  For the crossings of every element: macos.ray_hist(''on''), ' ...
               'a trace to a later element, then macos.ray_hist(nRays).'], srf, ty);
    end
    rethrow(err);
end
end
