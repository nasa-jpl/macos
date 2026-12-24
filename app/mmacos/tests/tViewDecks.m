classdef tViewDecks < matlab.unittest.TestCase
%TVIEWDECKS  macos.view_decks: one deck or several drawn to scale, and the table of the beam at each part (model 256).
%   Fixture: the manual's CassWithExitPupil.in (self-contained; its parts lie on one line; it names no unit).
%   Each test draws into a temporary folder.  The numbers tested are the table's: the engine's own rays, counted.
%   Two planted errors must be SEEN: a part moved in one deck of two, and a mirror too small for its beam.

    properties
        deck
        out
        size = 256      % this class's suite runs at model 256: view_decks would choose 128 for this deck, and a change
                        % of model size inside one MATLAB process is the engine's heap fault
    end

    methods (TestClassSetup)
        function setup(tc)
            res_root = repo_root_();   % the repository root
            tc.deck = fullfile(res_root, 'docs', 'macos-manual', 'examples', 'CassWithExitPupil.in');
            tc.assumeTrue(isfile(tc.deck), 'manual examples not present');
            tc.out = tempname;
            mkdir(tc.out);
        end
    end

    methods (TestClassTeardown)
        function teardown(tc)
            % view_decks closes its own figures when they are not shown: nothing of another class's is touched here
            if isfolder(tc.out), rmdir(tc.out, 's'); end
        end
    end

    methods (Test)

        function test_one_deck_is_drawn_from_the_side(tc)
            o = macos.view_decks({tc.deck}, 'save', fullfile(tc.out, 'cass'), 'model_size', tc.size);
            tc.verifyGreaterThanOrEqual(numel(o.pictures), 2, 'the whole layout and at least one page of close-ups');
            tc.verifyTrue(all(cellfun(@isfile, o.pictures)));
            tc.verifyTrue(isfile(fullfile(tc.out, 'cass_beams.txt')));
            % the two Return elements are bookkeeping, not parts: view_rx does not draw them, the table does not list them
            tc.verifyEqual({o.beam.name}, {'SecMirObs', 'Primary', 'Secondary', 'Detector'});
            tc.verifyEqual(sort([o.station.parts]), 1:numel(o.beam), 'every part is in one close-up');
            % the parts lie on one line: seen from the side, the light going to the right
            along = o.beam(2).vpt - o.source;  along = along / norm(along);
            tc.verifyGreaterThan(dot(cross(o.up, o.normal), along), 0.99);
            tc.verifyLessThan(abs(dot(o.normal, along)), 1e-9);
            % six lines of counts, by name
            heads = cellfun(@(s) extractBefore(s, ':'), o.summary, 'UniformOutput', false);
            tc.verifyEqual(heads, {'RENDERED', 'RAYS STOPPED', 'BEAM NEAR AN EDGE', 'BEAM OFF CENTRE', 'NO APERTURE IN THE DECK', 'SHARED PARTS'});
            tc.verifyEqual(o.summary{end}, 'SHARED PARTS: no name is in more than one path');
            % the deck names its unit `none`: the table says that it names none, and gives no unit of its own
            tc.verifySubstring(fileread(fullfile(tc.out, 'cass_beams.txt')), 'lengths in the deck''s own units (it names none)');
        end

        function test_the_table_counts_the_engines_rays(tc)
            o = macos.view_decks({tc.deck}, 'model_size', tc.size);
            tc.verifyEmpty(o.pictures, 'nothing is written without `save`');
            b = o.beam;
            % a ray with light after a part either had light after the part before, or was stopped here
            for k = 2:numel(b)
                tc.verifyEqual(b(k).rays + b(k).stopped, b(k - 1).rays, sprintf('rays are not conserved at %s', b(k).name));
            end
            % the secondary's obscuration is the first part and stops the middle of the beam; nothing else stops a ray
            tc.verifyGreaterThan(b(1).stopped, 0);
            tc.verifyEqual([b(2:end).stopped], [0 0 0]);
            tc.verifyEqual(numel(o.stopped), 1);
            tc.verifySubstring(o.stopped{1}, 'SecMirObs');
            % the primary has a round aperture of radius 2.1 and the beam fits it; the secondary has none in the deck
            tc.verifyEqual(b(2).ap_d, 4.2, 'AbsTol', 1e-12);
            tc.verifyLessThanOrEqual(b(2).filled, 1);
            tc.verifyGreaterThan(b(2).filled, 0.5);
            tc.verifyEqual(b(3).ap_kind, 'none');
            tc.verifyTrue(isnan(b(3).ap_d) && isnan(b(3).filled));
            % the beam is centred on every part, and comes to a point on the detector
            tc.verifyLessThan(max([b.off]), 1e-6 * b(2).beam_d);
            tc.verifyLessThan(b(4).beam_d, 1e-3 * b(2).beam_d);
        end

        function test_a_part_moved_in_one_deck_of_two_is_seen(tc)
            moved = fullfile(tc.out, 'moved.in');
            write_(moved, move_(fileread(tc.deck), 'Secondary', [0.05 0 0]));
            o = macos.view_decks({tc.deck, moved}, 'names', {'as drawn', 'moved'}, 'save', fullfile(tc.out, 'two'), 'model_size', tc.size);
            tc.verifyEqual(sort(o.shared), sort({'SecMirObs', 'Primary', 'Secondary', 'Detector'}));
            far = o.apart(strcmp(o.shared, 'Secondary'));
            tc.verifyEqual(far, 0.05, 'AbsTol', 1e-12);
            tc.verifyEqual(sort(o.apart), [0 0 0 0.05], 'AbsTol', 1e-12);
            tc.verifyEqual(o.summary{end}, 'SHARED PARTS: 4 names in more than one path, 1 NOT in one place and direction');
            % in the moved deck the beam is 0.05 off the secondary's centre; in the other it is on it.  (The beam closes
            % onto a curved mirror that now stands to one side, so its middle on the mirror reads 0.0493, not 0.05.)
            sec = o.beam(strcmp({o.beam.name}, 'Secondary'));
            tc.verifyEqual(sec(1).off, 0, 'AbsTol', 1e-9);
            tc.verifyEqual(sec(2).off, 0.05, 'AbsTol', 1e-3);
            tc.verifySubstring(fileread(fullfile(tc.out, 'two_beams.txt')), 'BEAMS along path moved (deck moved.in)');
        end

        function test_a_mirror_too_small_for_its_beam_is_seen(tc)
            small = fullfile(tc.out, 'small.in');
            write_(small, aperture_(fileread(tc.deck), 'Primary', 1.0));
            full = macos.view_decks({tc.deck}, 'model_size', tc.size);
            o = macos.view_decks({small}, 'model_size', tc.size);
            p = o.beam(strcmp({o.beam.name}, 'Primary'));  was = full.beam(strcmp({full.beam.name}, 'Primary'));
            tc.verifyGreaterThan(p.stopped, 0);
            tc.verifyEqual(p.ap_d, 2.0, 'AbsTol', 1e-12);
            % the beam that ARRIVES is as large as before: over the small mirror's radius it reads above 1
            tc.verifyEqual(p.filled, was.filled * 2.1 / 1.0, 'RelTol', 1e-9);
            tc.verifyGreaterThan(p.filled, 1);
            tc.verifyLessThanOrEqual(p.beam_d, 2.0 + 1e-9, 'the beam with light after the mirror fits it');
            tc.verifyTrue(any(contains(o.stopped, 'Primary')));
            tc.verifySubstring(o.summary{2}, 'RAYS STOPPED: at 2 part(s)');
        end

        function test_a_missing_deck_is_refused(tc)
            tc.verifyError(@() macos.view_decks({fullfile(tc.out, 'no_such.in')}), 'macos:view_decks:notFound');
            tc.verifyError(@() macos.view_decks({tc.deck}, 'names', {'a', 'b'}), 'macos:view_decks:names');
            tc.verifyError(@() macos.view_decks({tc.deck}, 'model_size', 8), 'macos:view_decks:modelSize');
        end

        function test_a_segmented_deck_is_measured(tc)
            % A deck that begins with Segment elements (the manual's SegDemo.in, seven of them).  view_decks stepped a
            % trace to every element, which the engine does not do for a Segment, and stopped with 'trace_rays failed'.
            % It now reads one full trace.  Each ray meets one segment, so the segments' rays add up to the beam on the
            % secondary; an aperture planted on the secondary stops rays there and at no segment.
            seg = fullfile(fileparts(tc.deck), 'SegDemo.in');
            o = macos.view_decks({seg}, 'model_size', tc.size);
            b = o.beam;
            isseg = strcmp({b.type}, 'Segment');
            tc.assertEqual(nnz(isseg), 7);
            tc.verifyGreaterThan(min([b(isseg).rays]), 0, 'every segment has rays');
            sm = b(strcmp({b.name}, 'SecMir'));
            tc.assertNumElements(sm, 1);
            tc.verifyEqual(sum([b(isseg).rays]), sm.rays, 'each ray meets one segment and goes on to the secondary');
            tc.verifyEqual([b.stopped], zeros(1, numel(b)), 'nothing stops a ray in the deck as it ships');
            small = fullfile(tc.out, 'seg_small.in');
            write_(small, plant_(fileread(seg), 'SecMir', 0.3 * sm.beam_d));     % 0.6 of the beam's radius
            p = macos.view_decks({small}, 'model_size', tc.size);
            pb = p.beam;
            ps = pb(strcmp({pb.name}, 'SecMir'));
            tc.verifyGreaterThan(ps.stopped, 0);
            tc.verifyEqual(ps.rays + ps.stopped, sm.rays, 'the secondary keeps or stops every ray that reached it');
            tc.verifyEqual([pb(strcmp({pb.type}, 'Segment')).stopped], zeros(1, 7), 'no ray is stopped at a segment');
            tc.verifyTrue(any(contains(p.stopped, 'SecMir')));
        end

    end
end

function txt = move_(txt, name, delta)
% the element NAME moved by DELTA: its VptElt and RptElt lines, found after its EltName line
rows = regexp(txt, '\n', 'split');
at = find(~cellfun(@isempty, regexp(rows, ['^\s*EltName=\s*', name, '\s*$'], 'once')));
assert(numel(at) == 1, 'element %s: found %d times', name, numel(at));
done = 0;
for i = at + 1:numel(rows)
    if ~isempty(regexp(rows{i}, '^\s*iElt=', 'once')), break; end
    tok = regexp(rows{i}, '^(\s*(?:VptElt|RptElt)=\s*)(\S+)\s+(\S+)\s+(\S+)\s*$', 'tokens', 'once');
    if isempty(tok), continue; end
    v = str2double(strrep(tok(2:4), 'D', 'E')) + delta;
    rows{i} = sprintf('%s%.15g  %.15g  %.15g', tok{1}, v);
    done = done + 1;
end
assert(done == 2, 'element %s: %d position lines moved, 2 expected', name, done);
txt = strjoin(rows, newline);
end

function txt = aperture_(txt, name, radius)
% the element NAME's Circular aperture set to RADIUS
rows = regexp(txt, '\n', 'split');
at = find(~cellfun(@isempty, regexp(rows, ['^\s*EltName=\s*', name, '\s*$'], 'once')));
assert(numel(at) == 1, 'element %s: found %d times', name, numel(at));
done = 0;
for i = at + 1:numel(rows)
    if ~isempty(regexp(rows{i}, '^\s*iElt=', 'once')), break; end
    tok = regexp(rows{i}, '^(\s*ApVec=\s*)\S+(.*)$', 'tokens', 'once');
    if isempty(tok), continue; end
    rows{i} = sprintf('%s%.10E%s', tok{1}, radius, tok{2});
    done = done + 1;
end
assert(done == 1, 'element %s: %d aperture lines set, 1 expected', name, done);
txt = strjoin(rows, newline);
end

function txt = plant_(txt, name, radius)
% the element NAME, which has no aperture, given a Circular one of RADIUS
rows = regexp(txt, '\n', 'split');
at = find(~cellfun(@isempty, regexp(rows, ['^\s*EltName=\s*', name, '\s*$'], 'once')));
assert(numel(at) == 1, 'element %s: found %d times', name, numel(at));
done = false;
for i = at + 1:numel(rows)
    if ~isempty(regexp(rows{i}, '^\s*iElt=', 'once')), break; end
    if ~isempty(regexp(rows{i}, '^\s*ApType=\s*None\s*$', 'once'))
        rows{i} = sprintf('ApType= Circular\nApVec= %.15g 0 0', radius);
        done = true;
        break
    end
end
assert(done, 'element %s: no "ApType= None" line', name);
txt = strjoin(rows, newline);
end

function write_(file, txt)
fid = fopen(file, 'w');
fwrite(fid, txt);
fclose(fid);
end
