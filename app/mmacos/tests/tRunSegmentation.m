classdef tRunSegmentation < matlab.unittest.TestCase
    % Segmentation stage runner (design/runners/run_segmentation) on
    % the e5 monolithic parent: bare-splice parity, engine-truth
    % footprints, physical apertures, artifact reload verification.

    methods (TestClassSetup)
        function paths(tc) %#ok<MANU>
            here = fileparts(mfilename('fullpath'));
            res_root = repo_root_();   % the repository root
            addpath(fullfile(res_root, 'app', 'mmacos', 'design', 'runners'));
        end
    end

    methods (Test)
        function test_pie_end_to_end(tc)
            here = fileparts(mfilename('fullpath'));
            res_root = repo_root_();   % the repository root
            bin = segmirmaker_bin();      % any built tree, not ifx only
            tc.assumeTrue(isfile(bin), 'SegMirMaker not built');
            wd = tempname; mkdir(wd);
            cwd = onCleanup(@() rmdir(wd, 's'));
            art = tc.verifyWarning(@() run_segmentation( ...
                fullfile(res_root, 'tools', 'segmirmaker', 'test_in', 'e5mono.in'), ...
                'rings', 1, 'grid', 'Pie', 'gap', 50, ...
                'out_dir', wd, 'name', 'pie', 'views', false, ...
                'verbose', false), 'run_segmentation:noExitPupil');
            % artifacts on disk
            tc.verifyTrue(isfile(art.in));
            tc.verifyTrue(isfile(art.hx));
            tc.verifyTrue(isfile(art.report));
            tc.verifyTrue(isfile(art.footprints_png));
            % standalone reload verification is the runner's own gate
            tc.verifyTrue(art.verified);
            % pie tiling: 7 segments, footprint labels cover all 7
            tc.verifyEqual(art.seg.nseg, 7);
            tc.verifyEqual(numel(unique(art.labels(art.labels > 0))), 7);
            % apertures clip SOME gap rays but keep the vast majority
            tc.verifyGreaterThan(art.pass_ap, 0.9*art.pass_bare);
            tc.verifyLessThanOrEqual(art.pass_ap, art.pass_bare);
            % parity: segmented rms within a few percent of the parent
            tc.verifyLessThan(abs(art.rms_ap - art.rms_parent) ...
                / art.rms_parent, 0.10);
            % this deck sets no aperture stop, so FEX cannot place an exit pupil on it: the runner
            % warned (verifyWarning above), read at the last element, and says that this is not
            % the wavefront, in its result and in its report
            tc.verifySubstring(art.wavefront_at, 'NOT the wavefront');
            % what the fallback reads: the map of a trace to the last element of the artifact
            macos.init(512);  n = macos.load_rx(char(art.in));  macos.trace(n);
            Wl = macos.opd();  wl = Wl(logical(macos.opd_mask()));
            tc.verifyEqual(art.rms_ap, std(wl), 'RelTol', 1e-9);
            tc.verifyEqual(art.pv_ap, max(wl) - min(wl), 'RelTol', 1e-9);
            txt = fileread(char(art.report));
            tc.verifySubstring(txt, 'NOT the wavefront');
            tc.verifyTrue(~contains(txt, 'WaveUnits'));
            tc.verifyGreaterThan(art.pv_ap, art.rms_ap);
        end
        function test_the_wavefront_is_read_at_the_exit_pupil(tc)
            % With a stop in the deck (the header line the segmented sister deck Rx_e5hex1.in
            % carries, at the primary's vertex) FEX runs, and the runner's wavefront numbers are
            % the ones a direct read of its artifact gives on the exit pupil's sphere: rms and
            % peak to valley over the same rays.  They are not the last element's.
            res_root = repo_root_();
            bin = segmirmaker_bin();
            tc.assumeTrue(isfile(bin), 'SegMirMaker not built');
            wd = tempname; mkdir(wd);
            cwd = onCleanup(@() rmdir(wd, 's'));
            tin = fullfile(res_root, 'tools', 'segmirmaker', 'test_in');
            src = fileread(fullfile(tin, 'e5mono.in'));
            gf = regexp(src, 'GridFile\s*=\s*(\S+)', 'tokens');   % the grid files it names go with it
            for k = 1:numel(gf)
                if ~strcmpi(gf{k}{1}, 'none') && ~isfile(fullfile(wd, gf{k}{1}))
                    copyfile(fullfile(tin, gf{k}{1}), wd);
                end
            end
            tc.assertEmpty(regexp(src, 'ApStop=', 'once'), 'the fixture deck is the one with no stop');
            [tok, at] = regexp(src, '(\n\s*Obscratn=[^\n]*\n)', 'tokens', 'end', 'once');
            tc.assertNotEmpty(tok, 'the header line the stop is added after');
            parent = fullfile(wd, 'e5mono_stop.in');
            fid = fopen(parent, 'w');
            fwrite(fid, [src(1:at) sprintf('           ApStop=  0.0E+00  0.0E+00  0.0E+00\n') src(at+1:end)]);
            fclose(fid);
            art = tc.verifyWarningFree(@() run_segmentation(parent, ...
                'rings', 1, 'grid', 'Pie', 'gap', 50, ...
                'out_dir', wd, 'name', 'pie', 'views', false, 'verbose', false), ...
                'with a stop in the deck the runner has nothing to warn about');
            tc.verifyTrue(art.verified);
            tc.verifyEqual(art.wavefront_at, 'the exit pupil');
            macos.init(512);  n = macos.load_rx(char(art.in));
            last = macos.trace(n);
            macos.modify();  macos.trace(n);  macos.fex();  macos.modify();  macos.trace(n - 1);
            W = macos.opd();  M = logical(macos.opd_mask());  w = W(M);
            tc.verifyEqual(art.rms_ap, std(w), 'RelTol', 1e-9);
            tc.verifyEqual(art.pv_ap, max(w) - min(w), 'RelTol', 1e-9);
            tc.assertGreaterThan(abs(last.rmsWFE - std(w)) / std(w), 0.05, ...
                'the fixture must tell the focal plane from the exit pupil');
            tc.verifyLessThan(abs(art.rms_ap - art.rms_parent) / art.rms_parent, 0.10);
            % the parent's and the bare segmented deck's numbers, read the same way
            decks = {parent, char(art.seg.in)};  got = [art.rms_parent art.pv_parent; art.rms_bare art.pv_bare];
            for k = 1:2
                macos.init(512);  n = macos.load_rx(decks{k});
                macos.modify();  macos.trace(n);  macos.fex();  macos.modify();  macos.trace(n - 1);
                W = macos.opd();  w = W(logical(macos.opd_mask()));
                tc.verifyEqual(got(k, :), [std(w), max(w) - min(w)], 'RelTol', 1e-9, decks{k});
            end
            txt = fileread(char(art.report));
            tc.verifySubstring(txt, 'parent wavefront at the exit pupil: rms');
            tc.verifySubstring(txt, 'bare wavefront at the exit pupil: rms');
            tc.verifySubstring(txt, 'apertured wavefront at the exit pupil: rms');
            tc.verifySubstring(txt, 'vs parent');
            tc.verifyTrue(~contains(txt, 'NOT the wavefront') && ~contains(txt, 'WaveUnits'));
        end
    end
end
