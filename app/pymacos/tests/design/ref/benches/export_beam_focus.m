function export_beam_focus(outfile, mmroot)
%EXPORT_BEAM_FOCUS  Known answers for the Python port of macos.beam_focus: what MATLAB's function returns at
%   every element of the four stored decks of the bench-layout example
%   (templates/40_benches/bench_layout/bench_layout_{seed,stageA,stageB,opt}.in), and with each option on the
%   last of them.
%
%   export_beam_focus(OUTFILE, MMROOT): MMROOT is the library's folder (app/mmacos of a macos checkout).
%   Writes OUTFILE with one variable REF (format v7, no machine path):
%     REF.lam, REF.model                    the wavelength given (the decks' BaseUnits, mm) and the model size
%     REF.deck(k).name                      the deck's file name
%     REF.deck(k).elt(e).m                  the struct macos.beam_focus(e, lam) returned, or []
%     REF.deck(k).elt(e).err                '' or the identifier of the error it raised
%     REF.opt(j).name, .elt, .args, .m, .err   calls with options on the 'opt' deck: .args is the option list
%                                           as a cell {name, value, ...}
%   Run once; the Python tests read the file and never start MATLAB.
    run(fullfile(mmroot, 'mmacos_setup.m'));
    D = fullfile(mmroot, 'templates', '40_benches', 'bench_layout');
    names = {'bench_layout_seed.in', 'bench_layout_stageA.in', 'bench_layout_stageB.in', 'bench_layout_opt.in'};
    REF = struct();
    REF.lam = 6.328e-4;
    REF.model = 256;
    macos.init(REF.model);
    for k = 1:numel(names)
        macos.load_rx(fullfile(D, names{k}));
        REF.deck(k).name = names{k};
        n = macos.num_elt();
        for e = 1:n
            [REF.deck(k).elt(e).m, REF.deck(k).elt(e).err] = call_(e, REF.lam, {});
        end
    end
    % the options, on the last deck: at every element that gave a result above
    j = 0;
    last = REF.deck(end);
    for e = 1:numel(last.elt)
        if isempty(last.elt(e).m), continue; end
        rad = last.elt(e).m.radius;
        sets = {{'allowed', 0.01}, {'allowed', 100}, {'index', 1}, {'index', 1.5}, ...
                {'within', 0.5 * rad}, {'within', 0.7 * rad}, {'within', 2 * rad}, ...
                {'min_radius', 0.5 * rad}, {'min_radius', 2 * rad}, {'within', 0.05 * rad}};
        for s = 1:numel(sets)
            j = j + 1;
            REF.opt(j).name = last.name;
            REF.opt(j).elt = e;
            REF.opt(j).args = sets{s};
            [REF.opt(j).m, REF.opt(j).err] = call_(e, REF.lam, sets{s});
        end
    end
    save(outfile, 'REF', '-v7');
    fprintf('export_beam_focus: %d decks, %d option calls, saved\n', numel(REF.deck), j);
end

function [m, err] = call_(e, lam, args)
    m = [];  err = '';
    try
        m = macos.beam_focus(e, lam, args{:});
    catch ME
        err = ME.identifier;
    end
end
