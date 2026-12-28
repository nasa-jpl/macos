function export_mlab_text(outdir)
%EXPORT_MLAB_TEXT  Known answers for pymacos/design/mlab.py's colon, sprintf, mat2str and NaN-skipping max and min.
%
%   export_mlab_text(OUTDIR) writes OUTDIR/mlab_text.mat (v7):
%     colon   a cell of structs .a .d .b .v (v = a:d:b; a 1 x 0 result is stored as []), 600 ranges, rng(8642):
%             steps of both signs, ends on and off the grid, ranges that are empty, and the ones the templates use
%     colon1  the same with the step left out (a:b): .a .b .v, 100 ranges
%     sp      a cell of structs .fmt .args (a cell) .out = sprintf(fmt, args{:}): every format of the list below
%             with every value of the list below, then the cases with several arguments, arrays and empties
%     m2s     a cell of structs .x .out = mat2str(x), and .p .outp = mat2str(x, p) where .p is not empty
%     mm      a cell of structs .x .max .min .imax .imin ([m, i] = max(x) and min(x); NaN skipped by MATLAB),
%             .maxc = max([0, x]) 
%   No engine.
    rng(8642);
    C = {};
    add = @(a, d, b) struct('a', a, 'd', d, 'b', b, 'v', a:d:b);
    fixed = [1.2 0.2 3.2; 0 0.1 0.6; 0 0.1 1; 0.05 0.1 0.75; 1 1 10; 10 -1 1; 3.2 0.2 1.2; 0 0.3 1; 1 0.1 2; -1 0.25 1; ...
             0 1/3 2; 0.1 0.1 0.3; 0 0.7 2.1; 5 -0.5 2; 2 0.2 3; 1.4 0.2 2.8; 0 0.05 0.5; 0.5 0.5 0.5; 1 2 0; 0 pi 10];
    for i = 1:size(fixed, 1), C{end+1} = add(fixed(i,1), fixed(i,2), fixed(i,3)); end %#ok<AGROW>
    while numel(C) < 600
        a = round((rand - 0.5) * 20, randi([0 3]));
        d = round((rand) * 2, randi([1 3]));  if d == 0, d = 0.1; end
        if rand < 0.25, d = -d; end
        n = randi([0 40]);
        b = a + n*d;
        if rand < 0.3, b = b + (rand - 0.5) * abs(d); end
        if rand < 0.3, b = round(b, 3); end
        C{end+1} = add(a, d, b); %#ok<AGROW>
    end
    C1 = cell(1, 100);
    for i = 1:100
        a = round((rand - 0.5) * 20, randi([0 2]));  b = a + round(rand * 12, randi([0 2])) - 1;
        C1{i} = struct('a', a, 'b', b, 'v', a:b);
    end
    fmts = {'%d', '%i', '%5d', '%-5d|', '%05d', '%+d', '%u', '%g', '%10.4g', '%12.5g', '%.3g', '%.10g', '%e', '%.3e', '%12.4e', ...
            '%f', '%.4f', '%5.1f', '%+7.1f', '%8.3f', '%.0f', '%5.3f', '%s', '%10s', '%-10s|', '%c', '%x', '% .6f', '%+.4e', '%G', '%E'};
    vals = {0, -0, 1, -1, 3, 3.5, -2.5, 0.1, 0.5, 1.5, 2.5, 1e10, 1e-10, 123456789, 1e100, 2^53, 0.045, 12345.6789, ...
            NaN, Inf, -Inf, true, false, 'a', 'abc', '', [], 65, 1e5, 1e-5, 100000.5, 0.0001, 99999.5};
    SP = {};
    for i = 1:numel(fmts)
        for j = 1:numel(vals)
            SP{end+1} = sp_(fmts{i}, vals(j)); %#ok<AGROW>
        end
    end
    multi = {
        {'%d %s\n', 3, 'abc'}
        {' %5.1f', [1 2 3]}
        {'%g,', [1 2 3; 4 5 6]}
        {'%d:%d ', [1 2; 3 4]}
        {'x%gy', []}
        {'(0 - %g arcmin)', []}
        {'%s=%g; ', 'a', 1, 'bc', 2.5}
        {'[%s]', [72 105]}
        {'%d %d\n', 1, 2, 3}
        {'%5.3f %5.3f', NaN, 1}
        {'a\tb\\n%%', }
        {'%s', 'it''s'}
        {'%d items', 3.5}
        {'%.4f waves (%d elts)', 0.00012345, 5}
        {'[%.2f  %.4f  %.2f] deg', [-7.2 7.06 -4]}
        {'%g %g', 1, []}
        {'%s %s', 'ab', []}
        {'%6.2f|%-8s|%3d', 3.14159, 'xy', 7}
        {'%d', [1 2 3]}
        {'%d, ', []}
        {'%3$s %1$s %2$s', 'a', 'b', 'c'}
        {'%*d', 5, 42}
        {'%.*f', 2, pi}
        {'%c%c%c', 72, 105, 33}
        {'%5s|', 'abcdefgh'}
        {'%.2s|', 'abcdefgh'}
        {'%g', single(0.1)}
        {'%d', int8(-5)}
        {'%d', uint8(200)}
        {'%f', int32(7)}
        {'%s', "str"}
        {'%d %s', 1, "two"}
        {'%g', true}
        {'%8.3g|%-8.3g|', 1234.5678, 0.000012345}
        {'%+7.1f', -0.04}
        {'%+7.1f', 0.04}
        {'%.0f %.0f %.0f %.0f', 0.5, 1.5, 2.5, 3.5}
        {'%.1f %.1f %.1f', 0.05, 0.15, 0.25}
        {'%.2f %.2f', 1.005, 2.675}
        };
    for i = 1:numel(multi)
        c = multi{i};
        SP{end+1} = sp_(c{1}, c(2:end)); %#ok<AGROW>
    end
    xs = {1, -2.5, [1 2 3], [1; 2; 3], [1 2; 3 4], [], zeros(1,0), zeros(0,3), true, [true false], pi, [pi exp(1)], 1e10, 1e-5, ...
          [1.5 NaN Inf -Inf], 0.1+0.2, [5 6 11], [3 4 5 9 10 11 12 13 19 20 21 22 23 24 25], 1/3, [0.1 0.22 0.333], 'abc', -0, 123456789012, [2 3], 2};
    M2 = cell(1, numel(xs));
    for i = 1:numel(xs)
        M2{i} = struct('x', xs{i}, 'out', mat2str(xs{i}), 'p', [], 'outp', '');
        if isnumeric(xs{i}), M2{i}.p = 4;  M2{i}.outp = mat2str(xs{i}, 4); end
    end
    ys = {[1 2 3], [NaN 2 3], [3 NaN 1], [NaN NaN], NaN, [], [2 2 1 1], [1 Inf NaN], [-Inf NaN], [NaN 5], [0.3 0.1 NaN 0.1], 7, [1;NaN;3]};
    MM = cell(1, numel(ys));
    for i = 1:numel(ys)
        x = ys{i};
        [mx, ix] = max(x);  [mn, in] = min(x);
        MM{i} = struct('x', x, 'max', mx, 'min', mn, 'imax', ix, 'imin', in, 'maxc', max([0, x(:).']));
    end
    colon = C;  colon1 = C1;  sp = SP;  m2s = M2;  mm = MM; %#ok<NASGU>
    save(fullfile(outdir, 'mlab_text.mat'), 'colon', 'colon1', 'sp', 'm2s', 'mm', '-v7');
    fprintf('export_mlab_text: %d ranges, %d sprintf cases, %d mat2str, %d max/min\n', numel(C) + numel(C1), numel(SP), numel(M2), numel(MM));
end

function s = sp_(fmt, args)
    s = struct('fmt', fmt, 'args', {args}, 'out', '', 'err', '');
    try
        s.out = sprintf(fmt, args{:});
    catch ME
        s.err = ME.identifier;
    end
end
