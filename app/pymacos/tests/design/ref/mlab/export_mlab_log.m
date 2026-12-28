function export_mlab_log(outdir)
%EXPORT_MLAB_LOG  MATLAB's log, log2 and log10 where the first records did not decide.
%
%   export_mlab_log(OUTDIR) writes OUTDIR/mlab_log.mat (v7), rng(97531).  The published routine that MATLAB's
%   `log` agrees with has two variants of its argument reduction (with and without a fused multiply-add) which
%   differ in about one argument of 13,000, and a separate polynomial for arguments near 1; the 12,628 `log`
%   cases of mlab_trig.mat and mlab_edge.mat chose neither variant and did not pin the polynomial.
%     x      a column: 50,000 arguments 10^u, u uniform in [-300, 300]; 50,000 uniform in [0.5, 2];
%            40,000 uniform in [1 - 2^-4, 1 + 2^-4] (the routine's own polynomial near 1); 1 +- 2^-k and
%            their neighbours, k = 1 ... 52; the powers of two 2^-1074 ... 2^1023
%     log, log2, log10   of x
%     info   .version
%   No engine.
    rng(97531);
    x1 = 10.^(600*rand(50000, 1) - 300);
    x2 = 0.5 + 1.5*rand(50000, 1);
    x3 = 1 + (2*rand(40000, 1) - 1) * 2^-4;
    k = (1:52).';
    x4 = [1 + 2.^-k; 1 - 2.^-k; (1 + 2.^-k) + eps(1 + 2.^-k); (1 - 2.^-k) - eps(1 - 2.^-k); ...
          1 + eps; 1 - eps/2; 1];
    x5 = 2.^((-1074:1023).');
    x = [x1; x2; x3; x4; x5];
    L = log(x);  L2 = log2(x);  L10 = log10(x); %#ok<NASGU>
    info = struct('version', version); %#ok<NASGU>
    S = struct('x', x, 'log', L, 'log2', L2, 'log10', L10); %#ok<NASGU>
    save(fullfile(outdir, 'mlab_log.mat'), 'S', 'info', '-v7');
    fprintf('export_mlab_log: %d arguments\n', numel(x));
end
