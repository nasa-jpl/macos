    >> n = macos.num_elt();
    >> macos.modify();  macos.trace(n);  macos.fex();       % the exit pupil, sphere on the chief ray
    >> macos.modify();  macos.trace(n - 1);                 % to the exit pupil's element
    >> W = macos.opd();  M = macos.opd_mask();
    >> w = W(M) * 1e+09;                                   % BaseUnits to nm
    >> fprintf('%d rays: rms %.3f nm, peak to valley %.3f nm\n', nnz(M), std(w), max(w) - min(w))
       9698 rays: rms 17.123 nm, peak to valley 77.924 nm
