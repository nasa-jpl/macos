    ==== run_met: <work>/e2e_pie.in ====
    [0] e2e_pie: 7 segments (Pie tiling), 17 elements

    [1] as-built truss: 48 beams (6 launchers/segment + aft ring on elt 9), 6 fiducials at r=0.207 on elt 8
        aft-beam hole clearance (effective hole r=0.232 (design override)):
          crossing radii [0.1803 0.2263 0.1808 0.1822 0.2263 0.1766] -> min margin 0.005712 (CLEAR)

    [2] dedx 72x54 (SI);  dldx 48x54 engine-FD vs analytic: 1.11e-07 max rel  PASS

    [3] dwdx: 54 columns for bodies [1 2 3 4 5 6 7 8 9] from the sensitivities file
        OPD reference chief (the harvest's), piston removed
        tilt split: projection (automatic: counts agree or are unknown (Python harvest))
        post-control wavefront residual (fraction of prior; nm at the
        configured scenario: prior 1e-10 rad / 1e-10 m, noise 1e-11 / 1e-12 m):
          prior (no sensing)       1.0000   (0.2162 nm)
          edge sensors only        0.4363   (0.09435 nm)
          MET only                 0.1355   (0.02931 nm)
          edge + MET               0.0945   (0.02044 nm)
        as-built WEM (per unit gauge noise, suite ratios held;
        prior split: 0.1075 nm tilt / 0.1876 nm non-tilt):
          config        WEM_full  WEM_tilt WEM_ntilt  floor_ntilt
          MET only        15.296     7.688    13.223       0.0732
          edge+MET         3.876     3.207     2.175       0.0001
        observability: H 120x54, sv(H*sqrt(X)) 7.185e-10 .. < 1e-15 (cond 3.24e+06)
        products: dxde 54x72, dxdl 54x48, dwde 3326x72, dwdl 3326x48

    [4] met_layout_opt (one pattern per shape class; MET-only, NON-TILT merit):
        class 1 (1 members, cluster): angs [170 190 50 70 -70 -50] deg
        class 2 (6 members, cluster): angs [175 185 55 65 -65 -55] deg
        engine-FD validation (non-tilt merit): 0.003258 nm (analytic 0.003258, 0.00% off)

    [4b] configuration comparison (WEM per unit gauge noise):
          config         | MET_full MET_tilt   MET_nt | e+M_full e+M_tilt   e+M_nt |    flr_nt  min_sep
          as-built       |   15.296    7.688   13.223 |    3.876    3.207    2.175 |    0.0001 
          optimized      |    3.694    1.741    3.257 |    1.739    1.171    1.286 |    0.0000 
          corner_pairs   |    3.913    1.730    3.510 |    1.758    1.195    1.290 |    0.0000  0.01502

    [5] Monte-Carlo (200 draws): 0.022 nm rms  (analytic 0.020) [8.4%]
    metric chart (w_post / w_prior):
        prior         1
        edge only     0.4363
        MET only      0.1355
        edge+MET      0.09454
        edge+MET opt  0.09278
    preset saved: <work>/s5/e2e_pie_met_preset.mat (reusable as-built for future Pie builds)

    artifacts: e2e_pie_met.in, e2e_pie_met.mat, e2e_pie_met.npz, this report
