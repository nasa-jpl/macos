### `bench_ifo`: Twyman-Green interferometer on a bench, with phase-shifting (de Groot) data processing

A generic Twyman-Green IFO built with the macos.design.Bench add-optic utilities, then RUN as an instrument: simulate 7 phase-shifted interferograms and recover the test-optic surface with windowed phase-shifting-interferometry (PSI) processing -- the full simulate -> detect -> process -> compare-to-truth loop.

**Run it.**

```matlab
cd('<path-to>/macos/app/mmacos/templates/40_benches/bench_ifo');
run(fullfile(pwd,'example_bench_ifo.m'));
```

**What it prints:**

<!-- transcript: p2_bench_ifo_run -->

![](media/p2_bench_ifo_fig.png)

**FIGURE 55** The surface the interferometer recovers (`ifo_surface_recovery.png`). Left: the fitted truth model (tilt plus sphere) in nm; right: the residual after that fit in nm. Both are maps over the engine's grid, the axes being grid pixel indices, not millimeters; white holds no ray, and each panel has its own color bar.

**The number it reproduces.** The test optic carries a weak sphere (the script's `P.R_FIG`, about 13 nm of sag at the edge of the beam) and no tilt. The phase-shifted interferometer recovers it to a post-fit residual of %pin:p2_bench_ifo_resid% nm rms surface, at a median fringe visibility of %pin:p2_bench_ifo_vis%; the two phase-recovery algorithms (de Groot 7-frame and Hariharan 5-frame) agree to %pin:p2_bench_ifo_agree% rad rms, a number that is zero but for rounding, printed as a bound.

**Adapt it.** *"Using templates/40_benches/bench_ifo, make the injected sphere twice as weak (P.R_FIG = -4e7) and rerun, and tell me the recovered radius, its error and the post-fit residual. Then tell me what the example would need before it could measure a 5 m sphere with 20 urad of tilt."*

