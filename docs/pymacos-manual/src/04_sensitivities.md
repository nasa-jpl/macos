## SECTION 4: Sensitivities

Sections 5 and 6 (and Section 7 of the MATLAB manual) sense the segmented telescope, estimate its state and control it,
and none of them traces a ray to do so. They work on a linear model of the telescope, harvested once in this section: how the wavefront over the science
field moves for a unit motion of every body, a unit of every figure mode of every segment, and a unit of every grid
influence function. Each channel is a matrix in one stacked form, `w = J·x + w0`: a column per degree of freedom, a row
per ray per field point. The wavefront here is the optical path difference (OPD) on the exit pupil's reference sphere,
found once for each field point, centered on that field's chief ray, and held there while the optics are poked.

The telescope and the method are those of the MATLAB manual's Section 4: the end-to-end example's seven-segment
telescope. The sampling is smaller, so that the section regenerates in about a minute. The MATLAB manual runs the
engine at model size 512 on a 128-point ray grid; this section runs the deck the repository keeps for the runners'
tests, `e2e_pie.in` with its frames file `e2e_pieHx.m` (the same seven-segment deck with a 32-point ray grid), at model
size 128, with a 64-point grid-influence basis in step with it. Every number on this page belongs to that sampling.

### You ask

> Harvest the linear model of the segmented telescope over the ±2′ science field: rigid-body sensitivities for every
> optic, segment figure in low-order Zernike modes, and per-segment grid influence functions. Tell me how well
> conditioned each one is.

### The assistant reads

- `app/pymacos/src/pymacos/design/runners/README.md` -- what `run_sensitivities` harvests, returns and writes, and what
  it does not do.
- `app/pymacos/src/pymacos/design/runners/sensitivities.py` -- the runner and its table of defaults, each with the
  MATLAB line it comes from.
- `app/pymacos/tests/design/ref/chain/README.md` -- the deck, its frames file, and MATLAB's record of the same stage at
  the same size (`s4_ref.mat`, `s4_report.txt`), which "Checking the assistant's work" compares with.
- `app/mmacos/templates/80_end_to_end/e2e/README.md`, the `s4_jacobians.m` row -- the three channels, the field set (the
  center and the four corners of the ±2′ field), and why the figure channel uses each segment's own Zernike basis.
- `app/pymacos/tests/design/test_runners_sensitivities.py` -- working calls, and the bounds the package holds the harvest to.

### It runs

The call, on copies of the deck and its frames file in the working folder:

<!-- transcript: ch04_call -->

The half-field is ±%pin:ch04_fov_arcmin% arcminutes, %pin:ch04_fov_rad% radians, at the center field point and four
corners (`C`, `UL`, `UR`, `LL`, `LR`). Each channel has %pin:ch04_rows% rows: the rays that pass, %pin:ch04_rays_center%
at the center and %pin:ch04_rays_corner% at each of the four corners. The rigid-body channel `dwdx` has
%pin:ch04_dwdx_cols% columns, six for each of the %pin:ch04_nbodies% bodies that move: the seven segments, the optics
behind them, and the focal plane (element %pin:ch04_last_body%). The figure channel `dwdz` has %pin:ch04_dwdz_cols%,
segment-local Zernike modes 4 to 11 on each segment, and the grid channel `dwdgrid` has %pin:ch04_dwdgrid_cols%, six
influence functions on each segment. The runner writes the arrays as `s4_sens.npz` and `s4_sens.mat`, with the grid
deck it made for the third channel.

The runner writes no report, so the conditioning table below is made here from the returned arrays with
`numpy.linalg.svd`, as the MATLAB report's is: finite rows only, the piston of each field removed from its rows (a
corrector cannot see piston), the rank counted above a tolerance of the largest dimension times machine epsilon times the largest singular value, `cond+` the largest singular value over the
smallest one above it. Numbers set by the noise of a finite difference are printed as the bound they are known to sit
under or over (`<`, `>`):

<!-- transcript: ch04_cond -->

The `dwdz` and `dwdgrid` channels are full rank (%pin:ch04_dwdz_rank% and %pin:ch04_dwdgrid_rank%), with condition
numbers %pin:ch04_dwdz_cond% and %pin:ch04_dwdgrid_cond%: every mode is seen, and seen about equally. `dwdx` is not
like that. Its rank is %pin:ch04_dwdx_rank% of %pin:ch04_dwdx_cols%.

![](media/ch04_svspec.png)

**FIGURE 14** The singular values of the three channels (piston removed from each field), each divided by its largest,
against their order, on a logarithmic scale. The rigid-body channel has %pin:ch04_n_strong% values above a tenth of its
largest, then falls by a factor of %pin:ch04_cliff% (from %pin:ch04_strong_last% to %pin:ch04_weak_first%), nearly two
decades, and then decreases slowly over the remaining values. The figure and grid channels stay within one decade. The
two numerical zeros of the rigid-body channel are not drawn.

The spectrum says what the table says, and more: the cliff after the %pin:ch04_n_strong% strong values separates the
motions the wavefront sees from the ones it hardly sees. The column norms show which are which:

![](media/ch04_dwdx_norms.png)

**FIGURE 15** The rigid-body channel's column norms: one row per element, one column per degree of freedom (R is a
rotation, in meters of wavefront per radian; T a translation, in meters of wavefront per meter), the color the base-10
logarithm of the rms of the column over the rows of all five fields with each field's mean removed. The segments' Rx, Ry
and Tz are the brightest cells; the segments' Rz is dark; two cells of the fold mirror (element 9, `FM`) are white
because those columns are exactly zero.

The two exact zeros are the fold mirror's Rx and Ty (the table prints them as `< 1e-12`; the rank
%pin:ch04_dwdx_rank% is %pin:ch04_dwdx_cols% less %pin:ch04_zero_cols%). The segments' clocking, Rz, is near the floor
too: rotating a segment about its own axis on a nearly flat parent moves almost nothing, the center segment least of all
(%pin:ch04_seg1_rz% for segment 1, the center one, against %pin:ch04_seg2_rz% for segment 2, in meters of wavefront per radian).

The Python runner does not make the MATLAB runner's per-element pages (one page of maps for each element and degree of
freedom), its figures, the surface channel, the element groups or the configuration axis; the MATLAB manual's Section 4
is the reference for those.

### Checking the assistant's work

Two checks.

The first is units. The column norms are in the deck's native units per unit motion: meters of OPD per radian or per
meter (the deck's base unit is the meter). A segment's piston, Tz, reads %pin:ch04_seg2_tz% for segment 2 in the table
above, and that can be checked by hand: a mirror moved along its normal changes the reflected path by twice the motion,
on about a seventh of the rays, so about the mean the rms is 2·√(1/7 · 6/7) = %pin:ch04_hand_tz%. The center segment
reads less, %pin:ch04_seg1_tz%, as in the MATLAB report. A units slip would show as a factor of a
thousand.

The second compares the harvest with MATLAB's record of the same stage at the same size, `s4_ref.mat` in
`app/pymacos/tests/design/ref/chain/`: the same deck, the same 64-point basis, %pin:ch04_rows% rows by the same
columns. The row index (the pixel of every row), the column names, and the field table are identical. The values
agree as the next listing shows, each as the largest difference over the largest element of MATLAB's matrix, held to a
bound the package's tests use on any machine:

<!-- transcript: ch04_cmp -->

The largest elements are %pin:ch04_cmp_dwdx_max% for `dwdx`, %pin:ch04_cmp_dwdz_max% for `dwdz` and
%pin:ch04_cmp_dwdgrid_max% for `dwdgrid`. The bounds are %pin:ch04_cmp_dwdx_bound%, %pin:ch04_cmp_dwdz_bound% and
%pin:ch04_cmp_dwdgrid_bound%. On the Linux machine that made the record the rigid-body and figure Jacobians are equal
to the last bit (the runners' README says so), and the bounds are the ones measured on another machine, ten times its
worst difference. The grid Jacobian is not equal to MATLAB's even there: Python builds its own influence basis, which
differs from MATLAB's in the last bits, and the finite difference divides that difference by its step. The runners'
README gives its difference as about 1e-9 of the largest element.

A finite-difference sensitivity cannot resolve a column smaller than its own noise, and that noise differs between
machines in the last digits. A condition number divided by a singular value at the floor is not a property of the
telescope, which is why the table prints the `dwdx` condition numbers as bounds, and why the segment-only figure beneath
it is no better: segment clocking is in it. Section 5 does not invert `dwdx` raw; it regularizes it with a prior.

### What to ask next

- *"Leave out the degrees of freedom the telescope cannot see."* -- `run_sensitivities(..., dofs=("Rx", "Ry", "Tx", "Ty"))`
  and `elts=[1, 2, ...]` take the degree-of-freedom and element lists; the fold's zero columns and the segments' clocking
  are what this would drop. Not run here.
- *"Harvest only the figure modes, over another range of modes."* -- `channels=("dwdz",)` with another range, `zmodes=(first, last)`. A harvest of a subset
  differs from the same columns of a whole harvest by about 1e-6 of its largest element (the runners' README says why).
  Not run here.
- *"Harvest with the pupil frozen, to see what the per-field pupil costs."* -- `reset_xp="none"` leaves the exit pupil where the
  deck has it instead of finding it again for each field. Not run here.
- *"Add laser metrology."* -- Section 5.
