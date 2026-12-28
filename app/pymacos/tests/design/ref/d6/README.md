# ref/d6: known answers for the design-library functions the telescope templates call

`d6_helpers.mat` was written by `export_d6_helpers.m` (MATLAB R2026a, the Linux machine, 2026-12-26; it runs the
engine). The header of that file lists every recorded call, in order, on which telescope; the telescopes are those
of `../d5/d5_case.m`.

- Run again: in MATLAB, with `../d5` and this folder on the path, `export_d6_helpers(OUTDIR, MMROOT)`, `MMROOT`
  the library's folder (`app/mmacos` of a macos checkout). About two and a half minutes.
- Repeatability: two runs in two MATLAB sessions gave 9,704 values (numbers, arrays and texts); 9,703 are the
  same to the last bit, and the one other is the text of a warning (its stack).
- A warning's text is kept without the links MATLAB prints in its stack (they hold file paths).

`d6_helpers2.mat` is part 2 of the same export (`export_d6_helpers(OUTDIR, MMROOT, {}, 2)`, about four minutes):
eleven calls that reach branches part 1 does not, found by the reviews of the ports: a fold search that takes its
secant steps, one that stops at its cap, a report on a design with no focal plane, lost fields, rows over a limit.
