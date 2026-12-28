# Known answers for step D5 (the `Telescope` class)

Slices S1 to S3 first (no engine); the exports of slices S4 to S9, which run the engine, are in their own section below.

Made on 2026-12-26 with MATLAB R2026a on Linux and the library at commit 44c35e0d, by `export_d5_emit.m`
(`export_d5_emit(OUTDIR, MMROOT, FIXTURES_JSON)`). No ray is traced and the engine is not started: `Telescope.save`
writes a deck without loading it. The Python tests will read these files and never start MATLAB.

| file | what it is |
|---|---|
| `d5_emit.mat` | one variable `REF`, 19 cases. `REF.(name)`: `txt` (the deck text), `spec` (the object's `spec` after its layout is resolved), `how` (the calls that made it, as text), `describe` (the text the `describe` method prints, taken after the spec was stored); for the two cases made through a changed spec also `spec_in` |
| `specfiles/NAME_spec.mat`, `export_d5_specfiles.m` | four spec files as MATLAB's own `Telescope.save_spec` writes them (a variable `spec`; `rx_path` removed first): `cass_hole`, `tma_fold`, `mersenne`, `tma_declare`, each the case of that name with its layout resolved. For the Python reader's test of a file MATLAB wrote |
| `fixtures/*.json` | three files copied unchanged from the public macos repository's `optical_design/fixtures/`: the two-mirror designs (`telescope_design_fixtures.json`, the source of `fx1` to `fx5`), the three-mirror one and the afocal one. Here so that the tests of these slices need no macos checkout |
| `decks/NAME.in` | the same deck texts as files |
| `export_d5_emit.m` | the function; its header and body list every case's calls |
| `d5_layout.mat`, `export_d5_layout.m` | eighteen more cases for the layout and the deck writer, in the same form (`REF.(name)`: `txt`, `spec`, `how`, `describe`), made by `export_d5_layout(OUTDIR, MMROOT)`; their decks are in `decks/` too |

`spec.rx_path` is reduced to the file's name (MATLAB stores the full path of the deck it wrote).

## The cases

- **Two-mirror families:** the five designs of the repository's `telescope_design_fixtures.json` (`fx1` to `fx5`:
  a Ritchey-Chretien, two classical Cassegrains, a Dall-Kirkham, a Gregorian), `cass`, and `cass_hole` (a central
  hole: `nObs`, `ObsType`, `ObsVec`).
- **Three mirrors:** `tma`, `tma_fp`, `tma_bias_decenter` (a field bias and a decentered aperture: `ChfRayDir`,
  `ChfRayPos`, `ApStop`, and `ApType= None` on the mirrors), `tma_fold` (a flat fold), `tma_declare`
  (`declare_apertures`), `tma_conics` (conics given, the default grid), `tma_freeform` (a Zernike surface with
  `lMon` given), `sz_tma` (tilted base spheres, a convex secondary).
- **Others:** `mersenne` (an afocal pair ending in a `Reference` element), `four_mirror`.
- **Through a changed spec** (states that only the optimizer or the aperture tools set, written into a saved spec
  and read back with `Telescope.load_spec`): `tma_asph` (an asphere of five terms, so `AsphCoef` has a second
  line; a rectangular aperture; an off-centre circular aperture) and `tma_pole` (a surface normal and a pole that
  differ from the vertex frame; a Fringe freeform of eight terms, so `ZernCoef` has a second line).

## The eighteen cases of `d5_layout.mat`

`tma_two_folds` (a second fold after the first, with its own direction and body radius), `tma_fp_apr` (a focal
plane with a name and a body radius), `tma_base_sphere`, `tma_base_sphere_conic` (base spheres with one conic
given: the given conic wins), `sz_fold` (a flat fold on the tilted train), `tma_tilted` (tilts without base
spheres, one conic given), `mersenne_dist` (an interface distance in mm that overrides the last mirror's
spacing), `afocal3_convex` (three mirrors, the third convex, ending in a `Reference`), `five_mirror` (the rule
for the surface normal of the third and later mirrors, a convex fourth), `tma_tilt_one_zero` (a tilted train with
one mirror at normal incidence: tilts -5, 0, 4 degrees).

For the deck writer: `tma_bias_only` and `tma_decenter_only` (each alone makes the mirrors write
`ApType= None`), `cass_bias` (the same on a two-mirror family), `cass_hole_zero` (a hole set back to radius 0
writes no obscuration; another mirror keeps its hole), `tma_declare_none` and `tma_declare_two`
(`declare_apertures` of no name and of two), `tma_freeform_types` (two freeforms without a normalization radius,
so the body radius is written; types BornWolf and the default), `tma_bandwidth` (the first wavelength is the
deck's).

The first ten test the layout's arithmetic and are not designs: `five_mirror` has a virtual focus (the derived last
spacing is -29.7 m, laid out without a warning) and `afocal3_convex` does not recollimate (its marginal exit
angle is 0.133).

## Slices S4 to S9: exports that run the engine

Made on 2026-12-26 with MATLAB R2026a on Linux and the same library commit. Each export builds its telescopes
with `d5_case.m` (`t = d5_case(NAME)`: one name, one telescope, for every export) and stores, after each call,
what the object holds (its spec without the temporary deck's path), the text of the deck it last wrote, and what
the engine gave. Each file's header lists every field and the order of the calls; no file holds a machine path.

| file | made by | what it holds |
|---|---|---|
| `d5_trace.mat` | `export_d5_trace.m` | twelve telescopes: `build`, `ray_bundle`, `trace_at_field`, `image_points`, `center_focal_plane` on one object each, with the rays after every call |
| `d5_pupil.mat` | `export_d5_pupil.m` | nine focal telescopes (`wavefront` and its options, the session forms, `add_pupil`) and three afocal pairs (`align_exit_reference`, `exit_pupil`), with the maps |
| `d5_optimize.mat` | `export_d5_optimize.m` | twenty calls of `optimize` (the result, the deck written for the solve, the state and wavefront after) and sixteen refused calls |
| `d5_freeform.mat` | `export_d5_freeform.m` | thirteen calls of `optimize_freeform`, five of `optimize_aspheres`, sixteen refusals; and `REF.nm`: MATLAB's `fminsearch` on five closed-form functions, fourteen searches, the best point and value after every step |
| `d5_offaxis.mat` | `export_d5_offaxis.m` | `check_clipping` on ten telescopes (with the two drawn fans it reads), `set_offaxis` thirteen ways, `align_focal_plane` fifteen ways |
| `d5_apertures.mat` | `export_d5_apertures.m` | ten telescopes through `aperture_full_field`, `apply_full_field_apertures`, `realize_apertures` (both metrics), `aperture_center`, `clear_realized_apertures`; the aperture frame for fourteen normals |

To make one again: `export_d5_NAME(OUTDIR, MMROOT)` with this folder on MATLAB's path, into a scratch folder;
compare with the stored file before replacing it.

Not known answers, though stored: `n_decks` in `d5_freeform.mat` (a count of new files in the temporary folder,
which other programs were writing to at the same time).

Measured with these files on 2026-12-26: the Python engine, loading MATLAB's own decks of `d5_trace.mat`, gives
rays equal to MATLAB's to the last bit on this Linux machine, and within 2.3e-13 m on an Apple-silicon Mac.

## Slice S10: what the figure methods draw

`d5_figures.mat` (made by `export_d5_figures.m`, 2026-12-26; it runs the engine, about 16 minutes): for ten
telescopes, 22 figure calls in order on one object (`diagram`, `view_layout`, `view_orthoviews`,
`view_field_map` with their options), each read back from MATLAB's figure: every axes with its title and labels,
and every line, text, patch, contour, surface and scatter with its data and style. Three calls are refused and
recorded by identifier. `figures_png/` holds MATLAB's pictures of two of the telescopes (`g01_tma`, `g06_fold`),
for the eye.

## The templates, run whole

`templates/SCRIPT/` holds MATLAB's record of each telescope template script
(`app/mmacos/templates/10_telescopes/NAME/SCRIPT.m`), run as a user runs it, one MATLAB session a script:
`SCRIPT.txt` (what it printed), `SCRIPT_ws.mat` (the variables it left), and the decks, specs and pictures it
saved. `export_d5_template.m` records one script; `run_d5_templates.sh` runs them all in a scratch copy of the
library's layout; `pack_d5_templates.py` copies the records here (it takes out the links of warning stacks and
temporary file names, and refuses a record with a machine path). Three scripts read a geometry file that a
search script wrote beside itself: the loop copies it in from the search's record.

## What these do not reach (later slices bring their own exports)

The optimizer's block of the header (`OptTarget` to `OptFOVWt`) and its element lines (`VarElt`, `OptAsph`,
`OptZern`), which exist only after `optimize`; `PropType= FarField`, which needs `add_pupil`; an element of kind
`Return`; a deck written for one field point (`trace_field`).

## Seen while making them (not acted on)

`Telescope.load_spec` does not restore `declare_apertures`, the optimizer's state or the pupil from a saved spec
(read in its `from_spec_`; not run): a spec saved after `optimize` and read back would write a deck without the
optimizer's block.
