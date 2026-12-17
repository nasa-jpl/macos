# view_rx_demo — the general prescription visualizer

`macos.view_rx()` draws the LOADED prescription — **any** .in file, no
design-layer structs: beam, optics, and MET paths if present (Dave
2026-07-16).  It is the modern MATLAB successor of John Lou's 2007
demo 3-D visualizer (Lou-UpdateNotes.txt, never generalized): all data
comes from the engine itself.

- **beam** — a sparse-but-FILLED ray bundle in true global 3-D: a
  rings-and-spokes pattern (chief + 3 rings × 8 spokes by default) cut
  from the engine's per-trace ray-position history (`macos.ray_hist`,
  backed by the engine `RayPosHist` capture — John Lou's Vis3D
  substrate, now API-exposed).  The full traced grid is available, so
  any pattern can be cut; `'rim'` and the legacy dual meridian
  `'fans'` remain as options.  Correct for folded / off-axis systems.
- **optics** — each optic rendered as a **solid body** with lighting:
  the true aperture boundary (Circular/Elliptical/Hexagonal `ApVec`,
  Polygonal `PolyApVtx`, `lMon` disc, or the ray-footprint hull — all
  via `macos.get_elt_info`) lifted onto the real conic sag
  (`KcElt`/`KrElt`, sign calibrated against the actual ray crossings),
  extruded to a plate of thickness aperture/12.  **Consecutive
  Refractor pairs join into one glass solid** (front + back surface +
  barrel).  Passive elements (Reference / Return / FocalPlane /
  Obscuring) draw as outline frames — they are not hardware.  Works
  for every element type the trace crosses, Segment / non-sequential
  included — which per-element `macos.trace(k)` harvesting cannot do;
- **MET** — gauge beams launcher→fiducial via `macos.met_geom`
  whenever the Rx declares `nMetPos`/`tMetElt`/`metBeamFlg`, colored
  per source element.

Layer selection: `'show'` = `'beam'` / `'beam+met'` / `'met'`; a ring
circles the beam at the source plane so a collimated source's location
is unambiguous.  `macos.view_std` wraps view_rx into the standard
beam-aligned 4-panel figure (source at LEFT, light travels right) with
per-panel `[az el]` fine-tuning.

One runner (`view_rx_demo.m`), four stock cases, PNGs beside it:

| figure | prescription |
|---|---|
| `view_rx_cass.png` | `CassWithExitPupil.in` (manual example) |
| `view_rx_coro.png` | `CoroExample.in` coronagraph train (manual example) |
| `view_rx_met.png`  | `e5mono_met.in` = e5mono + hand-added met keywords — MET paths on a plain Rx that never touched the design layer |
| `view_rx_e5hex1.png` | `e5hex1.in` segmented hex primary — `macos.view_std` standard 4-panel figure (front from behind the source / back / iso / side), exact hex Segment tiles from the engine tiling truth (`src_seg_get`), joined `lens_s1`/`lens_s2` glass solid, source-plane ring, light left→right |

## Several decks, or a closer look: `macos.view_decks`

`macos.view_rx` draws the one loaded prescription.  To judge a layout in
detail — a bench whose paths share parts, or any system at the scale of
its parts — use

```matlab
out = macos.view_decks({'bench_test.in', 'bench_ref.in'}, 'save', 'out/bench');
```

It loads and traces each deck, draws them all by `view_rx` in one figure
(one color a deck), and writes `out/bench_layout.png` (the whole layout,
parts named), `out/bench_stations_pNN.png` (a close-up at each station:
lenses in cross-section, a scale bar, a ray that an aperture stops in
red) and `out/bench_beams.txt` (the beam at each part: its diameter, the
aperture's, how far toward the edge the arriving beam reaches, its offset
from the part's centre, the rays stopped).  It re-initializes the engine
for each deck.

For segmented-primary MET systems the design layer adds annotation on
top of this scene: `macos.design.met_view` (segment tiles via
`seg_boundary`, face-on launcher panel, edge clearance, baseline
overlay) — see `templates/20_segmentation/e5_seg/`.
