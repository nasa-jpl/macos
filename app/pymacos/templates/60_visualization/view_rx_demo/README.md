# view_rx_demo -- the general prescription visualizer

`pymacos.view.view_rx()` draws the LOADED prescription -- any .in file, no design-layer structs: the beam, the optics
and the MET paths if there are any. All the data comes from the engine itself.

- **beam** -- a sparse-but-filled ray bundle in true global 3-D: a rings-and-spokes pattern (chief ray and three rings
  of eight spokes by default) cut from the engine's per-trace ray-position history. `'rim'` and the dual meridian
  `'fans'` remain as options. Correct for folded and off-axis systems.
- **optics** -- each optic as a solid body with lighting: the true aperture boundary lifted onto the real conic sag,
  extruded to a plate of thickness aperture/12. Consecutive refractors join into one glass solid. Passive elements
  (Reference, Return, FocalPlane, Obscuring) draw as outline frames. Segment elements draw as exact tiles.
- **MET** -- gauge beams from launcher to fiducial whenever the prescription declares `nMetPos`, `tMetElt` and
  `metBeamFlg`, colored per source element.

`'show'` is `'beam'`, `'beam+met'` or `'met'`; a ring circles the beam at the source plane so a collimated source's
place is clear. `pymacos.view.view_std` draws the standard beam-aligned panels (front, back, iso, side; source at the
left, light travels right), with an `[az el]` for each panel.

## Run it

```
python view_rx_demo.py --out DIR [--model N] [--nrays N]
```

`DIR` is required and is created; one that exists and is not empty is refused (exit 2, one line on stderr). `--model`
(default 512) is the one model size for all five cases, `--nrays` (default 25) the bundle ray budget. From Python:
`main(out_dir, model=512, nrays=25)`. It needs the built pymacos engine, and takes about 20 s. Nothing is written beside
the script.

## What it writes

| file in `DIR` | prescription |
|---|---|
| `view_rx_cass.png` | `CassWithExitPupil.in` (manual example), `view_rx` |
| `view_rx_coro.png` | `CoroExample.in`, a coronagraph train (manual example), `view_rx` |
| `view_rx_met.png` | `e5mono_met.in`: e5mono with met keywords spliced in, so MET paths on a plain deck that never touched the design layer; `view_rx` |
| `view_rx_e5hex1.png` | `e5hex1.in`, a segmented hex primary, `view_std` |
| `view_rx_e5pie.png` | `e5pie.in`, a pie segmentation, `view_std` |

Also written: `e5mono_met.in` (open it to see the met keywords) and `flat.txt`, the grid file the e5 decks name; the
script works in `DIR` while it loads them so that `GridFile=` resolves, and restores the working folder afterward.

## Where the inputs are read from

- `docs/macos-manual/examples/`: `CassWithExitPupil.in`, `CoroExample.in`
- `tools/segmirmaker/test_in/`: `e5mono.in`, `flat.txt`
- `app/mmacos/templates/60_visualization/view_rx_demo/` (the MATLAB version of this demo): `e5hex1.in`, `e5pie.in`

All are found from the script's own place in the repository.
