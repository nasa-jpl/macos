# sz_tma — Sphere + Zernike unobscured three-mirror telescope (e5mono-derived)

A wide-field design strategy where GEOMETRY and CORRECTION fully decouple: 0th-order layout = three BASE SPHERES (Kc=0). The sphere radii set first-order power (f/#, EFL); the fold tilts unobscure the beam and keep it compact. No conics -> none of the conic/ telecentric coupling that bogs down a Korsch search. CORRECTION = Zernike departures on each mirror, optimized by MACOS's native multi-field design optimizer (CALIB OptZern). Because the departures are tiny sag perturbations they don't move the chief-ray geometry, so once the layout meets packaging the optimizer cannot break it. (That last claim holds only with the image held: see "What a run gives".)

## Running it

From this directory, after `run('<path-to>/macos/app/mmacos/mmacos_setup.m')`:

    sz_tma

## What a run gives

The Zernike departures take the all-sphere layout (2,253 waves) to 0.29 waves at the field center, with a ray spot of 69 µm rms against an Airy radius of 25 µm: not diffraction-limited. Over the full ±2′ field the worst point is 5.84 waves and the area-weighted mean 3.68: on this 8 m layout the 15 modes per mirror do not hold the field, nor yet its center.

Every stage holds each field's image where the all-sphere layout's chief ray puts it (`'beam_pos_fov'` from `image_points`). The wavefront merit is taken about each field's own chief ray and does not say where the image must be; without the hold the first stage reached 0.07 waves with the image 5 m across the detector and its chief ray 62.6° off the detector's normal, and the field stages then lost whole fields.

The earlier figure of 0.0054 waves at the field center is withdrawn. It was read at the focal plane, where the engine's path differences are not the wavefront: the design that gave it had a ray spot of 17 mm rms. (Figures of 2026-11-27, with the wavefront read on the exit pupil's reference sphere; the mmacos manual's Part II still shows the earlier figures, which were read at the focal plane.)

## Source

Generated 2026-10-26 from the header of `sz_tma.m` and the mmacos manual's run of this template (Part II, macos 1b2ff44e); this README is the template's own now -- edit it with the code.
