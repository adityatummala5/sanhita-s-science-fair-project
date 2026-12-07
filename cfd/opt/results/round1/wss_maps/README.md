# Wall shear stress maps from optimizer round 1

These figures were made by the round 1 runs on 5 and 6 December 2026 but were left on the cloud computers when the numbers were committed. They were copied off the eight paused computers (`dentiflow-lad-f2-ef1b`, `dentiflow-lad-h1-ef1b`, `dentiflow-opt-11-ef1b` to `dentiflow-opt-16-ef1b`) on 7 December 2026. Where two computers had the same file, the copies were byte-identical.

Each figure has three panels: time-averaged wall shear stress (TAWSS) on the artery wall, TAWSS on the stent surface, and the oscillatory shear index (OSI) on the artery wall.

* `screen/`: the screen step (steady mean flow, coarse mesh) for 28 shapes. Nine of them (O1_04, 06, 07, 10, 11, 13, 16, 18 and 24) finished their flow run but failed or hung in the crown strength test, so they have flow maps here but no entry in `../screen/`. Maps for bare, F1, O1_19 and O1_21 were not found on any of the eight computers.
* `full/`: the full step (pulsatile LAD waveform, medium mesh) for the 7 shapes that finished. O1_09 stalled in its flow run and has no map.

The geometry descriptions for the round 1 shapes and the reference designs went into `cfd/geometry_out/`.
