# Demos

Three short scripts for a first look at GuliweRR: each builds a structure, runs one calculation and opens one viewer. They show the calls with little explanation; the narrated tutorials in [`../tutorials/`](../tutorials/) explain why each parameter has the value it does.

Run `run('guliwerr/init.m')` once per MATLAB session first, from the project root (see `docs/quickStart.md`). The last section of each demo opens a GUI, which needs an interactive MATLAB session, not `-batch` mode.

The demos are MATLAB only. GuliwerrJ (Julia) runs the same calculations (`juliaPort/docsJ/quickStartJ.md`), but its viewers are still experimental.

| File | What it shows | Narrated in |
|---|---|---|
| `demo_01_material_and_structure.m` | material from the library, stiffness tensor, Zener ratio, bulk and Young's moduli, orientation from EBSD Euler angles or Miller indices, velocity and Young's surfaces, Cu half-space with a polycrystalline Al film, structure builder | `tutorial_S1`, `tutorial_04`, `tutorial_01` |
| `demo_02_angular_sweep_cu001.m` | Cu(001) angular sweep, `'full'` (Ritz, Christoffel, Green's function), combined viewer | `tutorial_02`, `tutorial_03` |
| `demo_03_dispersion_niti_on_mgo.m` | NiTi austenite film on MgO (Grabec et al. 2024, *Ultrasonics* 138, 107211), angle × wavelength double sweep, double-sweep viewer | `tutorial_05`, `tutorial_06`, `tutorial_07` |

With a thread pool on a current laptop, demos 1 and 2 run in a few seconds and demo 3 (37 angles × 19 wavelengths) in about half a minute.
