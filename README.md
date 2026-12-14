# Biomimetic Branching Coolant Networks for Industrial Dry Coolers

![Velocity magnitude, designs A, B, C](docs/images/sim_velocity.png)
![Terminal flow split](docs/images/sim_flow_split.png)
![Static pressure, designs A, B, C](docs/images/sim_pressure.png)
![Layouts of designs A, B, C](docs/images/designs_ABC.png)

> **Status: preliminary, work in progress.** All results are from 2D, flow-only, steady RANS simulations.
> They are **not** evidence that a branching design outperforms a real dry cooler. See [Limitations](#limitations).

## Research question

Can biomimetic (leaf-vein-inspired) branching flow-distribution networks improve the thermal and hydraulic
performance of industrial air-cooled heat exchangers (dry coolers) in hot, water-scarce environments such as Egypt?

Dry cooling avoids evaporative water use, but air-side heat transfer is poor and fans use a lot of electricity.
This project asks whether changing only the **coolant distribution geometry** (headers and branches feeding the
tubes) reduces pumping power and flow maldistribution, without assuming it will.

## Designs compared

All three share the same plate (1000 x 500 mm), the same active zone (x = 350-650 mm), 8 identical terminal
channels (8 mm wide), and the same inlet/outlet pipe (19.5 mm).

| Design | Description |
|---|---|
| **A** | Conventional: centre-fed header, 8 straight parallel channels, outlet header |
| **B** | Murray-law binary tree 1 -> 2 -> 4 -> 8, symmetric Y-junctions at 45 deg, 30 mm straight runs, widths scale by 2^(-1/alpha) per level (alpha = 7/3, turbulent) |
| **C** | Pinnate leaf-vein: midrib with 4 lateral pairs at 45 deg, midrib width set by remaining flow |

## Method

- Layouts: `src/branching_geometry.py` generates 2D centerlines plus a quick 1D hydraulic check (superseded by CFD, see below).
- Meshing: Gmsh, one-cell-thick prism mesh (2D case), about 55k cells (1.5 mm) and 120k cells (1.0 mm).
- Solver: OpenFOAM v1912 `simpleFoam`, SIMPLEC, k-omega SST with wall functions.
- Fluid: water at about 60 C (nu = 4.75e-7 m2/s, rho = 983 kg/m3). Mean terminal velocity 1 m/s, Re about 17,000 on channel width.
- Metrics: total-pressure drop, terminal flow split (slab at x = 0.5 m, closes within 1.2% of inlet flow), pumping power per metre of depth.

## Results so far

| | Pressure drop, coarse -> fine | Flow-split spread (max-min)/mean, coarse -> fine | Pumping power per m depth (fine) |
|---|---|---|---|
| A, header | 11.35 -> 11.51 kPa | 0.44 -> 0.16 (not reliable) | about 736 W/m |
| B, Murray tree | 4.78 -> 4.67 kPa | 0.15 -> 0.11 | about 299 W/m |
| C, leaf-vein | 3.23 -> 3.14 kPa | 0.51 -> 0.43 | about 201 W/m |

What this suggests (tentatively):

- Pressure-drop ranking C < B < A is stable across both meshes (changes under 3%).
- B gives the most even terminal flow split. C is cheap hydraulically but unevenly distributed.
- The 1D hydraulic model badly underpredicted pressure drop and got C's flow trend wrong: junction and inertia losses dominate.
- A's flow split changed a lot with the mesh, so the header jet is probably unsteady and steady RANS cannot resolve it.

## Limitations

- 2D planar model: absolute pressure drops do not transfer to real 3D channels.
- **No heat transfer yet.** Nothing here shows more heat rejection or a lower outlet temperature.
- Baseline A is a simple centre-fed header with a fast inlet jet. A well-designed conventional header could narrow the gap a lot.
- Fine-mesh runs are not fully converged (about 1400-1500 iterations from a mapped start).
- Steady RANS only, no validation against a straight-channel friction correlation yet.
- Channel widths come from circular-pipe Murray scaling; planar and rectangular channels follow slightly different laws.

## Roadmap

1. Replace A with a realistic baseline based on a real dry-cooler datasheet (FreeCAD).
2. 2D screening sweep on B: branch angle, levels, junction fillets; rebalanced C.
3. 3D flow-only CFD on 2-3 finalists (half-symmetry).
4. Conjugate heat transfer on a tube-and-fin unit cell (`chtMultiRegionSimpleFoam`).
5. Optional: match coolant distribution to the fan's air-velocity profile.
6. Experimental validation (water loop, pressure drop, thermocouples).

## Repository layout

```
docs/images/   result figures used above
data/          designs_ABC.json (centerlines and widths)
src/           branching_geometry.py, build_cases.py, foamio.py
cases/         (empty) put generated OpenFOAM cases here; results are git-ignored
```

## How to run

```bash
pip install -r requirements.txt
python src/branching_geometry.py                 # writes data/designs_ABC.json and docs/images/designs_ABC.png
python src/build_cases.py B_murray_tree 0.0015 cases/caseB_coarse   # needs OpenFOAM v1912 on PATH
cd cases/caseB_coarse && simpleFoam
```

`build_cases.py` assumes the Ubuntu `openfoam` package; adjust the `ENV` line for other installs.
`src/foamio.py` reads fields and computes pressure drop and flow split without OpenFOAM post-processing utilities.

## References

- Murray, C. D. (1926), the minimum-work principle for branching vessels (cubic law; about 7/3 exponent for turbulent flow in later work).
- MDPI *Batteries* 12(3):106, "Multi-Objective Optimization of Thermal and Mechanical Performance of Prismatic Aluminum Shell Lithium Battery Module with Integrated Biomimetic Liquid Cooling Plate" (battery cold plate, different application; used for method ideas only).

## License

MIT, see `LICENSE`. Replace the name below with yours.
