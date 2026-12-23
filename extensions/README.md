# Independent prototypes

The original nine checks in `src/` have a frozen numerical record. Each new extension carries its own source fingerprint and backend results in [verification/extensions](../verification/extensions). Inspect the exact scope in the linked plan. A successful CUDA build is not a completed device run. Use `python tools/status.py` for all gates including scale studies.

| Module | Initial check | Follow-up |
|---|---|---|
| [surrogate](surrogate.cuh) | Cooling response surface and independent held-out cases | [Held-out geometries and experiments](../validation/pending/surrogate.md) |
| [partition](partition.cuh) | Domain decomposition with synchronized ghost values | [Separate allocation for two-device testing](../validation/pending/partition.md) |
| [multirate](multirate.cuh) | Conservative multirate heat exchange | [Spatial interface and asynchronous coupling](../validation/pending/multirate.md) |
| [cutmesh](cutmesh.cuh) | Static 2D cut cells with local quadtree refinement | [Nonplanar interfaces and transport](../validation/pending/cutmesh.md) |
| [multigrid](multigrid.cuh) | Geometric V-cycle for a 2D Poisson field | [Large grids and discontinuous coefficients](../validation/pending/multigrid.md) |
| [euler](euler.cuh) | 1D compressible Euler shock tube | [Mesh error and experimental gas flows](../validation/pending/euler.md) |
| [cell](cell.cuh) | Thevenin RC charge, relaxation and heat storage | [Cell measurements and capacity loss](../validation/pending/cell.md) |
| [piston](piston.cuh) | Two-way acoustic tube and spring-mounted end mass | [Dynamic loads and geometry](../validation/pending/piston.md) |
| [settling](settling.cuh) | Stokes relaxation, gravity and first wall contact | [Wall sticking and resuspension](../validation/pending/settling.md) |
| [channel](channel.cuh) | Wall-damped mixing length and heated plane channel | [Compare with DNS and wall heat transfer](../validation/pending/channel.md) |
| [rheology](rheology.cuh) | Fully developed pipe flow and homogeneous shear memory | [Gel and slurry measurements](../validation/pending/rheology.md) |
| [moisture](moisture.cuh) | 3D vapor transport with wall condensation or ice deposition | [Wall data, deicing and flow feedback](../validation/pending/moisture.md) |

Run `python tools/extension.py --audit` from the repository root to list both backends. Add `--require cuda` for a nonzero exit when GPU evidence is missing. The small checks use Linux, C++14 and Python 3.9 or newer.

```bash
python tools/extension.py --case moisture
python tools/extension.py --case moisture --cuda --arch sm_89
```

The second command requires a permitted GPU allocation. No device allocation or job submission is performed by this script. A backend writes a candidate under `build/extensions/<case>/<backend>/result.json`. Inspect the result and residuals, then merge only the matching CPU and CUDA records. Use JSON null for missing CUDA evidence. Never move raw output, private scheduler scripts or authentication into version control. Repeat the frozen core audit separately.
