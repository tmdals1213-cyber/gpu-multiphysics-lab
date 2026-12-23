# GPU Multiphysics Lab

Small C++14 and CUDA models for cooling networks, phase change, thermal stress, DC heating, moving heat sources and pressure transients.

**[New prototypes and per-backend status](extensions/README.md)** · [CPU and CUDA records](verification/extensions). Run `python tools/extension.py --audit` to identify pending CUDA checks. These extensions are tracked separately from the nine core programs.

**Evidence level — small numerical checks only.** The nine core and twelve extension programs ran on CPU and CUDA. The extensions cover 455 parameter cases in total, including solver grids and control cases. They used one GPU per run. Separate-device transfer, application-scale accuracy and comparison with experiments remain open. See the [scope table](verification/EXTENSIONS.md).

[한국어 개발 순서](ROADMAP.md) · [Agent handoff](AGENTS.md) · [Numerical evidence](verification/README.md) · [Pending validation](validation/pending) · [References](NOTICE.md)

## Where to start

| Question | Code | Demonstrated scope |
|---|---|---|
| How much heat is generated at a resistive joint? | [Electrothermal](src/electrothermal.cuh) | DC graph, local Joule heat, temperature-dependent resistance, 64 runs |
| How much material melts as a beam passes? | [Laser](src/laser.cuh) | 3D conduction with latent heat, four synthetic scans |
| What happens if flow stops abruptly? | [Surge](src/surge.cuh) | Linear characteristic waves, one straight pipe, 48 runs |
| How do surfaces and nonmatching grids exchange heat? | [Thermal](src/thermal.cuh) | Thermal contact, radiation, advection and area overlap |
| What happens as a cooling branch changes resistance? | [Loop](src/plant.cuh) · [Network](src/network.cuh) | Quasi-steady hydraulics, heat storage and reversals |
| Can delayed control direct flow to a hotter plate? | [Control](src/controlled_bridge.cuh) | Two loads, one pump, two valves |
| How is water redistributed between wet walls? | [Vapor](src/vapor_duct.cuh) | 1D prescribed carrier flow with latent heat |
| Does less displacement imply less stress? | [Elasticity](src/elastic3.cuh) | Steady conduction followed by linear 3D elasticity |

## Run

Linux, Python 3.9+ and a C++14 compiler are sufficient for the CPU checks. CUDA runs also require the NVIDIA toolkit and an allocated GPU. The recorded build used GCC 8.5, CUDA 12.2 and an RTX 6000 Ada. Set the architecture to suit your allocation.

```bash
python check.py --audit
python tools/status.py
python check.py --case electrothermal
python check.py
python check.py --cuda --arch sm_89
```

Use --build-only on a build node and --run-only with the same --out directory on a compatible compute node. The runner works on the assigned device and never submits jobs. Results and temporary binaries go under build/ by default. Run each simultaneous invocation in its own --out directory.

The default CPU checks cover analytic limits, balances and regression behavior. CUDA builds also compare with a host reference. The audit checks source and runner hashes against the committed summary without executing a simulation. Re-running on another compiler can change the last digits.

## What remains open

Use `python tools/status.py --case laser --require experiment` before citing a validation record. Exit code 3 means the requested record is pending. A successful small test supplies no evidence of grid independence or agreement with an experiment. Each reviewed result must identify its operating envelope.

The repository contains compact source, test fixtures and scalar verification evidence. Full solver outputs, private server configuration and production jobs remain outside it.
