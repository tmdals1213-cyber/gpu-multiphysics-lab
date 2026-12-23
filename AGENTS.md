# Instructions for the next developer

Start with [the roadmap](ROADMAP.md), [the numerical evidence](verification/README.md) and [the independent validation queue](validation/status.json). All existing models are small numerical prototypes.

1. Run `python check.py --audit` and `python tools/status.py` on the untouched checkout. The published evidence covers the exact solver tree and runner. A mismatch invalidates previous claims for that checkout.
2. Run `python tools/extension.py --audit` for the independent prototypes. Select the earliest open item in ROADMAP.md and [the extension index](extensions/README.md). A missing CUDA record can wait while another independent prototype advances. Keep large validation plans in `validation/pending/` separate from submitted jobs.
3. Define the observable, units and comparison criterion before implementation. Include a limiting or analytic case, an invalid-input case and conservation checks. Keep calibration data separate from evaluation data.
4. Run CPU tests first, then CUDA on an authorized allocation. Use `python check.py --out build` and `python check.py --out build --cuda --arch sm_89` for the complete suite. Do not infer CUDA parity from a CPU-only run.
5. Generate fresh evidence with `python tools/record.py build candidate.json`. Review every result and update `verification/small.json` explicitly. Leave the candidate and raw output outside version control. A new module also needs a status entry, pending plan and runner registration.
6. Keep scale studies and experiments separate. `python tools/status.py --case surge --require scale` returns 3 while pending. Use the [review format](validation/reviewed/README.md) to record a completed comparison. No verification result automatically clears a validation gate.
7. Keep scheduler scripts, credentials, server endpoints, heavy data and binaries out of commits. Use existing allocations only with current authorization. Avoid editing production job inputs to test new features.

## Interface boundaries

For new prototypes under `extensions/`, follow the separate build and reporting commands in that folder and register the plan in `validation/status.json`. The nine core programs retain their own evidence. The extension runner fingerprints the named header, test and shared batch helper. The cooling surrogate also fingerprints its four core dependencies. Extend the dependency list before adding other includes. The combined status command checks all modules.

- The thermal, loop, network, bridge, vapor and elastic checks are independent fixtures. The elastic case reads four fixed temperature sets through `src/plate_bc.h`. To inspect a fresh fixture, run `python tools/plate_input.py build/cpu/control/trace.csv candidate.h`. Compare the four records with the existing input, allowing for last-digit differences across backends.
- The DC model shares the dense linear solver with the network code. Current goes from node N−1 to ground. Temperature is absolute. The electrical graph does not resolve conductor geometry.
- The laser model reuses the isobaric enthalpy law. It advances an insulated uniform grid. The power input has already accounted for absorption.
- The characteristic pipe model advances its own time levels. Do not silently replace a hydraulic resistance with it. Network junctions need a separately tested pressure–flow coupling.
