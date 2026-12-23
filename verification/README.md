# Small numerical checks

[Machine-readable evidence](small.json) · [Outstanding work](../validation/pending)

Each CPU and CUDA binary was built from the recorded source tree. The full suite comprises nine executables. The three newly added physics tests cover 64 + 4 + 48 = 116 parameter runs per backend. These counts do not measure grid convergence, GPU throughput or product accuracy.

## DC electrothermal

The solver grounds node 0 and solves Kirchhoff current balance. Each edge deposits the product of its current and voltage drop into adjacent thermal volumes. A backward Euler thermal update iterates with resistance at the new temperature. A failed step leaves the previous state unchanged.

- A series/parallel circuit checks independent voltages, branch currents, reversed polarity and zero current. Disconnected graphs and invalid material values are rejected.
- For a symmetric two-node case, the analytic rise is 62.5 × [1 − exp(−0.16 t / 6)] K. Errors at 40 seconds were 0.15215 K and 0.07628 K for 0.5 and 0.25 second steps.
- At 350 A, prescribed resistances of 11 and 16 µΩ produce 1.3475 and 1.9600 W at the joint. The largest CUDA current imbalance was 6.83 × 10⁻¹³ A or less. This example assigns the resistances and does not predict clamping pressure.

## Moving heat source

The 24 × 12 × 8 cubic finite volumes use an explicit face flux and cell enthalpy. A moving Gaussian is integrated over each illuminated face. The energy comparison uses the fraction inside the finite domain. The time-step guard limits 6 k Δt / (ρ cp Δx²) to one.

- Insulated cosine decay at 16 and 32 intervals gave maximum errors of 0.004720 and 0.001181 K. A single cell checks latent heat at the phase plateau. Reversing the scan mirrors the field.
- For an idealized preheated solid, the 32 W scan lasted 0.6 ms. Integrated liquid fraction times cell volume reached 0.00121025 mm³ at shutoff and returned to zero after 1.2 ms of redistribution. Halving the time step changed the shutoff value by 0.236%. This comparison uses a fixed grid.
- Latent heat, conduction and melting are included. Liquid momentum, free surfaces, material removal and experimental material calibration remain open.

## Hydraulic transients

The two characteristic invariants advance one interval per step. A fixed-pressure reservoir feeds a line with prescribed exit velocity. The checks include flow reversal, zero flow, the midpoint arrival time, reflection, wave energy at instantaneous closure and a peak-pressure comparison at 32 and 64 intervals.

With density 1000 kg/m³, wave speed 1000 m/s, length 50 m and initial velocity 1 m/s, the instantaneous increase is 1 MPa. A 0.4 second linear velocity ramp gives 0.25 MPa. The wave reaches the midpoint after 0.025 seconds. These are ideal pressure increments relative to the reservoir.

## Other regression tests

- Thermal contact, radiation, advection, response to step refinement and invalid-step rollback.
- 64 loop cases, 128 hydraulic network cases and 64 controller cases with delayed feedback.
- 32 prescribed-flow vapor cases and 24 thermal expansion or stress cases. The elastic comparison records the iterative path separately and checks physical fields and residuals.
- The first six modules are reusable subsets of independent cooling studies. Full rack, processor, manufacturer and production workflows are outside this repository.
