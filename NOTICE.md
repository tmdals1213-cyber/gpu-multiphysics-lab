# Sources and scope

The solver and check files collect code developed for these numerical examples. No third-party solver tree, model binaries, experimental data files or images are bundled. Compiler and runtime dependencies retain their own terms. No project-wide reuse license has been selected.

* The 11 and 16 µΩ example inputs were motivated by [Risdiyanto, Rachman and Arifin, copper busbar joint experiments](https://doi.org/10.14203/j.mev.2012.v3.73-80). The thermal volumes, contact model and cooling conditions here are synthetic.
* [NIST AM-Bench 2018-02](https://www.nist.gov/ambench/amb2018-02-description) provides a prospective independent comparison for the laser example. The present scans use arbitrary material properties.
* [Pipe-transient experiments reviewed in Fluids](https://doi.org/10.3390/fluids3030064) are candidates for later pressure-wave comparisons. The current reference is analytic.
* [Water vapor relations](https://cran.csail.mit.edu/web/packages/humidity/vignettes/humidity-measures.html) and [weakly coupled thermoelasticity](https://comet-fenics.readthedocs.io/en/latest/demo/thermoelasticity/thermoelasticity.html) provide background for the vapor and deformation checks.

Initial release — collected the standalone thermal and network tests, separated fixed thermal inputs from the structural example, and added the DC, moving heat source and single-pipe tests. Added independent status records for later validation.
