# Liquid short-range order and selective Mn rejection at advancing CoCrFeMnNi solidification fronts

Data and code accompanying **Liquid short-range order and selective Mn rejection at advancing CoCrFeMnNi solidification fronts**, submitted to *Journal of Alloys and Compounds*.

## Repository contents

| Component | Path | Description |
|---|---|---|
| Core simulation, EPMA & interface analysis | [Data_and_Code.zip](Data_and_Code.zip) ([SHA256SUMS.txt](SHA256SUMS.txt)) | Raw EPMA count maps (6 fields) and processing scripts; LAMMPS two-phase preparation and solidification inputs for 3 independent 576,000-atom replicas; 2NN-MEAM potential files; interface migration, composition, regional SRO, and illustrative trajectory analysis code |
| Event-conditioned analysis code | [event_conditioned_analysis/](event_conditioned_analysis/) | C++ event-conditioned Mn attachment and neighbour-shell analysis (`mn_event_conditioned.cpp`), ensemble aggregation script (`aggregate.py`), unit tests, and documentation (`ANALYSIS_README.md`) |
| Aggregated result tables (Figs. 5 and 8) | [aggregated_results/](aggregated_results/) | Replica-level and ensemble-averaged Mn attachment outcome tables, element-resolved crossing/capture/residence summaries (`production_event_summary.csv`), and event-conditioned Warren–Cowley neighbour contrast tables (`mn_neighbor_contrasts_ensemble.csv`) |

Full 4.02 ns production trajectories (approximately 115 GB in total) are archived offline and are available from the corresponding author (`houyuan@imust.edu.cn`) on reasonable request. The supplied LAMMPS inputs and random seeds reproduce the trajectory ensemble used by the analysis programs; the three independently prepared replicas are the statistical units.

## Potential provenance

The third-party 2NN-MEAM parameter files (`library.meam`, `CoNiCrFeMn.meam`) and their SHA-256 checksums are documented in `Data_and_Code/MD/potentials/README.md` inside `Data_and_Code.zip`, corresponding to the [NIST Interatomic Potentials Repository entry](https://www.ctcms.nist.gov/potentials/entry/2018--Choi-W-M-Jo-Y-H-Sohn-S-S-et-al--Co-Ni-Cr-Fe-Mn/). No additional license is granted for the third-party files.
