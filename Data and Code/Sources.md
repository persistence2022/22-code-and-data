# Sources and conditions of use

## Measurements

The following four records carry the [Creative Commons Attribution 4.0 International licence](https://creativecommons.org/licenses/by/4.0/). Their creators, source links and changes are identified here. The licence applies to the specified measurements. Keep these attributions and identify further changes when reusing them. The [measurement index](Measurement_sources.csv) gives the corresponding experimental sections and processing tasks. [File digests](Measurement_files.csv) refer to inputs in the analysis tree.

* D. Fallais, W. Weijtjens, S. Wernitz, C. Sastre Jurado, F. d N Santos and C. Devriendt. [WILLOW Norther](https://doi.org/10.5281/zenodo.20816219), Zenodo, 2026. Two Parquet files with the original .parquet.gz names from the parked and rated operation records supply synchronised strain channels. Analysis uses ten-minute windows from a single turbine.
* D. Pitilakis, R. Di Laora, A. Anastasiadis, E. Rovithis, G. Anoyatis, S. François, L. de Sanctis, A. Kapouniaris, E. Filoglou, G. Kroupi and C. Amendola. [ERIES-RESPOND](https://doi.org/10.5281/zenodo.15518567), Zenodo, 2025. The selected original and converted single-pile records have been repacked. The index identifies all 70 members and their source paths. Original and converted values describe the same signals.
* B. T. Svendsen, G. T. Frøseth, O. Øiseth and A. Rønnquist. [Hell Bridge Test Arena](https://doi.org/10.5281/zenodo.14632942), Zenodo, 2025. The selected channels of data_100Hz.h5 cover vertical excitation at P2. Arrays separate reference and held trials. Sensor and trial indices preserve the location and units of each channel.
* R. Teloli. [Orion Beam Datasets](https://doi.org/10.17632/p4fg6snh3r.1), Mendeley Data, 2021. Dataset 2 supplies 540 MAT files from three specimens. The records are indexed by the original paths and identifiers and grouped into nine folders. Specimen assignments and derived comparisons use the same three beams.

## Frame records

The Los Alamos National Laboratory [experimental report](https://doi.org/10.2172/961604) describes the three-storey structure. The [source terms](https://github.com/ebpfly/shmtools/blob/747392d82d17e5ef8d1bbe31bbd696894151b0e5/examples/data/data_files/README.md#original-source) specify research and educational use. Obtain [data3SS.mat](https://github.com/ebpfly/shmtools/blob/747392d82d17e5ef8d1bbe31bbd696894151b0e5/examples/data/data_files/data3SS.mat) from SHMTools for those purposes. The public distribution includes the extraction procedure. The two arrays are constructed locally from the pinned source.

Run the following command inside the analysis directory to use a local copy. The relative path assumes the MAT file is in the parent directory.

~~~powershell
python -B restore_frame.py --source "../data3SS.mat"
~~~

Alternatively, the following explicit request retrieves the same file over HTTPS for research or education.

~~~powershell
python -B restore_frame.py --fetch
~~~

The expected SHA-256 is d738160e7d0a2c422a1189e3fe6c47c6e978be068247f55dc5a94ca381773e0f. The program verifies the digest before reading the array. It checks the order of the 17 states, takes trials 1 to 5 for calibration, retains the measurements of state 1 and the forces from the later trials, and separately writes channel 5 of trials 6 to 10 of states 2 to 17. Each trace has 8,192 samples. The two output digests must match the measurement index. Existing inputs with different content cause the program to stop. The option --data selects a different measurement root.

## Coupled simulations

The OpenFAST input sets are based on the [IEA Wind 15 MW reference turbine](https://github.com/IEAWindSystems/IEA-15-240-RWT/tree/86d51c8a1ee65be4f3686087a5c443c0b57e5cfb) and its [model definition](https://doi.org/10.2172/1603478). The [licence](dynamics/Turbine/LICENSE.txt) is Apache 2.0. The selection in dynamics/Turbine retains the model inputs needed by the solver. The model-derived inputs in dynamics/Solver_inputs.zip implement the study settings for restraint, grids, motion, forcing and recorded channels. Each case identifies its input set in Cases.csv. Inputs.json maps each member to its stored content. Configurations, including the common controller input, are fixed by these files.

The archived case files are study inputs. A notice on each file and the [input register](dynamics/Model_inputs.csv) identify the settings and the source. The changes cover forcing, support conditions, discretisation, controller input and requested channels. The wind input follows the [TurbSim](https://github.com/OpenFAST/r-test) example format. The solver reader removes the single attribution line in the distribution to recover the exact input identified by its digest. The extracted case retains the notices and the model licence alongside its input tree. Blade_outputs.dat requests station channels for the separate aerodynamic diagnostics.

For native case runs obtain [OpenFAST 4.2.0](https://github.com/OpenFAST/openfast/releases/tag/v4.2.0), [TurbSim from OpenFAST 3.1.0](https://github.com/OpenFAST/openfast/releases/tag/v3.1.0) and [ROSCO 2.10.1](https://github.com/NatLabRockies/ROSCO/releases/tag/v2.10.1). The programs are distributed separately under the terms provided by [OpenFAST](https://github.com/OpenFAST/openfast/blob/v4.2.0/LICENSE) and [ROSCO](https://github.com/NatLabRockies/ROSCO/blob/v2.10.1/LICENSE). Match the three binaries individually against [the configuration](config/paired.json). The controller input sets the number of notch filters to zero. ROSCO reports zero defaults for the three unused frequency and damping arrays. The active settings and the aerodynamic warnings are distinct.

## Runtime dependencies

Python, the [numerical packages](requirements.txt), system fonts and Microsoft Office are external dependencies. Their respective terms apply. PowerPoint is used for the editable diagrams. The numerical analysis and quantitative plotting use Python. The licences of individual datasets and third-party programs have separate scopes.
