# Monopile restraint and peak decisions

Reproduction materials for *Which bending moment records suffice for threshold decisions after a change in monopile restraint?*

## Start here

[Data and Code](Data%20and%20Code/README.md) contains the analysis programs, input definitions, simulation responses, fitted quantities, order certificates, tables and scripts for the quantitative figures. The [source guide](Data%20and%20Code/Sources.md) identifies the external datasets, their terms and the native solver builds.

Run from the Data and Code directory in a local copy. Use a 64-bit Python environment with the packages in requirements.txt. The numerical run below uses the retained simulation responses. Choose a fresh output directory for every command.

~~~powershell
python -B run.py --out "../../calculation"
~~~

## Measurements

The [measurement archives](https://github.com/persistence2022/22-code-and-data/releases/tag/measurements) contain the selected WILLOW, ERIES, Hell Bridge and Orion records. Each file and bundle has a SHA-256 digest in the analysis directory. For research or education, obtain the frame records separately from SHMTools using the instructions and checks in [Sources.md](Data%20and%20Code/Sources.md).

~~~powershell
python -B fetch_measurements.py
python -B restore_frame.py --fetch
python -B run.py --measurements --plots --out "../../study"
~~~

The complete signal tree occupies approximately 5.44 GB. The plotting step uses Times New Roman. Output digests distinguish differences in regenerated values and graphic exports. For a new simulation, see the separate OpenFAST workflow in the analysis guide.
