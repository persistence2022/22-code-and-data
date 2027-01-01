# Monopile restraint and peak decisions

Reproduction materials for *Which bending moment records suffice for threshold decisions after a change in monopile restraint?*

## Reproduce the analysis

The [analysis guide](Data%20and%20Code/README.md) describes the mechanics, paired simulations, peak decisions and sampling calculations. The [source guide](Data%20and%20Code/Sources.md) identifies the external inputs and their terms of use.

Run the following commands from the Data and Code directory with the [required Python packages](Data%20and%20Code/requirements.txt) installed. Choose a fresh output directory outside the repository for each run. The short run checks the core calculations. The full numerical run uses the archived simulation responses. To solve new cases, follow the OpenFAST procedure in the analysis guide.

~~~powershell
python -B run.py --quick --out "../../short-run"
python -B run.py --out "../../calculation"
~~~

## Process measurements and regenerate plots

The [measurement archives](https://github.com/persistence2022/22-code-and-data/releases/tag/measurements) supply the selected WILLOW, ERIES, Hell Bridge and Orion records. The [archive index](Data%20and%20Code/Measurement_bundles.csv) and [signal index](Data%20and%20Code/Measurement_files.csv) give the SHA-256 digests. For research or education, the frame extraction script obtains the inputs directly from SHMTools under the terms in the source guide.

~~~powershell
python -B fetch_measurements.py
python -B restore_frame.py --fetch
python -B run.py --measurements --plots --out "../../study"
~~~

The complete measurement tree occupies about 5.44 GB. The plotting routines use Times New Roman. The [figure index](Data%20and%20Code/Figure_sources.csv) links the analysis to the article and supplement. The [table directory](Data%20and%20Code/Tables) contains the values used in the article and supplement.
