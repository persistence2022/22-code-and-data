# Which bending moment records suffice for threshold decisions after a change in monopile restraint?

## Reproducing the calculations

Run the commands in this guide from the Data and Code directory. For each run, choose a new output directory outside the article directory. Use a local Python environment with assertions enabled. With the complete Figures directory alongside Data and Code, the program checks the supplied figures directly. Otherwise it compares regenerated exports with their SHA-256 digests.

The calculations use 64-bit CPython on Windows. The [dependency file](requirements.txt) specifies the numerical libraries. NumPy and SciPy support the calculations, mpmath supplies high precision arithmetic for the beam and interval calculations, and NetworkX implements the graph routines. Quantitative plots use Matplotlib and Times New Roman. DuckDB reads the two compressed strain files. The launcher executes one step at a time, uses a single thread for numerical libraries and fixes the Python hash seed. Once the inputs are in place, all calculations run offline. The [source guide](Sources.md) gives the terms of use, selected channels, solver builds and retrieval procedure.

Create an environment with the following commands on Windows. Install the plotting font locally before comparing figure exports.

~~~powershell
py -3.12 -m venv "../../paper-env"
& "../../paper-env/Scripts/Activate.ps1"
python -m pip install -r requirements.txt
~~~

The numerical analysis uses the supplied tables and simulation responses. To process the measured signals, first check the [sources and terms](Sources.md). The commands below retrieve and check the four public collections and extract the frame records from SHMTools for research or education. Skip these commands if the 576 input files are in place. The scripts preserve files that match the recorded digests.

~~~powershell
python -B fetch_measurements.py
python -B restore_frame.py --fetch
~~~

To retrieve an individual collection use --study with WILLOW, ERIES, HBTA or Orion. For offline extraction use --bundles followed by a directory containing the [ZIP files](https://github.com/persistence2022/22-code-and-data/releases/tag/measurements). The [archive index](Measurement_bundles.csv) gives each archive, size, digest and member path. The option --check verifies the four public collections in place. The frame extraction also accepts a local MAT file as described in the source guide.

Start with the short run. It tests the mechanics, decision rules, predictor fits, selected paths and seventeen quantitative figures.

~~~powershell
python -B run.py --quick --plots --out "../../short-run"
~~~

Run the full analysis with the measured signals and all quantitative figures.

~~~powershell
python -B run.py --out "../../article-run" --plots --measurements
~~~

Omit the graphics option to run without plotting. Omit the measurement option to use the tabulated experimental results without reading the underlying signals again. The measurement option also accepts a separate directory with the same relative paths and file contents. The numerical pass starts from the coefficients, signed records, simulation responses, finite covers and experimental inputs identified below. Native turbine calculations have a separate entry point because they require compiled solvers.

## Inputs and independent units

[Environment.csv](inputs/paired_records/Environment.csv) lists 491 wind and wave paths with their initial azimuth, wind speed, significant wave height, peak period, random seeds and wind file digests. [Table S1](Tables/Table_S01.csv) gives the counts by environment. Preserve the assignment of every restraint, grid and predictor to its path. The same path can enter several comparisons.

| Group | Paths | Role |
| --- | ---: | --- |
| Fit | 64 | Paired clamped and 15 m histories for fitting |
| C | 39 | Calibration of decision widths |
| J | 100 | Development and numerical comparisons |
| Y | 80 | Earlier evaluation |
| Z | 128 | Primary paired evaluation |
| W | 80 | Evaluation of times selected for crossing detection |

The four prescribed equivalent lengths are 7.5, 10, 22.5 and 30 m. The clamped state has zero equivalent length. The comparison at 16.25 m probes the interval between the specified restraints. A stiffness multiplier in the coupled translation and rotation model is a different parameter. The two frequencies in the sampling problem are 3/26 and 3/13 Hz. The assigned phases and measurement error budgets determine which clocks apply. The files in config describe individual calculation families. Use the realised paths and the deck index for the group sizes and solver settings of each comparison.

The suffixes Nm, kNm and MNm denote newton metres, kilonewton metres and meganewton metres. The suffixes s and ms denote seconds and milliseconds. Keep the signs of both time histories until the peak operation. The turbine comparison uses absolute extrema from 120 to 390 s inclusive. The 50 ms grid gives 5,401 instants in this window. Finer solver output provides separate native readings. Thresholds of 1 MN m and 230 MN m refer to the beam and coupled turbine problems, respectively. The associated deferral half widths are 0.1 and 11.5 MN m.

| Location | Contents and use |
| --- | --- |
| [Development](inputs/development) | Paired response arrays in old15.npz, seeds and the mapping to the coupled cases |
| [Fitted response](inputs/coupled/fit) | Saved predictor coefficients for comparison with refitting |
| [Path records](inputs/paired_records) | Signed clamped histories, response peaks and the changed histories used for the crossing search |
| [Intermediate restraint](inputs/section_moments) | Section records in N m at three lengths for two paths in Fig. S49, each with 108,001 instants |
| [Beam and sampling calculations](calculations) | Transfer functions, finite elements, directed enclosures, sampling clocks, linear summaries and ordered decision tests |
| [Source models](src) | Section transfer, continuous beam, load representation, numerical utilities and paired scores |
| [Results](results) | Path results, mechanical bounds, schedule certificates and supporting numerical arrays |
| [Measurement sources](Measurement_sources.csv) | Experiment, access identifier, source directory, count and channel use for each group |
| [Tables](Tables) | Ten data tables corresponding to the editable tables in the article and supplement |

The beam calculations evaluate continuous boundary maps against Hermite finite elements. Two Taylor integration step sizes enclose the transfer coefficients with integer bounds. The lower sampling bounds use the compressed covers in results/calculations/sampling. The program reads every branch of each cover and checks endpoint and interpolation inequalities. Each upper schedule is tested by its signed bases. The module tests include finite enumeration on small cases. Full runs evaluate the ordered rule classes on C, J, Y and Z. A single failure on a path counts once across all requested restraints. The paired path bootstrap in Section S8.5 uses 10,000 resamples of 100 paths with seed 240812. The separate angular unit tests use seed 22511.

For group W, the time origin is the instant at which the selected times were fixed. In results/calculations/timing, the column ordered_rel_ms in recovered.csv gives the time at which each ordering became available. The columns start_rel_ms and end_rel_ms in records.csv give the simulation intervals on the same clock. All three columns use signed integer milliseconds. Negative values precede the time origin. The seconds column measures computational cost.

## Harmonic loads and clock amplitudes

[Load_bounds.csv](results/theory/Load_bounds.csv) reports outward bounds used in Sections S1.5, S1.6 and S2.1. The [calculation](calculations/load_bounds.py) uses the two frequency maps from the beam integration. It evaluates the inverse column norms, the transfer gains and the load envelopes for a threshold of 1 MN m. The two irregular clocks use 25 and 50 ms ticks, respectively. Each vertex has four active signed rows. Inactive rows must lie strictly inside their limits or violate at least one constraint. The signed basis and vertex counts include both signs. Each harmonic row refers to the same set of vertices for its clock. Uniform clocks with at least five distinct equally spaced phases use discrete orthogonality.

The lower and upper columns enclose the named quantity. For an envelope these columns describe the computed upper bound on the required load norm. They do not give the minimum admissible load. The short pass writes this table in mechanics_small and the full pass also writes it in theory.

## Certifying the ordered rule comparisons

For group Z, [subsets.csv](results/certificates/subsets.csv) gives the failure minima for all fifteen nonempty subsets of the four restraints under four order restrictions. [groups.csv](results/certificates/groups.csv) identifies conflicting paths, the request that separates each pair and the multiplicities used for weighted bounds. [retained.csv](results/certificates/retained.csv) gives feasible subsets that attain the count bounds. The supplied path assignments are checked before a new integer optimization builds the seven tables in a separate directory. Distinct optimal integer solutions may select different witnesses. Compare the feasibility and objective of any alternative solution before interpreting a change in its file digest.

Run just the certificate checks or reconstruct the tables with the following commands.

~~~powershell
python -B analysis/ordered_subsets.py verify --out "../../check-subsets"
python -B analysis/ordered_subsets.py build --out "../../rebuild-subsets"
~~~

## Additional peaks and paired tails

The envelope step uses the four request intervals on each of 128 paths, the stored predictors and the four orders in the study. It reconstructs actions from the score, checks the endpoints in N m and verifies every baseline maximum tail and lower bound. A sweep over comparator successes on failed predictor paths traces the undominated discordance pairs. In the perturbation calculation a path whose forecast was initially correct may acquire an additional peak. Crossing the first relevant decision boundary suffices to remove its action. Further narrowing cannot restore comparator success. A joint failure is allowed by leaving a changed path out of the retained set. For each feasible set the program extends the order by taking predecessor maxima, then rescores both rules on all 128 paths.

In [Limits.csv](results/envelope/Limits.csv) a counts comparator failures with predictor success and b counts predictor failures with comparator success. The tail is the exact one-sided binomial probability. The change budget counts paths. A budget of 128 leaves the number of paths unrestricted. The nominal significance comparison uses 0.025. The added cases at 696,299 and 696,300 N m concern the pooled two-peak order and the spectral predictor. Pairs.csv records the frontier. Assignments.csv includes both attainable examples at the three-path boundary. These are sensitivity scenarios on the same cohort.

## Measured signals

The 576 files listed in [Measurement_files.csv](Measurement_files.csv) occupy about 5.44 GB in decimal units. They include the two WILLOW strain records, the selected ERIES pile records and member list, frame arrays, bridge arrays with their sensor and trial indices, and Orion beam records. The frame and bridge inputs begin with extracted measurement arrays. The five groups use sampling rates of 100, 1,000, 320, 100 and 25,600 Hz, respectively. Table S3 gives the physical units of comparison. Keep repeated channels and trials linked to their specimen or structure.

To calculate only the strain and pile results, use the following command. The available group names are field, pile, frame, bridge and beams.

~~~powershell
python -B analysis/measured_records.py --data . --cases field pile --out "../../signal-run"
~~~

## Coupled dynamics

The [case index](dynamics/Cases.csv) gives the forcing path, setting, equivalent length, integration step, output step and driver of each simulation. End_s is the requested duration. Outcome distinguishes 7,044 completed cases from eight diagnostics that terminated before the evaluation window. Stop_s gives the time reported by the solver for those eight cases. All 3,651 paired runs completed. Of the 3,401 additional runs for other settings, grids, modes and diagnostics, 3,393 completed. Each set identifier resolves through [Inputs.json](dynamics/Inputs.json) to the original names and SHA256 digests of the input files in Solver_inputs.zip. Identical files are stored once. The reference turbine inputs and their original licence are in [Turbine](dynamics/Turbine). The reference release, commit and required binary digests appear in [paired.json](config/paired.json).

The first command verifies the input sets. The second exports two case directories for the same incident path, without executing the solvers.

~~~powershell
python -B dynamics/replay.py
python -B dynamics/replay.py --case Paired_zt001_N_L0_std Paired_zt001_N_L7p5_std --out "../../paired-inputs"
~~~

The [input register](dynamics/Model_inputs.csv) distinguishes the digest of a distributed file from that of its solver input. The programs recover the exact input by removing one source notice line. Run replay.py to extract a case and its source information.

To solve these cases, supply the corresponding 64-bit Windows build of OpenFAST 4.2.0, TurbSim and the ROSCO controller from their providers. Set the shell variable to the directory containing openfast_x64.exe, TurbSim_x64.exe and libdiscon.dll. The program checks their digests before launching a simulation. The compiled programs are external dependencies.

~~~powershell
$solvers = Resolve-Path "../../solver-binaries"
python -B dynamics/replay.py --case Paired_zt001_N_L0_std Paired_zt001_N_L7p5_std --out "../../paired-solution" --bin $solvers --solve
~~~

Select additional completed identifiers from Cases.csv as needed. The solver produces a wind field, output and status messages. The reader writes Peaks.json in the new case tree. Use small batches to control disk use. The script shares a wind field between matched cases of the same path in a call. The optional --wind argument accepts a field for one indexed incident path. The wind digest comparison substitutes the archived description in memory because TurbSim inserts the generation time. The raw field remains unchanged. The program saves the generated file digest separately and counts aerodynamic and wind grid messages.

For paired cases, the script reads the time, M1N1MKye and -ReactMYss channels from the text output and checks their units. For the fit pairs and the other clamped cases it compares both signed histories. For changed W cases it compares section moments on the common grid. For other changed cases it compares the applicable common and native peaks. The absolute tolerance is 0.00001 N m. For additional sensitivity cases the script reports the response peaks and time of the first absolute maximum. The input sets and compact responses allow individual simulations to be repeated without storing every full solver history.

The eight stopped runs have no scored peak. Input export is available for all cases. Use a separate call with --solve and --reproduce-stop to test the early termination of a stopped diagnostic. The reader checks the two diagnostic messages and the reported stop time within 0.5 ms. It writes Termination.json and does not extract a peak. A change in termination behaviour raises an error.

~~~powershell
python -B dynamics/replay.py --case Modes_yt035_N_L30_D2N2_M4 --out "../../early-termination" --bin $solvers --solve --reproduce-stop
~~~

The [matched calculations](analysis/mode_screen.py) select eight requests from the original decision intervals in Y. They include errors by either predictor and intervals touching a boundary, or the closest on each side if none touch. [Mode_responses.csv](dynamics/Mode_responses.csv) links the 104 cases to the sample count, final sampled time, an indicator for a rotation warning above 0.4 rad, an indicator for local Mach number above one and the section peaks. The last sampled time and the solver stop message can differ by one step plus display rounding. Empty entries indicate that the evaluation interval was never reached. Peak_Nm uses native output. First_peak_s is its first occurrence. Common_Nm uses 50 ms output. Both measure the maximum absolute section moment over the closed interval from 120 to 390 s.

Contrasts.csv gives final minus initial peak. The corrector comparison changes the global correction count from zero to one at 1.25 ms with two subdivisions and four modes. The step comparison halves the integration and default controller intervals from 2.5 ms at one correction, two subdivisions and four modes. The subdivision comparison doubles the count from two to four at 1.25 ms with four modes and no correction. The mode comparison changes the retained count from zero to four at 1.25 ms with four subdivisions and no correction. Change_at_230 records a change in whether the magnitude reaches 230 MN m. Each pair uses the same incident path and restraint.

## Blade stations and section histories

Six diagnostic paths at the clamp and at equivalent lengths of 10 and 22.5 m give 18 paired conditions. Each has settings N, O, I, B and S. The signed M1N1MKye records in [Sections.npz](inputs/rotor/Sections.npz) use 5,401 instants from 120 to 390 s at 50 ms spacing. Section_Nm is in N m and Time_s is in seconds. Station_rows contains zero-based indices into Case, omitting setting S. Mach_max holds the maximum across three blades and all instants in that window at each of 50 stations. The local Mach numbers refer to saved output times. The solver warning indicator refers to the entire run.

[Channel_map.csv](inputs/rotor/Channel_map.csv) links the records by case name. Case_output identifies the original output of the indexed case. Raw identifies the file for the station comparison and corresponds to the raw column of [peaks.csv](results/radial/diagnostic/peaks.csv). For N, adding output of Vrel, M, Alpha and Fx for 50 stations on each of three blades changes the channel count from 40 to 640. The 40 original channels have the same values. Both files represent one loading path and one response. O, I and B already include the station channels. S contains 40 channels. The file identifiers include the original solver header. Repeating a run changes its timestamp.

Use [radial.py](dynamics/radial.py) for a nominal case with station output. Omitting the binary folder exports the inputs. To rebuild the entire archive of section and station values from solver outputs, solve the 90 diagnostic identifiers under one root with this entry point and then run the collection step. Each simulated case uses its own subfolder. The following commands use PowerShell.

~~~powershell
$diagnostics = (Import-Csv "dynamics/Cases.csv" | Where-Object { $_.Series -eq "Diagnostic" }).Case
python -B dynamics/radial.py --case $diagnostics --out "../../blade-output" --bin $solvers
python -B dynamics/radial.py --collect "../../blade-output" --out "../../blade-records"
python -B analysis/radial_history.py --records "../../blade-records/Sections.npz" --out "../../blade-comparisons"
~~~

The ordinary numerical pass starts from the supplied section histories and Mach maxima. The contrasts use the first absolute maximum in each record. For each pair, the difference between the two absolute peak values is the sum of the change at the first peak time and the gain from searching for the second peak. Outer_minus_inner.csv gives differences of absolute effects in MN m. The first two columns of effects use the root mean square and largest absolute discrepancy of the signed histories. The last uses the absolute change in peak magnitude. Stations.csv counts stations exceeding 0.30 and the subset eligible for unsteady aerodynamics under each setting. The first station is the smallest index above the threshold. The warning indicator counts runs with a solver message.

The solver reports two different events. The solver can suspend the local unsteady airfoil calculation at high angles of attack or low relative speeds. The Mach number message indicates a value above 0.30 in the eligible part of a blade. [First events](inputs/rotor/First_events.csv) gives the station and blade of the first message of each kind during a complete simulation. An empty field indicates that the corresponding message did not occur. Grid_boundary records whether wave interpolation reached a grid boundary. Each row identifies one run in [Cases.csv](dynamics/Cases.csv). The solver suppresses repeat notifications, so counts refer to runs and give no exposure duration. A station index in these records need not equal the smallest index exceeding 0.30 on the scoring grid.

The [event reader](analysis/airfoil_events.py) reproduces the extraction from the solver output. To compare a repeated diagnostic run with the supplied data, use the completed solver transcript for the named case. The following command assumes that this file is in the working directory.

~~~powershell
python -B analysis/airfoil_events.py --case Diagnostic_shift001_N_L0_std --log openfast_x64.txt
~~~

## Sensitivity of decisions and feedback

Both launcher modes reproduce the exploratory comparisons from the archived fits and the paired C and Z histories. The primary target stays at 230 MN m with an 11.5 MN m half-band. C supplies calibration widths. Z supplies paired outcomes. Each path contributes four requests.

To reproduce only the two sets of numerical results, use separate output directories.

~~~powershell
python -B analysis/decision_sensitivity.py --out "../../sensitivity"
python -B analysis/broadband_stability.py --out "../../broadband"
~~~

[Threshold and feedback results](results/sensitivity) use MN m throughout. Thresholds.csv and Bands.csv distinguish the minimum feasible score width from the strict infimum of the physical half-band. Empty forecast fields mean that no width met every calibration constraint. Deletion.csv removes one whole path from C. Coverage.csv matches the number of answered requests and records the overlap. Feasibility.csv checks directional conflicts in C. Feedback.csv and OffsetMatched.csv compare the fitted prediction against proportional scaling and the control with the same zero-input response. PairedPaths.csv gives individual predictions and path summaries. The aggregate rows report mean error over four lengths and failure on any length. Peak and direction columns apply to individual requests. The paired bootstrap uses 20,000 draws of 128 paths with replacement and the PCG64 seed 129473.

[Broadband results](results/broadband) use a separate bound for each recording channel at every time sample. Gains.csv describes the finite record operators. Requests.csv gives the reference intervals and unperturbed actions. Summary.csv tabulates unchanged actions proved by the margin or a convex combination, changes demonstrated by perturbation and unresolved cases. Add certified and mix_certified for the full invariant count. Trials.csv details requests left open by the margin. Each perturbation targets one request. An action change can retain admissibility. The newly_wrong column counts the exhibited changes that violate the reference action set after an admissible decision. Example.csv traces the spectral decision on Z081. Column suffixes MNm and kNm denote MN m and kN m.

Figure 16 and Figures S74 and S75 use [these tables](figures/effects.py). The launcher compares recomputed tables with the archived inputs to the plots. For just these exports, run the following command.

~~~powershell
python -B analysis/redraw.py --only 16 S74 S75 --out "../../decision-plots"
~~~

## Paired feedback, answer sets and calibration composition

[The interaction analysis](analysis/interactions.py) runs in both passes. To run it alone use the command below. It reads the fitted coefficients and the same paired histories as the decision analysis. No predictor is refitted.

~~~powershell
python -B analysis/interactions.py --out "../../interaction-results"
~~~

[Nine tables](results/interactions) define the evidence for Fig. 17 and Figs. S76 and S77. Predictions.csv stores signed moments in MN m at the original peak time and at the first largest predicted magnitude. Ticks start at zero at 120 s and advance by 0.05 s. In PathEffects.csv the two digits indicate feedback and peak search, respectively. The path error averages the four distances to the farther reference endpoint. For each loss, subtract the feedback gain at the original time from that after peak search. Cells.csv reports the four conditions and Contrasts.csv reports the paired effects. Reinitialise PCG64 with seed 20270102 for each cohort and use 20,000 paired draws of whole paths. The intervals are marginal percentile intervals. For the decomposition in Eq. (S62), rise is the increase in peak magnitude after reselection. Excess is the part above the midpoint of the extreme references. The rise effect is the difference with feedback minus without. The excess effect is minus twice that difference in excess.

CoverageRequests.csv lists the actions at every matched count. Minus one, zero and one denote low, defer and high. Coverage.csv distinguishes jointly answered requests from paths with all four directions returned. A compulsory omission is a deferral outside the allowed interval. CalibrationPaths.csv gives the individual lower bounds on width. CalibrationStates.csv counts equal states under sampling without replacement. In Calibration.csv each mean is weighted by the number of subsets giving that state. The cell label joins wind speed in m/s and significant wave height in m. Keep eight records from each of two cells or four from each of four cells. The 128 evaluation paths are fixed throughout.

## Figures and tables

[Figure_sources.csv](Figure_sources.csv) maps each printed figure number to its program, source, data folder and exports. Paths beginning with Figures are relative to the article directory. Other paths in this mapping are relative to Data and Code. The column Original identifies the calculation used for each figure. Its number can differ from the number printed in the article. [Panel_sources.csv](Panel_sources.csv) maps the graphical evidence to 548 data tables, including shared tables where several panels use the same quantities. Table labels in [Tables](Tables) follow the manuscript and supplement. [Table 5](Tables/Table_05.csv) gives the critical excursions in newton metres at the integer resolution of the threshold search.

The graphics option rebuilds the 84 quantitative figures and compares the SVG, PDF, EMF and data outputs. The article graphics include ten diagrams with editable text and shapes in the accompanying PowerPoint files. These are Figs. 1 and 2 and Figs. S1, S8, S12, S20, S30, S32, S59 and S70. Their SVG exports preserve the vector outlines of the corresponding PowerPoint PDFs. The numerical distribution uses the figure identifiers to link the calculations to these diagrams. The quantitative graphics use the Python programs and data listed in the two mappings.

## Reading the outputs

| Directory | Calculation | Main outputs |
| --- | --- | --- |
| mechanics_unit and mechanics_small | Numerical identities, static limits, sampling and small cases | Static_transfer.csv and Module_checks.json in mechanics_unit, small calculations in mechanics_small |
| theory | Mechanical transfer, convergence, enclosures, acquisition, compression and risk bounds | Enclosure_intersections.csv, Load_bounds.csv, Comparisons.csv and reconstructed tables in calculations |
| basis and clocks | Angular exclusions and signed bases for 11 and 12 readings | Unit.json and Schedules.csv |
| methods | Transfer, tuning, calibration and predictor evaluation | Checks.csv, Calibration.csv and Predictors.csv |
| results | Decision outcomes, perturbations, resolution and retrieval | Path_minima.csv, Peak_interactions.csv, Timing_by_cohort.csv and related tables |
| transitions | Compare fixed and reselected times at three and five peak readings | [Transitions.csv](results/transitions/Transitions.csv), [Paths.csv](results/transitions/Paths.csv), [Requests.csv](results/transitions/Requests.csv) |
| reconstruction | Reconstruct 8,336 peak enclosures and separate the errors due to sampling and projection | [Components.csv](results/reconstruction/Components.csv) and [Error_summary.csv](results/reconstruction/Error_summary.csv) |
| modes | Match the eight diagnostic requests across 13 numerical settings and test changes at 230 MN m | [Outcomes.csv](results/modes/Outcomes.csv) and [Contrasts.csv](results/modes/Contrasts.csv) |
| radial | Reconstruct the 216 aerodynamic comparisons, station maxima and first event counts | [Contrasts.csv](results/radial/Contrasts.csv), [Outer_minus_inner.csv](results/radial/Outer_minus_inner.csv), [Stations.csv](results/radial/Stations.csv) and [Event_counts.csv](results/radial/Event_counts.csv) |
| envelope | Maximum paired tails and outward excursions | Limits.csv, Pairs.csv and Assignments.csv |
| orders | Admissible subsets, ordered comparisons and risk limits | Report.json and cohort tables in calculations |
| witnesses and certificates | Verification and independent reconstruction of the finite bounds for Z | Coverage.json, groups.csv, retained.csv and five other decision tables |
| intro and discussion | Numerical comparisons and mechanism calculations | Comparisons.json and the discussion tables |
| supplement | Additional analytical and experimental results | Checks.csv and Supplement.json |
| interactions | Feedback and peak search, answer sets and stratified calibration | [Nine tables](results/interactions) |
| figures | Quantitative plots and plotted values | Comparison.csv and Programs.csv |
| measurements | Signal processing and residuals | Measurement_files.csv, Residuals.csv and five experiment tables |

The [two-channel calculation](analysis/phase_reconstruction.py) uses [states](inputs/sampling/states.csv) and [reported readings](inputs/sampling/readings.csv) from 1,040 pairs of sampling origins and two records with equal Fourier fits. Each set has ten section readings and 26 reaction readings. The dual rows in results/calculations/decision/weights.csv act on these signed measurements. The integer calculation rounds signed readings to the nearest multiple of 10 to the power minus 11 MN m. It uses a weight denominator of 10 to the power 12. Moments in the inputs are in MN m. Components.csv reports the projection minus the true grid peak, the true grid peak minus the continuous peak and the sum, all in N m. The upper enclosure for continuous time uses a second derivative bound. Independent stationary points come from the quartic equation for the two-frequency signal, using the transfer coefficients in results/calculations/enclosure/bounds.csv. Peak discrepancies must be below 0.0001 N m. The projection and interval endpoints must agree with the decimal table to within 2 units of the last decimal place. The summary excludes the two equal-fit records. Its medians and maxima refer to absolute errors.

The transitions calculation groups the four requests on each path in Z. Fixed evaluates the predicted absolute moment at the first maximum of the original absolute section moment. Full takes the largest predicted magnitude over the scoring interval. The two calculations use the same histories, transfer operators and calibrated widths. Requests.csv joins the forecasts in Z/decisions.csv, the at_old entries in Z/context.csv and the two additional peaks in census/result/cases.csv under results/calculations. The four cells in Transitions.csv partition the same paths separately for each predictor and each set of numerical references. Fixed_only_fails counts paths that pass after extending the search. Full_only_fails counts paths that fail only after this extension. These paired changes describe sensitivity to the search interval.

[Files.csv](Files.csv) identifies the calculation inputs and the reference figure exports. Measurement digests refer to the populated tree. Figure digests also apply to a stand-alone analysis archive. [Reference_outputs.csv](Reference_outputs.csv) identifies comparison tables by relative path and digest. The full pass compares 32 reference tables and the measurement option adds six. The mechanical pass compares a further 72 numerical tables. The ordered comparisons rebuild and compare seven certificate tables. The five [signal summaries](results/measurements) and the [clock table](results/clocks/Schedules.csv) are included for reading alongside the underlying data. An exact digest match checks byte identity. The mechanical comparison also reports numerical differences scaled by the larger of one and the two absolute values. Integer and categorical values must agree. The scaled numerical tolerance is 0.00000000001. Different fonts, numerical environments or line endings can affect export hashes.

Run.json records the computing environment, duration, input digests and comparison results in the output directory. Each step writes its own log there. The calculation starts from the supplied inputs. After an interruption choose a fresh output directory or rerun the affected module with a new output path.
