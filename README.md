# MATLAB code for "Distributed Constant False Alarm Rate Detection in Dependent Sea Clutter"

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25691046.svg)](https://doi.org/10.5281/zenodo.25691046)

This package reproduces the result figures and tables of the paper: a model of the dependence of sea clutter
between radar nodes before the normalisation of the constant false alarm rate (CFAR) detectors, the prediction of the
local and joint false alarm probabilities, the design of the Neyman-Pearson (NP) fusion rule, and the validation on
21 three-node NetRAD records.

One entry point: `Run_Paper`. The intermediate results of the paper are included, so every figure and table can be
drawn without the NetRAD data. The NetRAD data are needed only to recompute these results (Section 3).

## 0. Requirements

- MATLAB R2019a or later. The figures and tables need no toolbox; the recomputation and the self-test need the
  Statistics and Machine Learning Toolbox.
- For the recomputation from the original NetRAD files: about 8 GB of memory, and disk space for the data set (one
  archive of about 123 GB) and for 21 pre-processed files (about 2 GB).

## 1. First run: figures and tables of the paper

Make this folder the Current Folder of MATLAB and type

```matlab
Run_Paper            % Figures 1-8 and Tables 3-7 from the stored results, about a minute
Run_Paper('test')    % optional: self-test of the main functions
```

The figures are written to `figures/` as PDF and PNG. Figures 5 and 6 are the figures of the paper.
Figures 7 and 8 show the same data as in the paper and Figures 1-4 the same diagrams, with small differences in layout,
because these figures of the paper were drawn separately. The tables are printed and saved in `results/paper/tables.txt`.

| Output | Content | Function in `plotting/` | Data in `results/paper/` |
|---|---|---|---|
| Figure_1 | Distributed CFAR system | `figure1_system` | none (drawing) |
| Figure_2 | Dependence model | `figure2_dependence_model` | none (drawing) |
| Figure_3 | NetRAD geometry | `figure3_netrad_geometry` | none (drawing) |
| Figure_4 | Processing chain | `figure4_processing_chain` | none (drawing) |
| Figure_5 | Effect of the texture correlation length | `figure5_correlation_length` | `figure5_curves.mat` |
| Figure_6a, 6b | Predicted and measured values, node level | `figure6_node_level` | `node_prediction_CA.mat` |
| Figure_7 | Actual global P_FA of the fusion schemes, relative to the design level | `figure7_pfa_control` | `fusion_design.mat` |
| Figure_8a, 8b | Detection probability against SCNR and against the actual global P_FA; NP upper bound | `figure8_detection` | `detection_curves.mat` |
| Tables 3-5 | Parameters; prediction errors at the node level | `print_tables` | `node_prediction_*.mat`, `speckle_correlation.mat`, `model_comparison.mat` |
| Tables 6, 7 | Global P_FA; comparison of the fusion schemes | `print_tables` | `fusion_design.mat` |
| Values in Sections 3.2 and 4.2-4.4 | Printed below the tables | `print_tables` | also `temporal_analysis.mat`, `low_level_check.mat` |

Tables 1 and 2 list the data and the parameters (`Config_Paper.m`). The probabilities of the decision vectors of every
record are stored in `fusion_tables.mat`, so the curves of Figure 8 and the NP upper bound can also be recomputed without
the NetRAD data, in about a minute (`fusion_tables.mat` and `fusion_design.mat` must come from the same run of step 4;
the program verifies this and stops otherwise):

```matlab
Run_Paper('detection')    % writes results/rerun/detection_curves.mat, then the figures and tables
```

In Figure 8a, the P_D predicted by the model is computed from 800,000 window samples at 10 dB, the SCNR of the design,
and from 80,000 at each of the other SCNRs. The measured P_D uses the whole test half of each record at every SCNR.

Some secondary values quoted in the text come from separate checks of the NetRAD data and are not computed by this
package, among them: the proportion of interfered pulses, the speckle correlation from the fitting halves only, the range offset
between N1 and N2 and its effect on 1+kappa_12, and the smallest eigenvalue and projection of the correlation matrices
(Sections 3.1 and 3.2); the change of the confidence intervals with the block length (Section 3.3); the temporal
correlation of the speckle and the number of independent speckle samples (Sections 3.2, 4.2 and 4.4); and the coupling on
the test half of record 1118 (Section 4.4).

## 2. Layout of the package

| Path | Contents |
|---|---|
| `Run_Paper.m` | Entry point: stages and options |
| `Config_Paper.m` | Paths and all parameters |
| `experiments/` | One function per processing step (`step0` to `step8`) |
| `model/` | Functions shared by the steps: texture model, CFAR statistics, conditional false alarm probability |
| `plotting/` | Figures and tables |
| `verification/tests/` | Self-test called by `Run_Paper('test')` |
| `results/paper/` | Intermediate results reported in the paper (origin of each file: `README.txt`) |

## 3. Recomputing the results from the NetRAD data

### 3.1 Download the data

The NetRAD data are not part of this package. Download them from the UCL Research Data Repository:

> M. Ritchie, "NetRAD - Monostatic & Bistatic Sea Clutter Dataset", University College London, Dataset, 2026,
> doi: [10.5522/04/32676582.v1](https://doi.org/10.5522/04/32676582.v1). License: CC BY-NC 4.0.

### 3.2 Place the files

Keep the original file names. Only 63 files are needed: for each record, the matched-filter output of N1 and of N2, and
the range-time-intensity patch of N3. Create the folders `N1`, `N2` and `N3` in `data/raw/` of this package and copy the
files there. The N3 files are in the folder `RTI patches AbsValueOnly` of the data set; copy only `RTI_Node3_*.mat`.

```
data/raw/
    N1/                          e11_06_09_<hhmm_ss>_P1_1_130000_S0_1_2047_node1_MF_refsig.mat     (21 files)
    N2/                          e11_06_09_<hhmm_ss>_P1_1_130000_S0_1_2047_node2_MF_refsig.mat     (21 files)
    N3/                          RTI_Node3_<hhmm>.mat                                              (21 files)
```

`<hhmm_ss>` is the start time of the record on 9 June 2011, and `<hhmm>` its first four digits:

| Bistatic angle (deg) | N3 = HH | N3 = VH | N3 = VV |
|---|---|---|---|
| 60 | `1113_58` | `1239_13` | `1446_21` |
| 75 | `1118_34` | `1243_26` | `1450_16` |
| 85 | `1123_49` | `1247_17` | `1457_22` |
| 90 | `1128_12` | `1251_05` | `1501_53` |
| 95 | `1132_56` | `1254_40` | `1508_24` |
| 105 | `1139_49` | `1258_56` | `1512_14` |
| 120 | `1146_48` | `1302_53` | `1518_58` |

For example, record 1302 needs `N1/e11_06_09_1302_53_P1_1_130000_S0_1_2047_node1_MF_refsig.mat`,
`N2/e11_06_09_1302_53_P1_1_130000_S0_1_2047_node2_MF_refsig.mat` and `N3/RTI_Node3_1302.mat`.

To leave the data in another folder, set `cfg.raw_dir` (the folder that contains `N1` and `N2`) and `cfg.raw_rti_dir`
(the folder of the N3 files) in `Config_Paper.m`.

The program reads the variable `Data_matched` (complex, pulses x range bins) from the N1 and N2 files, and
`Data_matched_N3` (intensity |x|^2/50, pulses x cells) and `Range_Bins_N3` from the N3 patches. The N1 and N2 patches
of the data set are not used, because the interfered pulses were deleted from them and they are no longer
synchronous with N3.

### 3.3 Pre-process

```matlab
Run_Paper('preprocess', struct('records', 14))   % first trial with one record (1302, the smallest)
Run_Paper('preprocess')                          % all 21 records
```

If files are missing, the program stops at the start and lists them. A record whose ALIGNED file already exists is
skipped, so an interrupted run is continued by typing the same command. This stage selects the sea cells, flags the
pulses with WiFi interference and writes one synchronised file per record, `data/ALIGNED_<hhmm>.mat`:

| Variable | Size | Content |
|---|---|---|
| `P_N1`, `P_N2`, `P_N3` | pulses x cells | Intensity at each node; column k is the same sea cell at the three nodes |
| `bad_N1`, `bad_N2` | pulses x 1 | true for a pulse with WiFi interference |
| `bins_N1`, `bins_N2`, `bins_N3` | 1 x cells | Range bins in the original files |
| `info` | structure | Record, bistatic angle, polarisation of N3, number of pulses |

The range cells and the WiFi thresholds of each record are listed in `experiments/step0_preprocess.m`. They come from the
scripts `NR_Range_Selection_June9.m` and `NR_PreProcessDataForAmpl_June9.m` distributed with the data set, with two
differences:

- Interfered pulses are flagged instead of deleted, so that the three nodes stay synchronous; all later stages discard
  a pulse flagged at N1 or N2 at the three nodes.
- For record 1254 the original table gives 71 cells at N3 (381-451) but 61 at N1 and N2. The N3 cells used here are
  381-441, which keeps the N3-N1 offset of 231 bins found in all other records.

### 3.4 Run the stages

```matlab
Run_Paper('node', struct('records', 14))    % first trial with one record
Run_Paper('full')                           % all stages, 21 records
```

| Stage | Function | Task | Output in `results/rerun/` | Used in |
|---|---|---|---|---|
| `speckle` | `step1_speckle_correlation` | Speckle range correlation | `speckle_correlation.mat` | Table 3 |
| `node` | `step2_node_prediction` | Model fit; predicted and measured local P_FA and 1+kappa; CA and OS | `node_prediction_CA.mat`, `node_prediction_OS.mat` | Tables 3, 4; Figure 6 |
| `models` | `step3_model_comparison` | Benchmark models (needs `node`) | `model_comparison.mat` | Table 5 |
| `fusion` | `step4_fusion_design` | NP design on the first half of each record, test on the second, also at SCNRs of 0-30 dB; NP upper bound on the same test samples | `fusion_design.mat`, `fusion_tables.mat` | Tables 6, 7; Figures 7, 8 |
| `detection` | `step7_detection_curves` | P_D against SCNR and at the same actual P_FA, from `fusion_tables.mat`; run automatically after `fusion`; no NetRAD data needed | `detection_curves.mat` | Figure 8 |
| `lowlevel` | `step8_low_level_check` | Predicted and measured local P_FA at an actual P_FA of 1e-5, records 1123, 1132, 1239 and 1446 | `low_level_check.mat` | Section 4.4 |
| `temporal` | `step5_temporal_analysis` | Dependence against time lag; stationarity | `temporal_analysis.mat` | Sections 4.2, 4.4 |
| `simulation` | `step6_correlation_length` | Effect of the texture correlation length; no NetRAD data needed | `figure5_curves.mat` | Figure 5 |

- After each stage the figures and tables are drawn again in `results/rerun/figures/` and `results/rerun/tables.txt`.
  Items that have not been recomputed are taken from `results/paper/`. The files of the paper are never overwritten.
- To reproduce the values of the paper, keep all 21 records and the seeds: the random stream continues from one
  record to the next.
- `fusion` takes longest (about 10 minutes per record, 3.6 hours in all, in the run of the paper, without the SCNR
  sweep of Figure 8a, which adds roughly a third); the time used is printed after each record. For a quick look, reduce `cfg.fusion.n_mc` and
  `cfg.fusion.n_sweep` to 4e4.
- **Interrupted runs.** In steps 1 to 6, each record (each case in step 6) is stored in `results/rerun/checkpoints/` as
  soon as it is computed. To continue,
  type the same command again: stored records are skipped, and the results are identical to those of a run without
  interruption, because the state of the random generator is stored too. A stored record is reused only if the
  parameters of the stage, the data and the state of the random generator are the same; otherwise it is computed
  again and replaced. The code itself is not checked: after changing a function, or to compute everything again,
  use `Run_Paper(stage, struct('resume', false))` or delete the folder `checkpoints`.
  Steps 7 (`detection`) and 8 (`lowlevel`) take only minutes and store their results when the whole step is finished; if one
  of them is interrupted, that step starts again from the beginning.
- The fusion design is a search over a finite grid of thresholds, so the results depend slightly on the Monte Carlo
  sample. The run of the paper was compared with six complete repetitions of step 4 with independent samples (21
  records, same sample sizes, computed with a Python port of the step). Over these seven runs, the medians of Table 6
  had a standard deviation of at most 0.04 for the proposed rule and 0.07 for the independent rule, and a range
  (maximum minus minimum) of at most 0.11 and 0.17. Bootstrap over the 21 records gives a standard deviation of 0.06
  to 0.20 and of 0.09 to 0.54, respectively. The proposed rule was closer to 1 than the independent rule at all five
  levels in every run. With `fusion.n_map = 1e5` the range of the independent rule grows to 0.35.
- The ALIGNED files can be kept in another folder: set `cfg.data_dir` in `Config_Paper.m`.

## 4. Parameters (`Config_Paper.m`)

The default values are those of the paper (Table 2).

| Parameter | Value | Meaning |
|---|---|---|
| `run_list` | 1:21 | Records to process, indices into `cfg.records` |
| `M`, `G` | 16, 1 | Reference cells in total; guard cells on each side |
| `q` | 14 | Order of OS-CFAR |
| `W`, `Dw` | 9, 19 | Half width and full length of the CFAR window (derived) |
| `n_avg`, `n_gap` | 200, 30 | Texture estimate: pulses averaged and pulses excluded on each side |
| `n_quantiles` | 2e4 | Points of the empirical texture distribution |
| `rho_sp` | 0.72, 0.30 | Speckle correlation at 1 and 2 cells |
| `n_map` | 1e5 | Samples of the map from latent to log-texture correlation (steps 2 and 3) |
| `node.p_list` | 1e-2, 1e-3 | Nominal local P_FA of the node-level test |
| `node.n_mc`, `node.n_os` | 1e5, 2 | Window samples; speckle draws per sample (OS-CFAR) |
| `node.n_block`, `node.n_boot` | 5000, 300 | Bootstrap block (pulses) and resamples for the 95% intervals |
| `node.r_grid`, `fusion.r_grid` | -1..1, -0.98..1 | Grids used to estimate the coupling c_ij |
| `copula_thin` | 25 | The t copula is fitted on one valid pulse out of 25 (nominally 25 ms apart; longer where interfered pulses were removed), all range cells, at most 30,000 pulse-cell points drawn at random; `copulafit` with the `ApproximateML` method |
| `fusion.alpha0` | 1e-4..1e-2, 5 levels | Design levels of the global P_FA |
| `fusion.p_grid` | 10^-3.5..10^-0.5, 13 levels | Nominal local P_FA values defining the threshold grid |
| `fusion.SCNR_dB` | 10, 10, 10 | Signal-to-clutter-plus-noise ratio at N1, N2, N3 (Swerling I) |
| `fusion.n_mc` | 8e5 | Window samples of the model in the design; also used for the prediction in Figure 8a at 10 dB |
| `fusion.n_map` | 2e6 | Samples of the correlation map in step 4 |
| `fusion.n_batch` | 4e4 | Samples computed at a time; a smaller value needs less memory |
| `fusion.sweep_dB`, `fusion.n_sweep` | 0:2.5:30, 8e4 | Figure 8a: SCNRs at which the rules are tested; window samples of the model at each SCNR other than 10 dB |
| `curve.alpha`, `curve.P_FA` | 10^-7..10^-0.5, 53 levels; 10^-4..10^-2, 17 levels | Figure 8b: design levels tried; actual global P_FA at which the schemes are compared |
| `curve.n_bisect` | 40 | Figure 8b: bisections of the design level |
| `low.run_list`, `low.p` | 3 5 8 15; 1e-5 | Step 8: records 1123, 1132, 1239, 1446; actual local P_FA |
| `low.n_run`, `low.n_mc`, `low.shift` | 8, 4e4, 2.5 | Step 8: independent runs, window samples per run, importance-sampling shift |
| `time.lags` | -5000..5000 | Time lags (pulses, 1 ms each) |
| `time.n_rate` | 500 | Block length of the false alarm rate series (pulses) |
| `time.n_block`, `time.n_boot` | 5000, 300 | Bootstrap of kappa against lag |
| `seed` | 1, 2, 7, 3, 11 | Random seeds of steps 2, 3, 4, 5, 8 |
| `sim.L`, `sim.p` | 1..16, Inf; 1e-2..1e-5 | Figure 5: texture correlation lengths (cells); local P_FA levels |
| `sim.nu`, `sim.CNR`, `sim.c12` | 0.3, 10, 0.9 | Figure 5: K texture shape; clutter-to-noise ratio (linear); coupling between the nodes |
| `sim.n_mc`, `sim.seeds` | 1e5, 101..104 | Figure 5: windows per run; one independent run per seed |
| `sim.shift`, `sim.shift_prob` | 0 2 3 4; 0.2 0.3 0.3 0.2 | Figure 5: importance-sampling shifts and their probabilities |

## 5. Shared functions (`model/`)

Type `help <name>` in MATLAB for the inputs and outputs. The variables of each result file are described in the
header of the step that writes it.

| Function | Purpose |
|---|---|
| `load_record` | Read one record and its valid pulses |
| `range_profile`, `moving_average_excl` | Smoothed mean power against range; moving average without the central pulses |
| `fit_node_model`, `estimate_coupling` | Texture model of a node; coupling c_ij between two nodes (Section 2.4) |
| `texture`, `texture_corr_map`, `invert_corr_map` | Latent Gaussian field to texture; correlation map and its inverse |
| `speckle_matrix`, `window_cells`, `sym_sqrt` | Speckle correlation matrix; cells of the window; matrix square root |
| `nominal_threshold`, `calibrate_threshold` | Nominal threshold; oracle threshold of the model |
| `cfar_statistic` | CA or OS CFAR statistic measured on data |
| `statistics_with_target` | CA-CFAR statistics on data without and with an injected target |
| `decision_vectors`, `counting_table` | The 8 decision vectors; their relative frequencies for every threshold triple |
| `np_rule` | Randomised NP rule at one threshold triple |
| `np_upper_bound` | Upper bound on P_D at a given P_FA: upper boundary of the convex hull of the NP ROCs of all threshold triples |
| `pack_table`, `unpack_table` | Compact form of the decision-vector probabilities in `fusion_tables.mat`, and its inverse |
| `window_data`, `log_cond_pfa`, `cond_pfa` | False alarm probability given the texture (Lemma 1) |
| `kappa_model` | Dependence factor kappa_ij from conditional probabilities |
| `copula_ranks` | Ranks and subsample used to fit the t copula |
| `save_results` | Write a result file |
| `checkpoint_key`, `checkpoint_load`, `checkpoint_save` | Store each computed record; reuse it when an interrupted run is continued |

## 6. Troubleshooting

- "Files of the NetRAD data set not found": compare the listed names with Section 3.2, or check `cfg.raw_dir` and
  `cfg.raw_rti_dir`.
- "File not found: ... ALIGNED_...": run `Run_Paper('preprocess')` first, or check `cfg.data_dir`.

## 7. Citation and license

Please cite the paper (reference to be added at publication) and this code:

> Pham DS, Pham VH, Ta CH (2026) Distributed constant false alarm rate detection in dependent sea clutter, MATLAB
> code. Zenodo, version 1.0.0. https://doi.org/10.5281/zenodo.25691046

The source code is also available at https://github.com/supham-radar/CFAR_fusion_sea_clutter_code.

See also `CITATION.cff`. The code is distributed under the MIT license (file `LICENSE`). The tables of range cells and
WiFi thresholds in `experiments/step0_preprocess.m` and the results in `results/paper/` are derived from the NetRAD
data set of M. Ritchie (doi: 10.5522/04/32676582.v1) and remain under its license, CC BY-NC 4.0. Users of the data
should cite the data set and F. Fioranelli et al., "Analysis of polarimetric bistatic sea clutter using the NetRAD
radar system", IET Radar Sonar Navig., vol. 10, no. 8, pp. 1356-1366, 2016.

## 8. Version history

- **1.0.0**: first release.
