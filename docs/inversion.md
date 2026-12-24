# Inversion of tandem data

The `+INV` package imports instrument scans and provides functions for distributions, effective density, and mass.
Start with a local configuration and resolve each scan before constructing observations.

[Back to README](../README.md)

## Configuration

INV configuration holds inputs, scan settings, and model choices.
The instrument registry holds instrument constants and charge models.

```matlab
copyfile('config/main_inv/main_inv_config.example.json', ...
    'config/main_inv/main_inv_config.local.json')
cfg_inv = UTILS.LOAD_MAIN_INV_CONFIG;
```

| Setting | Content |
| --- | --- |
| `campaigns.table` | Campaign table |
| Applicable `inputs` paths | Measurement files or directories |
| `outputs.root` | Output location |
| `instruments` IDs | Registry entries for the instruments |
| `model_profile` | `current` |
| `SOOTMOSAIC_MAIN_INV_CONFIG` | Selector for another task file |

Set only fields marked `configurable` in `config/main_inv/main_inv.keys.json`.
Its citation field identifies each row's reference, record, registry entry, or
project default. `config/main_inv/DEFAULTS.md` explains the project defaults.
Keep other defaults while filling the input and instrument settings.

Measured scan values go in the second argument of
`UTILS.LOAD_MAIN_INV_CONFIG(file, data, campaign, opts)`.
The loader returns settings, instrument entries, SI values, and source records.
`opts.RequiredPaths` names required input keys for the calling stage.
Resolved SI values are in `cfg_inv.si` when the result is assigned to `cfg_inv`.

## Scan inputs

Select `mode` and its route, then import files with the matching reader.

| Input | Reader |
| --- | --- |
| Labeled SMPS exports | `INV.READ_SMPS` |
| Raw SMPS database records or database CSV exports | `INV.READ_SMPS_DB` |
| SASS and AACS scans with recorded row conditions | `INV.READ_AAC` |

For database CSV input, export `CatenaDataRecord`, `CatenaHeaderRecord`, and
`CatenaDeviceRecord` as same-named CSV files with column headers.
Set `inputs.database_reader` to `csv` and `inputs.csv_fallback_dir` to their directory.

Only database records of the wide-range scan mode are read, a record of the
normal mode is listed as excluded. The reader returns the
times of the count array (`count_duration_s`, `ramp_start_s`,
`ramp_duration_s` and both holds) and the column transit time.
`dma_scan.model` selects how the transit enters the kernel, the laminar
lag by default. Route A observations with recorded voltage history report
`area_factor_1`, the ramp-interior time-area ratio. Under `laminar_lag_average`,
`dma_scan.area_correction` applies a mobility-dependent source-cell factor over
the recorded command, following Collins et al. (2004, Eq. 9) and the
trajectories of Wang and Flagan (1990, Eqs. 9-11) and Mamakos et al. (2008,
Eqs. 10a, 11a-11b). The option defaults to false. The reader also returns the tube length of the run header,
the tube whose transit the recorded delay holds. With the tube segments of
`dma_scan` set, the part before the make-up tee runs at the classifier
aerosol flow and the delay grows accordingly. The scan
clock and the delay are described in `config/main_inv/DEFAULTS.md`,
section 5.

Supply recorded scan settings and campaign dilution to the loader.
SMPS scans require `scan.counting_flow_lpm`.
Select SASS row handling with `aac_1d.row_operation`.

### AAC conditions

| Recorded setting | Loader key |
| --- | --- |
| Speed | `scan.aac_speed_rad_s` |
| Temperature | `scan.aac_temperature_deg_c` |
| Pressure | `scan.aac_pressure_kpa` |
| Sheath flow | `scan.aac_sheath_flow_lpm` |

For AAC rows, convert recorded pressure from Pa to kPa for the loader.
Leave the sheath-flow configuration at `null`. The AAC reader supplies
`Sheath (lpm)` in `scan.conditions` for each row.

AAC route B also requires the factors listed in `INV.OBSERVATION`.
These are `beta_ideal_ratio`, `beta_nonideal_ratio`, `software_efficiency_ratio`,
`counting_efficiency_ratio`, and `tube_penetration_ratio`.

### Counting efficiency and charge

`cpc.efficiency_model` selects the model of `INV.CPC_EFF`.

| Model | Supply |
| --- | --- |
| `unity` | `cpc.unity_bound_min_diameter_nm`, `cpc.unity_bound_max_deficit` and `cpc.unity_bound_citation` |
| `soot_fit` | `scan.cpc_detector_mode`, `scan.aerosol_material_class`, `cpc.unity_bound_max_deficit` with its citation, and `cpc.internal_equivalent_length_m` on measured data |
| `table` | `cpc.efficiency_file` with `cpc.efficiency_file_sha256` |

Model `soot_fit` is the water-counter activation curve of Weber et al. (2023,
Eq. 1) moved to the detector mode of the counter, with an assumed internal
loss and a deficit bound. Each mode is one entry of `cpc.soot_fit.mode_sets`,
matched to the recorded mode text exactly. A recorded mode without an entry
stops the run. The draw field `cpc_diameter_scale_1` multiplies the central
diameter scale of the mode and `cpc_scale_1` is the global amplitude, which
`soot_fit` applies itself at every diameter within one minus the deficit and one.
`info.eta_sd` gives the spread of the efficiency over the diameter-scale prior
and `info.provisional_cpc_curve` marks results that use it. The reasoning for
every default is in `config/main_inv/DEFAULTS.md`, section 4.

For a route B export under `soot_fit`, `INV.OBSERVATION` also returns
`efficiency_replaced`, the channels with the counter efficiency of `CPC_EFF`
in place of the software array named by
`observation.route_b_software_efficiency_file`. An optional fourth input
carries the kernel draw in force. `INV.MOMENTS` and the diagonal fits of
`INV.PEAK_FIT` read `efficiency_replaced` once and stop on a stale draw, where
an omitted draw means the nominal one. Their covariances carry a declared
space. `covariance_space` (`INV.MOMENTS`) and `variance_space`
(`INV.PEAK_FIT`) are `export`, which transforms the input to `F S F'`, or
`replacement`, which needs the matching `covariance_draw` or `variance_draw`.
An unstated space stops the run. The export-space fit reads `values`.

Select charge models with `opts.Model` in `INV.CHARGE_FRAC` calls and with
`charging.model` in a configuration. Their published coefficients are in
`config/instruments/charging.json`.

| Model | Charge fractions |
| --- | --- |
| `soft_xray_3082_tableB3` (default) | Soft x-ray polynomials to 1000 nm and two charges, large-particle formula otherwise |
| `soft_xray_fuchs` | Soft x-ray, every size and charge from one limiting-sphere calculation (`INV.CHARGE_FUCHS`) at the recorded gas state |
| `kr85_wiedensohler` | Radioactive-source polynomials, large-particle formula otherwise |
| `gopalakrishnan_2013` | Regression for spheres, up to two charges and 1000 nm |

Constants, assumptions, the estimated effect of trapping and the acceptance
limits of the calculation, met and not met, are in
`config/main_inv/DEFAULTS.md`, section 3.

## Processing sequence

### Select scans and build observations

Select campaign scans with `INV.SELECT_SCANS(imports, cases, cfg)`.
Resolve each selected scan and its campaign record before calling `INV.OBSERVATION`.
Use `INV.POOL_SCANS` for compatible repeat summaries on common diameter bins.

### Construct grids and kernels

Use `INV.GRID_RULE` to build the grid, `INV.KERNEL_1D` or `INV.KERNEL_2D`
for the forward matrix, and `INV.GRID_CONVERGE` for grid checks.
Run `QA.TEST_INV_KERNEL`.

Grid and kernel sources are the [method paper](https://doi.org/10.1016/j.jaerosci.2019.105484)
and [code release](https://doi.org/10.17632/sg2zj5yrvr.3).

### Weight observations and solve

Group `INV.OBSERVATION` results by campaign, mode, route, and condition before
calling `INV.OBS_VARIANCE`. Keep a stable `source_id` beside each `scan_index`.

| Variance call | Required input |
| --- | --- |
| Second raw-bin call | Fitted counts with one concentration profile |
| Pooled data | Positive variance floor for each condition, as a scalar, channel vector, or channels-by-scans matrix |

Weight the kernel and observation using the variances from `INV.OBS_VARIANCE`
before solving. Pass the returned final solve operator to `INV.POSTERIOR`.
Combine statistic values and propagated covariances with `INV.POST_MIX`.

Pass weighted kernels, observations, and grids to `INV.BAYESF` for scans of one
instrument mode. `INV.LOGDET` computes log determinants.
`INV.LAMBDA_XCHECK` supplies comparison scales.

### Group rows, stream blocks and draw per observation

`INV.KERNEL_1D` and `INV.KERNEL_2D` take an optional `opts` structure.

| Option | Effect |
| --- | --- |
| `row_groups` | Cell of bin index vectors. Each output row is the sum of the exposure-weighted bin rows of one group |
| `row_block_bins` | Bins per streamed block, which bounds the scan-response operator to the recent history |
| `coordinates` | `KERNEL_2D` and `INV.GRID_RULE`, `da_dm` (default) or `rho_dm` for a grid in effective density and mobility diameter |

`INV.KERNEL_2D` accepts one draw for all observations or a structure array with
one draw per observation. `charge_model`, `charge_e` and `diffusing_1` must be
equal in all elements.
The draw fields `aac_temperature_offset_k`, `aac_pressure_scale_1`,
`aac_transmission_scale_1`, `dma_sizing_scale_1`, `amplitude_scale_1` and
`cpc_diameter_scale_1` extend the flow and sizing multipliers.
`INV.KERNEL_2D` compares the AAC setpoint with the recorded speed only when a
speed is recorded.

`INV.GRID_RULE` takes a cell of observations and configurations and returns the
union of their supports. For a 2D grid, `info.mask` is a function of a full
grid that gives the cells inside the density bounds. `INV.GRID_CONVERGE` takes
`opts.mask`, `opts.coordinates` and a fixed `opts.comparison` vector.

### Fit an export in export space

`INV.PEAK_FIT` fits an MCC-off SMPS export through the reduction order of the
instrument software when `options.reduction_model` is given.

| Field | Content |
| --- | --- |
| `dead_time_factor_1` | Dead-time factor of each acquisition bin |
| `channel_map_1` | Channels by bins matrix of fractional bin splitting |
| `channel_factor_cm3_inv_per_count` | Channel factor that converts counts to the export units, without the export dilution |
| `count_variance_counts2` | Optional function of the fitted bin counts that returns the bin variances |

The model is E[y] = f D R C A x with f the campaign dilution ratio.
The channel covariance follows from the bin variances through the same chain.
The observation must carry `representation` equal to `export`, and
`options.raw_observation` supplies the kernel rows of the acquisition bins.

### Reuse a factorization

`INV.BAYESF` returns `factorization_1`. Pass it as `opts.factorization_1` in a later call with the
same weighted kernels, families and lengths to skip the factorizations. A kernel that
differs from the factored one is refused.

### Fit peaks and calculate moments

Pass scan observations and a resolved configuration to `INV.PEAK_FIT`.
For route A counts, supply the `INV.BAYESF` selection for the same scan as its check.
Pass distributions, their scan limits, and the same-scan `INV.PEAK_FIT` result
to `INV.MOMENTS`.

### Calibrate density and integrate mass

Pass mobility diameters and the resolved configuration to `INV.CALIB_K`.
Divide each measured effective density by the returned factor once.
`calibration.k_dm.curve` names the curve, `santovac_dos` or `peg_200`
([section 6 of the defaults](../config/main_inv/DEFAULTS.md#6-calibration-factor-kdm)).
It has no default, and the procedure file of a tandem run has to name it itself.
A diameter outside the range of the curve keeps its value and is flagged.
Pass the resolutions of the AAC and the DMA as a third argument to get the
uncertainty of `santovac_dos`, its relative SD and the coefficients of its five
parts. Five variables shared by all densities carry it into ratios and fits.
Pass a number distribution, its density relation, and the configuration to `INV.MASS`.

### Average groups and screen setpoints

Pass per-scan statistics or distributions and the resolved configuration to `INV.GROUP_AVG`.
Before a run, pass flows, temperature, and pressure to `INV.OP_RANGE` to screen setpoints.
Sheath flows outside the instrument range are refused.

### Re-process tandem sweeps

`INV.main_inv_tandem(config_path, opts)` turns the route A counts of whole
sweeps into effective density against mobility diameter. It reads the
sweeps of a campaign table (Campaign input below) or resolved synthetic
sweeps. The estimation of the variance coefficients from repeats is not
part of it yet.

```matlab
result = INV.main_inv_tandem('config/main_inv/main_inv_config.local.json', ...
    struct('Synthetic', input, 'OutputDir', 'results/inv_tandem'));
```

- The primary estimate is the indirect 2D inversion on a (da, dm) grid. Each
  mobility column gives the centroid of log da around its maximum, which
  `INV.RIDGE_DENSITY` converts to density. k(dm) is applied once and
  `INV.POWER_FIT` fits the mass-mobility power law.
- The direct variant inverts the same counts on a (rho, dm) grid. The paired
  stage maps the indirect solution onto that grid with `INV.TRANSFORM_2D` and
  reports the difference of the two variants from paired replicates on the
  kernels of the same outer draws, with the weights held at the fitted
  solutions. Parameter differences come from each variant's own fit on its
  supported columns, with the k(dm) part of the two fits in their SDs. The
  result states whether its variance is stable and lists every reason when
  it did not. The replicates are Poisson counts, so under within-bin excess
  terms of the variance model the intervals are `not evaluated`.
- Two per-setpoint checks can run beside the 2D variants when
  `tandem.variants` lists them (table below). Each gives one mobility
  diameter per scan, which `INV.RHO_EFF` turns into the density at the AAC
  setpoint. k(dm) is applied once, `INV.GROUP_AVG` averages the scans of a
  setpoint step and `INV.POWER_FIT` fits the steps of the sweep. The slope
  of the size distribution shifts the diameter read at a setpoint, and the
  checks take that shift off each point with its own uncertainty. Their rows
  go to the private file only, with `point_kind` `setpoint`, and each check
  reports its difference from the primary fit.
- Only ridge columns that the counts inform enter the power-law fit and the
  validation rows. The kernel is checked at the ridge itself, on a fixed
  lattice finer than the transfer function of one setpoint. Columns between
  the AAC extents of the setpoints stay as diagnostics in the private file.
- Outer draws of the kernel terms in `uncertainty.kernel_term_ranges`, the
  scan multipliers and the drift of each sweep are paired across the sweeps
  of a campaign and give the outer-draw covariance shared by those sweeps.
  The first block is a pilot, and the whole campaign doubles until the
  reported SDs, the run combination inside the campaign and the fit through
  its stacked ridge points settle, half of the draws against all.
- Rows and the covariance blocks of a sweep carry three statuses, each
  `converged` or `incomplete` with its reasons (the variant comparison
  also `not run` without the paired stage or `not evaluated`). A sweep
  whose campaign has no finite source trend has no drift term, and its
  `uncertainty_status` says so, as it does for a lambda evidence that was
  not integrated to its tolerance. `uncertainty_status` covers
  the ridge points, `combination_status` the run combination of the
  condition, and `variant_comparison_status` the paired comparison. A
  combination carries its own status and the comparison status of each of
  its sweeps.
- A ridge column is used when its centroid is clear of the grid edge, the
  counts inform it and it passes the necessary bound on the linearized
  covariance (in every lambda node, an SD of the centroid in log da or
  log rho no larger than half the extent of the ridge window). The other
  columns stay in the private file with their reason.
- The nominal solution of every sweep, with the prior family pooled over
  its campaign, gets a grid check on a refined and an extended grid. The
  check compares the fitted parameters and the ridge at the fixed diameters
  of `tandem.ridge.comparison_dm_nm`. A failed resolution check refines the
  grid of that sweep, up to `tandem.grid_refine_max` times, and every row
  carries the outcome in its `grid_check` column.
- The validation file leaves out the rows of a grid whose check failed or
  had no supported comparison. Rows of a run without the check stay in.
  Its `readiness` field says whether the file is ready and lists every
  reason when it is not, with the ids of the withheld rows.
- The sensitivity rows of `tandem.sensitivity_rows` rerun the nominal
  solution with one setting changed. The `prior_family` rows solve every
  other prior family with the weights of the reported solution and add the
  average over the families, each weighted by its share of the evidence of
  the sweep. A row whose ridge lacks or flags a used column of the result is
  not evaluated and names those diameters.
- `INV.COMBINE_RUNS` pools the sweeps of each condition with the refined
  interval of Jackson and Riley (2014).

| Stage | Content |
| --- | --- |
| `two2d` | Grid, kernel, weights, lambda nodes, ridge, fit, grid check and sensitivity rows of every sweep and variant, campaign by campaign, one checkpoint per sweep and one of its draws after each block |
| `one1d` | The 1D checks of `tandem.variants` per sweep, with the impactor cut mapped by the primary fit of `two2d`, one checkpoint per sweep. Skipped when no check is listed |
| `routeb` | Provisional route B gate per campaign over complete scans with an export, the route row and the fallback scans of incomplete records |
| `paired` | Variant difference from paired replicates on the kernels of the outer draws of `two2d`, checked by their digests |
| `combine` | Pooled log10 rho_ref and Dm per condition and variant |
| `write` | `inv_tandem_effective_density.mat`, the private file and its CSV twin, `run_record.json` |

| Check in `tandem.variants` | Mobility diameter of a scan | Interval terms |
| --- | --- | --- |
| `peak_fit_1d` | CMD of one latent lognormal population through the full 1D kernel (`INV.PEAK_FIT`) | Fit interval, repeat scatter of the step, setpoint shift, k(dm) |
| `full_kernel_1d` | Count median of the evidence-selected 1D inversion with the Tikhonov families (`INV.KERNEL_1D`, `INV.BAYESF`) | Posterior at the selected lambda, repeat scatter of the step, setpoint shift, k(dm) |

The checks do not repeat the outer kernel draws. They correct the shift of
a per-setpoint diameter by the slope of the size distribution to first order
only, where the 2D inversion resolves the AAC transfer width, and their
status names what that term assumed or could not test. Their rows
carry the status `incomplete, no outer kernel draws` and never enter the
validation file, the run combination or the
paired stage. `config/main_inv/DEFAULTS.md`, section 18, lists the rules
of the checks and what their intervals leave out.

Campaign input. Without `opts.Synthetic` the driver reads the campaign table
of `campaigns.table` and the records of `inputs.databases`.

```matlab
result = INV.main_inv_tandem('config/main_inv/main_inv_config.local.json', ...
    struct('VarianceModel', model, 'OutputDir', 'results/inv_tandem'));
```

- The table has one row per scan. The manifest of `inputs.campaign_manifest`
  names the table and holds its SHA-256 with those of the ledger and the
  schema (`inputs.campaign_ledger`, `inputs.campaign_schema`). Any mismatch
  stops the run.
- Sweeps come from the recorded sweep key, block, step order and
  disposition, never from the setpoint sequence. Conflicting identities, a
  scan key twice in the table, a sweep scan without a disposition and two
  sweeps of one day and condition that overlap in time stop the run.
- Every sweep scan with the disposition `member`, `member_workbook_only` or
  `revisit` enters the analysis set. A scan leaves it only with the
  disposition `excluded` or with reason X6 (no complete record and no MCC-off
  export). No other column selects a scan.
- A linked complete record gives a route A scan with live-time exposure,
  which needs `observation.dead_time_unit`. A scan without one falls back to
  its MCC-off export in `inputs.exports_dir` or leaves the analysis set with
  its reason.
- Rows with the disposition `bracket` are the SMPS-only scans around a
  sweep. Their bin rates, summed on weights common to the sweep, give its
  trend. The bracket scans of a sweep must have equal settings and a gas
  state within the bounds of `config/main_inv/DEFAULTS.md`, section 18. A
  sweep without a scan on both sides takes the trends of the other sweeps of
  its campaign as a prior.
- `opts.VarianceModel` carries the pooled variance coefficients, and a
  campaign run stops without it.
- The run record and the metadata list every input by file name and SHA-256
  and every row, bracket rows included, with its disposition, route, reason,
  selected state, the flags of its stand-ins and sources and the reasons of
  its campaign values.

| Column | Content |
| --- | --- |
| `tandem_run_key`, `block_key`, `step_order`, `disposition` | Sweep, step, its order and `member`, `member_workbook_only`, `revisit`, `excluded` or `bracket` |
| `condition_id`, `campaign_id`, `day`, `run_use` | Labels of the sweep, one value each per sweep |
| `scan_key`, `scan_number` | Scan identity |
| `aac_setpoint_nm`, `aac_sheath_flow_lpm`, `aac_aerosol_flow_lpm`, `counting_flow_lpm`, `cpc_detector_mode` | Campaign values of the scan, passed to its configuration with the row as their reason |
| `dilution_factor_ratio` | Total over software dilution of the scan. The ratio times the software dilution of the record or export goes to the observation as the total dilution |
| `link_result`, `db_file_sha256`, `db_record_id`, `raw_arrays_complete`, `route_a_eligible` | Record of the scan and whether it is complete |
| `export_file`, `export_sha256`, `export_mcc_on` | Export of the scan for the fallback |
| `bracketing_scan_keys` | JSON list of the bracket scans of the sweep, each named once |

A column `<name>_ledger_ids` beside a campaign value is added to its reason.
The stand-ins for values the instrument record does not hold are listed in
`config/main_inv/DEFAULTS.md`, section 18.

`opts.Stage` starts at a later stage from the checkpoints, `opts.RunKeys`
selects sweeps and `opts.Resume` reuses finished campaigns, the saved
draws of an interrupted one and the finished inversions of the 2D stage.
With `run.checkpoint` true, each inversion that builds its own kernel (the
nominal and family solutions, grid checks, refinements, outer draws, the
sensitivity rows without a prebuilt kernel and the initial solves of the
paired stage) is saved as one file under `checkpoints/solves` of the output
folder, named by the first 32 hexadecimal digits of the key. The key covers
the store binding (the dependency digest and the configuration digest of the
procedure), the setup, the draws, the variance model, the family, the mode
and the resolved configuration with paths reduced to their file names. Reuse
after moving folders therefore holds only where the configuration digest of
the procedure is unchanged as well. Each file carries a digest of its
content. A file that cannot be read, holds another key, was saved by another
MATLAB version or does not match its digest is solved again and overwritten.
A failed save stops the run. `metadata.solve_store` of the result counts the
inversions read back, computed and found unreadable, for these calls only.
A checkpoint is bound
to the code, the procedure, the resolved inputs and the draw plan, and one of
other inputs stops the run. `opts.GateRecord` passes the gate record of the
validation suite to the release check, and `opts.Release` asks for a
releasable run. The procedure file is
loaded without data and its digest goes to the release check. A scan
configuration whose certified sections differ from the procedure is listed in
the run record and blocks the release. The sample tubes and the charging
temperature follow the data set and are not compared. A tube entry may be limited to the scans of a sweep or to the scans before and after it, and with the tee length alone the two tubes between classifier and counter come, for each scan read from a database record, from its recorded tube length, which is taken as it stands. A synthetic run is
never releasable. `opts.Synthetic` carries resolved sweeps, each with its
scans, their route A observations and configurations, together with the
pooled variance coefficients. The fields are listed in the function help.
A scan with `route` B is the fallback of an incomplete record. It never enters
a 2D kernel and carries its export, and a scan with an export and a
`reduction_model` enters the route B gate. The gate is a provisional
diagnostic with one-population fits and Poisson counts, its validation is
pending, and a pass never permits fallback numbers.

### Peak-only pass

`INV.main_peak_tandem(config_path, opts)` gives one effective density per
scan from the peak of the raw counts, the estimate of Kiasadegh et al.
(2026, Sec. 3.3). It is a reference for the 2D result. Each scan is one
lognormal population seen through single and multiple charges together, with
the charge fractions, transfer function, losses and counting efficiency of
the 2D kernel.

```matlab
result = INV.main_peak_tandem('config/main_inv/main_inv_config.local.json', ...
    struct('OutputDir', 'results/inv_peak'));
```

| Option | Meaning |
| --- | --- |
| `RunKeys` | Sweep keys to process, all by default |
| `OutputDir` | Output folder, `outputs.root` by default |
| `Sweeps` | Resolved sweeps in the contract of `INV.main_inv_tandem`, in place of the campaign table. A supplied scan with neither a route A record nor a missing-record reason in its `exclusion` gets no row |

- Steps. The reader takes the campaign table without the bracket records, so
  no sweep trend is built, and lists a scan without a complete record with
  its reason instead of reading an export. Every logged scan of a sweep is
  an input and is judged on its raw counts. A scan excluded in the campaign
  table enters as well and carries that note in the `notes` column. Bins on
  the voltage ramp are grouped by `tandem.row_group_bins`, at their
  volume-weighted mean of ln V.
- Peak. One lognormal population in mobility diameter is fitted to all rows
  by the Poisson likelihood, through every charge of the recorded polarity.
  Its median, searched inside `grid.rho_bounds_kg_m3`, is the mobility
  diameter of the scan. A fit is refused when its information matrix, scaled
  to unit diagonal, is singular to working precision, and a refused fit or a
  scan without ramp bins or counts gives `not_converged`. A median less
  certain than its distance to the doubly charged position gets no value and
  the flag `flat_fit`. A second estimate by least squares of unweighted
  residuals is written beside it and never used.
- Charges. The charge law is `charging.model`. The uncertainty of the charge
  fractions is not included in the interval of the lognormal population.
- Two populations. A second fit with two populations is compared with the
  first by the Bayesian information criterion. Where it supports two
  (`populations_1` is 2) the row gains diameter, width, number share and
  density of both, a the one of larger number, and the charge position at
  which the smaller one could be a wrong charge fraction of the larger
  (section 18 of the defaults). The one-population values stay.
- Density. `INV.RHO_EFF` gives the density at the fitted diameter and the
  recorded aerodynamic setpoint, mass follows from it, and `INV.CALIB_K`
  gives the density after k(dm). Both are written. The AAC gas state is the
  DMA state of the same scan, listed in the `notes` column.
- Interval. The variance of ln dm of a scan is that of the Poisson fit,
  scaled by the dispersion when it exceeds one. A setpoint takes the larger
  of its repeat term and its mean fit variance over the scan count, with the
  Student t factor of `INV.GROUP_AVG`. `INV.POWER_FIT` fits the setpoints
  with the effective variance of section 18 of the defaults. The
  uncertainty of k(dm) is not in them, as explained below.
- Calibration columns. `dma_resolution_1` and `aac_resolution_1` are the sheath
  over the aerosol flow of each classifier. `k_sd_rel` is the relative SD of
  k(dm), and `k_part_level_1`, `k_part_slope_1`, `k_part_aac_1`,
  `k_part_dma_1` and `k_part_ends_1` are the coefficients of its five parts for
  `santovac_dos` without a configured uncertainty (section 6 of the defaults).
  The coefficients of a setpoint with several scans are an approximation, from
  scans that are each perturbed and then averaged as the density is, and its
  `notes` say so. `k_curve`, `k_enabled_1` and `k_uncertainty_mode`
  (`five_parts`, `single_value`, `data_file` or `none`) stand in every table.
- Files. Each sweep writes `<day>_<sweep name>_peak.csv` with one row per
  scan and one per setpoint (`row` is `scan` or `setpoint`). The run writes `inv_peak_fits.csv` with one
  power law per density, population (`one`, or `larger` for the population of
  larger number) and flag set, `inv_peak_doubtful.csv` with the scans
  that carry a quality flag and the flags as reasons, and
  `inv_peak_run.json` with the settings read, the input digests and the
  number of rows per flag. A
  power law has `converged` 0 and empty parameters when `INV.POWER_FIT`
  refuses the points or the slope iteration does not settle within 100
  steps, and `converged` empty when fewer than two setpoints leave no fit to
  try.

- Smooth curve. With `tandem.peak_curve` set to `smooth` the size of a scan is
  the highest point of a smooth distribution without an assumed form, from
  `INV.PEAK_CURVE`. The columns of width, number, dispersion and two
  populations stay empty, and a scan has no interval. A setpoint has the
  columns below. Use it with `charging.model` set to `soft_xray_fuchs`, which
  has every charge of the response at every size. A scan takes about 10 to
  40 s. Rules, values and their test stand in
  [Smooth curve of the peak-only pass](../config/main_inv/DEFAULTS.md#smooth-curve-of-the-peak-only-pass).

```json
"tandem": { "peak_curve": "smooth" },
"charging": { "model": "soft_xray_fuchs" }
```

| Columns with `smooth` | Meaning |
| --- | --- |
| `dm_lo_nm`, `dm_hi_nm`, `size_class` | Limits of the size of a setpoint and the class they come from |
| `claim_95_1`, `coverage_note` | One where the limits held in at least 95 percent of the test cases of every response by itself, and the responses for which they did and did not |
| `size_own_rel`, `size_part_..._rel`, `size_bias_rel` | Parts of the error of ln dm, the one of the setpoint alone, the four shared ones with their signs, and the mean error |
| `n_failed_1`, `n_empty_1` | Failed scans, including missing smooth results, and records explicitly marked `no_counts` |
| `omitted_seconds_1`, `omitted_counts_1` | Seconds of the ramp without a covered voltage history, and their counts |
| `strength_1`, `strength_index_1`, `optimality_1`, `last_channel_nm`, `two_charges_nm`, `tail_share_1` | Smoothing strength, its place in the list and the accuracy of the curve, the sizes of one and of two charges at the end of the ramp, and the share of counts there |

With `smooth` the power laws are unweighted lines through every setpoint with a
size, flagged ones too. `without_size` names
the others, and `n_without_size` counts them. A setpoint with only a limit
stays beside the fit and contributes no point to it. `scope`
is `sweep` or `condition`. Their intervals hold the scatter of
the points alone. The shared parts enter a derived quantity by one draw of each
variable for all setpoints, with ln dm moved by the sum of the parts and by
`size_bias_rel`, as in the example for k(dm) below.

Every scan keeps its row, and a flag is text in the `flags` column that
passes to its setpoint row. A scan with a flag and a size stays in the setpoint
means and is listed in the doubtful file for a second look. With `smooth` a
failed scan leaves its setpoint without a size. A missing smooth result is
`scan_failed` with its reason in `notes`, never an empty scan. The run record
counts these flags. A bracket failure keeps the measured observation with
`bracket_failed` and its reason. A failed database batch falls back to individual
records, retaining every successful read and every failed row.

| Flag | Meaning |
| --- | --- |
| `weak_scan` | Fewer than 500 counts on the ramp |
| `large_peak` | The diameter lies above 900 nm, where the result rests on the charge law |
| `clipped` | The diameter lies off the ramp, or the diameter or width sits at a limit of the search |
| `dispersion` | The Poisson deviance exceeds the chi-square quantile at `averaging.interval_level` |
| `not_converged` | The search did not converge, a fit was refused or the scan has no ramp bins or counts, the values stay empty |
| `flat_fit` | The counts do not locate a peak, the values stay empty |
| `below_counter_plateau` | The diameter lies below the join of the soot counting curve |
| `k_out_of_range` | The diameter lies outside the range of k(dm) |
| `no_record` | The scan has no complete raw record |
| `k_resolution_missing` | A classifier resolution is not recorded, so the uncertainty of k(dm) of the row is empty. The density stays, and so does its place in the power laws without flagged points |
| `single_scan` | The step holds one scan, its interval has no repeat term |
| `strength_at_end`, `highest_at_lower_end`, `highest_at_upper_end` | Smooth curve only. The best strength lies at an end of its list, or the highest point at an end of the cells, so there is no peak and the values stay empty |
| `no_counts` | Smooth curve only. The record holds no count at all, and the setpoint takes its other scans |
| `no_usable_counts`, `scan_failed` | Smooth curve only. The record has counts, but none on a second with a covered voltage history, or the scan stopped with the error in `notes`. The setpoint has no size |
| `bracket_failed` | Smooth curve only. The bracket check or reading failed. The observation and any size remain, with the reason in `notes` |
| `record_incomplete` | Smooth curve only. The campaign table calls the record incomplete. The scan keeps its counts and counts as an empty record, so the setpoint takes its other scans as one of few counts. It is no failure |

The pass ignores the AAC transfer function, the slope of the size
distribution across the setpoint, the impactor and the scan mixing beyond
the logged delay. `dlnrho_per_s` converts any delay question into a change
of density by one multiplication.

The intervals and power laws leave out the uncertainty of k(dm). They hold the
fit and repeat terms only, so they are narrower than intervals
that include it, and the run record names a configured uncertainty as not
applied. With the calibration columns a caller adds it, with one draw of the
five variables for all rows. `INV.CALIB_K` gives this uncertainty as systematic per campaign,
shared by every density of a campaign. Carried in full it would add its
variance to each setpoint interval and a covariance between the setpoints.
A single configured value is the same relative uncertainty at every diameter
inside the calibrated range, so in the power law of the densities after
k(dm) it would widen the SD of rho_ref and leave that of Dm unchanged.
Outside that range `INV.CALIB_K` doubles the value, and an uncertainty from
a calibration data file changes with diameter, so either can also widen the
SD of Dm.

#### Uncertainty of k(dm) in a derived quantity

The five variables of `santovac_dos` are common to all scans. One draw
perturbs every scan, the scans of a setpoint are averaged as their density is,
and the derived quantity is calculated from the averages. The example stops when
a scan with a size has no coefficients, since leaving it out would change the
average.

```matlab
names = {'k_part_level_1', 'k_part_slope_1', 'k_part_aac_1', ...
    'k_part_dma_1', 'k_part_ends_1'};
scan = result.rows(strcmp(result.rows.row, 'scan') & ...
    isfinite(result.rows.dm_nm), :);
empty = any(isnan(scan{:, names}), 2);
if any(empty)
    error(['%d scans have a size and no uncertainty of k(dm). See the flag ' ...
        'k_resolution_missing and the column k_uncertainty_mode.'], nnz(empty));
end
group = findgroups(scan.sweep_key, scan.step_key);   % scans of one setpoint
n = 20000;
z = [randn(2, n); 2*rand(3, n)-1];              % one set per draw, for all scans
e = max(scan{:, names}*z, -0.95);               % scans by draws, 1 + e kept positive
log_rho = log(scan.rho_kg_m3)-log(1+e);         % every scan perturbed
log_step = splitapply(@(v) mean(v, 1), log_rho, group);  % then averaged
log_dm = splitapply(@mean, log(scan.dm_nm), group);
b = [ones(size(log_dm)), log_dm]\log_step;      % power law of every draw
Dm_sd = std(3+b(2, :));
```

By hand, for a setpoint of two scans at 1000 and 1040 kg/m3 with first
coefficients of 0.040 and 0.050, a draw of z1 = 1 and the other variables at
zero gives 1000/1.040 = 961.54 and 1040/1.050 = 990.48. The setpoint moves from
sqrt(1000*1040) = 1019.80 to sqrt(961.54*990.48) = 975.90 kg/m3. For a 95
percent interval both normal rows of `z` are divided by one common
`sqrt(sum(randn(3, n).^2, 1)/3)`, as section 6 of the defaults describes. The
lower limit of 0.05 for 1 + e is numerical, and the number of values it changes
belongs beside the result.

## Validate the procedure

`QA.TEST_INV_COVERAGE` scores the procedure on synthetic scans. Each draw simulates
Poisson counts from a phantom on a finer grid than the one inverted, inverts them,
and checks whether the 95 percent intervals hold the true values. The rows cover
in-window statistics on smooth and structured phantoms, kernel error, grid and
kernel-draw convergence, noise bias, regularization accuracy, predictive checks,
above-window bounds, row grouping, the nuisance fit and the recorded scan clock,
once over the plug transit and once through the laminar column.
A row whose code is not available yet states its inputs and acceptance rule and
is reported as pending.

```matlab
QA.TEST_INV_COVERAGE                    % smoke subset, 3 draws
QA.TEST_INV_COVERAGE('short')           % every case, 10 draws
QA.TEST_INV_COVERAGE('manifest')        % required results of the gate
QA.TEST_INV_COVERAGE('full', 'Rows', {'structured_phantoms'}, ...
    'Output', 'gate_run.mat')           % release counts for one row
```

| Level | Draws per case | Use |
| --- | --- | --- |
| `smoke` | 3, first case of each row of the smoke subset | Package test run |
| `short` | 10 and a 20-draw confirmation, fewer for costly cases | Execution check of every case (about 20 minutes), statistical checks report insufficient evidence |
| `standard` | 30 and a 60-draw confirmation | Development |
| `full` | 200 and a 400-draw confirmation | Release gate |

At the `full` level a case passes with 180 of 200 draws covered. Otherwise 400
fresh draws follow and the case passes with 552 of the 600. The pooled proportion
of each row must lie between 0.90 and 0.99.
`config/main_inv/DEFAULTS.md` (section 17) gives the exact rules, their
operating characteristics and the files that enter the dependency digest.
`Rows` and `Cases` select part of the catalog, so a long run can be split over
several processes and each part saved with `Output`. A selected part is marked
partial and never releases on its own.

Each row reports a `status` next to `pass`. A statistic is scored, withheld for
a reason its case expects, or incomplete, and incomplete items block release.
Below `full`, statistical checks report insufficient evidence. Deterministic
checks fail at every level, and at `standard`, where the screen runs on every
draw, an unresolved test or a withholding without a declared reason is
incomplete with `pass` false. `Config` names the procedure file that every
case and rule row uses.

```matlab
r = INV.DIAGNOSE('release', run_record, cfg);
```

The call is true only for a run record whose gate record belongs to the same
dependency and configuration digest, holds every result of the manifest of the
installed catalog exactly once and has every applicable row passed. A shorter level, a partial
or incomplete record, a pending row or a changed file in the digest list gives
false and the reasons.

`INV.DIAGNOSE` also computes the per-scan checks, one name for each.
`INV.DIAGNOSE('all', inputs, cfg)` runs every check whose input is present. A
flag never changes a result or removes a scan.

| Check | What it tests |
| --- | --- |
| `lambda_grid_edge`, `lambda_width` | Evidence maximum inside the lambda grid and width of the lambda posterior |
| `global_predictive`, `draw_predictive` | Residual sum and replicated counts against a simulated reference |
| `residual_structure` | Runs and lag-one autocorrelation of the residuals |
| `lambda_crosscheck`, `family_sensitivity`, `grid_sensitivity` | Change of the statistics under other lambdas, prior families and grids |
| `active_bound_share` | Share of cells at the zero bound |
| `sampler_agreement` | Constrained sampler against the delta interval |
| `up_down`, `route_agreement`, `variant_agreement` | Agreement of scan directions, routes and 2D variants |
| `tail_parametric_vs_bound`, `aac_comparison` | Parametric tail against the bound, distance to the aerodynamic distribution |
| `nuisance_at_bound`, `impactor_range` | Nuisance parameters at a bound, impactor flow and D50 |
| `term_response`, `scan_profile_departure` | Each drawn term moves its statistic, scan against the repeat profile |

## Function reference

Each file is under `+INV/`. Function help gives the arguments and units.

### Import and observations

| File | Purpose |
| --- | --- |
| `READ_SMPS.m` | Labeled SMPS exports |
| `READ_SMPS_DB.m` | Raw SMPS database records and CSV imports |
| `READ_AAC.m` | SASS and AACS scans with recorded row conditions |
| `SELECT_SCANS.m` | Campaign scan selection, exclusions, and dilution records |
| `OBSERVATION.m` | Route-specific observations, dilution conversion and live-time exposure |
| `POOL_SCANS.m` | Repeat summaries on common diameter bins |

### Instrument physics

| File | Purpose |
| --- | --- |
| `GAS.m` | Gas viscosity, mean free path, and slip at recorded conditions |
| `DM_FROM_Z.m` | Diameter from electrical mobility and charge state |
| `AAC_SETPOINT.m` | Relaxation time and aerodynamic setpoint from AAC conditions |
| `RHO_EFF.m` | Effective density from aerodynamic and mobility diameters |
| `TFER_DMA.m` | Diffusing DMA transfer function at one voltage or a vector of voltages |
| `TFER_AAC.m` | AAC transfer function and transmission |
| `PENETRATION.m` | Tube and classifier penetration |
| `CPC_EFF.m` | Counting efficiency |
| `CHARGE_FRAC.m` | Bipolar charge fractions and adaptive charge tails |
| `CHARGE_FUCHS.m` | Limiting-sphere charge distribution at every size and charge |

### Grids and forward response

| File | Purpose |
| --- | --- |
| `@Grid/` | One- and two-dimensional grids and quadrature widths |
| `@PartialGrid/` | Grids with selected cells |
| `GRID_RULE.m` | Kernel support, impactor settings, and reporting bands |
| `GRID_CONVERGE.m` | Grid comparisons for statistics and intervals |
| `KERNEL_1D.m` | Raw SMPS forward kernel |
| `SCAN_RESPONSE.m` | Scan averaging, delay, and response checks |
| `KERNEL_2D.m` | Raw AAC-DMA forward kernel |
| `OBS_VARIANCE.m` | Repeat-mean variances and pooled noise coefficients |

### Solvers and covariance

| File | Purpose |
| --- | --- |
| `TIKHONOV.m` | Nonnegative regularized distributions and explicit solve stages |
| `TIKHONOV_LPR.m` | Difference penalties on full and partial grids |
| `LSQ.m` | Weighted least-squares solves, with the two-phase nonnegative solve and its two acceptance tests (`DEFAULTS.md` section 8) |
| `EXP_DIST.m` | Distributions with an exponential distance prior |
| `EXP_DIST_LPR.m` | Exponential distance covariance factors |
| `TWOMEY.m` | Multiplicative inversion cross-check |
| `TWOMARK.m` | Smoothed multiplicative inversion cross-check |
| `MARKOWSKI.m` | Three-point distribution smoothing |
| `MEAN_SQ_ERR.m` | Squared residual mean over nonzero observations |
| `POSTERIOR.m` | Conditional covariance and precision |
| `POST_MIX.m` | Weighted combinations of conditional moments |
| `DELTA_PROP.m` | Fixed-window statistic propagation |
| `TGIBBS.m` | Nonnegative Gaussian draws |
| `BAYESF.m` | Regularization evidence, scale probabilities, and pooled prior selection |
| `LOGDET.m` | Log determinants of matrices with positive determinants |
| `LAMBDA_XCHECK.m` | Regularization scales from three comparison criteria |

### Statistics and operating ranges

| File | Purpose |
| --- | --- |
| `PEAK_FIT.m` | Latent lognormal peak fitting |
| `PEAK_CURVE.m` | Smooth distribution of one scan and its highest point |
| `MOMENTS.m` | Scan-window moments and tail bounds |
| `STAT_RESPONSE.m` | Statistic response diagnostics |
| `DIAGNOSE.m` | Per-scan diagnostics and the release predicate |
| `RELEASE_GATE.m` | Gate arithmetic, dependency digest and gate record |
| `CALIB_K.m` | Density calibration factor, range flags, and source record |
| `MASS.m` | Mass concentration from number distributions |
| `GROUP_AVG.m` | Group means of per-scan results with Student t or day random-effects intervals |
| `RIDGE_DENSITY.m` | Ridge centroid per mobility column of a 2D solution, its density and covariance |
| `POWER_FIT.m` | Mass-mobility power law fitted to correlated ridge points |
| `TRANSFORM_2D.m` | Overlap operator between two 2D grids |
| `COMBINE_RUNS.m` | Pooled sweep parameters with shared factors and between-sweep covariance |
| `main_inv_tandem.m` | Tandem re-processing driver |
| `main_peak_tandem.m` | Peak-only pass, one density per scan from one population through all charges |
| `OP_RANGE.m` | DMA, AAC and tandem operating ranges at given flows |

Measurement methods are cited in the [README references](../README.md#references),
including references 13 through 16.

## Total mass concentration

`main_total_mass(config_path, aerodynamic, options)` computes mass from
the full tandem curves and direct number scans. A call without an output
saves `total_mass.mat` under `outputs.root` and displays both condition
totals. A call with an output returns the same result structure. Mass
concentrations use ug/m3 and particle means use kg.

`config_path` names a procedure configuration. The fields below supply
the recorded inputs.

| Field | Contents |
| --- | --- |
| `campaigns.table` and `inputs.campaign_manifest`, `inputs.campaign_ledger`, `inputs.campaign_schema` | Campaign scan identities and recorded settings |
| `inputs.databases` | Tandem instrument databases |
| `total_mass.tandem_inventory` | Expected scan identities |
| `total_mass.aerodynamic` | Entries with `condition_id`, `file` and `expected_scans` |
| `total_mass.mobility` | Direct mobility run specifications |
| `total_mass.uncertainty` | Uncertainty options, empty by default |

The optional `aerodynamic` argument supplies the direct AAC entries.
`options.Sweeps` supplies resolved sweeps in the peak driver contract.
`options.PeakResult` accepts a peak result computed with `Mass` true.
`options.Uncertainty` supplies the uncertainty options for the aerodynamic
totals. The peak stage writes full-curve means, conditional medians,
calibration sensitivities and tail comparisons to `inv_peak_mass.mat`.
Each conditional median is taken again from the saved curve. A row without a
curve keeps its saved median. `median_source` in `scans` says `curve` or
`saved`, and `n_saved_medians` counts the finite medians kept as saved.

Every scan has a mass row. A failed scan retains its identity and fixed
reason beside the healthy scan results. A scan without a complete record
takes its means from its export, flagged `export_route`, where the
procedure names `inputs.exports_dir`. `total_mass.export_efficiency`
selects its counter efficiency, `replaced` (default) for `CPC_EFF` where
the software efficiency array is named, `printed` for the array of the
instrument software, see DEFAULTS.md section 19. A repeat without a mean stays listed
and its setpoint takes the mean of the repeats that have one, counted in
`n_repeats` beside `n_missing`. Under `mean_mass` a setpoint without any mean
leaves the condition total open. `size_power_law` takes the sizes and widths
of the setpoints instead. A direct scan of the selected day without a readable
spectrum leaves the total open under either relation. Configuration
and calculation errors stop with their messages. An unreadable AAC block
retains its recorded scan index and the diameters and densities without the
instrument correction that could be parsed. Without a column header there are
none. It does not enter the total. A malformed row retains the raw rows,
the bad row index and every later measured row in the same block. Returned
and saved totals carry `bad_rows` and `row_indices`. A missing diameter or
value occupies its recorded row with NaN.
A missing, zero or noninteger AAC index carries `invalid_scan_index`.
Readable rows remain beside `scan_index_text` in returned and saved totals.
Export results carry numerical results,
identities and fixed reasons without configurations or input locations.

The full conditional curve enters the particle mean with 1/K at each
mobility size. Repeats are averaged arithmetically in mass. An equal-weight
line fits ln(mean mass/kg) against ln(da/100 nm) over every setpoint.
Every direct scan is integrated on its own diameter grid. The total is
the arithmetic mean of those integrals. The union grid preserves each
scan's quadrature weights.

The low total uses four direct scans from 8 February 2025 and dilution 20.
The high total uses four from 6 February 2025 and dilution 4. Tandem totals
use July and August 2024 and February 2025 from 6 February onward.
Other dates remain in the result with membership flags. Expected setpoint
counts are 51 low and 45 high. Flags, instrument ranges and peaks above
the scan do not remove measured values.
Membership uses each scan's recorded day. A missing day retains the scan
with `record_day_unresolved` and leaves the relation incomplete. Each
repeat mean reports `n_repeats` and `n_missing_days`.
A repeat mean spanning eligible dates has `day_resolved_1` false. Its
nominal mean remains available and its day covariance remains unknown.

The quadratic relation, weaker and stronger smoothing, free curve ends
and a mean restricted to the scan top give sensitivity comparisons.
The nominal mean includes all curve cells. `above_top_mass_share`
reports its mass fraction above the recorded top.

### Uncertainty

`FitCovariance` accepts `independent`, `sweep`, `day` or a supplied
symmetric positive semidefinite 2 by 2 parameter covariance. No choice is
selected by default. Day clusters combine scores from every sweep on a
day. A cluster covariance needs at least two clusters. Empty, blank or
missing labels inside a supplied day list give `record_day_unresolved`
and leave day covariance unknown. They do not form a cluster.

`FormScale` and `TailScale` multiply the form shift and largest absolute
tail shift. Alternatively, `FormDistribution` and `TailDistribution`
accept `rectangular`, `two_point` or `interval_uniform`.
`CorrelationModel` accepts `independent`, `form_tail_shared` or
`form_tail_opposed`. A supplied `PartCorrelation` replaces that model
with a 4 by 4 correlation matrix in fit, form, calibration, tail order.
No discrepancy law, scale or correlation model is selected by default.

Direct-scan integrals supply the Type A number contribution
`u_number_ugm3 = std(scan_mass_ugm3)/sqrt(n)`, with n - 1 degrees of
freedom, following JCGM 100 (2008), section 4.2. This calculation assumes
independent repeated direct scans and independence from the tandem
relation budget. One scan leaves this contribution unknown. Direct
`INV.MASS` calls supply `NumberStandardUncertainty` in ug/m3.
A complete uncertainty requires the number, fit, form, calibration and
tail parts and their specified correlation model. Uncovered count
histories leave the total uncertainty unavailable.

A supplied calibration parameter covariance retains all three shared
coordinates. Linear propagation maps its symmetric square root through
the nominal curve Jacobian, then through repeat means, relation fits and
mass integrals. The relative sensitivity doubles outside the calibrated
range. Mobility refit derivatives use central differences of the local
exponential sensitivity model. Marginal diameter uncertainties remain
available as diagnostics.

`combination_options` reports every named conditional case for the
independent, sweep, day and supplied fit covariances. An unavailable
covariance leaves its cases unknown. `mass_ugm3` always retains the
nominal integral. An asymmetric discrepancy law shifts
`reported_mass_ugm3` and reports `mean_shift_ugm3`.
The [default settings](../config/main_inv/DEFAULTS.md#19-total-mass-concentration)
give the formulas and citations.

### Mobility runs

Each raw run names `key`, `condition_id`, local `day`, `record_ids`,
`sweep_keys` and `dilution`. Optional `database` overrides
`inputs.database`. Optional `expected_scans` counts missing record slots.
With empty `record_ids`, `export_file` supplies starts through
`READ_SMPS`. Exact database timestamp matching uses `campaigns.time_zone`.
Missing and ambiguous matches retain flagged rows.
Database indexing retains failed records individually. Healthy records
remain available for timestamp matching when another record fails.

The inverse relation is ln(dm/nm) = a + q ln(da/100 nm), fitted to arithmetic
repeat means of the full-curve conditional number medians in `sweep_keys`.
A repeat without a median stays in `selection` with `in_fit_1` false and the
flag `median_unavailable`, and is counted in `n_missing`. The day of its
setpoint comes from the repeats that have a median.
`OBSERVATION`, `GRID_RULE` and `PEAK_FIT` reduce each raw scan.
The campaign and direct mobility routes share `prepare_scan`. It reads
the impactor nozzle from the device record, uses aerosol flow for missing
impactor flow and supplies the missing gas, excess-flow and neutralizer
state from the same record. Recorded state values remain in place.
Counts and timestamps stay in the scan and leave its configuration values.
With a raw database scan, `[obs, cfg] = INV.OBSERVATION(scan, config_path)`
returns the prepared direct mobility observation and its resolved settings.
Dilution enters the observation once. Every full fitted distribution
enters the mass integral. All scan slots remain in the output. Each
record's local date controls membership in the run mean. July and August
2024 and February 2025 from 6 February onward are eligible. Other dates
carry `outside_total_days`, counts and original bin indices. The inverse
law applies the same rule to each recorded scan day before repeat means
and fitting. Observations carry `recorded_day` from the reader timestamp
into the tandem mass rows. A supplied mass row uses `recorded_day` too.
A missing record day prevents admission to the inverse fit. A sweep label
does not supply a missing record day. The relation's `selection` retains
every named record and membership.

`counts` and `record_bins` retain the complete measured count array.
`used_counts` and `used_record_bins` identify the fitted bins.
`uncovered_counts` and `uncovered_record_bins` retain the omitted history.
An invalid record flag retains the parsed counts and its fixed reason.
The campaign route retains readable counts in the observation when a
record fails. Its tandem mass row keeps `counts`, `record_bins` and
`record_counts` without assigning a mass to an unusable observation.
A record the campaign table calls incomplete keeps its readable counts
with `record_incomplete` and is not counted as a failed scan. Where its
export is used instead, the mass row holds the export alone, without the
counts of the record.
Provisional dead time or uncovered bins prevent uncertainty completion.

An optional `uncertainty` structure on each run supplies `FitCovariance`
and the discrepancy options above. `FormShiftUgM3` supplies the signed
change from a specified alternative inverse relation. `TailShiftUgM3`
supplies signed changes from specified alternative tail calculations.
Both use ug/m3 and remain unknown when absent. These comparisons describe
the run mean. The raw run uses the scatter of its scan integrals for its
number contribution and propagates shared relation and calibration
sensitivities after averaging. Central differences repeat support selection,
the count fit and mass quadrature for each inverse-law coefficient and
each shared calibration component. Two step sizes give a numerical
sensitivity check. The linear budget follows JCGM 100 (2008), section 5.

Optional `propagation_draws` on a raw run supplies joint input draws for
JCGM 101 (2008), sections 6 and 7. Each row contains a, q and one
standardized coordinate per calibration component, in the order of
`calibration_sensitivity_ugm3`. These coordinates have unit variance under
the assigned input law. With a parameter covariance, each draw evaluates
the calibration curve at the nominal parameter vector plus its symmetric
covariance square root times the drawn coordinates. The mass multiplier
is the nominal factor divided by that drawn factor. The same drawn
coordinates apply at every diameter. Outside the calibrated range the shift
of the parameter vector is doubled, as in the linear sensitivity.
With component or configured relative uncertainty, the drawn factor is
the nominal factor times one plus the standardized component sum.
Nonpositive or nonfinite drawn factors are refused. Every draw repeats
support selection, the count fit and the integral. The same draw row is
shared across records before their masses
are averaged. No input probability law is inferred from a covariance.
`propagation.linear` retains the linear budget and
`propagation.monte_carlo` retains the sampled mean and joint relation and
calibration uncertainty. Three optional final columns supply joint draws
of number, form and tail mass displacements in ug/m3 for the run mean.
With these columns the sampled result includes `u_total_ugm3`. Without
them it reports only relation and calibration uncertainty. When draws
are supplied, the unselected total remains NaN and both
results stay available. Missing input laws, numerical sensitivity checks
or measurement coverage prevent a complete uncertainty budget.

Each `options.Mobility` entry supplies a reduced `grid`,
`states_cm3_inv`, `dilution`, `day`, `condition_id`, `resolution`,
`window_nm` and `relation`. The relation has form `mobility_inverse`,
`a`, `q`, `temperature_k`, `pressure_pa` and `calibrated_1` false.
Optional `relation.covariance` describes a and q and requires
`covariance_includes_calibration_1` false. Optional `covariance_cm6`
describes the reduced number state before dilution. A supplied
`uncertainty.NumberStandardUncertainty` instead describes the final
diluted mass integral. Missing parts leave the budget incomplete.

### Direct mass calls

For a conditional particle mean use
`INV.MASS(grid, curve, relation, cfg, options)` with relation form
`conditional`, `da_nm`, `temperature_k`, `pressure_pa` and
`calibrated_1` false. Supply `options.resolution` as [AAC, DMA].

For an aerodynamic total, relation form `setpoint_mean` takes `points`
with `da_nm`, `mean_mass_kg`, `calibration_sensitivity_kg`,
`alternative_mass_kg`, `sweep` and, for day covariance, `day`.
All sensitivities use the same shared calibration columns.

`InputForm` accepts `dN_dlog10d` or `bin_number` for fixed particle
relations. The state covariance follows the same representation.
`Lognormal` with `N_cm3`, `dg_nm` and `gsd` adds a closed-form
comparison for a calibrated power law or disabled calibration.
`INV.HATCH_CHOATE` supplies that lognormal moment. A size-dependent
calibration stays inside the integral.

`INV.MASS_FIT(x, y, sweep, day, choice)` fits logarithmic coordinates
with independent, sweep, day or supplied covariance.
`INV.MASS_UNCERTAINTY(result, options)` combines the mass uncertainty
terms under the supplied laws. Both functions serve `MASS` and the
raw mobility calculations in `main_total_mass`.

`INV.DIAGNOSE('data_failure', input)` takes `error`, `stage` and
`scan_key`. The shared `failure_detail` function retains known data
failures with fixed reasons and rethrows other errors. The returned
diagnostic omits the caught message.

`QA.TEST_INV_TOTAL_MASS`, `QA.TEST_INV_TOTAL_MASS_INPUTS` and the mass
driver case of `QA.TEST_INV_TANDEM` check the arithmetic, uncertainty
combinations, scan retention and driver paths using synthetic inputs.
The raw mobility case checks recorded impactor inputs, unchanged counts,
campaign observation equality and a finite mass through the driver.
