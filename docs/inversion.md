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

Select charge models with `opts.Model` in `INV.CHARGE_FRAC` calls.
Published charge-model coefficients are in `config/instruments/charging.json`.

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
Pass a number distribution, its density relation, and the configuration to `INV.MASS`.

### Average groups and screen setpoints

Pass per-scan statistics or distributions and the resolved configuration to `INV.GROUP_AVG`.
Before a run, pass flows, temperature, and pressure to `INV.OP_RANGE` to screen setpoints.
Sheath flows outside the instrument range are refused.

## Validate the procedure

`QA.TEST_INV_COVERAGE` scores the procedure on synthetic scans. Each draw simulates
Poisson counts from a phantom on a finer grid than the one inverted, inverts them,
and checks whether the 95 percent intervals hold the true values. The rows cover
in-window statistics on smooth and structured phantoms, kernel error, grid and
kernel-draw convergence, noise bias, regularization accuracy, predictive checks,
above-window bounds, row grouping and the nuisance fit. A row whose code is not
available yet states its inputs and acceptance rule and is reported as pending.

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
| `TFER_DMA.m` | Diffusing DMA transfer function |
| `TFER_AAC.m` | AAC transfer function and transmission |
| `PENETRATION.m` | Tube and classifier penetration |
| `CPC_EFF.m` | Counting efficiency |
| `CHARGE_FRAC.m` | Bipolar charge fractions and adaptive charge tails |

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
| `LSQ.m` | Weighted least-squares solves |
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
| `MOMENTS.m` | Scan-window moments and tail bounds |
| `STAT_RESPONSE.m` | Statistic response diagnostics |
| `DIAGNOSE.m` | Per-scan diagnostics and the release predicate |
| `RELEASE_GATE.m` | Gate arithmetic, dependency digest and gate record |
| `CALIB_K.m` | Density calibration factor, range flags, and source record |
| `MASS.m` | Mass concentration from number distributions |
| `GROUP_AVG.m` | Group means of per-scan results with Student t or day random-effects intervals |
| `OP_RANGE.m` | DMA, AAC and tandem operating ranges at given flows |

Measurement methods are cited in the [README references](../README.md#references),
including references 13 through 16.
