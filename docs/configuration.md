# Configuration

Task JSON files select inputs, physical settings, analysis, and figure exports.
Create local files with the [setup commands](getting_started.md#local-configuration).

[Back to README](../README.md)

## Configuration files

| Folder | Example or role |
| --- | --- |
| `config/main_ld1/` | `main_ld1_config.example.json` for aggregate-library generation |
| `config/main_scale/` | `main_scale_config.example.json` for correlation-based calibration |
| `config/main_scatter/` | `main_scatter_config.example.json` for distribution-based calibration |
| `config/main_ld2/` | `main_ld2_from_main_scale_config.example.json` and `main_ld2_from_main_scatter_config.example.json` |
| `config/main_tem_analysis/` | `main_tem_analysis_config.example.json` for measurements, analysis, and figures |
| `config/main_valid/` | `main_valid_config.example.json` for inputs, condition mappings, and exports |
| `config/main_inv/` | `main_inv_config.example.json` for inversion settings |
| `config/profiles/` | Model profiles and dictionary |
| `config/sources/` | Dataset registry and dictionary |
| `config/instruments/` | Instrument constants, charge models, and dictionary |

Task examples and `UTILS.LOAD_MAIN_*_CONFIG` define the task settings.

| Dictionary | Scope |
| --- | --- |
| [`config/profiles/profile.keys.json`](../config/profiles/profile.keys.json) | Model choices, constants, stage sections, units, and aliases |
| [`config/sources/sources.keys.json`](../config/sources/sources.keys.json) | Registered dataset fields and local `where` selection |
| [`config/main_inv/main_inv.keys.json`](../config/main_inv/main_inv.keys.json) | INV defaults, units, and input reading rules |
| [`config/main_scale/main_scale.keys.json`](../config/main_scale/main_scale.keys.json) | Scale inputs, units, and reading rules |
| [`config/main_scatter/main_scatter.keys.json`](../config/main_scatter/main_scatter.keys.json) | Scatter inputs, units, and reading rules |
| [`config/main_ld1/main_ld1.keys.json`](../config/main_ld1/main_ld1.keys.json) | LD1 inputs, units, and reading rules |
| [`config/main_ld2/main_ld2.keys.json`](../config/main_ld2/main_ld2.keys.json) | LD2 inputs, units, and reading rules |
| [`config/main_valid/main_valid.keys.json`](../config/main_valid/main_valid.keys.json) | Validation inputs, units, and reading rules |
| [`config/main_tem_analysis/main_tem_analysis.keys.json`](../config/main_tem_analysis/main_tem_analysis.keys.json) | TEM analysis inputs, units, and reading rules |
| [`config/instruments/instruments.keys.json`](../config/instruments/instruments.keys.json) | Instrument and charging registry fields |

`config/profiles/DEFAULTS.md` gives the reasoning and sources for profile defaults.
`config/main_inv/DEFAULTS.md` does the same for inversion defaults.
A `main_inv.keys.json` row with status `retired` names a key that is no longer read. A
configuration that sets it, even to null, is refused with the key in `replaced_by`.
Published charge-model coefficients are in `config/instruments/charging.json`.

The [setup guide](getting_started.md#configuration-selection) lists environment
selectors, precedence, and local filenames. Its [inheritance rules](getting_started.md#configuration-inheritance)
cover `extends`, ID merges, registry overlays, and strict reading.

## LD1 and LD2 settings

| Setting | Purpose |
| --- | --- |
| LD1 `results.root`, `results.library_file` | Library destination |
| LD2 `dataset.file`, `dataset.variable` | Matching calibration product and `pars_out` |
| LD2 `simulation.r_n_agg` | Requested saved aggregate fractions |
| `transport.fluid` | Gas temperature and pressure |
| `transport.fluid_options` | Gas-property model |
| `transport.mobility_options` | Mobility, slip, projection, and time stepping |
| `transport.velocity_options` | Initial velocity sampler |
| `transport.diagnostics_options` | Knudsen diagnostics |
| `simulation.rng_seed` | Random seed |

Select the LD2 branch explicitly. The [model-profile instructions](getting_started.md#model-profiles)
explain how task options interact with `current` and `article1_7658971`.
The [transport guide](transport_models.md) gives the equations and saved fields.

## Scale and scatter settings

| Setting | Purpose |
| --- | --- |
| `dataset.file` | LD1 library |
| `dataset.variable` | `pp0` |
| `distribution`, `correlation` | Target sizes and size relations |
| `sampling`, `projection` | Library sampling and projected-area calculation |
| Scatter `options.opt_scale` | `bivariate`, `sequential`, or `ideal` |
| Scatter `options.rng_seed` | Random seed |

Calibration diameters in the configurations use nanometers. Particle products
use meters. Output filenames are fixed by the scripts, as listed in
[first runs](getting_started.md#ld1-and-calibration).

## TEM inputs and figures

TEM style uses `plots` and `entries[].style`. Entry folders, aggregate files,
CSV patterns, and aggregate IDs select the measured inputs.
The [TEM data instructions](getting_started.md#tem-analysis) give the fields and units.

| Setting | Control |
| --- | --- |
| `plots.figures.<figure_id>` | Enabled state, ordered `condition_ids`, axes, layout, legend, and figure options |
| `entries[].style` | Markers, condition colors, and box colors |
| `entries[].style.stack_colors` | Independent colors for subaggregate count and collapsed-subaggregate frequencies |
| `plots.frequency_bins` | Frequency boundaries and their inclusivity |
| `plots.axes` | Shared axes, labels, label offsets, and tick rotation |
| `plots.font` | Fonts |
| `plots.boxplot` | Boxes |
| `plots.export`, `plots.pdf`, `plots.png`, `plots.png_resolution` | Scalar export controls |
| `plots.format`, `plots.resolution` | Defaults for format and resolution when specific export fields are absent |

Add an entry and its ID to the required figure lists to include another condition.
The example uses blue shades for low agglomeration and orange for high agglomeration.
Its condition labels are horizontal and multiline.

An entry without `style` or `plot.color` takes its colors from `entry_type`. Letter case is ignored.

| Condition | Accepted `entry_type` | Also accepted |
| --- | --- | --- |
| Low agglomeration | `low_agglomeration`, `low_agglom` | `lal` |
| High agglomeration | `high_agglomeration`, `high_agglom` | `ex_agglomeration`, `exaglom` |
| Moderate flocculation | `moderate_flocculation`, `mod_floc` | `moderate_collapse`, `moderate_agglomeration`, `mod_collapse`, `hal` |
| Extreme flocculation | `extreme_flocculation`, `ex_floc` | `extreme_collapse`, `extra_collapse`, `ex_collapse`, `excolaps` |

### TEM figure set

| Figure | Content |
| --- | --- |
| Manual correlation | Primary-particle diameter against projected-area diameter |
| Primary distributions | Two Appendix variants |
| Aggregate metrics | Morphology distributions |
| Mirrored exact-count distribution | Lollipop plot for two conditions with a condition legend and independent major/minor grids |
| Stacked frequencies | Separate subaggregate-count and collapsed-subaggregate figures |
| Subaggregate-category correlation | Size relation by subaggregate category |

Figures are built off-screen at configured dimensions before export to preserve
their aspect ratios. Figures go to `results/main_tem_analysis/`.

## Validation settings and figures

Validation reads the configured LD2, TEM, and effective-density sources.
Each enabled condition maps LD2 fractions, a TEM entry ID, and a density condition ID.
The example uses fraction 1 for low agglomeration and 0.1 plus 0.05 for high agglomeration.
The density condition IDs `moderate_collapse` and `extensive_collapse` hold moderate
flocculation and extreme flocculation. `conditions[].label` sets the displayed name.
Labels found in the grouped density file are copied unchanged into the column
`condition_label` of the density table and are not displayed.

| Setting | Control |
| --- | --- |
| `fits` | Bayesian degree, credible level, posterior draws, and priors |
| `references` | Reference relations |
| `outputs` | Exports |
| `figures.legend` | Location, columns, orientation, border, and interpreter |
| `figures.font.legend_size` | Legend text size |
| `figures.axis_line_width` | Frame and tick-line weight |
| `figures.axes` | Label offsets and tick rotation |
| `conditions[].style.experimental_*` | Measurement edge and face colors, sizes, and outline widths independently of simulation color |

Example marker faces are `none`. Empty axis limits select automatic limits.
TEM `entries[].style` and validation `conditions[].style` set condition styles independently.

## Figure export settings

| Setting | Example value |
| --- | --- |
| Font weight | Normal |
| Axis text | 13 points |
| Axis labels | 18 points |
| Legends | 15 points |
| PDF | Vector |
| PNG | 600 dpi, rendered from the PDF |

PDF-rendered PNGs share the PDF fonts and geometry. Both tasks expose axis-label
offsets and tick rotation. TEM uses `plots.png_source` and validation uses
`outputs.png_source`. The `"pdf"` choice requires `pdftocairo`. The `"figure"`
choice uses direct raster rendering.

## Inversion settings

Each `total_mass.aerodynamic` entry accepts an optional `recorded_day` in
`yyyy-MM-dd` form, such as `"2025-02-08"`. This configured day sets `day`
for every scan of that export. An absent or empty value uses the header date.
The output keeps the header day as `recorded_header_date` and adds
`aac_header_date_mismatch` to `flags` when the configured day differs.
File names do not supply dates. Every scan and its measured values remain
in `result.aerodynamic`, including scans outside the total's selected day.
A block that cannot be read in full keeps its row with the diameters and the
densities without the instrument correction that could be parsed, none without
a column header. It leaves the total open unless its day is outside the
selected one.

AAC exports may use tabs or commas, with CRLF, LF or CR line ends and an
optional byte-order mark. Each repeated header applies to its own scan.

`campaigns.calibrated_flows` defaults to `[]`. Set it to
`["dma_aerosol_flow_lpm", "dma_sheath_flow_lpm"]`, or name either flow alone,
when the campaign table contains measurements from a flow calibrator.
`UTILS.LOAD_MAIN_INV_CONFIG` selects these values before instrument values.
A missing calibrator value leaves the instrument value in use. Both input
routes update the closed-loop excess-flow stand-in and the impactor-flow
stand-in through the same helper. Separately recorded flows keep their values.
The empty option leaves source selection and observations unchanged.

Each campaign scan retains the selected flows in L/min and their sources
under `state` in `campaign_input.scans` of `run_record.json`, or `input.scans`
of `inv_peak_run.json`. The fields `dma_aerosol_flow_lpm_source` and
`dma_sheath_flow_lpm_source` distinguish `calibrator` and `instrument_record`.
Fallbacks retain `campaign` or `config`. Unresolved scans retain null flows
and source `unavailable`. See [Configuration, inputs and outputs](../config/main_inv/DEFAULTS.md#1-configuration-inputs-and-outputs).

| Key | Rule | Purpose |
| --- | --- | --- |
| `inputs.record_ids` | Campaign | Database record ids to read, empty for all |
| `campaigns.calibrated_flows` | Campaign | Flows of the mobility classifier (`dma_aerosol_flow_lpm`, `dma_sheath_flow_lpm`) that take the campaign value, measured with a flow calibrator, in place of the instrument record. Empty by default |
| `campaigns.table`, `inputs.campaign_manifest`, `inputs.campaign_ledger`, `inputs.campaign_schema` | Campaign | Campaign table of a tandem run with its manifest, ledger and schema, each checked by SHA-256 |
| `inputs.databases`, `inputs.exports_dir` | Campaign | Instrument databases, matched by SHA-256 to the table, and the folder of the exports of scans without a complete record |
| `observation.dead_time_unit` | Campaign | `unknown` keeps the nominal bin exposure, `microsecond` sets the live time to the bin time less the dead time |
| `scan.cpc_detector_mode` | Campaign, data, configuration | Counter detector mode text, from the database run header when it holds one |
| `scan.aerosol_material_class` | Campaign, data, configuration | Material class of the aerosol, `low_organic_carbon_soot` for the `soot_fit` curve |
| `cpc.efficiency_model` | Configuration | `unity`, `soot_fit` or `table` |
| `cpc.efficiency_file`, `cpc.efficiency_file_sha256` | Configuration | Table file with two columns, `diameter_nm` and `efficiency`, and its digest, read by `table` only |
| `cpc.internal_equivalent_length_m` | Configuration | Equivalent tube length of the losses inside the counter, required by `soot_fit` on measured data |
| `cpc.unity_bound_max_deficit`, `cpc.unity_bound_citation` | Configuration | Deficit bound and its source, read by `unity` and `soot_fit` |
| `cpc.deficit_profile`, `cpc.deficit_ramp_top_nm` | Configuration | Size-dependent deficit, `none`, `rising_above_join` or `falling_from_join`, and the diameter where the ramp ends |
| `cpc.operating_temperature_range_deg_c`, `cpc.operating_pressure_range_kpa` | Configuration | Ambient range of the counter, checked on measured data by `soot_fit` |
| `cpc.soot_fit.citation`, `cpc.soot_fit.material_condition`, `cpc.soot_fit.join_tolerance_1` | Configuration | Source text, required material class and the largest lift of the curve below the join |
| `cpc.soot_fit.mode_sets` | Configuration | List with one entry per detector mode. Fields are `detector_mode`, `eq1_b_1`, `eq1_d1_nm`, `eq1_d2_nm`, `reference_seed_d50_nm`, `sibling_seed_d50_nm`, `diameter_scale_min_1`, `diameter_scale_mode_1`, `diameter_scale_max_1` and `join_diameter_nm` |
| `observation.route_b_software_efficiency_file`, `observation.route_b_software_efficiency_file_sha256` | Campaign | Software counter efficiency array of a route B export and its digest, required under `soot_fit` except for an export read for its masses alone |
| `total_mass.aac_spectrum` | Configuration | Column of the direct AAC export, `corrected` (default) with the classifier correction of the instrument or `uncorrected` |
| `total_mass.relation` | Configuration | Particle mass against aerodynamic diameter, `mean_mass` (default) or `size_power_law` |
| `total_mass.export_efficiency` | Configuration | Counter efficiency of the mass of an export, `replaced` (default) for `CPC_EFF` or `printed` for the array of the instrument software |
| `dma_scan.model` | Configuration | Voltage that classifies a time bin of a database scan, `laminar_lag_average` (average over the laminar window 2 c t_f, default), `plug_transit_average` (average over the column transit) or `static` (commanded voltage). The last two are diagnostics |
| `dma_scan.area_correction` | Configuration | Under `laminar_lag_average`, true multiplies each classifier-exit source cell by the up-scan area factor, over the recorded command, of the mobility it classifies, the interior factor inside the ramp and one for a mobility transmitted only within a constant-voltage hold past its transient (Collins et al. 2004, Eq. 9). Off by default |
| `dma_scan.prehistory` | Configuration | `mask` leaves out the bins whose response reaches before the count array, at every kernel draw of the declared envelope |
| `dma_scan.uncovered_response_max_1` | Configuration | Largest share of the response of a bin that may lie before the covered voltage history (1e-8), a numerical omission budget in [0, 1) |
| `dma_scan.split_length_cm`, `dma_scan.tee_length_cm`, `dma_scan.split_bore_cm` | Campaign configuration | Tube before the tee of the make-up flow (cm), at the classifier aerosol flow, tube after it (cm), at the counter inlet flow, and their bore (cm). With both lengths they sum to the recorded tube length. With the tee length alone the tube before the tee is the recorded tube length of each scan less the tee length. With the tee length alone the recorded length is taken as it stands. With both lengths empty the recorded delay is used as it is |
| `penetration.tubes` | Campaign configuration | Sampling lines outside the instruments. Fields are `id`, `length_m`, `bore_mm`, `flow_lpm`, and optionally `scan_kind` (`sweep` or `bracket`, absent for both) and `description`. With `dma_scan.tee_length_cm` alone a campaign run adds `dma_to_tee` and `tee_to_counter` to each scan read from a database record, from its recorded tube length |
| `calibration.k_dm.enabled`, `calibration.k_dm.curve` | Configuration | Factor that divides each measured effective density. `santovac_dos` is the mean of four studies of Santovac and DOS droplets, `peg_200` the PEG-200 curve, which alone reads the other curve keys of `calibration.k_dm`. The curve has no default, and the procedure file of a tandem run names it itself, beside any `extends`. With `enabled` false no factor is applied |
| `calibration.k_dm.uncertainty` | Campaign configuration | Relative one-sigma uncertainty of the factor, shared by a campaign and required by `INV.main_inv_tandem`. Left empty, `santovac_dos` has its own uncertainty in five parts, which `INV.main_peak_tandem` writes per row |
| `tandem.row_group_bins`, `tandem.row_block_bins` | Configuration | Acquisition bins per analysis row (5) and per streamed kernel block (1000) |
| `tandem.peak_curve` | Configuration | Curve from which `INV.main_peak_tandem` reads the size of a scan, `lognormal` (default) for one lognormal population or `smooth` for the highest point of a smooth curve |
| `tandem.variants`, `tandem.primary_variant` | Configuration | 2D variants run on the same counts, `indirect_2d` and `direct_2d`, and the one written to the validation file. `tandem.variants` may add the per-setpoint checks `peak_fit_1d` and `full_kernel_1d` |
| `tandem.setpoint_shift_rel_sd` | Configuration | Standard deviation of the setpoint shift of the per-setpoint checks, as a share of its slope term (0.5) |
| `tandem.sweep_gap_max_min`, `tandem.expected_run_count` | Configuration, campaign | Largest gap between steps before a flag, number of sweeps the campaign must yield |
| `tandem.ridge.window_decades`, `tandem.ridge.edge_decades_min` | Configuration | Half width of the ridge window and the edge distance below which a column is flagged, both in decades |
| `tandem.grid_check`, `tandem.grid_refine_max`, `tandem.ridge.comparison_dm_nm` | Configuration, campaign | Resolution and extent check of the nominal solution, the number of grid refinements it may trigger and its fixed comparison diameters |
| `tandem.sensitivity_rows` | Configuration | Reruns of the nominal solution, `tau_s_upper`, `charge_models`, `impactor_cases`, `unweighted` and `prior_family` |
| `tandem.route_b_gate.null_level`, `tandem.route_b_gate.null_realizations`, `tandem.route_b_gate.paired_replicates` | Configuration | Central level, null realizations and paired replicates of the provisional route B gate |
| `tandem.power_law.reference_dm_nm` | Configuration | Reference diameter of the power-law fit (300 nm) |
| `tandem.direct.points_per_decade`, `tandem.direct.prior_families` | Configuration | Resolution and prior families of the direct (rho, dm) grid |
| `tandem.paired.replicates` | Configuration | Paired replicates of the variant difference, doubled until its variance settles |
| `uncertainty.kernel_term_ranges` | Configuration, campaign | List of drawn kernel terms. Fields are `field`, `level` (`campaign`, `sweep`, `step` or `scan`), `distribution` (`uniform`, `normal`, `truncated_normal`, `trapezoid`, `cpc_deficit` or `mode_triangle`) and `parameters`. The DMA sheath and aerosol flow scales, `tau_s_s` and `delay_offset_s` take a bounded distribution only |
| `run.checkpoint` | Configuration | Checkpoint per sweep and stage, bound to the code, procedure, inputs and draw plan. When true it also saves each finished 2D inversion that builds its own kernel, one file per distinct key under `checkpoints/solves`, named by the first 32 hexadecimal digits of the key. A failed save stops the run |
| `outputs.validation_conditions`, `outputs.private_file` | Campaign | Conditions written to the validation file and the name of the file with every condition |

`opts.RequiredPaths` lists required input keys for the calling stage.
Resolved International System of Units (SI) values are in `cfg_inv.si` when the
loader result is assigned to `cfg_inv`.
The [inversion configuration guide](inversion.md#configuration) describes reading rules,
instrument registries, scan values, and source records.
