# Inversion defaults

Project defaults in `main_inv.keys.json` are explained below. Section numbers
match the citations.

## 1. Configuration, inputs and outputs

`config_version` (1) is the schema version that the loader reads. Campaign
tables, campaign identifiers and the paths to the SMPS exports, AAC files,
database and output root depend on the local machine and campaign. They are
empty in the example and are set in a local overlay. Time stamps are compared
in UTC, the time base of the instrument database, and `campaigns.time_zone`
holds the local zone of the campaign records. The database reader defaults to
SQLite, which reads the database file directly, with CSV exports of the same
tables as the fallback. `inputs.record_ids` is empty, which reads every
record, and otherwise lists the record ids to read. A record with an empty,
short or unequal count list is not read as a scan. It is listed as excluded
with reason X6 and keeps its array lengths, partial arrays and header fields,
since an incomplete record still carries the acquisition settings of its scan.
One trailing separator in a count list is accepted. `scan.cpc_detector_mode`
holds the detector mode text of the run header, else the campaign
record or the configuration, and stays empty when none gives it. The text is
kept exactly as recorded. `outputs.source_id` is the
sources registry entry read by the validation stage. The entry
`inv_effective_density` has its own file and cache path. The entry
`legacy_effective_density_2025` keeps the earlier compiled file and cache for
comparison and is read only when named. The environment variable
`SOOTMOSAIC_SOURCES_LOCAL` selects the registry overlay file, which
otherwise is `sources.local.json` beside the registry. Every output carries a
SHA-256 sidecar, so a changed
file is detected when it is read again. `rng_seed` fixes the random draws of
the bootstrap and Monte Carlo steps, so a rerun reproduces the result. The
profile `current` supplies the gas, slip and constant models of the INV stage.
The profile `article1_7658971` has no INV stage. `model_overrides` is empty,
so the profile values apply unchanged.

## 2. Consistency checks

Each check compares a logged value with the value computed from the other
records. A difference beyond its tolerance warns, and both values stay in the
reading record.

`checks.gas_property_rel_tol` (0.005) compares the logged mean free path and
viscosity with the Sutherland model of Kim et al. (2005, Eqs. 9 and 11). Near
room temperature a 0.5 percent difference in the mean free path corresponds
to about 1 K, so a larger difference points to another gas model or reference
state. Logged values in example exports agree within 0.5 percent.

The project flow tolerance `checks.flow_rel_tol` is 5 percent. Wiedensohler et
al. (2012, Sect. 3.1.3 and Appendix A4) recommend 5 percent for aerosol flow
and 2 percent for sheath flow.

`checks.setpoint_rel_tol` (0.05) lies above the spread of -2.4 to +3.4 percent
between recorded and calculated AAC setpoints in example records.

`checks.impactor_d50_rel_tol` (0.1) compares the cut of the 3082 manual
(Eq. B-1) at the logged nozzle and flow with the logged Impactor D50. The cut
scales roughly with the inverse square root of the flow, so 10 percent in the
cut corresponds to about 20 percent in the flow or to a different nozzle.

## 3. Charge states

The charge sum runs to the smallest charge whose omitted fraction at the
largest grid diameter is below `charging.tail_tol` (1e-3). That fraction is
smaller than the relative Poisson noise of a channel with fewer than 1e6
counts. A null `charging.max_charge` leaves this limit to the tail rule.
`charging.range_policy` warns instead of stopping, because SMPS windows that
start near 14 nm lie below the 20 nm lower limit of the doubly charged
coefficients (Wiedensohler et al. 2012, Appendix A5). Above 1000 nm, the
upper limit of those coefficients, every charge state takes the Gunn form of
the same appendix.

## 4. Transfer, penetration and counting efficiency

The AAC transfer function uses balanced flows (Johnson et al. 2018), the
usual operating mode of the classifier. The unbalanced form of that paper's
supplement applies only where the record shows unequal flows.

Losses inside the DMA column use the fitted electrostatic penetration (0.98)
and effective length (7.1 m) of Karlsson and Martinsson (2003, Table 6) for
the cylindrical type T1 to T3 of their Table 1. These values approximate the
3081A and are not a calibration of it. The 9.1 m equivalent length of the
SMPS software manual (version 11, Appendix B, p. B-14) is the cross-check.

Counting efficiency is unity only inside a bound given with its published
characterization (`cpc.unity_bound_min_diameter_nm`,
`cpc.unity_bound_max_deficit` and `cpc.unity_bound_citation`). The 3789
manual (Ch. 5) gives cut points near 2 nm but no efficiency curve above them.
The bound keys are empty in the example, so unity is never assumed without a
stated source. `cpc.efficiency_file` is empty and names a characterized curve
when one is available.

### Counting efficiency models

`cpc.efficiency_model` selects one of three models.

| Model | Use | Reads |
| --- | --- | --- |
| `unity` | One inside a cited bound, refused below it | `cpc.unity_bound_*` |
| `soot_fit` | Water counter on fresh low organic carbon soot, any diameter | `cpc.soot_fit`, `scan.cpc_detector_mode`, `scan.aerosol_material_class`, `cpc.internal_equivalent_length_m`, the unity deficit bound and its citation |
| `table` | A tabulated curve, linear in log diameter | `cpc.efficiency_file` and `cpc.efficiency_file_sha256` |

#### Model soot_fit

The model describes a water counter counting fresh low organic carbon soot.
The activation factor is Eq. 1 of Weber et al. (2023) fitted to their
published measurements of a water counter with a three-stage growth tube on
flame soot at 700 hPa up to 51 nm and normalized to a unity plateau. The
normalization is an assumption, supported by the agreement of that counter
with the electrometer reference and with a butanol counter between 28 and
51 nm. The steps above 55 nm, where both counters fall below the reference
alike, are not fitted. The 700 hPa coefficients are used at ambient pressure
unchanged, which is an extrapolation.

The efficiency is the product of four factors.

| Factor | Definition | Setting |
| --- | --- | --- |
| Activation | `a(d/s)` of Eq. 1, divided by its value at the join below the join, one above | `cpc.soot_fit.mode_sets[]` |
| Internal penetration | Tube form of Gormley and Kennedy (1949) through `INV.PENETRATION` at the counting flow | `cpc.internal_equivalent_length_m` |
| Deficit profile | One, or a ramp that rises or falls with diameter | `cpc.deficit_profile`, `cpc.deficit_ramp_top_nm`, `cpc.unity_bound_max_deficit` |
| Global amplitude | Draw `cpc_scale_1` within one minus the deficit and one, applied inside `CPC_EFF` and so in the kernel and in route B alike | `cpc.unity_bound_max_deficit` |

Project defaults and their reasoning.

- Detector modes. One entry of `cpc.soot_fit.mode_sets` per mode text, matched
  exactly. A recorded mode without an entry stops the run. The entries for the
  2 nm and 7 nm presets use the cut points of the 3789 specification sheet
  (revision C, 2.2 and 7 nm, sucrose) and the ammonium sulfate cut point of
  the water counter of Weber et al. (2023, Table 1, 4.3 nm at 700 hPa).
- Diameter scale. The curve is moved to a mode by dividing diameters by
  `s`. The central `s` is the ratio of the two cut points, 0.511628 for the
  2 nm mode and 1.627907 for the 7 nm preset, and the loader refuses a central
  value more than 1 percent from that ratio. Both counters use a moderated
  three-stage tube and the Kelvin relation links supersaturation to the
  activation diameter, so the ratio is a reasonable first scale. It does not
  fix the soot response, residence time or optical response of the other
  counter. The scale is therefore drawn from a triangular prior with its
  mode at the ratio. The 2 nm bounds are 0.29 and 1. The lower end is
  Koehler-like scaling of the cut points, (2.2/5.0)^1.5 = 0.2919, rounded to
  0.29, where 5.0 nm is the upper end of the experimental ammonium sulfate cut
  point of the water counter, 4.3 + 0.7 nm (Weber et al. 2023, Table 1). The
  upper end is the curve as measured. The 7 nm bounds are 1.40 (6.0/4.3) and 2.54 ((8.0/4.3)^1.5).
  These are priors, not physical bounds.
- Fit terms. The uncertainty of the fit of Eq. 1 and the difference between the
  water and butanol counters are folded into this prior. The curve at `s = 1`
  is the sensitivity case.
- Join. The activation factor is renormalized to meet one at 30 nm for the
  2 nm mode, where the unscaled curve reaches 99.5 percent (30.3 nm), and at
  75 nm for the 7 nm preset. The curve is continuous for every draw. The lift
  below the join, below 0.7 percent for the defaults, must stay below
  `cpc.soot_fit.join_tolerance_1` (0.01).
- Internal losses. The loss inside the counter is an assumed equivalent tube
  length. It is not a measured property of the counter and the activation
  curve may already include part of it. The key stays empty in the example. A
  run on measured data must set it, and zero is accepted and flagged
  (`internal_loss_flag`). Sensitivity rows set it to zero and to twice its value.
- Deficit. The global amplitude is a draw on `[1 - delta, 1]` at every
  diameter, with `delta` from `cpc.unity_bound_max_deficit` (0.10 recommended,
  0.05 as a paired sensitivity row). The printed plateaus of the water and
  butanol counters at 700 hPa are 0.92 and 0.93 (Weber et al. 2023, Table 2).
  Between 28 and 51 nm the water counter reads 0.98 of the electrometer and
  1.00 of the butanol counter. The 5 percent of the specification sheet is a
  concentration accuracy, not a calibration on soot. The effect of the
  deficit on effective density is measured by paired runs and not assumed to
  vanish. `cpc.deficit_profile` adds the size-dependent profiles
  `rising_above_join` and `falling_from_join`, which ramp in log diameter
  between the join and `cpc.deficit_ramp_top_nm` (140 nm, the top of the
  measured steps, 138 nm).
- Material. The curve holds for low organic carbon soot from lean flames
  (`scan.aerosol_material_class` must equal `cpc.soot_fit.material_condition`).
  Water counters can undercount organic-rich soot far above their cut point
  (Keller et al. 2013).
- Operating range. Every run is a measured-data run unless the loader was
  told that it reads a synthetic fixture (`TestFixture`). A measured-data run
  must record `cpc.internal_equivalent_length_m` and have its gas state inside `cpc.operating_temperature_range_deg_c`
  (10 to 35 degC) and `cpc.operating_pressure_range_kpa` (75 to 105 kPa),
  the ambient range of the 3789 specification sheet.
- Flags. `info.provisional_cpc_curve` marks every result that rests on the
  transfer prior and the internal-loss proxy. `info.extrapolated` marks
  diameters below `s` times 4.25 nm, the smallest fitted step.
  `info.eta_sd` is the standard deviation of the efficiency over the prior of `s`
  and is zero at and above the join.

#### Model table

The file has two columns, `diameter_nm` and `efficiency`, with a header row.
Diameters increase and are positive, values lie in `[0, 1]`, and the SHA-256
digest in `cpc.efficiency_file_sha256` is checked before the file is read. A
diameter outside the table is refused.

## 5. Scan response

The logged delay is read as the plug-flow delay plus the counter time
constant, so the plug-flow delay equals the logged delay minus
`scan_response.tau_s_s`. The Savitzky-Golay window and order of the
de-smearing check (Chen et al. 2024, Eqs. 22-26) are set once on a synthetic
step response and never on measured data, so the check cannot be tuned to the
scans it tests. Both keys are empty in the example, and strict loading refuses
them until they are set.

The forward kernels can sum the rows of consecutive bins into analysis rows,
A_g = sum_i V_i H_i K, with the exposure weighting applied to each bin before
the sum. They can also stream the rows in blocks of bins. The operator of a
block keeps the source cells that end less than 40 mixing times before its
first bin, so the discarded response is below exp(-40), about 4e-18, of a
row, far under the 1e-8 row-sum check. A block of 1000 bins at the 20 ms
counting interval spans 20 s, so its operator holds about 20 s plus 40 mixing
times of source cells whatever the scan length.

## 6. Calibration factor k(dm)

The project default is k(dm) = 1.27 - 3.598 dm^-0.8376, with dm in nm. The
size-dependent factor corrects systematic density bias and tends to 1.27 at
large diameters. Kiasadegh et al. (2026, Eqs. 33-34) describe the
density-ratio correction. PEG reference measurements appear in Sapkota et al.
(2025, Aerosol Sci. Technol. 59, 1053-1064, Supplement S3, Figure S3). The
configured range of 21.8 to 596 nm spans the smallest and largest PEG points.
Results outside that range are flagged. Calibration uncertainty is specified
for each campaign as a relative one-sigma value. It is systematic across the
campaign and is doubled outside the configured range.

`calibration.k_dm.source_id` identifies the campaign calibration record. The
example does not include that record. `calibration.k_dm.uncertainty` is empty
in the example and holds the relative calibration uncertainty of the campaign.
`calibration.k_dm.data_file` names the reference points or their covariance
when they are available.

## 7. Grid

The grid extent follows the kernel. It starts one cell below the first
diameter whose expected-count column sum exceeds `grid.support_threshold`
(1e-3) of the largest column sum and ends where the column sum falls below
the same fraction. Cells outside that support carry less than 0.1 percent of
the sensitivity of the best cell. The upper end includes the impactor
penetration in aerodynamic diameter, mapped to mobility diameter through the
density relation of the condition.

Resolution starts at `grid.points_per_decade` (32, a diameter step of about
7.5 percent) and is refined by `grid.refine_factor` (1.5) until the reported
statistics change by less than `grid.statistic_tol_sd` (0.25) posterior
standard deviations and their standard deviations by less than
`grid.sd_rel_tol` (10 percent). A quarter of a standard deviation is small
against a 95 percent interval, which spans about four standard deviations.
The 2D grid starts at 12 points per decade, because its cell count grows with
the square of the resolution. A grid in effective density and mobility
diameter, used for the direct 2D variant of Sipkens and Corbin (2025,
Eqs. 27 and 28), is a rectangle in log10 density and log10 mobility diameter
with the same resolution and the density bounds of this section. Its support
mask keeps the cells whose aerodynamic diameter at the AAC state lies inside
the AAC extent of at least one scan, since other cells have no kernel
response. Several scans give the union of their mobility supports on one
lattice and the union of their AAC extents. The extent test widens the upper end by
`grid.extent_step_decades` (0.15 decades, a factor of about 1.4 in diameter)
and the lower end by one cell. Sipkens et al. (2020, part I, p. 17) found
Tikhonov results insensitive to the bin count above about 35 bins per
mobility range, which favors a convergence rule over a fixed resolution.
Explicit grid limits are accepted only with `TestFixture`, so production runs
always take the extent from the kernel support.

The 2D partial grid keeps cells with effective densities of 20 to
3000 kg/m3 (partial grid of Sipkens et al. 2020, part I, physical domain of
Sipkens et al. 2025, p. 8). The upper bound exceeds the material density of
soot with margin, and the lower bound lies well below the lowest published
soot effective density.

## 8. Inversion

The 1D prior families are Tikhonov of orders 0, 1 and 2 and the exponential
distance prior (Sipkens et al. 2020, part II, Eqs. 38 and 42-45). The 2D
families are Tikhonov of orders 1 and 2. The family is chosen once per
instrument mode from the evidence pooled over its scans, integrated over
lambda and, for the exponential prior, over its length scale. One family per
mode keeps the regularization the same for scans that are compared. The
per-scan average over families is the sensitivity run. The prior mean is
zero, because a prior mean built from the data reuses them in the evidence.
Nonnegativity is imposed with a zero lower bound, and the evidence and
posterior covariance are those of the unconstrained Gaussian (Sipkens et al.
2020, part II, Eq. 26). One stage is used, and the two-stage operator of
Huckle and Sedlacek (2012) and Petters (2021) is a cross-check only.

Lambda follows the evidence of Sipkens et al. (2020, part II, Eqs. 29-34),
marginalized under a log-uniform hyperprior, the scale-invariant choice for
a scale parameter. The support spans 11 decades, 1e-8 to 1e3 times
lambda_ref = sqrt(tr(A'A)/tr(R)), searched on 111 points at 0.1 decade. When
the evidence maximum lies within two points of an end, the maximum may lie
outside the range, so the search widens by two decades and a flag is set.
The search is refined until the mean, standard deviation and 2.5 and
97.5 percent quantiles of log10 lambda change by less than 1 percent of its
standard deviation. The posterior mass within one decade beyond the final
range is reported. The exponential length scale runs over 0.05 to 1 decade
with 20 values, from under two grid cells at 32 points per decade to a full
decade. Route B exports are reduced by the instrument software and do not
enter the 2D kernel.

## 9. Observation variance

Route A uses the Poisson variance in two passes, first from the counts with
a floor of `variance.floor_counts` (one count), then from the expected counts
of the first evidence-based solution. The floor keeps the variance of an
empty channel positive. Repeat variability follows the Poisson-Gaussian model
of Sipkens et al. (2023, Eqs. 5 and 6). Within-scan variability determines
the observation weights. The between-scan term represents a common scale
fluctuation and contributes to the variance of extensive statistics. The
repeat terms are estimated per campaign and mode from at least two repeats
(Sipkens et al. 2023, p. 5), and their estimation uncertainty is propagated.
The unweighted fit is the sensitivity run.

## 10. Observation routes and peak fit

`observation.route` set to `auto` uses route A where database counts exist
and route B otherwise, since raw counts carry their own Poisson variance.
`observation.dead_time_unit` is `unknown` by default. Raw bins then keep the
nominal exposure and the observation stays provisional. The value
`microsecond` reads the dead time of each bin in microseconds. The live time
of a bin is the bin time less its dead time (SMPS 3789 manual, p. 5-2), and the
sample volume is the counting flow times the live time over the dilution. A
dead time at or above the bin time is refused. Acquisition timing stays at the
recorded bin time.
Route B exports without multiple-charge correction are fitted with their
charge components, and campaigns with both routes compare them.

Route B exports without multiple-charge correction are fitted in export
space, which keeps the software efficiency array on the model side and the
counter efficiency of `CPC_EFF` inside the kernel. Under `soot_fit` an export
observation therefore carries two representations of one export.

| Field | Content |
| --- | --- |
| `values` | The channels as exported, no efficiency factor, `representation` is `export` |
| `efficiency_replaced` | The channels times `F`, the software array over `CPC_EFF` at the channel diameters, with the draw in force |
| `efficiency_replaced_applied` | True once `F` is in the channels, `efficiency_replaced_applications` counts the applications and must be one |
| `software_mode` | The mode the software printed |
| `export_flags` | Units, weight, channels per decade, multiple-charge and diffusion-loss flags of the export |

Diagonal consumers read `efficiency_replaced` and stop on a second
application of `F` or on a stored draw that differs from the draw in force.
An omitted draw means the nominal one. Their variances and covariances must
be declared. `export` covariances are transformed to `F S F'` (variances by
`F^2`), `replacement` covariances must carry the draw they were built for,
and an unstated space stops the run. Imported observations always carry the
measured-data checks of `CPC_EFF`.
`F` replaces only the diagonal efficiency division of the software. A
multiply charged particle keeps the efficiency of its apparent channel
diameter, so the result is not the physical distribution. The software array
is a table file named by `observation.route_b_software_efficiency_file`
with its digest in `observation.route_b_software_efficiency_file_sha256`.
A zero or non-finite efficiency at any channel stops the observation.

The tandem peak fit uses every channel of the window and one latent
lognormal population in dm, pushed through the full kernel of every retained
charge state. Fits use the Poisson likelihood, with the two-pass weighted and
the unweighted fits as sensitivity runs. A second population enters only
through a parametric-bootstrap likelihood-ratio test at the 1 percent level
with 200 replicates. The null distribution is simulated from the
one-population fit, because an amplitude at zero breaks the usual
asymptotics. With 200 replicates the smallest attainable p-value is 1/201,
about 0.005, below the test level. `peak_fit.first_width_min` (0.0409,
slightly above -ln 0.96) keeps every width positive. `peak_fit.gsd_bound`
limits the additive GSD adjustment to 0.04. This keeps the width adjustment
local to the initial estimate. The window geometric mean is reported as a
check.

## 11. Moments, averaging and reporting

Moments cover the scan window, the range that the measurement observes.
Whole-window moments get delta-method intervals. GM and GSD intervals are
withheld and flagged when the one-population fit is rejected or when its
number fraction above the window top exceeds `moments.edge_fraction_max`
(0.05). These intervals are conditional on the fitted population and its
support within the window. Averages use the two-sided 95 percent Student t
interval of the scan count on the common size support, without
extrapolation. The t interval allows for a standard deviation estimated from
few scans.

Above the window, the number and mass fractions up to `report.d_cap_nm` are
reported as one-sided 95 percent upper bounds and labeled exploratory, since
the window channels constrain them only through multiply charged particles.
The 1400 nm cap is close to the 1384 nm cut calculated from the 3082 manual
(Eq. B-1) for a 0.071 cm nozzle at 0.3 L/min, 296.15 K and 101325 Pa, using
unit-density spheres. A null `report.d_floor_nm` keeps the window start as the lower
limit. Route B results require a validated reduction and a stated charge
setting, because the software reduction is not reproduced. Every result
carries the listed sensitivity runs, the uncertainty budget and the
diagnostic figures. The sensitivity runs cover the model choices that the
data do not fix. `gas.dm_root_rel_tol` (1e-10) is the relative tolerance of
the mobility diameter root, far below the sizing uncertainty.

## 12. Impactor and small-size sensitivity

When the logged flow lies outside the stated range of the logged nozzle
(3082 manual, Table 2-10), the impactor cut and its sharpness run as separate
sensitivity cases. The cut factor range starts at 0.69, the ratio of the calculated
cuts at 0.6 and 0.3 L/min for the same nozzle and reference gas state. It ends
at 1.3, a cut 30 percent above the nominal one. The impactor penetration is a sigmoid in aerodynamic diameter,
1 / (1 + (da / d50)^s). The diameters at 90 and 10 percent penetration then
differ by a factor 9^(2/s), about 4.3 for s = 3 and 1.6 for s = 9. The
sharpness range of 3 to 9 spans a broad to a near-step cut, with 9 as the
sharp comparator of `penetration.impactor_sharpness_1`.

The optional nuisance population represents a small mode in windows starting
below 30 nm. It is off by default, so the window moments include the whole
measured distribution. Its CMD range of 5 to 16 nm places its center below or
near a 14 nm window start. Its GSD range of 1.1 to 1.8 corresponds to
log-diameter standard deviations of about 0.095 to 0.588. These bounds limit
location and width but do not prevent absorption of a genuine small soot
mode. A nuisance share above 1 percent flags a contribution exceeding one
hundredth of the window number.

## 13. Uncertainty and diagnostics

Intervals of nonlinear statistics come from the delta method at the
nonnegative solution, mixed over lambda and kernel draws by the law of total
variance. A truncated Gibbs sampler (Bardsley and Fox 2012) checks one scan
per campaign. The interval of the distribution mode, a grid maximum and not
a smooth statistic, comes from a parametric bootstrap. Kernel uncertainty
uses Latin hypercube draws over the terms of `uncertainty.kernel_terms`.
The design stratifies each term, so few draws cover its range. The draws
start at 20 and are doubled until the standard deviation of each reported
statistic changes by less than 5 percent. Posterior draws continue until the
Monte Carlo error of each interval end is below 5 percent of the half width,
with at least 300 draws. Each tail of a 95 percent interval then holds about
seven draws or more.

Diagnostic flags never change a result or remove a scan. A flag marks a
lambda posterior wider than 0.5 decades, a factor of about 3.16 in lambda.
Another marks a residual sum outside the central 99.8 percent of a
2000-replicate reference. That interval has a nominal tail probability of
0.2 percent. With 2000 replicates, this leaves about two replicates in each
tail, so the flag is a coarse diagnostic. Residual runs and lag-one
correlation are each tested at the 1 percent level. Under a calibrated null,
each test flags about one well-fitted scan in a hundred by chance. Posterior predictive probabilities outside
0.005 to 0.995 mark a two-sided 1 percent level. Further flags mark
cross-check lambdas more than one decade, a factor of 10, from the evidence
lambda that move a statistic by more than one posterior standard deviation.
Another flag marks more than 20 percent of window cells at the zero bound,
where the Gaussian approximation of the posterior weakens.

The project sampler check uses four chains and a split R-hat threshold of
1.01. Split R-hat and effective sample size are described by Gelman et al.
(2013, Sects. 11.4 and 11.5). A check that does not reach the threshold is
flagged as unresolved. Up and down scans (AAC manual p. 52, Chen et al. 2024,
p. 8) and the two routes are compared where both exist. The response gain measures the recovered change along the statistic's
direction. A gain of 0.9 corresponds to recovery of 90 percent of that change.
The response cosine is the squared cosine between the averaging kernel and the
statistic's Jacobian. Its threshold of 0.5 requires at least half of the
kernel's squared norm to lie along that direction. Both thresholds are
diagnostics only. A second mode
is reported when the dip between two maxima exceeds twice the posterior
standard deviation at the dip in at least 95 percent of draws, so a dip of
noise size is not read as a mode.

Further diagnostics compare the two 2D variants column by column, flagging a
difference above `diagnostics.variant_difference_sd` times its sampling
standard deviation. The predictive reference holds the observation weights at
the fitted solution and reselects lambda and the prior family in every
replicate (`diagnostics.predictive_reference`). A reference that re-estimates
the weights as well is available as `full`. A drawn uncertainty term must move
the statistic it is meant to move. The correlation between the term and the
statistic over the outer draws is tested at
`diagnostics.term_response_level`. Terms reported without a claim, such as an
amplitude that the solution absorbs, are measured and never flagged. A scan
whose fitted concentration departs from the common profile of its repeat group
by more than `diagnostics.profile_departure_sd` Poisson standard deviations in
more than `diagnostics.profile_departure_share_max` of its bins is reported and
estimated alone. Up and down scans and the two routes are compared at the
interval level `diagnostics.agreement_level`. The impactor flow must lie inside
`diagnostics.impactor_flow_range_lpm`, the stated range of the 3082 manual
(Table 2-10), and the logged D50 must agree with Eq. B-1 within
`checks.impactor_d50_rel_tol`.

## 14. Data exclusion

Each excluded scan carries its reason code. X1 removes records that the
instrument software marks invalid. X2 removes scans whose logged flow leaves
plus or minus 5 percent of its setpoint. The project flow tolerance is
5 percent. Wiedensohler et al. (2012, Sect. 3.1.3 and Appendix A4) recommend
5 percent for aerosol flow and 2 percent for sheath flow. X3 removes scans
above the single-count limit of the counter or the charger limit of about
1e6 cm-3 (Wiedensohler et al. 2012, Sect. 2). X4 removes dates listed in
`exclusion.dates`. The example lists February 4 and 5, 2025. Campaign use
requires a recorded exclusion reason. X5 applies the scan selection of the
campaign records. Diagnostic flags never remove data, so a flagged scan stays
in the result and its flag is reported.

## 15. Standalone SMPS and AAC modes

`mode` selects the tandem analysis or a standalone SMPS or AAC analysis, and
each mode reads only its own blocks. Standalone SMPS scans follow the route
rule of section 10 and report moments per scan before averaging, so the
scan-to-scan spread enters the averaged interval. The diffusion loss
correction is kept as delivered by the instrument software, since a second
correction would count the loss twice. Standalone AAC scans use the counter
series where the file holds counts and the spectral density otherwise.
Transmission uses the dm of the tandem fit, and the delay is read as logged.
Averaged and subsampled rows run side by side (AAC manual p. 53), with their
difference in the uncertainty budget. Mass concentration comes from the SMPS
tandem result, which holds the number distribution and the effective density
together.

## 16. Derived quantities

Rows with reading rule X are computed from other settings and are never
configured. The charge-fraction sum is reported without renormalization, so
a sum below one shows the omitted charge states. Mass is the log-quadrature
integral of (pi/6) rho_eff dm^3, and the fitted count median diameter is
that of the singly charged peak. Diffusion coefficients use the mobility
diameter. Penetration ends at the counter inlet, because losses inside the
counter belong to the counting efficiency. Repeats are assumed independent
and are never padded with synthetic values. The linear solution D b serves
only as a start value. Kurtosis is the Pearson kurtosis of log10 diameter.
It equals 3 for an untruncated lognormal diameter distribution. Results are
reported in nm, kg/m3 and micrograms per m3, and every result carries its
provenance record.

## 17. Validation suite and release gate

The suite `QA.TEST_INV_COVERAGE` simulates Poisson counts from phantoms on a
finer grid than the inversion grid and scores the 95 percent intervals of the
reported statistics. A release case is one statistic of one phantom, window and
count level. Every statistic ends in one of three states.

| State | When | Effect on release |
| --- | --- | --- |
| Scored | exactly the rule draws reported an interval, with the complete confirmation stage when the first stage fails | count rule and pooled rule |
| Withheld as expected | fewer intervals after the full draw budget (4 times the first-stage draws), and every recorded reason is one the catalog declares | its own check of the reason, never counted as coverage |
| Incomplete | fewer intervals without a declared reason or before the full budget, or a confirmation stage that is missing or short | blocks |

The declarations come from the catalog through the manifest, never from the
stored results, and a record whose stored declaration differs from the
catalog does not release. Declared reasons are a second population or a tail
above the window top, for the GM and GSD of phantoms that are not one
lognormal. A row whose every case is withheld as expected is reported as
withheld. Unresolved population tests and rule rows run below their release
draws are incomplete as well.

Report entries carry a status (passed, failed, incomplete, withheld,
insufficient evidence or pending) apart from the pass flag. Deterministic rule
rows (`evidence_exact`, `charge_model_sensitivity`) fail at every level.
Statistical checks at the `smoke` and `short` levels report insufficient
evidence and never pass as validated.

Per-case count rule. A case runs 200 draws. It passes with at least 180
successes, a coverage of 0.90 with a 95 percent Wilson lower limit of 0.85
(`gate.first_stage_draws`, `gate.first_stage_pass_count`). Otherwise 400 fresh
draws follow, counted only toward that case, and the case passes with at least
552 successes in the 600 draws (`gate.confirmation_draws`,
`gate.combined_pass_count`). The pass probability is
P(X >= 180) + sum over x below 180 of P(X = x) P(Y >= 552 - x), with X
binomial in 200 draws and Y binomial in 400 draws. A case of true coverage
0.95 fails with probability 7.96e-5. At true coverage 0.90 it passes with
probability 0.562 and at 0.85 with probability 0.0255.

Pooled rule. The proportion of successes over all first-stage draws of a row
must lie between 0.90 and 0.99 (`gate.pooled_min`, `gate.pooled_max`). The
plain empirical proportion is used and no interval enters this rule.
Confirmation draws are not pooled.

One-sided rows. A one-sided bound passes the per-case count rule, and the
95 percent Wilson upper limit of its pooled proportion must be at least 0.95
(`gate.wilson_upper_min`), so a bound of true coverage 0.95 is not failed by
sampling. These rows belong to the standalone product.

Operating characteristics. The gate record reports, per product and per row,
the probability that the coverage rules fail a correct method of coverage 0.95.
It uses the scored cases of each row and their actual first-stage draw counts,
and it states the assumption that statistics, cases and rows are independent.
The count rules and the pooled rule of a row read the same first-stage counts,
so the row failure is their joint probability, computed by convolution of the
per-case counts. The count-rule and pooled-rule components and their sum, an
upper bound, are listed beside it. One statistic of 200 draws fails with
probability 0.00156 (the pooled range 180 to 198 already implies the
first-stage pass), and a row of 400 pooled first-stage draws fails its pooled
rule alone with probability about 1.64e-5. Statistics of one realization are correlated, and
the selection by withholding and the rule rows are not included. The figures
are therefore not the failure probability of the whole predicate. The
population rule alone, a false rejection limit of 4 in 200 draws at a true
rate of 0.01, fails with probability 0.05175.

Rows that compute their own pass flag cover exact checks and summary
statistics, among them the evidence against a dense Gaussian marginal
likelihood, lambda accuracy, noise bias, grid and kernel-draw convergence and
the predictive false-flag rates. They run at their release draw counts in the
gate.

The misspecified peak row (`tandem_peak_misspecified`) is an interval row. Its
two cases, `two_close` and `skewed`, score the fitted CMD and GSD against the
GM and GSD of the whole population. The screen is expected to withhold both
when it detects the second population. The CMD bias is reported in the case
information and is not part of the decision.

Release predicate. `INV.DIAGNOSE('release', run_record, cfg)` is true only
when a full gate record exists for the same dependency digest and configuration
digest, holds exactly the results the manifest requires and every row
applicable to the product passed. `QA.TEST_INV_COVERAGE('manifest')` lists the
required rows, cases, statistics and declared withholding of the installed
catalog at the full level. The release test always builds it from the
catalog, and a manifest supplied in `opts.manifest` that differs from it
blocks the release. A missing, repeated or
extra result blocks, and every pending row of the manifest blocks. Partial runs
(`Rows`, `Cases` or the smoke subset), rows run at fewer than their release
draws and records from the shorter levels never release. A missing catalog
module is an error. The tandem product excludes the standalone rows, and rows
marked experimental never enter the predicate. The predicate recomputes every
decision from the stored counts.

Dependency digest. The SHA-256 over the listed files, hashed with line endings
normalized (`gate.dependency_files`). The list holds the numerical `+INV`
files, `UTILS.LOAD_DATASET_SOURCE`, `UTILS.LOAD_VALIDATION_SOURCE` and
`UTILS.RUN_MAIN_VALIDATION`, the key dictionary and example configuration of
`config/main_inv` and the instrument files of `config/instruments`. Changes to
the README, the documentation and unrelated packages do not change it. The
configuration digest covers the sections named in
`gate.configuration_sections`, the `cpc`, `scan_response` and `penetration`
sections included. Sample tubes and the charging temperature follow a data set
and are not hashed.

Configuration. The gate record certifies the `Config` file of
`TEST_INV_COVERAGE` as supplied, resolved without the synthetic scan and
without overrides. Its digest is a compatibility identifier of the procedure.
Every case and rule row loads the same file with a synthetic scan, and a check
before the run confirms that the scan leaves every certified section unchanged.
The execution copies replace only `scan`, `instruments` and
`penetration.tubes`, set `scan_response.enabled` to false, give the counter a
synthetic unity bound only when the procedure leaves it unset, and set `mode`
and `peak_fit.max_populations` per case. The record keeps the replacements in
two lists.

| List | Entries | Scope |
| --- | --- | --- |
| `results.synthetic_overrides` | every scan, instrument and sample-tube setting of the synthetic scan, the charging temperature, the scan response, the counter bound, `mode`, `rng_seed` and `peak_fit.max_populations` at the reference scan, and the population-test replicates and alpha of the level | every case, or the reference scan where a case sets its own value |
| `results.case_overrides` | per interval and bound case the settings that differ from the supplied procedure (sheath flow, window, charging temperature, population limit, replicates and alpha), the population limit of the draw analysis and every setting of the shared screen, for cases built on a nested scenario (the shared campaign) and on a grouped scan of its own (row grouping, window 40 to 400 nm) as well | row, case key and stage |

Each entry holds the supplied and the effective value. Rule rows prepare their
scenarios internally and appear only through the level entries. A procedure
branch that the suite overrides, such as the scan response, is therefore not
validated by the gate record.

Levels. `smoke` is the level of the package test run. It runs the first case
of `in_window_statistics`, `structured_phantoms`, `kernel_monte_carlo`,
`global_predictive_false_flag`, `evidence_exact`, `row_grouping`,
`shared_calibration_campaign` and `tandem_peak_misspecified` with 3 draws and
records every pending row. The other rows of each group, among them the bound
rows and the rule rows that repeat the population screen, run only at `short`
and above, or at `smoke` with `'Rows', 'all'`. `short` runs every case with 10
draws and a confirmation stage of 20 draws. `standard` uses 30 draws. `full`
uses the release counts above. The `smoke` and `short` screen runs once per
case on the expected counts with 2 replicates and is an execution check, not
the production screen. `standard` and `full` screen every draw with the
configured replicates and level. The 30-draw level is for development.

Short level. A run of every case takes about 20 minutes on a laptop. It keeps
every case and every code path and trades precision for time.

| Setting | Short level | Release levels |
| --- | --- | --- |
| Scan channels per decade | at most 48 | as specified (128 in most cases) |
| Inversion cells per decade | 0.75 of the specified count | as specified |
| Kernel pool of the kernel Monte Carlo | 4 kernels on the inversion grid and 4 on the fine grid for the simulated counts | 20 kernels, a new kernel for each simulated scan |
| Latent-population screen | once per case, on the rounded expected counts, with 2 bootstrap replicates | for every simulated scan |
| Bootstrap replicates of the tandem peak fits | 2 | the configured count |
| Draws of the costly cases (structured, bound, peak-fit, nuisance and campaign cases) | at most 4 | as for the other cases |
| Draws of the rule rows with a screen or a kernel pool | 2 | 200 |
| Replicates of the predictive checks | at most 20 | 2000 |
| Draw cap when intervals are withheld | 1.5 times the draws | 4 times (full) |

The kernel of raw counts is linear in the sample volume. Cases that differ
only in count or phantom therefore share one kernel build, at every level and
without change of result. The cache key is the SHA-256 of a typed encoding of
every kernel input (class, size and the bits of every number, sparse indices,
field names and container boundaries) over the grid, the observation without
counts and volumes, the resolved configuration, the impactor and the draw. The
counts and volumes are checked before any lookup (real finite double vectors of
one length per channel, whole counts, one common positive volume). Inputs
that fail these checks, and values without an encoding, go to `KERNEL_1D`
directly. Function handles have no encoding, since two closures of the same
text can capture different values, so an impactor density given as a function
always bypasses the cache. Because the screen sees noise-free counts
at the short level, a withheld interval there follows from the phantom and the
grid and not from sampling noise, and it counts as insufficient evidence. The
coverage counts of the short level check that every case runs and reports.
They are too few to test a coverage rate.

Phantom parameters, kernel term ranges and count levels of the synthetic cases
are test inputs. They are project defaults with no measured source.
