# Inversion defaults

Project defaults in `main_inv.keys.json` are explained below. Section numbers
match the citations.

## 1. Configuration, inputs and outputs

`config_version` (1) is the schema version that the loader reads. Campaign
tables, campaign identifiers and the paths to the SMPS exports, AAC files,
database and output root depend on the local machine and campaign. They are
empty in the example and are set in a local overlay. Time stamps are compared
in UTC, the time base of the instrument database, and `campaigns.time_zone`
holds the local zone of the campaign records. The flows of the mobility
classifier come from the instrument record. `campaigns.calibrated_flows` (empty)
lists `dma_aerosol_flow_lpm` or `dma_sheath_flow_lpm` when the campaign record
holds the value of a flow calibrator, which then comes first. The instrument derives its
aerosol flow from the pressure drop over the impactor (3082 manual, 2016,
p. 5-46). An excess flow that stands in for the sheath flow of the closed loop
follows it, and so does an impactor flow taken from the aerosol flow.
Both database and export routes apply these dependencies through
`followed_flows`. Separately recorded excess and impactor flows keep their
values. An empty list leaves source selection unchanged. A named flow with
no calibrator value uses the instrument record. Without an instrument value,
the existing campaign and configuration fallbacks apply. The difference to
the instrument record is reported either way.

Each campaign scan saves `dma_aerosol_flow_lpm` and `dma_sheath_flow_lpm`
in L/min under `state`, with a matching `_source` field. Sources are
`calibrator`, `instrument_record`, `campaign` for an unselected campaign
fallback, or `config` for a configuration fallback. An unresolved value has
source `unavailable` and value NaN, encoded as null in the saved JSON.
These states appear in `campaign_input.scans` of `run_record.json` and
`input.scans` of `inv_peak_run.json`. Bracket rows retain a state when read.
Unread rows retain their identities and unavailable values.

The database reader defaults to
SQLite, which reads the database file directly, with CSV exports of the same
tables as the fallback. `inputs.record_ids` is empty, which reads every
record, and otherwise lists the record ids to read. A record with an empty,
short or unequal count list is not read as a scan. It is listed as excluded
with reason X6 and keeps its array lengths, partial arrays and header fields,
since an incomplete record still carries the acquisition settings of its scan.
A record of the normal scan mode is listed as excluded with reason X7 when the
whole database is read, see section 5.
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

The model `soft_xray_fuchs` calculates every charge state at every diameter
with one expression, so it has no step at 1000 nm and no change of method above
two charges. It solves the limiting-sphere model of Fuchs (1963) with the two
ions of Tigges et al. (2015, J. Aerosol Sci. 90) at the recorded temperature
and pressure. Select it with `charging.model`. The default stays the table of
the instrument manual, which the calculation is checked against.

| Constant of `INV.CHARGE_FUCHS` | Value | Source |
| --- | --- | --- |
| Positive ion | 1.34 cm2/(V s), 204 u | Tigges et al. (2015, J. Aerosol Sci. 90, Table 2, p. 82) |
| Negative ion | 1.40 cm2/(V s), 177 u | Same table |
| State of the mobilities | 298.15 K, 101325 Pa | Project assumption, the paper prints no state. At 298.15 K a polynomial fitted to the calculation lies within 0.6 percent rms of their Table 3, at 293.15 K within 3.4 |
| Change with the gas state | Proportional to temperature over pressure | Project assumption, constant mobility at constant gas density |
| Gas state of the charger | Recorded state of the mobility classifier | Project assumption, the charger has no record of its own |
| Ion concentrations | Equal | Project assumption, common for strong ionization and to be checked case by case (Gopalakrishnan et al. 2013, Eqs. 2a-2b) |
| Ion energy at the limiting sphere | 3/2 kT | Fuchs (1963) |
| Ion mean free path | Eq. 7 | Reischl et al. (1996), printed by Tigges et al. (2015, J. Aerosol Sci. 88) |
| Particle | Conducting sphere with its image potential | Fuchs (1963) |
| Number of states | 6.5 standard deviations and five states beyond the mean | Doubling it changes no fraction by more than 1e-6 |

A pressure of 95000 in place of 101325 Pa changes one to three charges by up
to 1 percent from 400 nm up, two charges by -2.2 and three by -4.8 percent at
100 nm, and five charges by -3.8 percent at 400 nm.

Trapping. Ions that collide with a gas molecule close to an oppositely charged
particle can be trapped by it (Hoppel and Frick 1986). The calculation leaves
this out. The papers behind the ion values name the correction of Hoppel and
Frick and do not say how it entered. A calculation without trapping returns
their printed polynomials within 0.6 percent rms.

The table gives the change of the positive fractions when the gain of the
attachment by trapping (Hoppel and Frick 1986, Eqs. 31-39) is put on this
calculation. The trapping distance follows from the recombination coefficient of
the ions, here 1.4e-6 and 1.6e-6 cm3/s, the two values these authors use. The
two values illustrate the size of the effect and are no bounds.

| Diameter (nm) | One charge (percent) | Two charges | Three charges | Four charges |
| --- | --- | --- | --- | --- |
| 20 | -16.4 to -11.1 | -20.1 to -10.0 | | |
| 25 | -11.9 to -7.9 | -16.4 to -8.3 | | |
| 30 | -8.9 to -4.6 | -13.9 to -6.9 | | |
| 40 | -5.2 to -1.3 | -10.5 to -3.4 | | |
| 60 | -0.8 to 0.0 | -4.7 to -0.6 | -8.6 to -2.2 | |
| 80 | 0.0 to 0.1 | -1.3 to 0.0 | -3.5 to -0.5 | |
| 100 | 0.0 | 0.0 | -0.7 to 0.0 | -2.7 to -1.1 |
| 120 | 0.0 | 0.0 | 0.0 | -0.5 to 0.0 |

Empty cells have fractions below 1e-5. At 140, 160, 200, 300, 600, 1200 and
2000 nm no fraction above 1e-5 changes by 0.01 percent or more at these two
coefficients, up to seventeen charges.

Eq. 31 is printed with the factor 4 for the collision area of two ions. The
table uses pi, as Tamadate et al. (2020, Eq. 20a) print the same expression.
With pi the scheme returns a trapping distance of 15.6 nm for the example of
Hoppel and Frick (1986, p. 9), who give 16.2 nm, and with 4 it returns 9.8 nm.

A second evaluation of the same equations was written separately. Both are shown
for 1.6e-6 cm3/s, in percent, for one to four charges.

| Diameter (nm) | Evaluation of the table | Second evaluation |
| --- | --- | --- |
| 25 | -11.9, -16.4 | -10.0, -13.5 |
| 40 | -5.2, -10.5 | -3.6, -8.4 |
| 60 | -0.8, -4.7, -8.6 | -0.1, -3.2, -10.7 |
| 80 | 0.1, -1.3, -3.5 | 0.2, -0.7, -2.0 |
| 100 | 0.0, 0.0, -0.7, -2.7 | 0.0, 0.0, -0.3, 1.0 |
| 120 | 0.0, 0.0, 0.0, -0.5 | 0.0, 0.0, 0.0, 0.0 |

They differ by up to 4 points and for four charges at 100 nm also in sign. This
difference is not explained. The energy loss of the ion is an input that both
derive from the coefficient, 0.61 kT here and 0.66 kT in the second. At the same
loss of 0.5 kT, which neither coefficient gives, four charges at 100 nm change
by -6.6 and -3.9 percent. The table is therefore an example and no range of
uncertainty.

The model of Lopez-Yglesias and Flagan (2013), run with the package MPSS-UQ
(Niskanen et al. 2026) and the energy of an elastic collision, shows no effect
of trapping from 20 to 2000 nm for these ions.

Mean free path. The literature defines the path of an ion in three ways that
differ by up to a factor of 2.8 for the same mobility. Eq. 7 of Tigges et al.
(2015, J. Aerosol Sci. 88) is the one that returns the printed soft x-ray
polynomials (0.2 to 0.6 percent rms). The longer path of Hoppel and Frick (1986,
Eq. 20) misses them by 6 to 9 percent rms and would change two charges by 2.5
percent at 100 nm and one charge by at most 0.6 percent from 100 nm up. The ion
values and the definition belong together.

Published calculations differ by more than that. With the radioactive-source
ions the calculation lies above the directly calculated values of Wiedensohler
(1988, Table 2) by 6.7 percent for two positive charges at 100 nm, 3.5 at
200 nm and below 2 from 300 nm, and by at most 1.3 percent for one charge from
100 nm. At 293.15 K and with 0.8 of the image force of a conductor the
calculation returns their table within 0.6 percent from 50 to 1000 nm, so the
difference can come from the surface assumed for the particles.

Ions behind the charger. Ions leave the charger with the particles and change
their charges in the tube up to the classifier (Hoppel and Frick 1990, Nishida
et al. 2025). The calculation holds for the steady state and leaves this out.
The table is an example and no correction. It gives the change of the positive
fractions when a tube of 33 cm behind an outlet of 5 cm is 15 cm shorter or
longer, at 0.3 L/min in a bore of 4.6 mm. The flow is parabolic, and the ions
are lost by diffusion to the wall, by their own field and by recombination
(Hoppel and Frick 1990, Eqs. 16-19). The uptake of ions by the particles is left
out. The exit holds 9e6 ions per cm3 of each sign, the value of the radioactive
charger of Nishida et al. (2025). Ion masses other than those of the fitted pair
follow from the mobility (Niskanen et al. 2026, Eq. 9).

The ions that leave a given charger are not measured, so the table has three
pairs. These are 1.30 and 1.80 cm2/(V s) from Hoppel and Frick (1990), 1.35 and
1.60, and the pair 1.34 and 1.40 of this model.

| Ions at the exit | Diameter (nm) | Shorter tube, one, two and five charges (percent) | Longer tube |
| --- | --- | --- | --- |
| 1.30 and 1.80 | 25 | -4.0, -9.1 | 1.7, 4.0 |
| | 100 | -5.3, -10.0 | 2.2, 4.4 |
| | 400 | -6.6, -11.5, -24.4 | 2.6, 4.9, 12.3 |
| | 900 | -8.4, -13.1, -25.7 | 3.0, 5.4, 12.7 |
| | 1650 | -11.0, -15.6, -27.7 | 3.7, 6.0, 13.3 |
| 1.35 and 1.60 | 100 | -2.7, -5.4 | 1.2, 2.4 |
| | 900 | -3.8, -6.5, -14.2 | 1.5, 2.8, 6.7 |
| | 1650 | -4.6, -7.3, -14.9 | 1.7, 3.0, 6.9 |
| 1.34 and 1.40 | 100 | -0.7, -1.4 | 0.3, 0.7 |
| | 900 | -0.8, -1.6, -3.8 | 0.4, 0.7, 1.8 |
| | 1650 | -0.9, -1.7, -3.9 | 0.4, 0.8, 1.8 |

Five charges have fractions below 1e-5 at 25 and 100 nm.

Behind the tube of 33 cm the pair 1.30 and 1.80 gives one to three charges
within 3 percent of this model at 100, 400, 900 and 1650 nm. The fitted ion
values may therefore hold the effect of the tube in the spectrometers of the
fit. This is a possibility and no measured property, and that tube is not
described.
An own estimate needs the length, bore and flow of the line, the plumbing
between charger and column and the ions at the exit.

Published results on this effect disagree. At 239 nm behind 33 cm, Nishida et
al. (2025) measured a mean charge near -0.27, read from their figure. The
calculation of the table gives -0.18 for that case and their one-dimensional
model -0.51. Tigges, Jain and Schmid (2015) calculated changes below 2 percent
over 25 cm.

Particles other than spheres take the sphere of their mobility diameter. The ion
values were fitted between 20 and 400 nm, and their authors could not verify
them outside this range. Behind a 3088 soft x-ray charger, soot from 70 to
309 nm had ratios of two charges to one that are 19 to 26 percent above this
calculation, and ratios of three to one that are 52 to 96 percent above it
(Mamakos 2016, Table 2). For soot above 309 nm behind this charger no measured
fractions were found.

The mobility of the ions also changes with humidity, which the calculation does
not take. For a krypton-85 charger the fitted mobility ratio rose from 0.843 at
6.5 percent relative humidity to 0.898 at 80.7 percent (Hassim 2025, Table 3.1).
In the large-particle formula this raises the ratio of two charges to one by
6.5 percent. No such series was found for the 3088 charger.

Acceptance limits. `QA.TEST_INV_CHARGE` returns them as its second output, with
every miss.

| Limit at 298.15 K | Result |
| --- | --- |
| Soft x-ray polynomials, 20 to 1000 nm, up to two charges, 5 percent | Not met for one charge at 40 nm (5.2 and 5.7 percent) and 50 nm (negative, 5.2) and for two charges at 20 nm (11.6 and 13.5) |
| Large-particle formula, 900 to 4000 nm, 3 percent up to five charges | Met |
| The same, 10 percent for every further carried charge | Not met for ten negative charges at 1000 nm (11.0) and thirteen at 1650 nm (10.5) |
| Change from 990 to 1010 nm below 0.1 percent | Not met, since fractions change with size (up to 8.2 percent, the formula up to 8.4). There is no step, the departure from the trend is below 0.001 percent |

A refit of the same polynomial form to the calculation shows the same
departures from it as the printed polynomials. That points to their fit as the
origin. The paper does not print the values behind the fit, so this is an
inference.

## 4. Transfer, penetration and counting efficiency

The AAC transfer function uses balanced flows (Johnson et al. 2018), the
usual operating mode of the classifier. The unbalanced form of that paper's
supplement applies only where the record shows unequal flows.

Losses inside the DMA column use the fitted electrostatic penetration (0.98)
and effective length (7.1 m) of Karlsson and Martinsson (2003, Table 6) for
the cylindrical type T1 to T3 of their Table 1. These values approximate the
3081A and are not a calibration of it. The 9.1 m equivalent length of the
SMPS software manual (version 11, Appendix B, p. B-14) is the cross-check.

External tubes. `penetration.tubes` lists the sampling lines outside the
instruments, each with its length, bore and flow, as straight tubes with the
diffusion loss of Gormley and Kennedy (1949) in the notation of Johnson et
al. (2018, Eqs. 13-14). The loss depends on length over flow, and the bore
does not enter. The sampling path before the first listed line, branch tees
and fittings are not modelled, and neither is electrostatic deposition.
Their size is not known in general. They are an unresolved model uncertainty
and are not part of any reported interval. `description` holds free text on
material and fittings of an entry.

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
diameter outside the table is refused. A diameter within eight units in the
last place of an end, the round-off of a unit conversion, is read at that
end. The kernel reads the efficiency only at diameters that the classifier
passes, so the table needs to cover the classifier response, not the wider
support search.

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

### Scan clock and classifier transit

A database record of the wide-range scan mode stores one count array that
covers a low-voltage hold, the exponential ramp and a high-voltage hold. The
stored scan time is the duration of the whole array, which the reader checks
against the array length.

| Quantity | On the clock of the count array |
| --- | --- |
| Low hold | time 0 to `low_hold_s` |
| Ramp | starts at `ramp_start_s`, lasts `ramp_duration_s`, the count duration less both holds |
| High hold | end of the ramp to `count_duration_s` |
| Exit time t_e of a bin | bin center less the downstream delay (3082 manual, Eq. B-9), the logged delay plus the split-flow delay below |
| Transit time t_f | pi (r2^2 - r1^2) L / (Q_sheath + Q_aerosol), registry geometry and scan flows (SMPS software manual, p. 4-8) |
| Averaging window w | 2 c t_f under `laminar_lag_average`, t_f under `plug_transit_average`, none under `static` |

- **Scan mode.** Every record carries its mode and only the wide-range mode
  is read. The normal mode follows Eq. B-8 of the 3082 manual and has another
  layout of the count array, so it is never read on the wide-range clock.
  Without `inputs.record_ids` a normal-mode record goes to `excluded` with
  reason X7 and gives no timing evidence. Named by its id it is refused. A
  record of an unknown mode or without a mode is refused.
- **`dma_scan.model`.** The classified mobility follows the field averaged
  over the preceding transit (Wang and Flagan 1990, Eqs. 19-20, p. 233).
  Their trajectory result holds for any field history (Eqs. 9-11), so the
  hold/ramp/hold integral of the recorded command is their Eq. 20 evaluated
  for that command, V_bar(t_e) = (1/w) integral of V from t_e - w to t_e.
  Eqs. 19-20 rest on plug-flow assumptions stated on p. 234, that the
  particle residence time equals the mean fluid residence time and that
  only the particles entering at one time reach the slot at the exit time.
  The laminar window below is the approximation used where the velocity
  profile is not uniform.
  Inside the ramp the average equals a lag of tau_r ln(b / (1 - exp(-b)))
  with b = w/tau_r and tau_r the ramp time constant, which tends to w/2 for
  a slow ramp.

  | Model | Window w | Use |
  | --- | --- | --- |
  | `laminar_lag_average` | 2 c t_f | Default |
  | `plug_transit_average` | t_f | Diagnostic, the plug convention of the instrument export |
  | `static` | none, commanded voltage at t_e | Diagnostic |

- **Laminar factor c.** Under the annular Poiseuille profile (Mamakos et al.
  2008, Eqs. 10a, 11a-11b), at a fixed voltage omega = (r/r2)^2 falls
  linearly in time, so a path from flow fraction F_i to F_o takes
  t_f (omega_i - omega_o) / ((1 - g)(F_o - F_i)) with g = (r1/r2)^2. Its lag
  weights each moment along the path by the axial velocity. c is the mean
  over F_i uniform in the aerosol band and F_o uniform in the sample band
  (sheath plus aerosol less excess flow, the aerosol flow of a closed sheath
  loop when no excess flow is resolved), by Gauss-Legendre rules of 16 and
  24 points. This path average approximates the centroid lag of the
  transfer function, which also weights each path by the Jacobian of its
  entry time (0.3854 against 0.3856 at 2.5/0.3 L/min). A window of 2 c t_f
  gives the path-average lag to first order in t_f/tau_r, and plug flow
  gives c = 1/2.

  | Sheath / aerosol flow (L/min), 3081A | c | Evidence |
  | --- | --- | --- |
  | 2.5 / 0.25 | 0.3893 | 1/2 - c = 0.1107 of t_f, against 0.1101 of t_r from the constant term of Collins et al. (2004, Eq. 7, p. 850, Table 3, p. 847), within 0.53 percent. This checks the slow-ramp constant at 10:1 only |
  | 2.5 / 0.3 | 0.3856 | |
  | 15 / 0.3 | 0.4181 | |

  At t_f/tau_r = 0.05 the lag moves the median mobility by -0.55 percent,
  against -0.6 percent in Mamakos et al. (2008, Fig. 5). Against an
  independent laminar trajectory calculation the window lag agrees within
  0.01 s over the 83 tested interior settings of the recorded scans, seven
  of them a fixture of `TEST_INV_IMPORT` with that tolerance. Diffusion does
  not move the peak (Dubey and Dhaniyala 2011, Fig. 4a), so the lag holds
  for the diffusing transfer function.
- **Laminar area (`dma_scan.area_correction`, off by default).** The up
  scan also changes how many particles of one mobility the classifier
  passes. In the ramp interior the time area of the scanning transfer
  function is f times that of the fixed-voltage one, so counts read with
  the fixed-voltage area give a number concentration high by f
  (N_corrected = N/f). This is the concentration correction of Collins et
  al. (2004, Eq. 9, p. 850, coefficients in Table 3, p. 847). f is reported
  for every laminar observation and kernel (`area_factor_1`). With the key
  true, the kernel multiplies each classifier-exit source cell, before the
  downstream delay and mixing, by the area factor of the mobility it
  classifies (`area_scale_1`).
  - *Why not their polynomial.* Table 3 is fitted for the 3081 geometry at
    a flow ratio of 10 and 2.5 L/min, over t_r/tau up to 2.5. Other flow
    ratios need a separate calculation. The recorded settings span flow
    ratios of 8 to 50 and t_f/tau_r of 0.03 to 0.66, where the polynomial
    gives 25 to 50 percent less than the trajectory result, so f is
    computed for each scan from its own flows and ramp.
  - *How f is computed.* The exact interior area under the stated ideal
    equations, evaluated numerically. With s = (t_e - t)/tau_r, a path from
    omega_i at the inlet to omega_o at the outlet follows
    omega = omega_o + P (1 - exp(-s)), P proportional to the exit voltage.
    The axial equation gives t_f/tau_r as the integral of u over s from 0 to
    -ln(1 - (omega_i - omega_o)/P), u the axial velocity over its mean
    (Mamakos et al. 2008, Eqs. 4a-4b, 10a, 11a-11b). One bisection in P is
    made for the path from the outer wall and one for the path from the
    inner edge of the aerosol inlet. Flux is conserved from inlet to outlet,
    so at outlet fraction F_o the time area is tau_r ln(P_wall/P_edge),
    against tau_r ln(F_o/(F_o - F_a)) at a fixed voltage. Both are averaged
    over the sample band (Gauss-Legendre rules of 24 and 48 points). To first
    order f = 1 + K t_f/tau_r, with
    K = 0.0520 at 2.5/0.3 L/min and 0.0728 at 15/0.3. Beyond t_f/tau_r of
    about 2.5 a particle from the outer wall cannot reach the outlet, f is
    reported as NaN and the switch refuses the scan.
  - *Where it applies.* At the ends of the ramp the same two edge paths
    are traced back through the recorded command, low hold, ramp and high
    hold. A path from omega_i to omega_o that leaves at t_e follows
    omega(t) = omega_o + A (Y(t_e) - Y(t)), with Y the time integral of the
    command and A = k Z, and the time integral of u from its entry to t_e
    equals t_f (Wang and Flagan 1990, Eqs. 9-11). The edge paths are solved
    at 41 exit times over two transits after each end of the ramp. In
    between they scale with the ramp, and in the holds the static values
    hold.
    - At outlet fraction F_o a mobility leaves between the exit times at
      which the edge path and the wall path need it. A kernel cell at its
      averaged voltage V transmits the box (1 - g)(F_o - F_i)/(V t_f).
    - The factor of a mobility is the ratio of the two transmission times
      over the cells' exit times, summed over the sample band. Each cell
      takes the factor of the mobility at the middle of its box.
    - This makes the counts of every mobility over the record right to
      zeroth order in the box width. Against an independent laminar
      trajectory generator the counts of broad distributions, interior
      peaks and peaks at the ramp end agree within 0.03 percent. Narrow
      peaks (GSD 1.05 to 1.08) within about one transit after the ramp
      start keep up to 0.07 percent at t_f/tau_r 0.31. A rule by exit time
      is not enough. The factor by exit time first falls below one after
      the ramp start (about 0.996 at 2.5/0.3 L/min and t_f/tau_r 0.26), because those particles entered
      during the low hold, then rises to f within about one transit, and
      overshoots at the ramp end. A narrow peak there is placed by the
      kernel at slightly different exit times than the trajectories place
      it.
    - The source-cell test checks interior cell factors against f within
      1e-5 and the edge-path comparison `area_profile_gap_1` within 1e-6.
    - A mobility transmitted only within a constant-voltage hold, past its
      transient, keeps one. A mobility seen in a hold and at a ramp end
      takes the ratio of its whole record, so cells of a hold can differ
      from one.
    - Plug flow leaves the area unchanged (Wang and Flagan 1990, Eq. 24,
      p. 234), so the factor is one under `plug_transit_average` and
      `static`. Explicit cells carry no ramp and take one.
    - The reported calculations of Dubey and Dhaniyala (2011, Fig. 4b) show
      no change of area with diffusion, taken here as an applicability
      assumption for the diffusing kernel.
  - *Later broadening.* A model of the scanning broadening must carry this
    area in its own normalization and replace the factor, not multiply an
    area-correct transfer function by f again.

  | Setting (recorded scans) | t_f/tau_r | f - 1 |
  | --- | --- | --- |
  | 2.5 to 3 L/min, 120 s, tandem | 0.23 to 0.31 | 1.5 to 2.0 percent |
  | 2.5 to 3 L/min, 180 s, tandem | 0.14 to 0.22 | 0.9 to 1.3 percent |
  | 12 to 15 L/min | 0.025 to 0.066 | 0.2 to 0.5 percent |
  | 2.5 L/min, 14 to 965 nm, 180 s | about 0.39 | 2.5 to 2.8 percent |
  | 2.5 L/min, 14 to 965 nm, 120 s | 0.63 to 0.66 | 4.7 to 5.4 percent |

  The factor agrees with an independent laminar trajectory simulation over
  the 83 tested interior settings within 0.05 percentage points (largest
  difference 0.022, a fixture of `TEST_INV_KERNEL`), and gives 1.9387
  percent at 2.5/0.3 L/min and tau_r = 28.76 s. The apparent contradiction
  between the nonuniform-flow studies disappears when their integration
  variables match. Collins et al. (2004, Fig. 16) give a larger number
  after inversion. Mamakos et al. (2008, Fig. 5, pp. 237-238) give a
  slightly smaller area over linear mobility normalized by the plug value,
  and the time area is the 1/x-weighted integral of the same transfer
  function, larger at the same t_f/tau. Dubey and Dhaniyala (2011, Eq. 15,
  p. 1038) give a larger arrival-time area for flow ratios of about 3 to 20
  with the particle residence time of their trajectories. The uniform-flow
  result of Wang and Flagan supplies the area-neutral limit. The records
  hold the low hold, the up ramp and the high hold, and the down retrace is
  not counted, so the down-scan row of Table 3 does not apply. The
  trajectory equations assume fully developed flow without entrance or exit
  regions.
- **Covered history under the laminar window.** The kernel needs the
  command over the window w before each exit time. The mask keeps the full
  column transit t_f, as under plug flow, a margin of (1 - 2c) t_f beyond
  the window, 2.0 s at 2.5/0.3 L/min. A limiting trajectory can take longer
  than t_f during the ramp (9.015 s against t_f = 8.864 s at 2.5/0.3 L/min,
  tau_r = 30.17 s). The margin establishes coverage of the implemented
  averaging window. It does not establish a bound on every physical
  trajectory. The recorded low-hold margins, at least 3.01 s above t_f in
  the archived settings, provide separate support for retaining this mask.
  A hold bin is unchanged by the window only when its whole history lies
  in a constant-voltage hold. Early
  high-hold bins still average the end of the ramp. Near the start of the
  ramp the window gives a plug-shaped transition. In one example at
  2.5 L/min the laminar lag there is 0.955 of its interior value, about
  0.15 s over one t_f of bins, most of which the mask leaves out.
  Against the plug convention the laminar lag raises dm by 1.4 to 2.3
  percent at 2.5 L/min sheath flow and 0.2 to 0.3 percent at 15 L/min,
  which enters the calibration transfer of section 6.
- **One path, one delay, one transit.** A kernel row integrates the
  classifier-exit cells of the command over its detector interval, whether
  `scan_response.enabled` is on or off. Off means the downstream delay
  without mixing. The voltages of the observation at the bin centers are
  diagnostics.
- **Kernel draws.** The transit time, the window and the split-flow delay
  follow the flows of the draw. Holds, ramp, voltage limits, the logged
  delay and the tube segments stay fixed.
- **Split-flow delay.** A make-up line joins the counter flow at a tee
  after the classifier outlet, so the tube before the tee runs at the
  classifier aerosol flow Q_a and the rest at the counter inlet flow Q_c.
  The instrument software computes its delay for the whole tube at Q_c
  (SMPS software manual, pp. 4-8 to 4-9). Each scan keeps its own logged
  delay and logged flows, which do not all follow one formula, and the delay
  adds only f L A (1/Q_a - 1/Q_c), with f L the tube before the tee
  (`dma_scan.split_length_cm`, or L less `dma_scan.tee_length_cm` when that
  key is empty), L the recorded tube length and A the bore area
  (`dma_scan.split_bore_cm`, 0.483 cm, the inner diameter of the conductive
  tubing 3001788, 0.19 inch, manufacturer specification, the value the
  instrument software uses, SMPS software manual, p. 4-9). The tube after
  the tee is `dma_scan.tee_length_cm`, the length of tube between the
  make-up tee and the counter inlet of the setup. The 13 cm of the example
  are a project default for the setup the example describes, with 29 cm
  before the tee in a 42 cm tube, and another setup sets its own length. The
  tube before the tee is either `dma_scan.split_length_cm` or, when that key
  is empty, the recorded tube length of the scan less the tee length. With
  both keys the two must sum to the recorded tube length within 0.5 cm, half
  the centimetre to which it is entered, so the sum compares the record with
  the configuration. With the tee length alone one procedure serves scans
  recorded with different tube lengths. The configuration then does not
  state the total, so the recorded length is not checked against it and is
  taken as it stands, and only a recorded length below the tee length stops
  the run. A wrong recorded length therefore gives a wrong segment before
  the tee, and the agreement of the delay with the generated tubes does not
  test the record. The recorded delay of the instrument holds the whole tube
  at the counter inlet flow plus a detector part (3082 manual, 2016, Eq.
  B-9). The correction adds A x (1/Q_a - 1/Q_c) for the length x before the
  tee.

  | Recorded tube (cm) | Before the tee (cm) | Whole tube at 0.6 L/min (s) | Added delay at 0.3 L/min (s) |
  | --- | --- | --- | --- |
  | 34 | 21 | 0.623 | 0.385 |
  | 42 | 29 | 0.770 | 0.531 |
  | 44 | 31 | 0.806 | 0.568 |

  The mean residence time of a tube part is its volume over its flow for any
  steady velocity profile. A bore of 0.500 cm in place of 0.483 cm adds 0.07
  to 0.10 s of tube transit, and moving the tee by 3 cm at a fixed total
  length changes the delay by about 0.055 s. With both length keys empty the
  logged delay is used as it is. Each observation keeps its segments, the
  mode and the recorded delay less the whole-tube transit (`split_flow`).

  Compatibility. The checks of the two length keys, the bore and the
  recorded tube are stricter than before.

  - Newly refused. A negative recorded tube length was accepted when the
    segments still summed to it within 0.5 cm. A recorded tube of -0.1 cm
    with both segments 0 is one case.
  - Refused earlier or with another message. A negative or not finite length
    and an infinite bore were refused before in the tube delay and are now
    caught first, each with the message of its own check. The messages for a
    missing bore and for a missing recorded tube name what is needed. A
    single split length without a tee length has a new message. In a database
    campaign a segment sum that does not match the recorded tube stops the run
    in the campaign step (`campaign_steps:SplitDelay`), before the observation
    is built.
  - Order. With both lengths empty nothing is configured and no check runs. A
    single split length is refused first. Otherwise the checks run on the two
    lengths, the bore and the recorded tube, then the sum or the tee length,
    so an invalid length is reported before an invalid bore.
  - Classes. Numeric inputs of single or integer class are converted to double
    before the arithmetic.

  The numerical results of a valid explicit configuration given as double
  are those of the earlier calculation.
- **`dma_scan.prehistory`.** The record does not say what the voltage was
  before its first bin. `mask` (the only value) leaves out every bin whose
  response reaches before the count array. The part of a detector interval
  that left the classifier before the first covered exit time is its
  uncovered response. It is left out of the kernel row, never given to
  another cell, and reported as the mass deficit `uncovered_max_1`. Hold bins
  with a covered history stay, as repeated observations of the response at
  the end voltage.
- **`dma_scan.uncovered_response_max_1`.** A bin is used when its uncovered
  response is at most this share, in [0, 1), which the loader enforces. The default of 1e-8 is a
  numerical omission budget, not a physical limit, and equals the row-sum
  bound of the response operator. A larger value keeps more of the ramp start
  and needs its own sensitivity bound.
- **Draw envelope.** One mask serves every kernel draw. It is evaluated at
  the longest transit, the longest downstream delay and every mixing time
  that the terms `dma_sheath_scale_1`, `dma_aerosol_scale_1`, `tau_s_s` and
  `delay_offset_s` of `uncertainty.kernel_term_ranges` allow. A common mask
  needs a finite support for each of these terms, so the project requires a
  distribution of finite support on them, with independently justified
  limits, and the envelope is that support. This is a project constraint
  for the mask, not a requirement of GUM or JCGM 101, which assign a
  Gaussian when only an estimate and a standard uncertainty are known
  (JCGM 101:2008, 6.4.7.1).

  | Information in hand | Distribution and parameters | Envelope | Source |
  | --- | --- | --- | --- |
  | Limits only | `uniform`, [a, b] | [a, b] | Rectangular when only bounds are known, GUM (JCGM 100:2008) 4.3.7, JCGM 101:2008 6.4.2 |
  | Sum of two independent bounded parts, `delay_offset_s` only | `trapezoid`, [a1, b1, a2, b2] | [a1 + a2, b1 + b2] | JCGM 101:2008 6.4.4 |
  | A Gaussian parent and stated physical limits | `truncated_normal`, [parent_mean, parent_sd, lower, upper] | [lower, upper] | Project option. A Gaussian conditioned on the limits, the posterior of a uniform prior over the limits and a Gaussian likelihood of known variance (JCGM 101:2008, 6.2.2) |

  A truncated normal is drawn as X = mu + sigma Phi^-1[Phi(alpha) +
  q (Phi(beta) - Phi(alpha))] of the quantile q, with mu and sigma the
  parent mean and standard deviation, alpha = (lower - mu)/sigma and
  beta = (upper - mu)/sigma, so every draw lies inside its limits. Its own
  mean and standard deviation differ from parent_mean and parent_sd. The
  loader refuses a plain `normal` on these fields. The example draws the
  sheath flow scale on [0.98, 1.02] and the aerosol flow scale on
  [0.95, 1.05], project assumptions based on the deviations from the
  setpoint that Wiedensohler et al. (2012, Sect. 3.1.3, pp. 662-663, and
  Appendix A4, p. 679) recommend for operation, 2 and 5 percent, not
  calibration error bounds. The mixing time on [0.233, 0.39] s is likewise
  a project assumption spanned by the two published constants. A draw
  outside the envelope is refused, a check that should never fire, and is
  never dropped or drawn again. The observation
  saves the bound, the kept bins, the longest transit and the envelope, and
  a campaign scan carries them in its flags.
- **Explicit cells.** Cells supplied with an observation (`history_edges_s`,
  `history_voltage_v`) are steady before the first cell only when the
  observation declares `history_initial_steady_1`.
- **Hold convention.** In this scan mode the instrument holds each end
  voltage for the transit time plus 3 s, rounded up. The reader checks each
  recorded hold against it and reports the result in `hold_check`. This is an
  acquisition convention, not a physical law, and the recorded holds are
  always the ones used. A record whose hold differs is read and flagged. A
  record without a positive flow has no transit time and is not checked,
  which is not a disagreement.
- **Delay adjustment.** The manual describes the adjustment as a fine tuning
  that most users leave at zero (SMPS software manual, pp. 4-7 and 4-8). Its
  place on the wide-range clock is not documented, so a nonzero value is
  refused.
- **Exports.** Route B keeps the diameter axis of its export. No scan timing
  is applied to it.
- **Limit.** The laminar window and the area factor give the shift in
  location and the change in area (the latter off by default). The laminar
  profile also broadens the
  scanning transfer function, by about 1 percent in the width of a narrow
  peak at 2.5 L/min sheath flow (Mamakos et al. 2008, Figs. 3 and 5, and
  Dubey and Dhaniyala 2011). The broadening is not built.
- **Validation.** Two rows of the validation suite check this clock
  against counts computed without the history helper and the kernel
  assembly (section 17). `recorded_scan_clock` averages the command over the
  plug transit, `recorded_scan_clock_laminar` follows particle paths through
  the laminar column and checks the default model.

## 6. Calibration factor k(dm)

k(dm) is the effective density that the AAC and the DMA give for a reference
aerosol over its material density. Every measured effective density is divided
by it once (Kiasadegh et al. 2026, Eqs. 33-34). `calibration.k_dm.curve` names
the curve, and `calibration.k_dm.enabled` false applies no factor.

| Curve | k(dm), dm in nm | Range | Reference tests |
| --- | --- | --- | --- |
| `santovac_dos` | 0.97713 + 0.04548 ln(dm / 100) | 45 to 600, constant at 0.9408 below and 1.0586 above | Santovac and DOS droplets, four studies |
| `peg_200` | 1.27 - 3.598 dm^-0.8376 | 21.8 to 596, continued by its formula outside | PEG-200 droplets, Sapkota et al. (2025, Aerosol Sci. Technol. 59, 1053-1064, Supplement S3, Figure S3) |

The key has no default. The shipped example names `santovac_dos`. With the
factor switched on, `INV.CALIB_K` stops on a configuration without a name and
lists the two curves. The two tandem drivers ask more, the procedure file itself
has to name the curve. A file that takes its settings through `extends` would
otherwise change its curve with the file it extends, and the two curves differ
by 22 percent in density at 100 nm. The result tables, the fit tables and the
run records carry the curve (`k_curve`), the switch (`k_enabled_1`) and the form
of the uncertainty (`k_uncertainty_mode`), so each can be read alone.

No diameter is dropped with either curve. One outside the range keeps its value
and is flagged.

Choice of `santovac_dos`. The droplets of both oils are spheres of known
density, and four studies have classified them with an AAC followed by a DMA.
A factor from several studies carries the spread between laboratories and
instruments, which a single test cannot show. The sizes and factors were
taken from the tables and figures below, and one line k = a + b ln(dm / 100 nm)
was fitted to each study by least squares, evaluated with the slip correction
of Kim et al. (2005) and a mean free path of 68 nm.

| Study | Aerosol, tests | Diameters (nm) | a | b |
| --- | --- | --- | --- | --- |
| Kiasadegh et al. (2026, doi:10.1080/02786826.2026.2659050), supplement Tables S6 and S10 | DOS and Santovac, 26 means of four | 46 to 488 | 0.99539 | 0.06779 |
| Sapkota et al. (2026, doi:10.1016/j.jaerosci.2026.106768), supplement Figure S2 | Santovac, 15 | 34 to 499 | 0.91723 | 0.05444 |
| Johnson et al. (2020, doi:10.1016/j.jaerosci.2020.105526), Figure 6 | DOS, 6 | 46 to 598 | 0.99973 | 0.06337 |
| Tavakoli and Olfert (2014, doi:10.1016/j.jaerosci.2014.04.010), Figures 3b and 4 | DOS, 8 | 88 to 770 | 0.99618 | -0.00369 |

The curve is the mean of the four lines. Each study counts once, whatever its
number of tests, because the tests of one study share its instruments and
flows. The line in ln(dm) is the simplest form that follows the rise with
diameter in three of the four studies. The ends of 45 and 600 nm are a project
choice with a stated criterion. One study alone has tests below 46 nm, one
alone has tests above 598 nm and none reaches past 770 nm, so the slope is not
continued past the diameters that more than one study covers. No measurement
shows a bend there.

Choice of `peg_200`. It serves an analysis based on the PEG-200 tests, which
come from one study. The curve lies 1.25 to 1.30 times as high as the Santovac
tests of Sapkota et al. (2026) between 50 and 490 nm. The range spans its
smallest and largest points. The keys `offset`, `coefficient`, `exponent`,
`range_nm`, `diameter_unit_nm`, `reference_material`,
`reference_density_kg_m3`, `operating_condition`, `source_id` and `data_file`
of `calibration.k_dm` describe this curve and are read for it alone.
`source_id` identifies the calibration record, which the example does not
include, and `data_file` names the reference points or their covariance when
they are available.

`calibration.k_dm.uncertainty` is empty in the example. A number in it is the
relative one-sigma calibration uncertainty of the campaign, one variable shared
by every density, doubled outside the range of the curve. `INV.main_inv_tandem`
carries this form alone and stops without a number. With the key empty
`santovac_dos` has the uncertainty below, and `peg_200` takes one from its
`data_file` or has none.

Uncertainty of `santovac_dos`. The true factor is k (1 + e), with

e = c1 z1 + c2 z2 + ca ua + cm um + ce ue.

One set of the five variables holds for every density that the factor divides,
at all diameters and in all conditions. The coefficients change with diameter
and with the resolutions of the two classifiers, sheath over aerosol flow. Here
x = ln(dm / 100 nm) with dm held to 45 and 600 nm.

| Part | Coefficient | Variable |
| --- | --- | --- |
| Level of the studies | c1 = (0.04470 - 0.00617 x) / k | z1, standard normal |
| Slope of the studies | c2 = 0.03665 x / k | z2, standard normal |
| Resolution of the AAC | ca = fa / f0 - 1 | ua, uniform on [-1, 1] |
| Resolution of the DMA | cm = fm / f0 - 1 | um, uniform on [-1, 1] |
| Ends | ce = (0.97713 + 0.04548 ln(dm / 100 nm)) / k - 1 | ue, uniform on [-1, 1] |

- Studies. The covariance of the four levels and slopes of the table above,
  times 1 + 1/4, is the variance of a further instrument about their mean. c1
  and c2 are its triangular factor. For a 95 percent interval z1 and z2 follow
  Student's t with 3 degrees of freedom, four studies less one, both divided by
  one common root of chi-square over 3.
- Resolution. The tests of Kiasadegh et al. (2026) used resolutions of 7, 18
  and 45, the same for both classifiers, so they do not say which classifier
  causes the change of k with resolution. Six forms were compared, three shapes
  fitted to the 26 means by least squares, each read at the resolution of
  either classifier. With y = ln(dm / 100 nm) held to 45.625 and 487.525 nm and
  r = ln(R / 18) held to R of 7 and 45, the two kept are
  fa = 0.99404 + 0.07287 y - 0.01605 y^2 - 0.03192 ra - 0.02438 y ra and
  fm = 0.98354 + 0.07367 y - 0.04007 rm, and f0 = 0.99539 + 0.06779 y is the
  line of the same means in diameter alone. The two were kept for sweeps whose
  AAC resolution rises and whose DMA resolution falls with diameter. They are no
  envelope of the six forms. The uncovered share is the departure of the
  farthest form from f0 less that of the farther of the two. On 96 tandem
  setpoints of soot, with AAC resolutions from 7 to 50 and DMA resolutions from
  8 to 50, it is above zero at 15 and at most 0.74 percent of k, and at most 1.1
  percent for a single scan. It is no part of the SD. At resolutions that were
  not checked it can be much larger, up to 5.3 percent of k at 600 nm with a DMA
  resolution of 45, so a sweep run in another way needs this choice checked.
- Ends. The part is zero from 45 to 600 nm and is the departure of the continued
  line from the constant one beyond.
- Uniform variables. For the last three parts only the limits of the effect are
  known, which is the case for an even distribution between them (JCGM
  100:2008, 4.3.7). Its variance is one third.

The relative SD is sqrt(c1^2 + c2^2 + (ca^2 + cm^2 + ce^2) / 3). In percent, for
equal resolutions of both classifiers,

| Resolution | 45 nm | 100 nm | 200 nm | 400 nm | 600 nm | 1600 nm |
| --- | --- | --- | --- | --- | --- | --- |
| 7 | 6.3 | 5.1 | 5.5 | 6.6 | 7.4 | 7.8 |
| 18 | 6.3 | 4.6 | 4.8 | 6.1 | 7.2 | 7.6 |
| 45 | 7.1 | 5.7 | 6.0 | 7.8 | 8.9 | 9.2 |

A number in `calibration.k_dm.uncertainty` takes the place of the five parts.
Both tandem drivers then give a warning, the part columns stay empty, and every
product says `single_value` in place of `five_parts`.

`INV.CALIB_K` returns the SD and the five coefficients when the resolutions are
passed as its third argument, and `INV.main_peak_tandem` writes them in every
row. The coefficients of a scan are exact. Those of a setpoint with several
scans, and its SD, are an approximation, and the `notes` column says so. The
density of a setpoint is the geometric mean of its scans. Each variable perturbs
every scan at its own diameter and resolutions, the perturbed densities are
averaged in the same way, and the coefficient is half the difference between the
variable at +1 and at -1. Several variables at once add terms of second order
that one set of coefficients does not hold. They reached 0.02 percent of the
density on 260 tandem scans of soot with the source variables at 2. A reported
quantity is sampled through the scan rows, with the worked example of
[the guide](../../docs/inversion.md#uncertainty-of-kdm-in-a-derived-quantity).
A single configured value is averaged over the scans. That is an approximation
of first order as well where the value is doubled for a part of them, and
`notes` says so. A resolution that is not
recorded leaves its part and the SD empty, and the row stays with the flag
`k_resolution_missing`.

For a quantity of several densities, such as a ratio or the exponent of a
power law, draw the five variables once per sample, divide the density of every
scan by its own 1 + e, average the scans of each setpoint and recompute the
quantity. The SDs alone do not give it, since the parts
tilt the densities against diameter. In the tail of Student's t, 1 + e can reach
zero, so a sampler sets a lower limit and counts how often it acts.

Calibration transfer. k(dm) is applied unchanged. If a calibration diameter
moves from d_o to d_n at a fixed aerodynamic setpoint, the consistent factor
is k_n(d_n) = k_o(d_o) d_o^2 Cc(d_o) / (d_n^2 Cc(d_n)), with the diameter
argument changed as well. The scan settings and the diameter conventions of
the reference tests are not all reported, so the factor cannot be uniquely
transformed. Using it with the
diameters of this package is a conditional calibration-transfer assumption.
The existing calibration uncertainty has not been demonstrated to cover this
transfer, and no term is added for it. Every result carries it as an
unresolved systematic limit, shared by all scans of one calibration. The
driver saves it as `metadata.calibration_transfer` in the validation file and
the private file and as `calibration_transfer` in the run record, with the
name of the curve, or `calibration.k_dm.source_id` for `peg_200`, and without a
number.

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
The 2D grid starts at 24 points per decade, a provisional working value
chosen for the tandem sweeps (section 18, grid refinement).
`grid.grid2d_points_per_decade` is the default of every 2D grid, also of a
call of GRID_RULE outside the tandem driver, which has neither the
refinement cap nor the withholding of rows of that driver. At fixed bounds
twice the resolution gives about four times the cells and about sixteen
times the storage of a dense covariance. A grid in effective density and mobility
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

The first candidate of the `non-neg` solve (`INV.LSQ`) comes from two
phases (`lsq_block`).

| Phase | What moves | Ends when |
| --- | --- | --- |
| Block exchanges | Every free coordinate with a negative value and every bound coordinate with a gradient beyond its allowance change sides at once, in the manner of block principal pivoting (Portugal et al. 1994; Kim and Park 2011, Algorithm 1) | No coordinate is on the wrong side, or three exchanges in a row bring no new lowest count of such coordinates |
| Single steps | One coordinate per step from the last iterate with its negative entries set to zero, in the manner of the active-set algorithm NNLS (Lawson and Hanson 1974, Ch. 23). They follow exchanges that ran out of patience, and exchanges that left a coordinate at zero that still asks to enter | No coordinate at zero asks to enter, none of those left can enter, or the step limit is met |

What holds, and under which condition.

- Block exchanges need not keep x feasible or lower the objective. They
  end after finitely many exchanges, because the lowest count of
  wrong-sided coordinates is an integer that must fall within four
  exchanges.
- In exact arithmetic a single step keeps x feasible and does not raise
  the objective. A step of zero length leaves it unchanged. The first
  iterate of this phase, the clipped block iterate, carries no such
  property over from the exchanges. Nothing enforces descent in floating
  point.
- The combination is a project construction. The convergence results of
  its sources are not claimed for it.

How it is computed.

- Inputs. Real arrays of class double, full or sparse. The arithmetic
  and its rounding bound are those of binary64, so another class ends as
  `numerical`.
- Scaling. Rows of a that are entirely zero stay out of the scaled
  system, since their data can reach no x and add nothing to the gradient.
  Powers of two bring the largest entry of a and of b on the other rows to
  [1, 2) before any gradient or allowance is formed. The scaling is used
  only when every scaled entry returns to the given one exactly. x is
  returned to the given units at the end.
- Solves. Each free set is solved by a QR factorization with column
  pivoting of the triangular form of [a b]. Normal equations are not
  formed.
- Allowance. A bound coordinate takes part in an exchange where its
  gradient exceeds eta c_j beta, with c_j the norm of column j, beta the
  norm of the part of b inside the column space of a and eta = gamma_10
  in the notation of Higham (2002, Lemma 3.1). The column space comes
  from a QR factorization with column pivoting of the triangular form,
  with the tolerance of the built-in rank applied to its diagonal, so
  data that no x can reach do not enter beta, with or without full column
  rank. The allowance is a project tolerance on the optimality
  conditions. Its form follows the columnwise backward error of a
  least-squares solve (Higham 2002, Thm. 20.3). The ten is a project
  choice shared with the columnwise KKT test below. No theorem is claimed
  for it, and
  a point inside the allowance is not shown to be the minimizer of a
  nearby system. A result is called converged only when no coordinate at
  zero has a gradient beyond it.
- Small coordinates. The allowance is relative to the reachable data as a
  whole, so a small coordinate beside a large one can lie inside it
  although the data determine its gradient. A coordinate at zero
  therefore also asks to enter where its gradient exceeds the rounding
  bound of its own evaluation in binary64, gamma_k |a_j|'(|b| + |a| x)
  with k = 2 (m + n + 2) for m rows with response and n columns, plus
  4 m (n + 1) subnormals.

  | Choice | Basis |
  | --- | --- |
  | Form of the bound and k | Higham (2002, Lemma 3.1 and Eqs. 3.5 and 3.11). The gradient takes m + n + 1 rounding steps. Twice that count and two more cover the rounding of the bound itself while (m + n + 5) u <= 1/4, which the solver checks |
  | Subnormals | One for each product of the gradient and of its bound that can underflow, with entries below 2 after scaling |
  | A bound at all | Below it the sign of the computed gradient is not certified by this bound. An entering tolerance has this purpose in Bro and de Jong (1997) |
  | Acceptance | The coordinate enters by a single step and stays only if its solve returns it positive (Lawson and Hanson 1974, Ch. 23) |
  | Repeated entries | At the computed x a gradient above its rounding bound is a descent direction. The solve on the enlarged free set need not return a step that the arithmetic resolves as a decrease, and the allowance is a project allowance, not a bound on the error of that solve, so inside the allowance entries can repeat. NNLS ends because, with exact solves and a strict decrease at every entry, no free set is solved twice and there are finitely many (Lawson and Hanson 1974, Ch. 23). A coordinate inside the allowance therefore enters only onto a free set that has not been solved before in the call |
  | A zero that is marked free | A coordinate that a solve returns at exactly zero is tested like a bound one |

  What this gives for data (1, 2^p) on two coordinates.

  | Columns | Small coordinate |
  | --- | --- |
  | One coordinate per row (the identity) | An exchange frees it up to 2^49, a single step beyond |
  | No shared row, rows mixed by the factorization | Freed in the same way. Its value carries the error of the solve, which grows with the large coordinate and exceeds the value from about 2^50 |
  | Every row shared (8 rows, entries of 1 and -1) | Freed by an exchange up to 2^49. From 2^50 its gradient is inside the allowance and inside its rounding bound, and it stays at zero. The stored data lose half of it at 2^53 and all of it from 2^54 |

  Both tests are normwise. They do not establish the accuracy of a single
  small coordinate.
- Result. After convergence one least-squares solve on the given columns
  of the final free set replaces x when it has full rank, only positive
  entries, so that its free set is the one already tested, and passes the
  tests of the coordinates at zero in its turn. A
  coordinate that was refused by its solve keeps that refusal only if the
  candidate equals the iterate it was refused at. Otherwise x stays the
  solution from the triangular form.
- Start. Every coordinate starts on the bound. The start input of
  `INV.LSQ` is checked and not used by this solve.

How it ends.

| Status | Meaning | `INV.LSQ` then |
| --- | --- | --- |
| `converged` | The returned x has no negative entry and no coordinate at zero with a gradient beyond its allowance. Every coordinate at zero with a gradient beyond its rounding bound would enter onto a free set that was already solved in the single steps of this call and left again. Stationarity of the positive coordinates rests on the solve | Passes x to the tests below |
| `step-limit` | Three single steps per column were counted before a further coordinate could enter | Has no first candidate, the retry follows |
| `stalled` | A coordinate at zero beyond its allowance came back from its solve nonpositive and no other coordinate can enter | Has no first candidate, the retry follows |
| `numerical` | a or b is not a real double array or not finite, a scaled entry does not return to the given one, an allowance lies below its floor, the system is too large for the rounding bound, or a solve, a gradient or the return of x to the given units is not finite or not exact | Has no first candidate, the retry follows |

- Limits. Three exchanges of patience is the value of Kim and Park (2011,
  Algorithm 1). Three steps per column is inspired by the limit of 3 n
  iterations of the NNLS routine of Lawson and Hanson (1974). This
  implementation counts moved coordinates, a different counter, so no
  property of that limit carries over. The step limit is tested before
  each entering coordinate, so coordinates that leave in between can
  carry the count past it. It bounds the work, it does not promise
  convergence within it.
- Floor. The allowance of every nonzero column must reach eta 2^-960. It
  is then a normal number, 2^64 times above the bound on a product that
  underflows.
- Inputs that end as `numerical` although a solution exists. Entries of a
  or of b on rows with response that lie about 2^1000 or more apart, a
  nonzero column or a reachable part of the data whose allowance falls
  below the floor, and a solution that the given units cannot hold.
- Retry. Where the first candidate is missing or refused, the built-in
  active-set solver runs after the warning `sootMosaic:LSQ:Retry`. Its
  result is judged by the tests below like every candidate.

A nonnegative solve (`INV.LSQ`) is admitted by one of two tests.

- Relative gradient. The magnitude of the largest projected-gradient
  component of a'(a x - b) over ||a'b||_inf, and the largest negative
  entry of x over ||x||_inf, must not exceed 1e-8 (`lsq_measure`). This is
  a relative projected gradient with the gradient at x = 0 as reference,
  the form of the stopping criterion in Kim and Park (2011, Sec. 4.2). A
  retry with the built-in active-set solver follows a first refusal.

  | Point | Rule | Reason |
  | --- | --- | --- |
  | Scale | Rows of a that are entirely zero are left out. Powers of two bring the largest entries of a and of b on the other rows to [1, 2) before the ratios are formed | The ratios do not change under exactly representable powers of two (a by 2^p, b by 2^q, x by 2^(q-p)), so the measure gives such multiples the same value, and a wrong point cannot pass this test because the system is small or large. The whole sequence is not invariant, since the scaling of the KKT test below can overflow at large scale |
  | No data on any row with response | Zero passes, every other candidate is refused | Zero is then the exact minimizer |
  | Arithmetic that cannot be trusted | The candidate is refused where a scaled entry does not return to the given one, and where the m (2 n + 1) subnormals that underflow can cost exceed one unit roundoff of the largest component of a'b. A computed zero of a'b falls here, since cancellation and underflow give it as well | A refusal leaves the decision to the next test |
  | Reported value | `info.optimality_1` is the same pair of ratios with one as the least value of both scales | The two agree up to rounding where the largest component of a'b is at least one, x has no negative entry, the evaluations are finite and representable and the measure gives no refusal. At a = b = 2^600 and x = 0 the reported form gives zero and the measure one |
- Columnwise KKT. It is tried only after the retry also fails the relative
  gradient test, so every solve the first test admits keeps its result.
  The result must have no negative entry. Rows of a that are entirely
  zero are left out with their entries of b, since no x reaches them, and
  a zero matrix accepts every x without a negative entry. Each free
  coordinate (x_j > 0)
  needs |g_j| <= T_j and each coordinate on the bound needs g_j >= -T_j,
  the KKT conditions of Boyd and Vandenberghe (2004, Sec. 5.5.3). The
  allowance is T_j = eta c_j (R + (1 + eta) D) + e_g,j, with c_j the norm of
  column j, R a bound on the residual norm, D the sum of c_k x_k over the
  free columns plus ||b|| and e_g a bound on the rounding of the computed
  gradient (Higham 2002, Lemma 3.1). The solve term has the form of a
  columnwise backward error eta on the p free columns (Higham 2002,
  Thm. 20.3). With no free coordinate eta = 0, otherwise eta = gamma_10,
  with gamma_k = k u/(1 - k u) and u = 2^-53.

At extreme exponent range the sequence can refuse a point that is
correct. The measure refuses where the entries do not fit one power of
two, and the scaling of the KKT test can overflow. With a = 2^-600 (1, 1, 1),
b = (2^500, -2^500, -2^-600) and x = 0, the exact minimizer, both tests
refuse and `sootMosaic:LSQ:Optimality` is raised. The refusal is
conservative, it does not say that the candidate is wrong.

eta = gamma_10 is a project default accuracy policy, not a bound on the
backward error a particular solver can leave. Worst-case bounds grow with
the dimensions, as gamma(c m p) for an unstated constant c, and at the
column norms of whitened kernels with prior rows such an allowance admits
half or double the solution. The policy of 10 unit roundoffs per free column
refuses those. Where a bound product would underflow before it meets a
large factor, the KKT test refuses.

The principal allowance terms transform consistently under equivalent
scaling. Floating-point verdicts can differ near the acceptance boundary or
arithmetic range limits, and unsafe evaluation refuses the extension. A
result admitted by the second test is an approximate KKT point. It does not
certify the accuracy of every coordinate, which along weak directions of an
ill-conditioned kernel can be much worse than the gradient suggests.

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
(0.05). That fraction comes from the fitted lognormal parameters, not from
the grid, so it holds when the grid ends at the window top. A missing or
non-finite fraction also withholds the intervals. These intervals are conditional on the fitted population and its
support within the window. Averages use the two-sided 95 percent Student t
interval of the scan count on the common size support, without
extrapolation. The t interval allows for a standard deviation estimated from
few scans.

Above the window, the number and mass fractions up to `report.d_cap_nm` are
reported as one-sided upper bounds at `report.bound_level` (0.95) and labeled
exploratory, since the window channels constrain them only through multiply
charged particles. A bound at or above one is not reported. The peak fit
keeps its two-sided normal interval beside the bound as a sensitivity. The
one-sided peak-fit bound of the two fractions is not yet part of the
coverage validation.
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
standard deviation.

The predictive checks use the noise model and posterior of the fit.

- The global reference simulates Poisson counts plus any within-scan and
  common-scale repeat terms of the fit (Sipkens et al. 2023, Eqs. 5 and 6).
  The common scale S is gamma with shape 1/B and scale B for a between-scan
  variance B (project default), the simplest nonnegative law with mean one and
  variance B. A bin of mean mu then has variance mu + E[e(S mu)] + mu^2 B for
  within-scan variance e, and two bins covary by mu_i mu_j B. Only without the
  scale, at the true mean and with the unfloored variance, does each
  standardized squared residual have expectation one, and only before the
  refit.
- It holds the observation weights at the fitted solution and reselects lambda
  and the prior family in every replicate with the options of the run
  (`diagnostics.predictive_reference`). The `full` reference re-estimates the
  weights as well, by the two-pass rule with `variance.floor_counts`.
- The draw check samples the Gaussian posterior restricted to nonnegative
  values by truncated Gibbs (Bardsley and Fox 2012), never by clipping draws at
  zero. Draws are conditional on the selected lambda and family unless lambda
  nodes with their probabilities, or validated draws, are supplied. An
  unresolved sampler leaves the check unresolved, and a validation row counts
  it as incomplete, never as a trial. Supplied draws and nodes carry their
  conditioning text, and every result reports its posterior source and scope.
- The draw check compares Poisson deviances and refuses other noise models.

A drawn uncertainty term must move
the statistic it is meant to move. The correlation between the term and the
statistic over the outer draws is tested at
`diagnostics.term_response_level`. Terms reported without a claim, such as an
amplitude that the solution absorbs, are measured and never flagged.

A bin departs from the common profile of its repeat group when its
concentration lies more than `diagnostics.profile_departure_sd` Poisson
standard deviations from it. Poisson noise alone moves about 31.7 percent of
high-count bins beyond one standard deviation, so the departing share says
little by itself. A scan is reported and estimated alone when the chance of at
least its number of departing bins under Poisson noise, from the exact
exceedance probability of each bin, is below
`diagnostics.profile_departure_tail_probability_max`. This tail is
Poisson-binomial, one exceedance probability per bin. The setting is a
probability between 0 and 1. The default 0.05 is the five percent level of a
one-sided test, so a scan that follows its profile under Poisson noise is
flagged with probability at most 0.05, and the diagnostics tests check that
bound by summing the exact null distribution. The key
`diagnostics.profile_departure_share_max`, a share of bins, is retired. A
configuration that sets it is refused with the name of the tail-probability
key, and its value is never carried over. The rule treats the profile as known
and the bins as independent counts. A fitted profile and smoothing change that
chance, so the flag is a screen until it is calibrated under the full
repeat-profile fit.

Up and down scans and the two routes are compared at the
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
rows (`evidence_exact`, `charge_model_sensitivity`, `recorded_scan_clock`,
`recorded_scan_clock_laminar`) fail at every level.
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

The recorded scan clock row (`recorded_scan_clock`) checks the scan clock of
section 5 on counts that the row generates itself, without the history helper
and the kernel assembly of the package. Only the static physics is shared (gas
properties, charge fractions, static transfer function, losses and counting
efficiency).

| Part | In the row |
| --- | --- |
| Record | 60 s in bins of 0.1 s, low hold 14 s, ramp 40 s from 100 V to 3 kV, high hold 6 s, logged delay 1 s |
| Truth | lognormal of 4e5 cm^-3, median 115 nm, GSD 1.22 |
| Generator | full detector clock, voltage averaged over the plug transit window by quadrature, plug delay, first-order mixing, counts integrated over each detector interval. The row runs `plug_transit_average`, the model of its generator |
| Generating instrument | sheath flow 0.985 and aerosol flow 1.02 of the recorded flows, mixing time 0.33 s |
| Declared term ranges | sheath scale truncated_normal [1, 0.02, 0.92, 1.08], aerosol scale uniform 0.95 to 1.05, mixing time uniform 0.233 to 0.39 s |

The row is deterministic and passes when every check holds.

- **Recovery.** `OBSERVATION` reads the record, and the inversion with the
  kernel of the generating draw gives back number, median and GSD within 5e-4.
  Row and grid discretization leave errors near 1e-4. The kernel at the edge
  of the declared ranges, on the same bins, misses the median by 3e-2.
- **Mask.** The bins left out are those whose uncovered response exceeds the
  bound at the longest transit, computed in the row over 40 mixing times of
  the declared range.
- **Unrecorded voltage.** With another voltage held before the count array
  the kept bins change by less than the bound, and the bins left out change
  by more than half the peak count.
- **Uncovered response.** The share missing from every kernel row and
  `uncovered_max_1` equal the shares integrated in the row, at the generating
  draw and at the edge of the ranges.
- **Refusals.** A draw outside the declared ranges is refused. On a record of
  120 s in bins of 0.02 s, a sheath scale of 0.9973305 leaves a quarter of the
  first kept interval uncovered while its center stays covered, and is
  refused. With that scale declared and a bound of 0.3 the kernel reports the
  quarter and predicts 0.75 of the count of that bin.

The laminar clock row (`recorded_scan_clock_laminar`) checks the default
model `laminar_lag_average` on counts from particle paths through the
laminar column. It shares the truth, the generating instrument, the declared
ranges and the downstream delay and mixing of the clock row.

| Part | In the row |
| --- | --- |
| Record | 150 s in bins of 0.1 s, low hold 12 s, ramp 126 s from 100 V to 4 kV, high hold 12 s, logged delay 1 s. Transit over ramp time constant 0.26, inside the tested settings of section 5 |
| Generator | Paths traced back from each exit time and 12 outlet points of the sample band, radial drift under the recorded command (Wang and Flagan 1990, Eqs. 9-11) and axial motion in the annular Poiseuille profile (Mamakos et al. 2008, Eqs. 10a, 11a-11b). The flux density in stream function and time is conserved along a path, so an outlet point passes every mobility whose path starts in the aerosol inlet band. No diffusion |
| Kernels | the generating draw without diffusion, default and plug model |

Every comparison in time takes the laminar gap less the gap of the same
generator with a uniform velocity against the plug model, which is exact for
plug flow. That removes the discretization the kernel and the grid share.

- **Generator.** At a steady voltage the paths give the static transfer
  function without diffusion within 1e-3 (cell sum of 600 cells, 6e-4 here,
  3e-5 with four times the cells). With a uniform velocity the counts
  inverted under the plug model give back number, median and GSD within the
  5e-4 of the clock row.
- **Lag.** The count centroid under the default model is within 0.01 s of
  the generated one, the accuracy of the window (7.0 ms here).
- **Median.** Within 5e-4 plus 0.01 s over the ramp time constant, 7.9e-4.
  The plug model misses it by more than ten times that (2.0e-2).
- **Number and GSD.** The model leaves out the change of area and width of
  the scanning transfer function (Limit, section 5). The number must equal
  the truth times the count area of the generated over the predicted counts
  (1.016 here) within 5e-4, and the GSD the one from the extra count
  variance in time within 5e-4.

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

Dependency digest. The SHA-256 over a fixed set of files, hashed with line
endings normalized. The set is built into `RELEASE_GATE` and holds every file
whose change can move a number of the inversion.

| Part | Files |
| --- | --- |
| Package | every file of `+INV`, its `private` folder and its classes |
| Physics called from other packages | `TRANSP.CUNNINGHAM` and `TRANSP.FLPROPS` |
| Configuration resolution | `UTILS.LOAD_MAIN_INV_CONFIG`, `CONFIG_READ`, `CONFIG_MERGE`, `CONFIG_DATA_RULE`, `MODEL_PROFILE`, `MODEL_DEFAULTS`, `CALL_DEFAULTS` and `FILE_SHA256` |
| Validation sources | `UTILS.LOAD_DATASET_SOURCE`, `LOAD_VALIDATION_SOURCE` and `RUN_MAIN_VALIDATION` |
| Files the code reads | key dictionary and example configuration of `config/main_inv`, `config/instruments`, `config/profiles` and `config/sources` |

`gate.dependency_files` (empty by default) adds file patterns to that set and
never removes one. A file listed twice is hashed once, and a removed file
changes the digest. Changes to the README, the documentation and unrelated
packages do not change it.

Validation digest. A second SHA-256, over `QA.TEST_INV_COVERAGE` and its
`+QA/private/cov_*.m` files, binds a gate record to the scenarios, cases and
rules that produced it. The manifest names the rows and statistics only, so
a changed scenario (a phantom count, for example) leaves it equal. A record
of another validation digest is not accepted. The numerical checkpoints do
not hold this digest, so a change of the suite alone leaves them valid.

The configuration digest covers the sections named in
`gate.configuration_sections`, the `cpc`, `scan_response`, `dma_scan` and
`penetration` sections included. The full digest always holds `dma_scan`,
also under a configured list that leaves it out. Sample tubes and the charging temperature follow a data set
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
validated by the coverage counts of the gate record. The row
`recorded_scan_clock` runs the scan response on records of its own, with its
own term ranges, and sets `dma_scan.uncovered_response_max_1` to 0.3 for one
check.

Levels. `smoke` is the level of the package test run. It runs the first case
of `in_window_statistics`, `structured_phantoms`, `kernel_monte_carlo`,
`global_predictive_false_flag`, `evidence_exact`, `row_grouping`,
`shared_calibration_campaign`, `tandem_peak_misspecified`,
`recorded_scan_clock` and `recorded_scan_clock_laminar` with 3 draws and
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

## 18. Tandem re-processing driver

`INV.main_inv_tandem` re-processes whole tandem sweeps from route A counts.
The primary estimate is the indirect 2D inversion on a (da, dm) grid. The
direct inversion on a (rho, dm) grid (Sipkens and Corbin 2025, Eqs. 27 and
28) runs on the same counts.

Scope of this driver. It reads the sweeps of a campaign table (Campaign
input below) or resolved synthetic sweeps passed in `opts.Synthetic`. The
variance-coefficient estimation from repeat groups and diagnostics D3 to D6,
D8 to D16 and D18 are not part of it.

Analysis set. Every sweep scan of the table with the disposition member,
member_workbook_only or revisit is in the analysis set, and excluded scans
leave it. This is a fixed rule of the driver. A scan leaves the analysis set
only for one of these reasons.

| Reason | Rule |
| --- | --- |
| Excluded in the campaign table | The row has the disposition excluded |
| X6 | No complete raw record and no MCC-off export |

A scan without a complete raw record but with an MCC-off export stays in the
analysis set as a fallback scan (route B, flag F3). It enters no 2D kernel.
Bracket rows are not sweep scans. They hold the SMPS-only scans before and
after a sweep and enter only its trend (Sweep trend below). No other column
of the table selects a scan. Columns the reader does not use are ignored.

Campaign input. A run without `opts.Synthetic` reads the campaign table of
`campaigns.table`, one row per scan of every sweep. The files depend on the
machine and the campaign, so their keys are empty in the example.

| Key | Holds |
| --- | --- |
| `campaigns.table` | The campaign table |
| `inputs.campaign_manifest` | Its manifest, with the SHA-256 of the table, the ledger and the schema |
| `inputs.campaign_ledger`, `inputs.campaign_schema` | The ledger and the schema the table was built from |
| `inputs.databases` | The instrument databases, matched by SHA-256 to the digest each row names |
| `inputs.exports_dir` | The exports of scans without a complete record |

The run stops when the table, the ledger or the schema differs from the
manifest, since a table built from another state of its sources carries
stale values. Sweeps are assembled from the recorded sweep key, block, step
order and disposition of each row, never from the setpoint sequence, because
setpoints wrap around inside a sweep and a setpoint can be revisited. These
conflicts stop the run.

- A scan key twice in the table, bracket rows included.
- A block that two sweeps claim, or a sweep with two conditions, campaigns,
  days or uses.
- A sweep scan without a sweep or a known disposition.
- Two sweeps of one day and condition whose record times overlap, first to
  last route A scan of each.

Route A takes a scan with a linked complete record. A scan without one
falls back to its MCC-off export, and with neither it leaves the analysis
set with reason X6. The run record and the metadata keep every input file by name and
SHA-256 and one entry per table row, bracket rows included, without any path.
An entry holds the disposition, route and reason of the row, the selected
state of its scan (AAC temperature and pressure, excess flow, impactor flow
and nozzle, neutralizer state and the three dilution numbers), the flags of
its stand-ins and sources and the reasons of its campaign values with their
ledger ids. A row without a resolved scan keeps NaN in place of its state.

Exposure and state of a record. A campaign run needs
`observation.dead_time_unit`, so that the exposure of every bin is its live
time. The counting flow comes from the table row. The dilution ratio of the
row is the total dilution over the software dilution of the scan, so the
observation takes the ratio times the software dilution of the record or
export as the total and applies it once. A record or export without a
positive software dilution stops the run. The impactor nozzle is read from
the device record of the database. The sample tubes of `penetration.tubes`
go to the scans as a campaign record. An entry with `scan_kind` `sweep` goes
to the scans of a sweep only, one with `bracket` to the scans before and
after a sweep only, and an entry without it to both, since a scan without
the aerodynamic classifier does not pass the line to and from it. With
`dma_scan.tee_length_cm` alone the reader adds two tubes to each scan read
from a database record, `dma_to_tee` at the aerosol flow of the scan and
`tee_to_counter` at its counter inlet flow, with the segments of section 5,
so at nominal geometry the delay and the loss of such a scan start from the
same segments. A draw of `penetration_length_scale_1` scales the lengths of
the loss and leaves the segments of the delay as they are. A scan read from
an export takes the tubes of its kind and gets none added. Those two ids
cannot then be configured. With both length keys nothing is added, and a
configured tube with one of the two ids must have the length of its segment.
A list with entries of which none applies to a kind of scan stops the run,
and so do two tubes of one scan with the same id, which the loader refuses
in any list, so an id is unique whatever its kind. The run record lists per
campaign the recorded tube lengths and the values of the recorded delay less
the whole-tube transit with their scan counts (`tube_records`). A database
scan whose tubes differ from the list of the procedure carries the flag
`sample tubes` with their ids. Two project numerical defaults serve these
comparisons. A configured tube with one of the two generated ids must equal
its segment within 1e-9 m. This is a project numerical default, a numerical
agreement check between two configured lengths. It lies seven orders above
the double-precision rounding of a length of order 1 m, near 1e-16 m, and six
below a millimetre, the physical scale to which a tube segment is known.
Lengths that agree to rounding pass, and a difference of physical size is
refused. The values of the recorded delay less the whole-tube transit are
rounded to 0.001 s before scans are counted together, a project numerical
default, the decimal to which they are rounded. For scale, at a fixed
recorded delay, a bore of 0.483 cm and a flow of 0.6 L/min, one centimetre of
tube changes the transit by about 0.018 s. The values are rounded to that
decimal, so two values on either side of a rounding boundary are counted
apart however close they are. The instrument record holds no AAC-side gas
state, no excess flow, no impactor flow and no neutralizer state. The
AAC-side state takes the DMA sheath temperature and pressure of the same
scan, the excess flow equals the sheath flow of the recirculating sheath
loop, the impactor on the classifier inlet carries the DMA aerosol flow, and
the flag of the record for its soft x-ray neutralizer stands for an active
neutralizer. The configuration of the scan keeps the source of each stand-in
(`stand_ins`), and a kernel draw scales an excess flow that stands in for
the sheath flow with the drawn sheath flow, so the closed loop keeps the
sample flow equal to the aerosol flow at every draw. A recorded excess flow
keeps its own scale. Each stand-in, the nozzle of the device record and the
tubes of the campaign configuration are flagged on the scan and saved with
its row. Under unity counting efficiency a scan window that starts below
`cpc.unity_bound_min_diameter_nm` stops the run before any kernel.

Sweep trend. Rows with the disposition bracket hold the SMPS-only scans
before and after a sweep, and each sweep names its own in
`bracketing_scan_keys`. One bracket may serve two sweeps. The trend is the
weighted least-squares slope of log T on time, with T the total of a scan.

| Part | Rule |
| --- | --- |
| Total | T = sum of w_i c_i / V_i, the bin rates with c_i the counts and V_i the live-time volume of bin i |
| Weights | w_i are the nominal bin volumes without dead time (flow times bin time over dilution), normalized to sum 1, common to the bracket scans of a sweep and fixed before any count is read |
| Equal | Every configured value apart from counts, time stamp and gas state (flows, bin time, voltage history, detector mode, dilution, weights) |
| Bounded | DMA temperatures within 2 K and DMA pressures within 1 percent of each other, the AAC copies alike |
| Assumed | An unchanged size distribution and instrument response within those bounds |

- For a fixed spectrum, T is the source amplitude times sum of w_i f_i,
  whatever the dead times of the bins are. Summed counts over summed volume
  would weight the bins by their live times and move with them.
- The gas bounds are a project default. Within them the mobility diameter of
  a voltage bin moves by under about one percent, small beside the
  scan-to-scan variation the trend already carries in tau_between2. The
  logged viscosity and mean free path follow the logged temperature and
  pressure and are not compared themselves.
- The variance of T sums w_i^2 var(c_i) / V_i^2 over the bins, with the bin
  variance of section 9, var(c_i) = max(c_i, floor) + gamma2 V_i^2 +
  tau_within2 c_i^2 and the counts in place of their expectation. The
  variance of log T is that sum over T^2 plus log(1 + tau_between2) of the
  scan multiplier.
- Each trend is kept with its bracket scans, its loadings on their log totals
  and their variances (`trend_brackets` of the sweep), so that sweeps sharing
  a bracket can be drawn jointly.
- A sweep without a bracket scan on both sides gets no trend of its own, and
  its draws take the trends of the bracketed sweeps of the campaign as their
  prior.
- These stop the run: a named bracket scan without a row, a bracket named
  twice by one sweep, bracket scans of unequal settings or of a gas spread
  beyond the bounds, and a bin without a finite rate.

Variance coefficients of a campaign. Their estimation from repeat groups is
not part of this driver, so a campaign run takes the pooled coefficients in
`opts.VarianceModel` and stops without them. The exports of complete scans
and their reduction models are not read from a campaign table, so the route
B gate runs on synthetic input only.

Analysis rows. `tandem.row_group_bins` (5) sums five 20 ms acquisition bins
into one row of 0.1 s. A 180 s scan then keeps more than 25 rows within one
DMA transfer width, and a row stays shorter than the 0.233 s time constant of
the counter. The acquisition timing stays as recorded, and a row is an index
set of bins. `tandem.row_block_bins` (1000) bounds the memory of each
streamed kernel block. The kernel of each scan is built on its acquisition
bins and summed into rows, so the fitted counts of every bin are at hand.

Weights. The variance of a row is the sum over its bins of
max(mu_i, f) + gamma2 V_i^2 + tau_within2 mu_i^2 (Sipkens et al. 2023, Eqs. 5
and 6), with mu_i the fitted counts of each acquisition bin. The first pass
weights with the counts, floored at `variance.floor_counts`, and the second
pass with the fitted counts of the first solution. The between-scan term is a
scan multiplier and stays out of the weights.

Prior family and lambda. The nominal solutions of all sweeps of one
campaign, detector mode and variant are computed with every family of
`inversion.prior_families_2d` (or `tandem.direct.prior_families`). Their
family log-evidences are summed and the family with the largest sum is used
for every sweep of the group. BAYESF receives the lambda grid of
`inversion.lambda_grid` (min, max and n relative to lambda_ref, widening when
`auto_widen` is true, `refine_tol_sd`) and the width flag of
`diagnostics.lambda_width_max_decades`. Other inversion choices stop the run.
The lambda posterior of the selected family is represented by nine nodes at
the probability levels (i - 0.5)/9 with equal weights. Each node inverts the
piecewise-linear posterior density that BAYESF integrated, cell by cell
between its lambda points (`INV.BAYESF('quantiles', ...)`, the rule of its
95 percent limits), so no node leaves the integrated support. A flat density
on log10 lambda from 0 to 2 puts node i at (2i - 1)/9.

Evidence resolution. BAYESF marks an evidence curve resolved when its
maximum is interior and its moments changed by less than `refine_tol_sd` before
the refinements ran out. The driver keeps that mark for the reported
solution of every sweep, for every outer draw and for the family ranking
(every family of every sweep of the campaign group, the losing ones
included), in `lambda_resolution` and `family_evidence_resolved`. Any
unresolved part leaves the numbers in place and adds `the lambda evidence
integration is unresolved` to the uncertainty status, which reaches the
rows, the run combination and the readiness of the validation file (`the
lambda evidence of <sweep> is unresolved`). The inversions that feed
diagnostics and intervals carry the mark as well.

| Inversion | Unresolved evidence gives |
| --- | --- |
| Sensitivity row | status `incomplete` with the reason, the fit kept. A prior-family row then never enters the family average or the family diagnostic, and the average is also withheld when the reported family is unresolved |
| Grid check, every refined, extended and expected-count grid | `lambda_resolved` false and a check that does not pass |
| Paired stage, fitted solutions, replicates and identical estimators | a reason with their count (`unresolved_inversions`) and an incomplete result, never converged |

Nine nodes resolve the
center and the spread of a posterior a few tenths of a decade wide, and each
node costs one nonnegative solve. The nodes solve the reduced system
R x = Q'b of the whitened kernel, which has the same solution and precision
as the full system.

Ridge. In each mobility column the centroid of log da (indirect) or log rho
(direct) is taken within `tandem.ridge.window_decades` (0.1667, a sixth of a
decade) of the column maximum, the window fixed per lambda node. The width
is a physical one, in decades of the first grid coordinate, so the window
covers the same range of diameters or densities on every grid. It holds the
narrow density spread of one population and stays off a second population a
decade away. The indirect centroid becomes density through RHO_EFF at the
mean AAC state of the scans of the sweep, with the drawn temperature offset
and pressure scale of each draw. A centroid nearer than
`tandem.ridge.edge_decades_min` (0.1667) to the first or last retained cell
of its column is flagged. A centroid lies inside the cells of its window,
so its standard deviation cannot exceed half their extent, from the lower
boundary of the first cell to the upper boundary of the last. A column
whose linearized centroid SD exceeds that half-width in
some lambda node, as a nearly empty window gives, is flagged as well. The
bound is taken in the coordinate of the centroid (log da or log rho),
node by node and before the mixture, whose SD may be larger when the
windows of the nodes differ. A flagged column keeps its value and its
covariance as they are and leaves the fit, the interpolation and the
validation rows. The bound is a necessary check, a column that passes is
not shown to be linear by it. The mass in the window over its SD is saved
beside it. The covariance across columns is the delta
propagation J C J' per node, mixed over the nodes by the law of total
variance.

Supported columns. Before any fit, the nominal kernel decides which columns
the counts inform. The kernel is summed over the rows at the two points of a
fixed lattice next to the ridge centroid of every column, interpolated
linearly to the centroid and compared with `grid.support_threshold` of the
largest value along the ridge. The lattice holds the multiples of 1/96
decade in the first coordinate, so it does not move with the resolution or
the origin of the inversion grid. A cell of the inversion grid can be wider
than the AAC transfer function of one setpoint, so the column sum of a grid
cell would also count a ridge that lies beside that function, and the answer
would change with the grid. At 96 points per decade the lattice resolves the
transfer function of an AAC with a resolution of 10, and the interpolation
places the edge of that function within one lattice step, 2.4 percent in
diameter. A column whose centroid has no kernel there lies between the AAC
extents of the setpoints, where the prior alone places the ridge and the
posterior covariance does not hold its error. Such columns, edge-flagged
columns and columns with an invalid centroid covariance are left out of the
power-law fit and of the validation rows. They are kept in the private file
as diagnostic columns, each with its reason. The rule is a necessary
check of support at the centroid of the solution. Where setpoints lie far
apart the solution of a column between them gathers on the nearest setpoint,
and such a column passes the rule. Whether its centroid is an unbiased
density there is a question for the coverage runs at campaign setpoint
spacing, not one this rule answers.

Density bounds. The grid bounds of the uncorrected coordinate are those of
`grid.rho_bounds_kg_m3` multiplied by the smallest and largest k(dm) inside
the scan windows, so that rho/k covers the configured range. k(dm) is applied
once to the ridge points after the inversion. Its configured relative
uncertainty is one error common to the campaign, carried to log10 rho by the
delta method as the loading -u_rel/ln(10) of one campaign factor. A
calibration data file with a coefficient covariance is refused by this
driver.

Outer draws. `uncertainty.kernel_term_ranges` lists the drawn terms. Each
entry names a kernel draw field, the level that shares one value (campaign,
sweep, step or scan), the distribution and its parameters. Scale fields
multiply and offset fields add across levels. Distribution `cpc_deficit` is
uniform between one minus `cpc.unity_bound_max_deficit` and one.
Distribution `mode_triangle` maps one campaign quantile through the triangle
of the detector mode of each scan in `cpc.soot_fit.mode_sets`, divided by its
central value. Distributions `truncated_normal` and `trapezoid` and the
bounded-only fields are described in section 5. The example lists the terms
with published values and project support assumptions described in
section 5, the AAC width factor (-12.8 to +17.4 percent, Johnson et al.
2018, p. 662), the counter mixing time (0.233 to
0.39 s) and the DMA sheath and aerosol flow scales (section 5). State, penetration and counter terms come from the campaign
records. The quantiles are stratified as a Latin
hypercube within each block of the doubling sequence, the first
`uncertainty.kernel_draws.start` draws and every doubling forming one block.
The permutations of a block are seeded by its first draw. The pilot and the
first doubling have the same size, and with their own seeds they do not
repeat their combinations of strata. Every seed of the outer draws lies
below 2^30.
The scan multiplier is mean-one lognormal with the fractional variance
tau_between2 of the variance model. The drift factor of a scan is
exp(b (t - t_bar)), with b the trend of log concentration from the
bracketing scans and t_bar the exposure-weighted mean scan time. A sweep
without a bracket takes the mean and spread of the trends of the bracketed
sweeps of its campaign as an empirical prior. Sweeps of one campaign that
share a bracket scan draw each bracket log total once per outer draw and
form their trends from it with their bracket loadings, so the drawn trends
carry the covariance H Sigma H' of those loadings and bracket variances
(two adjacent sweeps on one shared bracket correlate at -0.5). Every other
sweep draws its trend alone as before, and loadings that do not give the
trend SD of a sweep stop the run. The donors are all sweeps of
the campaign in the input, also those that `RunKeys` leaves out, and they
enter the checkpoint binding. A measured trend of zero is a trend like any
other.

- When no sweep of the campaign has a finite trend, the drift factors of a
  sweep without one stay at one and no trend is drawn. Its uncertainty is
  then incomplete with the reason `no finite source trend in the campaign,
  the drift is not drawn`, which reaches every row of the sweep, its run
  combination and the readiness of the validation file (`the source trend
  of <sweep> is unknown`).
- `trend_source` of a result says which case holds, `measured`, `campaign`
  or `none`.

Convergence. The first `uncertainty.kernel_draws.start` draws (20) are a
pilot. All sweeps and variants of a campaign take the same draws and double
together, with at most four doublings. After each block every reported
standard deviation is computed twice, from the first half of the draws and
from all of them, each time with its own posterior average, its own used
columns and its own power-law fit, so a change in any part of the
uncertainty shows. The draws stop when the SDs of the ridge points and of
log10 rho_ref and Dm of every sweep, and the checks of the campaign
covariance described next, change by less than
`uncertainty.kernel_draws.sd_rel_tol`. Fewer than four draws, a reached cap
or doubling switched off leave the status incomplete. When the used columns
of the half and the full summary differ, the estimator itself changed. That
case is named in the status and never read as a stable covariance.

Shared uncertainty. Draws of the same index are paired across the sweeps of a
campaign, since every campaign-level term takes one value per draw. The
outer-draw covariance of the stacked parameters (log10 rho_ref and Dm) of all
sweeps of a campaign, and that of their stacked supported ridge points, are
taken from the paired draws and factored as U sqrt(L), with the identity as
factor covariance. These factors and the k(dm) factor are the shared terms
of the run combination. The posterior part stays within each sweep. Each
covariance is checked on the quantity that reads it, half of the draws
against all of them.

- Parameters. The run combination of the sweeps of each condition is
  computed from all draws and from their first half, each with its own
  estimates, posterior parts and shared factors. The SDs of the pooled mean
  and the half-widths of its interval must agree within the tolerance. The
  weights, the between-sweep covariance and the interval scale of the
  combination depend on the covariance and on the estimates, so a plain mean
  of the sweep parameters would not test the reported result.
- Points. The SDs of the power-law parameters fitted to the stacked ridge
  points of each condition with their full covariance must agree within the
  tolerance. This is the kind of fit that later reads the validation rows.

Inside a campaign both checks drive the doubling. A condition that spans
campaigns is checked again in the combine stage across all its campaigns,
each with its own first half. That check sets the status of the combination
and drives no further draws, since each campaign has already stopped.

A sample covariance of N draws has rank N - 1 at most. The share of the
second-half variation, taken about the mean of the first half, that lies
outside the span of the first half is reported beside the checks as a
diagnostic. It is an average over all directions and does not bound a single
fitted direction, which is what the two checks above test. The factors are
the centered draws over sqrt(N - 1), one factor per draw, so no direction
is cut, however small it is beside the others. The point fit of the check
reads the covariance the factors give. Each entry of that covariance is
compared with the sample covariance on the scale of the SDs of its two
rows, and a difference above 1e-8 marks the block incomplete. No shared variance moves
into the independent blocks. The standardized physical value of every
campaign-level draw is kept beside the results.

Statuses. Three statuses, each named for what it covers and each either
converged or incomplete with every reason, the variant comparison also
`not run` without the paired stage and `not evaluated` when its intervals
are not computed. Rows and the covariance blocks
of a sweep carry all three. A combination carries `combination_status` and
the `variant_comparison_status` of each of its sweeps. The uncertainty
status belongs to a sweep and is not repeated there.

| Status | Covers |
| --- | --- |
| `uncertainty_status` | the ridge points of a sweep, its own SDs and the point covariance of its campaign |
| `combination_status` | the run combination of a condition, its sweeps, the parameter covariance of their campaigns, their grid checks and the half against full check |
| `variant_comparison_status` | the paired comparison of the two variants of a sweep, `not run` without the paired stage, `not evaluated` under within-bin excess terms |

None of them stands for the others. A campaign block states only whether
its own checks passed (`parameters_complete`, `points_complete`).

Power law. `tandem.power_law.reference_dm_nm` (300 nm) is the reference
diameter of the generalized least-squares fit of log10 rho on log10(dm/300).
It lies inside the window of most tandem sweeps, and rho_100 is reported
beside it. The fit uses the full covariance of the supported points, scaled
to their correlation matrix before it is decomposed, so the size of one
variance cannot push the directions of the other points below the cut. A
direction of the correlation matrix with an eigenvalue below 1e-10 of the
largest is dropped and the retained rank is reported. A point with a very
large variance still acts on the fit through its correlations with the
other points. Columns with an invalid centroid covariance are therefore
removed before the fit (paragraph Ridge).

Grid check. `tandem.grid_check` (true) runs GRID_CONVERGE on the nominal
solution of every sweep and variant, on a grid refined by
`grid.refine_factor` and one extended by `grid.extent_step_decades`, with
the expected counts of the nominal solution and with the measured counts.
The checked solution uses the prior family pooled over the campaign, so the
check describes the estimator that the sweep reports. The compared
statistics are log10 rho_ref and Dm, fitted on every grid to its own
eligible columns (inside the edge distance and informed by the counts) with
the posterior covariance and the k(dm) factor, and the ridge at the fixed
diameters of `tandem.ridge.comparison_dm_nm`. The columns of a refined grid
sit at other diameters than those of the result, so the fitted parameters
are the statistics that every grid defines. The ridge window and the edge
distance are widths in decades and are the same on every checked grid. A
fixed diameter is interpolated linearly in log dm as H y with covariance
H C H'. Both neighbouring columns of the diameter, or its own column, must
be eligible on every checked grid. Neighbours are columns next to each
other on the dm lattice of the grid, so a column that is flagged or absent
from the ridge leaves a gap. A diameter outside the columns, on an
ineligible column or across a gap is listed as unsupported and fails the
check, never extrapolated. A grid with fewer than two eligible columns
leaves the check unsupported.

Grid refinement. The 2D grid starts at `grid.grid2d_points_per_decade` (24),
or `tandem.direct.points_per_decade` (24) for the direct variant. Both
values and the single refinement are provisional working choices that weigh
the resolution of the check against its cost. On one synthetic sweep
(table below) 12 cells per decade put the fitted parameters several
standard deviations off and 24 did not. A cell at 24 cells per decade
is still wider than the AAC transfer function of one setpoint, so the
starting grid is not assumed to be fine enough. When the resolution part of
the grid check fails, the grid of that sweep and variant is refined by
`grid.refine_factor`, and the nominal solution with the pooled family and
the check are repeated, at most `tandem.grid_refine_max` (1) time, which
reaches 36 cells per decade. One refinement bounds the cost. On the
synthetic sweep an inversion at 36 cells per decade took three to five
times as long as one at 24. The evidence of the prior families is then
summed again on the grids the sweeps ended on. A sweep whose family changes
there is solved and checked once more, so the saved check always describes
the reported solution. The outer draws, the paired stage and every later
product use the grid the sweep ended on. The number of refinements, the
cells per decade and the ridge widths are saved with the result.

The table holds what one synthetic sweep of twelve setpoints a factor of
1.17 apart gave with this estimator.

| Cells per decade | log10 rho_ref and Dm against their true values | Check against the next grid |
| --- | --- | --- |
| 12 | about five standard deviations off | fails |
| 24 | within half a standard deviation | fails narrowly, shifts of up to 0.28 posterior SD against 0.25, SD changes of 10 to 18 percent against 10 |
| 36 | within 0.7 standard deviations | fails, shifts of up to 0.33 posterior SD, SD changes of 13 to 20 percent |

On this sweep the estimates at 24 and 36 cells per decade lie inside their
reported intervals and move by a quarter to half a posterior SD between
grids. Two grids of 36 cells per decade with shifted cells give Dm 2.415
and 2.401. The posterior SD of the fit shrinks by 13 to 20 percent with each
refinement, while the SD of a ridge point grows by about 10 percent and the
correlation of neighbouring points goes from about zero to about -0.2. The
cause of the shrinking SD is not resolved. Neither grid passes the check as
it stands, so a run at these resolutions reports its rows in the private
file only. The numbers were taken before columns that fail the bound on the
centroid covariance were removed from the fit. They are observations on one
fixture. They establish neither the coarsest adequate resolution nor the
coverage of the intervals, and they validate none of the defaults.

A failed extent, a check that still fails after the last refinement and a
check that was not run are never mended silently. Every row carries the
outcome in its `grid_check` column (passed, failed, not run or unsupported
comparison). Rows of a grid whose check failed or had no supported
comparison stay out of the validation file. Rows of a run without the
check stay in, and the file then says that it is not ready.
Each check costs six inversions per sweep and variant, each with its support
lattice, and can be switched off for development runs.

Sensitivity rows. `tandem.sensitivity_rows` reruns the nominal solution of
every sweep and variant with one setting changed. The prior family is held in
every row but those of `prior_family`. The default lists all five rows, and
an empty list runs none.

| Row | What changes |
| --- | --- |
| `tau_s_upper` | Upper end of the mixing-time term of `uncertainty.kernel_term_ranges` |
| `charge_models` | Every entry of `charging.sensitivity_models`, one row each |
| `impactor_cases` | Cut factor and sharpness cases of a nozzle outside its published flow range |
| `unweighted` | Unit weights |
| `prior_family` | Every other prior family of the sweep, one row each, then their average |

Each row and the unperturbed nominal solution are fitted at the same columns
with the same covariance, and their difference is reported. The rows never
enter an interval. A charge model without published fractions for the charge
states the tail needs is reported as not evaluated with its reason, and any
other error stops the run.

- Every used column of the reported result must be present, finite and used
  (clear of the edge and of the covariance bound) in the ridge of the row.
  Otherwise the row is not evaluated and names the diameters it lacks or
  flags, and a nominal ridge that lacks one leaves every row not evaluated.
  The `unweighted` row is judged by the edge flag alone, since unit weights
  give its posterior no noise scale for the covariance bound.
- The family average is computed only when every family row is evaluated
  on that complete set, otherwise it is not evaluated as well.
- Only evaluated rows reach the family diagnostic.

Prior-family rows. The reported family is the one pooled over the campaign
(section 8). The `prior_family` rows show what that choice moves in one
sweep. Every other family is solved on the nominal kernel with the row
weights of the reported solution. The evidences of the families then share
one whitening and can be compared within the sweep. The last row is the
average of the fits over all families, each weighted by its share of the
evidence of that sweep, the posterior model probability under equal prior
odds (Kass and Raftery 1995, Eqs. 16 and 18). The power-law fit is linear in
the ridge at fixed columns and covariance, so this average equals the fit of
the averaged ridge. Each row saves the share of its family, and
the average row the share of the reported one. The family diagnostic of
section 13 reads these rows and flags a change above
`diagnostics.statistic_difference_sd` SDs of the reported fit.

Variant difference. The paired stage works on the nominal kernel and on the
kernels of the outer draws of the 2D stage. Both stages take their draws
from one plan, and the paired stage checks the digest of every draw against
the one the 2D stage saved. On each kernel it fits both variants, then draws
`tandem.paired.replicates` (200) replicate count sets from the fitted counts
of the indirect solution and inverts each with both variants, with the
weights held at the fitted solution of that kernel and lambda and family
reselected. Both enter one statistic, the centroid of log rho inside a fixed
window per column around the direct nominal ridge, after the indirect
solution is mapped onto the direct grid. Column differences are compared on
the columns that both variants support. The two grids may hold other
mobility columns, since each is refined on its own. A column of the
statistic then needs the direct variant to use it, and the indirect variant
to use the same column or both of its neighbours. A missing indirect column
is never taken as support, and no gap is bridged. The differences of
log10 rho_ref and Dm come from the reported estimator of each variant, its
generalized least-squares operator applied to the replicate ridge on its own
supported columns at the AAC state of the draw. An unweighted line in
log10(dm/300) through the compared column differences is kept beside them as
a diagnostic. The variance of a difference is the mean replicate variance
over the outer draws plus the variance over the outer draws of the mean
difference, and every difference is reported with its 95 percent interval.
The two estimators load the one calibration factor of k(dm) through their
own columns, which may differ in number and in their share outside the
calibrated range. The parameter difference therefore adds
(l_i - l_d)(l_i - l_d)', the outer product of the difference of their k(dm)
loadings, to its covariance. It is kept apart in
`parameter_difference_parts` (`draw_variance` and `k_covariance`) and enters
the reported SDs, the intervals and both convergence checks below. The
column differences compare one diameter in both variants, where the factor
cancels.
The replicates double until the variance of every compared column and of
both parameters changes by less than 10 percent against the first half of
the replicates, with the mean differences of that half recomputed, and with
at most three doublings. The result is incomplete, with each reason listed,
with fewer than four replicates, at the replicate cap, with fewer than four
outer draws, when the variance from half of the outer draws differs by more
than 10 percent, when the outer draws of the 2D stage are incomplete, when a
replicate ridge misses a fitted column, or when an eligible column has no
finite difference on some kernel. The replicate counts are Poisson. A
variance model with a nonzero `gamma2_cm6_inv` or `tau_within2_ratio2`, in
its pooled value or any of its draws, adds noise within the bins that these
replicates do not carry. Its paired result is then `not evaluated` with that
reason, its SDs and intervals are NaN, no variant agreement is judged, the
replicates do not double and the mean differences stay as point estimates.
The indirect variant run twice through the
pipeline on the first replicate of every kernel gives a difference of
exactly zero. Replicate seeds fill one range per sweep, kernel and
replicate, in the order of the sweeps of the run, so no two replicates of a
run share a seed. The ranges start at 2^30, above every seed of the outer
draws, so a replicate never repeats the random numbers of a draw. A column whose mean difference exceeds
`diagnostics.variant_difference_sd` standard deviations is flagged.

1D checks. `tandem.variants` may also list `peak_fit_1d` and
`full_kernel_1d`, two per-setpoint estimates kept beside the 2D variants as
checks. The default list holds the 2D variants only. Stage `one1d` runs the
listed checks per sweep after `two2d`, on the route A scans of the analysis
set.

| Check | Mobility diameter of a scan | Its standard deviation |
| --- | --- | --- |
| `peak_fit_1d` | CMD of one latent lognormal population through the full 1D kernel, `INV.PEAK_FIT` with the settings of `peak_fit` (Kiasadegh et al. 2026, Sec. 3.3) | Fisher information when the profile check confirms it, otherwise the interval bootstrap of `INV.PEAK_FIT` |
| `full_kernel_1d` | Count median of the evidence-selected 1D inversion (Sipkens et al. 2020, parts I and II), Tikhonov families of `inversion.prior_families` pooled over the scans of the sweep, analysis rows and two-pass weights as in the 2D stage | Delta propagation of the posterior covariance at the selected lambda |

- Settings. The fit settings (`peak_fit`, the interval settings of
  `uncertainty`) and the seed are those of the procedure file. The
  configuration of a scan gives its instrument state.
- Density. The diameter and the AAC setpoint of the scan give the density
  through RHO_EFF at the AAC state of that scan (Tavakoli and Olfert 2014,
  Eqs. 3 to 5 and 7), and k(dm) is applied once.
- Cost. The population test of `INV.PEAK_FIT` dominates. With
  `peak_fit.max_populations` 2 and its 200 replicates a synthetic test scan
  of 66 bins took minutes, with one population seconds. The full-kernel
  check took seconds per scan, after one support search per group of scans.
- Grid and impactor. Each scan gets its 1D grid from the support of its
  kernel (GRID_RULE). Scans whose settings agree apart from the AAC
  setpoint, which the 1D kernel does not read, share one support search.
  The kernel needs a density to place the aerodynamic impactor cut in
  mobility diameter. It takes the relation of the primary 2D fit of the same
  sweep, before k(dm) and inside the density bounds of the 2D grids, which
  is why the stage follows `two2d`. Two sensitivity rows refit the sweep on
  the same grids with the lower and the upper bound in its place.
- Families. The full-kernel check leaves out the exponential-distance
  family of `inversion.prior_families`. The driver runs the Tikhonov
  inversion in every stage (`inversion.method`). A nonnegative solve whose
  retry fails both acceptance tests of section 8 is reported as not
  evaluated with its reason, for the check or for the sensitivity row it
  belongs to, and the run goes on.
- Low counts. The interval bootstrap costs at least 300 refits of a scan.
  It runs only where the Fisher interval is unresolved or differs from the
  profile interval by more than 10 percent of its width, the check that
  `INV.PEAK_FIT` already makes. A scan whose two intervals agree keeps the
  Fisher interval. A fit at its width guard or at an end of the grid has no
  interval, and neither has a count median whose linearized SD exceeds half
  the extent of the grid, as a nearly empty median cell gives. Such a scan
  is named and leaves its step.
- Steps. `INV.GROUP_AVG` averages the scans of one setpoint step. The
  variance of log10 dm of the step is the larger of the repeat term (sample
  SD over the root of the scan count) and the mean fit variance over the
  scan count. Two or three scans give a noisy repeat term, and the fit
  variance is its floor from counting. A step of one scan keeps its fit
  variance, and a revisited setpoint is a step of its own.
- Fit. `INV.POWER_FIT` fits the steps of the sweep. An error of the
  diameter moves a point along the density relation of its setpoint, of
  slope s between -1 and -2 in log10 rho against log10 dm, so its residual
  about a line of slope b has the variance (s - b)^2 var(log10 dm). The
  fit uses this effective variance, iterated in b, with the k(dm) loading
  added as for the ridge points.
- Setpoint shift. The particles of one setpoint spread over the AAC band
  and over the densities of one diameter, and the slope of the size
  distribution tilts that spread. The fitted diameter then sits off the
  diameter of the setpoint, upward below the mode of the size distribution
  and downward above it. To first order the shift of ln dm is m/q + g V,
  the mean of a product of two lognormal functions (Stolzenburg and McMurry
  2008, Eqs. C.5 and C.7) for a peak much narrower than the size
  distribution.

  | Term | Meaning | Source |
  | --- | --- | --- |
  | m | Offset of the mean of the AAC band in ln tau from the setpoint time | Quadrature of `INV.TFER_AAC` (Johnson et al. 2018, Eqs. 7 and 12 to 15) |
  | q | Change of ln tau with ln dm along the density relation | b - s, the two slopes of the fit |
  | V | Variance of ln dm of the classified peak | ln^2 GSD of the peak fit. For the inverted distribution a normal-equivalent width, the squared half distance between its quantiles at 15.9 and 84.1 percent. The tails of a regularized solution do not reach it, but regularization can still move those quantiles, so it stands in for the variance without recovering it |
  | g | Slope of the size distribution in ln dm at the point | The classified number of a setpoint is the size distribution times the band area over q (Eq. C.10). The numbers are brought to one time with the source trend of the sweep. A polynomial of at most second order in ln dm through those values, a lognormal size distribution, gives the slope |

  The shift is taken off each used point along the density relation of its
  setpoint, and the range flag and uncertainty of k(dm) are taken at the
  shifted diameter. The k(dm) factor of a moved point is the ratio of its
  two moved densities, the factor at the shifted diameter to first order
  in the shift. A row keeps the fitted diameter beside the shifted one.

  Uncertainty, in two parts that the fit reports apart.

  - Propagated part. The shift depends on the fitted slope b through q and
    on the numbers and diameters of every setpoint through g, so shift and
    fit are one estimate, iterated until the slope of the fit equals the
    slope the shift was computed with. Its covariance is the first-order
    propagation through that whole estimate, by central differences in
    the diameter, number and peak variance of every point, with the
    covariance of these three per point, the SD of the source trend and
    k(dm). A diameter carries the slope of its setpoint relation, its band
    and its k(dm) loading with it, through their changes with the
    diameter. The SD of a point and of its difference from the primary
    relation come from the same propagation, so they hold the uncertainty
    of the shift.
  - k(dm) of a moved point. With unequal loadings k(dm) changes the fitted
    slope, the slope changes the shift, and the shift moves both
    coordinates of every point. The loading of a moved point is therefore
    propagated like that of the parameters, and its density part is the
    calibration uncertainty a row reports. The weights of the fit keep the
    direct loading at the shifted diameter.
  - Covariance of diameter, number and peak variance of a scan. For the
    peak fit from the information matrix of its parameters, for the
    inverted distribution from its posterior covariance at the selected
    lambda. Where the interval bootstrap gives the diameter interval, the
    joint covariance is not known. The bootstrap returns its limits, not
    its replicates, and marginal spreads are not joined with borrowed or
    assumed correlations. The scans of a step are taken as independent,
    and their repeat covariance is not estimated.
  - Withheld. A used point without a known joint covariance withholds the
    fit of its check, and the status names the scans and the reason. The
    points stay moved, and their SD and k(dm) loading, which only the
    propagation gives, are left empty.
  - Model part. A standard deviation of `tandem.setpoint_shift_rel_sd`
    (0.5) times the slope term g V per point stands for the error of the
    first-order term. It is a provisional project default and not a
    calibrated coverage. On synthetic sweeps drawn from a finely gridded
    aerosol the width of the fitted peak lay up to 30 percent below the
    true spread of the classified particles, and what was left after the
    shift was 0.07 to 0.56 of g V. The model part vanishes where g is zero
    and holds nothing for the band offset m/q, whose uncertainty belongs to
    the kernel terms of the outer draws.

  When the shift is not applied. Without finite numbers, peak widths and
  bands at every used point, with q not positive, or where the shift
  exceeds one standard deviation of the classified peak, the fit stands on
  the fitted diameters and the status says that the shift was not
  resolved. The one-SD limit is a provisional guard. A small shift does not
  by itself show that the peak is narrow enough for a first-order term. An
  estimate that does not settle gives no fit.

  What the status names. Two setpoint diameters leave the curvature of the
  size distribution unidentified, three leave its lognormal shape untested.
  Numbers without a source trend are used as they are. A second population
  found by the test of `INV.PEAK_FIT`, a population test that did not run
  or was not resolved, and a lambda that was not resolved are named, since
  the shift assumes one smooth size distribution and one peak. The
  full-kernel check keeps whether the evidence behind its pooled family
  ranking was integrated to `inversion.lambda_grid.refine_tol_sd`. An
  unresolved ranking or scan adds `the lambda evidence integration is
  unresolved`, the reason of the 2D rows.
- Agreement. Each used point is compared with the primary relation at its
  own diameter, and the fitted parameters with those of the primary fit.
  Of k(dm) only the difference between the loading of the check and that
  of the primary fit stays in the SD, at a point and for the parameters.
  At a point the loading of the check is that of the moved point, its
  density part less the primary slope b times its diameter part. A
  point further than `diagnostics.variant_difference_sd` standard
  deviations is flagged. The SD adds the variances of the two estimates as
  if they were independent. They share the counts, and their covariance,
  of either sign, is not estimated.

What the intervals leave out. The intervals of the checks hold the fit, the
repeat scatter of a step, the setpoint shift and k(dm).

- No outer draws of the kernel terms, the scan multipliers and the drift.
- The full-kernel check is conditional on its selected lambda and family,
  the peak fit on one population. A second population found by the test of
  `INV.PEAK_FIT` is named in the status.
- The setpoint shift is a first-order term. It assumes one size
  distribution that is lognormal across the setpoints of the sweep, a
  classified peak much narrower than it and a source that changes only by
  the trend of the sweep. The interval does not cover a departure from
  these, the status names the ones the sweep can show. One synthetic sweep
  with fixed seeds holds the truth inside its interval in the tests, which
  is a check of the term and not a coverage rate. Without the shift the
  densities of single setpoints lay up to
  0.02 decades, about 5 percent, off the true relation on the synthetic
  sweeps of the tests (setpoints a factor of 1.8 apart, AAC resolution 10),
  where the fit SD of a scan is 0.1 to 0.8 percent. The 2D inversion
  resolves the transfer width and needs no such term.

The rows of the checks therefore carry `incomplete, no outer kernel draws`
as their uncertainty status. They go to the private file with `point_kind`
`setpoint` and never to the validation file, the run combination or the
paired stage. Fallback scans stay out of the checks.

Run combination. `INV.COMBINE_RUNS` pools log10 rho_ref and Dm of the sweeps
of each condition. The between-sweep covariance comes from restricted maximum
likelihood with the within-sweep and shared covariance known. The interval is
the refined method of Jackson and Riley (2014, Section 3, Eqs. 8 and 9) at
the 95 percent level. Campaign shifts beyond the shared factors are part of
the between-sweep covariance.

Validation file. The validation file holds the rows of the primary
variant. Rows of a grid whose check failed or had no supported comparison
are withheld, since their intervals hold no term for the grid. They stay in
the private file with their `grid_check` value. Rows whose check was not
run are kept, and the file is then marked not ready. The
metadata of both files carry `readiness`, with `ready`, the reasons, and the
ids of the withheld rows. The file is not ready when a row was withheld,
when the grid check of a kept row was not run, or when the uncertainty of a
kept row is incomplete. A reader of the file checks `ready` first.

Routes. The raw 20 ms counts of complete records enter the 2D kernels
(route A), a fixed rule of the driver. A scan of an
incomplete record is a fallback scan with flag F3. It never enters a 2D
kernel, and it needs its export. The route B gate runs per campaign over the
complete scans that carry an MCC-off export and its reduction model. Each
such scan is fitted by PEAK_FIT on its raw counts and in export space
(E[y] = f D R C A x) with one population, since the population screen belongs
to the reported per-setpoint fit, and the route difference is the log10 ratio
of the two CMD values. `tandem.route_b_gate.paired_replicates` (200) replicate count sets
from the route A fit are reduced by the same model and fitted by both routes,
which gives the null mean and SD of the difference of each scan, so a
difference between the two estimators under a correct reduction is allowed.
The standardized differences give the bias B (mean z) and the scatter S (mean
z^2). `tandem.route_b_gate.null_realizations` (2000) joint null realizations,
one replicate per scan each, give their null distributions, and the gate
passes when both lie inside the central `tandem.route_b_gate.null_level`
(0.995). A correct reduction then fails with probability of about 0.01. The
gate is provisional and its validation is pending. Its fits take one
population, its replicate counts are Poisson with the count variance
max(mu, floor), and a variance model with nonzero repeat terms stops the
run when exports are present. The specified physical mismatches (another
charge table, the other counter array, a delay offset of 0.3 s), correct
reductions with several populations and the coverage of fallback intervals
are not tested yet. A pass therefore never permits the numbers of a
fallback scan, and every route result lists these restrictions. The
route row takes the difference of the setpoint densities of the two routes
(RHO_EFF at the setpoint and each fitted CMD) and fits a straight line in
log10(dm/300) through it, whose intercept and slope are the shifts of log10
rho_ref and Dm. Fallback scans are reported with the gate decision and stay
out of every reported mean of this driver.

Charge states. Before any kernel the driver evaluates the adaptive charge
tail of every scan configuration at the window top. A `charging.tail_tol`
at or above the charged fraction of the recorded polarity leaves CHARGE_FRAC
with no charge state at all, which would give an all-zero kernel, so such a
configuration stops the run with a message that names the tolerance.

Release. The procedure file is loaded without campaign values, and its
dependency and configuration digests go to `INV.DIAGNOSE('release', ...)`
together with the gate record of `opts.GateRecord` (a MAT or JSON file, or a
structure), whose file name, SHA-256 and record id enter the run record.
Every scan configuration is compared with the procedure section by section
under the configuration digest. A section filled from a data set differs, and
the run is then not releasable until that configuration is validated on its
own. A release request (`opts.Release`) always needs a passing gate record of
the same digests and stops the run before any inversion when the run cannot
release, while `opts.Release` false records the decision only. The sample
tubes and the charging temperature describe the data set and stay outside the
digest. A synthetic run is never releasable.

Checkpoints. `run.checkpoint` writes one file per sweep and stage, one for
the route gates, bound to every input including exports, reduction models and
fallback scans, and one for the run combination. Fallback scans of a result
always come from the current inputs. Each is bound to the dependency digest, the
procedure file and its configuration digest, the digest of the resolved
inputs of all sweeps (numerical scan configurations included, local paths
reduced to file names) and the draw plan (seed, draw settings, drawn terms,
variance model, trend donors of each campaign). A checkpoint of other code,
inputs or settings stops a
resume or a later stage. Files are named by a digest of the sweep key and the
stage and are written under a temporary name and then moved into place. The
draws of every sweep are also saved after each block under the same binding,
so an interrupted campaign continues from its last finished block. With
run.checkpoint true, each finished inversion of the 2D stage that builds its
own kernel (nominal and family solutions, grid checks, refinements, outer
draws, sensitivity rows without a prebuilt kernel and the initial solves of
the paired stage) is also saved under checkpoints/solves of the output
folder, one file per distinct key named by its first 32 hexadecimal digits.
The key is the SHA-256 of the store binding (the dependency digest and the
configuration digest of the procedure), the setup with its grid, the kernel
draw, the variance model, the family, the mode and the resolved configuration
with paths reduced to their file names, the fields of every structure in
sorted order. Reuse after moving folders therefore holds only where the
configuration digest of the procedure is unchanged as well. Each file carries
a digest of its content. A resume reads these files back. A file that cannot
be loaded, lacks its fields, holds another key, was saved by another MATLAB
version or does not match its digest is solved again and overwritten. A
failed save stops the run. Publication is not synchronized,
so concurrent access by two processes to one output folder can cost a
recomputation or end a run with the storage error when the replacement of a
file fails. A key collision cannot give a wrong result. The counts of the
result are those of one process and cover these calls only.

Outputs. `outputs.validation_conditions` limits the validation file to the
listed conditions, and `outputs.private_file` names the file with every
condition and variant. The validation file holds the supported rows of the
primary variant with their covariance blocks matched by row id. The private
file also holds every variant, the rows and results of the 1D checks, the
diagnostic columns, the sensitivity rows,
the grid checks, the paired results, the route gates and the convergence
status. A commit id and the peak memory per stage are not recorded yet.

Sweeps. `tandem.sweep_gap_max_min` (30 min) flags a gap between consecutive
steps longer than a pause for a setpoint change. `tandem.expected_run_count`
stops a run whose input yields another number of sweeps.

### Peak-only pass

`INV.main_peak_tandem` gives one effective density per scan from the peak of
the raw counts, the estimate of Kiasadegh et al. (2026, Sec. 3.3 and Eqs. 29
to 31). The particles of a setpoint are one lognormal population in mobility
diameter, seen through single and multiple charges together. At large
setpoints the multiply charged particles outnumber the singly charged ones
on the ramp, and a single free peak follows them. Its one configuration key,
`tandem.peak_curve`, takes `lognormal` for this population, the default, or
`smooth` for the highest point of a smooth curve (Smooth curve below). Its two
flag limits are listed under Flags.

| Setting | Value and reason |
| --- | --- |
| Rows | Every ramp bin, in groups of `tandem.row_group_bins` at the volume-weighted mean of ln V. All charges of one population share the ramp, so no window is cut |
| Response | Charge fractions, DMA transfer function, internal and listed sample-line losses and counting efficiency of the inversion kernel, with the settings of sections 3 and 4. The polarity is the recorded one. The charge law is `charging.model`, by default that of the recorded soft x-ray neutralizer |
| Cells | ln dm from one transfer half-width beta (aerosol over sheath flow) below the smallest diameter of the ramp, over the ramp and on to the diameter at the lower of `grid.rho_bounds_kg_m3`, since particles beyond the ramp reach it with more charges. The step is beta/4, so that at least two cells sample the half-width of the triangular transfer function (ln Z changes by one to two times the step of ln dm), at most half of `peak_fit.first_width_min`, so that the narrowest population spans several cells. Fourteen soot sweeps were fitted again in a check with a triangular transfer function, with the range taken to twice its largest diameter and the step halved. The median of the 99 scans without a flag moved by at most 0.03 of its standard error, and only flagged scans, 29 of 491, moved by more than 0.25 of it, the level of `grid.statistic_tol_sd` |
| Search | Median inside `grid.rho_bounds_kg_m3` and up to the diameter that appears with two charges at the end of the ramp. A larger median reaches the ramp with three or more charges only, which no longer separate size from charge. Width at least `peak_fit.first_width_min`. Start at the best of a lattice of medians one width apart and five widths that double from the smallest (0.04 to 0.65 in ln dm, GSD 1.04 to 1.9), starting values only. In the same check, searches from up to ten local minima of the lattice found no lower minimum than the best start, and none beyond three standard errors whose deviance lay within the 95 percent chi-square quantile on one degree of freedom, 3.84, times the dispersion |
| Fit | Poisson likelihood with the number at its maximum, simplex search of the base language. Tolerances of 1e-10 in ln dm and 1e-14 in the likelihood, numerical only. A fit is refused when the Fisher information I of (ln N, mu, ln sigma), scaled to unit diagonal as S^-1/2 I S^-1/2 with S its diagonal, has a reciprocal condition number below the machine epsilon, the level at which a matrix is singular to working precision. The scaling takes out the units of the three parameters, and for a positive definite matrix it gives a 2-norm condition number within a factor of three of the best diagonal scaling (van der Sluis 1969, Theorem 4.1). `rcond` estimates the reciprocal 1-norm condition number, which for a 3 by 3 matrix lies within a factor of three of the 2-norm one. The inverse is taken of the scaled matrix |
| Fit variance | Inverse Fisher information, scaled by max(1, D/(G - 3)) with D the Poisson deviance of G pools of rows (McCullagh and Nelder 1989, Sec. 12.3). Consecutive rows are pooled to at least five expected counts (Cochran 1954, Biometrics 10, 417 to 451), since rows that expect almost no counts add no deviance and would dilute D/(G - 3) |
| Flat fit | A scan whose standard error of ln dm exceeds ln(d/d2) gets no value and the flag `flat_fit`. d2 is the diameter at which the same particles appear with two charges. A larger error leaves open which charge the counts carry |
| Interval | Fit variance of the scan. The uncertainty of the charge fractions is not included. The level is `averaging.interval_level` |
| Setpoint | The larger of the repeat term and the mean fit variance over the scan count, as in the steps of the 1D checks above. A step of one scan keeps the fit variance and the normal interval. |
| Power law | `INV.POWER_FIT` with the effective variance (s - b)^2 var(log10 dm), iterated in b until it moves by less than 1e-10, for at most 100 steps (numerical settings). A fit that `INV.POWER_FIT` refuses, or that does not settle, gives `converged` 0 and no parameters. A set of fewer than two steps is not fitted and gives `converged` NaN. A step whose effective variance is zero keeps s^2 var(log10 dm), the other steps keep theirs. No uncertainty of k(dm) enters, see Left out |
| Two populations | Two lognormals are fitted to the same rows through the same charges, from the best pair of the lattice. They are supported when the Bayesian information criterion D/c + K ln N falls, with D the Poisson deviance of the rows, K the three or six parameters, N the counts and c the pooled dispersion of the two-population fit, at least one. A likelihood ratio has no chi-square law here, since a share of zero lies on the edge of the parameters. The criterion (Schwarz 1978, Ann. Stat. 6, 461 to 464) is in use for the order of a mixture (Keribin 2000, Sankhya A 62, 49 to 66, whose proof does not cover the kernel or the dispersion), and dividing the deviance by the dispersion is the form for counts with more than Poisson scatter (Lebreton et al. 1992, Ecol. Monogr. 62, 67 to 118). It depends on the row width through c. A smooth error of the kernel also counts as evidence for a second population. A scan without a one-population value is not compared. The scan keeps its one-population values, and the columns `dm_a_nm` to `rho_b_kg_m3` give both populations, a the one of larger number |
| Charge position | `charge_position_e` is the charge at which the larger particles of two populations appear within one width of theirs around the smaller ones. A wrong fraction of that charge looks like the smaller population there. `charge_error_ratio_1` is the size of such an error, the singly charged number of the smaller population over the number of the larger one with that charge. A ratio of 0.2 stands for an error of 20 percent of that fraction. It is taken at the two medians and approximate. Both are information only |
| Both power laws | `population` in the table of power laws is `one`, from the one-population values, or `larger`, from the population of larger number where two are supported. The flags are those of the one-population fit in both |
| Delay | The ramp rate of ln V turns a change of the delay into a change of ln dm through the slope of dm on the mobility, so that `dlnrho_per_s` follows from the slope of density on diameter, a central difference of step 1e-4 in ln dm as in the 1D checks |

Flags. A flag is text in the `flags` column of a scan and passes to its step.
No scan is dropped. The power laws are written on all steps and on the steps
without a flag, so the effect of every flag shows in the numbers. The scans
with any flag below are also written to a short list with their reasons. No
further check on the agreement of repeats or the steadiness of the counts is
made.

| Flag | Criterion and reason |
| --- | --- |
| `weak_scan` | Fewer than 500 counts on the ramp. Counting alone gives ln dm an SD of about 0.43/sqrt(counts) in the same fourteen sweeps, 2 percent at 500 counts, where it passes the 1 percent scatter typical of repeats |
| `large_peak` | Median above 900 nm. The ramp of the long DMA ends near 965 nm at 2.5 L/min and 10 kV, and the charge regressions at 1000 nm (section 3). Above 900 nm a large part of the singly charged particles leaves the ramp, and the diameter rests on the multiply charged ones |
| `clipped` | Median outside the ramp, or median or width at a limit of the search |
| `dispersion` | Pooled deviance above the chi-square quantile at the interval level on G - 3 degrees of freedom |
| `below_counter_plateau` | Median below the join of the soot counting curve of the scan mode (30 nm for the 2 nm mode, section 4), where a unity efficiency is not supported |
| `not_converged`, `flat_fit`, `k_out_of_range`, `no_record` | As above and in the guide |

Reading. The reader runs with the trend off (no bracket record is read),
with every logged scan kept, those excluded in the campaign table included
with that note in `notes`, and without the export fallback. The delay of a scan is its recorded delay with
the split-flow delay of section 5. The pass expects `dma_scan.tee_length_cm` with
`dma_scan.split_length_cm` empty, so each scan takes its recorded tube
length, a declared `observation.dead_time_unit`, and the counter bound and
sample tubes of the 2D kernel. The AAC gas state is the DMA state of the
same scan, as in the stand-ins above, and is written to the `notes` column.

Left out. The AAC transfer function, the slope of the size distribution
across the setpoint, the impactor and the scan mixing are not modeled. For a
narrow population the first two shift the diameter by a term of the order of
s^2 times a slope (Stolzenburg and McMurry 2008, Eqs. C.5 and C.7), and the
2D inversion treats them. The impactor cuts far above the aerodynamic
setpoints. The mixing adds about 0.01 or less in ln Z to the width (the mixing time
of section 5 times the ramp rate) and its mean is in the delay. The instrument
budget of the tandem (Tavakoli and Olfert 2014, Appendix A) is not in the
interval, which holds the fit and repeat terms. The uncertainty of
k(dm) is not in them either, so the intervals and power laws are narrower
than with it, and the run record names a configured value as not applied.
With the curve `santovac_dos` and no configured value, `k_sd_rel` and the
`k_part` columns hold it for each scan and setpoint,
for the sampling of section 6. The resolutions are the sheath over the
aerosol flow that the configuration of the scan holds.
It is systematic per campaign (`INV.CALIB_K`), shared by every density of a
campaign. Carried in full it would add its variance to each setpoint
interval and a covariance between the setpoints. A single configured value
is the same relative uncertainty at every diameter inside the calibrated
range and would widen the SD of rho_ref of the power law after k(dm) and
not that of Dm. Outside the range the value is doubled, and an uncertainty
from a calibration data file changes with diameter, so either can also widen
the SD of Dm.

### Smooth curve of the peak-only pass

With `tandem.peak_curve` set to `smooth` the size of a scan is the highest
point of a smooth distribution recovered from its counts, the reading of
Sapkota et al. (2026, Supplement S3) for soot behind an aerodynamic and a
mobility classifier. No form of the distribution is assumed. The smoothing can
still move a peak, and the error found with simulated scans is in the limits
below. The size of a setpoint is the geometric mean over its scans.

| Setting | Value and reason |
| --- | --- |
| Curve | Second-order Tikhonov regularization without negative values (Sipkens et al. 2020, part II, Eqs. 26 and 38), solved by `INV.PEAK_CURVE` |
| Ends | The penalty draws both ends of the distribution to zero, since a number distribution goes to zero on both sides. It does not fix them there. Sapkota et al. (2026) do not state their choice. The rows of the two end cells hold the cell alone, the zero-end form of the public package pydias (commit 9ad0a39f645f1ba17f3b401e5af1f5ccf0a95a49, its default). `INV.TIKHONOV_LPR` takes in the neighbor of an end cell as well |
| Weights | One over the square root of the counts of a row, at least one count |
| Small entries | A weighted response below 5e-32 of its largest entry, the square of the machine epsilon, is zero. It changes no sum, and the exact scaling of the solver refuses entries near the end of the number range |
| Strength | The largest evidence (Sipkens et al. 2020, part II, Eqs. 40 and 41 and Appendix C) among 80 strengths over four decades, 1e-5 to 1e-1 of the largest singular value of the weighted response against the second difference. A best value at an end lengthens the list once to 160 strengths over eight decades, 1e-7 to 10. The fit term uses the curve without negative values. A strength whose evidence without that condition lies below the best one found cannot win and is not solved |
| Cells | 1000 equal cells in ln dm (Sapkota et al. 2026, Supplement S3), from 0.15 decades below the first channel of the ramp, so that the lower end lies outside the scan, to 2500 (1 - 1e-9) nm |
| Upper end | 2500 nm is the end of the public charge tables of Niskanen et al. (2026). The factor keeps the last cell inside such a table |
| Charges | One to ten charges of the recorded polarity from `charging.model`. Ten is the largest charge of the same tables |
| Rows | Whole seconds whose center lies on the ramp. Each is the mean response of five voltages, interpolated in time from the voltage that classifies each bin, the command averaged over the transit window of the scan (section 5) |
| Omitted seconds | A second of the ramp without a covered voltage history gives no row, since its voltage is not recorded. `omitted_seconds_1` and `omitted_counts_1` name them for each scan and setpoint, and the cells start where the ramp starts |
| Response | Transfer function and charge fractions. Losses and counting efficiency are not used, and the effect of the diffusion loss is one of the shared parts below |
| Accuracy of a solve | Optimality conditions within 1e-8 of the largest data term plus four roundings of the smoothing term. A curve beyond them is refined once, then `INV.LSQ` repeats the solve within 1e-6, and a refusal there leaves the scan without a size and the flag `not_converged`. `optimality_1` is the largest violation over its limit |
| No peak | A best strength at an end of the longer list, or a highest point in the two cells at an end. The scan keeps its row with the reason as its flag |
| Failed and empty scans | Only a record marked `no_counts` is empty. Its setpoint takes the other scans and counts as one of few counts. A missing smooth result, counts without a usable second (`no_usable_counts`), a scan without a peak or a reading error is a failure. `scan_failed` carries its reason in `notes`. A failed scan leaves its setpoint without a size. `n_failed_1` and `n_empty_1` give both numbers. A record the campaign table calls incomplete is no failure. It keeps its row, its counts and `record_incomplete`, is listed as doubtful and counts as an empty record, so its setpoint takes the size of the other scans with the limits of few counts |
| Bracket and database failures | With failed scans kept, a bracket failure leaves every observation in its sweep with `bracket_failed` and its reason. An unavailable trend stays NaN. A failed batch reads records individually and retains each successful result. The campaign summary counts `failed_scans` and `bracket_failed_scans`. No error adds a numerical uncertainty or substitutes a size |

Limits of a setpoint. They come from simulated scans at the 96 setpoints of
eight sweeps, with the ramp, counts and size of each. The shapes were
distributions from simulated aggregates, even and lopsided ones, at the
measured sizes and at 0.90 to 1.73 times the last channel. Each scan was read
through the assumed response and was also made with four changed ones.

| Part | Change of the response |
| --- | --- |
| `table` | Charge fractions of Tigges et al. (2015) for one and two charges and the large-particle formula beyond (section 3) |
| `soot` | Shares of two and three charges as measured on soot (Mamakos 2016, Table 2), held outside 70 to 309 nm |
| `width` | Exponential mixing of 1.5 s after the classifier (Collins et al. 2002) |
| `loss` | Diffusion loss of the column, 7.1 m of equal pipe (Karlsson and Martinsson 2003) |

The assumed response of the test had the charges of Lopez-Yglesias and Flagan
(2013) from the public package MPSS-UQ (Niskanen et al. 2026) and one transit
factor for every scan. From 100 to 2500 nm the fractions of `soft_xray_fuchs`
lie within 3 percent of those for one and two charges and up to 6 percent below
them for five. The test does not show that the limits hold with another charge
model.

| Class | Rule, with d the size | SD s | Mean b | 2.5th and 97.5th percentile | Mean changes m, table, soot, width, loss | Variations v |
| --- | --- | --- | --- | --- | --- | --- |
| `inside` | d up to 0.85 of the last channel | 1.86 | -0.49 | -5.01, 2.27 | 0.07, -1.74, -0.22, 0.23 | 0.93, 2.05, 0.86, 0.69 |
| `near` | d up to the last channel | 3.88 | 0.13 | -7.65, 7.57 | 1.36, 1.18, -0.14, 0.11 | 1.83, 6.97, 1.03, 0.67 |
| `few_counts` | d up to the last channel, a scan below 500 counts or an empty one | 9.66 | 2.61 | -9.90, 24.07 | 0.38, -5.22, -0.24, 0.64 | 1.72, 4.91, 0.94, 1.72 |
| `above` | d up to the size with two charges at the end of the ramp, at least half of the fullest tenth of the counts in the last tenth | 6.78 | 1.07 | -11.09, 15.50 | 1.57, -3.17, -0.60, -0.07 | 1.65, 6.52, 1.23, 0.64 |

Every value is 100 ln(read size / true size), which is near to percent for
small errors. Limits follow from it by the exponential. The code holds the
values in full precision.

- Limits. d exp(-U/100) to d exp(U/100) with U = 2 sqrt(s^2 + w^2) + |b| and
  w^2 the sum of (m^2 + v^2)/3 over the four parts (JCGM 100:2008, 4.3.7 and
  F.2.4.5). s is at least the scatter of the repeats over the root of their
  number. The mean b is not corrected.
- `above` takes the percentiles widened by 2 w and by the size of every repeat.
- `lower_limit` is a size beyond two charges at the end of the ramp, or a curve
  that still rises there, with the same counts. Its limits are the last channel
  and no upper one. Everything else is `unresolved`, with the ends of the scan
  as its limits. A setpoint of either class keeps its size when each of its
  scans has one.
- Coverage. The parts of one half of the setpoints were tried on the other
  half. The table gives the cases whose limits held.

| Class | Assumed response | Changed ones together | `table` | `soot` | `width` | `loss` |
| --- | --- | --- | --- | --- | --- | --- |
| `inside` | 475 of 483 | 619 of 641 | 157 of 158 | 150 of 167 | 156 of 158 | 156 of 158 |
| `near` | 358 of 363 | 231 of 235 | 57 of 58 | 39 of 40 | 70 of 71 | 65 of 66 |
| `above` | 861 of 871 | 596 of 615 | 160 of 165 | 135 of 140 | 148 of 152 | 153 of 158 |
| `few_counts` | 78 of 92 | 188 of 224 | 45 of 55 | 52 of 59 | 46 of 55 | 45 of 55 |

- `claim_95_1` is one where at least 95 percent held with the assumed response
  and with each changed one by itself, which `near` and `above` meet.
  `coverage_note` states it response by response. `inside` held for four of the
  five responses. With the charge shares measured on soot it held in 89.8
  percent, so the class has no claim of 95 percent. `few_counts` held for none
  and its limits are estimates. A response without a test case supports no
  claim. `lower_limit` and `unresolved` have no test.
- Shared parts. One variable per part, of variance one, moves the ln d of every
  setpoint by `size_part_..._rel`, which is m/(100 sqrt(3)) with its sign, and
  `size_bias_rel` is b/100. `size_own_rel` is the SD of the setpoint alone,
  sqrt(s^2 + sum(v^2)/3)/100, with s at least the repeat term. The limits of a
  setpoint hold all of them.
- 500 counts, 0.85 and one half are project defaults.
- A single scan has no limits, since the test was made for setpoints. The
  limits of a setpoint do not follow `averaging.interval_level`.

Power laws. `inv_peak_fits.csv` holds one unweighted line of log10 density on
log10 dm per sweep (`scope` is `sweep`) and one per condition over the sweeps of
the run (`condition`). Every setpoint with a size takes part, whatever its class
or flags. No fit leaves flagged setpoints out. `n_without_size` counts those
without a size, and `without_size` names each with its class and limits. A
setpoint with only a limit stands in the table with its count beside the fit and
does not enter the line.

| Columns | Interval at `averaging.interval_level` |
| --- | --- |
| `Dm_lo`, `Dm_hi`, `rho_ref_lo_kg_m3`, `rho_ref_hi_kg_m3` | Independent points, Student t on n - 2 |
| The same with `sweep` | Sweeps as clusters, the sandwich covariance of Liang and Zeger (1986) with the factor G/(G-1) (n-1)/(n-2) and Student t on G - 1 (Cameron and Miller 2015), for two sweeps or more. With few sweeps it can be too narrow, so both are given |

Both intervals hold the scatter of the points alone. The shared parts of the
size, its bias and the parts of k(dm) are not in them. They belong in the
uncertainty of an exponent, a density or a ratio of two conditions, and a caller
carries them by one draw of each shared variable for all setpoints, as in the
guide.

## 19. Total mass concentration

`total_mass.aerodynamic[].recorded_day` is an optional configured day in
`yyyy-MM-dd` form. It has no default. An absent or empty value uses each
scan's header date. A supplied value sets `day` for every scan of that file.
`recorded_header_date` preserves the header day in `yyyy-MM-dd` form, and
`aac_header_date_mismatch` flags a difference from the supplied day.
No date is inferred from a file name. The selected day controls membership
in the total. All scan rows remain in the output. A block that cannot be read
in full keeps the diameters and the densities without the instrument
correction that could be parsed, none without a column header. It leaves the
total open unless its day is outside the selected one.

The AAC reader detects tab or comma separators and CRLF, LF or CR line ends.
It decodes UTF-8 and byte-order-marked UTF-16 text and removes the initial
byte-order mark. Repeated header blocks supply the settings of each scan.

`total_mass.aac_spectrum` (`corrected`) names the column of the direct
export. `corrected` takes `Corrected Size Spectral Density`, which the
instrument corrected for the losses and the broadening of the classifier.
`uncorrected` takes `Size Spectral Density`, without that correction, as a
named comparison. A scan without the named column keeps its row and leaves
the total open, so one column never stands in for the other.

`total_mass.relation` (`mean_mass`) names the relation between particle mass
and aerodynamic diameter. `mean_mass` is the line through the mean masses of
the curves, described next. `size_power_law` fits
ln(dm) = a + q ln(da/100 nm) through the mobility sizes of the setpoints and
takes the mean pair mass over a lognormal of one pooled width around that
size (Sipkens, Sapkota and Corbin 2026, Eqs. 41 to 45). Its sizes are the
highest points of the curves and its widths their half-height widths over
2.3548, or sizes and widths supplied in `options.SizeRelation`. K(dm) enters
once at every size inside the mean. The classifier state is 296.15 K and
101325 Pa, the reference state of the mean free path of Kim et al. (2005),
unless supplied. Its calibration part is the mean relative SD of K(dm)
weighted by mass. That is exact for one configured value and an upper limit
for a parameter covariance. Without either, as with the five parts of
`santovac_dos`, it stays open. This form has no curve comparisons, so its
tail part and its combined uncertainty stay open.

The aerodynamic total is the integral in supplement Eq. S10. At each
setpoint the particle mass is pi/6 times rho_eff times dm^3, with rho_eff
from both slip corrections and divided by K(dm) once. Every cell of the
smooth curve weights this mean. Repeated scans have equal arithmetic
weight. Every setpoint has equal weight in the line of ln(mean mass) on
ln(da/100 nm). No residual correction multiplies that line.

| Quantity | Value or options | Physical or statistical basis |
| --- | --- | --- |
| Direct low scans | 8 February 2025, dilution 20, four scans | Measurement days and dilution in supplement Eq. S10 |
| Direct high scans | 6 February 2025, dilution 4, four scans | Measurement days and dilution in supplement Eq. S10 |
| Tandem days | July and August 2024, February 2025 from 6 February | Recorded operating periods at the supply setting of 60 psi in February |
| Setpoint count | 51 low and 45 high expected | Eight recorded sweeps. Counts are checked and reported |
| Diameter reference | 100 nm | A coordinate origin for the logarithmic regression. Changing it leaves predictions unchanged |
| Quadrature | Center value times the width between log cell boundaries | The same rule as the number inversion and MASS. It preserves the units of dN/dlog10(d) |
| Smooth curve | The settings of section 18 | The full curve, including its cells above the scan, enters every mean |
| Strength comparisons | Factors 10^-0.5 and 10^0.5 | Project default, half a decade on each side of the strength with the largest evidence, a tenfold range in all. The change is a comparison. It enters the reported uncertainty once a law or scale is named for the tail. Before that it enters only the conditional cases of `combination_options` |
| End comparison | Free ends against the penalty on both ends | The tail calculation tests the effect of extrapolated curve shape. Free ends leave the constant and linear parts unpenalized and project their response out of the evidence calculation |
| Top comparison | The conditional mean of cells at or below the recorded top | A lower-side sensitivity calculation. It is not the share of mass above the top. The nominal result keeps all cells |
| Alternative line | A quadratic in ln(da/100 nm) | The curved-line sensitivity calculation over the same 96 setpoints. Both fits keep all points |
| Fit covariance | `FitCovariance` is `independent`, `sweep`, `day` or a supplied 2 by 2 covariance, with no selection by default | The independent covariance is residual variance times (A' A)^-1. Cluster covariance uses all scores in each sweep or day with G/(G-1) (n-1)/(n-2). A supplied covariance is in intercept and slope order in natural logarithms |
| Direct number uncertainty | Standard deviation of scan integrals divided by sqrt(n) | Type A standard uncertainty of the mean, JCGM 100 (2008), section 4.2. The model assumes independent repeated direct scans and independence from the tandem relation budget. One scan leaves this part unknown |
| Propagation | J C J' | JCGM 100:2008, section 5. The package uses the delta method for conditional density and moment covariance in section 13. No draws or seed enter this calculation |
| K components | The five components and their variances in section 6 | Sensitivities are averaged with the masses, then propagated through the logarithm, regression and integral. One variable per component is shared by every setpoint of both conditions, as in section 6, whatever the campaign. `u_log_ratio_calibration` keeps the difference of its effects on the two totals |
| Configured K uncertainty | One shared component named combined | The configured uncertainty replaces the five components in CALIB_K. Missing calibration uncertainty remains unknown |
| `FormScale` | Unspecified by default | Multiplies the absolute change of the total under the quadratic. Neither the measurements nor JCGM 100 establishes that change as a standard deviation |
| `TailScale` | Unspecified by default | Multiplies the largest absolute change among the four curve comparisons. The comparisons do not establish a probability distribution or a confidence bound |
| `PartCorrelation` | Unspecified by default | A supplied 4 by 4 correlation matrix in the order fit, form, calibration, tail. JCGM 100:2008, 5.2, requires covariance for correlated quantities. The model-form and curve changes need not be independent |
| Numerical slope for an inverse diameter law | Central step eps^(1/3) in ln da | Balances first-order floating-point error against second-order truncation in a central derivative. It affects uncertainty propagation only |
| Refit steps of a mobility run | 0.001 of each coefficient, at least 0.001 and for the exponent q at most q/4, and half of it, which must agree within 5 percent | The truncation error of a central difference falls fourfold when the step is halved, so the difference of the two is three times the error of the finer one. Where this error dominates, agreement within 5 percent keeps it below 1.7 percent of the sensitivity. The bound q/4 keeps q positive in both steps. The tolerance is 5 percent of the sensitivity or of 1e-8 of the mass, whichever is larger, so that a sensitivity near zero passes. Its value is kept |

`FormDistribution` and `TailDistribution` have three named options. Neither
is selected by default. `FormScale` and `TailScale` remain available for
an explicitly supplied standard-deviation scale. A term cannot have both
a named law and a scale.

| Law | Mean shift | Standard uncertainty | Assumption |
| --- | --- | --- | --- |
| `rectangular` | Zero | D/sqrt(3) | Uniform discrepancy over [-D,D] |
| `two_point` | Zero | D | Equal probabilities at -D and D |
| `interval_uniform` | (L+H)/2 | (H-L)/sqrt(12) | Uniform discrepancy between the smallest and largest computed shifts, including zero |

D is the largest absolute shift among the alternatives. For form there is
one shift, quadratic minus line. For tail there are four shifts. The third
law changes `reported_mass_ugm3` and records `mean_shift_ugm3`. The nominal
`mass_ugm3` remains the integral of the line. For a single signed shift d,
the third law gives mean d/2 and standard uncertainty abs(d)/sqrt(12).
These moments are exact for the stated hypothetical distributions. The
computed alternatives do not establish bounds or probabilities.

`CorrelationModel` has three options. `independent` has zero cross terms.
`form_tail_shared` generates both discrepancies from the same uniform
variable. `form_tail_opposed` reverses that variable for the tail. Their
form/tail correlations are +1 and -1 when both laws have the same
standardized shape. If exactly one law is two-point, the values are
+sqrt(3)/2 and -sqrt(3)/2. Those follow from the covariance of a uniform
variable and its sign. The fit and calibration terms remain independent
of the discrepancy terms in these scenarios. They are assumptions to
compare, not correlations inferred from the scans.

A supplied `PartCorrelation` can replace the named joint case. It must be
symmetric, have unit diagonal and be positive semidefinite. Such a matrix
specifies second moments for the linear propagation. It does not by itself
supply a realizable joint probability distribution for arbitrary prescribed
marginals. A Monte Carlo calculation would require that additional joint
model.

`combination_options` contains 108 named cases, four fit covariance choices,
three laws for each discrepancy and three correlation cases. Each row reports
its mean shift, mass, four relation standard uncertainties, the number
standard uncertainty, correlation matrix and
combined standard uncertainty. No row is selected. The possible covariance
range from max(0, 2 max(u)-sum(u)) to sum(u) is a conservative second-moment
bound for the four relation parts. The independent number variance is added
to both squared endpoints. Fixed marginal laws can make the endpoints
unattainable.
The nominal `u_total_ugm3` remains NaN until the fit covariance, both
probability assumptions, number uncertainty and part correlation are supplied.

The line retains its complete 2 by 2 parameter covariance, including the
intercept/slope cross term. OLS uses s^2 (A' A)^-1 under independent,
homoscedastic residuals at fixed aerodynamic diameters. Sweep covariance
uses the cluster score sandwich with G/(G-1) (n-1)/(n-2). Both describe
the uncertainty of the fitted mean relation. Neither adds a new-particle
prediction residual to every integrated size. The cluster estimate permits
within-sweep dependence and assumes independent sweeps. Four sweeps per
condition give only three cluster degrees of freedom, which are reported.
Day covariance combines the scores of every sweep on the same day before
forming the sandwich. It permits dependence across those sweeps and assumes
independent days. Its degrees of freedom are the number of days minus one.
Fewer than two days leave that covariance unknown. A supplied symmetric
positive semidefinite 2 by 2 matrix provides a separate fit covariance path.
Empty labels and repeat means spanning eligible dates leave day covariance
unknown while retaining the nominal mean and the other covariance routes.
No sampling assumption is selected by default.

| Point | Published basis | Implementation and remaining choice |
| --- | --- | --- |
| Fit covariance | Seber and Lee (2003), Linear Regression Analysis, second edition, chapter 3. Liang and Zeger (1986), Biometrika 73, 13-22. Cameron and Miller (2015), Journal of Human Resources 50, 317-372, section II | Full OLS covariance and finite-sample cluster sandwich. Their residual assumptions differ and both remain computable |
| Form and tail probabilities | JCGM 100 (2008), 4.3.7 gives rectangular variance for known bounds. JCGM 101 (2008), sections 6 and 7 concern input probability assignments and propagation | Exact moments of each assigned law. Model comparisons alone establish neither a bound nor a probability, so no law is selected |
| Correlation | JCGM 100 (2008), 5.2.2, equation 13, retains the covariance cross terms. JCGM 101 (2008), sections 6 and 7 require a joint input specification for distribution propagation | Shared calibration sensitivities propagate before squaring. Named dependence scenarios and supplied covariance remain available. Zero covariance is not inferred from separate budget labels |

Aerosol sources are Tavakoli and Olfert (2014),
Journal of Aerosol Science 75, 35-42, equations 3-5 and 7 for mass and
effective density, and Kiasadegh, Sipkens, Symonds and Olfert (2026),
Aerosol Science and Technology 60, 695-714, equations 29-34 for the
size-density relation and calibration. Sapkota, Mehri, Corbin, Rogak and
Sipkens (2026), Journal of Aerosol Science 194, 106768, supplement S3,
is the source of the smooth curve. Those citations do not establish a
probability law for these particular form and tail differences or their
cross covariance.

Flags never select points or scans. A scan without a complete record takes
its means from its export where the procedure names `inputs.exports_dir`,
with the flag `export_route`. The channels keep the charge and loss
settings of the export. `total_mass.export_efficiency` (`replaced`) selects
their counter efficiency. `replaced` takes `efficiency_replaced`, the
channels with the counter efficiency of `CPC_EFF`, as every diagonal
consumer of section 10 does, flagged `efficiency_replaced`. `printed` keeps
the channels as exported, which the instrument software divided by its own
efficiency per channel (SMPS software manual version 11, Appendix A,
p. A-1), flagged `efficiency_as_exported` under `soot_fit`. The manual does
not say which efficiency holds for soot. The default is a project choice
that gives an export the efficiency measured on soot, the fit to Weber et al.
(2023). The smooth curves of the other scans use no counting efficiency
(section 18). The
export of a scan read for its masses alone needs the software array only
for the replacement. Without it, the channels stay as exported with the
flag `efficiency_as_exported` under either choice. The saved mass rows hold
the curve of every scan and the means of an export under both choices, so
column, relation and efficiency are chosen without a second pass over the
counts. Route B takes
only an export without the multiple charge correction, so particles with
more than one charge stay at their apparent size in that mean. The
comparisons of strength and ends, which need a curve, stay empty for that
scan, its top comparison is its mean, since an export ends at the top of
the scan, and it leaves no record second out. A scan without any mean
keeps its row and flags. Its setpoint takes the arithmetic mean of the
repeats that have one, with `n_repeats` for those and `n_missing` for the
others, and a comparison that a repeat lacks takes the mean shift of the
repeats that have it. Under `mean_mass` a setpoint without any mean
leaves the condition total open, while `size_power_law` takes the sizes and
widths of the setpoints. A direct scan of the selected day without a readable
spectrum leaves the total open under either relation. Uncovered voltage-history seconds remain
counted in `n_omitted_seconds` and `omitted_counts`. Their unknown mass
contribution leaves the combined uncertainty unavailable even
when the other choices are supplied. Scan ranges and standard deviations
are reported beside the Type A standard uncertainty of the mean.
Direct `INV.MASS` calls supply `NumberStandardUncertainty` in ug/m3.

The mobility calculation uses the SI inverse-diameter approximation.
Configured raw runs use the conditional number medians of their named
tandem curves. A raw record of a run is a scan with the mobility
classifier alone, so it takes the sample tubes of `penetration.tubes` for
the kind `bracket` as a campaign record, as the bracket scans of a sweep
do. Without `campaigns.table` the record carries the flag
`penetration.tubes from the procedure without a campaign table`. The
count fit of a raw record runs on its kernel support, widened at the
support spacing to the recorded scan window where the support ends inside
it. A record whose first bins are left out of its voltage history has no
kernel column at the bottom of its window, and the fitted population then
reaches the whole window as for a record without left-out bins. Explicit
reduced inputs can instead supply their own diameter law. Inverting a
conditional median is an approximation to mass at fixed mobility size. The
mean-mass line at fixed aerodynamic size does not specify that conditional
distribution. Every mobility result states this approximation. Its
`uncertainty` options accept the same fit covariance, discrepancy laws,
scales and correlation choices. `FormShiftUgM3` and `TailShiftUgM3` supply
signed changes from alternative inverse relations and tail calculations
for the run mean. Missing comparisons leave the corresponding parts
unknown. Raw run means use scan-integral scatter for number uncertainty.
Reduced runs can supply state covariance before dilution or
`NumberStandardUncertainty` for the diluted integral. Shared fit and
calibration sensitivities are averaged before covariance propagation.
