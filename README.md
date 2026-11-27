# Regional gridded climate evaluation

Evaluate daily gridded precipitation and temperature against station observations. The workflow checks input quality, compares products on shared dates, computes annual extremes for individual stations and regional aggregates, tests monthly trends, and measures sensitivity to analysis settings. Run one YAML file per study.

## Run the example

Use Python 3.10 or later. From the framework directory, install the dependencies and run the included synthetic regional example.

```text
python -m pip install -r requirements.txt
python run_all.py examples/demo/config.yaml
```

The example has three fictional stations, 20 years of daily data and two fictional products. Its workbook can be regenerated with `python examples/make_demo.py`.

## Use your regional data

```text
python run_all.py --template my-study
python run_all.py my-study/config.yaml
```

The first command creates `input.xlsx` and `config.yaml` in a new study folder. Fill the daily worksheets and choose your stations, product names, sheet names and study periods in the YAML file before running the second command.

| Input | Required content |
|---|---|
| Workbook | One worksheet per variable and source. The first header is `Date`. The remaining headers are station IDs. |
| Dates | Native Excel dates, `YYYY-MM-DD`, or eight-digit `YYYYMMDD`. Each date appears once per worksheet. |
| Values | Daily precipitation `PCP` in mm and daily `Tmax` and `Tmin` in °C. Enter gridded values already extracted for the station locations. |
| Missing data | Leave cells blank or list the numeric missing codes in `step0_qc.missing_codes`. An observed zero is a dry day. Missing calendar rows are represented as missing days. |
| Stations | Give each station a unique ID, longitude and latitude in WGS84 degrees. Station name and display code are optional. Different variables can use different subsets. |
| Day convention | Document the station reporting period, time zone, extraction method, and product daily aggregation. Align these during input preparation. |
| Boundary for Thiessen | Provide a regional WGS84 GeoJSON polygon or multipolygon at `step2_etccdi.region_boundary`. The code projects this boundary to a local equal-area CRS before clipping Voronoi cells. |

Run any supplied subset of `PCP`, `Tmax` and `Tmin`. Products and names can differ across variables. DTR uses `Tmax` and `Tmin` from the same source, station and date. Use an arithmetic mean, median or ranked first station when a boundary is unavailable. YAML paths resolve relative to the YAML file.

`config.yaml` is the Lebanon research profile. The workbook for that case accompanies the study outputs and follows its data providers' terms. The synthetic example is supplied with this repository.

## Reproduce the Lebanon case

Use the effective settings, corrected input workbook, and boundary from the Lebanon run bundle.

```text
python run_all.py path/to/Lebanon/config.yaml
```

The Lebanon reference uses Thiessen-weighted daily series on common station–day support and a minimum of 95% annual coverage. The study workbook contains the full UTC-day ERA5-Land precipitation for the three recorded grid cells from 1997 through 2020. Each raw accumulation valid at 00:00 UTC is assigned to the preceding date. The corrected series uses mm at the archived reporting precision of 0.001 mm. [ERA5-Land hourly data](https://doi.org/10.24381/cds.e2161bac) · [ECMWF accumulation documentation](https://confluence.ecmwf.int/pages/viewpage.action?pageId=488056524)

The commands below reproduce the ERA5-Land input correction with the archived 23 UTC workbook. The downloader uses the standard CDS API configuration. The extraction checks the requested coordinates and validity times and writes a source manifest. The workbook preparation updates the matched dates in the precipitation sheet and its source note. [CDS API setup](https://cds.climate.copernicus.eu/en/how-to-api)

```text
python -m pip install cdsapi netCDF4
python examples/download_lebanon_era5land.py path/to/era5land_midnight
python examples/extract_lebanon_era5land.py path/to/era5land_midnight path/to/era5land_daily
python examples/prepare_lebanon_workbook.py path/to/archive_23UTC.xlsx path/to/era5land_daily/ERA5-Land_daily_precipitation_UTC_mm.csv path/to/Lebanon/data/Lebanon_Daily_Climate_Obs_Gridded.xlsx
python run_all.py path/to/Lebanon/config.yaml
```

## Reproduce the eastern Spain case

```text
python examples/prepare_eastern_spain.py examples/eastern_spain
python run_all.py examples/eastern_spain/config.yaml
python run_spain_subsets.py examples/eastern_spain/config.yaml examples/eastern_spain/subset_settings.yaml --output examples/eastern_spain/subsets
```

The preparation command reads the eight stations in `examples/eastern_spain/stations.csv` and obtains their GHCN-Daily observations and Open-Meteo ERA5 and CERRA series for 1991–2020. It screens the GHCN-Daily quality flags, converts tenths of mm and °C, uses GMT grid days, and records the requests and source checksums. The eight-station network provides the reference for all 70 possible four-station combinations. The removal experiment uses the eight-station network and the four designated subgroups in `subset_settings.yaml`, applying the recorded seed, rates, patterns and repetitions. [NOAA GHCN-Daily](https://www.ncei.noaa.gov/products/land-based-station/global-historical-climatology-network-daily) · [Open-Meteo Historical Weather](https://open-meteo.com/en/docs/historical-weather-api)

The run bundle contains the frozen input workbook, using the source files and settings from that run. Start from the run bundle's `config.yaml` to reproduce its tables. To rebuild input from the archived source snapshots, run the preparation command against that study directory with `--offline`.

## Analysis settings

### Quality control

Reports input date gaps, actual coverage, product start and end dates, configured missing codes, similar station columns, implausible values, and potential dry-day underreporting. Set regional plausible ranges in `step0_qc.plausibility_ranges` and optional limits in `region_bbox`. Structural and physical errors such as duplicate dates or negative precipitation must be corrected before analysis. Check the QC report and coverage table before interpreting rankings.

### Validation and ranking

Each station and variable uses dates shared by the observations and all configured products. Station scores are reported alongside equal-weight station means. A mean for a metric uses the same eligible stations for each product. Default ranking equally weights the ranks for `CORR`, `MAE`, and `ABS_BIAS`. `ABS_BIAS` summarizes absolute PBIAS at each precipitation station and absolute signed mean error in °C at each temperature station. The separate correlation, MAE, RMSE and absolute-bias profiles show how criteria affect product selection. Equal first ranks are reported together.

Monthly precipitation uses the sum of shared valid days. A minimum of 1.0 gives a complete calendar-month total. A lower configured fraction gives a total over the eligible shared days. Monthly temperature uses the mean over shared valid days. `step1_validation.monthly_min_fractions` controls the coverage rules by variable. The `monthly_min_pairs` setting defaults to 12. Sample counts accompany the metrics.

Percentile bootstrap intervals use calendar-year blocks. Identical sampled year counts are applied to products and stations within each replicate. The station mean and differences between products are recomputed in each draw. `bootstrap_min_years` controls when intervals are reported. `bootstrap_reps: 0` skips interval computation. Use the paired difference interval when interpreting whether products have distinguishable scores under this design.

### Annual extremes

Annual indices are calculated at each station and from a regional daily aggregate. `station_series` supports `thiessen`, `mean`, `median` or `first`. `obs_station_order` defines the priority for `first`. `min_stations` sets how many stations must have data before a regional value can be formed. `support: common` uses the same stations and dates across sources at each measurement. `support: independent` calculates each source on its available records and provides a station-mix sensitivity check.

`min_annual_fraction` applies to a full calendar year, including leap days. Coverage and paired years are saved for each estimate. Set `base_period` by variable for percentile indices and `min_year` for the minimum reference sample. The default percentile base is the full study period. Precipitation percentiles are computed over observed wet days after a reference data check of `365 × min_year` valid days. Temperature uses a moving calendar-day window and a reference sample check for each percentile threshold. `spell_indices` selects ETCCDI spell days or the CDT spell count for WSDI and CSDI. A missing day interrupts a spell. PRCPTOT sums all available precipitation under the CDT convention, and SDII also requires at least 1% wet days. A valid observation and product year are paired before computing annual bias, MAE and correlation.

### Trends and IPTA

`step3_trends.monthly_min_fraction` controls the required daily coverage for each monthly sum or mean. The complete calendar month axis is preserved. Seasonal Kendall compares values within the same calendar month across years and applies the usual tie correction and continuity adjustment. Sen slopes use elapsed years between same-month observations and are expressed per decade. The reported p-values use the independent-season variance and are nominal where there is serial dependence. Under the minimum year rule the table reports insufficient coverage. `common` and `independent` series are both available in the trend table. Calendar-month anomalies are used for display.

IPTA uses paired month-years within the configured first and second windows. Eligible months need a minimum number of paired years in both windows. The plot and `ipta_edges` join consecutive eligible calendar months, including December and January when both qualify. Each output records the paired counts. Use `ipta_halves` for fixed windows or let the workflow propose equal calendar-year blocks from the trend period.

### Sensitivity analysis and missing-data experiments

By default, the workflow varies aggregation, annual coverage, station-day support and minimum stations around the reference settings. Use `sensitivity.scenarios` to specify named overrides. The outputs include paired product results, comparisons with the reference on identical years, and annual index ranks on years that all products share. Use `--no-sensitivity` for a reference-only run. `--no-figures` keeps the tables and provenance available for automated runs.

Optional `missing_experiment` settings apply masks to observation records with a recorded seed. Set `enabled`, `fractions`, `repetitions`, `block_days` and `patterns` (`random`, `blocks` or `dry_days`). This compares index errors, the number of retained years, and product ranks with the supplied reference record. Use a well-covered record to interpret the simulated degradation.

## Results

Every run writes its effective settings, input checksum, package versions, QC report, CSV tables and a multi-sheet workbook. When figures are enabled, PNG and vector PDF are also written. If the configured output directory already contains work, a numbered sibling keeps the next run's results together.

| Question | Result tables |
|---|---|
| Which data were usable? | `qc_coverage`, `qc_findings`, `etccdi_annual_coverage` |
| How do products compare? | `validation_station`, `validation_summary`, `validation_ci`, `validation_differences_ci`, `validation_rank_profiles` |
| How do extreme indices change? | `etccdi_annual_values`, `etccdi_comparison`, `sensitivity_etccdi`, `sensitivity_same_years`, `sensitivity_index_ranks` |
| Which trends and changes are estimable? | `trends_seasonal_kendall`, `trends_monthly_series`, `ipta_points`, `ipta_pairs_not_computed` |
| How sensitive are results to introduced gaps? | `missing_experiment_coverage`, `missing_experiment_indices`, `missing_experiment_ranks` |

## Credits

The code uses GPL-3.0-or-later. The annual index calculations retain the workflow's CDT conventions and lineage through the CDT CLIMDEX functions. The Lebanon boundary uses Natural Earth Admin 0 data. [Climate Data Tool](https://github.com/rijaf-iri/CDT) · [Natural Earth](https://www.naturalearthdata.com/)

The definitions and trend methods are documented in the literature. [Zhang et al. on ETCCDI](https://doi.org/10.1002/wcc.147) · [Hirsch et al. on Seasonal Kendall](https://doi.org/10.1029/WR018i001p00107) · [Şen et al. on IPTA](https://doi.org/10.1016/j.jhydrol.2019.05.028)
