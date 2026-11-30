# MPB and logging in BC: notes for Claude

Course research project (master's, quantitative economics for data science), due about mid-December 2026.
Question: effect of mountain pine beetle infestation on logging in British Columbia. Language: R.
Grading rewards sound methods and explaining each choice. Explain didactically but concisely; check work as a whole before showing it.

## Data (Koch & Lewis 2020, FRDR doi:10.20383/101.0283, via the `rasterbc` package)
- 100 m rasters, BC Albers, 2001-2018, split into 89 NTS map sheets. `getdata_bc()` downloads a sheet on demand and caches it under `data/raw`; no manual download.
- Layers (from rasterbc_src docs; confirm with `01_pilot.R`):
  - `cutblocks/harvest`: share of pixel lost to harvest that year (0-1), NA outside BC. Outcome.
  - `fids/IBM_mid`: severity-weighted share of pixel killed by beetle, 0-1. Treatment. Severity classes change in 2004 (trace and very severe added).
  - `nfdb/?`: share of pixel in a fire perimeter that year, 0-1. Name undocumented; `00_setup.R` checks it against `listdata_bc()`.
  - `pine/vegTreed, needle, pinusTotal` (percent): pine share of cell = product / 100^3. `vegTreed` alone = treed share.

## Pipeline (run from project root, in order)
| Script | Does | Writes |
| --- | --- | --- |
| `R/00_setup.R` | packages, folders, parameters `P`, layer names `VARS` | nothing |
| `R/01_pilot.R` | inspect one sheet, confirm names and coding, disk estimate | `output/figures/pilot_*` |
| `R/02_import.R` | sheets -> BC-wide 1 km share rasters -> wide table (resumable, hours) | `data/interim/*.tif`, `data/clean/cells_wide.parquet` |
| `R/03_clean.R` | calibrate thresholds, sample rules, long panel | `data/clean/panel_main.parquet`, `output/tables/attrition.csv` |
| `R/04_estimate.R` | TWFE, Callaway-Sant'Anna, Sun-Abraham, headline table | `output/`, `data/clean/models_main.rds` |
| `R/05_robustness.R` | tau 5/10/25%, Bacon, Conley, spillover, HonestDiD, fire aside | `output/tables/` |

## How to test (the user's requested loop)
1. Keep `TEST <- TRUE` in `R/00_setup.R` (four sheets around Prince George; outputs in `data/test/` and `output/test/`).
2. Run the scripts in order, each with a log: `Rscript R/01_pilot.R > output/logs/01_pilot.log 2>&1`, then 02, 03, 04, 05.
3. At the first error, stop, read the log, fix the cause, and rerun from `01_pilot.R`.
4. Done when all five run clean in test mode. Then report what changed and why. Do not switch `TEST` to FALSE: the user runs the full import (hours) themselves.
5. Keep the five-script structure and the parameters in `P`. Do not change the research design without asking.

## Design (settled)
Cell-year panel at 1 km. Drop cells infested 2001-05, with no 2001-05 cutting, or heavily burned 2001-05 (pre-period only, to avoid conditioning on post-treatment fire). Cohort = first year from 2006 with IBM_mid share >= tau; never-treated = peak share < tau/2. Headline = CS `aggte(type = "group")`; TWFE is a benchmark. Every model unconditional and pine-adjusted (pre-planned, replaces pretrend-contingent matching). Cluster on 50 km blocks.

## Status (2026-11-28, evening)
Full run done: 02 imported all 89 sheets plus BEC zones (wide table 1,001,029 cells x 78 cols). 03 now drops cohorts < 50 cells and keeps zones holding >= 1% of treated cells (sample 30,362 cells: 21,728 control, 8,634 treated; coastal CWH/MH/CDF controls removed). First 04 run (before zone rule) showed a pre-trend at event times -5 to -2 (logging rising into treatment, driven by the 2006 cohort); CS/SA headline about -0.002 (n.s.), TWFE about +0.006. Next: rerun 04 on the zone-restricted sample and check whether the pre-trend shrinks; 05 not yet run on the full data.
Open decisions: sample rule. User keeps "some 2001-05 cutting" for now but wants the NEIGHBOURHOOD RULE raised again when the sample rule is next discussed (keep a cell if any logging within ~5 km in 2001-05; check 2 and 10 km; treed share >= 50% as another robustness option). Also proposed, not yet done: restrict to BEC zones with treated cells, drop cohorts < 50 cells, trim 29 cells above control pine max; trimming to pine common support (overlap warnings); HonestDiD on the -5..+8 window; anticipation (2006 cohort pre-trend, TWFE vs CS sign differs because of the baseline year, not negative weights: Bacon gave 96% weight to clean comparisons).
