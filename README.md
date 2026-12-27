# Global seismicity: HEALPix networks and PageRank

Python reconstruction of the principal network and temporal tests for a study of global seismicity, **1 November 2004 – 9 February 2024**. This implementation addresses the numerical checks behind Tables 3, 6 and 7 and supplementary Tables S1–S3. It is not the original MATLAB code.

Two ways to use this repository:

| If you have … | Run | What it checks |
|---|---|---|
| Just the files in this repository | `python quick_check.py` | Matched-window comparisons and piecewise fits from the supplied relative PageRank series |
| The exact processed study catalog | `python run.py "/path/to/catalog.dat"` | Event visibility, spatial graph, hub selection, controls, cumulative PageRank, and the same statistical checks |

## Quick verification

Download and extract the source archive or clone the repository. Open a terminal in the folder containing this README. Use Python **3.12** in a fresh virtual environment. For example:

```bash
python -m venv .venv
# macOS or Linux
source .venv/bin/activate
# Windows PowerShell: use .venv\Scripts\Activate.ps1 instead
python -m pip install -r requirements.txt
python quick_check.py
```

Leave assertions enabled (do not use `python -O`). The quick check needs no network access after installation. It writes to `quick_results/`. Expected final line: **All quick checks passed.** Graph construction and control selection require the full catalog.

**What quick mode does.** It uses relative event times, occupied-cell counts and precomputed PageRank for the relevant hub during 27 distinct target or control windows. It checks the 67 displayed slopes and HAC standard errors at their reported precision, the eight medians and four primary p-values, eight cutoff-sensitivity tests, and an alternative analysis without visual segmentation. It does not infer a graph, pick targets or search for control dates. The printed gap diagnostics are intentional; see below.

## Full reconstruction

Use the **exact** five-column processed study file, not the raw NDK catalog. The processed file is not redistributed here. Contact the corresponding author through the article's data availability statement for access. The underlying data source is the [Global Centroid Moment Tensor project](https://www.globalcmt.org/).

* Filename: `GCMT_2004-11-01_2024-02-09_final.dat`
* SHA-256: `fa79d76d5a5b03d934a9bd7b61a8b02e2d27a33f8980ff84680fd0791cf40ab3`
* 43,023 chronological, headerless rows: elapsed seconds from 2004-11-01 00:00:00 UTC, latitude (degrees), longitude (degrees), depth (km) and moment magnitude, in that order. Preserve times, precision and order of tied events. The code checks the file hash and study-specific reference values. A later catalog download is not necessarily identical.

```bash
python run.py "/path/to/catalog.dat" rerun
```

The optional second argument is a new output directory. With a directory as the first argument the script looks there for the filename above. Full checks were run under Python 3.12 with the versions in `requirements.txt`. The catalog is only needed locally. **Do not commit the input or the full output directory**, which contains event-level timing and location indices. To rebuild the reduced inputs from the local output:

```bash
python make_review.py rerun review_export
```

## What to compare

| Calculation | Reference files in this repository | Expected result |
|---|---|---|
| Principal hubs at Nside = 16 | `hubs_R1.csv`, `eligibility.csv` | 1,008 occupied cells; 91 eligible; 12 selected |
| Spatial extent of edges | `linked_cells.csv` | 23,992 of 49,522 edges have centers more than 90° apart (48.4%) |
| Hub vs. event-count comparison (S2) | `table_s2.csv` | 9 of 12 shared; H6, H9 and H11 have count ranks 13, 15 and 30 |
| Whole-window paired comparisons (Table 7 and S1) | `test_R1.csv`, `sensitivity.csv` | 12 pairs, 4,096 label exchanges per test; primary two-sided p = 0.319–0.669 |
| Piecewise fits (Table 6 and S3) | `intervals_R1.csv`, `table_s3.csv` | 23 displayed fits at 30 days and 44 at 90 days |

Files with `R1` in the name are reference values for checks against the earlier manuscript tables. They do not specify the eligibility threshold. The **primary** rule implemented here is the top **10%** for each of the four centralities. The other cutoffs are sensitivity comparisons only.

## Methods and scope

### Spatial aggregation and visibility

The processed locations are assigned to the nearest HEALPix RING cell center on the unit sphere at Nside = 16, using one-based RING indices. This is not a polygon-containment lookup. Starting from each event, keep each new strict record of slope in the time–magnitude plane. Tied origin times are separated by 0.001 s for visibility only. Retain the earliest visible event pair for each distinct pair of cells. The resulting graph is undirected and unweighted, with no self-loops. Distance and fault association are not edge criteria. Angular separation uses unit vectors at cell centers and a dot-product tolerance of 1e-10 at 90°; it is descriptive, not a physical triggering test.

On the final graph, rank degree, closeness, unnormalized undirected betweenness and PageRank in descending order using average ranks for ties. Require every rank to be at most floor(0.10 × 1,008) = 100. Sort by increasing mean rank, then cell number, and take 12 cells. The 25% and 40% alternatives admit 221 and 378 cells but leave the selected IDs and order unchanged. This selection uses ranks, not a sum of unscaled centrality values.

### Windows and paired tests

Choose the largest event in each hub over the full catalog, breaking ties by earliest occurrence. This selection is retrospective. PageRank uses damping 0.85 and uniform teleportation on occupied cells. The cumulative graph uses all events through the evaluation instant; the 30- and 90-day windows specify observation times, not graph resets. Reuse PageRank when the graph does not change.

An eligible control endpoint has at least 90 days of prior data, precedes its target by at least 90 days, and has no event with Mw strictly greater than q in the same hub cell within ±90 days (inclusive). Select the nearest eligible global event to 180 days before the target. The screening value q = 6.1 is operational. Changing it to 6.0 or 6.5 reselects controls, not graph inputs. The controls change for H7 at 6.0 and H8 and H11 at 6.5.

Fit one slope for each complete window, including its start and excluding its endpoint. The two measures are log10(PageRank) and log10(N × PageRank), with N the occupied-cell count at each global event. Slopes and standard errors use units of 10⁻⁵ per day. The paired statistic is the absolute mean target-minus-control slope difference, not a difference of medians. Enumerate all 4,096 sign choices. Hubs share catalog history; the comparisons are exploratory, not a prospective forecasting evaluation.

### Descriptive breakpoints

`intervals_R1.csv` specifies the displayed intervals from their reported limits, order and sample sizes. Its starts are zero-based; stop = start + n is excluded. Table S3 reports one-based inclusive ranges. The plotted day coordinate adds 0.5 to elapsed days. Fit intercept and slope by least squares. HAC standard errors use Bartlett weights, lag max(1, min(10, floor(n^0.25))) and no small-sample multiplier.

For a separate automatic comparison, flag absolute first differences of log10(PageRank) above the maximum of 0.28 × (95th minus 5th percentile of the series), 20 × 1.4826 × MAD of first differences, and 1e-8. Group candidates separated by at most five observations, retain the largest absolute jump in each group and split immediately after the jump. Require at least ten observations spanning at least 0.5 day. Do not merge short segments.

The displayed intervals reflect retrospective choices, including visual refinements for H7, H10, H11 and H12. The thresholds alone do not reproduce the original decisions. In the 90-day series, the first 36 H9 observations met both minima but were outside the displayed fits. Two H10 gaps have eight observations each. The diagnostic H9 fit is reported separately. Whole-window comparisons use all observations and do not depend on these choices.

## Files and interpretation

* `network.py`, `counts.py` and `run.py`: graph, spatial comparisons, matching and cumulative PageRank. `endpoints_reference.csv` uses one-based catalog row numbers to check controls in full mode.
* `analysis.py`, `reporting.py` and `verify.py`: paired tests, break detection, HAC fits and checks against reference tables.
* `relative_pr.csv.gz` and `window_keys.csv`: derived time series and numeric window labels for quick mode. The series contain the hub, a window label, seconds relative to the endpoint, N and PageRank. Neither source locations nor absolute timestamps are columns in these series.
* `quick_results/` and `rerun/`: generated locally. See `fits.csv`, `breaks.csv`, `panels.csv`, `unlisted.csv`, `H9_diagnostic.csv`, `automatic_only.csv`, `paired_slopes.csv` and `sensitivity.csv` there. Full mode also creates cell metrics, hub eligibility counts, angle checks, event-count comparison, matched endpoints and trajectory data.

This reconstruction is limited to the analyses above. It does not recover the original plotting and animation scripts, the original visual decisions, magnitude-shuffle experiments, declustering analyses or all spatial resolutions. Agreement with the reported tables is a reproducibility check, not an independent earthquake-prediction study.
