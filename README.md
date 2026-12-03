# Arctic floe trajectory workflow (April–August 2025)

Portable MATLAB pipeline for three CONTRASTS floes. The processing is separated from plotting.

## Run order

1. `A00_download_OSISAF` — retrieve missing OSI SAF merged 48-hour drift NetCDF fields. Existing **valid** files are skipped, failed or incomplete files are retried. The default inclusive end-date range is 31 March–1 August 2025, with a boundary-day buffer for interpolation.
2. `A01_backtrajectories` — calculate daily noon-UTC floe positions using the **unchanged validated M3 scheme** and GPS buoy observations. Saves `output/trajectories.mat` and `output/trajectories.csv`.
3. `A02_floe_trajectories` — plot the saved tracks; does not recompute tracking. Saves `figures/A02_floe_trajectories.png` at 300 dpi.

Run the scripts **from any working directory**. Each script locates data relative to its own file directory. The scripts must remain together at the project root.

## Directory layout

```text
project/
  A00_download_OSISAF.m
  A01_backtrajectories.m
  A02_floe_trajectories.m
  data/
    ice_drift_osisaf/              <- populated by A00
    SVP buoys/
      2025P326_data/
        2025P326_300534067527860_proc.csv
      2025P333_data/
        2025P333_300534067624300_proc.csv
      2025P323_data/
        2025P323_300534067521880_proc.csv
  output/                       <- populated by A01
  figures/                      <- populated by A02
```

**The three GPS CSV files are not included in this archive.** Supply those exact processed buoy CSVs (timestamp, latitude, longitude in the first three columns). The processing script expects timestamps formatted as `yyyy-MM-dd'T'HH:mm:ss` and uses buoy-specific end dates (20, 23 and 26 August 2025). The output cannot be reproduced without these inputs.

## Software

- MATLAB with `datetime`, `scatteredInterpolant`, `ncinfo`/`ncread`, `websave`, and `exportgraphics` support. A recent MATLAB release is recommended.
- Internet access for A00, unless the required NetCDF fields already exist.
- [M_Map](https://www.eoas.ubc.ca/~rich/map.html) on the MATLAB path for A02 only. The optional GSHHS intermediate-resolution coastline data improves land outlines; A02 can fall back to `m_coast`.
- A00 retains the MET Norway THREDDS HTTP file-server URL pattern from the original supplied downloader. If the archive location changes, update `baseURL` in A00. This URL has not been successfully tested end-to-end from this environment.

## What the scripts do not change

A01's M3 projected backward-integration logic, 48 h drift-field interpolation, gap/nearest-neighbor fallback, accepted status flags, GPS processing, validation tests, study period, and output variables are maintained from the supplied working script. A02 preserves the selected floe colors (pink / purple / green), dotted reconstructed trajectories, solid GPS tracks, the start/first-GPS/end markers, coastline-only map and graticule.

## Data attribution

OSI SAF low-resolution sea-ice drift product, hosted by the Norwegian Meteorological Institute THREDDS service. Please cite the relevant OSI SAF product documentation and acknowledge the GPS buoy data provider in any shared analysis or publication.
