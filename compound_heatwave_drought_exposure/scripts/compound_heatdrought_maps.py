#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Compound heatwave-drought exposure maps, Mayo-Louti (North Cameroon), from AgERA5.
PALM-TREEs metric tool: ONE script, from the cleaned AgERA5 files to the two figures.

WHAT IT PRODUCES (folder --out, default ./output)
    Map_Compound_north_cameroon.png/.pdf    Frequency | Maximum duration | Severity   (per 0.1 degree cell)
    Map_Components_north_cameroon.png/.pdf  Mean heatwave days | Mean drought days | Mean compound days per season
    cell_metrics_north_cameroon.csv         the numbers behind the maps, one row per cell

DEFINITIONS (dry season 1 November - 31 May; parameters in PARAMS below)
    Heat day       Tmax above the calendar-day 90th percentile (15-day window, all years and all cells pooled)
    Heatwave       at least 3 consecutive heat days
    Drought        30-day sum of (precipitation - ET0) below its calendar-day 10th percentile, for at least 7 days
    Compound day   a day that is both in a heatwave and in a drought spell
    Compound event an unbroken run of compound days
    Frequency      mean number of compound events per season (complete seasons only)
    Max duration   longest compound event in the whole record (days)
    Severity       on each compound day: (Tmax - heat threshold)/sd + (drought threshold - 30-day deficit)/sd,
                   each sd = standard deviation of that exceedance over all in-season days of the cell;
                   summed over the compound days of a season, then averaged over seasons (0 if no event). Unit-less.

INPUT (cleaned AgERA5 files, daily, 0.1 degree, 1995-2025, made by prep_AgERA5_daily_CMR_DRC.sh)
    <data>/t2m_max/CMR_DRC_clean/T2m_Max_degC_AgERA5_CMR_DRC_1995_2025.nc             Temperature_Air_2m_Max_24h (degC)
    <data>/precip/CMR_DRC_clean/Precip_AgERA5_CMR_DRC_1995_2025.nc                    Precipitation_Flux (mm/day)
    <data>/ref_evap_transp/CMR_DRC_clean/ET0_PM_FAO56_AgERA5_CMR_DRC_1995_2025.nc     ReferenceET_PenmanMonteith_FAO56 (mm/day)
    <shapefile>   polygon of Mayo-Louti (GADM 4.1 level 2): a .shp file or a folder holding exactly one .shp
    A cell is used when its CENTRE lies inside the polygon (36 cells for Mayo-Louti).

RUN
    python compound_heatdrought_maps.py --data ./data --shapefile ./data/shapefile/Mayo_Louti --out ./output
    python compound_heatdrought_maps.py --grid grid_north_cameroon.npz --shapefile ...    (skip the NetCDF step, see below)
    Add --local to use per-cell thresholds instead of thresholds pooled over the cells (see "Using it responsibly").

REQUIRES numpy, pandas, matplotlib; xarray + netCDF4 only to read the NetCDF files (not needed with --grid).
No GIS package is needed: the shapefile is read by a small built-in reader.

USING IT RESPONSIBLY (short version; full text in the metric-tool documentation)
    Valid for a semi-arid, strongly seasonal climate such as Mayo-Louti. Needs daily Tmax, precipitation and ET0 for
    about 30 years. Values are relative exposure, not impact probabilities; do not compare absolute values between
    regions, and report the PARAMS with every result.
"""
import argparse
import glob
import os
import struct
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.path import Path
import numpy as np
import pandas as pd

# ------------------------------------------------------------------ PARAMETERS
PARAMS = dict(
    season_start=11, season_end=5,           # November - May (season is named after the year of its November)
    heat_pct=90, heat_min_days=3,            # heat day: Tmax above the 90th percentile; heatwave: >= 3 days
    window=7,                                # calendar-day percentile uses +/- 7 days (15-day window)
    drought_win=30, drought_pct=10,          # 30-day (P - ET0) sum below its 10th percentile
    drought_min_days=7,                      # drought spell: >= 7 days
    min_season_coverage=0.9,                 # drop seasons with less than 90% valid days (partial first/last season)
)
FILES = {                                    # name in the cleaned folder, variable inside the file
    "tmax_C":    ("t2m_max/CMR_DRC_clean/T2m_Max_degC_AgERA5_CMR_DRC_1995_2025.nc", "Temperature_Air_2m_Max_24h"),
    "precip_mm": ("precip/CMR_DRC_clean/Precip_AgERA5_CMR_DRC_1995_2025.nc", "Precipitation_Flux"),
    "et0_mm":    ("ref_evap_transp/CMR_DRC_clean/ET0_PM_FAO56_AgERA5_CMR_DRC_1995_2025.nc", "ReferenceET_PenmanMonteith_FAO56"),
}
AREA_KEY, AREA_TITLE = "north_cameroon", "Mayo-Louti (North Cameroon)"


def info(msg):
    print(f"[info] {msg}")


# ------------------------------------------------------------------ SHAPEFILE (built-in reader, polygons only)
def read_shp_rings(path):
    if os.path.isdir(path):
        shp = glob.glob(os.path.join(path, "*.shp"))
        if len(shp) != 1:
            raise FileNotFoundError(f"Expected exactly one .shp in {path}, found {shp}")
        path = shp[0]
    b = open(path, "rb").read()
    rings, pos = [], 100
    while pos < len(b):
        _, clen = struct.unpack(">2i", b[pos:pos + 8])
        rec = b[pos + 8:pos + 8 + clen * 2]
        stype, = struct.unpack("<i", rec[:4])
        if stype in (5, 15, 25):
            nparts, npts = struct.unpack("<2i", rec[36:44])
            parts = list(struct.unpack(f"<{nparts}i", rec[44:44 + 4 * nparts])) + [npts]
            off = 44 + 4 * nparts
            xy = np.array(struct.unpack(f"<{2 * npts}d", rec[off:off + 16 * npts])).reshape(-1, 2)
            rings += [xy[parts[k]:parts[k + 1]] for k in range(nparts)]
        pos += 8 + clen * 2
    return rings


def cells_inside(rings, lon, lat):
    """True for the cells whose centre lies inside the polygon (lat, lon grid)."""
    LON, LAT = np.meshgrid(lon, lat)
    pts = np.column_stack([LON.ravel(), LAT.ravel()])
    inside = np.zeros(len(pts), bool)
    for r in rings:
        inside |= Path(r).contains_points(pts)
    return inside.reshape(LON.shape)


# ------------------------------------------------------------------ INPUT: cleaned AgERA5 NetCDF -> grid
def load_grid_from_netcdf(data_dir, rings):
    import xarray as xr                                   # only needed here
    grid, full_time, boxes = {}, None, None
    for col, (rel, var) in FILES.items():
        path = os.path.join(data_dir, rel)
        if not os.path.exists(path):
            raise FileNotFoundError(f"{path} not found. Run prep_AgERA5_daily_CMR_DRC.sh for this variable first.")
        info(f"reading {col} from {path}")
        with xr.open_dataset(path) as ds:
            name = var if var in ds.data_vars else list(ds.data_vars)[0]
            da = ds[name]
            da = da.assign_coords(time=pd.DatetimeIndex(da["time"].values).normalize())
            if boxes is None:
                lon, lat = ds["lon"].values, ds["lat"].values
                mask = cells_inside(rings, lon, lat)
                ii, jj = np.where(mask)
                if len(ii) == 0:
                    raise ValueError("No grid cell centre falls inside the polygon: check the shapefile and the grid.")
                rs, cs = slice(ii.min(), ii.max() + 1), slice(jj.min(), jj.max() + 1)
                boxes = (rs, cs)
                grid.update(lon=lon[cs], lat=lat[rs], mask=mask[rs, cs])
                full_time = pd.date_range(da["time"].values.min(), da["time"].values.max(), freq="D")
            rs, cs = boxes
            sub = da.isel(lat=rs, lon=cs).load()
            sub = sub.isel(time=~sub.indexes["time"].duplicated()).reindex(time=full_time)
            arr = sub.values.astype("float32")
            arr[:, ~grid["mask"]] = np.nan
            grid[col] = arr
    grid["time"] = full_time.values.astype("datetime64[D]")
    info(f"{int(grid['mask'].sum())} cells inside the polygon, {len(full_time)} days "
         f"({full_time[0]:%Y-%m-%d} to {full_time[-1]:%Y-%m-%d})")
    return grid


def load_grid_from_npz(path):
    z = np.load(path)
    return {k: z[k] for k in z.files}


# ------------------------------------------------------------------ EVENT DEFINITIONS
def doy365(dates):
    """Day of year on a 365-day calendar (29 Feb merged with 28 Feb)."""
    d = pd.DatetimeIndex(dates)
    doy = d.dayofyear.values.copy()
    doy = np.where(d.is_leap_year & (doy > 59), doy - 1, doy)
    return np.minimum(doy, 365)


def calday_percentile(values, dates, q, half_window):
    """Calendar-day percentile (one value per day), circular +/- half_window window pooled over all years."""
    doy = doy365(dates)
    v = np.asarray(values, float)
    thr = np.full(366, np.nan)
    pooled = [v[doy == d] for d in range(1, 366)]
    for d in range(1, 366):
        idx = [((d - 1 + k) % 365) + 1 for k in range(-half_window, half_window + 1)]
        x = np.concatenate([pooled[i - 1] for i in idx])
        x = x[~np.isnan(x)]
        if len(x) >= 30:
            thr[d] = np.percentile(x, q)
    return thr[doy]


def mark_runs(flag, min_len):
    """Mark whole runs of True of length >= min_len. Returns (marked, [(start, length)])."""
    flag = np.asarray(flag, bool)
    marked = np.zeros_like(flag)
    runs, i, n = [], 0, len(flag)
    while i < n:
        if flag[i]:
            j = i
            while j + 1 < n and flag[j + 1]:
                j += 1
            if j - i + 1 >= min_len:
                marked[i:j + 1] = True
                runs.append((i, j - i + 1))
            i = j + 1
        else:
            i += 1
    return marked, runs


def season_labels(dates, start_m, end_m):
    """(in_season, season_year); a season runs start_m -> end_m and is named after the year it starts."""
    d = pd.DatetimeIndex(dates)
    m = d.month.values
    if start_m > end_m:
        return (m >= start_m) | (m <= end_m), np.where(m >= start_m, d.year.values, d.year.values - 1)
    return (m >= start_m) & (m <= end_m), d.year.values


def expected_days(y, start_m, end_m):
    a = pd.Timestamp(y, start_m, 1)
    end_y = y + 1 if start_m > end_m else y
    return (pd.Timestamp(end_y, end_m, 1) + pd.offsets.MonthEnd(0) - a).days + 1


def runs_by_season(flag, in_season, sy, min_len):
    """mark_runs inside every season separately (no event crosses seasons)."""
    marked = np.zeros(len(flag), bool)
    n_events, max_dur = {}, {}
    for y in np.unique(sy[in_season]):
        idx = np.where(in_season & (sy == y))[0]
        mk, runs = mark_runs(flag[idx], min_len)
        marked[idx] = mk
        n_events[y] = len(runs)
        max_dur[y] = max([r[1] for r in runs], default=0)
    return marked, n_events, max_dur


def d30_series(df, p):
    """Trailing 30-day sum of (precipitation - ET0)."""
    return (df["precip_mm"] - df["et0_mm"]).rolling(p["drought_win"], min_periods=int(0.8 * p["drought_win"])).sum().values


def cell_frame(g, i, j):
    df = pd.DataFrame({c: g[c][:, i, j] for c in ("precip_mm", "et0_mm", "tmax_C")}, index=pd.DatetimeIndex(g["time"]))
    return df.rename_axis("date")


def regional_thresholds(g, cells, p):
    """Calendar-day thresholds pooled over ALL cells (keeps the real spatial differences)."""
    dates = pd.DatetimeIndex(g["time"])
    tmax = np.concatenate([g["tmax_C"][:, i, j] for i, j in cells])
    d30 = np.concatenate([d30_series(cell_frame(g, i, j), p) for i, j in cells])
    rep = np.tile(dates.values, len(cells))
    n = len(dates)
    return dict(heat=calday_percentile(tmax, rep, p["heat_pct"], p["window"])[:n],
                drought=calday_percentile(d30, rep, p["drought_pct"], p["window"])[:n])


def cell_metrics(df, p, thr=None):
    """Metrics of one cell. thr=None -> the cell's own (local) thresholds."""
    dates = df.index
    ins, sy = season_labels(dates, p["season_start"], p["season_end"])
    tmax = df["tmax_C"].values
    thr_h = thr["heat"] if thr else calday_percentile(tmax, dates, p["heat_pct"], p["window"])
    heat_day = np.nan_to_num(tmax > thr_h, nan=0).astype(bool) & ins
    heatwave, _, _ = runs_by_season(heat_day, ins, sy, p["heat_min_days"])

    d30 = d30_series(df, p)
    thr_d = thr["drought"] if thr else calday_percentile(d30, dates, p["drought_pct"], p["window"])
    dry_day = np.nan_to_num(d30 <= thr_d, nan=0).astype(bool) & ins
    drought, _, _ = runs_by_season(dry_day, ins, sy, p["drought_min_days"])

    compound, cp_ev, cp_dur = runs_by_season(heatwave & drought, ins, sy, 1)

    # severity: standardised exceedances, summed over compound days
    e1, e2 = tmax - thr_h, thr_d - d30
    s1, s2 = np.nanstd(e1[ins]), np.nanstd(e2[ins])
    day_sev = np.nan_to_num(np.where(compound, np.clip(e1 / s1, 0, None) + np.clip(e2 / s2, 0, None), 0.0))
    sev = pd.Series(day_sev, index=dates).groupby(sy).sum()

    rows = []
    for y in np.unique(sy[ins]):
        m = ins & (sy == y)
        rows.append(dict(season=y, days=expected_days(y, p["season_start"], p["season_end"]),
                         valid=int(np.isfinite(tmax[m]).sum()), heat=int(heatwave[m].sum()),
                         drought=int(drought[m].sum()), comp_days=int(compound[m].sum()),
                         comp_events=cp_ev[y], comp_maxdur=cp_dur[y], severity=float(sev.get(y, 0.0))))
    s = pd.DataFrame(rows)
    s = s[s.valid >= p["min_season_coverage"] * s.days]          # complete seasons only
    return dict(freq_events=s.comp_events.mean(), max_duration=s.comp_maxdur.max(), severity=s.severity.mean(),
                heat_days=s.heat.mean(), drought_days=s.drought.mean(), compound_days=s.comp_days.mean(),
                pct_seasons_with_event=100 * (s.comp_days > 0).mean(), n_seasons=len(s))


# ------------------------------------------------------------------ MAPS
def draw(ax, lon, lat, arr, rings, cmap, label):
    pc = ax.pcolormesh(lon, lat, arr, cmap=cmap, shading="nearest", vmin=0)
    for r in rings:
        ax.plot(r[:, 0], r[:, 1], color="black", lw=1.1)
    ax.set_aspect(1.0)
    ax.set_xlabel("Longitude (°E)"); ax.set_ylabel("Latitude (°)")
    plt.colorbar(pc, ax=ax, fraction=0.046, pad=0.03).set_label(label)
    allr = np.vstack(rings)
    ax.set_xlim(allr[:, 0].min() - 0.05, allr[:, 0].max() + 0.05)
    ax.set_ylim(allr[:, 1].min() - 0.05, allr[:, 1].max() + 0.05)
    ax.grid(alpha=0.25, lw=0.5)


def make_maps(out_dir, lon, lat, M, rings, n_cells, mode):
    nse = int(np.nanmax(M["n_seasons"]))
    for fname, titles, keys, labels, cmaps, sup, foot in (
        ("Map_Compound", ("Frequency", "Maximum duration", "Severity"),
         ("freq_events", "max_duration", "severity"),
         ("compound events per season", "days", "severity index per season"),
         ("YlOrRd", "OrRd", "Reds"),
         f"{AREA_TITLE}: compound heatwave + drought, Nov-May season",
         f"AgERA5 0.1° cells (n={n_cells}), {nse} complete seasons; thresholds: {mode}. "
         "Severity = summed standardised exceedance over compound days."),
        ("Map_Components", ("Mean heatwave days per season", "Mean drought days per season", "Mean compound days per season"),
         ("heat_days", "drought_days", "compound_days"),
         ("days per season",) * 3, ("YlOrRd", "OrRd", "Reds"),
         f"{AREA_TITLE}: seasonal mean of hazard days, Nov-May seasons",
         f"Mean over {nse} complete seasons, per AgERA5 0.1° cell; thresholds: {mode}.")):
        fig, axes = plt.subplots(1, 3, figsize=(17, 5.6))
        for ax, t, k, lab, cm in zip(axes, titles, keys, labels, cmaps):
            draw(ax, lon, lat, M[k], rings, cm, lab)
            ax.set_title(t, fontweight="bold")
        fig.suptitle(sup, fontsize=14, fontweight="bold", y=1.02)
        fig.text(0.5, -0.03, foot, ha="center", fontsize=9)
        fig.tight_layout()
        for ext in ("png", "pdf"):
            fig.savefig(os.path.join(out_dir, f"{fname}_{AREA_KEY}.{ext}"), dpi=300, bbox_inches="tight")
        plt.close(fig)


# ------------------------------------------------------------------ MAIN
def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[1], formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--data", default=os.environ.get("PALMTREES_DATA", "./data"), help="folder with the cleaned AgERA5 files")
    ap.add_argument("--shapefile", default=os.environ.get("SHP_NORTH_CAMEROON", "./data/shapefile/Mayo_Louti"),
                    help="Mayo-Louti polygon (.shp or folder with one .shp)")
    ap.add_argument("--out", default=os.environ.get("PALMTREES_OUT", "./output"), help="output folder")
    ap.add_argument("--grid", help="optional .npz with the daily grid (time, lon, lat, mask, tmax_C, precip_mm, et0_mm) "
                                   "instead of reading the NetCDF files")
    ap.add_argument("--local", action="store_true", help="per-cell thresholds instead of pooled (regional) thresholds")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    mode = "local" if a.local else "regional"

    rings = read_shp_rings(a.shapefile)
    g = load_grid_from_npz(a.grid) if a.grid else load_grid_from_netcdf(a.data, rings)
    mask = g["mask"]
    cells = [(int(i), int(j)) for i, j in zip(*np.where(mask))]
    info(f"{len(cells)} cells, thresholds: {mode}")
    thr = None if a.local else regional_thresholds(g, cells, PARAMS)

    keys = ("freq_events", "max_duration", "severity", "heat_days", "drought_days", "compound_days",
            "pct_seasons_with_event", "n_seasons")
    M = {k: np.full(mask.shape, np.nan) for k in keys}
    rows = []
    for n, (i, j) in enumerate(cells, 1):
        cm = cell_metrics(cell_frame(g, i, j), PARAMS, thr)
        for k in keys:
            M[k][i, j] = cm[k]
        rows.append(dict(lon=float(g["lon"][j]), lat=float(g["lat"][i]), **cm))
        if n % 10 == 0:
            info(f"  {n}/{len(cells)} cells done")
    out = pd.DataFrame(rows)
    out.round(4).to_csv(os.path.join(a.out, f"cell_metrics_{AREA_KEY}.csv"), index=False)
    info(f"frequency {out.freq_events.min():.2f}-{out.freq_events.max():.2f} events/season, "
         f"max duration {out.max_duration.min():.0f}-{out.max_duration.max():.0f} d, "
         f"severity {out.severity.min():.2f}-{out.severity.max():.2f}")
    make_maps(a.out, g["lon"], g["lat"], M, rings, len(cells), mode)
    info(f"Done. Maps and cell_metrics_{AREA_KEY}.csv are in {a.out}")


if __name__ == "__main__":
    main()
