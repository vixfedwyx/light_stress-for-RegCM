import importlib.util
from pathlib import Path

import cartopy.crs as ccrs
from cartopy.mpl.ticker import LatitudeFormatter, LongitudeFormatter
import geopandas as gpd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
import xarray as xr

HERE = Path(__file__).resolve().parent
PROGRAM = HERE.parent
MAP_MONTHS = range(6, 12)
STATION_MONTHS = range(1, 13)
SITES = {
    "苏里": ("Suli", "b", (-9, 12)),
    "玛曲": ("Maqu", "c", (-10, 12)),
    "红原": ("Hongyuan", "d", (-10, -13)),
    "那曲": ("Naqu", "e", (-11, -13)),
}
SERIES = {
    "OBS": ("Observation", "#222222", "o"),
    "Sim1": ("Sim1", "#286aa6", "s"),
    "Sim2": ("Sim2", "#cc6528", "^"),
}
UNIT = r"$\mathrm{g\ C\ m^{-2}\ month^{-1}}$"

def original_calculation():
    spec = importlib.util.spec_from_file_location("original_gpp", PROGRAM / "新GPP对比图.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module

def draw_map(fig, slot, locations):
    core = original_calculation()
    proj = ccrs.PlateCarree()
    ax = fig.add_subplot(slot, projection=proj)
    cache = PROGRAM / "GPP" / "new-1" / "GPP计算缓存.nc"
    with xr.open_dataset(cache, engine="scipy") as ds:
        months = ds.improvement.sel(month=list(MAP_MONTHS))
        assert np.array_equal(months.month, list(MAP_MONTHS))

        improvement = months.mean("month", skipna=False).values
        lat, lon = core._make_coords_finite(ds.lat.values, ds.lon.values)
    border = gpd.read_file(core.SHAPEFILE_PATH).to_crs(epsg=4326)
    mesh = ax.pcolormesh(lon, lat, improvement, cmap="RdBu_r", vmin=-40, vmax=40,
                         shading="auto", transform=proj, rasterized=True)
    ax.add_geometries(border.geometry, crs=proj, edgecolor="black", facecolor="none",
                      linewidth=.95, zorder=3)
    ax.set_extent([72, 105, 24, 42], crs=proj)
    ax.set_xticks([75, 85, 95, 105], crs=proj)
    ax.set_yticks([25, 35], crs=proj)
    ax.xaxis.set_major_formatter(LongitudeFormatter())
    ax.yaxis.set_major_formatter(LatitudeFormatter())
    ax.tick_params(labelsize=13, length=4)
    ax.text(.025, .95, "(a)", transform=ax.transAxes, va="top", fontsize=12, weight="bold")
    for site, (label, panel, offset) in SITES.items():
        loc = locations.loc[site]
        xy = (loc.station_lon, loc.station_lat)
        ax.scatter(*xy, transform=proj, s=38, color="#171717", edgecolors="white",
                   linewidths=1.1, zorder=5)
        ax.annotate(f"{label} ({panel})", xy=xy, xytext=offset, textcoords="offset points",
                    ha="right", va="center", fontsize=12, weight="bold", zorder=6,
                    arrowprops=dict(arrowstyle="-", lw=.7, color="#292929", shrinkA=2, shrinkB=4))
        print(f"{site}: grid ({loc.grid_iy}, {loc.grid_jx}), map mean "
              f"{improvement[int(loc.grid_iy), int(loc.grid_jx)]:+.2f}")
    cbar = fig.colorbar(mesh, ax=ax, orientation="horizontal", shrink=.88, aspect=35, pad=.08,
                       ticks=[-40, -20, 0, 20, 40], extend="both")
    cbar.ax.tick_params(labelsize=13, length=4)
    cbar.set_label("Jun–Nov mean GPP error reduction\n"
                   r"$|\mathrm{Sim1}-\mathrm{RS}|-|\mathrm{Sim2}-\mathrm{RS}|$"
                   f"  ({UNIT})", fontsize=13, labelpad=7)

def draw_station(ax, panel, data, show_month_label):
    assert not data.duplicated(["year", "month"]).any()
    assert data[list(SERIES)].notna().all().all()
    means = data.groupby("month")[list(SERIES)].mean().reindex(STATION_MONTHS)
    assert means.notna().all().all()
    for key, (_, color, marker) in SERIES.items():
        ax.plot(means.index, means[key], color=color, marker=marker, ms=4.8, lw=1.6)
    rmse = data[["Sim1", "Sim2"]].sub(data["OBS"], axis=0).pow(2).mean().pow(.5)
    change = (1 - rmse.Sim2 / rmse.Sim1) * 100
    years = f"{data.year.min()}–{data.year.max()}"
    ax.text(.035, .95, f"({panel}) {years}", transform=ax.transAxes,
            va="top", fontsize=12, weight="bold")
    ax.text(.98, .96, f"RMSE {rmse.Sim1:.1f} → {rmse.Sim2:.1f}\n{change:.1f}% lower",
            transform=ax.transAxes, ha="right", va="top", fontsize=12, linespacing=1.35)
    ax.set(xlim=(.7, 12.3), ylim=(0, 1.45 * means.max().max()), xticks=list(STATION_MONTHS))
    ax.tick_params(axis="both", labelsize=13)
    if show_month_label:
        ax.set_xlabel("Month")
    ax.spines[["top", "right"]].set_visible(False)

def main():
    plt.rcParams.update({"font.family": "DejaVu Sans", "axes.labelsize": 13})
    paired = pd.read_csv(HERE / "GPP_月配对.csv")
    locations = pd.read_csv(HERE / "GPP_站点网格.csv").set_index("station")
    data = paired[paired.station.isin(SITES)]

    fig = plt.figure(figsize=(16.8, 7.3), facecolor="white")
    gs = fig.add_gridspec(2, 3, width_ratios=[1.75, 1, 1], left=.047, right=.98,
                          bottom=.11, top=.88, hspace=.45, wspace=.32)
    handles = [Line2D([], [], color=color, marker=marker, lw=1.6, ms=5, label=label)
               for label, color, marker in SERIES.values()]
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(.739, .965), ncols=3,
               frameon=False, fontsize=14)
    draw_map(fig, gs[:, 0], locations)
    for i, (site, (_, panel, _)) in enumerate(SITES.items()):
        row, col = divmod(i, 2)
        ax = fig.add_subplot(gs[row, col + 1])
        draw_station(ax, panel, data[data.station.eq(site)], show_month_label=row == 1)
        if col == 0:
            ax.set_ylabel(f"GPP ({UNIT})")
    output = HERE / "05_Four_stations_GPP_annual_cycle_and_improvement_map_v2.png"
    temporary = output.with_suffix(".tmp")
    try:
        fig.savefig(temporary, format="png", dpi=400, facecolor="white")
        temporary.replace(output)
    finally:
        temporary.unlink(missing_ok=True)
    plt.close(fig)
    print(output)

if __name__ == "__main__":
    main()
