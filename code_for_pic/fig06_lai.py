from pathlib import Path
import importlib.util
import json

import numpy as np
import xarray as xr
from netCDF4 import Dataset, num2date
from PIL import Image

OUT = Path(__file__).resolve().parent
LAI = OUT.parent
SOURCE = Path("G:/WEN4/data/CHANGED/60k/clm2d-luebias-4")
BASE = LAI / "new-1" / "LAI计算缓存.nc"
PLOT = LAI / "sp1" / "图6-6-LAI对比-6至11月.py"

def read_month(year, month, ref):
    next_year, next_month = (year + 1, 1) if month == 12 else (year, month + 1)
    path = SOURCE / f"test_00.clm.regcm.h0.{next_year:04d}{next_month:02d}_2d.nc"
    with Dataset(path) as ds:
        time = ds["time"]
        bounds = ds[time.bounds][:]
        assert bounds.shape == (1, 2), path
        start, end = num2date(bounds[0], time.units, time.calendar)
        assert (start.year, start.month, start.day) == (year, month, 1), path
        assert (end.year, end.month, end.day) == (next_year, next_month, 1), path
        assert all((d.hour, d.minute, d.second) == (0, 0, 0) for d in (start, end)), path
        for key in ["lat", "lon"]:
            coord = np.ma.asarray(ds[key][:], dtype=float).filled(np.nan).squeeze()
            coord[np.abs(coord) > 1e10] = np.nan
            expected = ref[key].values
            valid = np.isfinite(expected)
            assert coord.shape == expected.shape and np.allclose(coord[valid], expected[valid], atol=1e-6, rtol=0), (path, key)
        tlai = ds["TLAI"]
        assert tlai.units.strip().lower() in ("none", "m2/m2", "m^2/m^2", "m2 m-2", "1"), path
        field = np.ma.asarray(tlai[:], dtype=float).filled(np.nan)
        assert field.shape == (1, *ref.lat.shape) and not np.isinf(field).any(), path
        values = np.where(np.abs(field[0]) < 1e15, field[0], np.nan)
        assert np.isfinite(values).any() and np.nanmin(values) >= 0, path
        seconds = (end-start).total_seconds()
        info = dict(file=str(path), year=year, month=month, start=str(start), end=str(end),
                    seconds=seconds, valid_cells=int(np.isfinite(values).sum()))
        return values, info

def main():
    spec = importlib.util.spec_from_file_location("figure65", PLOT)
    plot = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(plot)
    with xr.open_dataset(BASE, engine="scipy") as base:
        ref = base.load()
    ds = ref.copy(deep=True)
    records = []
    for month in range(1, 13):
        yrs = ref.year.values[ref.years_used_mask.sel(month=month).values == 1]
        rows = [read_month(int(year), month, ref) for year in yrs]
        records.extend(info for _, info in rows)
        fields = np.stack([value for value, _ in rows])
        count = np.isfinite(fields).sum(axis=0)
        vals = np.where(count == len(yrs), np.nansum(fields, axis=0)/len(yrs), np.nan)
        i = month-1
        old_mask = ref.common_valid_mask.values[i].astype(bool)
        mask = old_mask & np.isfinite(vals)
        assert np.array_equal(mask, old_mask), (month, "new Sim2 missing cells in the figure reference mask")
        ds.sim2.values[i] = np.where(mask, vals, np.nan)
        ds.sim2_valid_year_count.values[i] = count
        ds.bias_sim2.values[i] = ds.sim2.values[i] - ref.observation.values[i]
        ds.improvement.values[i] = np.abs(ref.bias_sim1.values[i]) - np.abs(ds.bias_sim2.values[i])
        low, high = np.percentile(ds.bias_sim2.values[i][mask], [plot.BC_PCT_LO, plot.BC_PCT_HI])
        keep = mask & (ds.bias_sim2.values[i] >= low) & (ds.bias_sim2.values[i] <= high)
        ds.p5p95_keep_sim2.values[i] = keep
        ds.p5p95_keep_paired.values[i] = keep & ref.p5p95_keep_sim1.values[i].astype(bool)
        print(month, len(yrs), int(mask.sum()), flush=True)
    ds.attrs.pop("input_signature", None)
    ds.attrs.update(title="LAI comparison with Sim2 clm2d-luebias-4", sim2_source=str(SOURCE), reference_cache=str(BASE))
    ds.to_netcdf(OUT / "LAI计算缓存.nc", engine="scipy", format="NETCDF3_64BIT")
    pre, post = ds.bias_sim1.values, ds.bias_sim2.values
    stats = plot.calculation.build_monthly_stats(pre, post, filter_extremes=True)
    stats.to_csv(OUT / "LAI逐月统计-剔极值.csv", index=False, encoding="utf-8-sig")
    png = OUT / "图6-6-LAI对比-a为5至9月-剔极值-LUEBIAS-4.png"
    plot.plot_combined_figure(ds.lat.values, ds.lon.values, ds.improvement.values, pre, post, stats, str(png),
                              filter_extremes=True, map_months=range(5, 10))
    Image.MAX_IMAGE_PIXELS = None
    with Image.open(png) as im:
        size = im.size
        im.verify()
    with Image.open(png) as im:
        im.thumbnail((1200, 1200))
        im.save(OUT / "LAI对比-预览.png")
    audit = dict(sim2_source=str(SOURCE), reference_cache=str(BASE), image_size=size, sim2_files=records,
                 common_year_counts=ds.year_count.values.tolist(),
                 common_cells=ds.common_valid_mask.sum(("iy", "jx")).values.tolist(),
                 same_reference_sim1_observation_grid_mask_and_years=True, observation_source=str(plot.calculation.OBS_SERIES), sim2_variable="TLAI")
    (OUT / "计算记录.json").write_text(json.dumps(audit, ensure_ascii=False, indent=2), encoding="utf-8")
    print(stats.to_string(index=False), flush=True)

if __name__ == "__main__":
    main()
