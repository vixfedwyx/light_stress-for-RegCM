from pathlib import Path
import importlib.util
import sys
import os

os.environ.setdefault("MPLBACKEND", "Agg")
import numpy as np
import xarray as xr

ROOT = Path(__file__).resolve().parents[1]
CACHE = ROOT / "GPP" / "new-1"
TAG = "同源GPP-20261112"

def load(name, tag, transform=None):
    path = ROOT / name
    spec = importlib.util.spec_from_file_location(tag, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[tag] = module
    if transform is None:
        spec.loader.exec_module(module)
    else:
        text = transform(path.read_text(encoding="utf-8-sig"))
        exec(compile(text, str(path), "exec"), module.__dict__)
    return module

def output(folder, number):
    stems = {
        "6-4": "数据对比图2-2-style2",
        "6-5": "图6-5-GPP对比-6至11月-剔极值",
        "6-7": "观测-sim1-sim2-LUE-PAR分箱图-sim2PAR基准-含MAE_RMSE-剔极值",
        "6-8": "海拔对比图-3-大字体-剔极值-版式修订",
        "6-10": "综合评估图_去除PAR-RECO-大字体",
        "6-11": "格兰杰检验四路径海拔分布组图-大字体-剔极值",
    }
    path = ROOT / folder / f"{stems[number]}-{TAG}.png"
    if path.exists():
        raise FileExistsError(path)
    return path

def observations():
    with xr.open_dataset(CACHE / "观测同期气候态缓存.nc", engine="scipy") as ds:
        field = ds.observation.load()
    assert np.array_equal(field.month, np.arange(1, 13))
    lon, lat = np.meshgrid(field.lon.values, field.lat.values)
    return lat, lon, field

def figure64():
    m = load("数据对比图2.py", "spatial")
    lat, lon, field = observations()
    old = m.load_obs_monthly
    m.load_obs_monthly = lambda spec: (lat, lon, field.values) if spec.name == "GPP" else old(spec)
    m.OUTPUT_FILE = str(output(".", "6-4"))
    m.plot_main()

def figure65():
    m = load("GPP/sp1/图6-5-GPP对比-6至11月.py", "gpp_comparison")
    with xr.open_dataset(CACHE / "GPP计算缓存.nc", engine="scipy") as ds:
        ds = ds.load()
    pre, post = ds.bias_sim1.values, ds.bias_sim2.values
    stats = m.calculation.build_monthly_stats(pre, post, filter_extremes=True)
    m.plot_combined_figure(ds.lat.values, ds.lon.values, ds.improvement.values,
                           pre, post, stats, str(output("GPP/sp1", "6-5")), filter_extremes=True)

def figure67():
    stage = ROOT / "LUE分箱图/sp1" / TAG
    stage.mkdir(exist_ok=True)

    def isolate(text):
        import re
        text, n = re.subn(r'lue_output_dir = r"[^"]+"', f'lue_output_dir = {str(stage)!r}', text)
        assert n == 1
        text, n = re.subn(r'os\.path\.join\(par_dir, (f?"APAR_climatology[^"]*")\)',
                         lambda m: f"os.path.join({str(stage)!r}, {m[1]})", text)
        assert n == 2
        return text
    m = load("LUE-PAR气候态分箱图.py", "lue_binning", isolate)
    _, _, field = observations()
    old = m.load_gpp_data
    def new_gpp(path):
        lat, lon, _ = old(path)
        target = field.interp(lat=lat if lat.ndim == 1 else lat[:, 0],
                              lon=lon if lon.ndim == 1 else lon[0])
        return lat, lon, target.values
    m.load_gpp_data = new_gpp
    m.OUTPUT_DIR = str(stage)
    Path(m.OUTPUT_DIR).mkdir(exist_ok=True)
    m.main()
    source = stage / (output("LUE分箱图/sp1", "6-7").name.removesuffix(f"-{TAG}.png") + ".png")
    dest = output("LUE分箱图/sp1", "6-7")
    with source.open("rb") as f, dest.open("xb") as out:
        import shutil
        shutil.copyfileobj(f, out)

def figure68():

    path = ROOT / "海拔对比.py"
    m = type(sys)("elevation")
    m.__file__ = str(path)
    sys.modules[m.__name__] = m
    source = path.read_text(encoding="utf-8-sig")

    line = "                ax_3d.plot_wireframe(x_s, y_s, z_wire, rstride=1, cstride=1, color='k', linewidth=0.35)"
    assert source.count(line) == 1
    source = source.replace(line, "                pass  # no wireframe in the reference figure")
    label = "f'{p:.1f}%', va='center', ha='left', fontsize=14)"
    assert source.count(label) == 1
    source = source.replace(label, "f'{p:.1f}%', va='center', ha='left', fontsize=20)")
    source = source.replace("ax_3d_arl.set_xlim(3.25, 5.0)", "ax_3d_arl.set_xlim(3.0, 5.15)")
    source = source.replace("ticks_km = np.arange(3.25, 5.0001, 0.25)", "ticks_km = np.array([3, 4, 5])")
    source = source.replace('[f"{t:.2f}" for t in ticks_km]', '[str(t) for t in ticks_km]')
    a, b = source.split("def main(use_preprocessed=False):", 1)
    dest = output("海拔/sp1", "6-8")
    b = b.replace("海拔对比图-3-大字体-剔极值.png", dest.name)
    exec(compile(a + "def main(use_preprocessed=False):" + b, str(path), "exec"), m.__dict__)
    lat, lon, field = observations()
    def source_gpp(min_valid=None):
        vals = field.values.copy()
        if min_valid is not None:
            vals[vals < min_valid] = np.nan
        return lat, lon, vals
    m.load_observed_gpp = source_gpp
    old = m._load_preprocessed_npz
    def cached(path):
        values = old(path)
        if values is None:
            raise FileNotFoundError(path)
        y, x, _ = m.load_simulated_gpp(m.SIM1_FILE_GPP, "Sim1")
        yy, xx, gpp = source_gpp(m.OBS_MIN_VALID_GPP)
        values["gpp_obs_r"] = m.regrid_to_common_grid(yy, xx, gpp, y, x)
        return values
    m._load_preprocessed_npz = cached
    m.main(use_preprocessed=True)
    if not dest.is_file():
        raise RuntimeError(f"Missing output: {dest}")

if __name__ == "__main__":
    globals()["figure" + sys.argv[1]]()
