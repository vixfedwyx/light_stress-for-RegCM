from pathlib import Path
import json
import tempfile

import numpy as np
from netCDF4 import Dataset
from scipy.spatial import cKDTree

OUT = Path(__file__).resolve().parent
PROGRAM = OUT.parents[1]
ROOT = PROGRAM.parent
EXPERIMENT = PROGRAM/'LUE-FPAR-ALLOCATION-EXPERIMENT'
DATA = PROGRAM/'NEW-LUE-BIAS-AREA-LUE01'
LEGACY = OUT.parent/'new-sp1-面积汇总-LUE0.1-PAR20-共样本修订/plot_MaySep_full.py'
MONTHLY = OUT.parent/'逐月背景场与LUEBIAS-2-GPP空间对照/绘图与统计.py'
C_LO, C_HI = 1/1.44, 1/1.24
R_LO, R_HI = 0.2768177390098572, 2.744470810890198

def save_png(fig, destination, **kwargs):
    with tempfile.NamedTemporaryFile(dir=destination.parent, suffix='.png', delete=False) as stream:
        staged = Path(stream.name)
    try:
        fig.savefig(staged, dpi=300, facecolor='white', **kwargs)
        staged.replace(destination)
    finally:
        staged.unlink(missing_ok=True)

def read(d, k):
    return np.ma.asarray(d[k][:], dtype=float).filled(np.nan)

def effective(r, c):

    c = np.where((c > 0) & np.isfinite(c), c, 1)
    w = np.clip((c-C_LO)/(C_HI-C_LO), 0, 1)
    x = np.log(np.clip(r,R_LO,R_HI))
    y = np.log(np.maximum(R_LO,c))
    return np.where(np.isfinite(r) & (r>0),np.exp(w*x+(1-w)*np.minimum(x,y)),np.nan)

with Dataset(DATA/'outputs/LUE_bias_area_LUE01.nc') as ds:
    lat,lon = read(ds,'lat'),read(ds,'lon')
    coarse_native_r = read(ds,'lue_bias')
    count_s, count_o = read(ds,'n_sim_PAR_samples'), read(ds,'n_obs_PAR_samples')
shape = (12,)+lat.shape
xy = np.c_[lat.ravel(),lon.ravel()]
valid_native = np.flatnonzero(np.isfinite(xy).all(axis=1))
tree = cKDTree(xy[valid_native])
r = np.full((7,)+shape,np.nan)
c = r.copy()
for k in range(1,6):
    f = EXPERIMENT/'model_input'/f'light_stress_pft12_bin{k}.nc'
    with Dataset(f) as ds:
        dist,j = tree.query(np.c_[read(ds,'lat'),read(ds,'lon')])
        assert dist.max()<1.e-5 and len(np.unique(j))==len(j)
        ix=valid_native[j]
        fpar_pairs = read(ds, 'n_fpar_pairs')
        for field,key in [(r,'LIGHT_STRESS'),(c,'FPAR_RATIO')]:
            vals=read(ds,key)[:,12,:]
            valid = vals > 0
            if key == 'FPAR_RATIO':
                valid &= fpar_pairs > 0
            field[k].reshape(12,-1)[:,ix]=np.where(valid,vals,np.nan)
    valid = np.isfinite(r[k])
    assert np.allclose(r[k,valid],coarse_native_r[k,valid])
re = effective(r,c)
assert np.array_equal(np.isfinite(r),np.isfinite(re))
assert np.all(re[np.isfinite(re)] <= np.clip(r[np.isfinite(re)],R_LO,R_HI)+1.e-12)
target = np.load(PROGRAM/'LUE-AREA-AGGREGATION-AUDIT/area_weights.npz')['model_flat_indices']
with Dataset(PROGRAM/'NEW-LUE-BIAS-CORRECTED/cache/sim_monthly_inputs.nc') as ds:
    assert np.allclose(lat, read(ds, 'lat'), equal_nan=True)
    assert np.allclose(lon, read(ds, 'lon'), equal_nan=True)
    assert np.array_equal(read(ds, 'yyyymm'), [y*100+m for y in range(2001,2019) for m in range(1,13)])
    ps = read(ds, 'par_sim').reshape(216, -1)[:, target]

source = LEGACY.read_text(encoding='utf-8-sig')
source = source.replace("OUTDIR=Path(__file__).resolve().parent", "OUTDIR=output_folder")
source = source.replace("ratio=read_float(d['lue_bias']);", "ratio=lue_ratio.copy();")
source = source.replace("面积汇总背景合并图-LUE0.1-PAR20-峰值5至9月-完整分布-无f图.png", "新方法-背景场合并图.png")
source = source.replace("fig.savefig(target,dpi=600,facecolor='white',bbox_inches='tight')",
                        "save_png(fig, target, bbox_inches='tight')")
source = source.replace(
    "[patches.Patch(color=c,label=l) for c,l in zip(COLORS,labels)]",
    "[patches.Patch(color=COLORS[i], label=labels[i]) for i in (0,4,1,5,2,6,3)]",
)
source = source.replace("bbox_to_anchor=(.5,1.16),ncol=3", "bbox_to_anchor=(.5,1.18),ncol=4")
source = source.replace("fontsize=10,title_fontsize=12", "fontsize=14,title_fontsize=15")
source = source.replace("upper left',frameon=False,ncol=2,fontsize=9", "upper left',frameon=False,ncol=2,fontsize=13")
source = source.replace("'xtick.labelsize':11,'ytick.labelsize':11", "'xtick.labelsize':14,'ytick.labelsize':14")
source = source.replace("[75,80,85,90,95,100,105]", "[75,85,95,105]")
source = source.replace("ax.tick_params(axis='x',labelsize=9)", "ax.tick_params(axis='x',labelsize=14)")
source = source.replace("{labels[b]}: {0.0 if abs(x)<0.005 else x:.2f}", "{0.0 if abs(x)<0.005 else x:.2f}")
source = source.replace("va='bottom',fontsize=9,\n                    fontweight='bold'",
                        "va='bottom',fontsize=12,\n                    fontweight='bold'")
source = "\n".join(line for line in source.splitlines() if not line.startswith(
    ("    fig.text(.065,.024,", "    fig.text(.065,.006,")
)) + "\n"
source = source[:source.index("    record={'source'")] + "\nmain()\n"
assert 'ratio=lue_ratio.copy()' in source
exec(compile(source, str(LEGACY), 'exec'),
     {'__file__': str(LEGACY), 'output_folder': OUT, 'lue_ratio': r, 'save_png': save_png})

layout=MONTHLY.read_text(encoding='utf-8-sig')
imports=layout[:layout.index('with Dataset(P /')]
helpers=layout[layout.index('def add_cells'):layout.index('def background')]
ns={'__file__':str(OUT/'draw_monthly.py')}
exec(compile(imports,str(MONTHLY),'exec'),ns)
plt,ccrs,gpd=ns['plt'],ns['ccrs'],ns['gpd']
proj=ccrs.PlateCarree()
geom=gpd.read_file('E:/BO/WEN3/program/TBshp/TPBoundary_HF.shp').to_crs(4326)
norm=ns['TwoSlopeNorm'](vmin=-.6,vcenter=0,vmax=.6)
ns.update(lat=lat,lon=lon,geom=geom,proj=proj)
exec(compile(helpers,str(MONTHLY),'exec'),ns)
add_cells,setup=ns['add_cells'],ns['setup']

par=np.full((12,lat.size),np.nan)
par[:,target]=np.ma.mean(np.ma.masked_invalid(ps.reshape(18,12,-1)),axis=0).filled(np.nan)
par=par.reshape(shape)

fpar_selected = np.full(shape, np.nan)
for k, lower in enumerate(range(60, 160, 20), 1):
    in_bin = (par >= lower) & (par < lower + 20)
    fpar_selected[in_bin] = c[k, in_bin]
fpar_bias = 100 * (fpar_selected - 1)
fpar_norm = ns['TwoSlopeNorm'](vmin=-60, vcenter=0, vmax=60)

fig, axes = plt.subplots(2, 3, figsize=(12.6, 6.5), subplot_kw={'projection': proj})
fig.subplots_adjust(left=.065, right=.965, bottom=.19, top=.94, wspace=.09, hspace=.21)
for j, (ax, month, name) in enumerate(zip(axes.flat, range(5, 11), ('Jun', 'Jul', 'Aug', 'Sep', 'Oct', 'Nov'))):
    setup(ax, j >= 3, j % 3 == 0)
    if j >= 3:
        ax.set_xticks([75, 85, 95, 105], crs=proj)
    ax.tick_params(axis='both', labelsize=13)
    field = fpar_bias[month]
    assert np.isfinite(field).any(), name
    add_cells(ax, field, 'RdBu_r', fpar_norm)
    ax.set_title(name, loc='left', fontsize=14)

cb = fig.colorbar(ns['ScalarMappable'](norm=fpar_norm, cmap='RdBu_r'),
                  cax=fig.add_axes([.28, .084, .44, .024]), orientation='horizontal', extend='both')
cb.ax.tick_params(labelsize=14)
cb.set_label('100 × (Sim1 / observed − 1) (%)', fontsize=14)
save_png(fig, OUT/'FPAR相对偏差-6至11月.png')
plt.close(fig)

with Dataset('memory',memory=(PROGRAM/'GPP/LUEBIAS-2/GPP计算缓存.nc').read_bytes()) as ds:
    assert np.allclose(lat,read(ds,'lat'),equal_nan=True) and np.allclose(lon,read(ds,'lon'),equal_nan=True)
    ev=read(ds,'common_valid_mask')==1
    pre, imp=read(ds,'bias_sim1'),read(ds,'improvement')
selected=np.full(shape,np.nan)
selected_r=selected.copy()
for k,lower in enumerate(range(60,160,20),1):
    q=(par>=lower)&(par<lower+20)
    selected[q]=re[k,q]
    selected_r[q]=r[k,q]
log=np.log10(selected)
fig,axes=plt.subplots(2,3,figsize=(12,7.05),subplot_kw={'projection':proj})
fig.subplots_adjust(left=.055,right=.98,bottom=.19,top=.86,wspace=.09,hspace=.16)
counts=[]
for j,(ax,m,name) in enumerate(zip(axes.flat,range(5,11),('Jun','Jul','Aug','Sep','Oct','Nov'))):
    setup(ax,j>=3,j%3==0)
    ok=np.isfinite(log[m])
    add_cells(ax,np.where(ev[m]&~ok,1,np.nan),face='#e5e7eb')
    add_cells(ax,log[m],'RdBu_r',norm)

    if m in (6,7):
        add_cells(ax,np.where(ev[m]&(imp[m]<-10),1,np.nan),face='none',edge='#181818',width=.57,zorder=5)
    shown=int((ev[m]&ok).sum())
    ax.set_title(f'{name}  |  {shown}/{ev[m].sum()} GPP cells have background',loc='left',fontsize=11)
    low_east=ev[m]&(pre[m]<0)&(lon>=95)
    flip=(selected_r[m]>1)&(selected[m]<1)
    counts.append(dict(month=m+1,supported=shown,raw_gt1=int((ev[m]&(selected_r[m]>1)).sum()),
        effective_gt1=int((ev[m]&(selected[m]>1)).sum()),red_to_blue=int((ev[m]&flip).sum()),
        east_low_red_to_blue=int((low_east&flip).sum()),
        east_low_existing_worse_red_to_blue=int((low_east&(imp[m]<-10)&flip).sum())))
fig.suptitle('Monthly effective allocation background',y=.967,fontsize=18,fontweight='bold')
fig.text(.5,.916,'2001–2018  ·  sim1 climatological monthly PAR  ·  Five bins from 60 to <160 W m⁻²',ha='center',fontsize=11)
cb=fig.colorbar(ns['ScalarMappable'](norm=norm,cmap='RdBu_r'),cax=fig.add_axes([.18,.085,.31,.023]),
                orientation='horizontal',extend='both')
cb.set_label(r'$\log_{10}(R_{\mathrm{eff}})$',fontsize=10)
fig.legend(handles=[ns['Patch'](facecolor='#e5e7eb',edgecolor='none',label='GPP cell without selected background'),
                    ns['Patch'](facecolor='none',edgecolor='#181818',label='3-gai2 GPP absolute error increased by >10')],
           loc='lower left',bbox_to_anchor=(.53,.052),frameon=False,fontsize=9)
fig.savefig(OUT/'新方法-6至11月背景场值.png',dpi=300,facecolor='white')
plt.close(fig)
(OUT/'图件统计.json').write_text(json.dumps(counts,indent=2),encoding='utf8')
from PIL import Image
for file in ['新方法-背景场合并图.png','FPAR相对偏差-6至11月.png','新方法-6至11月背景场值.png']:
    with Image.open(OUT/file) as im:
        print(file,im.size)
        im.verify()
print(json.dumps(counts))
