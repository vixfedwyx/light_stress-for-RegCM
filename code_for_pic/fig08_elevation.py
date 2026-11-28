from pathlib import Path
import importlib.util,sys,json
import numpy as np
import pandas as pd
import xarray as xr
from netCDF4 import Dataset
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from PIL import Image
sys.stdout.reconfigure(encoding='utf-8')
ROOT=Path('G:/WEN4/program/海拔/sp1')
def load(n,p):
 s=importlib.util.spec_from_file_location(n,p);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
b=load('b',ROOT/'绘制海拔RMSE_500m_LUEBIAS-4.py')
h,region,fields,gcommon=b.load_monthly_fields()
src=Path('G:/WEN4/program/海拔对比.py').read_text(encoding='utf-8-sig')
src=src.replace("ax_3d.plot_wireframe(x_s, y_s, z_wire, rstride=1, cstride=1, color='k', linewidth=0.35)","pass")
src=src.replace("f'{p:.1f}%', va='center', ha='left', fontsize=14)","f'{p:.1f}%', va='center', ha='left', fontsize=20)")
src=src.replace('ax_3d_arl.set_xlim(3.25, 5.0)','ax_3d_arl.set_xlim(3.0, 5.15)').replace('ticks_km = np.arange(3.25, 5.0001, 0.25)','ticks_km = np.array([3,4,5])').replace('[f"{t:.2f}" for t in ticks_km]','[str(t) for t in ticks_km]')
e=type(sys)('plotframework');e.__file__='G:/WEN4/program/海拔对比.py';exec(compile(src,e.__file__,'exec'),e.__dict__)
with xr.open_dataset(b.GPP_CACHE,engine='scipy') as d:lat=d.lat.values;lon=d.lon.values
helper=b.load_module('helper',b.CALC_SCRIPT)
par=[];arl=[]
for month in [5,6,7,8,9]:
 pp=[];aa=[]
 for year in range(2001,2019):
  p=helper.SOURCE/f'test_00.clm.regcm.h0.{year}{month+1:02d}_2d.nc'
  with Dataset(p) as d:
   pp.append(helper.field(d['FSDSVD'],0)+helper.field(d['FSDSVI'],0))
   aa.append(helper.field(d['F1_LIGHT_STRESS'],0))
 par.append(np.mean(pp,axis=0));arl.append(np.mean(aa,axis=0))
par=np.array(par);arl=np.array(arl)
edges=np.arange(np.floor(h[region].min()/100)*100,np.ceil(h[region].max()/100)*100+200,200)
profiles={};rows=[];payload={'elevation':h,'region_mask':region,'lat':lat,'lon':lon,'Sim2_PAR':par,'Sim2_ARL':arl}
for name,(o,a,c,units) in fields.items():
 v=np.isfinite(o)&np.isfinite(a)&np.isfinite(c)&region[None]
 if name=='GPP':v &=gcommon
 keep=np.zeros(v.shape,bool)
 for low,high in zip(b.EDGES[:-1],b.EDGES[1:]):
  vv=v&(h[None]>=low)&(h[None]<high)
  ii=np.where(vv);x,y,z=o[vv],a[vv],c[vv]
  kk=np.ones(len(x),bool)
  for q in [x,y,z]:
   if len(q):
    ql,qh=np.percentile(q,[5,95]);kk &=(q>=ql)&(q<=qh)
  keep[tuple(q[kk] for q in ii)]=True
  if kk.any():
   r1=np.sqrt(np.mean((y[kk]-x[kk])**2));r2=np.sqrt(np.mean((z[kk]-x[kk])**2))
   rows.append(dict(variable=name,low=low,high=high,n=int(kk.sum()),mean_elevation=float(h[np.any(vv,axis=0)].mean()),rmse1=r1,rmse2=r2,reduction=100*(r1-r2)/r1))
 p={k:[] for k in ['elev_centers','count','obs_mean','obs_std','sim1_mean','sim1_std','sim2_mean','sim2_std','p_sim1','p_sim2']}
 for lo,hi in zip(edges[:-1],edges[1:]):
  vv=keep&(h[None]>=lo)&(h[None]<hi)
  p['elev_centers'].append((lo+hi)/2);p['count'].append(int(vv.sum()));p['p_sim1'].append(np.nan);p['p_sim2'].append(np.nan)
  for k,q in [('obs',o),('sim1',a),('sim2',c)]:
   p[k+'_mean'].append(q[vv].mean() if vv.any() else np.nan);p[k+'_std'].append(q[vv].std() if vv.any() else np.nan)
 profiles[name]={k:np.array(x) for k,x in p.items()}
 for k,q in [('reference',o),('sim1',a),('sim2',c),('paired_P5_P95_mask',keep)]:payload[name+'_'+k]=q
out=ROOT/'海拔对比图-框架重绘-Sim2-LUEBIAS4-统一样本.png'
df=pd.DataFrame(rows);df.to_csv(ROOT/'海拔框架重绘-统一样本RMSE.csv',index=False,encoding='utf-8-sig')
np.savez_compressed(ROOT/'海拔框架重绘-全部输入与样本.npz',**payload)
oldsave=plt.savefig
def save(*args,**kwargs):
 fig=plt.gcf()
 for ax,name in zip(fig.axes[:3],fields):
  legend=ax.get_legend()
  if legend:legend.set_bbox_to_anchor((.76,.99))
  for row in df[(df.variable==name)&(df.low>=3000)].itertuples():
   ax.text(.97,row.mean_elevation,f'{row.reduction:+.1f}%',transform=ax.get_yaxis_transform(),ha='right',va='center',fontsize=16,fontweight='bold',color='#257044' if row.reduction>=0 else '#ac3934',bbox=dict(facecolor='white',edgecolor='none',alpha=.85,pad=1.5))
 oldsave(*args,**kwargs)
plt.savefig=save
e.plot_enhanced_profiles(profiles,e.calculate_elevation_point_distribution(h,region,edges),elev_2d=np.where(region,h,np.nan),sim_par_2d=par,mask_2d=region,lat_2d=lat,lon_2d=lon,arl_3d=arl,shp_path=None,output_file=str(out),filter_extremes=True,tick_labelsize=22,legend_fontsize=16,legend_fontsize_g=16,cbar_ticksize=20,cbar_labelsize=20,title_fontsize=18)
Image.MAX_IMAGE_PIXELS=None
with Image.open(out) as im:im.thumbnail((2100,2100));im.save(ROOT/'海拔框架重绘-预览.png')
(ROOT/'海拔框架重绘-数据说明.json').write_text(json.dumps(dict(sim1='G:/WEN4/data/ORIGIN/sp1/clm2d',sim2=str(helper.SOURCE),GPP_reference='G:/WEN4/data/OBS/GPP/GPPY_mean_2001_2018.nc via GPP/LUEBIAS-4/GPP计算缓存.nc',RECO_reference='G:/WEN4/data/OBS/RECO/RECOY_climatology_on_sim1_sp1.nc via original elevation cache',reference_product='Global_Carbon_Cycle_Dataset(2000-2023)',period='2001-2018 May-September monthly climatology',filter='Common finite triplets; bin-specific P5-P95 intersection for reference/Sim1/Sim2 within 500m bands; profiles and RMSE use identical retained samples. Profile means/SD aggregate these samples in 200m bands, including small samples.',lower_panels='Sim2 PAR and F1_LIGHT_STRESS rebuilt from luebias4 monthly files'),ensure_ascii=False,indent=2),encoding='utf-8')
print(out)
