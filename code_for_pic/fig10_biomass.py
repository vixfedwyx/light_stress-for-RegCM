from pathlib import Path
import importlib.util
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
import numpy as np
import pandas as pd

OUT = Path(__file__).resolve().parent
DIRECT = OUT.parent
BASE = DIRECT.parent
PROGRAM = BASE.parent
EXISTING = DIRECT/"五变量改进热力图"
sys.path.insert(0,str(EXISTING))
import 绘图 as shared
from 绘制Sim2PAR与Sim2气温 import sim2_par
from 绘制PAR与气温 import monthly_air_temperature
from 绘制Sim2土壤湿度与温度 import soil_series

DATES = shared.KEYS
MONTHS = shared.MONTHS
LABELS = ["May","Jun","Jul","Aug","Sep"]
LIMIT = 45
SPECS = [
    ("Sim2PAR与海拔","sim2_par","elevation",10,250,30,500,"Sim2 PAR (W m⁻²)","Elevation (m)"),
    ("Sim2土壤湿度与土壤温度","soil_water","soil_temperature_c",.05,2,.1,4,
     "Sim2 soil moisture, 0–10 cm (m³ m⁻³)","Sim2 soil temperature, 0–10 cm (°C)"),
    ("Sim2近地表气温与海拔","temperature_c","elevation",2,250,4,500,
     "Sim2 near-surface air temperature, 2 m (°C)","Elevation (m)")
]

def load(name,path):
    spec=importlib.util.spec_from_file_location(name,path)
    module=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module

def samples():
    source=pd.read_csv(BASE/"GPP-GAMM/配对输入.csv",usecols=DATES+["iy","jx","lat","lon","area"])
    points=source[["cell","iy","jx","lat","lon"]].drop_duplicates().sort_values("cell")
    assert points.cell.is_unique
    area=source[["cell","area"]].drop_duplicates()
    data=shared.agb_rows(points).merge(area,on="cell",validate="many_to_one")
    data=data.loc[np.isfinite(data[["ref","sim1","sim2","area"]]).all(axis=1)&data.area.gt(0)].copy()
    points=points[points.cell.isin(data.cell)].copy()
    y,x=points[["iy","jx"]].to_numpy().T
    with np.load(PROGRAM/"海拔/sp1/preprocessed/elevation_profile_inputs_simgrid_v3_monthly.npz") as cache:
        assert cache["shp_mask"][y,x].all() and cache["pft12_mask"][y,x].all()
        points["elevation"]=cache["elev_resampled"][y,x]
    data=data.merge(points[["cell","elevation"]],on="cell",validate="many_to_one")
    for e in [sim2_par(),soil_series(points),monthly_air_temperature(points)]:
        data=data.merge(e,on=DATES,how="left",validate="one_to_one")
    assert np.isfinite(data[["sim2_par","soil_water","soil_temperature_c","temperature_c","elevation"]]).all().all()
    data["ss1"]=data.area*(data.sim1-data.ref)**2
    data["ss2"]=data.area*(data.sim2-data.ref)**2
    return data

def change(first,second):
    return 100*(1-np.sqrt(second/np.where(first>0,first,np.nan)))

def regional(d):
    yearly=d.groupby(["year","month"],as_index=False)[["ss1","ss2"]].sum()
    yearly["D"]=change(yearly.ss1,yearly.ss2)
    rng=np.random.default_rng(42)
    rows=[]
    for m,g in yearly.groupby("month"):
        values=g[["ss1","ss2"]].to_numpy()
        ids=rng.integers(len(g),size=(3000,len(g)))
        reps=values[ids].sum(1)
        lo,hi=np.nanquantile(change(reps[:,0],reps[:,1]),[.025,.975])
        gain=change(*values.sum(0))
        rows.append((m,gain,lo,hi))
    return pd.DataFrame(rows,columns=["month","mean_D","low","high"]),yearly

def bins(d,x,y,dx,dy):
    lows={f"{v}_low":np.round(np.floor(np.round(d[v]/step,10))*step,3) for v,step in [(x,dx),(y,dy)]}
    table=d.assign(**lows).groupby(["month",*lows],as_index=False).agg(
        n=("cell","size"),cells=("cell","nunique"),years=("year","nunique"),
        area=("area","sum"),ss1=("ss1","sum"),ss2=("ss2","sum"))
    table["rmse1"]=np.sqrt(table.ss1/table.area)
    table["rmse2"]=np.sqrt(table.ss2/table.area)
    table["gain_pct"]=change(table.ss1,table.ss2)
    table[f"{x}_high"]=(table[f"{x}_low"]+dx).round(3)
    table[f"{y}_high"]=(table[f"{y}_low"]+dy).round(3)
    table["shown"]=table.cells.ge(10)&table.years.ge(5)&np.isfinite(table.gain_pct)
    return table

def yearly_bars(fig, slot, yearly, tick_add=0):
    table=yearly.pivot(index="year",columns="month",values="D").sort_index()[MONTHS]
    panel=fig.add_subfigure(slot)
    panel.suptitle("(b)",x=.014,ha="left",fontsize=19,fontweight="bold")
    panel.supxlabel("AGB relative RMSE reduction (%)",fontsize=14)
    axes=panel.subplots(1,5,sharex=True,sharey=True,gridspec_kw={"wspace":.06})
    years=table.index.to_numpy()
    ymin,ymax=years[0]-.6,years[-1]+.6
    lo=min(-2,2*np.floor(np.nanmin(table.to_numpy())/2))
    hi=max(10,5*np.ceil(np.nanmax(table.to_numpy())/5))
    for i,(ax,m,label) in enumerate(zip(axes,MONTHS,LABELS)):
        vals=table[m].to_numpy()
        ax.barh(years,vals,height=.64,color=np.where(vals>=0,"#b74234","#2c648e"),zorder=3)
        ax.axvline(0,color="#46515b",linewidth=.85,zorder=4)
        ax.set_axisbelow(True)
        ax.grid(axis="y",color="#e6eaed",linewidth=.7)
        ax.set(ylim=(ymin,ymax),xlim=(lo,hi),yticks=years[::4],xticks=[0,hi/2,hi])
        ax.tick_params(axis="y",labelsize=13+tick_add,labelleft=i==0,length=0)
        ax.tick_params(axis="x",labelsize=11+tick_add,labelbottom=i==2,bottom=i==2,length=3)
        ax.set_title(label,fontsize=13,fontweight="bold",pad=5)
        ax.spines[:].set_visible(False)
    axes[0].set_ylabel("Year",fontsize=14)

def plot(template,summary,yearly,table,spec,yearly_bar_matrix=False, large_ticks=False):
    title,x,y,dx,dy,xt,yt,xlabel,ylabel=spec
    extra=3 if large_ticks else 0
    if large_ticks and x=="soil_water":
        xlabel,ylabel="SM (0–10 cm)","ST (0–10 cm)"
    f=plt.figure(figsize=(17,10),layout="constrained")
    layout=f.add_gridspec(2,2,width_ratios=(1,1.58))
    template.UNIT="AGB relative RMSE reduction (%)"
    template.left_panels(f,layout,summary,yearly)
    for ax,label in zip(f.axes[:2],["(a)","(b)"]):
        ax.set_title("")
        ax.set_title(label,loc="left",fontsize=19,fontweight="bold",pad=7)
        ax.tick_params(labelsize=14+extra)
        ax.yaxis.label.set_size(14)
    if yearly_bar_matrix:
        for ax in list(f.axes[1:]):
            ax.remove()
        yearly_bars(f,layout[1,0],yearly,extra)
    else:
        left_bar=f.axes[2]
        left_bar.tick_params(labelsize=13+extra)
        left_bar.yaxis.label.set_size(14)
    right=f.add_subfigure(layout[:,1])
    right.suptitle("(c)",x=.022,ha="left",fontsize=19,fontweight="bold")
    axes=right.subplots(3,2)
    s=table[table.shown]
    assert set(s.month)==set(MONTHS),s.groupby("month").size()
    xl,yl=f"{x}_low",f"{y}_low"
    cmap=matplotlib.colormaps["RdBu_r"].with_extremes(bad="#e8ebef")
    norm=Normalize(-LIMIT,LIMIT)
    for ax,m,label in zip(axes.flat,MONTHS,LABELS):
        sub=s[s.month.eq(m)]
        xx,yy=[np.round(np.arange(sub[col].min(),sub[col].max()+1.5*step,step),3)
               for col,step in [(xl,dx),(yl,dy)]]
        a=sub.pivot(index=yl,columns=xl,values="gain_pct").reindex(index=yy[:-1],columns=xx[:-1])
        mesh=ax.pcolormesh(xx,yy,a.to_numpy(),cmap=cmap,norm=norm,edgecolors="white",linewidth=.5)
        ax.set_title(label,loc="left",fontsize=15,fontweight="bold",pad=5)
        if x == "soil_water":

            ax.xaxis.set_ticks(xx)
            ax.yaxis.set_ticks(yy)
            ax.tick_params(axis="x", labelrotation=45)
        else:
            for axis,edges in [(ax.xaxis,xx),(ax.yaxis,yy)]:
                count=4 if large_ticks and axis is ax.xaxis else 5
                indices=np.unique(np.rint(np.linspace(0,len(edges)-1,min(count,len(edges)))).astype(int))
                axis.set_ticks(edges[indices])
        if dx<1:
            ax.xaxis.set_major_formatter(matplotlib.ticker.FormatStrFormatter("%.2f"))
        ax.set_xlim(xx[0],xx[-1])
        ax.set_ylim(yy[0],yy[-1])
        ax.tick_params(labelsize=12+extra)
    axes.flat[-1].set_axis_off()
    right.supxlabel(xlabel,fontsize=15)
    right.supylabel(ylabel,fontsize=15)
    ext={(False,False):"neither",(True,False):"min",(False,True):"max",(True,True):"both"}[
        s.gain_pct.lt(-LIMIT).any(),s.gain_pct.gt(LIMIT).any()]
    bar=right.colorbar(mesh,ax=list(axes.flat[:5]),label=template.UNIT,shrink=.88,extend=ext)
    bar.ax.tick_params(labelsize=13+extra)
    bar.ax.yaxis.label.set_size(14)
    stem=f"AGB逐年月RMSE相对降幅-{title}-直接分箱-5至9月"
    direct.OUT=OUT
    suffix="-版式修订-b发散条形矩阵" if yearly_bar_matrix else "-版式修订"
    direct.save(f,stem+suffix+("-大刻度" if large_ticks else ""))
    if not yearly_bar_matrix:
        table.to_csv(OUT/(stem+"-分箱统计.csv"),index=False,encoding="utf-8-sig")
    print(title,s.groupby("month").size().to_dict(),s.gain_pct.agg(["min","max"]).round(2).to_dict(),flush=True)

if __name__=="__main__":
    direct=load("direct",DIRECT/"计算与绘图.py")
    template=load("template",BASE/"GPP-GAMM/直接分箱5至9月.py")
    d=samples()
    print("Samples",len(d),d.cell.nunique(),flush=True)
    summary,yearly=regional(d)
    summary.to_csv(OUT/"AGB逐月RMSE相对降幅.csv",index=False,encoding="utf-8-sig")
    yearly.to_csv(OUT/"AGB逐年逐月RMSE相对降幅.csv",index=False,encoding="utf-8-sig")
    for spec in SPECS:
        plot(template,summary,yearly,bins(d,*spec[1:5]),spec)
