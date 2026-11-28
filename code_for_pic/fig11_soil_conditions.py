from pathlib import Path

from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import numpy as np
import pandas as pd

import 绘图 as existing
from 绘制Sim2土壤湿度与温度 import STEM, error_components

OUT = Path(__file__).resolve().parent
VARIABLES = ["GPP","LAI","AGB","RECO"]
STEM_OUT = STEM.replace("五变量","四变量")+"-暖干与冷湿误差分解"

def panel(ax,stats,title,xlim,xticks):
    y=np.arange(len(stats))[::-1]
    colors=["#be784d","#42677e"]
    pos=np.zeros(len(y))
    neg=np.zeros(len(y))
    for name,color in zip(["bias_squared_change","variance_change"],colors):
        v=stats[name].to_numpy()
        ax.barh(y,v,height=.54,left=np.where(v>=0,pos,neg),color=color,zorder=3)
        pos+=np.maximum(v,0)
        neg+=np.minimum(v,0)
    ax.scatter(stats.mse_change,y,color="#20292d",s=26,zorder=4)
    ax.axvline(0,color="#7a8289",lw=.8)
    ax.set(title="",xlabel="Change relative to Sim1 MSE (%)",
           xlim=xlim,ylim=(-.55,3.55),xticks=xticks)
    ax.set_title(title.replace(" · ", "\n"), loc="left", fontsize=12, fontweight="bold")
    ax.set_yticks(y,stats.variable,fontsize=13)
    ax.xaxis.label.set_size(13)
    ax.tick_params(axis="x",labelsize=14)
    ax.tick_params(axis="y",length=0)
    ax.set_axisbelow(True)
    ax.grid(axis="x",color="#e4e8eb",linewidth=.65)
    ax.spines[["top","right","left"]].set_visible(False)
    ax.spines["bottom"].set_color("#92999d")

def render(bins,data,stats):
    colors=["#be784d","#42677e"]
    handles=[Patch(color=colors[0],label="Squared bias"),Patch(color=colors[1],label="Error variance"),
             Line2D([0],[0],marker="o",color="#20292d",linestyle="None",label="Total MSE change")]
    panels=[
      lambda ax:panel(ax,stats[stats.group.eq("Warm–dry")],
                      "(e) Warm–dry · 4–8 °C, 0.15–0.25 m³ m⁻³",(-46,6),[-40,-30,-20,-10,0]),
      lambda ax:panel(ax,stats[stats.group.eq("Cool–wet")],
                      "(f) Cool–wet · 0–4 °C, 0.30–0.50 m³ m⁻³",(-12,74),[0,20,40,60]),
    ]
    existing.plot(bins,data,axis="soil_temperature",width=2,tick=4,limit=45,stem=STEM_OUT+"-版式修订",
                  show_notes=False,tick_fs=17,colorbar_fs=18,xaxis="soil_water",xwidth=.05,xtick=.1,
                  xlabel="SM (0–10 cm)",ylabel="ST (0–10 cm)",
                  panel_names=VARIABLES,detail_panels=panels,detail_legend=handles)

def main():
    bins=pd.read_csv(OUT/(STEM+"-分箱统计.csv"))
    env=pd.read_csv(OUT/(STEM+"-配对环境数据.csv")).drop(columns="area")
    data=existing.common_samples().merge(env,on=existing.KEYS,validate="one_to_one")
    assert len(data)==len(env)==13568
    data["soil_water_low"]=np.round(np.floor(np.round(data.soil_water/.05,10))*.05,3)
    data["soil_temperature_low"]=np.floor(data.soil_temperature_c/2)*2
    stats=error_components(data,bins,VARIABLES)
    stats.to_csv(OUT/(STEM_OUT+"-统计.csv"),index=False,encoding="utf-8-sig")
    render(bins,data,stats)
    print(stats[["group","variable","bias_squared_change","variance_change","mse_change"]].round(2).to_string(index=False))

if __name__=="__main__":
    main()
