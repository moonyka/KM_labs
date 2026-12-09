import argparse
from pathlib import Path
import numpy as np
from types import SimpleNamespace
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator

parser=argparse.ArgumentParser()
parser.add_argument("results",type=Path)
parser.add_argument("graphs",type=Path)
args=parser.parse_args()
args.graphs.mkdir(exist_ok=True,parents=True)
def read(p):
    return np.atleast_1d(np.genfromtxt(p,delimiter=",",names=True))
def columns(a):
    return SimpleNamespace(**{k:a[k] for k in a.dtype.names})
hist_arr=read(args.results/"iterations.csv")
hist=columns(hist_arr)
table=columns(read(args.results/"fit.csv"))
hist_res=read(args.results/"residuals_by_iteration.csv")
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":11,"axes.grid":True,
                     "grid.alpha":.25,"axes.spines.top":False,"axes.spines.right":False})
x0=table.tai_offset_s.min()
hours=(table.tai_offset_s-x0)/3600
before=-table.initial_residual_hz
after=-table.residual_hz
def save(fig,name):
    fig.savefig(args.graphs/name,dpi=180,bbox_inches="tight",facecolor="white")
    plt.close(fig)

# Сравнение невязок на одной шкале; точки, а не линии через перерывы наблюдений.
fig,axs=plt.subplots(2,1,figsize=(11,7),sharex=True)
lim=1.05*max(abs(before).max(),abs(after).max())
for ax,y,title,color in zip(axs,[before,after],["До уточнения","После уточнения"],["#B44C52","#215E99"]):
    ax.scatter(hours,y,s=2.5,color=color,alpha=.72,linewidths=0)
    ax.axhline(0,color="black",lw=.65)
    ax.set_ylim(-lim,lim)
    ax.set_ylabel("C − O, Гц")
    ax.set_title(f"{title}: RMS = {np.sqrt(np.mean(y*y)):.4f} Гц",loc="left")
axs[-1].set_xlabel("Время от первого наблюдения, ч")
fig.suptitle("Невязки двустороннего доплера до и после МНК",fontweight="bold")
fig.tight_layout()
save(fig,"01_residuals_before_after.png")

fig,ax=plt.subplots(figsize=(8.5,4.7))
ax.plot(hist.iteration,hist.rms_hz,marker="o",color="#215E99",lw=1.8)
ax.xaxis.set_major_locator(MaxNLocator(integer=True))
ax.set_xlabel("Итерация Гаусса–Ньютона (0 — начальная орбита)")
ax.set_ylabel("RMS, Гц")
ax.set_title("Изменение RMS невязок")
ax.annotate(f"{hist.rms_hz[0]:.4f}",(hist.iteration[0],hist.rms_hz[0]),xytext=(9,9),textcoords="offset points")
ax.annotate(f"{hist.rms_hz[-1]:.4f}",(hist.iteration[-1],hist.rms_hz[-1]),xytext=(-5,9),ha="right",textcoords="offset points")
fig.tight_layout()
save(fig,"02_rms_by_iteration.png")

fig,axs=plt.subplots(2,2,figsize=(11,7),sharex=True)
for i,axis in enumerate("xyz"):
    color=["#215E99","#C07831","#318B69"][i]
    for ax,key,unit in [(axs[0,0],f"d{axis}_m","м"),(axs[0,1],f"total_d{axis}_m","м"),
                        (axs[1,0],f"dv{axis}_m_s","м/с"),(axs[1,1],f"total_dv{axis}_m_s","м/с")]:
        ax.plot(hist.iteration,hist_arr[key],marker="o",ms=4,label=axis.upper(),color=color)
        ax.set_ylabel(unit)
        ax.xaxis.set_major_locator(MaxNLocator(integer=True))
for ax,t in zip(axs.flat,["Поправки положения на итерации","Накопленные поправки положения",
                         "Поправки скорости на итерации","Накопленные поправки скорости"]):
    ax.set_title(t,fontsize=11)
    ax.legend(loc="best",ncol=3,fontsize=9)
for ax in axs[-1]: ax.set_xlabel("Итерация")
fig.suptitle("Уточнение шести компонент начального состояния",fontweight="bold")
fig.tight_layout()
save(fig,"03_state_corrections.png")

iterations=hist.iteration.astype(int).tolist()
fig,axs=plt.subplots((len(iterations)+1)//2,2,figsize=(12,3.0*((len(iterations)+1)//2)),sharex=True,squeeze=False)
for ax,i in zip(axs.flat,iterations):
    rows=columns(hist_res[hist_res["iteration"]==i])
    y=-rows.residual_hz
    ax.scatter((rows.tai_offset_s-x0)/3600,y,s=2,color="#215E99",alpha=.65,linewidths=0)
    ax.axhline(0,color="#333333",lw=.65)
    ax.set_ylabel("C − O, Гц")
    ax.set_title(f"Итерация {i} · RMS {np.sqrt(np.mean(y*y)):.4f} Гц",loc="left")
    ax.set_xlabel("Время от первого наблюдения, ч")
for ax in list(axs.flat)[len(iterations):]: ax.set_visible(False)
fig.suptitle("Невязки на каждой итерации",fontweight="bold")
fig.tight_layout()
save(fig,"04_residuals_each_iteration.png")

fig,ax=plt.subplots(figsize=(8.7,4.8))
lo=min(before.min(),after.min());hi=max(before.max(),after.max())
bins=np.linspace(lo,hi,85)
ax.hist(before,bins=bins,alpha=.45,label="До уточнения",color="#B44C52",density=True)
ax.hist(after,bins=bins,alpha=.55,label="После уточнения",color="#215E99",density=True)
ax.set_xlabel("C − O, Гц");ax.set_ylabel("Плотность распределения")
ax.set_title("Распределение невязок");ax.legend()
fig.tight_layout();save(fig,"05_residual_distribution.png")
