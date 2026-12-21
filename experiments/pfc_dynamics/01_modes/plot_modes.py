from pathlib import Path
import json

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm

here = Path(__file__).resolve().parent
fits = json.loads((here / "fits.json").read_text())
plt.rcParams.update({"font.family": "Hiragino Sans GB", "axes.unicode_minus": False,
                     "text.color": "#233748", "axes.spines.top": False, "axes.spines.right": False})
fig, rows = plt.subplots(2, 3, figsize=(12, 7.4), layout="constrained")
for d, (matrix, spec, gain) in zip((10, 20), rows):
    group = [r for r in fits if r["d"] == d]
    first = group[0]
    a = np.array(first["A"])
    img = matrix.imshow(a, cmap="RdBu_r", norm=TwoSlopeNorm(0, -0.3, 1))
    matrix.set(title=f"{d} 维 A  ·  {first['session']} 第一折", xlabel="当前主成分", ylabel="下一步主成分")
    ticks = np.r_[1, np.arange(5,d+1,5)]
    matrix.set_xticks(ticks-1, ticks)
    matrix.set_yticks(ticks-1, ticks)
    fig.colorbar(img, ax=matrix, shrink=.7, ticks=[-.3,0,.5,1])
    spec.add_patch(plt.Circle((0,0),1,fill=False,ls="--",color="#91a1ac"))
    for r in group[::5]:
        x,y = np.array(r["eigenvalues"]).T
        spec.scatter(x,y, s=14, color="#49708d", alpha=.23)
    spec.scatter(*np.array(first["eigenvalues"]).T,s=35,facecolors="none",edgecolors="#ae542e", label=first["session"])
    spec.set(xlim=(-1.08,1.08),ylim=(-1.08,1.08),aspect="equal",xlabel="实部",ylabel="虚部",title="25 场第一折叠加  ·  虚线为单位圆")
    spec.legend(frameon=False,loc="upper left")
    for k, color, label in [("gain","#b3653e","最优方向"), ("task_gain","#267b71","八位置差异")]:
        values = np.array([[1,*r[k]] for r in group]).reshape(25,5,11).mean(1)
        t = np.arange(11)*50
        gain.fill_between(t,*np.percentile(values,[25,75],axis=0),color=color,alpha=.15)
        gain.plot(t,values.mean(0),color=color,label=label,marker=".",lw=2)
    gain.axhline(1,color="#91a1ac",ls="--")
    gain.set(xlabel="递推时长 (ms)",ylabel="长度比",ylim=(0,1.35),title="模型增益  ·  均值与场间四分位区间")
    gain.legend(frameon=False)
    gain.set_box_aspect(.95)
fig.savefig(here/"modes.png",dpi=170)
