"""Static figure panels and 24 measured transitions for PowerPoint."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
import numpy as np
from PIL import Image

HERE = Path(__file__).resolve().parent
fits = np.load(HERE/"maps.npz")
rows = json.loads((HERE/"memory.json").read_text())
scores = json.loads((HERE/"scores.json").read_text())
blue, green, rust = "#476d90", "#268177", "#bc693f"
colors = [blue, green, rust]
fonts = {f.name for f in font_manager.fontManager.ttflist}
font = next((f for f in ["Hiragino Sans GB","Noto Sans CJK SC","Microsoft YaHei"] if f in fonts), "sans-serif")
plt.rcParams.update({"font.family":font, "axes.spines.top":False,"axes.spines.right":False,
                     "axes.unicode_minus":False,"text.color":"#24394e","axes.titlepad":10})


def spectrum(ax, eig, radius=1, hop=False):
    ax.axhline(0,color="#d6dfe6",lw=.8)
    ax.axvline(0,color="#d6dfe6",lw=.8)
    if radius:
        ax.add_patch(plt.Circle((0,0),radius,fill=False,color="#90a4b6",ls="--"))
    if hop:
        ax.axvline(1,color=rust,lw=.9)
    ax.scatter(eig.real,eig.imag,s=28,color=blue,alpha=.75,edgecolors="white",lw=.4)
    ax.set(xlim=(-1.12,2.6 if hop else 1.12),ylim=(-1.12,1.12),aspect="equal",xlabel="实部",ylabel="虚部")


def time_plots():
    t = fits["times"]
    curves = fits["curves"]
    eig = np.linalg.eigvals(fits["A"][0])
    fig, grid = plt.subplots(2,3,figsize=(12,7),layout="constrained")
    for ax, i in zip(grid[0],[0,3,18]):
        spectrum(ax,eig[i])
        ax.set_title(f"210921  第一折   ·   {t[i]} → {t[i]+50} ms")
    for ax, col, title in zip(grid[1],[0,2,3],["单步谱半径","连续相乘  ·  最优增益","连续相乘  ·  八位置差异增益"]):
        for j,label in enumerate(["固定","两段","逐帧"]):
            ax.plot(t if not col else t+50,curves[:,j,:,col].mean(0),color=colors[j],label=label)
        ax.set(title=title,xlabel="输入窗起点 (ms)" if not col else "到达窗起点 (ms)")
        ax.legend(frameon=False)
    fig.savefig(HERE/"time.png",dpi=155)
    plt.close(fig)
    fig, (ax,bx) = plt.subplots(1,2,figsize=(10,4),dpi=110)
    fig.subplots_adjust(left=.08,right=.97,bottom=.17,top=.84,wspace=.32)
    frames = []
    for i in range(len(t)):
        ax.clear()
        bx.clear()
        spectrum(ax,eig[i])
        ax.set_title(f"210921  ·  {t[i]} → {t[i]+50} ms")
        bx.plot(t,curves[0,2,:,0],color=blue,label="谱半径")
        bx.plot(t,curves[0,2,:,1],color=rust,label="最大奇异值")
        bx.axhline(1,color="#a1acb7",ls="--")
        bx.axvline(t[i],color=green)
        bx.scatter([t[i]]*2,curves[0,2,i,:2],color=[blue,rust])
        bx.legend(frameon=False,loc="lower right")
        bx.set(title="20 维   ·   单步转移",xlabel="输入窗起点 (ms)",ylim=(0,1.6))
        fig.canvas.draw()
        frames.append(Image.fromarray(np.asarray(fig.canvas.buffer_rgba())).convert("RGB"))
    frames[0].save(HERE/"spectra.gif",save_all=True,append_images=frames[1:],duration=[400]*23+[1200],loop=0)
    plt.close(fig)


def memory_plots():
    fig, grid = plt.subplots(2,3,figsize=(13,7),layout="constrained")
    for col,g in enumerate([0,.4,.8]):
        group = [r for r in rows if r["family"]=="independent" and r["g"]==g]
        example = next(r for r in group if r["p"]==8)
        x,y = np.array(example["spectrum"]).T
        spectrum(grid[0,col],x+1j*y,example["edge"],True)
        grid[0,col].set_title(f"8 幅  ·  g = {g}  ·  首个网络")
        ax = grid[1,col]
        loads = [1,4,8,12,16]
        for j,key in enumerate(["outside","k","reliable"]):
            def value(r):
                return r["recall"][1]["reliable"] if j==2 else r[key]
            series = [np.mean([value(r) for r in group if r["p"]==p]) for p in loads]
            ax.plot(loads,series,["o-","s--","^-"][j],color=colors[j],
                    label=["背景界外","实部 > 1","可靠找回"][j])
        ax.set(xticks=loads,xlabel="写入数",ylabel="平均个数",ylim=(-.5,17))
        ax.legend(frameon=False)
    fig.savefig(HERE/"memory.png",dpi=155)
    plt.close(fig)
    fig, axes = plt.subplots(1,3,figsize=(13,4),layout="constrained")
    for j,g in enumerate([0,.4,.8]):
        group = [r for r in rows if r["family"]=="independent" and r["g"]==g and r["p"]==8]
        axes[0].plot([12.5,25,37.5],np.mean([[v["recall"] for v in r["recall"]] for r in group],0),
                     "o-",label=f"g = {g}",color=colors[j])
        axes[1].plot(np.arange(1,25)*.25,np.mean([r["fit"]["vary"]["curve"] for r in group],0)[:,3],
                     color=colors[j],label=f"g = {g}")
    axes[0].set(title="8 幅独立图案",xlabel="初始翻转比例 (%)",ylabel="恢复成功率",ylim=(0,1.05))
    axes[1].set(title="20 维逐帧模型",xlabel="模拟时间 (τ)",ylabel="八图案差异增益")
    for ax in axes[:2]:
        ax.legend(frameon=False)
    keys = ["diag","low","noise","synthetic","full"]
    vals = [np.mean([s[key] for s in scores]) for key in keys]
    axes[2].barh(range(5),vals,color=[blue,green,rust,rust,blue])
    axes[2].set(yticks=range(5),yticklabels=["D","D + L","D + gX","D + L + gX","完整 A"],
                title="前额叶  ·  一步误差",xlabel="归一化均方误差",xlim=(0,.85))
    for i,v in enumerate(vals):
        axes[2].text(v+.01,i,f"{v:.3f}",va="center")
    fig.savefig(HERE/"controls.png",dpi=155)


def speed_plot():
    fig, axes = plt.subplots(1,3,figsize=(12,3.9),layout="constrained")
    for j, key in enumerate(["weak","strong"]):
        rates, times = [], []
        for g in [0,.4,.8]:
            records = [r[key][1] for r in rows if r["family"]=="moderate" and r["g"]==g]
            successes = sum(r["fast"] + r["slow"] for r in records)
            rates.append(successes/160)
            times.append(sum(r["time_sum"] for r in records)/successes if successes else np.nan)
        for ax, vals in zip(axes, [rates,times]):
            ax.bar(np.arange(3) + (j-.5)*.34, vals, width=.34, color=[blue,rust][j],
                   label=["弱  1.35","强  1.65"][j])
            ax.set(xticks=range(3),xticklabels=["0","0.4","0.8"],xlabel="随机背景 g")
    axes[0].set_title("正交图案  ·  恢复成功率")
    axes[0].legend(frameon=False,loc="upper right")
    axes[0].set_ylim(0,1.42)
    axes[1].set_title("成功试次平均恢复时间 (τ)")
    axes[1].text(1.84,.1,"无成功",ha="center",fontsize=9)
    for j, family in enumerate(["orthogonal","independent"]):
        vals = [np.mean([r["fit"]["vary"]["overlap"] for r in rows if r["p"]==8
                         and r["g"]==g and r["family"]==family]) for g in [0,.4,.8]]
        axes[2].plot([0,.4,.8],vals,"o-",color=colors[j],label=["正交","独立"][j])
    axes[2].axhline(.25,ls="--",color="#90a4b6",label="随机子空间期望")
    axes[2].set(title="等权写入  ·  短期与长期子空间重叠",xlabel="随机背景 g",ylim=(0,1.04))
    axes[2].legend(frameon=False,loc="center")
    fig.savefig(HERE/"speed.png",dpi=155)


if __name__ == "__main__":
    time_plots()
    memory_plots()
    speed_plot()
