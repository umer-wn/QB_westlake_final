"""Plot local versus cumulative spectra without interpolating eigenvalues."""
from pathlib import Path
import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from PIL import Image
import numpy as np

HERE = Path(__file__).resolve().parent
fonts = {f.name for f in font_manager.fontManager.ttflist}
font = next((f for f in ["Hiragino Sans GB","Noto Sans CJK SC","Microsoft YaHei"] if f in fonts),"sans-serif")
plt.rcParams.update({"font.family":font,"axes.spines.top":False,"axes.spines.right":False,
                     "axes.unicode_minus":False,"text.color":"#24394e","axes.titlepad":10,
                     "axes.edgecolor":"#93a6b0","font.size":10})
colors = ["#336894","#b56638","#20847b","#845993","#9b9049","#647385"]
real = np.load(HERE/"real.npz")
sim = dict(np.load(HERE/"simulation.npz"))
records = json.loads((HERE/"recovery.json").read_text())
models = ["RA","H","RA+H","EI+H","iid","EI"]
labels = ["RA","Hopfield","RA + H","EI + H","高斯","EI"]
steps = np.arange(24)*.25


def indices(model):
    return [r["index"] for r in records if r["model"]==model and "index" in r]


def save(fig,name):
    fig.savefig(HERE/(name+".png"),dpi=155)
    plt.close(fig)


def axes_zero(ax):
    ax.axhline(0,lw=.65,color="#b8c7cd")
    ax.axvline(0,lw=.65,color="#b8c7cd")


def empirical():
    rows = json.loads((HERE/"readout.json").read_text())
    fig,grid = plt.subplots(2,3,figsize=(13,7.5),layout="constrained")
    ax,bx,cx = grid[0]
    axes_zero(ax)
    for i,k in enumerate([0,2,4]):
        eig = real["eig"][::5,k].ravel()
        ax.scatter(eig.real,eig.imag,s=12,color=colors[i],alpha=.5)
        bx.plot(np.arange(1,21),real["s"][:,k].mean(0),".-",color=colors[i],
                label=["A","L","D + L"][i])
    ax.set(title="25 场各取第一折  ·  特征值",xlabel="实部",ylabel="虚部")
    bx.set(title="奇异值谱  ·  125 次拟合均值",xlabel="序号",xticks=[1,2,5,10,15,20])
    bx.legend(frameon=False)
    keys = ["input","output","random","pc","drop_input","full"]
    vals = [np.mean([r[k] for r in rows for k in r if k.startswith("late_"+name)])*100 for name in keys]
    cx.barh(range(6),vals,color=[colors[1],colors[1],"#98a4ad","#98a4ad",colors[2],colors[0]])
    for i,v in enumerate(vals):
        cx.text(v+.4,i,f"{v:.1f}",va="center")
    cx.axvline(12.5,color="#4c5358",ls=":")
    cx.set(yticks=range(6),yticklabels=["L 输入","L 输出","随机二维","前两 PC","去掉输入","完整 20 维"],
           xlim=(0,32),xlabel="八位置准确率 (%)",title="实测晚期  ·  虚线为随机猜测")
    t=real["times"]
    for ax,ek,sk,title in zip(grid[1,:2],["e_t","le"],["s_t","ls"],["逐帧 A","逐帧 L"]):
        for v,c,label in [(abs(real[ek]).max(-1),colors[0],"谱半径"),(real[sk][:,:,0],colors[1],"最大奇异值")]:
            ax.plot(t,v.mean(0),".-",color=c,label=label)
        ax.legend(frameon=False,ncol=2,fontsize=8,loc="lower center")
        ax.set(title=title+"  ·  单步",xlabel="源窗开始 (ms)",ylim=(0,1.18))
        ax.axvspan(1300,1350,color="#d9e6ef",alpha=.7)
    ax = grid[1,2]
    for j,k in enumerate(["in","out"]):
        ax.plot(t+50*j,[np.mean([r[k+str(i)] for r in rows])*100 for i in range(len(t))],
                ".-",color=colors[j],label=["输入窗投影","输出窗投影"][j])
    ax.plot(t+50,[np.mean([r["all"+str(i)] for r in rows])*100 for i in range(len(t))],
            color=colors[2],label="完整输出窗")
    ax.axhline(12.5,ls=":",color="#4c5358")
    ax.set(xlabel="活动窗开始 (ms)",ylabel="八位置准确率 (%)",title="逐帧 L 的二维位置读出")
    ax.legend(frameon=False)
    save(fig,"real")


def profiles():
    fig,grid=plt.subplots(2,3,figsize=(13,7.4),layout="constrained")
    for i,model in enumerate(models):
        idx=indices(model)
        for ax,y in zip(grid.flat,[abs(sim["ae"][idx]).max(-1),sim["ass"][idx,:,0],
                                   sim["gains"][idx,:,3],abs(sim["je"][idx]).max(-1),
                                   sim["js"][idx,:,0],sim["gains"][idx,:,2]]):
            ax.plot(steps+(.25 if ax in grid[:,2] else 0),y.mean(0),color=colors[i],
                    label=labels[i],lw=1.8,ls="--" if i>=4 else "-")
    for ax,title in zip(grid.flat,["拟合 A  ·  谱半径","拟合 A  ·  最大奇异值","连乘 A  ·  八图案差异增益",
                                    "局部雅可比  ·  谱半径","局部雅可比  ·  最大奇异值","连乘 A  ·  最优增益"]):
        ax.set(title=title,xlabel="时间 (τ)")
        ax.axhline(1,color="#9ca9af",ls=":",lw=.8)
    grid[0,2].legend(frameon=False,fontsize=8,ncol=2,loc="center right")
    save(fig,"dynamics")


def antinoise():
    fig,grid=plt.subplots(2,2,figsize=(11,7.1),layout="constrained")
    for i,fam in enumerate(["independent","orthogonal"]):
        for j,g in enumerate([.4,.8]):
            ax=grid[i,j]
            for k,m in enumerate(["H","iid+H","RA+H","EI+H","EIpower+H","powerShuffle+H"]):
                samples=[r for r in records if r["model"]==m and r["family"]==fam and (m=="H" or r["g"]==g)]
                rates=np.mean([[v["recall"] for v in r["recall"]] for r in samples],axis=0)
                ax.plot([12.5,25,37.5],rates,marker="o",color=colors[k],ms=4,ls="--" if k>=4 else "-",
                        label=["Hopfield","高斯 + H","RA + H","EI + H","等能量 EI + H","等能量行内打乱 + H"][k])
            ax.set(ylim=(-.04,1.05),xticks=[12.5,25,37.5],xlabel="线索翻转 (%)",ylabel="恢复率",
                   title=["独立图案","正交图案"][i]+f"  ·  g = {g}")
    grid[0,1].legend(frameon=False,fontsize=9,loc="upper right")
    save(fig,"recovery")


def movie():
    fig,grid=plt.subplots(4,4,figsize=(12,8.1),dpi=110)
    fig.subplots_adjust(left=.09,right=.975,bottom=.075,top=.89,hspace=.39,wspace=.35)
    title=fig.suptitle("",y=.98)
    for ax,name in zip(grid[0],["W  ·  固定特征值","局部雅可比  ·  特征值","20 维 A  ·  特征值","奇异值  ·  降序"]):
        ax.set_title(name)
    artists=[]
    for i,m in enumerate(models[:4]):
        idx=indices(m)[0]
        ax,bx,cx,dx=grid[i]
        ax.set_ylabel(labels[i])
        for pane in (ax,bx,cx):
            axes_zero(pane)
        ax.axvline(1,ls=":",color="#89969d")
        w=sim["we"][idx]
        ax.scatter(w.real,w.imag,s=6,color=colors[i])
        ax.set(xlim=(-.8,2.5),ylim=(-.65,.65))
        for pane,key in [(bx,"je"),(cx,"ae")]:
            pane.set(xlim=(-.08,1.28),ylim=(-.23,.23))
            pane.add_patch(plt.Circle((0,0),1,ls=":",color="#89969d",fill=False))
            dots=pane.scatter([],[],s=10,color=colors[i],alpha=.75)
            artists.append((dots,sim[key][idx],True))
        for key,name,c in [("ws","W","#919a9f"),("js","J",colors[0]),("ass","A",colors[1])]:
            values=sim[key][idx]
            line,=dx.plot([],[],color=c,label=name,lw=1.5)
            if key=="ws":
                line.set_data(np.arange(1,21),values[:20])
            else:
                artists.append((line,values[:,:20],False))
        dx.set(xlim=(1,20),ylim=(0,6.4),xticks=[1,5,10,15,20])
    grid[0,3].legend(fontsize=8,ncol=3,frameon=False,handlelength=1,columnspacing=.7)
    for ax in grid[-1,:3]:
        ax.set_xlabel("实部")
    grid[-1,3].set_xlabel("前 20 个奇异值")
    frames=[]
    for t in range(24):
        title.set_text(f"8 幅独立图案    /    25% 翻转    /    第一个种子      ·      {t*.25:.2f} τ")
        for artist,values,dots in artists:
            v=values[t]
            if dots:
                artist.set_offsets(np.column_stack((v.real,v.imag)))
            else:
                artist.set_data(np.arange(1,21),v)
        fig.canvas.draw()
        frames.append(Image.fromarray(np.asarray(fig.canvas.buffer_rgba())).convert("RGB"))
    frames[0].save(HERE/"spectra.gif",save_all=True,append_images=frames[1:],duration=[400]*23+[1200],loop=0)
    frames[1].save(HERE/"snapshot.png")


def diagnostic():
    fig,grid=plt.subplots(2,2,figsize=(11,7),layout="constrained")
    curves = np.load(HERE.parent/"01_time"/"maps.npz")["curves"].mean(0)
    for j,ax in enumerate(grid[0]):
        for i,name in enumerate(["固定","两段","逐帧"]):
            ax.plot(real["times"][:24]+50*j,curves[i,:,j+1],color=colors[i],label=name)
        ax.legend(frameon=False)
        ax.set(title=["前额叶  ·  单步最大奇异值","前额叶  ·  连乘最大奇异值"][j],
               xlabel=["输入窗开始 (ms)","到达窗开始 (ms)"][j])
    linear = np.load(HERE/"linear.npz")
    for j,ax in enumerate(grid[1]):
        for i,key in enumerate(["j","a"]):
            v = abs(linear[key+"e"]).max(-1) if j==0 else linear["js" if i==0 else "ass"][:,:,0]
            ax.plot(steps,v.mean(0),color=colors[i],label=["真实 128 维","拟合 20 维"][i])
        ax.legend(frameon=False)
        ax.set(title=["线性 EI 对照  ·  单步谱半径","线性 EI 对照  ·  单步最大奇异值"][j],xlabel="模拟时间 (τ)")
    for ax in grid.flat:
        ax.axhline(1,ls=":",color="#9ca9af")
    save(fig,"diagnostic")


if __name__=="__main__":
    diagnostic()
    empirical()
    profiles()
    antinoise()
    movie()
