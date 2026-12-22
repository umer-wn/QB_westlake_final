"""Plot measured graph layers separately from modeled response persistence."""
import sys
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.ticker import PercentFormatter
import numpy as np
from analyze import HERE, load, anatomy

fonts={f.name for f in font_manager.fontManager.ttflist}
font=next((x for x in ['Hiragino Sans GB','Noto Sans CJK SC','Microsoft YaHei'] if x in fonts),'sans-serif')
ink,teal,rust,blue='#20384a','#217d78','#bf6842','#507493'
plt.rcParams.update({'font.family':font,'font.size':11,'axes.spines.top':False,
                     'axes.spines.right':False,'axes.unicode_minus':False,'axes.titlepad':14,
                     'text.color':ink,'axes.edgecolor':'#98adb9'})


def network(folder):
    names,a,valid,k=load(folder)
    chem,gap,match=anatomy(folder,names)
    order=np.argsort(~match,kind='stable')
    fig,axes=plt.subplots(1,3,figsize=(14,5),layout='constrained')
    for ax,v,title in zip(axes,[chem,gap,a],['化学突触  ·  1,792 条有向边','电突触  ·  307 对','光刺激  ·  1,150 条显著响应']):
        y,x=np.nonzero(v[np.ix_(order,order)])
        if v is not a:
            ax.axvspan(144.5,177.5,color='#edf0f2')
            ax.axhspan(144.5,177.5,color='#edf0f2')
        values=v[order[y],order[x]]
        colors=np.where(values>0,teal,rust) if v is a else blue
        ax.scatter(x,y,s=4,c=colors,alpha=.78,linewidths=0)
        ax.set(title=title,xlabel='来源细胞序号',ylabel='目标细胞序号',aspect='equal',
               xlim=(-.5,177.5),ylim=(177.5,-.5))
    fig.savefig(HERE/'network.png',dpi=165)


def retention():
    z=np.load(HERE/'curves.npz')
    t=z['times']
    fig,grid=plt.subplots(2,2,figsize=(12,7.8),layout='constrained')
    ax,bx,cx,dx=grid.flat
    for pane in (ax,bx,dx):
        pane.axvspan(0,1,color='#e0eaf0')
        pane.set(xlim=(0,30),xlabel='从扰动开始计时 (s)')
    for key,label,c in [('raw','全部可用来源',blue),('shared','仅共同节点',teal),('capped','限制极端幅度',rust)]:
        ax.semilogy(t[1:],z[key].mean(0)[1:]*100,label=label,color=c,lw=2)
    ax.set(title='八组输入之间的差异',ylabel='相对峰值 (%)',yticks=[1,5,10,50,100],yticklabels=['1','5','10','50','100'])
    ax.legend(frameon=False)
    for noise,c in zip(['0.5','1.0','2.0'],[teal,blue,rust]):
        bx.plot(t,z['raw'+noise],color=c,label=noise+' 倍噪声',lw=2)
    bx.axhline(.125,color=ink,ls=':',label='随机 12.5%')
    bx.yaxis.set_major_formatter(PercentFormatter(1))
    bx.set(title='已知模板时，从加噪输出猜输入',ylabel='八选一准确率',ylim=(0,1.05))
    bx.legend(frameon=False,fontsize=9)
    order=np.argsort(z['late'])
    hm=cx.imshow(z['relative'][:,order].T,aspect='auto',extent=[0,30,len(order),0],
                 cmap='PuBuGn',vmin=0,vmax=1,interpolation='nearest')
    cx.set(title='111 个单源扰动  ·  越靠下尾部越长',ylabel='按尾部能量占比排序',xlabel='时间 (s)')
    fig.colorbar(hm,ax=cx,label='各自峰值归一化')
    for q,c,label in [(0,blue,'尾部最短 20%'),(2,'#869ba4','中间 20%'),(4,rust,'尾部最长 20%')]:
        ids=np.array_split(order,5)[q]
        dx.plot(t,np.median(z['relative'][:,ids],axis=1),color=c,label=label,lw=2)
    dx.set(title='各组单源相对响应中位数',ylabel='相对峰值')
    dx.yaxis.set_major_formatter(PercentFormatter(1))
    dx.legend(frameon=False)
    fig.savefig(HERE/'retention.png',dpi=165)


if __name__=='__main__':
    network(Path(sys.argv[1]))
    retention()
