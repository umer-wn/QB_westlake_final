"""Generate presentation figures from empirical responses and permutation summaries."""
import json
from pathlib import Path
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.ticker import PercentFormatter
import numpy as np

from run import HERE,read

fonts = {f.name for f in font_manager.fontManager.ttflist}
font = next((f for f in ['Hiragino Sans GB','Noto Sans CJK SC','Microsoft YaHei'] if f in fonts),'sans-serif')
ink,blue,orange,gray = '#1f364c','#247e82','#c46740','#879bad'
plt.rcParams.update({'font.family':font,'axes.spines.top':False,'axes.spines.right':False,
                     'axes.unicode_minus':False,'text.color':ink,'axes.titlepad':14,
                     'axes.edgecolor':'#acbcc8','font.size':11,'axes.titlecolor':ink})
stats = json.loads((HERE/'results.json').read_text())['wt0.05']
controls = json.loads((HERE/'sensitivity.json').read_text())
samples = np.load(HERE/'null.npz')


def distribution(ax,idx,key,percent=False):
    vals = samples['wt0.05'][:,idx]
    test = stats[key]
    ax.hist(vals,bins=28,color='#b9cad5',edgecolor='white',lw=.3)
    for x,c,label in [(test['mean'],ink,'打乱均值'),(test['value'],orange,'实测')]:
        ax.axvline(x,color=c,lw=2,label=label+'  '+(f'{x:.2%}' if percent else f'{x:.3f}'))
    if percent:
        ax.xaxis.set_major_formatter(PercentFormatter(1,0))
    ax.set_ylabel('置换次数')
    ax.legend(frameon=True,framealpha=1,edgecolor='none',fontsize=10,loc='upper right',bbox_to_anchor=(.99,1.0))
    ax.set_ylim(0,ax.get_ylim()[1]*1.35)


def sign_figure(path):
    ids,a,q,measured = read(path,'wt')
    mask = measured & (q<.05) & (a!=0)
    pos = (mask & (a>0)).sum(0)
    neg = (mask & (a<0)).sum(0)
    order = np.argsort(-(pos+neg),kind='stable')[:15]
    examples = [np.where(ids==name)[0][0] for name in ['RIPL','SAADL','ADAL']]
    order = np.r_[order,examples]
    fig=plt.figure(figsize=(13.7,7.5),layout='constrained')
    grid=fig.add_gridspec(2,2,width_ratios=[.93,1.25])
    ax=fig.add_subplot(grid[:,0])
    y=np.arange(len(order))
    ax.barh(y,pos[order],color=blue,label='正响应')
    ax.barh(y,-neg[order],color=orange,label='负响应')
    ax.axvline(0,color=ink,lw=.7)
    ax.axhline(14.5,color=gray,ls=':')
    ax.set(yticks=y,yticklabels=ids[order],xlim=(-10,46),xticks=[-10,0,10,20,30,40],
           xticklabels=['10','0','10','20','30','40'],xlabel='达到 q < 0.05 的其他神经元数',
           title='刺激同一个神经元，哪些响应方向一致？')
    ax.invert_yaxis()
    ax.legend(frameon=False,loc='lower right')
    bx=fig.add_subplot(grid[0,1])
    distribution(bx,0,'source',True)
    bx.set(title='同源响应对的同号率  ·  999 次行内打乱',xlabel='同号率')
    cx=fig.add_subplot(grid[1,1])
    for i,(key,j) in enumerate([('original',0),('exact_count',0),('original',1)]):
        a=controls[key]['actual'][j]
        b=stats['source']['mean'] if i==0 else controls[key]['mean'][j]
        cx.plot([a,b],[i,i],color=gray,lw=1.5)
        for v,c,d in [(a,orange,.002),(b,ink,-.002)]:
            cx.scatter(v,i,color=c,s=60)
            cx.text(v+d,i,f'{v:.2%}',ha='left' if d>0 else 'right',va='center')
    cx.set(yticks=[0,1,2],yticklabels=['按响应对加权','再匹配观测次数','按刺激源等权'],
           xlim=(.748,.877),ylim=(2.5,-.5),title='对照方法会改变差异大小')
    cx.xaxis.set_major_formatter(PercentFormatter(1,0))
    fig.savefig(HERE/'sign.png',dpi=165)


def spectral_figure():
    fig,(ax,bx,cx)=plt.subplots(1,3,figsize=(14,4.7),layout='constrained')
    ev=samples['wt_eig']
    ax.axhline(0,color=gray,lw=.65)
    ax.axvline(0,color=gray,lw=.65)
    ax.scatter(ev.real,ev.imag,c=blue,s=22,alpha=.65)
    k=np.argmax(abs(ev))
    ax.scatter(ev[k].real,ev[k].imag,c=orange,s=50)
    ax.set(xlabel='实部',ylabel='虚部',title='实测响应矩阵  ·  特征值',aspect='equal')
    for pane,idx,key,label in [(bx,2,'row_radius','按响应细胞打乱'),(cx,4,'col_radius','按刺激来源打乱')]:
        distribution(pane,idx,key)
        pane.set(title=label+'  ·  999 次',xlabel='谱半径')
    fig.savefig(HERE/'spectrum.png',dpi=165)


if __name__=='__main__':
    sign_figure(Path(sys.argv[1]))
    spectral_figure()
