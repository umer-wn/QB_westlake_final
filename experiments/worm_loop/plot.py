from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.font_manager import findfont
from PIL import Image,ImageDraw,ImageFont
out=Path(__file__).resolve().parent
def read(name):
    return np.genfromtxt(out/(name+'.csv'),delimiter=',',names=True,dtype=None,encoding='utf8')
T=read('trajectories')
P=read('paths')
blue,orange,ink,grey='#296887','#b25b3e','#263b49','#81939f'
plt.rcParams.update({'axes.spines.right':False,'axes.spines.top':False,'axes.edgecolor':'#c0cbd4',
                     'axes.titleweight':'bold','axes.titlepad':12,'font.size':11,'text.color':ink,
                     'legend.fontsize':9,'legend.frameon':False})
fig,(a,b,c)=plt.subplots(1,3,figsize=(13,3.8),layout='constrained')
for i,col in [(1,blue),(2,orange)]:
    r=T[(T['model']=='linear')&(T['mode']==2)]
    a.plot(r['time'],r['cos_v1' if i==1 else 'cos_input'],color=col,label=f'Axis {i}',lw=2)
    for ax,key in [(b,'tanh1.0'),(c,'kernel')]:
        r=T[(T['model']==key)&(T['mode']==i)&(T['time']<=60)]
        ax.plot(r['time'],r['norm'],color=col,label=f'Input {i}',lw=2)
for ax,title,x,y in zip([a,b,c],['Linear   /   noisy input 2','tanh   /   gain 1','Fitted filters   /   1 s pulse'],
                         ['Iteration','Iteration','Time (s)'],['Absolute cosine','State norm','Response norm']):
    ax.set(title=title,xlabel=x,ylabel=y)
    ax.legend()
c.set_yscale('log')
fig.savefig(out/'spectral.png',dpi=175)
fig,axes=plt.subplots(1,2,figsize=(10,3.8),layout='constrained',sharey=True)
for ax,goal in zip(axes,[45,55]):
    for key,col in [('feedback',blue),('replay',grey),('no_history','#6a9684'),('reverse',orange)]:
        x=P[(P['model']==key)&(P['target']==goal)]
        ax.plot(x['seconds'],x['ensemble_error'],color=col,label=key.replace('_',' '),lw=2)
    ax.set(title=f'Target {goal} mM',xlabel='Time (s)')
axes[0].set_ylabel('Mean absolute salt error (mM)')
axes[1].legend(loc='upper left')
fig.savefig(out/'behavior.png',dpi=175)
font=lambda s:ImageFont.truetype(findfont('DejaVu Sans'),s)
f,g=font(18),font(14)
base=Image.new('RGB',(920,520),'white')
draw=ImageDraw.Draw(base)
paths=[]
for offset,goal,col in [(240,45,blue),(680,55,orange)]:
    r=P[(P['model']=='feedback')&(P['target']==goal)]
    pts=[(offset+7*x,188-7*y) for x,y in zip(r['x'],r['y'])]
    gx=offset+(goal-50)*35
    draw.rectangle((gx-35,96,gx+35,416),fill='#eef2f2')
    draw.line((gx,96,gx,416),fill=col,width=1)
    draw.text((offset,60),f'Target {goal} mM',fill=col,font=f,anchor='mm')
    for p in [45,50,55]:
        draw.text((offset+(p-50)*35,431),str(p),fill=ink,font=g,anchor='mm')
    draw.ellipse((offset-4,184,offset+4,192),outline=ink,width=2)
    paths.append((offset,col,r,pts))
draw.text((460,500),'Salt increases to the right     /     Ring = reorientation event     /     Model trajectories',font=g,fill=ink,anchor='mm')
frames=[]
for i in range(0,1800,6):
    im=base.copy()
    draw=ImageDraw.Draw(im)
    draw.text((30,20),f'{(i+6)/2:03.0f} s',font=g,fill=ink,anchor='lm')
    draw.line((100,20,890,20),fill='#e2e7e8',width=4)
    draw.line((100,20,100+790*(i+6)/1800,20),fill=blue,width=4)
    for offset,col,r,pts in paths:
        draw.line(pts[:i+6],fill=col,width=2)
        for j in range(i,i+6):
            if r['turn'][j]:
                x,y=pts[j]
                draw.ellipse((x-10,y-10,x+10,y+10),outline=ink,width=2)
        x,y=pts[i+5]
        draw.ellipse((x-5,y-5,x+5,y+5),fill=col,outline='white')
        draw.text((offset,463),f"{r['salt'][i+5]:.2f} mM    /    {int(sum(r['turn'][:i+6]))} turns",font=f,fill=col,anchor='mm')
    frames.append(im)
frames[0].save(out/'navigation.gif',save_all=True,append_images=frames[1:],duration=70,loop=0)
with Image.open(out/'navigation.gif') as gif:
    assert gif.n_frames==300
    for i in range(300):
        gif.seek(i)
        gif.load()
