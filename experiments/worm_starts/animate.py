from pathlib import Path
import numpy as np
from PIL import Image,ImageDraw,ImageFont
from matplotlib.font_manager import findfont
out=Path(__file__).resolve().parent
P=np.load(out/'cloud.npz')['xy']
R=np.genfromtxt(out/'paths.csv',delimiter=',',names=True,dtype=None,encoding='utf8')['error'].reshape(5,2,900)
F=[ImageFont.truetype(findfont('DejaVu Sans'),k) for k in (14,17,22)]
ink='#203749'
frames=[]
sc=min(2.45,100/abs(P[:,:,:,:,:2]).max())
for i in range(3,900,4):
    im=Image.new('RGB',(1240,660),'white')
    d=ImageDraw.Draw(im)
    def text(x,y,s,j=1,color=ink):
        d.text((x,y),s,font=F[j],fill=color,anchor='mm')
    text(160,23,'178 cells   /   5 initial states',2)
    text(1160,23,f'{i+1} / 900 s')
    d.line((325,24,1070,24),fill='#dde5e8',width=5)
    d.line((325,24,325+745*(i+1)/900,24),fill='#397384',width=5)
    for k,title in enumerate(['A','B','Random','Eigenvector 1','Eigenvector 2']):
        x=169+231*k
        text(x,69,title,2)
        for l,color in enumerate(['#326e91','#b15e41']):
            y=207+266*l
            if k==0:text(30,y,str(45+10*l),2,color)
            gx=x+sc*(50*l-25)
            d.rectangle((gx-5*sc,y-106,gx+5*sc,y+106),fill='#e9efef')
            d.line((gx,y-106,gx,y+106),fill=color)
            d.line((x,y-106,x,y+106),fill='#c9d2da')
            p=P[k,l,:i+1,:,:2]*[sc,-sc]+[x,y]
            for j in range(20):
                a,b=p[-1,j]
                d.line([tuple(t) for t in p[-25:,j]],fill='#b0c5cc' if l==0 else '#dec2b4',width=1)
                d.ellipse((a-2,b-2,a+2,b+2),fill=color)
                if P[k,l,i-3:i+1,j,2].any():d.ellipse((a-5,b-5,a+5,b+5),outline=color)
            text(x,y+126,f'Error  {R[k,l,i]:.2f} mM',1,color)
    text(620,637,'Salt increases to the right    /    Target 45 or 55 mM    /    20 paths shown    /    Mean error over 500    /    Ring = turn',0)
    frames.append(im)
frames[0].save(out/'starts.gif',save_all=True,append_images=frames[1:],duration=80,loop=0)
with Image.open(out/'starts.gif') as im:
    assert im.n_frames==225
    for i in range(225):
        im.seek(i)
        im.load()
    im.convert('RGB').resize((744,396)).save(out/'last.png')
