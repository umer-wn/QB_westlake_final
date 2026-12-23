from ei import *
from PIL import Image,ImageDraw,ImageFont
from matplotlib.font_manager import findfont
from scipy.sparse import csr_matrix
blue,red,ink,gray='#326d91','#b6563b','#233c50','#dce6eb'
fonts={i:ImageFont.truetype(findfont('DejaVu Sans'),i) for i in [14,16,20,24]}
def label(x,y,s,col=ink,size=16,anchor='lm'):
    draw.text((x,y),s,font=fonts[size],fill=col,anchor=anchor)
def bar(x,y,w,value,col):
    draw.line((x,y,x+w,y),fill=gray,width=6)
    if value>0:draw.line((x,y,x+w*value,y),fill=col,width=6)
def export(frames,name):
    path=out/(name+'.gif')
    frames[0].save(path,save_all=True,append_images=frames[1:],duration=80,loop=0)
    with Image.open(path) as gif:
        assert gif.n_frames==len(frames)
        for i in range(len(frames)):
            gif.seek(i)
            gif.load()

D=np.genfromtxt(out/'directions.csv',delimiter=',',names=True,dtype=None,encoding='utf8')
frames=[]
for i in range(180):
    t=i/6
    im=Image.new('RGB',(924,460),'white')
    draw=ImageDraw.Draw(im)
    label(30,32,'178 cells   /   near zero   /   g = 0.68',size=20)
    label(888,32,f'Step {int(t):02}',size=20,anchor='rm')
    bar(30,63,858,i/179,blue)
    for j,r in enumerate(D[:4]):
        y=106+83*j
        z=r['root']
        col=blue if j<2 else red
        val=z**int(t)*(1+(z-1)*(t%1))
        label(30,y,f"{r['speed'].upper()}   {z:+.3f}",col)
        label(30,y+25,'  '.join(r[f'top{k}'] for k in range(1,4)),size=14)
        draw.line((540,y-15,540,y+23),fill=gray,width=2)
        draw.line((540,y+4,540+234*val,y+4),fill=col,width=12)
        label(890,y+5,f'{val:+.4f}',col,20,'rm')
    label(30,434,'Signed mode amplitude   /   linear interpolation between discrete steps',size=14)
    frames.append(im)
export(frames,'modes')

root=out.parent
net=np.load(root/'worm_feedback/net.npz')
F=csr_matrix(net['origin_all']/.68)
a=int(net['source'])
ids=net['motor']
v=np.genfromtxt(root/'worm_loop/vectors.csv',delimiter=',',names=True,dtype=None,encoding='utf8')
salt=np.loadtxt(root/'worm_modes/salt.csv',delimiter=',',skiprows=1)
pre,on=[salt[(salt[:,0]>=i)&(salt[:,0]<i+6),1:].mean(0) for i in [-6,0]]
rng=np.random.default_rng(938)
h=rng.uniform(-np.pi,np.pi,1000)[0]
turn=rng.random((900,1000))[:,0]
angle=rng.uniform(-np.pi,np.pi,(900,1000))[:,0]
wander=rng.normal(0,.08,(900,1000))[:,0]
def path(goal):
    x0=v['endpoint1']
    def update(x,u):
        y=x.copy()
        y[a]+=.1*u
        return np.tanh(F@y)
    x=x0.copy()
    for _ in range(200):x=update(x,1)
    scale=(x[ids]-x0[ids]).mean()
    x=x0.copy()
    p=q=0.
    m=50.
    theta=h
    rows=[]
    for i in range(900):
        p+=.2*np.cos(theta)
        q+=.2*np.sin(theta)
        c=50+.2*p
        u=np.clip((m-c)/.08,0,1)
        m+=(1-np.exp(-.5))*(c-m)
        x=update(x,u)
        drive=np.clip((x[ids]-x0[ids]).mean()/scale,0,1)
        side=int(c>goal)
        event=turn[i]<-np.expm1(-pre[side]-drive*(on[side]-pre[side]))
        theta+=wander[i]+event*angle[i]
        rows.append([p,q,c,u,drive,event])
    return np.array(rows)
paths=[path(goal) for goal in [45,55]]
trace=np.genfromtxt(root/'worm_feedback/trace.csv',delimiter=',',names=True,dtype=None,encoding='utf8')
for goal,p in zip([45,55],paths):
    r=trace[(trace['target']==goal)&(trace['model']=='nonlinear_A')]
    assert np.allclose(p[::5,2:],np.array([r[k] for k in ['c1','aser1','motor1','event1']]).T)
scale=min(188/max(30.,abs(np.array(paths)[:,:,:2]).max()),6.)
frames=[]
for i in range(0,900,4):
    im=Image.new('RGB',(940,600),'white')
    draw=ImageDraw.Draw(im)
    label(30,25,'178 cells   /   tanh   /   state A',size=20)
    label(908,25,f'{i+4} s',anchor='rm')
    bar(30,49,878,(i+4)/900,blue)
    for x,goal,col,p in zip([240,700],[45,55],[blue,red],paths):
        gx=x+(goal-50)*5*scale
        draw.rectangle((gx-5*scale,105,gx+5*scale,495),fill='#edf2f3')
        draw.line((gx,105,gx,495),fill=col)
        label(x,81,f'Target {goal} mM    /    {p[i+3,2]:.2f} mM',col,20,'mm')
        points=[(x+scale*a,300-scale*b) for a,b in p[:i+4,:2]]
        draw.line(points,width=2,fill=col)
        for j in range(i,i+4):
            if p[j,5]:
                a,b=points[j]
                draw.ellipse((a-11,b-11,a+11,b+11),outline=ink,width=2)
        a,b=points[-1]
        draw.ellipse((a-5,b-5,a+5,b+5),fill=col)
        for j,key in enumerate(['ASER','Motor']):
            label(x-190,515+25*j,key)
            bar(x-112,515+25*j,290,p[i+3,3+j],col)
    label(470,578,'Salt increases to the right    /    Ring = turn    /    Shaded = target ± 1 mM',ink,14,'mm')
    frames.append(im)
export(frames,'navigation')
