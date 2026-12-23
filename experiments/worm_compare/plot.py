from ei import *
import matplotlib.pyplot as plt
blue,red='#326d91','#b6563b'
plt.rcParams.update({'axes.spines.right':False,'axes.spines.top':False,'axes.titleweight':'bold','axes.titlepad':12,'legend.frameon':False})
fig,(a,b,c)=plt.subplots(1,3,figsize=(13,3.65),layout='constrained')
s=np.loadtxt(out/'scan.csv',delimiter=',',skiprows=1)
m=np.unique(s[:,1])
a.plot(m,[sum((s[:,1]==t)&(s[:,2]>1)) for t in m],'o-',color=blue)
a.set(title='A   Rightmost real part > 1',ylabel='Matrices out of 100',xlabel='E mean coefficient')
d=np.load(out/'example.npz')
z=la.eigvals(d['W'])
a1=np.linspace(0,2*np.pi,200)
b.plot(.75*np.cos(a1),.75*np.sin(a1),color='#9fabba')
b.scatter(z.real,z.imag,s=9,c=blue)
b.axvline(1,ls='--',color=red)
b.scatter(1.276,0,color=red)
b.set(title='B   Seed 0, coefficient 0.4',xlabel='Real',ylabel='Imaginary',aspect='equal')
d=np.load(out/'multi.npz')
ix=np.argsort(d['x']*d['y'])[::-1]
c.imshow(np.array([d['x'][ix],d['y'][ix]]),aspect='auto',vmin=-1,vmax=1,cmap='RdBu_r')
c.set(title='C   Selected 30-cell EI example',yticks=[0,1],yticklabels=['A','B'],xlabel='Cells ordered by activity product',xticks=[])
fig.savefig(out/'ei.png',dpi=170)
