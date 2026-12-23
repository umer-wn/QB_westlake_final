from scan import out,np
import matplotlib.pyplot as plt
def read(name):
    return np.genfromtxt(out/(name+'.csv'),delimiter=',',names=True,dtype=None,encoding='utf8')
blue,red,green,grey='#306d91','#b35e42','#328473','#84949c'
plt.rcParams.update({'axes.spines.right':False,'axes.spines.top':False,'axes.edgecolor':'#bbc7cf','axes.titleweight':'bold','axes.titlepad':12,'font.size':10,'legend.frameon':False,'legend.fontsize':9})
fig,((a,b),(c,d))=plt.subplots(2,2,figsize=(12,8),layout='constrained')
G=read('gains')
for key,label,col in [('modulus_gt1','|λ| > 1',grey),('positive_gt1','λ real > 1',red),('stable_nonzero_pairs','Stable pairs found',blue)]:
    a.plot(G['gain'],G[key],'-o',ms=4,lw=2,c=col,label=label)
a.legend()
a.set(title='A    Origin spectrum vs. stable states',xlabel='Gain',ylabel='Count')
S=read('states')
S=S[S['gain']==1]
names='M2R I2L NSMR NSML I2R AUAR AWAR AWBR ASKR ASEL'.split()
mat=np.array([S[n] for n in names]).T
b.imshow(mat,cmap='RdBu_r',vmin=-1,vmax=1,aspect='auto')
b.set(yticks=[0,1],yticklabels=['A','B'],xticks=range(len(names)),xticklabels=names,title='B    Signed activity at gain 1')
b.tick_params(axis='x',rotation=40)
b.axvline(4.5,lw=3,c='white')
for i,j in np.ndindex(mat.shape):
    b.text(j,i,f'{mat[i,j]:+.2f}',color='white',ha='center',va='center',fontsize=9)
P=read('pulse')
for m,label,col,ls in [('all','Full',blue,'-'),('slow','Remove two slow',red,'-'),('fast','Remove two fast',green,'--')]:
    x=P[(P['state']=='origin')&(P['removed']==m)]
    c.semilogy(x['step'],x['rms'],ls,c=col,lw=2,label=label)
c.set(title='C    Perturbation decay at gain 0.68',xlabel='Step',ylabel='RMS response norm')
c.legend()
R=read('navigation')
labels=['Direct','Nonlinear A','Nonlinear B','Fitted ERA','Full 0.68','Remove fast','Remove slow','Rescale after slow removal','Replay']
for i,(goal,col) in enumerate([(45,blue),(55,red)]):
    values=[R[(R['model']==key)&(R['target']==goal)]['error'][0] for key in
            ['direct','nonlinear_A','nonlinear_B','ERA','origin_all','origin_fast','origin_slow','origin_slow_matched','replay']]
    d.barh(np.arange(len(labels))+.36*(i-.5),values,height=.35,color=col,label=f'{goal} mM')
d.invert_yaxis()
d.set(title='D    Navigation after 900 s',xlabel='Mean absolute error (mM)',yticks=range(len(labels)),yticklabels=labels)
d.legend(loc='upper right')
fig.savefig(out/'results.png',dpi=180)
