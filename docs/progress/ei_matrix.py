"""Slide 4: raw matrix at the end of slide 5's mean sweep."""
from pathlib import Path
import sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

out = Path(__file__).resolve().parent
sys.path.insert(0, str(out.parents[1]/'experiments'/'spectrum_animations'))
from mean_scan import N, NOISE, spectra

is_e = np.arange(N) < 48
spread = np.where(is_e, 1, np.sqrt(.08))
W = NOISE*spread/np.linalg.norm(spread) + np.where(is_e, .2, -3*.2)
assert np.allclose(np.linalg.eigvals(W), spectra(48,.08,.2)[0])
assert abs(W).max() <= .8
fig, ax = plt.subplots(figsize=(6.4,4.8),layout='constrained')
cmap = LinearSegmentedColormap.from_list('sign',['#b75236','#faf9f5','#106467'])
im=ax.imshow(W,extent=(.5,64.5,64.5,.5),cmap=cmap,vmin=-.8,vmax=.8,interpolation='nearest')
ax.axvline(48.5,color='#213a43',lw=1.3)
ax.set(xticks=[1,16,32,48,64],yticks=[1,16,32,48,64])
ax.set_xlabel('Sending neuron  j',size=14)
ax.set_ylabel('Receiving neuron  i',size=14)
for pos,s in [(0.375,'48 E columns'),(.875,'16 I')]:
    ax.text(pos,1.03,s,transform=ax.transAxes,ha='center',size=14,color='#213a43')
bar=fig.colorbar(im,ax=ax,shrink=.84,ticks=[-.8,-.4,0,.4,.8])
bar.ax.set_title(r'$W_{ij}$',fontsize=15)
fig.savefig(out/'ei-matrix.png',dpi=180,bbox_inches='tight')
