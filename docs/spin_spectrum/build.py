"""Build standalone spectrum lecture and its two controlled animations."""
from pathlib import Path
import base64
import io
import re
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
import markdown
import numpy as np
from PIL import Image

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parents[1]
sys.path.insert(0, str(PROJECT / 'vendor/build_tools'))
from latex2mathml.converter import convert


def spectrum_frame(n, f, alpha, seed, sweep):
    ne = round(n*f)
    f = ne/n
    rng = np.random.default_rng(seed)
    z = rng.normal(size=(n,n))
    radius = np.sqrt(1-f+f/alpha)
    deviations = np.r_[np.full(ne, 1/np.sqrt(alpha)), np.ones(n-ne)]
    centered = z*deviations/np.sqrt(n)
    centered -= centered.mean(axis=1, keepdims=True)
    means = np.r_[np.full(ne, 1-f), np.full(n-ne, -f)]/np.sqrt(n)
    values = np.linalg.eigvals(centered+means)/radius
    values = np.delete(values, np.argmin(abs(values)))
    fig, (ax, cdf) = plt.subplots(1,2,figsize=(7.8,3.6))
    fig.suptitle(f'{sweep}     N = {n}     E fraction = {f:.2f}     variance ratio = {alpha:g}')
    ax.scatter(values.real, values.imag, s=6, color='#216675')
    ax.add_patch(Circle((0,0),1,fill=False,color='gray',ls='--'))
    ax.set(xlim=(-1.18,1.18),ylim=(-1.18,1.18),aspect='equal',xlabel='Real / R',ylabel='Imaginary / R')
    r = np.linspace(0,1.12,150)
    cdf.plot(r,np.minimum(r**2,1),'--',color='gray',label='Uniform disk')
    cdf.step(np.sort(abs(values)),np.arange(1,n)/float(n-1),color='#216675',label='Sample',where='post')
    cdf.set(xlim=(0,1.12),ylim=(0,1.04),xlabel='Radius / R',ylabel='Fraction inside')
    cdf.legend(loc='lower right')
    fig.tight_layout()
    buf = io.BytesIO()
    fig.savefig(buf,format='png',dpi=105)
    plt.close(fig)
    return Image.open(buf).convert('RGB')


def build():
    assets = {}
    for name, settings in [('size', [(n,.5,1.) for n in (40,80,160,320)]),
                           ('fraction', [(200,f,.1) for f in (.1,.25,.5,.75,.9)])]:
        frames = [spectrum_frame(*s, 2917, name) for s in settings]
        buf = io.BytesIO()
        frames[0].save(buf,format='GIF',save_all=True,append_images=frames[1:],duration=1450,loop=0)
        assert Image.open(io.BytesIO(buf.getvalue())).n_frames == len(settings)
        assets[name] = ('gif',buf.getvalue())
    assets['density'] = ('png',(PROJECT/'experiments/dynamics_noise_memory/figures/02-spectral-radius.png').read_bytes())
    assets['cells'] = ('png',(HERE/'microns-cells.png').read_bytes())
    source = (HERE/'source.md').read_text(encoding='utf8')
    source = re.sub(r'\$\$(.+?)\$\$',lambda m:'<div class="eq">'+convert(m[1],display='block')+'</div>',source,flags=re.S)
    source = re.sub(r'\$(.+?)\$',lambda m:convert(m[1]),source)
    for key,(fmt,data) in assets.items():
        source = source.replace('{{'+key+'}}', 'data:image/'+fmt+';base64,'+base64.b64encode(data).decode())
    body = markdown.markdown(source,extensions=['tables'])
    css = """*{box-sizing:border-box}body{background:#edf1ef;color:#172e33;margin:0;font:17px/1.8 system-ui,sans-serif}main{max-width:960px;padding:clamp(16px,5vw,58px);margin:auto;background:white}h1,h2{line-height:1.35}h1{font-size:clamp(32px,5vw,52px)}h2{color:#17615f;margin-top:2em}img,svg{max-width:100%;height:auto}figure,.eq,aside{margin:1em 0;padding:14px;background:#f4f6f0}.eq{overflow-x:auto}aside{border-left:4px solid #357375}figcaption{font-size:.92em}a{color:#145778}td,th{padding:.5em;text-align:left;border-bottom:1px solid #ccc}table{border-collapse:collapse;width:100%}"""
    (HERE/'index.html').write_text('<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>从自旋玻璃到 E/I 网络的特征值谱</title><style>'+css+'</style><main>'+body+'</main></html>',encoding='utf8')


if __name__ == '__main__':
    build()
