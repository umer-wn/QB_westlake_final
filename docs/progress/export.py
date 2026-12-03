"""Build a portable, offline copy of the progress deck (Python standard library)."""
import base64
import json
from pathlib import Path
import re

root=Path(__file__).resolve().parents[2]
source=root/'Biological motivation — QBCS5003 Progress.html'
s=source.read_text()
files=set(re.findall(r'<img src="([^"]+)"',s))
files.update(f'experiments/hopfield_load/spectra/{k}.png' for k in range(1,17))
assets={name:base64.b64encode((root/name).read_bytes()).decode() for name in sorted(files)}
s=s.replace('<img src=', '<img data-asset=')
# Blob URLs also let a presenter open a figure full size without a local file.
code="""
const assetUrls=Object.fromEntries(Object.entries(ASSETS).map(([path,encoded])=>{
 const bytes=Uint8Array.from(atob(encoded),c=>c.charCodeAt(0));
 const type=path.endsWith('.gif')?'image/gif':'image/png';
 return [path,URL.createObjectURL(new Blob([bytes],{type}))];
}));
for(const img of document.querySelectorAll('img[data-asset]'))img.src=assetUrls[img.dataset.asset];
for(const link of document.querySelectorAll('a')){
 const path=link.getAttribute('href');
 if(assetUrls[path])link.href=assetUrls[path];
 else if(path.endsWith('.html'))link.title='Requires the full project folder';
}
"""
s=s.replace(' const slides=',code.replace('ASSETS',json.dumps(assets))+' const slides=',1)
needle="'experiments/hopfield_load/spectra/'+load.value+'.png'"
assert needle in s
s=s.replace(needle,'assetUrls['+needle+']')
(root/'QBCS5003-offline.html').write_text(s)
