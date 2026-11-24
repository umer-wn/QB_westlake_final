from pathlib import Path
import concurrent.futures, hashlib, json, unicodedata
from datetime import datetime, timezone, timedelta
import requests
from bs4 import BeautifulSoup
from pypdf import PdfReader

ROOT=Path(__file__).resolve().parent
OUT=ROOT
JOBS=[
 ('dspin-published','https://pmc.ncbi.nlm.nih.gov/articles/PMC13387596/','D-SPIN constructs regulatory network models'),
 ('dspin-course-preprint','https://www.biorxiv.org/content/10.1101/2023.04.19.537364v4.full','D-SPIN'),
 ('bonsai','https://www.nature.com/articles/s41587-026-03220-2','Bonsai reconstructs tree representations'),
 ('rajan-abbott-2006','https://columbia.edu/cu/neurotheory/Larry/RajanPRL06.pdf','Eigenvalue Spectra of Random Matrices'),
 ('bonsai-SI','https://static-content.springer.com/esm/art%3A10.1038%2Fs41587-026-03220-2/MediaObjects/41587_2026_3220_MOESM1_ESM.pdf','Bonsai'),
 ('murphy-miller-2009','https://pmc.ncbi.nlm.nih.gov/articles/PMC2667957/','Balanced amplification'),
 ('hennequin-2012','https://arxiv.org/pdf/1204.2945','amplification'),
 ('wang-2002','https://www.cns.nyu.edu/wanglab/publications/pdf/wang2002_decision.pdf','Probabilistic Decision Making'),
]
def get(job):
 slug,url,phrase=job
 try:
  r=requests.get(url,timeout=30); r.raise_for_status()
  pdf=r.content.startswith(b'%PDF')
  path=OUT/(slug+('.pdf' if pdf else '.html'))
  path.write_bytes(r.content)
  if pdf:
   txt='\n\n'.join(f'PAGE {i+1}\n'+p.extract_text() for i,p in enumerate(PdfReader(path).pages))
  else:
   soup=BeautifulSoup(r.content,'html.parser')
   for e in soup(['script','style','nav','header','footer']): e.decompose()
   txt=soup.get_text('\n',strip=True)
  if phrase.lower() not in unicodedata.normalize('NFKC',txt).lower() or len(txt)<10000:
   raise ValueError(f'identity/length failed: {len(txt)}')
  (OUT/(slug+'.txt')).write_text(txt,encoding='utf-8')
  retrieved=datetime.now(timezone(timedelta(hours=8))).date().isoformat()
  return dict(slug=slug,url=url,file=path.name,sha256=hashlib.sha256(r.content).hexdigest(),chars=len(txt),verified_phrase=phrase,date=retrieved)
 except Exception as e: return dict(slug=slug,url=url,error=str(e))
if __name__=='__main__':
 jobs=[j for j in JOBS if not (OUT/(j[0]+'.txt')).exists()]
 previous=json.loads((OUT/'retrieval.json').read_text(encoding='utf-8')) if (OUT/'retrieval.json').exists() else []
 with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex: new=list(ex.map(get,jobs))
 records=[r for r in previous if r['slug'] not in {j[0] for j in jobs}]+new
 (OUT/'retrieval.json').write_text(json.dumps(records,ensure_ascii=False,indent=2),encoding='utf-8')
 for x in records: print(json.dumps(x,ensure_ascii=False))
