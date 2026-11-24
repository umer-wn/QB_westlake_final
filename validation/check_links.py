"""Check navigation and local source links from the repository root."""
from pathlib import Path
from urllib.parse import unquote, urlsplit
from bs4 import BeautifulSoup

ROOT = Path(__file__).resolve().parents[1]
pages = [ROOT / 'index.html'] + sorted((ROOT / 'docs').rglob('*.html')) + sorted((ROOT / 'apps').glob('*.html'))
missing = []
for page in pages:
    soup = BeautifulSoup(page.read_text(encoding='utf8'), 'html.parser')
    for element in soup.find_all(['a', 'img', 'script', 'link']):
        target = element.get('href') or element.get('src')
        if not target or target.startswith(('#', 'data:')) or urlsplit(target).scheme:
            continue
        local = (page.parent / unquote(urlsplit(target).path)).resolve()
        if not local.exists():
            missing.append((str(page.relative_to(ROOT)), target))
for page, target in missing:
    print(f'MISSING {page}: {target}')
print(f'Checked {len(pages)} pages; {len(missing)} missing local links.')
raise SystemExit(bool(missing))
