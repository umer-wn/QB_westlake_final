"""Build the offline research-question proposal; no data analysis is performed."""
from pathlib import Path
import re
import sys
import markdown

ROOT = Path(__file__).resolve().parent
PROJECT = ROOT.parents[1]
sys.path.insert(0, str(PROJECT / 'vendor' / 'build_tools'))
from latex2mathml.converter import convert


def main():
    source = (ROOT / 'source.md').read_text(encoding='utf-8')
    equations = []

    def equation(match):
        equations.append('<div class="eq">' + convert(match[1].strip(), display='block') + '</div>')
        return '\n\nEQUATIONPLACEHOLDER' + str(len(equations) - 1) + 'END\n\n'

    source = re.sub(r'\$\$(.*?)\$\$', equation, source, flags=re.S)
    source = re.sub(r'\[(\d+)\]', lambda m: '<sup class="c"><a href="#r-' + m[1] + '">' + m[1] + '</a></sup>', source)
    body = markdown.markdown(source, extensions=['tables', 'fenced_code'])
    body = re.sub(r'<p>EQUATIONPLACEHOLDER(\d+)END</p>', lambda m: equations[int(m[1])], body)
    content, marker, references = body.rpartition('<ol>')
    if not marker or references.count('<li>') != 5:
        raise ValueError('Expected five references in the final ordered list')
    reference_numbers = iter(range(1, 6))
    references = re.sub(r'<li>', lambda _: '<li id="r-' + str(next(reference_numbers)) + '">', references)
    body = content + '<div class="refs"><ol>' + references + '</div>'
    toc = []

    def heading(match):
        anchor = 'section-' + str(len(toc) + 1)
        toc.append('<li><a href="#' + anchor + '">' + match[1] + '</a></li>')
        return '<h2 id="' + anchor + '">' + match[1] + '</h2>'

    body = re.sub(r'<h2>(.*?)</h2>', heading, body)
    template = (ROOT.parent / 'deep_dive' / 'neural-deep-dive.html').read_text(encoding='utf-8')
    css = re.search(r'<style>(.*?)</style>', template, flags=re.S)[1]
    css += '\n.eq{overflow-x:auto}table{display:block;overflow-x:auto}h3{margin-top:2em}p{overflow-wrap:anywhere}\n'
    page = '<!doctype html><html lang="zh-CN"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><meta name="description" content="从现有 E/I 暂态放大出发，提出视觉表征、学习、噪声与连接拓扑的可检验问题及真实数据路线。"><title>视觉表征、E/I反馈与状态切换：研究问题</title><style>' + css + '</style></head><body><button id="tt" aria-label="切换明暗主题">◐</button><div class="wrap"><nav class="toc"><div class="brand">定量生物学 · 下一步问什么</div><ol>' + ''.join(toc) + '</ol></nav><main>' + body + '</main></div><script>document.getElementById("tt").addEventListener("click",()=>{const r=document.documentElement;const dark=r.dataset.theme?r.dataset.theme==="dark":matchMedia("(prefers-color-scheme:dark)").matches;r.dataset.theme=dark?"light":"dark"});</script></body></html>'
    (ROOT / 'index.html').write_text(page, encoding='utf-8')
    print('Built research proposal:', len(equations), 'equations;', len(toc), 'sections')


if __name__ == '__main__':
    main()
