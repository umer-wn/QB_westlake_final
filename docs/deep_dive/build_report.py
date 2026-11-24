"""Build an offline tutorial with native MathML and embedded generated figures."""
from pathlib import Path
import hashlib
import html
import json
import re
import sys
import markdown

ROOT=Path(__file__).resolve().parent
PROJECT=ROOT.parents[1]
FIGURES=PROJECT/'experiments'/'dynamics_noise_memory'/'figures'
sys.path.insert(0,str(PROJECT/'vendor'/'build_tools'))
from latex2mathml.converter import convert

REFERENCES={
 'rajan':('Rajan K, Abbott LF. Eigenvalue Spectra of Random Matrices for Neural Networks. PRL 97, 188104, 2006. 原文式(8–10)及第4页。','https://doi.org/10.1103/PhysRevLett.97.188104','rajan-abbott-2006.pdf'),
 'murphy':('Murphy BK, Miller KD. Balanced amplification: a new mechanism of selective amplification of neural activity patterns. Neuron 61, 635–648, 2009.','https://doi.org/10.1016/j.neuron.2009.02.005','murphy-miller-2009.txt'),
 'hennequin':('Hennequin G, Vogels TP, Gerstner W. Nonnormal amplification in random balanced neuronal networks. arXiv:1204.2945, 2012. 本文核对该预印本全文。','https://arxiv.org/abs/1204.2945','hennequin-2012.pdf'),
 'wang':('Wang XJ. Probabilistic Decision Making by Slow Reverberation in Cortical Circuits. Neuron 36, 955–968, 2002.','https://doi.org/10.1016/S0896-6273(02)01092-9','wang-2002.pdf'),
}
CAPTIONS={
 '01-transient-geometry':'相同动力学特征值下的范数、状态空间轨迹，以及不同生成元的对照。中图圆线是初始单位范数，箭头指向时间增加方向。',
 '02-spectral-radius':'每条件 6 个 400 节点网络，外半径统一为 0.8。左图按圆环面积归一化，避免把圆环内点数误当成二维密度。中图比较径向累积分布，右图标出主体外边界和近似中心尺度。',
 '03-noise':'同一稳定 E/I 系统中，等输入噪声功率的三种空间关联产生不同波动。左图是稳态初始化的随机轨迹，中图是精确总方差，右图从零状态开始比较不同恢复率下的噪声积累。',
 '04-attractor-memory':'非线性 E/I 模型先由正脉冲选中正状态。刺激在时间 2 结束，噪声在时间 5 才引入。左图三条强噪声轨迹，中图 600 次试验的均值，右图时间 40 的分布。',
}

def inline_figure(name):
    svg=(FIGURES/(name+'.svg')).read_text(encoding='utf8')
    svg=svg[svg.index('<svg'):]
    svg=re.sub(r'\s(?:width|height)="[^\"]*pt"','',svg,count=2)
    svg=re.sub(r'\bid="([^\"]+)"',lambda m:f'id="{name}-{m[1]}"',svg)
    svg=re.sub(r'\b(xlink:href|href)="#([^\"]+)"',lambda m:f'{m[1]}="#{name}-{m[2]}"',svg)
    svg=re.sub(r'url\(#([^)]+)\)',lambda m:f'url(#{name}-{m[1]})',svg)
    svg=svg.replace('#ffffff','var(--bg2)').replace('#000000','var(--fg)')
    svg=re.sub(r'<g id="'+re.escape(name)+r'-text_(\d+)">',lambda m:f'<g id="{name}-text_{m[1]}" style="fill:var(--fg)">',svg)
    svg=svg.replace('<svg ',f'<svg role="img" aria-label="{CAPTIONS[name]}" ',1)
    return '<figure class="figbox"><div class="svgwrap">'+svg+'</div><figcaption>'+CAPTIONS[name]+'</figcaption></figure>'

def main():
    source=(ROOT/'report_source.md').read_text(encoding='utf8')
    reference_keys=list(dict.fromkeys(re.findall(r'\[C:(\w+)\]',source)))
    source=re.sub(r'\[C:(\w+)\]',lambda m:f'<sup class="c"><a href="#r-{m[1]}">{reference_keys.index(m[1])+1}</a></sup>',source)
    source=source.replace('</sup><sup class="c">','</sup><sup class="c">, ')
    math_blocks=[]
    def math_block(match):
        math_blocks.append('<div class="eq">'+convert(match[1].strip(),display='block')+'</div>')
        return f'\n\nMATHBLOCK{len(math_blocks)-1}END\n\n'
    source=re.sub(r'\$\$(.*?)\$\$',math_block,source,flags=re.S)
    source=re.sub(r'\[FIG:([\w-]+)\]',lambda m:f'\n\nFIGBLOCK{m[1]}END\n\n',source)
    refs='<h2 id="refs">原文与出处</h2><div class="refs"><ol>'
    for key in reference_keys:
        title,url,local=REFERENCES[key]
        refs+=f'<li id="r-{key}">{html.escape(title)} <a href="{url}">论文链接</a> <a href="../../literature/{local}">本地全文</a></li>'
    refs+='</ol></div>'
    source=source.replace('[REFS]',refs)
    body=markdown.markdown(source,extensions=['tables','fenced_code'])
    body=re.sub(r'<p>MATHBLOCK(\d+)END</p>',lambda m:math_blocks[int(m[1])],body)
    body=re.sub(r'<p>FIGBLOCK([\w-]+)END</p>',lambda m:inline_figure(m[1]),body)
    toc=[]
    def heading(match):
        identity='s'+str(len(toc)+1)
        toc.append(f'<li><a href="#{identity}">{match[1]}</a></li>')
        return f'<h2 id="{identity}">{match[1]}</h2>'
    body=re.sub(r'<h2>(.*?)</h2>',heading,body)
    template=(ROOT.parent/'selected_topics'/'08_神经网络随机矩阵_问题讲解与拓展.html').read_text(encoding='utf8')
    css=re.search(r'<style>(.*?)</style>',template,re.S)[1]
    css+='\n.svgwrap svg{min-width:820px}code{overflow-wrap:anywhere}.eq math{padding:3px}h1{line-height:1.5}\n'
    page='''<!doctype html><html lang="zh-CN"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>从实验理解特征值、谱半径、噪声与记忆</title><meta name="description" content="从数值实验出发，推导雅可比、矩阵指数、暂态放大与谱半径，并检验噪声和吸引子记忆。"><style>'''+css+'''</style></head><body><button id="tt" aria-label="切换明暗主题">◐</button><div class="wrap"><nav id="toc" class="toc"><div class="brand">定量生物学 · 实验与推导</div><ol>'''+''.join(toc)+'''<li><a href="#refs">原文与出处</a></li></ol></nav><main>'''+body+'''</main></div><script>document.getElementById('tt').addEventListener('click',()=>{const root=document.documentElement;const dark=root.dataset.theme?root.dataset.theme==='dark':matchMedia('(prefers-color-scheme:dark)').matches;root.dataset.theme=dark?'light':'dark'});</script></body></html>'''
    output=ROOT/'neural-deep-dive.html'
    output.write_text(page,encoding='utf8')
    print(f'{output}: {len(math_blocks)} display equations, {len(CAPTIONS)} figures')
    # Record the full-text evidence actually consulted and its checksum.
    index=['# 来源核对','', '核对日期 2026-11-24。原文共用上级 literature 归档。Rajan 第3、4页另行渲染目视核对。Wang 2002 本次获取，其余全文沿用现有归档。','']
    for key,(title,url,local) in REFERENCES.items():
        path=PROJECT/'literature'/local
        index += [f'- {title}',f'  - 来源 {url}',f'  - 文件 {local}',f'  - SHA-256 {hashlib.sha256(path.read_bytes()).hexdigest()}','']
    index += ['## 核对后限定','', '- 原论文 alpha 为方差比例，与两群体模型强度 a 分开。', '- 中心尺度是近似高密度范围，外半径是主体谱的大 N 边界。', '- 原始两群体模型一般不可对角化，直接用幂级数和 nilpotent 结构推导。', '- 记忆实验在时间5才加入噪声，以隔离编码与保留。', '- 真实场景由 V1 放大和猴视觉决策文献支持，当前参数为教学选择。']
    (PROJECT/'literature'/'deep-dive-sources.md').write_text('\n'.join(index),encoding='utf8')

if __name__=='__main__': main()
