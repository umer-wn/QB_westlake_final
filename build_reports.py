"""Build three offline tutorial reports from Markdown + native MathML + inline SVG.
Run after analysis.py: python reports/build_reports.py
"""
from pathlib import Path
import re,json,html,hashlib
import markdown

ROOT=Path(__file__).resolve().parent
R=json.loads((ROOT/'results.json').read_text(encoding='utf-8'))
T=(ROOT/'template.html').read_text(encoding='utf-8')
CSS=re.search(r'<style>(.*?)</style>',T,re.S).group(1)
CSS+='''
body{font-family:"Noto Serif CJK SC","Source Han Serif SC","Microsoft YaHei",serif;line-height:1.95}
main{padding-top:2.6rem;min-width:0} h1{font-size:2.1rem;line-height:1.4;letter-spacing:0}
h2{font-size:1.16rem;line-height:1.65;text-transform:none;letter-spacing:0;margin-top:2.8rem}
.byline,.sub,.toc,figcaption{font-family:"Microsoft YaHei",system-ui,sans-serif}
p{overflow-wrap:anywhere} math{font-family:"Cambria Math","STIX Two Math",serif;font-size:1.06em;overflow-wrap:normal}
.eq{overflow-x:auto;padding:1.1rem .7rem;border-radius:8px;background:var(--bg2);border:1px solid var(--rule);margin:1.3rem 0}
.eq math{min-width:max-content;margin:auto;font-size:1.06em}.eq .tag{display:none}
.crosslinks{font-family:var(--sans);font-size:.82rem;margin:1rem 0 1.5rem;line-height:1.8}
.figbox svg{color:var(--fg)}.svgwrap svg{min-width:760px}.figbox{padding:.8rem}
.refs{overflow-wrap:anywhere}.toc .brand{letter-spacing:.05em}.toc a{line-height:1.65}
@media(max-width:650px){body{font-size:17px}.wrap{padding:0 1rem}nav.toc{position:static;max-height:none;padding:1rem 0}main{padding-top:.5rem}h1{font-size:1.65rem}.eq math{font-size:1em}.figbox{margin-left:0;margin-right:0}.svgwrap svg{min-width:760px}}
@media print{body{font-size:11pt;background:white;color:black}.wrap{max-width:none}.crosslinks{display:none}.eq{break-inside:avoid}h2{break-after:avoid}.svgwrap{overflow:visible}.svgwrap svg{min-width:0}}
'''

def row(*xs): return '<mrow>'+''.join(xs)+'</mrow>'
def mi(x): return '<mi>'+x+'</mi>'
def mn(x): return '<mn>'+str(x)+'</mn>'
def mo(x): return '<mo'+(' stretchy="false"' if x in ['(',')','{','}'] else '')+'>'+x+'</mo>'
def sub(x,y): return '<msub>'+x+row(y)+'</msub>'
def sup(x,y): return '<msup>'+x+row(y)+'</msup>'
def frac(x,y): return '<mfrac>'+row(x)+row(y)+'</mfrac>'
def sqrt(x): return '<msqrt>'+x+'</msqrt>'
def fn(x,y): return mi(x)+mo('(')+y+mo(')')
def txt(x): return '<mtext>'+x+'</mtext>'
def norm(x): return mo('‖')+x+mo('‖')
def avg(x,where): return sub(row(mo('⟨')+x+mo('⟩')),txt(where))
def summ(under,body): return '<munder>'+mo('∑')+row(under)+'</munder>'+body
def integral(body): return mo('∫')+body
def prod(under,body): return '<munder>'+mo('∏')+row(under)+'</munder>'+body
def matrix(rows):
 return '<mo stretchy="true">(</mo><mtable>'+''.join('<mtr>'+''.join('<mtd>'+x+'</mtd>' for x in rr)+'</mtr>' for rr in rows)+'</mtable><mo stretchy="true">)</mo>'
def math(x,display=False): return '<math xmlns="http://www.w3.org/1998/Math/MathML"'+(' display="block"' if display else '')+'>'+row(x)+'</math>'

V={k:mi(k) for k in ['J','s','n','Z','x','j','i','g','f','u','N','a','b','t']}
V.update({'h':sup(mi('h'),mo('(')+mi('n')+mo(')')),'tau':mi('τ'),'lambda':mi('λ'),
 'Wij':sub(mi('W'),mi('i')+mi('j')),'muE':sub(mi('μ'),mi('E')),'muI':sub(mi('μ'),mi('I')),
 'sigmaE':sub(mi('σ'),mi('E')),'sigmaI':sub(mi('σ'),mi('I')),
 'g2N':frac(sup(mi('g'),mn(2)),mi('N')),'xi':sub(mi('x'),mi('i')),'yi':sub(mi('y'),mi('i')),
 'vg':sub(mi('v'),mi('g'))})
s_i=sub(mi('s'),mi('i')); s_j=sub(mi('s'),mi('j')); J_ij=sub(mi('J'),mi('i')+mi('j'))
h_ni=sup(sub(mi('h'),mi('i')),mo('(')+mi('n')+mo(')'))
E=fn('E',mi('s')); P=fn('P',mi('s')+mo('|')+mi('n'))
energy=mo('−')+summ(mi('i')+mo('≤')+mi('j'),J_ij+s_i+s_j)+mo('−')+summ(mi('i'),h_ni+s_i)
EQ={
'spin-state':s_i+mo('∈')+mo('{')+mo('−')+mn(1)+mo(',')+mn(0)+mo(',')+mn(1)+mo('}'),
'spin-energy':sup(mi('E'),mo('(')+mi('n')+mo(')'))+mo('(')+mi('s')+mo(')')+mo('=')+energy,
'spin-prob':P+mo('=')+frac(sup(mi('e'),mo('−')+sup(mi('E'),mo('(')+mi('n')+mo(')'))+mo('(')+mi('s')+mo(')')),sup(mi('Z'),mo('(')+mi('n')+mo(')'))),
'spin-gradient':frac(mo('∂')+fn('log',mi('L')),mo('∂')+J_ij)+mo('∝')+avg(s_i+s_j,'data')+mo('−')+avg(s_i+s_j,'model'),
'neural-dynamics':mi('τ')+frac(mi('d')+mi('x'),mi('d')+mi('t'))+mo('=')+mo('−')+mi('x')+mo('+')+mi('W')+mi('x'),
'neural-mode':fn('c',mi('t'))+mo('=')+fn('c',mn(0))+sup(mi('e'),frac(row(mo('(')+mi('λ')+mo('−')+mn(1)+mo(')')+mi('t')),mi('τ'))),
'neural-balance':mi('f')+V['muE']+mo('+')+mo('(')+mn(1)+mo('−')+mi('f')+mo(')')+V['muI']+mo('=')+mn(0),
'neural-rowsum':mi('J')+mi('u')+mo('=')+mn(0)+mo(',')+sub(mi('u'),mi('i'))+mo('=')+mn(1),
'neural-radius':sup(mi('R'),mn(2))+mo('=')+mi('N')+mo('[')+mi('f')+sup(V['sigmaE'],mn(2))+mo('+')+mo('(')+mn(1)+mo('−')+mi('f')+mo(')')+sup(V['sigmaI'],mn(2))+mo(']'),
'neural-two':mi('W')+mo('=')+mi('a')+matrix([[mn(1),mo('−')+mn(1)],[mn(1),mo('−')+mn(1)]])+mo(',')+mi('A')+mo('=')+mi('W')+mo('−')+mi('I'),
'neural-solution':fn('x',mi('t'))+mo('=')+sup(mi('e'),mo('−')+mi('t'))+mo('(')+mi('I')+mo('+')+mi('t')+mi('W')+mo(')')+fn('x',mn(0)),
'neural-gain':fn('G',mi('t'))+mo('=')+fn('σ',sup(mi('e'),mi('A')+mi('t')))+txt(' 的最大奇异值'),
'bonsai-observation':sub(mi('y'),mi('g')+mi('i'))+mo('∼')+fn('𝒩',sub(mi('x'),mi('g')+mi('i'))+mo(',')+sup(sub(mi('σ'),mi('g')+mi('i')),mn(2))),
'bonsai-transition':sub(mi('x'),mi('g')+mi('i'))+mo('−')+sub(mi('x'),mi('g')+fn('parent',mi('i')))+mo('∼')+fn('𝒩',mn(0)+mo(',')+sub(mi('v'),mi('g'))+sub(mi('t'),mi('i'))),
'bonsai-likelihood':fn('P',mi('D')+mo('|')+mi('T')+mo(',')+mi('t'))+mo('=')+integral(prod(mi('i'),fn('P',sub(mi('y'),mi('i'))+mo('|')+sub(mi('x'),mi('i'))))+prod(mi('b'),fn('P',txt('分支变化')+mo('|')+sub(mi('t'),mi('b'))))+mi('d')+mi('X')),
'bonsai-orthogonal':sup(norm(mi('a')+mo('−')+mi('b')),mn(2))+mo('=')+sup(norm(mi('a')),mn(2))+mo('+')+sup(norm(mi('b')),mn(2))+mo('−')+mn(2)+mi('a')+mo('⋅')+mi('b'),
'bonsai-square':sub(mi('S'),mn(1))+mo('=')+mn(2)+mo(',')+sub(mi('S'),mn(2))+mo('=')+mn(4)+mo(',')+sub(mi('S'),mn(3))+mo('=')+mn(2),
}
# Singular gain uses the conventional indexed sigma notation.
EQ['neural-gain']=fn('G',mi('t'))+mo('=')+sub(mi('σ'),txt('max'))+mo('(')+sup(mi('e'),mi('A')+mi('t'))+mo(')')

REF={
'preprint':('Jiang J, Chen S, et al. D-SPIN constructs gene regulatory network models from multiplexed scRNA-seq data revealing organizing principles of cellular perturbation response. bioRxiv v4, 2024-06-04.', 'https://www.biorxiv.org/content/10.1101/2023.04.19.537364v4','dspin-course-preprint.txt'),
'published':('Jiang J, Chen S, et al. D-SPIN constructs regulatory network models from scRNA-seq revealing organizing principles of perturbation response. Cell 189, 4159–4184.e35, 2026. DOI: 10.1016/j.cell.2026.04.028.', 'https://doi.org/10.1016/j.cell.2026.04.028','dspin-published.txt'),
'rajan':('Rajan K, Abbott LF. Eigenvalue Spectra of Random Matrices for Neural Networks. Physical Review Letters 97, 188104, 2006. DOI: 10.1103/PhysRevLett.97.188104.', 'https://doi.org/10.1103/PhysRevLett.97.188104','rajan-abbott-2006.pdf'),
'murphy':('Murphy BK, Miller KD. Balanced amplification: a new mechanism of selective amplification of neural activity patterns. Neuron 61, 635–648, 2009. DOI: 10.1016/j.neuron.2009.02.005.', 'https://doi.org/10.1016/j.neuron.2009.02.005','murphy-miller-2009.txt'),
'hennequin':('Hennequin G, Vogels TP, Gerstner W. Nonnormal amplification in random balanced neuronal networks. arXiv:1204.2945, 2012. 本报告读取此预印本。', 'https://arxiv.org/abs/1204.2945','hennequin-2012.pdf'),
'bonsai':('de Groot DH, Morillo Leonardo SX, Pachkov M, van Nimwegen E. Bonsai reconstructs tree representations for distortion-free visualization and exploration of high-dimensional data. Nature Biotechnology, 2026. DOI: 10.1038/s41587-026-03220-2.', 'https://doi.org/10.1038/s41587-026-03220-2','bonsai.txt'),
'si':('de Groot DH, et al. Bonsai Supplementary Information. 尤其参见图 S13、扩散模型和似然推导。', 'https://static-content.springer.com/esm/art%3A10.1038%2Fs41587-026-03220-2/MediaObjects/41587_2026_3220_MOESM1_ESM.pdf','bonsai-SI.pdf'),
}
FIGCAP={
'dspin-shared-network':'左：生成网络。中：从模拟细胞学到的共享网络，红色为正耦合，蓝色为负耦合。右：在新条件中只校准输入时，同一网络与重连网络的分布误差。新条件提供了校准细胞，因此不是零样本预测。数据均为教学模拟。',
'neural-spectrum-transient':'上排：两类连接方差相同或不同的随机矩阵，红圆为理论主体边界，竖虚线为稳定边界。下排：两群体模型的响应范数与各群体活动偏离。不同强度具有相同的动力学特征值，却有不同的短时响应。上排高斯矩阵不严格保持逐突触符号，下排两群体模型保持列符号。',
'bonsai-dimension-boundary':'左：星形树对平方距离的相对均方根误差（误差向量范数除以真实平方距离向量范数）。实线增加独立维度，每个维度点重复 30 次，误差棒为标准差。虚线仅把同一二维数据嵌入更多坐标。右：正方形提供无法精确表示为加性树距离的四点反例。这是机制演示，没有运行 Bonsai。',
}
S=R['spin']; N=R['neural']; B=R['geometry']
RESULT={
'spin':f'<div class="box sim"><span class="lbl">本项目的教学计算</span><p>共享交互参数的均方根误差为 <b>{S["coupling_rmse"]:.4f}</b>。新条件保留原网络时，分布散度为 <b>{S["same_network_js_bits"]:.4f} bit</b>；翻转一条耦合后，散度为 <b>{S["rewired_network_js_bits"]:.4f} bit</b>。这是单个固定随机种子的演示，未估计置信区间。</p></div>',
'neural':f'<div class="box sim"><span class="lbl">本项目的教学计算</span><p>两群体例子中，连接强度取 3 时，指定单位初始扰动的活动范数峰值约为 <b>{N["a3_fixed_input_peak"]:.3f} 倍</b>。同一时间网格上，最大奇异值增益峰值约为 <b>{N["max_singular_gains_on_grid"][2]:.3f} 倍</b>，它还优化了输入方向。取零连接时没有超过初始范数的放大。所有情况最终都衰减。</p></div>',
'geometry':f'<div class="box sim"><span class="lbl">本项目的教学计算</span><p>独立随机方向从 2 维增至 1,000 维时，星形树近似的平均相对误差从 <b>{B["squared_distance_relative_rmse_mean_sd"][0][0]:.3f}</b> 降至 <b>{B["squared_distance_relative_rmse_mean_sd"][-1][0]:.3f}</b>。仅增加二维数据的嵌入坐标时，误差维持在 <b>{B["fixed_intrinsic_dimension_errors"][0]:.3f}</b>。该近似直接使用已知中心和半径，不是推断算法的性能基准。</p></div>',
}
JS='''<script>(function(){const root=document.documentElement;document.getElementById('tt').addEventListener('click',()=>{const dark=root.dataset.theme?root.dataset.theme==='dark':matchMedia('(prefers-color-scheme: dark)').matches;root.dataset.theme=dark?'light':'dark'});const links=[...document.querySelectorAll('#toc a[href^="#"]')];function spy(){let best=0;links.forEach((a,i)=>{const s=document.querySelector(a.getAttribute('href'));if(s&&s.getBoundingClientRect().top<150)best=i});links.forEach((a,i)=>a.classList.toggle('on',i===best))}window.addEventListener('scroll',spy,{passive:true});spy()})();</script>'''

def inline_svg(name):
 s=(ROOT/'figures'/(name+'.svg')).read_text(encoding='utf-8');s=s[s.index('<svg'):]
 s=re.sub(r'\s(width|height)="[^"]*pt"','',s,count=2)
 s=re.sub(r'\bid="([^"]+)"',lambda m:f'id="{name}-{m[1]}"',s)
 s=re.sub(r'\b(xlink:href|href)="#([^"]+)"',lambda m:f'{m[1]}="#{name}-{m[2]}"',s)
 s=re.sub(r'url\(#([^)]+)\)',lambda m:f'url(#{name}-{m[1]})',s)
 # Text paths otherwise inherit SVG's default black, which is unreadable in dark mode.
 def glyph_group(m):
  idx=int(m[1]);heat=name=='dspin-shared-network' and (9<=idx<=24 or 34<=idx<=49)
  return f'<g id="{name}-text_{idx}" style="fill: '+('#20201e' if heat else 'var(--fg)')+'">'
 s=re.sub(r'<g id="'+re.escape(name)+r'-text_(\d+)">',glyph_group,s)
 s=s.replace('#ffffff','var(--bg2)').replace('#000000','var(--fg)').replace('#877f77','var(--gray)')
 # Matplotlib text paths default to black via inheritance.
 s=s.replace('<svg ',f'<svg role="img" aria-label="{html.escape(FIGCAP[name])}" ',1)
 return s

FILES=[('dspin','05_DSPIN_问题讲解与拓展.html','5 · D-SPIN'),('neural','08_神经网络随机矩阵_问题讲解与拓展.html','8 · 神经网络随机矩阵'),('bonsai','10_Bonsai_问题讲解与拓展.html','10 · Bonsai')]
def page(title,subtitle,content,toc):
 cross=' · '.join(f'<a href="{fn}">{label}</a>' for _,fn,label in FILES)
 return f'''<!doctype html><html lang="zh-CN"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>{html.escape(title)}</title><meta name="description" content="{html.escape(subtitle)}"><style>{CSS}</style></head><body><button id="tt" aria-label="切换明暗主题" title="切换明暗主题">◐</button><div class="wrap"><nav class="toc" id="toc"><div class="brand">定量生物学 · 选题阅读</div><h2>阅读导航</h2><ol>{toc}</ol></nav><main><div class="crosslinks"><a href="index.html">三题比较</a> · {cross}</div>{content}</main></div>{JS}</body></html>'''

def build(slug,filename,label):
 src=(ROOT/(slug+'.md')).read_text(encoding='utf-8')
 title=src.splitlines()[0][2:]
 refs=list(dict.fromkeys(re.findall(r'\[C:([\w-]+)\]',src)))
 def cite(m):
  key=m[1];return f'<sup class="c"><a href="#r-{key}">{refs.index(key)+1}</a></sup>'
 src=re.sub(r'\[C:([\w-]+)\]',cite,src)
 src=src.replace('</sup><sup class="c">','</sup><sup class="c">, ')
 src=re.sub(r'\[M:([\w-]+)\]',lambda m:math(V[m[1]]),src)
 src=re.sub(r'\[EQ:([\w-]+)\]',lambda m:'<div class="eq">'+math(EQ[m[1]],True)+'</div>',src)
 src=re.sub(r'\[RESULT:(\w+)\]',lambda m:RESULT[m[1]],src)
 def fig(m):
  name=m[1];return f'<figure class="figbox"><div class="svgwrap">{inline_svg(name)}</div><figcaption><b>教学图 1。</b>{FIGCAP[name]}</figcaption></figure>'
 src=re.sub(r'\[FIG:([\w-]+)\]',fig,src)
 refhtml='<h2 id="refs">原文与延伸阅读</h2><div class="refs"><ol>'
 for key in refs:
  title_,url,file=REF[key]
  refhtml+=f'<li id="r-{key}">{html.escape(title_)} <a href="{url}">原文链接</a> <a class="pdf" href="literature/{file}">本地全文</a></li>'
 refhtml+='</ol><p>全文获取与核对日期：2026-11-07。文献身份、版本、来源与文件校验值记录于 <a href="literature/INDEX.md">文献索引</a>。讲解中的教学计算和拓展方案由本项目生成，原论文结果均在对应段落引用。</p></div>'
 src=src.replace('[REFS]',refhtml)
 body=markdown.markdown(src,extensions=['tables','fenced_code'])
 toc=[]
 def h2(m):
  i=len(toc)+1;sid=f's{i}';text_=m[1]
  toc.append(f'<li><a href="#{sid}">{text_}</a></li>');return f'<h2 id="{sid}">{text_}</h2>'
 body=re.sub(r'<h2>(.*?)</h2>',h2,body)
 toc.append('<li><a href="#refs">原文与延伸阅读</a></li>')
 body=body.replace('</h1>','</h1><p class="byline">中文科普报告 · 论文讲解、教学计算与研究展望 · 2026-11-07</p>',1)
 body=body.replace('<p>'+src.splitlines()[2],'<p>'+src.splitlines()[2],1)
 out=page(title,f'{label}：从问题、方法和证据出发，区分已有结论与可检验拓展。',body,''.join(toc))
 (ROOT/filename).write_text(out,encoding='utf-8')
 print(filename,len(out),'chars',len(refs),'references')

def index():
 content='''<h1>三个选题，三种理解复杂生命系统的方法</h1><p class="sub">从问题出发，读懂论文，再选一个能检验的拓展。</p><p class="byline">定量生物学 final project · 中文阅读入口 · 2026-11-07</p><p>三份报告分别讲解 D-SPIN、神经网络随机矩阵和 Bonsai。每份都包含生物背景、模型直觉、少量数学、论文证据、解释边界、一个已运行的教学计算和课程拓展路线。可先读各文的开头及最后两节，再决定深入哪题。</p>'''
 content+='<div class="tablewrap"><table><thead><tr><th>选题与报告</th><th>核心问题</th><th>推荐拓展</th><th>主要工作</th></tr></thead><tbody>'
 rows=[('5 · D-SPIN','从多种扰动的细胞快照，能否学习一套共享调控关系？','输入改变与调控关系重连能否区分？','概率模型、单细胞扰动、交叉验证'),('8 · 神经网络随机矩阵','只知道兴奋/抑制连接的统计规律，能否判断网络活动？','特征值相同的稳定网络，短时放大为何不同？','线性代数、动力系统、模拟'),('10 · Bonsai','怎样保存高维细胞之间的距离，并考虑测量噪声？','有效维度、基因相关和环状结构如何限制树表示？','高维几何、单细胞、方法评价')]
 for (_,fn,_),(label,q,extension,work) in zip(FILES,rows): content+=f'<tr><td><a href="{fn}">{label}</a></td><td>{q}</td><td>{extension}</td><td>{work}</td></tr>'
 content+='</tbody></table></div><div class="box key"><span class="lbl">选题建议</span><p>希望尽快形成解析解、图像和对照实验，可优先读 8。希望继续做单细胞方法与几何评价，可优先读 10。希望研究扰动后的调控解释和预测，可优先读 5。这里比较的是课程项目的组织难度，不是论文价值。</p></div><p>三组教学计算全部使用模拟数据：D-SPIN 的四程序精确概率模型、神经网络的随机矩阵与两群体模型、Bonsai 的星形树几何近似。它们帮助理解机制，不构成对原软件或真实生物结论的复现。</p><p>代码与运行方式见 <a href="README.md">项目说明</a>，结果见 <a href="results.json">计算结果</a>，来源见 <a href="literature/INDEX.md">文献索引</a>。每份 HTML 都内嵌图形、样式和数学，不需要联网即可阅读。</p>'
 (ROOT/'index.html').write_text(page('定量生物学：5 / 8 / 10 选题报告','三份问题导向的中文科普报告与拓展比较',content,''),encoding='utf-8')

def literature_index():
 records=json.loads((ROOT/'literature'/'retrieval.json').read_text(encoding='utf-8'))
 lines=['# 文献索引','', '获取与身份核验日期：2026-11-07。HTML 保留完整来源响应，TXT 为可检索提取文本。PDF 同时以 pypdf 提取文字。关键模型、方法、结果和限制已在写作前逐段核对。','']
 notes={'dspin-published':'Cell 正式版，DOI 10.1016/j.cell.2026.04.028；重点核对模型式(1)、方向推断、K562 分析、图7药物组合与研究限制。',
 'dspin-course-preprint':'课程指定 bioRxiv v4，2024-06-04。DOI 10.1101/2023.04.19.537364；核对三状态、程序发现、学习规则与限制。',
 'bonsai':'Nature Biotechnology 2026，DOI 10.1038/s41587-026-03220-2；核对扩散假设、方法式(2–4)、根选择、NK细胞证据和讨论。',
 'rajan-abbott-2006':'PRL 97, 188104；作者机构公开PDF，4页。核对式(1–2)、图1–2、谱半径和条件。旧PDF公式文字提取存在字体编码问题，关键公式同时核对版面与原文公式。',
 'bonsai-SI':'核对图S13中的平方距离语义，及扩散模型、树似然与布局说明。',
 'murphy-miller-2009':'Neuron 61, 635–648；DOI 10.1016/j.neuron.2009.02.005。核对非正规放大与两群体解释。',
 'hennequin-2012':'Hennequin, Vogels, Gerstner；arXiv:1204.2945。核对摘要、线性随机动力学式(1)、随机平衡网络放大与结构的权衡。'}
 for r in records:
  if 'error' in r: continue
  lines += [f'## {r["slug"]}',f'- 本地全文：[{r["file"]}]({r["file"]})',f'- 来源：{r["url"]}',f'- SHA-256：{r["sha256"]}',f'- 获取日期：{r["date"]}',f'- 身份短语：{r["verified_phrase"]}',f'- 用途与核对范围：{notes[r["slug"]]}','']
 lines += ['## 阅读后作出的限定','', '- D-SPIN 的无向联合分布与额外方向推断分开讲解，不把稳态分布拟合当作动力学复现。', '- 2006 年论文的均值不影响谱结论保留总体平衡与逐行约束条件；拓展讨论有限时间增益。', '- Bonsai 补充图 S13 采用平方欧氏距离与路径分支和比较。根位置不由似然决定，发育方向需要额外信息。', '- 所有教学模拟均单独标注，未运行完整 DSPIN 或 Bonsai 软件。','']
 (ROOT/'literature'/'INDEX.md').write_text('\n'.join(lines),encoding='utf-8')

if __name__=='__main__':
 for args in FILES: build(*args)
 index(); literature_index()
