# 文献索引

## 2026-11-25：E/I 视觉状态切换研究方案

新增来源及逐项 SHA-256、来源网址、阅读范围见 [research-plan-sources.json](research-plan-sources.json)。包括 Allen 官方 Visual Coding 与 optotagging 文档、用于区分项目的 Visual Behavior manifest、MICrONS 官方背景与 FAQ，以及 Vogels 2011 的机构仓储作者接受稿。接受稿题名与发表题名存在差异，正文身份和作者已核对。本轮重读 Murphy 2009 与 Wang 2002 的相关章节。

文档已归档，真实活动与连接表尚未下载或分析；没有据此认定存在生物 Hebb 学习、吸引子或无标度拓扑。候选会话筛选和接口访问要求仍需后续实施时核验。

以下保留最初报告的历史获取记录与日期。

获取与身份核验日期：2026-11-07。HTML 保留完整来源响应，TXT 为可检索提取文本。PDF 同时以 pypdf 提取文字。关键模型、方法、结果和限制已在写作前逐段核对。

## dspin-published
- 本地全文：[dspin-published.html](dspin-published.html)
- 来源：https://pmc.ncbi.nlm.nih.gov/articles/PMC13387596/
- SHA-256：83373162e3fa33acc0105e0de79e7a3fc8f2b81a6a38c31430402bada1113ca9
- 获取日期：2026-11-07
- 身份短语：D-SPIN constructs regulatory network models
- 用途与核对范围：Cell 正式版，DOI 10.1016/j.cell.2026.04.028；重点核对模型式(1)、方向推断、K562 分析、图7药物组合与研究限制。

## dspin-course-preprint
- 本地全文：[dspin-course-preprint.html](dspin-course-preprint.html)
- 来源：https://www.biorxiv.org/content/10.1101/2023.04.19.537364v4.full
- SHA-256：97ed74607bd2572fbf05ffd87a014b9f771b7a63fc715e95f9793db8154f883e
- 获取日期：2026-11-07
- 身份短语：D-SPIN
- 用途与核对范围：课程指定 bioRxiv v4，2024-06-04。DOI 10.1101/2023.04.19.537364；核对三状态、程序发现、学习规则与限制。

## bonsai
- 本地全文：[bonsai.html](bonsai.html)
- 来源：https://www.nature.com/articles/s41587-026-03220-2
- SHA-256：2c6c1bbe155c207478338565f6f53fadb777529469dc2fade04a5e7e8af04449
- 获取日期：2026-11-07
- 身份短语：Bonsai reconstructs tree representations
- 用途与核对范围：Nature Biotechnology 2026，DOI 10.1038/s41587-026-03220-2；核对扩散假设、方法式(2–4)、根选择、NK细胞证据和讨论。

## rajan-abbott-2006
- 本地全文：[rajan-abbott-2006.pdf](rajan-abbott-2006.pdf)
- 来源：https://columbia.edu/cu/neurotheory/Larry/RajanPRL06.pdf
- SHA-256：ccadcd8afee4c5cb95a11c10fbd1cf8855118d74b981be6d5c2fbfa3f487073e
- 获取日期：2026-11-07
- 身份短语：Eigenvalue Spectra of Random Matrices
- 用途与核对范围：PRL 97, 188104；作者机构公开PDF，4页。核对式(1–2)、图1–2、谱半径和条件。旧PDF公式文字提取存在字体编码问题，关键公式同时核对版面与原文公式。

## bonsai-SI
- 本地全文：[bonsai-SI.pdf](bonsai-SI.pdf)
- 来源：https://static-content.springer.com/esm/art%3A10.1038%2Fs41587-026-03220-2/MediaObjects/41587_2026_3220_MOESM1_ESM.pdf
- SHA-256：fee44537629d238a0b22268b3c2759f2cf85004a094d78b8f6aa9185ce681771
- 获取日期：2026-11-07
- 身份短语：Bonsai
- 用途与核对范围：核对图S13中的平方距离语义，及扩散模型、树似然与布局说明。

## murphy-miller-2009
- 本地全文：[murphy-miller-2009.html](murphy-miller-2009.html)
- 来源：https://pmc.ncbi.nlm.nih.gov/articles/PMC2667957/
- SHA-256：205ef4aac111bd9eab2d4b425f5a9cc69686ca962d183de46a23dd6fa6d3eae6
- 获取日期：2026-11-07
- 身份短语：Balanced amplification
- 用途与核对范围：Neuron 61, 635–648；DOI 10.1016/j.neuron.2009.02.005。核对非正规放大与两群体解释。

## hennequin-2012
- 本地全文：[hennequin-2012.pdf](hennequin-2012.pdf)
- 来源：https://arxiv.org/pdf/1204.2945
- SHA-256：e6a23dfd1c207acc67c8be15b182bc0b7a3ef58e5c5972760e2ec3d34d605315
- 获取日期：2026-11-07
- 身份短语：amplification
- 用途与核对范围：Hennequin, Vogels, Gerstner；arXiv:1204.2945。核对摘要、线性随机动力学式(1)、随机平衡网络放大与结构的权衡。

## 阅读后作出的限定

- D-SPIN 的无向联合分布与额外方向推断分开讲解，不把稳态分布拟合当作动力学复现。
- 2006 年论文的均值不影响谱结论保留总体平衡与逐行约束条件；拓展讨论有限时间增益。
- Bonsai 补充图 S13 采用平方欧氏距离与路径分支和比较。根位置不由似然决定，发育方向需要额外信息。
- 所有教学模拟均单独标注，未运行完整 DSPIN 或 Bonsai 软件。
