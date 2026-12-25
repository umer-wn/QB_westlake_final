# 工作记忆中的神经群体动力学

**[从这里开始 · 项目计划与实验进度](experiments/pfc_dynamics/README.md)**

一个位置只亮了 50 毫秒，猴子在一秒多以后还能准确指出它。我们从前额叶脉冲记录出发，先检验哪段活动携带位置信息，再检验用早期状态能否预测晚期表征。只有通过预测对照的模型才用于解释放大与维持。

| 想解决的问题 | 去哪里 |
|---|---|
| 怎么理解实验、公式和判断标准 | [主计划](experiments/pfc_dynamics/README.md) |
| 方框消失一秒后还能猜出位置吗 | [实验 1 · 25 场猴前额叶记录的解码与预测](experiments/pfc_dynamics/01_delay/README.md) |
| 不同初态怎样影响趋化？ | [五种起点与动画](experiments/worm_starts/README.md) |
| 能否对应游走与驻留？ | [行为读出检验](experiments/worm_roam/README.md) |
| 切换需要多强的刺激？ | [脉冲实验与动画](experiments/worm_control/README.md) |
| 哪些神经元能切换状态？ | [左右特征向量与 AVB](experiments/worm_gate/README.md) |
| AIA 能切换吸引子吗？ | [Ji 回路对照](experiments/worm_switch/README.md) |
| EI 能否产生相似吸引子？ | [实验](experiments/worm_compare/README.md) · [快慢模式](experiments/worm_compare/modes.gif) · [网络导航](experiments/worm_compare/navigation.gif) |
| 哪些模式影响网络控制的转向？ | [删模与闭环](experiments/worm_feedback/README.md) · [图](experiments/worm_feedback/results.png) |
| 加噪后能否返回稳态？急转时机有什么作用？ | [全维扰动与闭环趋化](experiments/worm_loop/README.md) · [动图](experiments/worm_loop/navigation.gif) |
| 从脉冲能否估计转移矩阵？ | [实验 3 · 全网与 ASER 动力学](experiments/worm_dynamics/README.md) · [谱与预测](experiments/worm_dynamics/dynamics.png) |
| 谱方向能否保持输入？ | [方向检验与 ASER 脉冲](experiments/worm_probe/README.md) · [结果图](experiments/worm_probe/probe.png) |
| 主特征向量指向哪些细胞？ | [稳定性与 ASER 行为](experiments/worm_modes/README.md) · [结果图](experiments/worm_modes/modes.png) |
| 沿神经回路追踪一次扰动 | [线虫交互图谱](experiments/worm_trace/index.html) · [输入保留实验](experiments/worm_trace/README.md) |
| EI 列结构能在实测响应中找到吗 | [线虫光遗传实验与置换检验](experiments/worm_response/README.md) |
| 谱峰能预测记忆恢复吗 | [实验 1F · 真实低秩谱、EI 抗噪与动态谱](experiments/pfc_dynamics/01_function/README.md) |
| 逐帧换矩阵能传递记忆吗 | [实验 1E · 逐帧谱、Hopfield 与低秩结构](experiments/pfc_dynamics/01_time/README.md) |
| 转移矩阵能放大哪些方向 | [实验 1D · 10 与 20 维谱和增益](experiments/pfc_dynamics/01_modes/README.md) |
| 上一试次的记忆还能读出吗 | [实验 0 · 已发表解码结果复算](experiments/pfc_dynamics/00_previous_trial/README.md) |
| 原来的可视化和教学模型在哪里 | [离线导航](docs/index.html) · [用户原始笔记](notes/tbd.md) |

## 理论与模拟资料

运行 `python docs/progress/export.py` 可生成单文件演示版 `QBCS5003-offline.html`。图片、GIF 和谱图滑块均可离线使用。跳转其他实验页仍需项目目录。

### 谱、E/I 与联想记忆

| 目的 | 入口 |
|---|---|
| 理解自旋玻璃与神经系统的建模联系 | [五篇论文导读](docs/spin_spectrum/neural_models.html) |
| 从自旋玻璃理解圆律与生物网络 | [特征值谱汇报](docs/spin_spectrum/index.html) |
| 查看圆律与 E/I 参数扫描动画 | [八张谱动画与三参数交互扫描](experiments/spectrum_animations/index.html) |
| 从随机谱到记忆的进展报告 | [QBCS5003 · 21 页演示](<Biological motivation — QBCS5003 Progress.html>) |
| 写入多幅图后谱与记忆数能否对应 | [逐幅写入与回忆测试](experiments/hopfield_load/index.html) |
| 特征值怎样让受损图像恢复并保持 | [一颗心的两次修复](experiments/hopfield_picture/index.html) |
| 超出单位圆的特征值能预测图案记忆吗 | [Hopfield 回忆与同谱对照](experiments/hopfield_spectrum/index.html) |

### 视觉教学模型与早期选题

| 目的 | 入口 |
|---|---|
| 不同 E/I 参数下扰动会放大还是衰减 | [最大李雅普诺夫指数与 PCA 轨迹](experiments/visual_lyapunov/README.md) |
| 检验固定输出符号的群体调控作用 | [定向招募实验](experiments/ei_population_control/index.html) |
| 从图像像素到 V1 的 E/I 网络 | [交互讲解与文献](experiments/visual_pathway/index.html) |
| 理解光栅如何输入 E/I 模型 | [当前输入数据流](experiments/grating_animations/input-flow.png) |
| 观看光栅切换与 E 群体响应 | [方向切换 GIF](experiments/grating_animations/orientation-switch.gif) |
| 阅读三轮光栅实验图解 | [条纹消失之后](docs/grating_report/index.html) |
| 比较光栅切换与吸引子 | [光栅实验记录](experiments/grating_feedback/index.html) |
| 调节 E/I 数量和连接强度 | [交互模型](apps/ei_explorer.html) |
| 理解特征值、暂态放大、噪声和记忆 | [深入讲解](docs/deep_dive/neural-deep-dive.html) |
| 选择下一步定量生物学问题 | [视觉表征、学习与状态切换](docs/research_plan/index.html) |
| 运行最小实验 | `python experiments/spectrum_demo/run.py` |
| 运行四组完整实验 | `python experiments/dynamics_noise_memory/run.py` |
| 重建深入讲解报告 | `python docs/deep_dive/build_report.py` |
| 阅读最初三个候选选题 | [选题材料](docs/selected_topics/index.html) |
| 查看用户问题与笔记 | [研究笔记](notes/tbd.md) |

HTML 页面可直接离线打开。Python 依赖见 requirements.txt：`python -m pip install -r requirements.txt`。

## 目录

```text
experiments/
  pfc_dynamics/            当前主计划，编号子目录按实验保存代码、数据摘要与图
  spectrum_animations/     圆律、E/I 和平衡条件
  hopfield_*/              谱对照、单图恢复、多记忆容量
  visual_*/                视觉通路、局部稳定性与轨迹
  ei_population_control/   定向招募
  grating_*/               光栅教学模型及动画
  spectrum_demo/           最小随机矩阵和两群体实验，run.py 与输出图
  dynamics_noise_memory/   四组完整实验，run.py、results.json、figures/
  overview/               最初选题计算，含 D-SPIN 和 Bonsai 示意
apps/                     离线交互页面
docs/
  index.html              统一阅读导航
  deep_dive/              深入讲解、报告源和构建脚本
  selected_topics/        原始三个选题报告
  research_plan/          早期视觉选题及离线报告构建
  progress/               汇报图与单文件导出
  spin_spectrum/          自旋玻璃与谱的背景材料
  grating_report/         光栅模拟讲义
literature/               来源索引、获取脚本及本地全文
notes/                    用户笔记和未实施问题
validation/               验证脚本与记录，完整截图放 artifacts/
tools/                    通用文献和文档检查工具
archive/                  不完整的旧报告构建代码
vendor/                   本机依赖与缓存，不进入 Git
```

运行脚本时使用上面的入口。实验输出跟随各自实验目录，路径按脚本位置解析。

## 验证

```powershell
python validation/check_links.py
python tools/check.py docs/deep_dive/neural-deep-dive.html
python docs/research_plan/build.py
python tools/check.py docs/research_plan/index.html
node validation/check_explorer.cjs
node validation/check_deep_dive.cjs
node validation/check_selected_reports.cjs
```

浏览器检查使用本机 Chrome 和 Playwright，脚本开头保留当前机器的安装路径。截图及完整轨迹在 validation/artifacts，简洁结果在 validation/records。浏览器启动受系统权限限制时，应记录未完成的检查。

## 文献和旧构建

`python literature/fetch_sources.py` 将文献下载到 literature。全文不进入 Git，来源索引与获取脚本进入版本管理。离线页面和实验可以直接使用；重建深入报告时需要已归档的全文来核验来源哈希。

最初三题的旧构建程序已放到 archive。原有 template.html 和部分报告源缺失，因此目前不能完整重建旧三题报告；保留现成 HTML 供阅读。

## 版本管理

**每次完成一个修改批次，相关检查后立即提交。** 具体约定见 [AGENTS.md](AGENTS.md)。本地 main 分支，v0.1.0 为整理前基线。

```powershell
git status
git diff
git add <本次修改的文件>
git commit -m "说明实际修改结果"
git log --oneline --decorate
```

远程 `origin` 对应 [QB_westlake_final](https://github.com/umer-wn/QB_westlake_final)，主分支为 `main`。从仓库其他副本核对远端提交可运行 `git ls-remote origin refs/heads/main`，并与本地 `git rev-parse HEAD` 比较。
