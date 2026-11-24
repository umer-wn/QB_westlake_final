# 定量生物学选题与神经网络实验

本仓库保存 reports 目录中的代码、计算结果、图形和可离线阅读的报告。

## 阅读与实验入口

- `index.html`：最初的 5 / 8 / 10 选题比较。
- `topic8_demo.py`：简单随机矩阵谱与两群体暂态放大实验。
- `topic8_interactive.html`：调整 E/I 规模、连接强度和权重缩放方式。
- `deep_dive/neural-deep-dive.html`：雅可比、矩阵指数、谱半径、噪声与吸引子记忆的完整讲解。
- `deep_dive/experiments.py`：完整讲解中的四组实验。
- `deep_dive/report_source.md` 与 `deep_dive/build_report.py`：完整讲解的源稿和构建器。
- `tbd.md`：研究问题笔记。

## 运行

在本仓库目录安装依赖并运行实验。

```powershell
python -m pip install -r requirements.txt
python topic8_demo.py
python deep_dive/experiments.py
```

上述实验使用合成数据和教学参数。模型条件、验证范围、随机种子和输出见代码及对应报告。

## 归档与构建条件

已生成的 HTML 报告可直接离线阅读。代码、生成图和结果 JSON 都纳入版本管理，修改实验后应一起检查并提交相应输出。

下载的论文全文保留在本地 literature 目录，Git 保存其索引、来源记录和获取脚本。论文内容及原文渲染页、浏览器截图、交互验证的完整轨迹快照、Python 缓存、deep_dive/build_tools 中的第三方包不纳入提交。

`deep_dive/build_report.py` 构建时还需要来源索引中列出的本地全文文件，用于核对校验值。当前保留的早期 `build_reports.py` 依赖部分已不在目录中的源文件，例如 template.html，因此初始版本保存现有可阅读输出，并未声明早期三份报告可以从当前源文件全部重建。

## 本地版本管理

初始基线使用 main 分支和 v0.1.0 标签。Git 使用本机已有的提交身份。后续可先检查差异，再提交有意义的一组修改。

```powershell
git status
git diff
git add <修改的文件>
git commit -m "描述本次变更"
git log --oneline --decorate
```

依赖列表列出运行所需包，未锁定精确版本。仓库目前用于本地历史管理，远程仓库地址由后续需要决定。
