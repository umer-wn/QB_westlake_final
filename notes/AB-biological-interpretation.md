# A/B 稳态的生物学解释｜英文报告中文讲解提纲

## 讲解顺序

原 P16–20 从特征向量讲到稳定活动模式，最后说明 19 个咽部神经元贡献了两个状态平方差的 83.2%。在这里追问「活动变化最大的细胞，也最容易推动网络切换吗？」新增 P21–25 回答这个问题，再接原盐趋化演示与总结（现 P26–28）。

建议用 4 分钟。时间紧时保留 P21、P22、P24，将 P23 的等强度对照和 P25 的生物学假设各用一句话讲出。

**统一口径**　A、B 是由秀丽隐杆线虫功能响应矩阵构建的模型中的两个稳定不动点。零输入下 tanh 为奇函数，所以另有 −A、−B。v₁、v₂ 是特征向量。神经活动正负是模型坐标的符号，不能把负值直接解释成光抑制。输入没有光强标定，步数没有换算成秒。数据来源为 [Randi et al., Nature (2023)](https://doi.org/10.1038/s41586-023-06683-4)。下列切换率和排名均来自项目计算。

## P21　Which cells can switch the network?

**从观察转向干预。** 原 P18 的随机位移会恢复。这里在传播前把一个细胞固定到 +1 或 −1，维持 20 步，释放 100 步。四个初态 × 178 个细胞 × 两个符号，共 1,424 次。以离目标的全维欧氏距离小于 10⁻⁶ 判定切换。

- 先看右图。M3L、M3R、I3、I2R 分别单独钳负能实现 A → B，钳正能实现 B → A。MI、I4、M1 在这两个起点中只实现 B → A。另有四个细胞钳负可使 B → −A。箭头连接起点和终点。
- 再看左图。前四个双向细胞正好排在第一左特征向量绝对分量的前四名。若 ℓᵀF = λℓᵀ，单细胞扰动 δeᵢ 投到这一方向的量是 δℓᵢ。右向量显示模式形状，左向量帮助选输入位置。
- 限制：在 19 个咽部细胞内，B → A 成功者排在失败者前面的配对比例，左向量为 97.6%，右向量为 58.3%。这是同一网络的事后排序。固定点处应看局部雅可比；把泄漏更新步长改到 0.1 后，NSML 也能切换。

图与数据：[modes.png](../experiments/worm_gate/modes.png) · [排名](../experiments/worm_gate/cells.csv) · [事件](../experiments/worm_gate/events.csv)。[Avery, J. Exp. Biol. (1993)](https://pubmed.ncbi.nlm.nih.gov/8440973/) 支持 M3 参与咽肌舒张时序。该论文没有验证 A/B 双向切换。

## P22　Can a brief pulse switch the state?

**四步之后撤掉输入，轨迹还会继续走向 A 吗？** 改用 x(t+1) = tanh(Fx(t) + u(t))。先指动画右侧，灰带为刺激。I2L、I2R、M1 每个细胞输入 1.25 时回到 B，输入 1.75 时到达 A。投影只用于展示，分类仍用全部 178 维。撤去脉冲后，矩阵和固定点位置不变。

再指左、中图。15 组靶点 × 2 个方向 × 11 种时长 × 32 档强度，共 10,560 个条件。这个三元组持续四步时，扫描中首次成功的幅度绝对值为 B → A 的 1.50、A → B 的 1.875。灰色表示扫描范围内未成功。1.75 是扫描后选取的演示条件。

[动画](../experiments/worm_control/switch.gif) · [参数扫描](../experiments/worm_control/grid.csv) · [轨迹](../experiments/worm_control/trace.csv)。[Bhatla et al., Curr. Biol. (2015)](https://pubmed.ncbi.nlm.nih.gov/26212880/) 与 [Sando et al., eLife (2021)](https://elifesciences.org/articles/59341) 研究咽部节律抑制、吐出行为和 M1 的作用。它们为选择这些细胞提供背景，没有给出本模型的阈值。

## P23　Does switching require all three cells?

**分开讲输入总量与细胞组合。**

1. 在 19 个咽部细胞中穷举 969 个三元组。每个细胞输入 1.75、持续四步，347 组能使 B → A。若改成钳至 +1 两步则是 141 组。两种协议不可直接比优劣。
2. 固定每个细胞 1.75，示例三元组删掉任一个都失败。改为固定每步输入二范数后，I2R 与 M1 各约 2.143 就可成功。不能据此认定三者缺一不可。
3. 仅在四步刺激中给每个坐标加入独立高斯噪声，σ = 0.15。三元组成功 200/200，纯噪声 0/200，刺激期间把双侧 NSM 保持在 B 值时成功 174/200。无噪声时保持 NSM 仍成功。这里测试的是短期约束，未测试长期阻断。

[三元组](../experiments/worm_control/trios175.csv) · [等范数](../experiments/worm_control/matched.csv) · [噪声](../experiments/worm_control/noise.csv) · [协议](../experiments/worm_control/controls.csv)。[Rhoades et al., Cell (2019)](https://doi.org/10.1016/j.cell.2018.11.023) 支持 NSM 感知摄食相关信号并调节觅食行为。此处的控制实验由本项目设计。

## P24　Do A and B match roaming and dwelling?

**先找能推翻行为命名的独立证据。** [Ji et al., eLife (2021), Fig. 2G](https://elifesciences.org/articles/62889) 报告激活 NSM 后 AVB、AIY、RIB 的活动降低。模型中双侧 NSM 钳正能使 B → A，但刺激末 AVBR 略升 0.0075，方向没有复现。图中曲线为到各终点的距离，AVBR 数字来自另一次细胞读出。

功能图谱中左右 NSM 到左右 AVB 的四对都缺测。AVBL 无保留输入，AVBR 仅保留 AWCON。缺测不能解释为没有连接。

**AIA 对照可留在问答。** AIA 没有可用的功能输出列。借助 [Witvliet et al., Nature (2021)](https://doi.org/10.1038/s41586-021-03778-8) 的成虫结构数据构建假设输入。A、B 均未切换。强 C+G 输入可使 −B → A，但换靶后 289/300 也能做到；−A → B 的对应数为 127/300。因此无法认定 AIA 特异性。

[轨迹图](../experiments/worm_switch/switch.png) · [缺测](../experiments/worm_switch/coverage.csv) · [换靶](../experiments/worm_switch/permutation.csv) · [实验记录](../experiments/worm_switch/README.md)。

## P25　Could the states track feeding dynamics?

**提出可检验的解释。** 左图为沿 B → A 的投影，右图为同一次模拟中的双侧 NSM 均值。两者同时分离，NSM 本身也在状态向量中，所以这不是独立验证。

- [Lee et al., Nat. Commun. (2017)](https://doi.org/10.1038/ncomms14221) 支持按泵动爆发与停顿分析摄食。[Rhoades et al., Cell (2019)](https://pubmed.ncbi.nlm.nih.gov/30580965/) 支持监测 NSM。[Avery (1993)](https://pubmed.ncbi.nlm.nih.gov/8440973/) 支持关注 M3 的时序作用。
- [Sando et al. (2021)](https://elifesciences.org/articles/59341) 提醒我们咽部活动也可能涉及防御性吐出。因此还不能把 A、B 直接叫作进食和停止进食。
- 下一步建议：同步记录神经活动、咽泵和运动速度，在独立个体上比较 A/B 差异分量对泵动段和运动段的预测力。此项尚未实施。

**转回原 P21–22（现 P26–27）。** 两种初态在外部指定的两种盐浓度目标下都可参与导航。趋化演示回答的是运动读出问题，不能为 A、B 指派盐偏好。参见 [Luo et al., Neuron (2014)](https://pubmed.ncbi.nlm.nih.gov/24908490/) 与 [五种初态对照](../experiments/worm_starts/results.csv)。

**P28 收束。** 谱方向可以帮助寻找稳定活动模式和候选干预细胞。为这些模式赋予行为意义，还需要独立的神经和行为记录。
