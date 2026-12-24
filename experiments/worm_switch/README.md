# Ji 回路能解释模型状态切换吗？

[轨迹图](switch.png) · [覆盖](coverage.csv) · [细胞对](links.csv) · [AIA 假设测试](stim.csv) · [逐细胞干预](clamp.csv) · [换靶对照](permutation.csv)

![距四个有符号终点的距离](switch.png)

灰带为刺激，曲线降到零表示到达该终点。左图 B 出发，AIA 假设输入撤除后返回 B。中图同一输入从 −B 出发到 A。右图 B 出发双侧 NSM 钳制后到 A。[绘图数据](trajectories.csv)

## 方程与稳定性

固定[原网络](../worm_loop/README.md)的 178 个坐标，g=1。无刺激时原式 x'=tanh(Fx) 可写成 x'−x=−x+tanh(Fx)。令 f(x)=−x+tanh(Fx)，原式等价于对连续方程 dx/dt=f(x) 取步长 1 的显式欧拉更新。两者共享不动点，但离散局部矩阵 D F 与连续矩阵 −I+D F 的稳定条件不同，D=diag(1−x*²)。原式不应该再从 F 内减一次 I。离散映射的根和连续生成矩阵的根满足指数关系，仅限精确采样的线性流。欧拉更新对应 1+hλ。

原点 F 最大实根 1.411、1.307，A、B 处离散局部谱半径 0.591、0.677，因此两处连续系统也局部稳定。此处 A、B 是两组代表，−A、−B 为符号对称解。正向刺激会打破对称，四个起点单独测。F 为[实测传播图谱](https://www.nature.com/articles/s41586-023-06683-4)的平均响应阈值表，递推和 tanh 是额外假设。

## Ji 的直接对照

[Ji 等 Fig. 2G](https://elifesciences.org/articles/62889)刺激 NSM 后 AVB、AIY、RIB 活动降低。AIA 对行为的影响依赖当前状态和调节通路。模型中 AVBL 的 105 个有 q 的非自身输入均未过阈值，AVBR 的 92 个里只保留 AWCON，权重 0.17226。左右 NSM 到左右 AVB 的四项均缺测，不能据此推断无调节作用。AVBR 从 B 到 A 的变化可由 tanh(0.17226×AWCON) 完整解释。

将双侧 NSM 活动在每次传播前钳至 +1 共 20 步，B 转 A，刺激末 AVBR、AIYL、AIYR、RIBR 增量约 +0.0075、+0.0269、+0.0093、+0.0133。方向不符合 Ji。模型没有速度输出、食物输入或显式 5-HT/PDF 动力学。不能给 A、B 贴上觅食行为标签。

## AIA 缺失与替代测试

原图 AIAL、AIAR 作为刺激源均无有效非自身输出，缺少直接干预的基础。用 [Witvliet 成虫结构表 7、8](https://www.nature.com/articles/s41586-021-03778-8) 在可按名称匹配的节点中汇总双侧 AIA 到目标的化学计数 C、电连接计数 G。[计数](proxy.csv) 只提供候选位置。用 0、C、−C、G、C+G、G−C 和 100 份随机化学符号加 G 分别构造外源向量 b，非零时除以最大绝对值。没有补造 AIA 的状态或实测权重，尤其电连接仅代表位置，未模拟双向电流。

用 x←x+h[−x+tanh(Fx+αb)]，h 为 1 或 0.1，α 取 0.1、0.5、1、2、5，持续 1、5、20 个模型时间单位，撤除后至多 80 单位，距已知终点小于 10⁻⁶ 算命中。时间与幅度没有生理标定。所有模板从 A 或 B 出发均未转换。C+G 在 α=5、持续 20 时可使 −A 到 B、−B 到 A，但 h=1 换靶 300 次仍分别有 127 和 289 次达到同一终点。强刺激说明可达性，不能证明 AIA 特异性。

钳制对照对 178 个单细胞及 7 组细胞分别强制 ±1 持续 20 单位，释放后观察 100 单位。M3L、M3R、I2R、I3 单独钳负可从 A 到 B，钳正可从 B 到 A。钳负是数学操作，不能等同于光抑制。

## 生物学替代解释

* [摄食爆发和停顿](https://pubmed.ncbi.nlm.nih.gov/28145493/)与咽部载荷、NSM 和 M3 干预最相关。真实[消融 M3](https://pubmed.ncbi.nlm.nih.gov/8440973/)改变单次泵动时长，尚无本实验所需的双向稳定切换证据。下一项独立验证应同步测泵动、咽部活动与速度，比较两条方向对摄食段和运动段的留出预测。
* [前进与倒退的 AVA–AVB 研究](https://pmc.ncbi.nlm.nih.gov/articles/PMC11006214/)强调不同时间尺度和非对称调节。本图 AVB 输入不足。
* [AIA 电生理 Fig. 6](https://pmc.ncbi.nlm.nih.gov/articles/PMC6894930/)有单细胞平台电位，不能单凭它证明全网双稳态。
* [产卵回路](https://elifesciences.org/articles/21126)提供活动与静默间切换及光刺激、反馈干预证据。HSN 等关键单元不在当前 178 维子网中。

Python 3.12、NumPy、SciPy、h5py、Matplotlib，随机种子 581。使用同级 worm_trace、worm_loop 和 wormneuroatlas 0.0.7.3 的数据，运行 python experiments/worm_switch/switch.py /path/to/wormneuroatlas/data。
