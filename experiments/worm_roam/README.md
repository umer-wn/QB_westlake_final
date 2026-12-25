# A、B 是否重现驻留和游走的联合信号？

![干预时的读出](readout.png)

[原图谱](raw.csv) · [切换扫描](scan.csv) · [逐步变化](traces.csv) · [反向测试](reverse.csv)

沿用 [178 维模型](../worm_control/README.md)，F=origin_all/0.68，x'=tanh(Fx+u)，无新 E/I 约束、无噪声、无随机种子。正向从 B 激活，反向从 A 抑制，幅度 0.5、1、1.5、2、3、4，20 步后撤除，100 步后距目标小于 10⁻⁶ 为命中。无秒数标定。运行 python3 experiments/worm_roam/run.py /path/to/funatlas.h5，依赖 numpy scipy matplotlib h5py。

参考 [Ji 等 Fig.2G](https://elifesciences.org/articles/62889)，假定 A 对应驻留。图中每行末尾为释放后终点，颜色为刺激期间相对初始值的平均变化乘预期方向。左图期望 NSM 升、其余降，右图相反。绿色加号同向，棕色减号反向，点表示绝对值不超过 10⁻⁸。使用对称对数色标，符号不表示统计显著性。直接刺激的读出不能作为独立验证。未直接干预时 AVBL、RIBL 无区分能力，故未画。

幅度 2 时七个候选均使 B 到 A，前四个反向也成功。NSM 与四个游走读出同升同降，后者变化很小。反向对照从 A 激活 AIY、RIB、AVB 各对或全部，从 B 抑制相同组，48 次无预期转换，全部联合 −4 时 B 到 −A，其余返回原点位。

[Randi 图谱](https://www.nature.com/articles/s41586-023-06683-4) 野生型 7×2 对 NSM 中 7 对显著且均为正，运动相关 7×6 中 37 对有 q，0 对 q<0.05。图谱也是构造 F 的数据，不能作为独立动物验证。[急性抑制摄食研究](https://elifesciences.org/articles/88657) 不支持将任一咽部单细胞激活直接等效为摄食受阻。缺少运动、泵动和行为标签，不能给两个终点命名。
