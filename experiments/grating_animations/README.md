# 光栅方向切换

[播放 GIF](orientation-switch.gif)。左侧显示光栅方向，右侧 E 为 0° 与 90° 通道的有符号偏好。三个抑制增益共用同一刺激。竖虚线标出输入切换，零线上的点标出切换后首次采样到 E < 0 的时刻。

本图复现合成两群体模型。初始 E = I = 0，dE/dt = −E + tanh(2.4E − gI + u)，dI/dt = 2[−I + tanh(E)]。模型时间 0 至 8 施加 u = +0.65，随后至 24 施加 u = −0.65。两者分别对应 0° 和 90° 的刺激。g 取 0、1、1.8。显示用条纹为输入示意。

运行 `python experiments/grating_animations/switch.py`，依赖 Pillow。默认使用 macOS 华文黑体，可通过 GRATING_FONT 指定其他中文字体文件。确定性 RK4 步长 0.02，无随机种子。生成前对照原实验 results.json 校验切换前、结束时的 E 和变号延迟。

[光栅输入数据流图](input-flow.png) 展示预设方向如何变成 E 群体的外部输入。运行 `python experiments/grating_animations/input_flow.py` 可重建图。
