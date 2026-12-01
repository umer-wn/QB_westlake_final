"""Draw the input representation used by the grating-switch experiment."""
import math
import os
from pathlib import Path
from PIL import Image, ImageDraw, ImageFont

font_path = os.environ.get("GRATING_FONT", "/System/Library/Fonts/STHeiti Light.ttc")
image = Image.new("RGB", (1480, 710), "white")
draw = ImageDraw.Draw(image)
ink = "#33474c"
accent = "#517780"


def label(x, y, text, size=27, color=ink):
    draw.text((x, y), text, font=ImageFont.truetype(font_path, size), fill=color)


def arrow(x, y, end):
    draw.line((x, y, end, y), fill=accent, width=3)
    draw.polygon([(end, y), (end-12, y-6), (end-12, y+6)], fill=accent)


label(56, 33, "光栅切换实验的输入数据流", 44)
label(56, 105, "条纹显示给观众看。程序从预设方向 θ 开始计算，两群体模型每次接收一个数 u。", 28)
for x, title in [(56, "条纹示意"), (344, "预设方向"), (642, "编码为输入"), (1070, "送入 E 群体")]:
    label(x, 199, title, 30, accent)
for y, angle, value, period in [(295, 0, "+0.65", "0 ≤ t < 8"), (427, 90, "−0.65", "8 ≤ t ≤ 24")]:
    for k in range(90):
        shade = round(185 + 62*math.cos(2*math.pi*k/19))
        xy = (56+k, y, 56+k, y+89) if angle == 0 else (56, y+k, 145, y+k)
        draw.line(xy, fill=(shade,)*3)
    label(158, y+29, period, 24)
    label(344, y+23, f"θ = {angle}°", 35)
    arrow(503, y+49, 597)
    label(642, y+23, f"u = {value}", 35)
    arrow(896, y+49, 1024)
    label(1070, y+23, f"2.4E − gI {value[0]} 0.65", 32)
label(642, 247, "u = 0.65 cos(2θ)", 25)
label(1070, 247, "tanh 的输入", 25)
draw.line((56, 555, 1424, 555), fill="#cad3d3", width=2)
label(56, 581, "群体反馈", 29, accent)
label(234, 581, "E 驱动 I，I 通过 −gI 反馈到 E。E 的正负表示偏向 0° 或 90°。", 28)
label(56, 645, "模型范围", 29, accent)
label(234, 645, "本实验更新 E、I 两个群体变量。项目中的随机连接矩阵 W 用于另一组谱实验。", 27)
image.save(Path(__file__).with_name("input-flow.png"))
