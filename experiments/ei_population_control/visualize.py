"""Render the paired intervention and its 20-seed replication."""
import json
import os
from pathlib import Path
import subprocess

import numpy as np
from PIL import Image, ImageDraw, ImageFont

ROOT = Path(__file__).resolve().parent
FONT = os.environ.get("GRATING_FONT", "/System/Library/Fonts/STHeiti Light.ttc")
FONTS = {s: ImageFont.truetype(FONT, s) for s in (18, 22, 26, 34)}
INK, TEAL, RUST, RULE = "#31444b", "#507c80", "#a27960", "#d2dcda"


def label(draw, point, value, size=22, color=INK):
    draw.text(point, value, font=FONTS[size], fill=color)


def main():
    data = json.loads((ROOT / "results.json").read_text())
    traces = np.array(json.loads(subprocess.check_output(["node", ROOT / "traces.cjs"])))
    bound = np.ceil(abs(traces).max()*100)/100
    frames = []
    for step in range(0, 201, 2):
        image = Image.new("RGB", (1240, 620), "white")
        draw = ImageDraw.Draw(image)
        label(draw, (40, 20), "招募同样的 8 枚细胞，下游怎样变化？", 34)
        label(draw, (40, 77), "竖纹 · 种子 42　｜　基线与干预从相同静息状态开始，只给第 25–32 号额外输入 +0.05。", 22)
        label(draw, (40, 125), f"模型时间 {step*.05:4.1f} / 10", 22)
        draw.rectangle((290, 139, 1190, 145), fill=RULE)
        draw.rectangle((290, 139, 290+900*step/200, 145), fill=TEAL)
        for k, title in enumerate(["E/I · 被招募者输出均为抑制", "行内重排 · 被招募者输出符号混合"]):
            left = 45+605*k
            label(draw, (left, 195), title, 26)
            zero = 360
            draw.line((left, zero, left+540, zero), fill=INK)
            label(draw, (left, 235), f"+{bound:.2f}", 18)
            label(draw, (left, 449), f"−{bound:.2f}", 18)
            values = traces[k,step]
            for j,v in enumerate(values):
                x = left+47+20*j
                y = zero-v/bound*101
                draw.rectangle((x,min(y,zero),x+13,max(y,zero)), fill=TEAL if v<0 else RUST)
            label(draw, (left+48,473), "1",18)
            label(draw, (left+365,473), "目标细胞编号　24",18)
            label(draw, (left,524), f"平均变化 {values.mean():+.4f}　　下降 {sum(values < -1e-6)} / 24",22)
        label(draw, (45,577), "每根柱 = 同一细胞的干预活动 − 基线活动。向下表示活动降低；两图纵轴相同。",22)
        frames.append(image)
    for k, condition in enumerate(("EI","shuffled")):
        record = next(r for r in data["rows"] if (r["seed"],r["kind"],r["condition"])==(42,"vertical",condition))
        assert np.isclose(traces[k,-1].mean(),record["meanChange"])
        assert np.isclose(np.mean(traces[k,-1]<-1e-6),record["fractionSuppressed"])
    frames[0].save(ROOT/"recruitment.gif",save_all=True,append_images=frames[1:],
                   duration=[75]*(len(frames)-1)+[1800],loop=0)
    image = Image.new("RGB",(1240,580),"white")
    draw = ImageDraw.Draw(image)
    label(draw,(40,22),"更换连接样本后，群体效应还在吗？",34)
    label(draw,(40,84),"每条线连接同一种子的两种网络；每个点先平均 24 枚目标细胞，再平均竖纹和横纹。",22)
    rows=data["rows"]
    for seed in range(42,62):
        points=[]
        for x,condition in ((220,"EI"),(640,"shuffled")):
            delta=np.mean([r["meanChange"] for r in rows if r["seed"]==seed and r["condition"]==condition])
            points.append((x,265-8000*delta))
        draw.line(points,fill="#afbfbe",width=2)
        for (x,y),color in zip(points,(TEAL,RUST)):
            draw.ellipse((x-4,y-4,x+4,y+4),fill=color)
    for v in (-.02,-.01,0,.01):
        y=265-8000*v
        label(draw,(56,y-12),f"{v:+.2f}",18)
        draw.line((130,y,700,y),fill=RULE)
    label(draw,(170,475),"固定符号 E/I",22)
    label(draw,(570,475),"随机重排",22)
    label(draw,(754,182),"20 / 20 对",34,TEAL)
    label(draw,(754,235),"E/I 的平均活动变化更负",22)
    label(draw,(754,312),"目标细胞下降比例（跨试验平均）",22)
    for j,(condition,name) in enumerate((("EI","E/I"),("shuffled","随机重排"))):
        fraction=data["summary"][condition]["fractionSuppressed"]
        label(draw,(754,359+j*44),f"{name}　{fraction:.1%}",26)
    label(draw,(40,526),"纵轴为干预减基线的活动变化（模型单位）。数据来自合成网络。",22)
    image.save(ROOT/"paired.png")


if __name__ == "__main__":
    main()
