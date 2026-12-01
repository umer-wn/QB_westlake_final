"""Render the first grating experiment as an animated GIF."""
import json
import math
import os
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont

ROOT = Path(__file__).resolve().parent
RECORD = ROOT.parent / 'grating_feedback' / 'results.json'
COLORS = ['#71695c', '#5e8190', '#937788']
INK = '#35444a'
GRID = '#dae1e2'
FONT = os.environ.get('GRATING_FONT', '/System/Library/Fonts/STHeiti Light.ttc')


def simulate(gain):
    def rate(e, i, drive):
        return -e + math.tanh(2.4*e - gain*i + drive), 2*(-i + math.tanh(e))

    e = i = 0.
    values = [e]
    dt = 0.02
    for step in range(1200):
        drive = 0.65 if step < 400 else -0.65
        a, b = rate(e, i, drive)
        c, d = rate(e+dt*a/2, i+dt*b/2, drive)
        h, j = rate(e+dt*c/2, i+dt*d/2, drive)
        k, m = rate(e+dt*h, i+dt*j, drive)
        e += dt*(a+2*c+2*h+k)/6
        i += dt*(b+2*d+2*j+m)/6
        values.append(e)
    return values


def main():
    rows = json.loads(RECORD.read_text())
    traces = [simulate(row['gain']) for row in rows]
    for row, values in zip(rows, traces):
        delay = next((j/50 for j, v in enumerate(values[400:]) if v < 0), None)
        assert delay == row['first_negative_delay']
        assert abs(values[400]-row['e_before_switch']) < 1e-6
        assert abs(values[-1]-row['e_after_switch']) < 1e-6

    fonts = {n: ImageFont.truetype(FONT, n) for n in [18, 20, 23, 30]}
    frames = []
    for step in range(0, 1201, 10):
        im = Image.new('RGB', (1200, 570), 'white')
        draw = ImageDraw.Draw(im)

        def label(x, y, text, size=20, color=INK):
            draw.text((x, y), text, fill=color, font=fonts[size])

        def x(t):
            return 310 + t*35

        def y(e):
            return 296 - e*141

        t = step/50
        label(45, 26, '光栅切换后，方向偏好何时改变？', 30)
        label(46, 87, '模型时间', 18)
        draw.rectangle((149, 96, 1050, 101), fill=GRID)
        draw.rectangle((149, 96, 149+901*t/24, 101), fill='#749197')
        label(1070, 84, f'{t:04.1f} / 24', 18)
        label(50, 158, '当前刺激', 23)
        angle = 0 if step < 400 else 90
        for u in range(144):
            gray = round(185+62*math.cos(2*math.pi*u/26))
            shade = (gray, gray, gray)
            endpoints = (50+u, 207, 50+u, 350) if angle==0 else (50, 207+u, 193, 207+u)
            draw.line(endpoints, fill=shade)
        label(103, 366, f'{angle}°', 30)
        label(310, 117, 'E 群体方向偏好', 20)
        for level, caption in [(1,'偏向 0°'), (0,'无偏好'), (-1,'偏向 90°')]:
            draw.line((310,y(level),1150,y(level)), fill=GRID, width=2)
            label(213, y(level)-12, caption, 18)
        for tick in [0, 4, 8, 12, 16, 20, 24]:
            label(x(tick)-5, 451, str(tick), 18)
        for height in range(148,442,10):
            draw.line((x(8),height,x(8),height+5), fill='#998d77',width=2)
        label(x(8)+7, 118, '切换至 90°', 18)
        for idx, (row, values, color) in enumerate(zip(rows, traces, COLORS)):
            points = [(x(j/50),y(values[j])) for j in range(0,step+1,2)]
            if len(points)>1:
                draw.line(points,fill=color,width=4)
            px, py = points[-1]
            draw.ellipse((px-4,py-4,px+4,py+4),fill=color)
            delay = row['first_negative_delay']
            key_x = 45 + idx*385
            draw.line((key_x,510,key_x+28,510), fill=color,width=5)
            label(key_x+38,495,f"抑制增益 {row['gain']:g}",23,color)
            if delay is not None and t >= 8+delay:
                px = x(8+delay)
                draw.ellipse((px-5,y(0)-5,px+5,y(0)+5),fill=color)
                label(key_x+38,529,f'切换后 {delay:.2f} 首次变负',18)
            elif delay is None and step==1200:
                label(key_x+38,529,'至结束仍偏向 0°',18)
        frames.append(im)
    durations = [90]*len(frames)
    durations[40] = 450
    durations[-1] = 2200
    frames[0].save(ROOT/'orientation-switch.gif', save_all=True,
                   append_images=frames[1:], duration=durations, loop=0)


if __name__=='__main__':
    main()
