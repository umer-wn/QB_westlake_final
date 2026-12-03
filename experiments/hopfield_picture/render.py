"""Export the default interactive scene as a 128-frame GIF."""
import json
import os
from pathlib import Path
import subprocess

from PIL import Image, ImageDraw, ImageFont

OUT = Path(__file__).resolve().parent
FONT = os.environ.get('CJK_FONT', '/System/Library/Fonts/Hiragino Sans GB.ttc')
fonts = {n: ImageFont.truetype(FONT, n) for n in (17, 19, 20, 22, 26)}
source = """
const {track,scene,duration,W,H}=require('./model.js');
const pair=[track(.80),track(1.5)];
for(let i=0;i<128;i++)console.log(JSON.stringify([W,H,duration(i),scene(pair,i)]));
"""


def draw(size, commands):
    im = Image.new('RGB', size, 'white')
    d = ImageDraw.Draw(im)
    for op, *args in commands:
        if op == 'text':
            x,y,s,n,c,align = args
            anchor = dict(left='lm',center='mm',right='rm')[align]
            d.text((x,y), s, fill=c, font=fonts[n], anchor=anchor)
        elif op == 'rect':
            x,y,w,h,c = args
            if w >= 1:
                d.rectangle((x,y,x+w-1,y+h-1), fill=c)
        elif op == 'path':
            points,c,width = args
            d.line(list(map(tuple,points)), fill=c, width=width)
        elif op == 'dot':
            x,y,r,c = args
            d.ellipse((x-r,y-r,x+r,y+r), fill=c)
        else:
            raise ValueError(op)
    return im


def run():
    frames, delays = [], []
    # Fixed palette keeps static labels and neutral activity from flickering.
    colors = []
    for low,high,steps in [((164,164,164),(255,255,255),64),
                           ((164,164,164),(36,86,99),64),
                           ((35,63,73),(255,255,255),64),
                           ((176,90,44),(255,255,255),48)]:
        for k in range(steps):
            colors.extend(round(a+(b-a)*k/(steps-1)) for a,b in zip(low,high))
    colors.extend([48,111,120,213,223,226,203,216,218,222,181,156,149,173,178])
    palette=Image.new('P',(1,1))
    palette.putpalette(colors+[255]*(768-len(colors)))
    with subprocess.Popen(['node','-e',source],cwd=OUT,stdout=subprocess.PIPE) as proc:
        for record in proc.stdout:
            w,h,delay,commands=json.loads(record)
            frames.append(draw((w,h), commands).quantize(palette=palette,dither=0))
            delays.append(delay)
        if proc.wait() or len(frames)!=128:
            raise RuntimeError('Incomplete simulation')
    frames[0].save(OUT/'heart.gif',save_all=True,append_images=frames[1:],
                   duration=delays,loop=0,optimize=False)
    with Image.open(OUT/'heart.gif') as gif:
        assert gif.n_frames==128 and gif.info['loop']==0
        for k,delay in enumerate(delays):
            gif.seek(k)
            gif.load()
            assert gif.info['duration']==delay


if __name__=='__main__':
    run()
