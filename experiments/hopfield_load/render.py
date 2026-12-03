"""Export the first paired bank. One frame per actual pattern count."""
import json
import os
from pathlib import Path
from PIL import Image, ImageFont, ImageDraw

out = Path(__file__).resolve().parent
banks = json.loads((out/'results.js').read_text().split('=',1)[1].strip().rstrip(';'))
font = os.environ.get('CJK_FONT','/System/Library/Fonts/Hiragino Sans GB.ttc')
fonts = {n:ImageFont.truetype(font,n) for n in (18,21,26)}
ink, teal, rust, gray = '#263e49','#317781','#a55831','#d5dfe2'
frames=[]
for k in range(16):
    p=k+1
    im=Image.new('RGB',(1200,624),'white')
    d=ImageDraw.Draw(im)
    def text(x,y,s,n=21,c=ink):
        d.text((x,y),str(s),font=fonts[n],fill=c,anchor='lm')
    def dot(x,y,c,r=6):
        d.ellipse((x-r,y-r,x+r,y+r),fill=c)
    text(28,39,f'写入 {p:2d} / 16 幅',26)
    d.line((260,38,690,38),fill=gray,width=6)
    d.line((260,38,260+430*p/16,38),fill=teal,width=6)
    text(755,39,'第 1 组　 N = 128　 g = 1.5')
    text(28,98,'图案类型')
    text(288,98,'λ · 按大小排列')
    text(714,98,'第 1 幅原图')
    text(951,98,'第 1 次回忆结果')
    for j,key in enumerate(['iid','orth']):
        b=banks[key][0]
        row=b['rows'][k]
        y=126+213*j
        d.line((24,y,1176,y),fill=gray,width=2)
        text(28,y+48,['独立随机','正交对照'][j],26)
        text(28,y+98,f"λ > 1　 {row['k']:2d} 个",21,teal)
        text(28,y+143,f"找回　 {row['recalled']:2d} 幅",21,rust)
        for a in range(4):
            z=y+160-45*a
            d.line((285,z,645,z),fill=rust if a==1 else gray,width=2)
            text(257,z,a,18)
        for i,v in enumerate(row['eig']):
            dot(285+24*i,y+160-45*v,teal if i<row['k'] else '#979fa2')
        for a in [1,4,8,12,16]:
            text(277+24*(a-1),y+184,a,18)
        target=b['target'][0]
        wrong=0
        for x,values in [(714,target),(951,[v/1000 for v in row['final'][0]])]:
            d.rectangle((x-1,y+34,x+192,y+131),outline=gray)
            for i,v in enumerate(values):
                u,z=x+12*(i%16),y+35+12*(i//16)
                base=(35,80,94) if v>0 else (255,)*3
                c=tuple(round(165+(a-165)*abs(v)) for a in base)
                d.rectangle((u,z,u+11,z+11),fill=c)
                if target[i]*v<=0:
                    dot(u+6,z+6,'#ec8334',3)
                    wrong+=1
        text(714,y+168,'线索翻转 16 格',18)
        text(951,y+168,f"错 {wrong} 格　通过 {row['hits'][0]} / 4 次",18)
    text(28,585,f'省略 {128-p} 个零特征值　·　每幅图至少通过 3 / 4 次测试才算找回　·　橙点为错误像素',18)
    frames.append(im.quantize(colors=192))
frames[0].save(out/'load.gif',save_all=True,append_images=frames[1:],duration=[850]*15+[1900],loop=0)
