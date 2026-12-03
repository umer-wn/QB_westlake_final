"""Single-pattern graded and binary recall, and a prior E/I spectrum."""
import json
import os
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw, ImageFont

OUT = Path(__file__).resolve().parent
N, SEED = 64, 20261205
v = np.tile([1, 1, -1, -1, 1, 1, -1, -1], 8)
h = v.reshape(8, 8).T.flatten()
cases = [(v, 1.5), (h, 1.5), (v, -1.5), (v, .8)]
times = 24*(np.arange(128)/127)**1.5


def advance(y, rhs, dt):
    a = rhs(y)
    b = rhs(y + dt*a/2)
    c = rhs(y + dt*b/2)
    return y + dt/6*(a + 2*b + 2*c + rhs(y+dt*c))


def trajectory(cue, p, g):
    # Full 64-cell dynamics for the animation, including self connections.
    W = g*np.outer(p, p)/N
    assert np.allclose(np.linalg.eigvalsh(W), sorted([g]+[0]*63))
    rhs = lambda r: -r + np.tanh(np.einsum('ij,j->i', W, r))
    r = cue.astype(float)
    states = [r]
    for dt in np.diff(times):
        steps = int(np.ceil(dt/.04))
        for _ in range(steps):
            r = advance(r, rhs, dt/steps)
        states.append(r)
    return np.array(states)


def trials(cues, p, g):
    # Exact reduction: the orthogonal component decays as exp(-t).
    m0 = cues @ p/N
    m = m0.copy()
    for _ in range(600):
        m = advance(m, lambda z: -z + np.tanh(g*z), .04)
    return m[:, None]*p + np.exp(-24)*(cues-m0[:, None]*p)


def binary(cues):
    W = (np.outer(v, v)-np.eye(N))/N
    radius = max(abs(np.linalg.eigvalsh(W)))
    s = cues.copy()
    for j in range(N):
        field = np.einsum('ij,j->i', s, W[j])
        s[:, j] = np.where(field == 0, s[:, j], np.sign(field))
    assert np.all(np.sign(np.einsum('ij,jk->ik', s, W)) == s)
    return dict(radius=radius, hits=int(np.all(s == v, axis=1).sum()))


def random_background(cue):
    B = np.random.default_rng(SEED+1).standard_normal((N, N))*.25/np.sqrt(N)
    W = B + 1.5*np.outer(v, v)/N
    response = lambda r: np.tanh(np.einsum('ij,j->i', W, r))
    rhs = lambda r: -r + response(r)
    r = cue.astype(float)
    for _ in range(1500):
        r = advance(r, rhs, .04)
    J = (1-response(r)**2)[:, None]*W-np.eye(N)
    weights, local = np.linalg.eigvals(W), np.linalg.eigvals(J)
    assert np.max(abs(rhs(r))) < 1e-9 and np.min(r*v) > .5
    assert max(local.real) < 0 and max(weights.real) > 1
    def pack(values):
        return [[z.real, z.imag] for z in values]
    return dict(w=pack(weights), jac=pack(local), r=r.tolist(), overlap=(r*v).mean())


def previous():
    src = OUT.parent/'spectrum_animations'/'mean-data.js'
    grid = json.loads(src.read_text().split('=', 1)[1].strip().rstrip(';'))
    z = grid['presets']['me']['frames'][-1][0]
    far = max(z, key=lambda point: np.hypot(*point))
    return dict(upper=z, far=far, radius=np.hypot(*far), right=max(x for x,y in z))


def run():
    rng = np.random.default_rng(SEED)
    orders = np.array([rng.permutation(N) for _ in range(256)])
    cues = np.tile(v, (len(orders), 1))
    cues[np.arange(len(cues))[:, None], orders[:, :13]] *= -1
    assert v @ h == 0
    tracks, results = [], []
    for p, g in cases:
        states = trajectory(cues[0], p, g)
        tracks.append(states)
        final = trials(cues, p, g)
        assert np.max(abs(final[0]-states[-1])) < 1e-8
        hits = np.min(final*v, axis=1) > .5
        results.append(dict(g=g, pattern='V' if p is v else 'H',
                            hits=int(hits.sum()), overlap=float(final[0] @ v/N),
                            stored=float(final[0] @ p/N)))
    data = dict(seed=SEED, order=orders[0].tolist(), results=results,
                binary=binary(cues), ei=previous(), background=random_background(cues[0]))
    assert [r['hits'] for r in results] == [256,0,0,0]
    assert data['binary']['hits']==256 and data['binary']['radius']<1
    assert data['ei']['right']<1<data['ei']['radius']
    (OUT/'results.js').write_text('const recallData='+json.dumps(data)+';\n')
    print(results, data['binary'], flush=True)
    animate(tracks)


def animate(tracks):
    font = os.environ.get('CJK_FONT','/System/Library/Fonts/Hiragino Sans GB.ttc')
    fonts = {n:ImageFont.truetype(font,n) for n in (17,20,24)}
    ink, cool, warm = '#284450','#306876','#ae6844'
    names = ['竖纹 · 正反馈','横纹 · 同谱对照','竖纹 · 负反馈','竖纹 · 弱反馈']
    curves = [(s*v).mean(axis=1) for s in tracks]
    frames = []
    for k,t in enumerate(times):
        im = Image.new('RGB',(1184,692),'white')
        d = ImageDraw.Draw(im)
        def label(x,y,s,n=20):
            d.text((x,y),s,font=fonts[n],fill=ink,anchor='lm')
        def grid(x,y,state,step):
            for j,a in enumerate(state):
                u,w=x+(j%8)*step,y+(j//8)*step
                base=(48,104,118) if a>=0 else (174,104,68)
                color=tuple(round(238+(b-238)*abs(a)) for b in base)
                d.rectangle((u,w,u+step-2,w+step-2),fill=color)
        label(28,32,'同一条竖纹线索 · 翻转 13 / 64 格',24)
        for j,(s,color) in enumerate([('-1',warm),('0','#eeeeee'),('+1',cool)]):
            x=500+j*78
            d.rectangle((x,24,x+16,40),fill=color)
            label(x+22,32,s,17)
        label(780,32,f't / τ   {t:5.2f}')
        d.line((930,33,1142,33),fill='#e2e9e9',width=5)
        d.line((930,33,930+212*t/24,33),fill=cool,width=5)
        for x,s in [(28,'连接方向'),(240,'W 的特征值 · 实轴'),(547,'当前活动'),(735,'与目标竖纹的重叠度')]:
            label(x,84,s)
        for j,((p,g),states,curve) in enumerate(zip(cases,tracks,curves)):
            y=176+j*142
            d.line((28,y-68,1150,y-68),fill='#dce4e6')
            label(28,y-42,names[j],17)
            grid(28,y-19,p,9)
            d.line((237,y,477,y),fill='#93a6ac',width=2)
            for a in [-1,0,1]:
                x=357+60*a
                d.line((x,y-12,x,y+12),fill='#93a6ac')
                label(x-(10 if a else 27),y+30,str(a) if a else '0 ×63',17)
            x=357+60*g
            d.ellipse((352,y-5,362,y+5),fill=ink)
            d.ellipse((x-6,y-6,x+6,y+6),fill=cool)
            label(x-22,y-26,f'{g:+.1f}',17)
            grid(538,y-60,states[k],15)
            for a in (0,1):
                z=y+31-74*a
                d.line((747,z,1009,z),fill='#cedadd')
                label(721,z,str(a),17)
            points=[(747+262*q/24,y+31-74*m) for q,m in zip(times,curve)]
            d.line(points,fill='#cbd8da',width=3)
            if k:d.line(points[:k+1],fill=cool,width=3)
            x,z=points[k]
            d.ellipse((x-5,z-5,x+5,z+5),fill=cool)
            label(744,y+51,'0',17)
            label(978,y+51,'24 τ',17)
            label(1040,y,f'{max(0,curve[k]):.3f}',24)
        frames.append(im.quantize(colors=192))
    frames[0].save(OUT/'recall.gif',save_all=True,append_images=frames[1:],
                   duration=[650]+[60]*126+[1700],loop=0)


if __name__ == '__main__':
    run()
