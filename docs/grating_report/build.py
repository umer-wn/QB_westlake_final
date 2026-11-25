"""Build the illustrated lecture from the three grating experiments."""
import base64
from io import BytesIO
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
EXP = ROOT.parents[1] / 'experiments' / 'grating_feedback'
sys.path.insert(0, str(EXP))
from run import segment, plt


def image_uri(data):
    return 'data:image/png;base64,' + base64.b64encode(data).decode('ascii')


def phase_plot():
    fig, ax = plt.subplots(figsize=(7, 4.6))
    for row in json.loads((EXP/'pulse_scan.json').read_text())['examples']:
        _, y = segment([row['e_at_offset'], row['i_at_offset']], 50, 1., 0.)
        line, = ax.plot(*y, label=f"Pulse {row['duration']:.3f}")
        ax.scatter(*y[:, 0], marker='s', color=line.get_color())
        ax.scatter(*y[:, -1], marker='*', s=120, color=line.get_color())
        j = len(y[0])//32
        ax.annotate('', xy=y[:,j+6], xytext=y[:,j],
                    arrowprops=dict(arrowstyle='->',color=line.get_color()))
        assert abs(y[0,-1]-row['e_final']) < 1e-6
    ax.axvline(0,color='gray',lw=.6)
    ax.axhline(0,color='gray',lw=.6)
    ax.set(xlabel='E preference',ylabel='I preference',xlim=(-1,1),ylim=(-.85,.85))
    ax.legend()
    fig.tight_layout()
    data = BytesIO()
    fig.savefig(data,format='png',dpi=150)
    plt.close(fig)
    return data.getvalue()


if __name__ == '__main__':
    page = (ROOT/'lecture.template').read_text(encoding='utf8')
    for key, data in [('FEEDBACK', (EXP/'feedback.png').read_bytes()),
                      ('SCAN', (EXP/'pulse_scan.png').read_bytes()), ('PHASE', phase_plot())]:
        page = page.replace('{{'+key+'}}', image_uri(data))
    (ROOT/'index.html').write_text(page, encoding='utf8')
