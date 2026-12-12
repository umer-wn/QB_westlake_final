"""Plot the first complete trial and held-out, equally weighted session results."""

import argparse
from hashlib import sha256
from io import BytesIO
import json
from zipfile import ZipFile

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.ticker import PercentFormatter
import numpy as np
from scipy.io import loadmat

from run import ARCHIVE, DELAY, HERE, STARTS

INK, BLUE, TEAL, OCHRE = "#233748", "#466d94", "#267b71", "#b3653e"
fonts = {f.name for f in font_manager.fontManager.ttflist}
choices = ["Noto Sans CJK SC", "Microsoft YaHei", "Arial Unicode MS", "Hiragino Sans GB"]
plt.rcParams.update({
    "font.family": next((name for name in choices if name in fonts), "sans-serif"),
    "font.size": 11, "text.color": INK, "axes.labelcolor": INK, "axes.titlepad": 15,
    "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": "#b4c3ce",
    "xtick.color": INK, "ytick.color": INK, "axes.unicode_minus": False,
})


def paired(ax, values, names, colors):
    x = np.arange(len(names))
    ax.axhline(0.125, ls="--", color="#8795a5", lw=1.2, label="随机猜测 12.5%")
    ax.plot(x, values.T, color="#a1b4c5", lw=0.7, alpha=0.5)
    ax.plot(x, values.mean(axis=0), color=INK, lw=2.0)
    for i, color in enumerate(colors):
        ax.scatter(np.full(len(values), i), values[:, i], s=11, alpha=0.45, color=color)
        avg = values[:, i].mean()
        ax.scatter(i, avg, s=85, color=color, zorder=4, edgecolor="white")
        ax.annotate(f"{avg:.1%}", (i, avg), xytext=(0, 11), textcoords="offset points",
                    ha="center", color=INK, bbox=dict(facecolor="white", edgecolor="none", pad=1))
    ax.set_xticks(x, names)
    ax.set_xlim(-0.25, len(names) - 0.75)
    ax.set_ylim(0, max(0.5, values.max() * 1.12))
    ax.yaxis.set_major_formatter(PercentFormatter(1, decimals=0))
    ax.set_ylabel("八位置平衡准确率")
    ax.legend(loc="upper left", frameon=False, fontsize=10)


def draw_observation(sessions, archive_path):
    first = sessions[0]
    with ZipFile(archive_path) as archive:
        raw = archive.read(first["session"] + ".mat")
    if sha256(raw).hexdigest() != first["sha256"]:
        raise ValueError("First recording differs from the analyzed dataset")
    data = loadmat(BytesIO(raw), simplify_cells=True)
    row = np.flatnonzero(np.isin(data["stopCondition"], ["correct", "incorrect"]))[0]
    t, unit = np.nonzero(data["spks"][row])
    fig, (ax, scores) = plt.subplots(1, 2, figsize=(12.5, 4.3), width_ratios=[1.6, 1],
                                     layout="constrained")
    ax.axvspan(0, 50, color=OCHRE, alpha=0.22, label="方框")
    ax.axvspan(100, 300, color=BLUE, alpha=0.12, label="早期")
    ax.axvspan(1000, 1300, color=TEAL, alpha=0.12, label="晚期")
    ax.scatter(data["tc"][t], unit + 1, marker="|", s=8, linewidths=0.7, color=INK)
    ax.set(xlim=(-500, 1450), ylim=(0, first["units"] + 1), ylabel="同步记录单元",
           xlabel="相对提示出现的时间（ms）")
    ax.set_title(f"首个完整试次  ·  {first['session']}", loc="left")
    ax.legend(ncol=3, frameon=False, loc="lower right", fontsize=10,
              bbox_to_anchor=(1, 1.01), columnspacing=1.1)
    values = np.array([[s["decode"][k]["accuracy"] for k in ("baseline", "early", "late")]
                       for s in sessions])
    paired(scores, values, ["提示前", "早期", "晚期"], ["#8795a5", BLUE, TEAL])
    scores.set_title("每条细线代表一场，粗线为场次均值", loc="left")
    fig.savefig(HERE / "observation.png", dpi=170)
    plt.close(fig)


def draw_predictions(sessions):
    models = [s["random_folds"] for s in sessions]
    fig, (ax, gain, scores) = plt.subplots(1, 3, figsize=(15, 4.5), layout="constrained")
    time = STARTS[DELAY] + 25
    ax.axvspan(1000, 1300, color=TEAL, alpha=0.09)
    ax.axhline(0, lw=1, color="#a1b4c5")
    for method, label, color in [("observed", "真实活动", TEAL), ("transition", "固定矩阵递推", OCHRE)]:
        projection = np.array([m["projection_hz"][method] for m in models])
        ax.plot(time, projection.mean(axis=0), lw=2.5, color=color, label=label)
    ax.set(xlabel="窗中心距提示开始（ms）", ylabel="目标方向投影（Hz）")
    ax.set_title("目标方向上的活动能维持多久？", loc="left")
    ax.legend(frameon=False, loc="best")
    gain.axhline(1, ls="--", color="#8795a5", lw=1.2)
    gains = np.array([[f["gain"] for f in model["folds"]] for model in models])
    task = np.array([[f["task_gain"] for f in model["folds"]] for model in models])
    horizons = np.arange(50, 501, 50)
    gain.plot(horizons, gains.mean(axis=1).T, lw=0.8, color="#a1b4c5", alpha=0.6)
    gain.plot(horizons, gains.mean(axis=(0, 1)), color=BLUE, lw=2.5, label="最大增益")
    gain.plot(horizons, task.mean(axis=(0, 1)), color=OCHRE, lw=2.5, label="位置增益")
    gain.legend(frameon=False, loc="upper right", ncol=2, fontsize=10)
    gain.set(xlabel="从起点向后预测（ms）", ylabel="长度比", ylim=(0, max(1.35, gains.max())))
    gain.set_title("模型最多能放大多少倍？", loc="left")
    values = np.array([[m["readout"][k] for k in ("observed", "transition", "direct")]
                       for m in models])
    paired(scores, values, ["真实晚期", "逐步递推", "直达晚期"], [TEAL, OCHRE, BLUE])
    scores.set_title("同一个晚期读出器能猜出位置吗？", loc="left")
    fig.savefig(HERE / "prediction.png", dpi=170)
    plt.close(fig)


def draw_spectra(sessions):
    # Show separate matrices instead of creating one artificial spectrum.
    fig, panels = plt.subplots(1, 3, figsize=(11.4, 4.1), layout="constrained")
    examples = [next(s for s in sessions if s["session"].startswith(year))
                for year in ("21", "22", "24")]
    for ax, session in zip(panels, examples):
        fold = session["random_folds"]["folds"][0]
        re, im = np.array(fold["eigenvalues"]).T
        ax.add_patch(plt.Circle((0, 0), 1, color="#8795a5", lw=1.15, fill=False, ls="--"))
        ax.axvline(0, color="#d7dfe3", lw=1)
        ax.axhline(0, color="#d7dfe3", lw=1)
        ax.scatter(re, im, color=TEAL, s=28, alpha=0.8)
        ax.set(aspect="equal", xlim=(-1.1, 1.1), ylim=(-1.1, 1.1),
               xticks=[-1, -0.5, 0, 0.5, 1], yticks=[-1, -0.5, 0, 0.5, 1],
               xlabel="实部", ylabel="虚部")
        ax.set_title(f"{session['session']}   ·   谱半径 {fold['rho']:.3f}")
    fig.savefig(HERE / "spectra.png", dpi=170)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", nargs="?", default=ARCHIVE)
    args = parser.parse_args()
    recordings = json.loads((HERE / "results.json").read_text())["sessions"]
    draw_observation(recordings, args.archive)
    draw_predictions(recordings)
    draw_spectra(recordings)
