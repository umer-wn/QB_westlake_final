"""Validate paired controls and print descriptive functional associations."""
import json
from pathlib import Path

import numpy as np
from PIL import Image
from scipy.stats import spearmanr

from networks import backgrounds

HERE = Path(__file__).resolve().parent
data = np.load(HERE/"real.npz")
assert data["s_t"].shape == (125,26,20)
assert data["ls"][:,:,2:].max() < 1e-10
np.testing.assert_allclose(data["fixed"][:,1]+data["fixed"][:,2],data["fixed"][:,4])
old = np.load(HERE.parent/"01_time"/"maps.npz")
np.testing.assert_allclose(abs(data["e_t"][:,:24]).max(2),old["curves"][:,2,:,0])
np.testing.assert_allclose(data["s_t"][:,:24,0],old["curves"][:,2,:,1])
linear = np.load(HERE/"linear.npz")
assert np.ptp(linear["js"],axis=1).max() < 1e-10
assert np.ptp(abs(linear["je"]).max(2),axis=1).max() < 1e-10
x = backgrounds(np.random.default_rng(99).normal(size=(128,128))/np.sqrt(128))
assert x["EI"][:,:96].min() >= 0 and x["EI"][:,96:].max() <= 0
np.testing.assert_allclose(np.sort(x["powerShuffle"]), np.sort(x["EIpower"]))
rows = json.loads((HERE/"recovery.json").read_text())
previous = json.loads((HERE.parent/"01_time"/"memory.json").read_text())
for row in rows:
    if row["model"] in ("H","iid+H"):
        reference = next(item for item in previous if item["family"]==row["family"] and
                         item["p"]==8 and item["g"]==row["g"] and item["seed"]==row["seed"])
        assert row["recall"] == reference["recall"]
sim = np.load(HERE/"simulation.npz")
assert len(rows)==460 and len(sim["ae"])==120
for m in ["H","iid+H","RA+H","EI+H"]:
    group = [r for r in rows if r["model"]==m and "index" in r]
    idx = [r["index"] for r in group]
    y = [r["recall"][1]["recall"] for r in group]
    indicators = [[r["k"] for r in group],abs(sim["ae"][idx]).max((1,2)),
                  sim["ass"][idx].max((1,2)),sim["gains"][idx,17,3]]
    print(m, np.round([spearmanr(y,z).statistic for z in indicators],3))
with Image.open(HERE/"spectra.gif") as image:
    assert image.n_frames==24
    for i in range(24):
        image.seek(i)
        image.load()
print("Checks passed")
