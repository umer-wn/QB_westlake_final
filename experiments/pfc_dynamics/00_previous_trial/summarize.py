"""Summarize the published ensemble decoder scores in Barbosa et al., Fig. 1."""

import argparse
import hashlib
import json
import math
from pathlib import Path
from statistics import mean, median


CHECKSUMS = {
    "decoder_time.dat": "4c939c096194e35ddb6077221fe225045bfc247fc6f5f1355d1275cb0673fc16",
    "decoder_zscored.dat": "94dfba2cec3f940dfe77c3602cb17b66b72da3bad6e1e4b16df01ce047f54e76",
}


def read_rows(folder, name):
    data = (folder / name).read_bytes()
    if hashlib.sha256(data).hexdigest() != CHECKSUMS[name]:
        raise ValueError(f"Unexpected version of {name}. See README.md for the pinned files.")
    return [list(map(float, line.split())) for line in data.splitlines()]


def summarize(folder):
    times = read_rows(folder, "decoder_time.dat")
    errors = read_rows(folder, "decoder_zscored.dat")
    if len(times) != 86 or len(errors) != len(times):
        raise ValueError("Expected 86 aligned windows")
    scores = {}
    for (start,), row in zip(times, errors):
        if len(row) != 94 or not all(map(math.isfinite, row)):
            raise ValueError("Expected 94 valid ensemble scores per window")
        # Fig1/plot_fig1.py aligns to current stimulus and centers the 500 ms window.
        center_ms = round(1000 * (start - 1 + 0.25))
        scores[center_ms] = [-z for z in row]

    windows = []
    for center in (-4250, -1750, -1250, -750, -250):
        values = scores[center]
        windows.append(dict(center_ms=center, mean=mean(values), median=median(values)))

    comparisons = []
    for first, second in [(-4250, -1750), (-250, -1750), (-250, -1250), (-250, -750)]:
        diff = [a - b for a, b in zip(scores[first], scores[second])]
        comparisons.append(dict(first_ms=first, second_ms=second, mean_difference=mean(diff),
                                median_difference=median(diff), positive=sum(d > 0 for d in diff)))
    return dict(ensembles=94, score="negative z of angular error", windows=windows,
                paired_differences=comparisons)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path, help="Path to interplayPFC/Fig1/preprocessed_data")
    result = summarize(parser.parse_args().folder)
    output = Path(__file__).with_name("results.json")
    output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
