"""Fit Landsat regressions and evaluate them on held-out pairs."""

import argparse
import hashlib
from pathlib import Path

import numpy as np
from numpy.polynomial.polynomial import polyder, polyroots, polyval

from fit_indices import DIRECTIONS, RESULTS, bands, fit, indices, sample, write_csv


def groups(data):
    lc = data["nlcd_landcover"]
    return {
        "CONUS": slice(None),
        "shrub": lc == 52,
        "NV_shrub": (lc == 52) & data["nevada"],
        "barren": lc == 31,
        "NV_barren": (lc == 31) & data["nevada"],
        "forest": np.isin(lc, [41, 42, 43]),
        "mixed_forest": lc == 43,
        "crop": lc == 82,
    }


def scaled(ndmi):
    return np.clip((ndmi + 0.3) / 0.3, 0, 1)


def lai(values):
    evi2 = np.clip(values["EVI2"], 0, 1.25)
    return np.clip((2.92 * np.sqrt(evi2) - 0.43) ** 2 * scaled(values["NDMI"]), 0, 8)


def albedo(sr):
    return (0.356 * sr["B"] + 0.130 * sr["R"] + 0.373 * sr["NIR"]
            + 0.085 * sr["SWIR1"] + 0.072 * sr["SWIR2"] - 0.0018)


def band_method(sr, models, direction):
    corrected = {}
    for band in ("R", "NIR", "SWIR1"):
        coef, maximum = models[direction, band]
        x = sr[band]
        # Continue above the maximum at a fixed target/source ratio.
        corrected[band] = polyval(np.minimum(x, maximum), coef) * np.maximum(1, x / maximum)
    return indices(corrected)


def scores(rows, masks, direction, metric, method, delta):
    if not np.isfinite(delta).all():
        raise ValueError(f"Invalid values for {direction} {metric} {method}")
    for group, mask in masks.items():
        error = delta[mask]
        rows.append(dict(direction=direction, group=group, metric=metric, method=method,
                         n=len(error), bias=error.mean(), rmse=np.sqrt(np.mean(error**2)),
                         mae=np.mean(np.abs(error))))


def validate(data, models):
    rows, diagnostics = [], []
    masks = groups(data)
    for source, target in DIRECTIONS:
        direction = f"{source}_to_{target}"
        sr = bands(data, source)
        raw, reference = indices(sr), indices(bands(data, target))
        direct = {key: polyval(x, models[direction, key][0]) for key, x in raw.items()}
        coef = models[direction, "NDMI"][0]
        low, high = np.round(polyroots(polyder(coef)), 6)
        x = raw["NDMI"]
        bounded = dict(direct, NDMI=polyval(np.clip(x, low, high), coef))
        diagnostics.append(dict(
            direction=direction, lower=low, upper=high, n=len(x),
            below=np.count_nonzero(x < low), above=np.count_nonzero(x > high),
            scaled_changed=np.count_nonzero(scaled(direct["NDMI"]) != scaled(bounded["NDMI"])),
            lai_changed=np.count_nonzero(lai(direct) != lai(bounded)),
        ))
        methods = {"raw": raw, "band_cubic": band_method(sr, models, direction),
                   "index_cubic": direct, "index_cubic_clamped": bounded}
        reference["LAI"] = lai(reference)
        for method, values in methods.items():
            values["LAI"] = lai(values)
            for metric in reference:
                scores(rows, masks, direction, metric, method, values[metric] - reference[metric])

    scores(rows, masks, "L8_to_L7", "albedo", "raw",
           albedo(bands(data, "L8")) - albedo(bands(data, "L7")))
    write_csv("validation.csv", rows)
    write_csv("ndmi_clamp.csv", diagnostics)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("parquet", type=Path, help="Original Jensen et al. Parquet file")
    path = parser.parse_args().parquet
    with path.open("rb") as stream:
        checksum = hashlib.file_digest(stream, "md5").hexdigest()
    if checksum != "c08a24740e81e4fe3282893deeb30b04":
        parser.error("Input does not match the Zenodo release 22033662")
    models = fit(sample(path, training=True))
    validate(sample(path, training=False), models)
    print(f"Wrote coefficients and validation results to {RESULTS}")
