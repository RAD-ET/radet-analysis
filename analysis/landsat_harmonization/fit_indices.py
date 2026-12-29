"""Fit paired Landsat 7/8 regressions."""

import csv
from pathlib import Path

import duckdb
import numpy as np
from numpy.polynomial.polynomial import polyfit


RESULTS = Path(__file__).resolve().parent / "results"
BANDS = ("B", "R", "NIR", "SWIR1", "SWIR2")
DIRECTIONS = (("L7", "L8"), ("L8", "L7"))


def sample(path, training):
    columns = [f"{sensor}_{band}" for sensor in ("L7", "L8") for band in BANDS]
    split = "split < 0.7" if training else "split >= 0.7"
    with duckdb.connect(config={"threads": 4}) as db:
        data = db.execute(f"""
            SELECT nlcd_landcover, coalesce(state_abbr = 'NV', false) AS nevada,
                   {', '.join(columns)}
            FROM read_parquet(?)
            WHERE {split} AND nlcd_landcover IS NOT NULL
                  AND ecoregion_l1_name IS NOT NULL
        """, [str(path)]).fetchnumpy()
    expected = 3_286_393 if training else 1_406_804
    if len(data["L7_R"]) != expected:
        raise ValueError(f"Expected {expected} rows for {split}")
    return data


def bands(data, sensor):
    return {b: data[f"{sensor}_{b}"] for b in BANDS}


def indices(sr):
    nir, red, swir = sr["NIR"], sr["R"], sr["SWIR1"]
    return {
        "EVI2": 2.5 * (nir - red) / (nir + 2.4 * red + 1),
        "NDMI": (nir - swir) / (nir + swir),
    }


def write_csv(name, rows):
    RESULTS.mkdir(exist_ok=True)
    with (RESULTS / name).open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def fit(data):
    models = {}
    rows = []
    for source, target in DIRECTIONS:
        direction = f"{source}_to_{target}"
        x, y = bands(data, source), bands(data, target)
        # Refit the three bands needed for the band-level comparison.
        x.update(indices(x))
        y.update(indices(y))
        for variable in ("EVI2", "NDMI", "R", "NIR", "SWIR1"):
            predictor = x[variable]
            coef = polyfit(predictor, y[variable], 3)
            lower, upper = predictor.min(), predictor.max()
            models[direction, variable] = (coef, upper)
            rows.append(dict(direction=direction, variable=variable, n=len(predictor),
                             predictor_min=lower, predictor_max=upper,
                             b0=coef[0], b1=coef[1], b2=coef[2], b3=coef[3]))
    write_csv("coefficients.csv", rows)
    return models
