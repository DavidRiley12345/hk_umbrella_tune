#!/usr/bin/env python3
"""Examine recorded moves and saved adaptive matrices for the first three cases."""
import csv
import math
from pathlib import Path
import statistics

import numpy as np
import ROOT
import yaml

ROOT.gROOT.SetBatch(True)
BASE = Path("/data/neutrino02/driley/hk_umbrella_window_allocation/adaptive_matrix_handoff")
SOURCE = BASE / "handoff_dcp"
OUT = BASE / "first_results" / "first_three_review.csv"
if OUT.exists():
    raise FileExistsError(OUT)
names = ["delta_cp", "sin2th_12", "sin2th_13", "delm2_12", "delm2_23", "sin2th_23"]


def read_chain(path):
    f = ROOT.TFile.Open(str(path))
    if not f or f.IsZombie() or f.TestBit(ROOT.TFile.kRecovered):
        raise RuntimeError(f"Bad input: {path}")
    tree = f.Get("posteriors")
    if not tree or any(not tree.GetBranch(k) for k in ["step"] + names):
        raise RuntimeError(f"Missing tree or branches: {path}")
    count = tree.GetEntries()
    f.Close()
    data = ROOT.RDataFrame("posteriors", str(path)).AsNumpy(["step"] + names)
    if any(len(x) != count or not np.isfinite(x).all() for x in data.values()):
        raise RuntimeError(f"Invalid data: {path}")
    return data


def rms_delta(data, name, first, last):
    delta = np.diff(data[name][first:last])
    if name == "delta_cp":
        delta = np.angle(np.exp(1j * delta))
    delta = delta[delta != 0]
    return math.sqrt(np.mean(delta ** 2)) if len(delta) else float("nan")


def matrix_info(path, matrix_name, idx):
    f = ROOT.TFile.Open(str(path))
    if not f or f.IsZombie():
        raise RuntimeError(f"Bad matrix file: {path}")
    mat = f.Get(matrix_name)
    scale = f.Get(matrix_name + "_adaptive_scale")
    count = f.Get(matrix_name + "_covariance_sample_count")
    if not mat or not scale or not count:
        raise RuntimeError(f"Missing matrix or metadata: {path}, {matrix_name}")
    result = math.sqrt(mat[idx][idx]), scale.GetVal(), count.GetVal()
    f.Close()
    return result


rows = []
for w in range(3):
    burn_path = SOURCE / f"burnin_window_{w}.root"
    f = ROOT.TFile.Open(str(burn_path))
    macro = f.Get("CovarianceFolder/Config_xsec_cov")
    if not macro:
        raise RuntimeError(f"Missing covariance config: {burn_path}")
    cfg = yaml.safe_load("\n".join(str(line.GetString()) for line in macro.GetListOfLines()))
    idx = next(i for i, s in enumerate(cfg["Systematics"]) if s["Systematic"]["Names"]["FancyName"] == "delta_cp")
    f.Close()
    burn = read_chain(burn_path)
    if len(burn["step"]) != 20000:
        raise RuntimeError("Unexpected burn-in length")
    matrix = SOURCE / f"burnin_matrix_{w}.root"
    saved = matrix_info(matrix, "xsec_cov_posfit_matrix", idx)
    prior = matrix_info(matrix, "19191_xsec_cov_throw_matrix", idx)
    print(f"window={w} burn saved dcp matrix sigma={saved[0]:.7g} scale={saved[1]:.6g} count={saved[2]} "
          f"19191 sigma={prior[0]:.7g} scale={prior[1]:.6g} count={prior[2]}", flush=True)
    for label, offset in [("frozen", 0), ("adaptive_no_rm", 5), ("adaptive_rm", 10)]:
        for j in range(offset, offset + 5):
            chain = read_chain(SOURCE / f"parallel_window_{w}_job_{j}.root")
            if len(chain["step"]) != 10000:
                raise RuntimeError("Unexpected continuation length")
            row = {"window": w, "scenario": label, "slot": j}
            for name in names:
                for tag, data, first, last in (
                    ("burn_last_1000", burn, 18999, 20000),
                    ("burn_last_5000", burn, 14999, 20000),
                    ("parallel_first_100", chain, 0, 101),
                    ("parallel_first_1000", chain, 0, 1001),
                    ("parallel_last_1000", chain, 8999, 10000),
                ):
                    row[f"{name}_{tag}"] = rms_delta(data, name, first, last)
            if offset:
                pf = SOURCE / f"parallel_matrix_{w}_{j}.root"
                for tag, key in [("p20101", "20101_xsec_cov_throw_matrix"), ("pfinal", "xsec_cov_posfit_matrix")]:
                    sigma, scale, count = matrix_info(pf, key, idx)
                    row[f"{tag}_dcp_matrix_sigma"] = sigma
                    row[f"{tag}_scale"] = scale
                    row[f"{tag}_count"] = count
            row["burn_final_dcp_matrix_sigma"], row["burn_final_scale"], row["burn_final_count"] = saved
            rows.append(row)
        subset = rows[-5:]
        def medratio(key, denominator):
            return statistics.median(r[f"delta_cp_{key}"] / r[f"delta_cp_{denominator}"] for r in subset)
        print(f" {label}: first100/last1000={medratio('parallel_first_100','burn_last_1000'):.4f} "
              f"first1000/last1000={medratio('parallel_first_1000','burn_last_1000'):.4f} "
              f"last1000/last1000={medratio('parallel_last_1000','burn_last_1000'):.4f}", flush=True)
        if offset:
            print("  matrix 20101/final sigma ratios",
                  [round(r["p20101_dcp_matrix_sigma"] / saved[0], 4) for r in subset],
                  "scales at 20101", [round(r["p20101_scale"], 5) for r in subset],
                  "counts", [r["p20101_count"] for r in subset], flush=True)
with OUT.open("x", newline="") as stream:
    writer = csv.DictWriter(stream, fieldnames=list(rows[-1]))
    writer.writeheader()
    writer.writerows(rows)
print(f"Saved {OUT}", flush=True)
