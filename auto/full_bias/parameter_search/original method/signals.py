"""Validate and extract signed full-master-equation QRT denominators, without Monte Carlo data."""
import argparse
import csv
from hashlib import sha256
from itertools import product
import json
from math import isclose, isfinite
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "heatmaps" / "simplified method"
OUT = ROOT / "heatmaps" / "original method" / "pooled"
ATOMS = (2, 4, 6)
GRID = tuple(product(ATOMS, (i/100 for i in range(5, 100, 10)),
                     (i/100 for i in range(1, 11)), (2, 3)))
HEADER = "M,p,beta,w,S401,S,relative_change,flux,ideal,gaussian"


def key(row):
    return int(row["M"]), float(row["p"]), float(row["beta"]), int(row["w"])


def extract():
    data = (SOURCE / "signals.csv").read_bytes()
    lines = data.decode().splitlines()
    if lines[0] != HEADER:
        raise ValueError("Unexpected QRT table header")
    selected = [line for line in lines[1:] if int(line.split(",", 1)[0]) in ATOMS]
    # Copy the original decimal strings to avoid rounding near signal zeros.
    output = ("\n".join([HEADER, *selected]) + "\n").encode()
    rows = list(csv.DictReader([HEADER, *selected]))
    if tuple(map(key, rows)) != GRID:
        raise ValueError("Expected exactly one ordered QRT row per grid cell")
    signals, fluxes = {}, {}
    for k, row in zip(GRID, rows):
        coarse, fine, change, flux, ideal, gaussian = (
            float(row[f]) for f in HEADER.split(",")[4:])
        if None in row or not all(map(isfinite, (coarse, fine, change, flux, ideal, gaussian))):
            raise ValueError(f"Invalid QRT row at {k}")
        if coarse*fine <= 0 or not 0 <= change <= .001 or not isclose(
                abs(coarse-fine)/abs(fine), change, rel_tol=1e-10, abs_tol=1e-15):
            raise ValueError(f"Failed 401/801-point quadrature check at {k}")
        if not isclose(fine, ideal-gaussian, rel_tol=1e-10, abs_tol=1e-14):
            raise ValueError(f"Signed signal inconsistent with bin averages at {k}")
        if flux <= 0 or flux != fluxes.setdefault(k[:3], flux):
            raise ValueError(f"Inconsistent steady-state flux at {k}")
        signals[k] = fine

    checks = (SOURCE / "signal_checks.csv").read_bytes()
    errors = {}
    for row in csv.DictReader(checks.decode().splitlines()):
        k = key(row)
        if k[0] not in ATOMS:
            continue
        gauss = float(row["GL16"])
        if k in errors or float(row["S801"]) != signals[k] or not isclose(
                gauss, signals[k], rel_tol=.001):
            raise ValueError(f"Failed archived Gauss–Legendre check at {k}")
        errors[k] = abs(signals[k]/gauss - 1)
    if {k[0] for k in errors} != set(ATOMS):
        raise ValueError("Missing Gauss–Legendre checks")

    metadata = {
        "definition": "Signed finite-bin QRT signal S = ideal - gaussian, integrated at 801 points. B.S.R. divides by abs(S).",
        "method": "Archived full master equation, independent of trajectory timestep and detector dead time.",
        "source_sha256": {str((SOURCE / name).relative_to(ROOT)): sha256(raw).hexdigest()
                          for name, raw in (("signals.csv", data), ("signal_checks.csv", checks))},
        "signals_sha256": sha256(output).hexdigest(),
        "cells": len(rows),
        "max_relative_change_401_801": max(float(row["relative_change"]) for row in rows),
        "archived_gauss_legendre_checks": len(errors),
        "max_relative_difference_801_GL16": max(errors.values()),
    }
    return output, metadata


def prepare(root=OUT, check=False):
    raw, info = extract()
    files = {"signals.csv":raw, "signals_provenance.json":(json.dumps(info,indent=2)+"\n").encode()}
    if not check:
        root.mkdir(parents=True,exist_ok=True)
    for name, payload in files.items():
        path = root / name
        if check or path.exists() or (root / "version.txt").exists():
            if path.read_bytes() != payload:
                raise ValueError(f"Stale or modified {name}. Keep the original inputs for this run.")
        else:
            temp = path.with_suffix(".part")
            temp.write_bytes(payload)
            temp.replace(path)
    print(f"Verified {info['cells']} signed QRT signals. Maximum 401/801 change "
          f"{info['max_relative_change_401_801']:.5%}, maximum GL16 difference "
          f"{info['max_relative_difference_801_GL16']:.5%}.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="Validate existing outputs without writing")
    prepare(check=parser.parse_args().check)
