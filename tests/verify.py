"""Independent checks for released CSVs with SciPy and scikit-learn."""
import csv
from decimal import Decimal
from itertools import combinations
import math
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import least_squares
from scipy.spatial import cKDTree
from sklearn.cluster import DBSCAN

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
from scans import ROOT, groups, read_scan


def table(stem):
    with (ROOT / "results" / (stem+".csv")).open(encoding="utf-8") as fp:
        return list(csv.DictReader(fp))


def independent_sphere(points):
    origin = points.mean(axis=0)
    q = points - origin
    start = np.linalg.lstsq(np.column_stack((2*q, np.ones(len(q)))),
                            np.sum(q*q, axis=1), rcond=None)[0]
    start[3] = math.sqrt(start[3]+start[:3]@start[:3])

    def residual(x):
        return np.linalg.norm(q-x[:3], axis=1)-x[3]

    def jacobian(x):
        v = x[:3]-q
        return np.column_stack((v / np.linalg.norm(v, axis=1)[:, None], -np.ones(len(v))))

    fit = least_squares(residual, start, jac=jacobian, method="lm",
                        ftol=1e-14, xtol=1e-14, gtol=1e-14)
    if not fit.success:
        raise RuntimeError(fit.message)
    return np.r_[fit.x[:3]+origin, fit.x[3]]


def params(row):
    return np.array([float(row[name+"_mm"]) for name in ("cx", "cy", "cz", "radius")])


def check():
    rows = table("centers")
    ids = table("selected_ids")
    tested, peak = 0, 0.
    for group, records in groups():
        for pos, reading, path, n in records:
            numbers, clouds, _ = read_scan(path, n)
            for mode, cloud in clouds.items():
                def match(r):
                    return r["group"] == group and int(r["pos"]) == pos and r["coordinates"] == mode
                eps = 2.5 * np.median(cKDTree(cloud).query(cloud, k=4)[0][:, -1])
                labels = DBSCAN(eps=eps, min_samples=4, algorithm="kd_tree").fit_predict(cloud)
                selected = labels == np.bincount(labels[labels >= 0]).argmax()
                saved = next(r for r in ids if match(r))
                np.testing.assert_array_equal(np.array(numbers)[selected],
                                              list(map(int, saved["point_ids"].split())))
                fit = next(r for r in rows if match(r) and r["method"] == "l2")
                if Decimal(fit["ifm_mm"]) != reading:
                    raise ValueError(path.name)
                expected = independent_sphere(cloud[selected])
                peak = max(peak, np.max(np.abs(params(fit)-expected)))
                np.testing.assert_allclose(params(fit), expected, atol=5e-7, rtol=0)
                tested += 1
    print(f"DBSCAN and L2 cross-check: {tested} clouds, max parameter delta {peak:.3g} mm")
    pairs = table("pairs")
    expected_pairs = 0
    for s in table("summary"):
        def same(r):
            return all(r[key] == s[key] for key in ("group", "coordinates", "method", "source"))
        errors = []
        for a, b in combinations(filter(same, rows), 2):
            ref = abs(Decimal(a["ifm_mm"])-Decimal(b["ifm_mm"]))
            e = np.linalg.norm(params(a)[:3]-params(b)[:3])-float(ref)
            p = next(r for r in pairs if same(r) and r["pos_a"] == a["pos"] and r["pos_b"] == b["pos"])
            np.testing.assert_allclose([float(p["ifm_gap_mm"]), float(p["center_gap_mm"]),
                                        float(p["error_mm"]), int(p["within_0.3mm"])],
                                       [float(ref), float(ref)+e, e, int(abs(e) <= .3)],
                                       atol=1e-10, rtol=0)
            errors.append(e)
        expected_pairs += len(errors)
        np.testing.assert_allclose([float(s[k]) for k in ("pairs", "pair_rms_mm", "max_abs_mm", "within_0.3mm")],
                                   [len(errors), math.sqrt(np.mean(np.square(errors))),
                                    max(map(abs, errors)), sum(abs(e) <= .3 for e in errors)],
                                   atol=1e-10, rtol=0)
    if expected_pairs != len(pairs):
        raise ValueError("Duplicate or missing pairs")
    print(f"Verified {len(pairs)} spacing errors")
    passed = {}
    for r in table("nist"):
        case = ROOT / "data" / "nist_sphere" / r["case"]
        ref = np.loadtxt(case.with_suffix(".fit")).reshape(4)
        ref[3] /= 2
        x = params(r)
        dc, dr = np.linalg.norm(x[:3]-ref[:3]), abs(x[3]-ref[3])
        if int(r["pass_both"]) != int(max(dc, dr) < .0001):
            raise ValueError(r["case"])
        passed[r["method"]] = passed.get(r["method"], 0) + int(r["pass_both"])
    if passed != {"l2": 30, "soft_l1": 21}:
        raise ValueError(passed)
    print("Verified NIST decisions", passed)


if __name__ == "__main__":
    check()
