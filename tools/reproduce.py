"""Build the released C++ headers, run benchmarks and verify published CSVs."""
import argparse
import csv
from decimal import Decimal, getcontext
import hashlib
import io
from itertools import combinations
import json
import math
import os
from pathlib import Path
import subprocess
import tempfile

import numpy as np
from scans import DATA, ROOT, groups, read_scan

getcontext().prec = 50
METHODS = ("l2", "soft_l1")
PARAMS = ("cx_mm", "cy_mm", "cz_mm", "radius_mm")
LIMIT = Decimal("0.0001")


def build(folder, compiler):
    bins = {}
    for variant, flags in (("all", []), ("l2", ["-DFILTER"]), ("soft_l1", ["-DOLD"])):
        inc = ROOT / "include"
        if variant == "soft_l1":
            inc = inc / "legacy"
        exe = folder / (variant + (".exe" if os.name == "nt" else ""))
        subprocess.run([compiler, "-std=c++17", "-O2", "-Wall", "-Wextra", "-pedantic",
                        *flags, "-I", inc, ROOT / "tools/fit_cli.cpp", "-o", exe], check=True)
        bins[variant] = exe
    return bins


def run(program, clouds):
    stream = io.StringIO()
    for cloud in clouds:
        print(len(cloud), file=stream)
        np.savetxt(stream, cloud, fmt="%.17g")
    result = subprocess.check_output([program], input=stream.getvalue().encode("ascii"))
    lines = result.decode("ascii").splitlines()
    if len(lines) != len(clouds):
        raise ValueError("Incomplete C++ output")
    answers = []
    for line in lines:
        if not line.startswith("OK "):
            raise ValueError(f"{program.name}: {line}")
        x = np.fromstring(line[3:], sep=" ")
        if len(x) < 4 or x[3] <= 0 or not np.isfinite(x).all():
            raise ValueError("Invalid sphere")
        answers.append(x)
    return answers


def benchmark(bins):
    rows, clouds, references = [], [], []
    for i in range(1, 31):
        stem = DATA / "nist_sphere" / f"sph{i}"
        count, *xyz = stem.with_suffix(".ds").read_bytes().split()
        if len(xyz) != 3 * int(count):
            raise ValueError(stem)
        clouds.append(np.array(xyz, dtype=float).reshape(-1, 3))
        ref = list(map(Decimal, stem.with_suffix(".fit").read_text().split()))
        ref[3] /= 2  # The fourth reference parameter is a diameter.
        references.append(ref)
    for key in METHODS:
        answers = run(bins["all" if key == "l2" else key], clouds)
        scores = []
        for i, (x, ref, cloud) in enumerate(zip(answers, references, clouds), 1):
            delta = [Decimal(float(v)) - t for v, t in zip(x[:4], ref)]
            dc = sum(t*t for t in delta[:3]).sqrt()
            dr = abs(delta[3])
            ok = max(dc, dr) < LIMIT
            scores.append(ok)
            rows.append([f"sph{i}", key, len(cloud), len(cloud) if key == "l2" else len(x)-4,
                         *ref, *x[:4], float(dc), float(dr), int(ok)])
        print(f"NIST {key}: {sum(scores)}/30")
    return rows


def measured(bins, group, records, results, export):
    scans = [read_scan(path, count) for _, _, path, count in records]
    for mode in scans[0][1]:
        clouds = [s[1][mode] for s in scans]
        new = run(bins["l2"], clouds)
        legacy = run(bins["soft_l1"], clouds)
        stations, filtered = [], []
        for (pos, reading, path, _), (ids, _, note), cloud, a, b in zip(
                records, scans, clouds, new, legacy):
            chosen = b[4:].astype(int)
            kept = a[4:].reshape(-1, 3)
            # Coordinate equality and original order, not merely the same count.
            np.testing.assert_array_equal(kept, cloud[chosen])
            filtered.append(kept)
            if export:
                destination = export / group / mode
                destination.mkdir(parents=True, exist_ok=True)
                np.savetxt(destination / path.name, kept, delimiter=",", fmt="%.12f")
            rms = [math.sqrt(np.mean((np.linalg.norm(kept-x[:3], axis=1)-x[3])**2))
                   for x in (a, b)]
            if rms[0] > rms[1] + 1e-10:
                raise ValueError(f"Check objective for {path.name}")
            stations.append(dict(file=path.name, ifm=str(reading), pos=pos, note=note,
                                 count=len(cloud), ids=[ids[t] for t in chosen],
                                 fit=[a[:4], b[:4]], rms=rms))
        # Verify the new public interface again on the selected points alone.
        for station, x in zip(stations, run(bins["all"], filtered)):
            np.testing.assert_array_equal(station["fit"][0], x)
        report(group, mode, stations, results, "raw")


def report(group, mode, stations, results, source):
    total = sum(len(s["ids"]) for s in stations)
    for s in stations:
        results["selected_ids"].append([group, mode, s["pos"], s["file"],
                                        " ".join(map(str, s["ids"]))])
    for k, method in enumerate(METHODS):
        tag = [group, mode, method, source]
        for s in stations:
            x = s["fit"][k]
            results["centers"].append([*tag, s["pos"], s["file"], s["ifm"], s["count"],
                                       len(s["ids"]), *x, 2*x[3], s["rms"][k], s["note"]])
        errors = []
        for a, b in combinations(stations, 2):
            ref = abs(Decimal(b["ifm"])-Decimal(a["ifm"]))
            distance = math.dist(a["fit"][k][:3], b["fit"][k][:3])
            error = distance - float(ref)
            errors.append(error)
            results["pairs"].append([*tag, a["pos"], b["pos"], ref, distance,
                                     error, int(abs(error) <= 0.3)])
        e = np.array(errors)
        surface = math.sqrt(sum(s["rms"][k]**2 * len(s["ids"]) for s in stations)/total)
        results["summary"].append([*tag, len(stations), sum(s["count"] for s in stations),
                                   total, surface, len(e), np.mean(e), np.mean(abs(e)),
                                   math.sqrt(np.mean(e*e)), max(abs(e)), int(sum(abs(e) <= 0.3))])


BASE = ["group", "coordinates", "method", "source"]
HEADERS = {
    "nist": ["case", "method", "n", "used", *("ref_"+p for p in PARAMS), *PARAMS,
             "center_error_mm", "abs_radius_error_mm", "pass_both"],
    "centers": BASE + ["pos", "file", "ifm_mm", "n", "used", *PARAMS, "diameter_mm",
                       "surface_rms_mm", "input_handling"],
    "pairs": BASE + ["pos_a", "pos_b", "ifm_gap_mm", "center_gap_mm", "error_mm", "within_0.3mm"],
    "summary": BASE + ["stations", "n", "used", "surface_rms_mm", "pairs", "mean_mm",
                       "mae_mm", "pair_rms_mm", "max_abs_mm", "within_0.3mm"],
    "selected_ids": ["group", "coordinates", "pos", "file", "point_ids"],
}


def check_csv(got, expected):
    # Allow tiny cross-platform rounding differences only in fitted quantities.
    with expected.open(encoding="utf-8") as fp:
        saved = list(csv.reader(fp))
    with got.open(encoding="utf-8") as fp:
        current = list(csv.reader(fp))
    if len(saved) != len(current) or saved[0] != current[0]:
        raise ValueError(f"Changed table schema or row count: {got.name}")
    for i, (a, b) in enumerate(zip(saved[1:], current[1:]), 2):
        if len(a) != len(b) or len(a) != len(saved[0]):
            raise ValueError(f"{got.name} row {i} incomplete")
        for label, x, y in zip(saved[0], a, b):
            if x == y:
                continue
            if label.endswith("_mm") and math.isclose(float(x), float(y), abs_tol=5e-7, rel_tol=0):
                continue
            raise ValueError(f"{got.name}:{i} {label}: {x} vs {y}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=ROOT / "build")
    parser.add_argument("--compiler", default=os.environ.get("CXX", "g++"))
    parser.add_argument("--check", action="store_true", help="compare with committed results")
    parser.add_argument("--export-xyz", action="store_true",
                        help="write one filtered x,y,z TXT per raw scan and coordinate mode")
    args = parser.parse_args()
    if args.check and args.out.resolve() == (ROOT / "results").resolve():
        parser.error("Use a separate output directory with --check")
    for line in (DATA / "SHA256SUMS").read_text().splitlines():
        digest, name = line.split("  ", 1)
        if hashlib.sha256((DATA / name).read_bytes()).hexdigest() != digest:
            raise ValueError(f"Data integrity check failed: {name}")
    results = {key: [] for key in HEADERS}
    with tempfile.TemporaryDirectory() as folder:
        bins = build(Path(folder), args.compiler)
        results["nist"] = benchmark(bins)
        for name, records in groups():
            print(f"{name}: {len(records)} scans", flush=True)
            measured(bins, name, records, results, args.out / "selected" if args.export_xyz else None)
    series = DATA / "20261218"
    if not list(series.glob("*.txt")):
        print("20261218: recompute spacing from archived fits only")
        archive = json.loads((series / "fit_snapshot.json").read_text())
        for mode, stations in archive.items():
            report("20261218", mode, stations, results, "snapshot")
    args.out.mkdir(parents=True, exist_ok=True)
    for key, header in HEADERS.items():
        target = args.out / (key+".csv")
        with target.open("w", newline="", encoding="utf-8") as fp:
            writer = csv.writer(fp, lineterminator="\n")
            writer.writerow(header)
            writer.writerows(results[key])
        if args.check:
            check_csv(target, ROOT / "results" / target.name)
    print("Verified results." if args.check else "Wrote CSV results.")


if __name__ == "__main__":
    main()
