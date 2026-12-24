"""Point records and interferometer metadata for the released scans."""
from collections import defaultdict
from decimal import Decimal
from pathlib import Path
import re

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
# External interferometer readings in station order (mm).
SECOND_SERIES = ("-299.9016", "-0.0284", "299.8444")


def groups():
    result = defaultdict(list)
    for folder in ("30M", "1M_15", "1M_7599", "multirange", "nofocus2", "20261218"):
        files = list((DATA / folder).glob("*.txt"))
        if folder == "20261218":
            files.sort(key=lambda p: Decimal(p.stem))
            expected = ["0.0011", "99.9472", "199.9145", "299.8800", "399.8374"]
            if files and [p.stem for p in files] != expected:
                raise ValueError("Expected the five complete 20261218 scan files")
        for index, path in enumerate(files, 1):
            fields = path.stem.split("_")
            group, count = folder, 625
            if folder == "20261218":
                pos, reading = index, fields[0]
            elif folder == "multirange":
                distance, pos, count, reading = fields
                group = f"multi_{distance}_{count}"
            elif folder == "nofocus2":
                pos, count = fields
                reading = SECOND_SERIES[int(pos) - 1]
                group = f"nf2_{count}"
            else:
                # Some files have a series prefix. The reading is always the last token.
                pos, reading = fields[1 if folder == "1M_7599" else 0], fields[-1]
            result[group].append((int(pos), Decimal(reading), path, int(count)))
    for group, records in sorted(result.items()):
        records.sort()
        if [r[0] for r in records] != list(range(1, len(records) + 1)):
            raise ValueError(f"Invalid station sequence in {group}")
        yield group, records


def read_scan(path, count):
    """Read the original bytes without editing the acquisition files."""
    text = path.read_text(encoding="utf-8-sig")
    lines = text.splitlines()
    note = "as_recorded"
    if path.name == "4_299.8864.txt":
        # The complete P435 occurs in the middle of P430's Y field.
        p430, p435 = lines[429].split("P435,")
        lines[429:431] = [p430 + lines[430], "P435," + p435]
        note = "restore_P430_and_P435"
    elif path.name == "15m_1_100_0.txt":
        # An earlier scan precedes the requested 100-point record.
        lines = lines[-100:]
        note = "last_P1_to_P100"
    elif path.name == "1m_3_2500_-399.8520.txt":
        # The final block starts at P2. Never synthesize a point.
        lines = lines[-2499:]
        note = "last_P2_to_P2500"
    elif path.parent.name == "20261218":
        records = [v.strip() for v in re.split(r"(?=P\d+,)", text) if v.strip()]
        if len(records) != len(lines):
            note = "split_adjacent_records"
        lines = records
    rows = []
    for line in lines:
        key, *values = line.strip().split(",")
        if not re.fullmatch(r"P[1-9]\d*", key) or len(values) != 6:
            raise ValueError(f"{path.name}: malformed record {line!r}")
        rows.append((int(key[1:]), *map(float, values)))
    rows.sort()
    ids = [r[0] for r in rows]
    start = 2 if note == "last_P2_to_P2500" else 1
    if ids != list(range(start, count + 1)):
        raise ValueError(f"{path.name}: inconsistent point numbers")
    a = np.array(rows)[:, 1:]
    if not np.isfinite(a).all() or np.any(a[:, 2] <= 0):
        raise ValueError(f"{path.name}: invalid range or coordinate")
    clouds = {"xyz": a[:, 3:]}
    # The older multirange instrument has different encoder zeros and scaling.
    if path.parent.name != "multirange":
        h, v = np.deg2rad(a[:, :2].T)
        clouds["polar"] = a[:, 2, None] * np.column_stack(
            (np.cos(v) * np.cos(h), np.cos(v) * np.sin(h), -np.sin(v)))
    return ids, clouds, note
