from __future__ import annotations

import csv
import json
from datetime import datetime
from pathlib import Path
from typing import Iterable

from .models import Reading, Thresholds

REQUIRED_COLUMNS = {
    "timestamp",
    "point_id",
    "pressure_mpa",
    "flow_lpm",
    "density_g_cm3",
    "total_volume_l",
}


def read_csv(path: str | Path) -> list[Reading]:
    source = Path(path)
    with source.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        missing = REQUIRED_COLUMNS.difference(reader.fieldnames or [])
        if missing:
            missing_text = ", ".join(sorted(missing))
            raise ValueError(f"CSV is missing required columns: {missing_text}")
        return [_parse_row(row, line_number=index + 2) for index, row in enumerate(reader)]


def read_thresholds(path: str | Path | None) -> dict[str, Thresholds]:
    if path is None:
        return {"default": Thresholds()}

    source = Path(path)
    with source.open("r", encoding="utf-8") as handle:
        raw = json.load(handle)

    if "default" not in raw:
        raw["default"] = {}

    return {point_id: Thresholds(**values) for point_id, values in raw.items()}


def readings_to_dicts(readings: Iterable[Reading]) -> list[dict[str, object]]:
    return [
        {
            "timestamp": reading.timestamp.isoformat(),
            "point_id": reading.point_id,
            "pressure_mpa": reading.pressure_mpa,
            "flow_lpm": reading.flow_lpm,
            "density_g_cm3": reading.density_g_cm3,
            "total_volume_l": reading.total_volume_l,
        }
        for reading in readings
    ]


def _parse_row(row: dict[str, str], line_number: int) -> Reading:
    try:
        return Reading(
            timestamp=datetime.fromisoformat(row["timestamp"]),
            point_id=row["point_id"].strip(),
            pressure_mpa=float(row["pressure_mpa"]),
            flow_lpm=float(row["flow_lpm"]),
            density_g_cm3=float(row["density_g_cm3"]),
            total_volume_l=float(row["total_volume_l"]),
        )
    except (KeyError, TypeError, ValueError) as exc:
        raise ValueError(f"Invalid reading at line {line_number}: {exc}") from exc

