from __future__ import annotations

import argparse
import json
from dataclasses import asdict
from datetime import datetime

from .analysis import analyze_readings
from .io import read_csv, read_thresholds


def main() -> int:
    parser = argparse.ArgumentParser(prog="grouting-monitor")
    subparsers = parser.add_subparsers(dest="command", required=True)

    analyze = subparsers.add_parser("analyze", help="Analyze grouting monitoring CSV data.")
    analyze.add_argument("csv_path")
    analyze.add_argument("--config", default=None, help="JSON threshold config path.")
    analyze.add_argument("--window-minutes", type=int, default=10)

    args = parser.parse_args()
    if args.command == "analyze":
        readings = read_csv(args.csv_path)
        thresholds = read_thresholds(args.config)
        report = analyze_readings(
            readings,
            thresholds_by_point=thresholds,
            window_minutes=args.window_minutes,
        )
        print(json.dumps(_report_to_json(report), ensure_ascii=False, indent=2))
        return 1 if report.has_alerts else 0

    return 0


def _report_to_json(report) -> dict[str, object]:
    return {
        "metrics": [_serialize_dataclass(metric) for metric in report.metrics],
        "alerts": [_serialize_dataclass(alert) for alert in report.alerts],
    }


def _serialize_dataclass(value) -> dict[str, object]:
    raw = asdict(value)
    return {
        key: field_value.isoformat() if isinstance(field_value, datetime) else field_value
        for key, field_value in raw.items()
    }


if __name__ == "__main__":
    raise SystemExit(main())

