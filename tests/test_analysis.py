from datetime import datetime

from grouting_monitoring.analysis import analyze_readings
from grouting_monitoring.models import Reading, Thresholds


def test_analyze_readings_builds_window_metrics():
    readings = [
        Reading(datetime.fromisoformat("2026-05-18T09:00:00"), "ZJ-01", 0.8, 20.0, 1.5, 100.0),
        Reading(datetime.fromisoformat("2026-05-18T09:05:00"), "ZJ-01", 1.0, 22.0, 1.6, 180.0),
        Reading(datetime.fromisoformat("2026-05-18T09:11:00"), "ZJ-01", 0.9, 21.0, 1.5, 230.0),
    ]

    report = analyze_readings(readings, window_minutes=10)

    assert len(report.metrics) == 2
    assert report.metrics[0].samples == 2
    assert report.metrics[0].avg_pressure_mpa == 0.9
    assert report.metrics[0].volume_delta_l == 80.0


def test_analyze_readings_emits_threshold_alerts():
    readings = [
        Reading(datetime.fromisoformat("2026-05-18T09:00:00"), "ZJ-01", 1.7, 90.0, 1.1, 100.0),
        Reading(datetime.fromisoformat("2026-05-18T09:05:00"), "ZJ-01", 1.0, 20.0, 1.4, 700.0),
    ]
    thresholds = {"default": Thresholds(pressure_max_mpa=1.5, flow_max_lpm=80, volume_jump_max_l=300)}

    report = analyze_readings(readings, thresholds_by_point=thresholds)
    codes = {alert.code for alert in report.alerts}

    assert {"pressure_high", "flow_high", "density_low", "volume_jump"}.issubset(codes)

