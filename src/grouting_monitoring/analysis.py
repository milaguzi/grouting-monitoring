from __future__ import annotations

from dataclasses import dataclass
from datetime import datetime, timedelta
from itertools import groupby
from operator import attrgetter

from .models import Alert, Reading, Thresholds, WindowMetric


@dataclass(frozen=True)
class MonitoringReport:
    metrics: list[WindowMetric]
    alerts: list[Alert]

    @property
    def has_alerts(self) -> bool:
        return bool(self.alerts)


def analyze_readings(
    readings: list[Reading],
    thresholds_by_point: dict[str, Thresholds] | None = None,
    window_minutes: int = 10,
) -> MonitoringReport:
    thresholds_by_point = thresholds_by_point or {"default": Thresholds()}
    ordered = sorted(readings, key=lambda item: (item.point_id, item.timestamp))

    alerts = _evaluate_alerts(ordered, thresholds_by_point)
    metrics = _window_metrics(ordered, window_minutes=window_minutes)
    return MonitoringReport(metrics=metrics, alerts=alerts)


def _evaluate_alerts(
    readings: list[Reading],
    thresholds_by_point: dict[str, Thresholds],
) -> list[Alert]:
    alerts: list[Alert] = []

    for point_id, point_readings_iter in groupby(readings, key=attrgetter("point_id")):
        point_readings = list(point_readings_iter)
        thresholds = thresholds_by_point.get(point_id, thresholds_by_point["default"])
        previous: Reading | None = None

        for reading in point_readings:
            alerts.extend(_single_reading_alerts(reading, thresholds))
            if previous is not None:
                volume_jump = reading.total_volume_l - previous.total_volume_l
                if volume_jump > thresholds.volume_jump_max_l:
                    alerts.append(
                        Alert(
                            timestamp=reading.timestamp,
                            point_id=reading.point_id,
                            level="warning",
                            code="volume_jump",
                            message="累计注入量在相邻采样间隔内突增",
                            value=volume_jump,
                            threshold=thresholds.volume_jump_max_l,
                        )
                    )
            previous = reading

    return alerts


def _single_reading_alerts(reading: Reading, thresholds: Thresholds) -> list[Alert]:
    checks = [
        (
            reading.pressure_mpa < thresholds.pressure_min_mpa,
            "pressure_low",
            "压力低于下限",
            reading.pressure_mpa,
            thresholds.pressure_min_mpa,
        ),
        (
            reading.pressure_mpa > thresholds.pressure_max_mpa,
            "pressure_high",
            "压力高于上限",
            reading.pressure_mpa,
            thresholds.pressure_max_mpa,
        ),
        (
            reading.flow_lpm < thresholds.flow_min_lpm,
            "flow_low",
            "流量低于下限",
            reading.flow_lpm,
            thresholds.flow_min_lpm,
        ),
        (
            reading.flow_lpm > thresholds.flow_max_lpm,
            "flow_high",
            "流量高于上限",
            reading.flow_lpm,
            thresholds.flow_max_lpm,
        ),
        (
            reading.density_g_cm3 < thresholds.density_min_g_cm3,
            "density_low",
            "浆液密度低于下限",
            reading.density_g_cm3,
            thresholds.density_min_g_cm3,
        ),
        (
            reading.density_g_cm3 > thresholds.density_max_g_cm3,
            "density_high",
            "浆液密度高于上限",
            reading.density_g_cm3,
            thresholds.density_max_g_cm3,
        ),
    ]

    return [
        Alert(
            timestamp=reading.timestamp,
            point_id=reading.point_id,
            level="critical" if code in {"pressure_high", "flow_high"} else "warning",
            code=code,
            message=message,
            value=value,
            threshold=threshold,
        )
        for failed, code, message, value, threshold in checks
        if failed
    ]


def _window_metrics(readings: list[Reading], window_minutes: int) -> list[WindowMetric]:
    if window_minutes <= 0:
        raise ValueError("window_minutes must be greater than 0")

    metrics: list[WindowMetric] = []
    for point_id, point_readings_iter in groupby(readings, key=attrgetter("point_id")):
        point_readings = list(point_readings_iter)
        if not point_readings:
            continue

        window_start = _floor_time(point_readings[0].timestamp, window_minutes)
        bucket: list[Reading] = []
        for reading in point_readings:
            while reading.timestamp >= window_start + timedelta(minutes=window_minutes):
                if bucket:
                    metrics.append(_build_metric(point_id, window_start, window_minutes, bucket))
                    bucket = []
                window_start += timedelta(minutes=window_minutes)
            bucket.append(reading)

        if bucket:
            metrics.append(_build_metric(point_id, window_start, window_minutes, bucket))

    return metrics


def _build_metric(
    point_id: str,
    start: datetime,
    window_minutes: int,
    readings: list[Reading],
) -> WindowMetric:
    pressure_values = [reading.pressure_mpa for reading in readings]
    flow_values = [reading.flow_lpm for reading in readings]
    density_values = [reading.density_g_cm3 for reading in readings]
    volume_delta = readings[-1].total_volume_l - readings[0].total_volume_l
    return WindowMetric(
        point_id=point_id,
        start=start,
        end=start + timedelta(minutes=window_minutes),
        samples=len(readings),
        avg_pressure_mpa=sum(pressure_values) / len(pressure_values),
        max_pressure_mpa=max(pressure_values),
        avg_flow_lpm=sum(flow_values) / len(flow_values),
        volume_delta_l=volume_delta,
        avg_density_g_cm3=sum(density_values) / len(density_values),
    )


def _floor_time(timestamp: datetime, window_minutes: int) -> datetime:
    minute = timestamp.minute - (timestamp.minute % window_minutes)
    return timestamp.replace(minute=minute, second=0, microsecond=0)

