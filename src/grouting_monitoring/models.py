from __future__ import annotations

from dataclasses import dataclass
from datetime import datetime


@dataclass(frozen=True)
class Reading:
    timestamp: datetime
    point_id: str
    pressure_mpa: float
    flow_lpm: float
    density_g_cm3: float
    total_volume_l: float


@dataclass(frozen=True)
class Thresholds:
    pressure_min_mpa: float = 0.2
    pressure_max_mpa: float = 1.5
    flow_min_lpm: float = 5.0
    flow_max_lpm: float = 80.0
    density_min_g_cm3: float = 1.2
    density_max_g_cm3: float = 1.8
    volume_jump_max_l: float = 500.0


@dataclass(frozen=True)
class Alert:
    timestamp: datetime
    point_id: str
    level: str
    code: str
    message: str
    value: float
    threshold: float


@dataclass(frozen=True)
class WindowMetric:
    point_id: str
    start: datetime
    end: datetime
    samples: int
    avg_pressure_mpa: float
    max_pressure_mpa: float
    avg_flow_lpm: float
    volume_delta_l: float
    avg_density_g_cm3: float

