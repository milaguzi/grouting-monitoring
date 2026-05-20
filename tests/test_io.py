from pathlib import Path

from grouting_monitoring.io import read_csv, read_thresholds


def test_read_csv_parses_required_columns(tmp_path: Path):
    csv_path = tmp_path / "readings.csv"
    csv_path.write_text(
        "\n".join(
            [
                "timestamp,point_id,pressure_mpa,flow_lpm,density_g_cm3,total_volume_l",
                "2026-05-18T09:00:00,ZJ-01,0.82,32.5,1.52,1200",
            ]
        ),
        encoding="utf-8",
    )

    readings = read_csv(csv_path)

    assert len(readings) == 1
    assert readings[0].point_id == "ZJ-01"


def test_read_thresholds_includes_default(tmp_path: Path):
    config_path = tmp_path / "thresholds.json"
    config_path.write_text('{"ZJ-01": {"pressure_max_mpa": 1.2}}', encoding="utf-8")

    thresholds = read_thresholds(config_path)

    assert "default" in thresholds
    assert thresholds["ZJ-01"].pressure_max_mpa == 1.2

