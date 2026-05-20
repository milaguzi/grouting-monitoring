from pathlib import Path

import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
DATA_FILE = ROOT / "data" / "sample_grouting_data.csv"


def main() -> None:
    data = pd.read_csv(DATA_FILE, parse_dates=["timestamp"])

    latest = data.iloc[-1]
    max_pressure = data["pressure_mpa"].max()
    total_volume = data["cumulative_volume_l"].max()
    warnings = data[data["status"] != "normal"]

    print("Grouting monitoring sample summary")
    print(f"Records: {len(data)}")
    print(f"Latest time: {latest['timestamp']}")
    print(f"Max pressure: {max_pressure:.2f} MPa")
    print(f"Total volume: {total_volume:.1f} L")
    print(f"Warnings: {len(warnings)}")


if __name__ == "__main__":
    main()

