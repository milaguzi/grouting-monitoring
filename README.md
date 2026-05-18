# Grouting Monitoring

注浆监测系统项目，用于记录、展示和分析注浆施工过程中的压力、流量、累计注浆量、孔位、时间和报警状态等数据。

## Project Goals

- Record grouting pressure and flow data.
- Calculate cumulative grouting volume.
- Detect abnormal pressure or flow changes.
- Generate monitoring curves and reports.
- Preserve sample data and analysis scripts for repeatable research.

## Repository Structure

```text
docs/      Project notes, requirements, and development plan
data/      Sample or anonymized monitoring data
src/       Source code
tests/     Tests
```

## Quick Start

```powershell
python -m venv .venv
.\.venv\Scripts\Activate.ps1
pip install -r requirements.txt
python src/analyze_sample.py
```

## Current Status

This repository currently contains the initial project structure and a small sample dataset. The next development step is to define the real data format and build the first monitoring visualization.

