"""Lets the scripts run without `pip install -e .` (adds src/ to the path)."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
