"""Permite rodar os scripts mesmo sem `pip install -e .` (adiciona src/ ao caminho)."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
