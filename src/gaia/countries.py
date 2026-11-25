"""Países: converte nomes/siglas para ISO 3166-1 alfa-3 usando uma tabela local (sem internet)."""
import csv
import difflib
from pathlib import Path

from .textutil import clean, norm_key

_CSV = Path(__file__).parent / "data" / "countries.csv"

# Apelidos comuns que não estão na tabela principal. Acrescente os seus.
ALIASES = {
    "czech republic": "CZE", "russian federation": "RUS", "usa": "USA", "us": "USA",
    "united states of america": "USA", "uk": "GBR", "great britain": "GBR", "england": "GBR",
    "scotland": "GBR", "wales": "GBR", "northern ireland": "GBR", "turkiye": "TUR",
    "ivory coast": "CIV", "burma": "MMR", "swaziland": "SWZ", "macedonia": "MKD",
    "holland": "NLD", "korea": "KOR", "republic of korea": "KOR", "viet nam": "VNM",
    "democratic republic of congo": "COD", "drc": "COD", "cape verde": "CPV",
    "east timor": "TLS", "palestinian territory": "PSE", "syrian arab republic": "SYR",
}


class _Table:
    def __init__(self):
        self.by_iso3, self.by_iso2, self.by_name = {}, {}, {}
        with open(_CSV, encoding="utf-8", newline="") as f:
            for row in csv.DictReader(f):
                self.by_iso3[row["iso3"]] = row["name"]
                self.by_iso2[row["iso2"]] = row["iso3"]
                self.by_name[norm_key(row["name"])] = row["iso3"]


_T = None


def _table() -> _Table:
    global _T
    if _T is None:
        _T = _Table()
    return _T


def iso3_valid(code: str) -> bool:
    return code in _table().by_iso3


def country_name(iso3: str) -> str:
    return _table().by_iso3.get(iso3, "")


def all_iso3() -> list:
    return sorted(_table().by_iso3)


def country_to_iso3(text, fuzzy: bool = True):
    """Devolve o código ISO3 ou None. `fuzzy=True` tolera pequenos erros de digitação."""
    raw = clean(text)
    if not raw:
        return None
    t = _table()
    up = raw.upper()
    if len(up) == 3 and up in t.by_iso3:
        return up
    if len(up) == 2 and up in t.by_iso2:
        return t.by_iso2[up]
    k = norm_key(raw)
    if k in t.by_name:
        return t.by_name[k]
    if k in ALIASES:
        return ALIASES[k]
    if fuzzy and len(k) >= 4:
        universe = {**t.by_name, **ALIASES}
        m = difflib.get_close_matches(k, list(universe), n=1, cutoff=0.85)
        if m:
            return universe[m[0]]
    return None
