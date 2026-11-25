"""Normalização de países para ISO 3166-1 alfa-3.

Utiliza uma tabela local e aliases explícitos.
Não depende de serviços externos.
"""

import csv
import difflib

from pathlib import Path

from .textutil import clean, norm_key


_CSV = Path(__file__).parent / "data" / "countries.csv"


# ============================================================
# Aliases internacionais
# ============================================================

ALIASES = {
    "czech republic": "CZE",
    "russian federation": "RUS",
    "usa": "USA",
    "us": "USA",
    "united states of america": "USA",
    "uk": "GBR",
    "great britain": "GBR",
    "england": "GBR",
    "scotland": "GBR",
    "wales": "GBR",
    "northern ireland": "GBR",
    "turkiye": "TUR",
    "ivory coast": "CIV",
    "burma": "MMR",
    "swaziland": "SWZ",
    "holland": "NLD",
    "republic of korea": "KOR",
    "south korea": "KOR",
    "north korea": "PRK",
    "viet nam": "VNM",
    "democratic republic of congo": "COD",
    "democratic republic of the congo": "COD",
    "republic of the congo": "COG",
    "drc": "COD",
    "cape verde": "CPV",
    "east timor": "TLS",
    "palestinian territory": "PSE",
    "syrian arab republic": "SYR",
}


# ============================================================
# Aliases em português
# ============================================================

PORTUGUESE_ALIASES = {
    "Brasil": "BRA",
    "Alemanha": "DEU",
    "França": "FRA",
    "Itália": "ITA",
    "Espanha": "ESP",
    "Portugal": "PRT",
    "Reino Unido": "GBR",
    "Estados Unidos": "USA",
    "Estados Unidos da América": "USA",
    "Canadá": "CAN",
    "México": "MEX",
    "Peru": "PER",
    "Bolívia": "BOL",
    "Colômbia": "COL",
    "Equador": "ECU",
    "Paraguai": "PRY",
    "Uruguai": "URY",
    "Argentina": "ARG",
    "Chile": "CHL",
    "Rússia": "RUS",
    "Ucrânia": "UKR",
    "Polônia": "POL",
    "República Tcheca": "CZE",
    "Tchéquia": "CZE",
    "Eslováquia": "SVK",
    "Eslovênia": "SVN",
    "Hungria": "HUN",
    "Romênia": "ROU",
    "Bulgária": "BGR",
    "Grécia": "GRC",
    "Turquia": "TUR",
    "Áustria": "AUT",
    "Suíça": "CHE",
    "Bélgica": "BEL",
    "Países Baixos": "NLD",
    "Holanda": "NLD",
    "Dinamarca": "DNK",
    "Noruega": "NOR",
    "Suécia": "SWE",
    "Finlândia": "FIN",
    "Islândia": "ISL",
    "Irlanda": "IRL",
    "Estônia": "EST",
    "Letônia": "LVA",
    "Lituânia": "LTU",
    "Croácia": "HRV",
    "Sérvia": "SRB",
    "Macedônia do Norte": "MKD",
    "Albânia": "ALB",
    "Armênia": "ARM",
    "Geórgia": "GEO",
    "Azerbaijão": "AZE",
    "Cazaquistão": "KAZ",
    "Uzbequistão": "UZB",
    "Quirguistão": "KGZ",
    "Tajiquistão": "TJK",
    "Turcomenistão": "TKM",
    "China": "CHN",
    "Japão": "JPN",
    "Coreia do Sul": "KOR",
    "Coreia do Norte": "PRK",
    "Mongólia": "MNG",
    "Índia": "IND",
    "Paquistão": "PAK",
    "Afeganistão": "AFG",
    "Irã": "IRN",
    "Iraque": "IRQ",
    "Síria": "SYR",
    "Líbano": "LBN",
    "Jordânia": "JOR",
    "Arábia Saudita": "SAU",
    "Emirados Árabes Unidos": "ARE",
    "Egito": "EGY",
    "Marrocos": "MAR",
    "Argélia": "DZA",
    "Tunísia": "TUN",
    "Líbia": "LBY",
    "Sudão": "SDN",
    "Etiópia": "ETH",
    "Quênia": "KEN",
    "Tanzânia": "TZA",
    "África do Sul": "ZAF",
    "Nigéria": "NGA",
    "Camarões": "CMR",
    "Moçambique": "MOZ",
    "Angola": "AGO",
    "Cabo Verde": "CPV",
    "Costa do Marfim": "CIV",
    "República Democrática do Congo": "COD",
    "República do Congo": "COG",
    "Austrália": "AUS",
    "Nova Zelândia": "NZL",
    "Indonésia": "IDN",
    "Tailândia": "THA",
    "Vietnã": "VNM",
    "Filipinas": "PHL",
    "Malásia": "MYS",
    "Timor-Leste": "TLS",
}


# Normaliza as chaves dos aliases para permitir
# correspondências independentemente de acentos e caixa.

ALIASES.update({
    norm_key(name): code
    for name, code in PORTUGUESE_ALIASES.items()
})


# Nomes que não permitem determinar um único país
# com segurança suficiente.

AMBIGUOUS_NAMES = {
    norm_key(name)
    for name in (
        "Korea",
        "Coreia",
        "Congo",
        "Macedonia",
        "Macedônia",
    )
}


# ============================================================
# Tabela local ISO
# ============================================================

class _Table:

    def __init__(self):

        self.by_iso3 = {}
        self.by_iso2 = {}
        self.by_name = {}

        with open(
            _CSV,
            encoding="utf-8",
            newline="",
        ) as f:

            for row in csv.DictReader(f):

                self.by_iso3[row["iso3"]] = row["name"]

                self.by_iso2[row["iso2"]] = row["iso3"]

                self.by_name[
                    norm_key(row["name"])
                ] = row["iso3"]


_T = None


def _table() -> _Table:

    global _T

    if _T is None:
        _T = _Table()

    return _T


# ============================================================
# Consultas
# ============================================================

def iso3_valid(code: str) -> bool:

    return code in _table().by_iso3


def country_name(iso3: str) -> str:

    return _table().by_iso3.get(iso3, "")


def all_iso3() -> list:

    return sorted(_table().by_iso3)


# ============================================================
# Normalização
# ============================================================

def country_to_iso3(text, fuzzy: bool = False):

    """Retorna um código ISO3 ou None.

    Correspondências aproximadas são opcionais e
    desabilitadas por padrão.
    """

    raw = clean(text)

    if not raw:
        return None

    t = _table()

    up = raw.upper()

    # Código ISO3 existente.

    if len(up) == 3 and up in t.by_iso3:
        return up

    # Conversão de ISO2 para ISO3.

    if len(up) == 2 and up in t.by_iso2:
        return t.by_iso2[up]

    k = norm_key(raw)

    # Evita resolver nomes ambíguos automaticamente.

    if k in AMBIGUOUS_NAMES:
        return None

    # Correspondência com a tabela oficial local.

    if k in t.by_name:
        return t.by_name[k]

    # Correspondência com aliases explícitos.

    if k in ALIASES:

        code = ALIASES[k]

        if code in t.by_iso3:
            return code

        return None

    # Correspondência aproximada opcional.

    if fuzzy and len(k) >= 4:

        universe = {
            **t.by_name,
            **ALIASES,
        }

        universe = {
            name: code
            for name, code in universe.items()
            if name not in AMBIGUOUS_NAMES
            and code in t.by_iso3
        }

        matches = difflib.get_close_matches(
            k,
            list(universe),
            n=1,
            cutoff=0.85,
        )

        if matches:
            return universe[matches[0]]

    return None