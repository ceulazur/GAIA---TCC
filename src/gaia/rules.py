
"""Regras determinísticas de normalização e validação do GAIA.

Servem como baseline B0 e como primeira tentativa de
normalização dos agentes, sem utilização de LLM.

As regras corrigem problemas de representação, mas não
devem inferir informações científicas desconhecidas.
"""

import re
import math

from .countries import country_to_iso3, iso3_valid

# Contrato interno do GAIA; não equivale à validação de um .janno.
COUNTRY_TARGET_STANDARD = "ISO 3166-1 alpha-3"
from .textutil import clean, strip_accents


# ============================================================
# 1. SEXO GENÉTICO
# ============================================================

SEX_MAP = {
    "m": "M",
    "male": "M",
    "man": "M",
    "masc": "M",
    "masculino": "M",
    "homem": "M",
    "macho": "M",
    "xy": "M",
    "\u2642": "M",

    "f": "F",
    "female": "F",
    "woman": "F",
    "fem": "F",
    "feminino": "F",
    "mulher": "F",
    "femea": "F",
    "xx": "F",
    "\u2640": "F",

    "u": "U",
    "unknown": "U",
    "unk": "U",
    "desconhecido": "U",
    "indeterminado": "U",
}


def norm_sex(value):
    """Normaliza representações de sexo genético."""

    c = strip_accents(clean(value)).casefold().rstrip(".")

    return SEX_MAP.get(c)


# ============================================================
# 2. CRONOLOGIA
# ============================================================

_YEAR_RE = re.compile(
    r"(?:(ad|ce|bce|bc|bp|a\.?\s?c\.?|d\.?\s?c\.?)\s*)?"
    r"(-?\d{1,6})(?:[.,]0+)?"
    r"\s*(ad|ce|bce|bc|bp|a\.?\s?c\.?|d\.?\s?c\.?)?"
)

_YEAR_OK = re.compile(r"-?\d{1,6}")


def normalize_era(era):
    """Normaliza abreviações de eras cronológicas."""

    if era is None:
        return None

    era = re.sub(r"[.\s]", "", era.casefold())

    if era in {"bc", "bce", "ac"}:
        return "BC"

    if era in {"ad", "ce", "dc"}:
        return "AD"

    if era == "bp":
        return "BP"

    return None


def norm_year(value):
    """Normaliza anos calendários sem converter idades BP.

    Exemplos:
        1200 BC -> -1200
        1500 AD -> 1500
        -1200   -> -1200
        3150 BP -> None

    Idades BP exigem conhecimento sobre o tipo de datação
    e não devem ser convertidas automaticamente.
    """

    c = clean(value).casefold()

    m = _YEAR_RE.fullmatch(c)

    if not m:
        return None

    prefix = normalize_era(m.group(1))
    suffix = normalize_era(m.group(3))

    # Eras contraditórias.
    if prefix and suffix and prefix != suffix:
        return None

    era = prefix or suffix
    n = int(m.group(2))

    # Não converter idades BP automaticamente.
    if era == "BP":
        return None

    if era == "BC":
        return str(-abs(n))

    if era == "AD":

        if n < 0:
            return None

        return str(n)

    return str(n)


# ============================================================
# 3. COORDENADAS GEOGRÁFICAS
# ============================================================

_DEC_RE = re.compile(
    r"([+-]?\d+(?:[.,]\d+)?)"
    r"\s*\u00b0?\s*([nsewNSEW])?"
)

_DMS_RE = re.compile(
    r"(\d+)\s*\u00b0\s*"
    r"(\d+)\s*['\u2032]\s*"
    r"(?:(\d+(?:[.,]\d+)?)"
    r"\s*(?:\"|\u2033|'')\s*)?"
    r"([nsewNSEW])"
)

_COORD_OK = re.compile(r"-?\d+(?:\.\d+)?")


def parse_coord_float(value):
    """Interpreta coordenadas decimais ou em graus,
    minutos e segundos.

    Não verifica os limites específicos de latitude
    e longitude.

    Retorna None quando o formato é inválido.
    """

    c = clean(value)

    if not c:
        return None

    # --------------------------------------------------------
    # Graus, minutos e segundos (DMS)
    # --------------------------------------------------------

    m = _DMS_RE.fullmatch(c)

    if m:

        degrees = float(m.group(1))
        minutes = float(m.group(2))

        seconds = (
            float(m.group(3).replace(",", "."))
            if m.group(3)
            else 0.0
        )

        hemisphere = m.group(4).upper()

        # Minutos e segundos devem ser inferiores a 60.
        if not (
            math.isfinite(degrees)
            and 0 <= minutes < 60
            and 0 <= seconds < 60
        ):
            return None

        v = (
            degrees
            + minutes / 60
            + seconds / 3600
        )

        if hemisphere in {"S", "W"}:
            return -v

        return v

    # --------------------------------------------------------
    # Graus decimais
    # --------------------------------------------------------

    m = _DEC_RE.fullmatch(c)

    if m:

        number = m.group(1)

        v = float(number.replace(",", "."))

        if not math.isfinite(v):
            return None

        hemisphere = (m.group(2) or "").upper()

        # Evita sinais explicitamente contraditórios.
        if number.startswith("-") and hemisphere in {"N", "E"}:
            return None

        if number.startswith("+") and hemisphere in {"S", "W"}:
            return None

        if hemisphere in {"S", "W"}:
            return -abs(v)

        if hemisphere in {"N", "E"}:
            return abs(v)

        return v

    return None


def norm_coord(value, lo, hi):
    """Normaliza coordenadas e verifica seus limites.

    Latitude:  -90 a 90
    Longitude: -180 a 180

    Preserva a precisão das coordenadas decimais originais.
    """

    c = clean(value)

    v = parse_coord_float(c)

    if v is None or not (lo <= v <= hi):
        return None

    # Identifica o hemisfério, quando informado.
    hemisphere_match = re.search(r"([NSEW])$", c, re.IGNORECASE)

    if hemisphere_match:

        hemisphere = hemisphere_match.group(1).upper()

        # Latitude aceita somente Norte e Sul.
        if lo == -90 and hi == 90:

            if hemisphere not in {"N", "S"}:
                return None

        # Longitude aceita somente Leste e Oeste.
        if lo == -180 and hi == 180:

            if hemisphere not in {"E", "W"}:
                return None

    # Preserva as casas decimais dos valores originais.
    decimal_match = _DEC_RE.fullmatch(c)

    if decimal_match:

        number = decimal_match.group(1).replace(",", ".")

        unsigned = number.lstrip("+-")

        if v < 0:
            return "-" + unsigned

        return unsigned

    # Conversão de DMS para graus decimais.
    return f"{v:.10f}".rstrip("0").rstrip(".")


def is_swapped(lat_raw, lon_raw) -> bool:
    """Detecta uma possível troca de latitude e longitude.

    A detecção representa uma hipótese de inconsistência,
    não uma confirmação de que os valores foram trocados.
    """

    lat = parse_coord_float(lat_raw)
    lon = parse_coord_float(lon_raw)

    return (
        lat is not None
        and lon is not None
        and 90 < abs(lat) <= 180
        and abs(lon) <= 90
    )


DATE_FIELDS = (
    "Date_BC_AD_Start",
    "Date_BC_AD_Median",
    "Date_BC_AD_Stop",
)


def is_interval_inconsistent(row) -> bool:
    """Início, mediana e fim fora de ordem (só com os três em anos inteiros)."""

    try:
        start, median, stop = (int(str(row[f])) for f in DATE_FIELDS)
    except (KeyError, TypeError, ValueError):
        return False

    return not start <= median <= stop


def row_holds(row, blocked=()) -> dict:
    """Campos que não podem ser alterados neste registro: {campo: (regra, motivo)}.

    Verificações entre campos. Só retêm o valor original para revisão;
    nunca trocam coordenadas nem reordenam datas.
    """

    holds = {}

    if is_swapped(row.get("Latitude"), row.get("Longitude")):
        why = "Possível inversão de coordenadas; revisão humana necessária."
        holds.update({f: ("POSSIBLE_SWAP", why) for f in ("Latitude", "Longitude")})

    if not set(DATE_FIELDS) & set(blocked) and is_interval_inconsistent(row):
        why = "Início, mediana e fim fora de ordem; revisão humana necessária."
        holds.update({f: ("DATE_INTERVAL", why) for f in DATE_FIELDS})

    return holds


# ============================================================
# 4. NORMALIZAÇÃO POR TIPO DE CAMPO
# ============================================================

def normalize_value(field, value):
    """Aplica a regra determinística correspondente ao campo.

    Retorna None quando não existe uma transformação
    suficientemente definida pelas regras.
    """

    # --------------------------------------------------------
    # Campos enumerados
    # --------------------------------------------------------

    if field.kind == "enum":

        c = clean(value)

        if c in field.values:
            return c

        if c.upper() in field.values:
            return c.upper()

        if set(field.values) == {"M", "F", "U"}:
            return norm_sex(c)

        return None

    # --------------------------------------------------------
    # Anos calendários
    # --------------------------------------------------------

    if field.kind == "year":
        return norm_year(value)

    # --------------------------------------------------------
    # Países
    # --------------------------------------------------------

    if field.kind == "country":

        # Formato interno ISO3, não conformidade com o esquema de origem.
        # Não resolver automaticamente nomes ambíguos.
        if clean(value).casefold() == "korea":
            return None

        # Busca exata, sem aproximação textual.
        return country_to_iso3(
            value,
            fuzzy=False
        )

    # --------------------------------------------------------
    # Coordenadas
    # --------------------------------------------------------

    if field.kind == "coord":

        lo = (
            field.min
            if field.min is not None
            else -1e9
        )

        hi = (
            field.max
            if field.max is not None
            else 1e9
        )

        return norm_coord(value, lo, hi)

    return None


# ============================================================
# 5. VALIDAÇÃO DOS FORMATOS-ALVO
# ============================================================

def is_valid_target(field, value, onto=None) -> bool:
    """Verifica a conformidade com o formato-alvo.

    A validade formal não implica que a informação
    seja cientificamente verdadeira ou semanticamente correta.
    """

    v = clean(value)

    if not v:
        return False

    # Campos enumerados.
    if field.kind == "enum":
        return v in field.values

    # Anos calendários.
    if field.kind == "year":
        return bool(_YEAR_OK.fullmatch(v))

    # Códigos de países.
    if field.kind == "country":
        return iso3_valid(v)

    # Coordenadas geográficas.
    if field.kind == "coord":

        if not _COORD_OK.fullmatch(v):
            return False

        x = float(v)

        if not math.isfinite(x):
            return False

        return (
            (field.min is None or x >= field.min)
            and
            (field.max is None or x <= field.max)
        )

    # Identificadores ontológicos.
    if field.kind == "ontology":

        return bool(
            onto is not None
            and onto.has(v)
        )

    return True
