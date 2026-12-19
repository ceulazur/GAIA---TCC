"""Auditoria de "rawness" de FASTQ de DNA antigo integrada ao GAIA.

O GAIA cura metadados descritivos; este subpacote acrescenta a
proveniência do *dado de leitura*: o FASTQ público é realmente bruto
ou é uma exportação de leituras já mapeadas, filtradas ou deduplicadas?

Módulos (somente biblioteca padrão, exceto ``agent``):

- ``scan``      leitura do início de um FASTQ (Tier 2, sem referência)
- ``markers``   marcadores de ordem/mapeamento de uma amostra mapeada (Tier 3)
- ``rules``     classificador RULES_v1 (R0-R4, modificadores, transformador)
- ``registry``  chamadas prévias (pilot v0, rawaudit v1, AADR, triagem de metadados)
- ``tags``      vocabulário controlado de tags e papel para o nf-core/eager
- ``guard``     bloqueio pré-eager: impede misturar exportações mapeadas com leituras brutas
- ``agent``     agente GAIA que anexa as tags aos registros curados (usa pandas)
- ``cli``       ``python -m gaia.rawness {scan,classify,tag,guard}``
"""

RULES_VERSION = "v1"
TAGGER_VERSION = "0.1.0"
