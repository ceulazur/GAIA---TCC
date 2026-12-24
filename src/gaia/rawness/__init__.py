"""Auditoria de "rawness" de FASTQ de DNA antigo integrada ao GAIA.

O GAIA cura metadados descritivos; este subpacote acrescenta a
proveniência do *dado de leitura*: o FASTQ público é realmente bruto
ou é uma exportação de leituras já mapeadas, filtradas ou deduplicadas?

Módulos (somente biblioteca padrão, exceto ``agent``):

- ``scan``      leitura do início de um FASTQ (Tier 2, sem referência)
- ``markers``   marcadores de ordem/mapeamento de uma amostra mapeada (Tier 3)
- ``rules``     classificador RULES_v1 (R0-R4, modificadores, transformador)
- ``scout``     Archive Scout: registros ENA/SRA por run, com cache (Tier 0)
- ``planner``   decide até que tier cada run precisa ir e registra o custo
- ``linker``    liga runs aos indivíduos da tabela pelos nomes, ou se abstém
- ``consistency`` Consistency Auditor: rótulos (UDG, captura, layout, FASTQ) contra as leituras
- ``registry``  chamadas prévias (pilot v0, rawaudit v1, AADR, triagem de metadados)
- ``tags``      vocabulário controlado de tags e papel para o nf-core/eager
- ``guard``     bloqueio pré-eager: impede misturar exportações mapeadas com leituras brutas
- ``agent``     agente GAIA que anexa as tags aos registros curados (usa pandas)
- ``cli``       ``python -m gaia.rawness {scout,link,plan,scan,classify,tag,check,guard}``
"""

TAGGER_VERSION = "0.2.0"
