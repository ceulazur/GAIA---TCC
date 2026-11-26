# Metodologia experimental

## Objetivo

Avaliar preliminarmente a viabilidade da curadoria, a concordância com um gabarito, a preservação e o reconhecimento estrutural. Não se pretende demonstrar superioridade estatística.

## Dados e gabarito

O GOLD foi construído a partir de AADR v66.p1 em formato JANNO, com 50 registros elegíveis, 16 de desenvolvimento e 34 de teste. Os seis atributos são Genetic_Sex, Date_BC_AD_Median, Country, Latitude, Longitude e Source_Tissue. O identificador é Poseidon_ID. O mapeamento anatômico de referência utiliza Uberon. O gabarito não possui validação especializada independente integral; regras compartilhadas podem favorecer a abordagem determinística.

CLEAN conserva os valores textuais de entrada, sem o ID anatômico de referência. LAMA introduz perturbações com seed 42 e severidades nominais 10%, 30% e 60%. Os logs registram 44, 104 e 183 eventos nos 50 registros; não são necessariamente contagens de células efetivamente alteradas. A avaliação filtra a partição de teste.

| Categoria | Perturbação |
|---|---|
| E1 | Ausência |
| E2 | Cronologia |
| E3 | Sexo |
| E4 | País |
| E5 | Coordenadas |
| E6 | Erro tipográfico |
| E7 | Tradução anatômica |
| E8 | Ruído textual |

## Condições disponíveis

| Condição | Configuração |
|---|---|
| B0 | Regras, sem Curador e sem LLM |
| B1 | LLM único |
| B2 | GAIA híbrido completo |
| A1 | Sem Curador |
| A2 | Sem LLM no Normalizador |
| A3 | Sem LLM no Ontológico |

As evidências principais anteriores são B0/B2 no LAMA médio e B2 no CLEAN. As demais condições são propostas para ampliação, não resultados já obtidos. A comparação B0/B2 não isola o efeito do LLM.

## Métricas

Acurácia: células finais concordantes / células elegíveis. Precisão: intervenções corretas / intervenções realizadas. Recall: necessidades resolvidas / necessidades identificadas pelo gabarito. F1: média harmônica de precisão e recall. Regressão: valores inicialmente corretos que se tornam discordantes / inicialmente corretos. Ausências são avaliadas separadamente. Para anatomia, compara-se o ID de saída com o ID de referência; texto de origem não equivale a enriquecimento concluído. IDs inexistentes são avaliados separadamente da concordância semântica. Denominadores nulos não devem ser convertidos em zero.

O executor utiliza indicadores FAIR operacionais agregados; a CLI detalhada produz evidências descritivas. Nenhum deles constitui certificação FAIR.

## Avaliações complementares

Reconhecimento estrutural: comparar propostas com gabarito de colunas, distinguindo REVIEW_REQUIRED de aplicação automática. Demonstração funcional: AADR e NCBI SRA, com análise de atributos ativos, diagnósticos e preservação. Testes automatizados: registrar saída pytest e XML. Não confundir testes unitários com validação científica.

## Protocolo e ameaças

Fixar versão, entradas, ontologia, modelo e partição; preservar cache e todas as rodadas. Registrar falhas e latência de chamadas separadamente do tempo total. Não selecionar a melhor rodada retrospectivamente. O tamanho amostral, seleção do GOLD, inspeção prévia do teste, dependência de API e ausência de validação independente limitam as conclusões. Novas rodadas sobre o mesmo teste são exploratórias, não validação externa independente.
