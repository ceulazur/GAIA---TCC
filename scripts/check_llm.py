
"""Verifica a comunicacao do GAIA com os modelos de linguagem."""

import _bootstrap
import argparse
import json
import time

from dotenv import load_dotenv
from gaia.llm import LLM


def main():

    load_dotenv()

    parser = argparse.ArgumentParser(
        description="Verifica a integracao com o LLM."
    )

    parser.add_argument(
        "--llm",
        required=True,
        choices=["gemini", "ollama"]
    )

    args = parser.parse_args()

    print("=== GAIA - VERIFICACAO DO LLM ===")
    print("Backend:", args.llm)

    llm = LLM(backend=args.llm)

    prompt = """
    Translate the anatomical term "dente molar"
    into English.

    Return only a JSON object with the keys:
    - original
    - normalized
    """

    print("\nEnviando requisicao ao modelo...")

    start = time.perf_counter()

    response = llm.complete_json(
        prompt=prompt,
        system="You are a scientific metadata assistant."
    )

    elapsed = time.perf_counter() - start

    print("\nResposta:")

    print(json.dumps(
        response,
        indent=2,
        ensure_ascii=False
    ))

    print(f"\nTempo: {elapsed:.2f} segundos")

    if isinstance(response, dict) and all(
        key in response
        for key in ("original", "normalized")
    ):
        print("\nIntegracao: OK")
    else:
        print("\nIntegracao: resposta fora do formato esperado.")


if __name__ == "__main__":
    main()
