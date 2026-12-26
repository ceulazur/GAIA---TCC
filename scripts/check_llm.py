
"""Checks that GAIA can talk to a language model."""

import _bootstrap
import argparse
import json
import time

from dotenv import load_dotenv
from gaia.llm import LLM


def main():

    load_dotenv()

    parser = argparse.ArgumentParser(
        description="Checks the connection to the language model."
    )

    parser.add_argument(
        "--llm",
        required=True,
        choices=["gemini", "ollama"]
    )

    args = parser.parse_args()

    print("=== GAIA: LANGUAGE MODEL CHECK ===")
    print("Backend:", args.llm)

    llm = LLM(backend=args.llm)

    prompt = """
    Translate the anatomical term "dente molar"
    into English.

    Return only a JSON object with the keys:
    - original
    - normalized
    """

    print("\nSending a request to the model...")

    start = time.perf_counter()

    response = llm.complete_json(
        prompt=prompt,
        system="You are a scientific metadata assistant."
    )

    elapsed = time.perf_counter() - start

    print("\nAnswer:")

    print(json.dumps(
        response,
        indent=2,
        ensure_ascii=False
    ))

    print(f"\nTime: {elapsed:.2f} seconds")

    if isinstance(response, dict) and all(
        key in response
        for key in ("original", "normalized")
    ):
        print("\nConnection: OK")
    else:
        print("\nConnection: the answer is not in the expected format.")


if __name__ == "__main__":
    main()
