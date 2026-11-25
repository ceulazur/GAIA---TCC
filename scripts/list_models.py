
"""Lista os modelos Gemini disponiveis via API."""

import os
import requests

from dotenv import load_dotenv


def main():

    load_dotenv()

    api_key = os.getenv("GEMINI_API_KEY")

    if not api_key:
        raise RuntimeError(
            "GEMINI_API_KEY nao configurada no .env."
        )

    url = "https://generativelanguage.googleapis.com/v1beta/models"

    params = {"pageSize": 100}

    print("=== MODELOS GEMINI DISPONIVEIS ===\n")

    while True:

        response = requests.get(
            url,
            headers={"x-goog-api-key": api_key},
            params=params,
            timeout=30
        )

        response.raise_for_status()

        data = response.json()

        for model in data.get("models", []):

            methods = model.get(
                "supportedGenerationMethods", []
            )

            if "generateContent" in methods:
                print(
                    model["name"].removeprefix("models/")
                )

        token = data.get("nextPageToken")

        if not token:
            break

        params["pageToken"] = token


if __name__ == "__main__":
    main()
