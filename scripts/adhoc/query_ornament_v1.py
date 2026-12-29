"""Check the public V1 transcript form for #112, 2026-12-29 UTC.

One anonymous human transcript lookup. Preview the request by default.
Check availability only. Never save response pages, credentials or cookies.
Any candidate needs separate manual review against the V1 display.
"""

import argparse

import requests
from bs4 import BeautifulSoup

FORM = "https://rnabiology.ircm.qc.ca/oRNAment/search_by_transcripts/"
RESULTS = FORM + "results/"
TRANSCRIPT = "ENST00000229239"
FIELDS = {
    "speciesRadio": "Homo_sapiens",
    "StatusRadio": "1",
    "IDtypeRadio": "ENST",
    "search": TRANSCRIPT,
}


def read_page(response: requests.Response, limit: int) -> bytes:
    if response.status_code != 200:
        raise ValueError(f"Expected HTTP 200, received HTTP {response.status_code}")
    media_type = response.headers.get("Content-Type", "").partition(";")[0].strip().lower()
    if media_type != "text/html":
        raise ValueError(f"Expected text/html, received media type {media_type[:80]!r}")
    data = bytearray()
    for chunk in response.iter_content(64 * 1024):
        data.extend(chunk)
        if len(data) > limit:
            raise ValueError("Response exceeds the single-query limit")
    return bytes(data)


def form_token(data: bytes) -> str:
    soup = BeautifulSoup(data, "html.parser")
    forms = soup.find_all("form", action="results/")
    if len(forms) != 1 or forms[0].get("method", "").upper() != "POST":
        raise ValueError("Unexpected transcript form")
    form = forms[0]
    for key, value in FIELDS.items():
        if key != "search" and not form.find("input", attrs={"name": key, "value": value}):
            raise ValueError("Recheck transcript search choices")
    tokens = form.find_all("input", attrs={"name": "csrfmiddlewaretoken"})
    if not form.find("textarea", attrs={"name": "search"}) or len(tokens) != 1 or not tokens[0].get("value"):
        raise ValueError("Recheck transcript form fields")
    return tokens[0]["value"]


def query(*, fetch: bool) -> None:
    with requests.Session() as session:
        session.trust_env = False
        with session.get(FORM, timeout=20, allow_redirects=False, stream=True) as response:
            token = form_token(read_page(response, 64 * 1024))
        print("Form fields matched. Verify the release and results display separately.", flush=True)
        if not fetch:
            return
        with session.post(
            RESULTS, data={**FIELDS, "csrfmiddlewaretoken": token}, headers={"Referer": FORM},
            timeout=40, allow_redirects=False, stream=True,
        ) as response:
            page = read_page(response, 4 * 1024 * 1024)
    if TRANSCRIPT.encode() not in page:
        raise ValueError("The response did not include the requested transcript ID")
    print("Identifier present in HTML. Inspect the live table manually before drawing any conclusion.")


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--check-form", action="store_true", help="read the form without submitting it")
    mode.add_argument("--fetch", action="store_true", help="run the single public database search")
    args = parser.parse_args(argv)
    print(RESULTS, FIELDS)
    if args.check_form or args.fetch:
        try:
            query(fetch=args.fetch)
        except (ValueError, requests.RequestException) as exc:
            raise SystemExit(f"Lookup failed. {exc}") from None


if __name__ == "__main__":
    main()
