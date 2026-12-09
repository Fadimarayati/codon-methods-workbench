"""Build the self-contained offline methods reader with Python's standard library."""
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def build():
    data = json.loads((ROOT / "catalog.json").read_text(encoding="utf-8"))
    names = {row["name"] for row in data["methods"]}
    if len(names) != len(data["methods"]) or len(data["codons"]) != 21:
        raise ValueError("Incomplete reference catalog")
    for study in data["contexts"]:
        if study["a"] not in names or (study["b"] and study["b"] not in names):
            raise ValueError("Unknown method in evidence record")
    template = (ROOT / "reader.html.in").read_text(encoding="utf-8")
    payload = json.dumps(data, ensure_ascii=True).replace("<", "\\u003c")
    review = (ROOT / "candidate-review.js").read_text(encoding="utf-8")
    reporters = json.loads((ROOT / "reporter-data.json").read_text(encoding="utf-8"))
    if set(reporters) != {"gfp", "luc"}:
        raise ValueError("Expected two fixed reporter records")
    for reporter in reporters.values():
        for group in reporter["groups"]:
            if group["yellow"] != data["codons"][group["aa"]]:
                raise ValueError("Reporter scores require the original yellow reference")
    benchmark = (ROOT / "reporter.js").read_text(encoding="utf-8")
    benchmark = benchmark.replace("__REPORTERS__", json.dumps(reporters).replace("<", "\\u003c"))
    page = template.replace("__CATALOG__", payload).replace("__REVIEW_JS__", review)
    fixtures = json.loads((ROOT / "alignment-data.json").read_text(encoding="utf-8"))
    if fixtures.keys() != reporters.keys():
        raise ValueError("Incomplete reporter alignment archive")
    for key, rec in fixtures.items():
        if hashlib.sha256(rec["protein"].encode()).hexdigest() != reporters[key]["protein_sha256"]:
            raise ValueError("Unrecognized reporter protein")
        if any(hashlib.sha256(row["cds"].encode()).hexdigest() != row["sha256"] for row in rec["rows"]):
            raise ValueError("Recorded CDS failed its integrity check")
    ui = (ROOT / "alignment.js").read_text(encoding="utf-8")
    ui = ui.replace("__FIXED_RECORDS__", json.dumps(fixtures).replace("<", "\\u003c"))
    page = page.replace("__REPORTER_JS__", benchmark).replace("__ALIGNMENT_JS__", ui)
    (ROOT / "index.html").write_text(page, encoding="utf-8")


if __name__ == "__main__":
    build()
