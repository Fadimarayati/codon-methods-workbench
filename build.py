"""Build the self-contained offline methods reader with Python's standard library."""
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
    (ROOT / "index.html").write_text(template.replace("__CATALOG__", payload).replace("__REVIEW_JS__", review), encoding="utf-8")


if __name__ == "__main__":
    build()
