"""Fast standard-library integrity and build tests for the codon methods workbench."""

from __future__ import annotations

import hashlib
import json
import unittest
from pathlib import Path

import build

ROOT = Path(__file__).resolve().parent

STANDARD_GENETIC_CODE = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}


def translate_cds(cds: str) -> str:
    if len(cds) % 3 != 0:
        raise ValueError(f"CDS length {len(cds)} is not divisible by 3")
    return "".join(STANDARD_GENETIC_CODE[cds[i : i + 3]] for i in range(0, len(cds), 3))


class CodonWorkbenchTests(unittest.TestCase):
    def test_catalog_integrity(self) -> None:
        catalog = json.loads((ROOT / "catalog.json").read_text(encoding="utf-8"))
        methods = catalog["methods"]
        names = [m["name"] for m in methods]
        self.assertEqual(len(names), len(set(names)), "Duplicate method names in catalog")
        self.assertGreaterEqual(len(methods), 15)
        self.assertEqual(len(catalog["codons"]), 21)

        # Verify every reference codon translates to its declared amino acid / stop
        for aa, codon in catalog["codons"].items():
            expected = "*" if aa == "Stop" else aa
            self.assertEqual(translate_cds(codon), expected, f"Bad codon {codon} for {aa}")

        # Verify every evidence record references known catalog methods
        name_set = set(names)
        for ctx in catalog["contexts"]:
            self.assertIn(ctx["a"], name_set)
            if ctx["b"]:
                self.assertIn(ctx["b"], name_set)

    def test_reporter_archives_and_exact_translation(self) -> None:
        reporters = json.loads((ROOT / "reporter-data.json").read_text(encoding="utf-8"))
        alignments = json.loads((ROOT / "alignment-data.json").read_text(encoding="utf-8"))
        self.assertEqual(set(reporters.keys()), {"gfp", "luc"})
        self.assertEqual(set(alignments.keys()), {"gfp", "luc"})

        for key in ("gfp", "luc"):
            rec = alignments[key]
            protein = rec["protein"]
            expected_sha = reporters[key]["protein_sha256"]
            self.assertEqual(hashlib.sha256(protein.encode("ascii")).hexdigest(), expected_sha)
            self.assertEqual(len(protein), reporters[key]["length"])
            self.assertGreaterEqual(len(rec["rows"]), 8)

            for row in rec["rows"]:
                cds = row["cds"]
                self.assertEqual(
                    hashlib.sha256(cds.encode("ascii")).hexdigest(),
                    row["sha256"],
                    f"SHA-256 mismatch for {key}/{row['name']}",
                )
                translated = translate_cds(cds)
                if translated.endswith("*"):
                    translated = translated[:-1]
                self.assertNotIn("*", translated, f"Internal stop in {key}/{row['name']}")
                self.assertEqual(
                    translated,
                    protein,
                    f"Translation mismatch for {key}/{row['name']}",
                )

    def test_build_reproducible_and_csp_locked(self) -> None:
        before = (ROOT / "index.html").read_text(encoding="utf-8")
        build.build()
        after = (ROOT / "index.html").read_text(encoding="utf-8")
        self.assertEqual(before, after, "index.html is out of sync with build.py; rerun python build.py")
        self.assertIn("default-src 'none'", after)
        self.assertIn("connect-src 'none'", after)
        self.assertNotIn("__CATALOG__", after)
        self.assertNotIn("__REPORTERS__", after)
        self.assertNotIn("__FIXED_RECORDS__", after)


if __name__ == "__main__":
    unittest.main()
