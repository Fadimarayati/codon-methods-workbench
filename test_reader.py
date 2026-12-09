"""Offline browser acceptance checks. Optional dependencies: Playwright and Chrome."""
import json
from pathlib import Path

from playwright.sync_api import sync_playwright

ROOT = Path(__file__).resolve().parent

def test_reader():
    data = json.loads((ROOT / "catalog.json").read_text(encoding="utf8"))
    with sync_playwright() as pw:
        browser = pw.chromium.launch(channel="chrome")
        page = browser.new_page(viewport={"width": 390, "height": 844})
        external = []
        errors = []
        page.on("request", lambda req: external.append(req.url) if req.url.startswith(("http:", "https:")) else None)
        page.on("pageerror", lambda err: errors.append(str(err)))
        page.goto((ROOT / "index.html").as_uri())
        assert page.locator("#candidates").is_visible()
        page.locator("#expected-aa").fill("MA")
        page.locator("#expected-u5").fill("AC")
        page.locator("#expected-u3").fill("GA")
        page.locator("#record-type").select_option("transcript")
        records = page.locator("#candidate-fasta")
        review = page.get_by_role("button", name="Compare existing records")
        output = page.locator("#candidate-output")
        records.fill(">A\naca ugg ccu aag a\n>B\nACATGGCATAGGA\n>bad flank\nTTATGGCCT AAGA")
        review.click()
        assert "Closest to your yellow table: A / 1 of 1" in output.inner_text()
        assert "alternate stop" in output.inner_text()
        assert "boundaries do not match" in output.inner_text()
        page.locator("#record-type").select_option("cds")
        assert not output.inner_text()
        records.fill(">A\nATGGCC\n>B\nATGGCCTAA\n>wrong protein\nATGGTCTAA\n>internal stop\nATGTAAGCATAG")
        review.click()
        assert "Tied for closest" in output.inner_text()
        assert "Terminal stop / absent" in output.inner_text()
        assert "Protein mismatch at residue 2" in output.inner_text()
        assert "Internal stop" in output.inner_text()
        assert "Flanks are unverified" in output.inner_text()
        page.locator("#expected-aa").fill("MW")
        records.fill(">A\nATGTGG\n>B\nATGTGGTAG")
        review.click()
        assert "no positions with synonymous alternatives" in output.inner_text()
        records.fill(">A\nATGTGG\n>A\nATGTGG")
        review.click()
        assert "distinct" in output.inner_text()
        page.get_by_role("button", name="Compare methods", exact=True).click()
        assert page.locator("#left option").count() == len(data["methods"])
        assert "head-to-head" in page.locator("#judgment").inner_text()
        page.locator("#right").select_option("TriLink mRNAbuilder")
        assert "No direct comparison" in page.locator("#judgment").inner_text()
        page.get_by_role("button", name="Study evidence").click()
        page.locator("#contexts").select_option("Both UTRs matched")
        assert page.locator("#studies article").count() == 1
        page.get_by_role("button", name="Codon reference").click()
        assert page.locator("#codons tr").count() == 21
        assert "TAA" in page.locator("#codons tr").last.inner_text()
        page.get_by_role("button", name="Template QC").click()
        check = page.get_by_role("button", name="Check entered interval")
        for u5, cds, u3, expected in [
            ("GGT","CTC","","BsaI / 1–6 / + / 5′ UTR / CDS"),
            ("","GAGACC","","BsaI / 1–6 / −"),
            ("","GAAGAGC","","BspQI / 1–7 / −"),
            ("GCG","GCC","GC","NotI / 1–8 / ± / 5′ UTR / CDS / 3′ UTR"),
        ]:
            for field, value in zip(("#u5","#cds","#u3"), (u5,cds,u3)):
                page.locator(field).fill(value)
            check.click()
            assert expected in page.locator("#hits").inner_text()
            assert "1 recognition site" in page.locator("#qcstatus").inner_text()
        page.locator("#u5").fill("GGT")
        page.locator("#cds").fill("")
        page.locator("#u3").fill("CTC")
        check.click()
        assert "0 recognition" in page.locator("#qcstatus").inner_text()
        page.locator("#cds").fill("NNN"); check.click()
        assert "ambiguous" in page.locator("#qcstatus").inner_text()
        assert not external and not errors
        assert page.evaluate("document.documentElement.scrollWidth <= innerWidth")
        browser.close()

if __name__ == "__main__":
    test_reader()
    print("Passed offline method comparisons, UTR filtering, 21 table entries, strand and junction checks, ambiguous inputs and mobile width.")
