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
        assert page.locator("#reporters").is_visible()
        page.get_by_role("button", name="View saved comparison").click()
        assert "CodonBERT" in page.locator("#model-result").inner_text()
        assert page.locator(".alignment tbody tr").count() >= 6
        assert page.locator(".alignment .variable").count() > 0
        page.get_by_role("button", name="Show disagreements only").click()
        page.get_by_role("button", name="Next", exact=True).click()
        assert "Page 2" in page.locator("#model-result").inner_text()
        page.get_by_role("button", name="Include native reference").click()
        assert "Native CDS" in page.locator(".alignment").inner_text()
        records = json.loads((ROOT/"alignment-data.json").read_text(encoding="utf8"))
        gfp = records["gfp"]["rows"][0]["cds"]
        page.get_by_text("Compare an existing TriLink export", exact=True).click()
        page.locator("#vendor-type").select_option("full")
        page.locator("#vendor-file").set_input_files({
            "name":"test.fa","mimeType":"text/plain",
            "buffer":(">test\nAGGCGGCCGC"+gfp+"GAGACC").encode()
        })
        assert "Full transcript" in page.locator("#vendor-status").inner_text()
        assert "begins AG" in page.locator("#vendor-status").inner_text()
        cells = page.locator("#model-result tr").filter(has_text="TriLink / imported").all_inner_texts()
        assert any("NotI" in row and "5′ UTR" in row for row in cells)
        assert any("BsaI" in row and "3′ UTR" in row for row in cells)
        page.locator("#vendor-file").set_input_files({
            "name":"wrong.fa","mimeType":"text/plain","buffer":b">test\nACGT"
        })
        assert "Import failed" in page.locator("#vendor-status").inner_text()
        page.locator("#legacy > summary").click()
        result = page.locator("#bench-result")
        run = page.get_by_role("button", name="Compare saved scoring rules")
        for key, modal, custom_score, winner in [
            ("gfp", "214 / 231", "156 / 231", "4"),
            ("luc", "485 / 534", "324 / 534", "7"),
        ]:
            page.locator("#bench-reporter").select_option(key)
            run.click()
            assert modal in result.inner_text() and custom_score in result.inner_text()
            result.locator("summary").click()
            assert "CUSTOM selected candidate " + winner in result.inner_text()
            assert result.locator("table").last.locator("tbody tr").count() == 8
            assert page.evaluate("document.documentElement.scrollWidth <= innerWidth")
            row = result.locator("table").first.locator("tbody tr").nth(1)
            old_draw = row.inner_text()
            page.locator("#bench-seed").fill("12")
            assert not result.inner_text()
            run.click()
            assert old_draw != row.inner_text()
            page.locator("#bench-seed").fill("7103")
            run.click()
            assert old_draw == row.inner_text()
        page.locator("#bench-seed").fill("-1")
        run.click()
        assert "whole-number" in result.inner_text()
        page.get_by_role("button", name="Compare existing outputs", exact=True).click()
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
    print("Passed both fixed reporter benchmarks, upstream checks, seed replay, offline review, UTR and junction checks, and mobile width.")
