# /// script
# requires-python = ">=3.12,<3.13"
# dependencies = ["playwright==1.56.0"]
# ///
"""Check both targets and all comparisons in the self-contained timing explorer."""

import argparse
import shutil
from pathlib import Path

from playwright.sync_api import sync_playwright

ROOT = Path(__file__).resolve().parents[1]


def inspect(path, executable, proofs):
    issues: list[str] = []
    requests: list[str] = []
    with sync_playwright() as pw:
        browser = pw.chromium.launch(
            executable_path=executable,
            headless=True,
            chromium_sandbox=True,
            args=["--disable-background-networking"],
        )
        page = browser.new_page(offline=True, viewport={"width": 1200, "height": 920})
        page.on("pageerror", lambda err: issues.append(str(err)))
        page.on("console", lambda msg: issues.append(msg.text) if msg.type == "error" else None)
        page.on("request", lambda req: requests.append(req.url))
        page.goto(path.resolve().as_uri())
        assert not issues, issues
        for width, height in ((1200, 920), (360, 800)):
            page.set_viewport_size({"width": width, "height": height})
            for i, n in enumerate((136, 250)):
                page.select_option("#star", str(i))
                for mode in ("ellipse", "sine"):
                    page.select_option("#shape", mode)
                    for which in ("rival", "gaia"):
                        page.click("#" + which)
                        page.click("#widest")
                        assert page.locator(".eclipse").count() == n
                        assert page.locator("#" + which).get_attribute("aria-pressed") == "true"
                        assert page.evaluate("document.documentElement.scrollWidth<=innerWidth")
                        assert page.evaluate(
                            "Math.abs(a[pos]-b[pos])===Math.max(...a.map((v,i)=>Math.abs(v-b[i])))"
                        )
                        assert not page.evaluate(
                            "/NaN|undefined|Infinity/.test(document.body.innerText)"
                        )
                        if proofs and mode == "ellipse" and i == 0:
                            page.screenshot(
                                path=str(proofs / f"example-{width}-{which}.png"), full_page=True
                            )
                        page.click("#next")
                        assert "sector" in page.locator("#observed").inner_text()
                        page.locator("#cursor").press("Home")
                        assert page.locator("#cursor").input_value() == "0"
                        page.locator("#cursor").press("ArrowRight")
                        assert page.locator("#cursor").input_value() == "1"
                        page.locator("#chart").click(position={"x": width // 2, "y": 70})
                        assert int(page.locator("#cursor").input_value()) > 1
                        assert page.evaluate("el('date').textContent===date(pos)")
        assert not issues, issues
        assert requests == [path.resolve().as_uri()], requests
        browser.close()
    print("Both stars and all eight combinations passed at desktop and phone widths, offline.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("path", type=Path, nargs="?", default=ROOT / "figures/free-period.html")
    parser.add_argument("--browser", default=shutil.which("google-chrome") or shutil.which("chromium"))
    parser.add_argument("--proofs", type=Path)
    args = parser.parse_args()
    if not args.browser:
        parser.error("Supply the Chrome or Chromium executable")
    inspect(args.path, args.browser, args.proofs)
