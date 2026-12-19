# /// script
# requires-python = ">=3.12,<3.13"
# dependencies = ["playwright==1.56.0"]
# ///
"""Optional browser checks. No server or saved browser profile is needed."""

import argparse
import shutil
from pathlib import Path

from playwright.sync_api import sync_playwright

ROOT = Path(__file__).resolve().parents[1]
SWEEP = """
() => {
  const el = id => document.getElementById(id);
  const choices = id => Array.from(el(id).options, option => option.value);
  const choose = (id, value) => {el(id).value=value;el(id).dispatchEvent(new Event("change"));};
  const measured = () => [el("readout").textContent,el("light").textContent,
    el("measured").textContent,el("picture").toDataURL()].join("/");
  function check(value,msg) { if(!value) throw Error(msg); }
  let stars=0,events=0,visits=0,frames=0,models=0;
  for (const star of choices("star")) {
    choose("star",star); stars++;
    for (const visit of choices("visit")) {
      choose("visit",visit); visits++;
      for (const n of choices("event")) {
        choose("event",n); events++;
        const count=+el("frame").max+1;
        frames+=count;
        check(el("curve").querySelectorAll("circle").length===count+1,"Wrong point count");
        check(el("prev").disabled===(+n===0),"Previous disabled at wrong time");
        check(el("next").disabled===(+n===el("event").options.length-1),"Next disabled at wrong time");
        const fixed=measured();
        check(!/NaN|undefined|Infinity/.test(fixed),"Invalid measurement");
        const values=[];
        for (const name of choices("model")) {
          choose("model",name); models++;
          values.push(el("prediction").textContent);
          check(fixed===measured(),"Exposure changed with model");
          check(!/NaN|undefined|Infinity/.test(el("status").textContent),"Invalid status");
        }
        check(new Set(values).size>1,"Clocks did not change");
        choose("model","outer");
        choose("mode","loss");
        check(fixed!==measured(),"Empty comparison image");
        choose("mode","actual");
        check(fixed===measured(),"Image differs after switching back");
        const first=()=>{el("frame").value="0";el("frame").dispatchEvent(new Event("input"));};
        first();
        check(el("back").disabled && !el("forward").disabled,"Start control");
        el("forward").click(); check(+el("frame").value===1,"Forward step");
        el("back").click(); check(+el("frame").value===0,"Backward step");
        el("frame").value=el("frame").max;
        el("frame").dispatchEvent(new Event("input"));
        check(!el("back").disabled && el("forward").disabled,"End control");
        check(measured()!==fixed,"Frame control did not change the image");
      }
    }
  }
  return [stars,visits,events,frames,models];
}
"""


def inspect(path, executable):
    errors: list[str] = []
    requests: list[str] = []
    with sync_playwright() as p:
        browser = p.chromium.launch(
            executable_path=executable,
            headless=True,
            chromium_sandbox=True,
            args=["--disable-background-networking"],
        )
        page = browser.new_page(offline=True)
        page.on("pageerror", lambda error: errors.append(str(error)))
        page.on("console", lambda msg: errors.append(msg.text) if msg.type == "error" else None)
        page.on("request", lambda req: requests.append(req.url))
        page.goto(path.resolve().as_uri())
        assert page.locator("#visit").input_value() == "73"
        assert page.locator("#prediction").inner_text().startswith("+")
        page.select_option("#model", "one")
        assert page.locator("#prediction").inner_text().startswith("−")
        page.select_option("#model", "outer")
        page.click("#zoom")
        assert page.locator("#zoom").get_attribute("aria-pressed") == "true"
        page.click("#zoom")
        page.click("#mask")
        assert page.locator("#boundary path").count() == 0
        page.click("#mask")
        assert page.locator("#boundary path").count() == 2
        for width in (320, 390, 600, 768, 1000, 1360):
            page.set_viewport_size({"width": width, "height": 800})
            page.wait_for_function("document.documentElement.scrollWidth <= innerWidth")
            assert page.locator("#curve").is_visible()
            before = page.locator("#frame").input_value()
            page.locator("#curve").click(position={"x": 64, "y": 65})
            assert before != page.locator("#frame").input_value() or width > 320
        report = page.evaluate(SWEEP)
        assert report == [2, 9, 181, 20275, 692], report
        assert not errors, errors[:4]
        assert requests == [path.resolve().as_uri()], requests[:4]
        browser.close()
        print("Verified stars, visits, eclipses, exposures, model selections", report)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("path", type=Path, nargs="?", default=ROOT / "eclipses.html")
    parser.add_argument("--browser", default=shutil.which("google-chrome") or shutil.which("chromium"))
    args = parser.parse_args()
    if not args.browser:
        parser.error("Supply a path to Chrome or Chromium")
    inspect(args.path, args.browser)
