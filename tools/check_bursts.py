# /// script
# requires-python = ">=3.12,<3.13"
# dependencies = ["playwright==1.56.0"]
# ///
"""Exercise the local Kepler and TESS viewer in an offline, temporary browser context."""

import argparse
import shutil
from pathlib import Path

from playwright.sync_api import sync_playwright

ROOT = Path(__file__).resolve().parents[1]
PATH = ROOT / "bursts.html"
SWEEP = """
() => {
  const check=(test,error)=>{if(!test)throw Error(error)};
  const choose=(id,val)=>{el(id).value=String(val);el(id).dispatchEvent(new Event("change"))};
  const frame=i=>{el('frame').value=String(i);el('frame').dispatchEvent(new Event("input"))};
  const measured=()=>[el("light").textContent,el("change").textContent,el("when").textContent,el("btjd").textContent].join("|");
  let count=0, deep=0, candidates=0, flagged=0;
  for(let v=0;v<4;v++){
    choose("visit",v);
    check(visit===v,"visit selection");
    count+=s.t.length;
    for(let i=0;i<s.t.length;i++){
      let value=0;
      for(const m of mask) value+=decoded[i*169+m];
      check(Math.abs(value-s.flux[i])/value<2e-7,"Wrong light at "+i);
      if(s.quality[i]){flagged++;frame(i);check(el('warning').textContent.includes(String(s.quality[i])),"Missing flag");}
    }
    frame(0);
    check(el('back').disabled&&el('prev').disabled&&el("change").textContent==="—","start");
    el('forward').click();check(index===1,"clock step");
    for(const j of s.eclipses){
      el('next').click();
      check(index===j && el("next").disabled===(j===s.eclipses.at(-1)),"deep dip");
      check(!/undefined|NaN|Infinity/.test(measured()),"Invalid measurement");
      deep++;
    }
    el("prev").click();
    check(index===s.eclipses.at(-2),"previous dip");
    frame(s.t.length-1);
    check(el('forward').disabled && el('next').disabled,"end");
    el("back").click();check(index===s.t.length-2,"back step");
  }
  for(let i=0;i<9;i++){
    choose("events",i);
    check(picked===i && index===s.indices[presets[i][1]],"wrong selected event");
    const f=measured();
    const a=scene.toDataURL();
    el("outline").click();
    check(a!==scene.toDataURL()&&f===measured(),"Outline changed measurement");
    el("outline").click();check(a===scene.toDataURL(),"Restore");
    for(const range of ["36","96","192","short"]){
       choose("span",range);
       check(measured()===f&&s.t[index]>=crop.start&&s.t[index]<=crop.end,"Time range");
    }
    check(!/undefined|NaN|Infinity/.test(document.body.innerText),"Bad display");
    candidates++;
  }
  return [count,deep,candidates,flagged];
}
"""


def inspect(path, browser, proof=None):
    errors: list[str] = []
    requests: list[str] = []
    with sync_playwright() as p:
        app = p.chromium.launch(
            executable_path=browser,
            headless=True,
            chromium_sandbox=True,
            args=["--disable-background-networking"],
        )
        page = app.new_page(offline=True)
        page.on("pageerror", lambda e: errors.append(str(e)))
        page.on("console", lambda m: errors.append(m.text) if m.type == "error" else None)
        page.on("request", lambda r: requests.append(r.url))
        page.goto(path.resolve().as_uri())
        assert not errors, errors
        assert page.inner_text("#change") == "+6.06%"
        assert "03:25:39" in page.inner_text("#when")
        page.focus("#curve")
        page.keyboard.press("ArrowRight")
        assert page.inner_text("#change") == "+4.72%"
        page.click("#november")
        assert page.inner_text("#change") == "+1.99%"
        assert "19:30:07" in page.inner_text("#when")
        for _ in range(3):
            page.click("#forward")
        assert "512" in page.inner_text("#warning")
        if proof:
            proof.mkdir(exist_ok=True, parents=True)
        for width in (1320, 1024, 830, 760, 600, 390, 320):
            page.set_viewport_size({"width": width, "height": 960})
            page.click("#november" if width != 390 else "#july")
            page.wait_for_function("document.documentElement.scrollWidth<=innerWidth", timeout=5000)
            if proof and width in (1320, 390, 830, 320):
                dest = proof / f"view-{width}.png"
                with dest.open("xb") as f:
                    f.write(page.screenshot(full_page=True))
            before = page.input_value("#frame")
            page.locator("#curve").click(position={"x": 64, "y": 48})
            assert before != page.input_value("#frame")
            page.locator("#all").click(position={"x": 12, "y": 19})
            assert page.input_value("#frame") != before
            page.locator("#scene").hover()
            assert "e⁻/s" in page.inner_text("#pixel")
        counts = page.evaluate(SWEEP)
        assert counts == [18232, 102, 9, 6], counts
        assert not errors, errors[:3]
        assert requests == [path.resolve().as_uri()], requests[:3]
        app.close()
        print("Verified measurements, deep eclipses, jump points, flags", counts)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("path", type=Path, nargs="?", default=PATH)
    parser.add_argument("--proof", type=Path)
    parser.add_argument("--browser", default=shutil.which("google-chrome") or shutil.which("chromium"))
    args = parser.parse_args()
    if not args.browser:
        parser.error("Supply a path to Chrome or Chromium")
    inspect(args.path, args.browser, args.proof)
