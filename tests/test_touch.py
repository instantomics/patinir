"""Opt-in browser regression test. Set PATINIR_CHROMIUM to a Chromium
executable and install Playwright to run it with pytest.
"""

import os

import pytest
from test_explorer import locus

from patinir.explorer import render


@pytest.mark.skipif(not os.environ.get("PATINIR_CHROMIUM"), reason="needs a Chromium executable")
def test_touch_gestures(tmp_path):
    api = pytest.importorskip("playwright.sync_api")
    out = tmp_path / "mobile.html"
    render(locus(1), sequence="ACGT" * 35).save(out)
    with api.sync_playwright() as pw:
        browser = pw.chromium.launch(executable_path=os.environ["PATINIR_CHROMIUM"])
        page = browser.new_page(viewport={"width": 390, "height": 680}, is_mobile=True, has_touch=True)
        client = page.context.new_cdp_session(page)
        page.goto(out.as_uri())
        page.wait_for_selector("#readable", state="attached")

        def touch(event, *points):
            client.send(
                "Input.dispatchTouchEvent",
                {
                    "type": "touch" + event,
                    "touchPoints": [{"id": i + 1, "x": x, "y": y} for i, (x, y) in enumerate(points)],
                },
            )

        def offset():
            return page.locator("#stage").evaluate("el=>el.scrollLeft")

        def readout():
            return page.locator("#loc").text_content()

        def plot():
            return page.locator("#stage svg").bounding_box()

        y = plot()["y"] + 25
        page.touchscreen.tap(180, y)
        assert page.locator("#state").text_content() == "Pinned"
        pin = readout()
        touch("Start", (320, y))
        for x in range(310, 169, -10):
            touch("Move", (x, y))
        page.wait_for_timeout(120)
        touch("End")
        page.wait_for_function("document.getElementById('stage').scrollLeft>80")
        assert readout() == pin
        before = offset()

        touch("Start", (155, y))
        page.wait_for_function("document.getElementById('state').textContent==='Selecting'")
        touch("Move", (220, y))
        touch("End")
        assert offset() == pytest.approx(before, abs=1)
        selection = readout()
        assert "–" in selection

        original = plot()
        touch("Start", (140, y), (240, y))
        touch("Move", (90, y), (290, y))
        touch("End")
        after = plot()
        assert after["width"] == pytest.approx(2 * original["width"], rel=0.02)
        assert 190 - after["x"] == pytest.approx(2 * (190 - original["x"]), abs=2)
        assert readout() == selection
        touch("Start", (120, y))
        touch("Cancel")
        page.wait_for_timeout(500)
        assert readout() == selection
        browser.close()
