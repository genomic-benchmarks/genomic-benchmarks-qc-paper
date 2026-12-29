#!/usr/bin/env python3
"""Draw Figure 1, the tool overview, by printing HTML with headless Chromium.

    draw_tool_overview.py              # write into manuscript/figures/, then check
    draw_tool_overview.py --out DIR    # write somewhere else, e.g. to compare

The figure shows genomic-benchmarks-qc's input, its two sub-commands, its ten
checks and the boundaries their flags are set at. A diagram, not a plot, so it is
laid out in HTML and CSS under `common/tool_overview/`. This prints it to PDF with
headless Chromium and rasterises the PNG from that PDF with `pdftoppm`, so the two
formats are one drawing. Its stem comes from `manuscript_items.py`; no pipeline
produces it, so, as for Table 1, its `source_path` is the published path and
`publish_display_items.py` reports it "in place".

The audit in `tool_overview.js` reads the laid-out page back and holds it to the
limits of `audit_style.save_figure`: every glyph inside the journal's lettering
band, no text over text, no text past the canvas, the canvas 183 mm wide and no
deeper than one page. Any breach is an error, as under `AUDIT_STYLE_STRICT=1`.

Needs a Chromium (`CHROME`, else `chromium`, `google-chrome` or Playwright's
download under `~/.cache/ms-playwright`), and `pdftoppm`, `pdfinfo` and `pdffonts`
from poppler. The stylesheet loads Liberation Sans (as in every matplotlib figure)
and DejaVu Sans Mono (the sequences) from `common/fonts`. A browser falls back
silently when a font does not load, so the PDF is checked for both faces and for
any Type 3 font, which Chromium substitutes for a face that is not TrueType and
which publishers reject.
"""

from __future__ import annotations

import argparse
import html
import json
import os
import re
import shutil
import subprocess
import sys
from glob import glob
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import audit_style as S  # noqa: E402
import manuscript_items as M  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / "common/tool_overview/tool_overview.html"
KEY = "tool_overview"
FONTS = ("LiberationSans", "DejaVuSansMono")
DPI = 300
MM_PER_PT = 25.4 / 72


def chromium() -> str:
    found = os.environ.get("CHROME") or next(
        (shutil.which(name) for name in ("chromium", "chromium-browser", "google-chrome",
                                         "google-chrome-stable") if shutil.which(name)),
        None)
    if not found:
        bundled = sorted(glob(str(Path.home() / ".cache/ms-playwright/chromium-*/chrome-linux64/chrome")))
        found = bundled[-1] if bundled else None
    if not found:
        raise SystemExit("no Chromium found: set CHROME to a chrome or chromium binary")
    return found


def run_chrome(browser: str, *args: str) -> str:
    # --virtual-time-budget lets the page's script finish the layout before the
    # DOM is dumped or the page printed; --force-device-scale-factor keeps a CSS
    # pixel at 1/96 in, which every millimetre in the page assumes.
    command = [browser, "--headless=new", "--no-sandbox", "--disable-gpu",
               "--hide-scrollbars", "--force-device-scale-factor=1",
               "--virtual-time-budget=4000", *args]
    return subprocess.run(command, capture_output=True, text=True, timeout=180,
                          check=True).stdout


def problems_in(report: dict) -> list[str]:
    problems = []
    sizes = [pt for _, pt in report["sizes"]]
    print(f"{M.stem(KEY)}: {report['widthMm']:.0f} x {report['heightMm']:.0f} mm, "
          f"lettering {min(sizes):.1f} - {max(sizes):.1f} pt", file=sys.stderr)
    small = [(text, pt) for text, pt in report["sizes"] if pt < S.LETTERING_MIN_PT - 0.05]
    large = [(text, pt) for text, pt in report["sizes"] if pt > S.LETTERING_MAX_PT + 0.05]
    if small:
        problems.append(f"TYPE TOO SMALL: {small[:6]} against an {S.LETTERING_MIN_PT:g} pt floor")
    if large:
        problems.append(f"TYPE TOO LARGE: {large[:6]} against a {S.LETTERING_MAX_PT:g} pt ceiling")
    if report["overlaps"]:
        problems.append(f"TEXT OVER TEXT: {report['overlaps'][:6]}")
    if report["outside"]:
        problems.append(f"OVERFLOW: text past the canvas: {report['outside'][:6]}")
    if report["boxes"]:
        problems.append(f"OVERFLOW: a box past the canvas, cut off: {report['boxes'][:6]}")
    if report["scrollMm"] > report["heightMm"] + 0.3:
        problems.append(f"OVERFLOW: content {report['scrollMm']} mm deep in a "
                        f"{report['heightMm']} mm canvas")
    if abs(report["widthMm"] - S.FIGURE_WIDTH * 25.4) > 0.5:
        problems.append(f"WIDTH: {report['widthMm']} mm against {S.FIGURE_WIDTH * 25.4:.0f} mm")
    if report["heightMm"] > S.FIGURE_MAX_HEIGHT * 25.4:
        problems.append(f"TOO TALL: {report['heightMm']:.0f} mm against a "
                        f"{S.FIGURE_MAX_HEIGHT * 25.4:.0f} mm cap")
    return problems


def check_pdf(pdf: Path) -> list[str]:
    problems = []
    info = subprocess.run(["pdfinfo", str(pdf)], capture_output=True, text=True,
                          check=True).stdout
    pages = int(re.search(r"Pages:\s+(\d+)", info).group(1))
    if pages != 1:
        problems.append(f"PAGES: {pages} - the canvas spilled past one page")
    width_pt = float(re.search(r"Page size:\s+([\d.]+) x", info).group(1))
    if abs(width_pt * MM_PER_PT - S.FIGURE_WIDTH * 25.4) > 0.5:
        problems.append(f"WIDTH: the PDF page is {width_pt * MM_PER_PT:.1f} mm wide")
    fonts = subprocess.run(["pdffonts", str(pdf)], capture_output=True, text=True,
                           check=True).stdout
    for font in FONTS:
        if font not in fonts:
            problems.append(f"FONT: {font.rstrip('-')} is not embedded - the browser "
                            f"fell back to another face; install it and redraw")
    if "Type 3" in fonts:
        problems.append("FONT: a Type 3 font is embedded - a face the page names is not "
                        "TrueType, and publishers reject Type 3")
    return problems


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--out", type=Path, default=ROOT / M.PUBLISHED_DIR,
                        help=f"directory to write into (default: {M.PUBLISHED_DIR}/)")
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    stem = M.stem(KEY)
    browser = chromium()
    url = SOURCE.as_uri()

    dom = run_chrome(browser, "--dump-dom", url)
    match = re.search(r'<pre id="audit">(.*?)</pre>', dom, re.S)
    if not match:
        raise SystemExit(f"{SOURCE.name} wrote no audit - its script did not run")
    problems = problems_in(json.loads(html.unescape(match.group(1))))

    pdf, png = args.out / f"{stem}.pdf", args.out / f"{stem}.png"
    run_chrome(browser, "--no-pdf-header-footer", f"--print-to-pdf={pdf}", url)
    subprocess.run(["pdftoppm", "-r", str(DPI), "-png", "-singlefile", str(pdf),
                    str(args.out / stem)], check=True)
    problems += check_pdf(pdf)

    for problem in problems:
        print(f"{problem}", file=sys.stderr)
    if problems:
        return 1
    print(f"CLEAR {stem}: lettering in band, no text over text, inside the canvas, "
          f"one page, fonts embedded", file=sys.stderr)
    for path in (pdf, png):
        print(f"Saved {path}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
