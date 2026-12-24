#!/usr/bin/env python3
"""Render the 1200x630 OpenGraph social card (site/og-card.png) directly from site/data/standings.json.

Uses only the Python standard library plus headless Chrome/Chromium (pre-installed on
GitHub Actions `ubuntu-latest` and standard macOS/Linux developer machines), embedding
the self-hosted IBM Plex Sans & IBM Plex Mono `.woff2` fonts from `site/fonts/`.
"""

from __future__ import annotations

import argparse
import base64
import html
import json
import os
import shutil
import struct
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Any

WIDTH = 1200
HEIGHT = 630
SPECTRUM_MIN = 88.0
SPECTRUM_MAX = 304.0
SPEC_BASELINE_MODEL = "dilithium-rand"

FEATURED_TARGETS = [
    ("mldsa-44-suf", "Strong forgery [A|I] · L2"),
    ("mldsa-65-suf", "Strong forgery [A|I] · L3"),
    ("mldsa-87-suf", "Strong forgery [A|I] · L5"),
]

NIST_REFS = [
    (128, "128", "L1/2"),
    (192, "192", "L3"),
    (256, "256", "L5"),
]

FONT_SPECS = [
    ("IBM Plex Sans", 400, "ibm-plex-sans-latin-400.woff2"),
    ("IBM Plex Sans", 500, "ibm-plex-sans-latin-500.woff2"),
    ("IBM Plex Sans", 600, "ibm-plex-sans-latin-600.woff2"),
    ("IBM Plex Mono", 400, "ibm-plex-mono-latin-400.woff2"),
    ("IBM Plex Mono", 500, "ibm-plex-mono-latin-500.woff2"),
]


def pct_on_spectrum(bits: float) -> float:
    clamped = max(SPECTRUM_MIN, min(SPECTRUM_MAX, bits))
    return ((clamped - SPECTRUM_MIN) / (SPECTRUM_MAX - SPECTRUM_MIN)) * 100.0


def fmt_delta(delta: float | None) -> tuple[str, bool]:
    if delta is None:
        return ("—", False)
    if abs(delta) < 0.05:
        return ("baseline", False)
    if delta < 0.0:
        return (f"−{abs(delta):.1f} b", True)
    return (f"+{delta:.1f} b", False)


def load_font_css(fonts_dir: Path) -> str:
    blocks: list[str] = []
    for family, weight, filename in FONT_SPECS:
        font_path = fonts_dir / filename
        if not font_path.is_file():
            raise FileNotFoundError(f"Missing bundled font: {font_path}")
        b64 = base64.b64encode(font_path.read_bytes()).decode("ascii")
        blocks.append(
            f"@font-face {{\n"
            f'  font-family: "{family}";\n'
            f"  font-style: normal;\n"
            f"  font-weight: {weight};\n"
            f'  src: url("data:font/woff2;base64,{b64}") format("woff2");\n'
            f"}}"
        )
    return "\n".join(blocks)


def analyze_row(row: dict[str, Any]) -> dict[str, Any]:
    estimates = [
        est
        for est in row.get("estimates", [])
        if est is not None and est.get("core_svp_bits") is not None
    ]
    ranked = sorted(estimates, key=lambda e: float(e["core_svp_bits"]))
    if not ranked:
        raise ValueError(f"No valid estimates found for target {row.get('target_id')}")

    leader = ranked[0]
    spec = next((e for e in ranked if e.get("model") == SPEC_BASELINE_MODEL), None)
    leader_bits = float(leader["core_svp_bits"])
    spec_bits = float(spec["core_svp_bits"]) if spec is not None else None
    delta = (leader_bits - spec_bits) if spec_bits is not None else None
    delta_text, is_shift = fmt_delta(delta)

    other_bits: list[float] = []
    for est in ranked:
        model = est.get("model")
        if model == leader.get("model"):
            continue
        if spec is not None and model == spec.get("model"):
            continue
        b = float(est["core_svp_bits"])
        # Keep the dial uncluttered when another model sits right on top of the
        # leader dot, spec tick, or an already-plotted hollow marker.
        if abs(b - leader_bits) < 1.8:
            continue
        if spec_bits is not None and abs(b - spec_bits) < 1.8:
            continue
        if not any(abs(b - prev) < 1.8 for prev in other_bits):
            other_bits.append(b)

    return {
        "target_id": str(row["target_id"]),
        "leader_bits": leader_bits,
        "spec_bits": spec_bits,
        "min_bits": float(ranked[0]["core_svp_bits"]),
        "max_bits": float(ranked[-1]["core_svp_bits"]),
        "other_bits": other_bits,
        "delta_text": delta_text,
        "is_shift": is_shift,
    }


def render_row_html(info: dict[str, Any], subtitle: str) -> str:
    target_id = html.escape(info["target_id"])
    subtitle_esc = html.escape(subtitle)
    best_str = f"{info['leader_bits']:.1f} b"
    delta_cls = "delta is-shift" if info["is_shift"] else "delta is-base"
    delta_str = html.escape(info["delta_text"])

    p_min = pct_on_spectrum(info["min_bits"])
    p_max = pct_on_spectrum(info["max_bits"])
    p_lead = pct_on_spectrum(info["leader_bits"])
    p_spec = pct_on_spectrum(info["spec_bits"]) if info["spec_bits"] is not None else None

    dial_parts = ['<span class="dial-wire"></span>']
    dial_parts.append(
        f'<span class="dial-span" style="left:{p_min:.2f}%;width:{max(0.0, p_max - p_min):.2f}%"></span>'
    )
    if info["is_shift"] and p_spec is not None:
        left = min(p_lead, p_spec)
        width = abs(p_spec - p_lead)
        dial_parts.append(
            f'<span class="dial-span is-shift" style="left:{left:.2f}%;width:{width:.2f}%"></span>'
        )
    for b in info["other_bits"]:
        dial_parts.append(
            f'<span class="dial-dot-other" style="left:{pct_on_spectrum(b):.2f}%"></span>'
        )
    if p_spec is not None:
        dial_parts.append(f'<span class="dial-tick-spec" style="left:{p_spec:.2f}%"></span>')
    lead_cls = "dial-dot-leader is-shift" if info["is_shift"] else "dial-dot-leader"
    dial_parts.append(f'<span class="{lead_cls}" style="left:{p_lead:.2f}%"></span>')

    return (
        '      <div class="table-row">\n'
        '        <div class="col-target">\n'
        f'          <div class="target-id">{target_id}</div>\n'
        f'          <div class="target-sub">{subtitle_esc}</div>\n'
        "        </div>\n"
        f'        <div class="col-best">{best_str}</div>\n'
        f'        <div class="col-delta"><span class="{delta_cls}">{delta_str}</span></div>\n'
        '        <div class="col-scale">\n'
        f'          <div class="dial-track">{"".join(dial_parts)}</div>\n'
        "        </div>\n"
        "      </div>"
    )


def build_html(standings: dict[str, Any], regime_id: str, fonts_dir: Path) -> str:
    regimes = standings.get("regimes", [])
    regime = next((r for r in regimes if r.get("id") == regime_id), None)
    if regime is None:
        avail = [r.get("id") for r in regimes]
        raise ValueError(f"Regime '{regime_id}' not found in standings.json (available: {avail})")

    rows_by_id = {r["target_id"]: r for r in regime.get("rows", [])}
    rendered_rows: list[str] = []
    for target_id, subtitle in FEATURED_TARGETS:
        if target_id not in rows_by_id:
            raise ValueError(f"Target '{target_id}' missing from regime '{regime_id}'")
        rendered_rows.append(render_row_html(analyze_row(rows_by_id[target_id]), subtitle))

    ref_headers = []
    ref_guides = []
    for bits, label, tier in NIST_REFS:
        pct = pct_on_spectrum(float(bits))
        ref_headers.append(
            f'<span class="ref-label" style="left:{pct:.2f}%">'
            f'<strong>{label}</strong><span class="ref-tier">{tier}</span></span>'
        )
        ref_guides.append(f'<span class="ref-guide" style="left:{pct:.2f}%"></span>')

    font_css = load_font_css(fonts_dir)

    return f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<style>
{font_css}

* {{
  box-sizing: border-box;
  margin: 0;
  padding: 0;
}}

html, body {{
  width: {WIDTH}px;
  height: {HEIGHT}px;
  overflow: hidden;
  background: #f4f4f2;
  color: #1a1a1a;
  font-family: "IBM Plex Sans", -apple-system, BlinkMacSystemFont, sans-serif;
  -webkit-font-smoothing: antialiased;
  text-rendering: geometricPrecision;
}}

.card {{
  width: {WIDTH}px;
  height: {HEIGHT}px;
  border-top: 6px solid #c43e14;
  padding: 0 56px;
  display: flex;
  flex-direction: column;
}}

.masthead {{
  height: 72px;
  display: flex;
  align-items: center;
  justify-content: space-between;
  border-bottom: 1px solid #d4d4cf;
}}

.wordmark {{
  font-size: 25px;
  font-weight: 600;
  letter-spacing: -0.02em;
  color: #1a1a1a;
}}

.domain {{
  font-family: "IBM Plex Mono", ui-monospace, monospace;
  font-size: 18px;
  font-weight: 400;
  color: #5b5b56;
}}

.hero {{
  padding: 20px 0 18px;
}}

.hero h1 {{
  font-size: 46px;
  font-weight: 600;
  letter-spacing: -0.025em;
  line-height: 1.1;
  color: #1a1a1a;
  margin-bottom: 10px;
}}

.hero h1 sub {{
  font-size: 0.62em;
  vertical-align: -0.14em;
  font-weight: 600;
}}

.hero p {{
  font-size: 20px;
  font-weight: 400;
  line-height: 1.38;
  color: #4e4e4a;
  max-width: 920px;
}}

.panel {{
  background: #ffffff;
  border-top: 2px solid #1a1a1a;
  border-left: 1px solid #e2e2de;
  border-right: 1px solid #e2e2de;
  border-bottom: 1px solid #d4d4cf;
  position: relative;
  flex: 0 0 auto;
}}

.panel-head {{
  display: grid;
  grid-template-columns: 248px 134px 136px 1fr;
  align-items: end;
  height: 60px;
  padding: 0 26px 10px;
  border-bottom: 1px solid #e2e2de;
  font-size: 14px;
  font-weight: 500;
  color: #5b5b56;
}}

.panel-head .col-best,
.panel-head .col-delta {{
  text-align: center;
}}

.scale-head {{
  display: flex;
  flex-direction: column;
  gap: 5px;
  padding-left: 18px;
  padding-right: 6px;
}}

.scale-title {{
  font-size: 13px;
  font-weight: 500;
  color: #5b5b56;
}}

.scale-refs {{
  position: relative;
  height: 18px;
}}

.ref-label {{
  position: absolute;
  bottom: 0;
  transform: translateX(-50%);
  white-space: nowrap;
  font-size: 13px;
  line-height: 1;
}}

.ref-label strong {{
  font-family: "IBM Plex Mono", ui-monospace, monospace;
  font-weight: 500;
  color: #1a1a1a;
  margin-right: 3px;
}}

.ref-tier {{
  font-size: 12px;
  color: #767670;
}}

.rows-wrap {{
  position: relative;
}}

.guides-overlay {{
  position: absolute;
  top: 0;
  bottom: 0;
  left: 562px;
  right: 32px;
  pointer-events: none;
  z-index: 1;
}}

.ref-guide {{
  position: absolute;
  top: 0;
  bottom: 0;
  width: 0;
  border-left: 1.5px dashed #d8d8d3;
}}

.table-row {{
  display: grid;
  grid-template-columns: 248px 134px 136px 1fr;
  align-items: center;
  height: 78px;
  padding: 0 26px;
  border-bottom: 1px solid #ecece8;
  position: relative;
  z-index: 2;
}}

.table-row:last-child {{
  border-bottom: none;
}}

.target-id {{
  font-family: "IBM Plex Mono", ui-monospace, monospace;
  font-size: 18px;
  font-weight: 500;
  color: #1a1a1a;
  line-height: 1.25;
}}

.target-sub {{
  font-size: 14px;
  color: #666660;
  margin-top: 3px;
}}

.table-row .col-best {{
  font-family: "IBM Plex Mono", ui-monospace, monospace;
  font-size: 20px;
  font-weight: 500;
  color: #1a1a1a;
  text-align: center;
  font-variant-numeric: tabular-nums;
}}

.col-delta {{
  text-align: center;
}}

.delta {{
  font-family: "IBM Plex Mono", ui-monospace, monospace;
  font-size: 18px;
  font-weight: 500;
  font-variant-numeric: tabular-nums;
}}

.delta.is-shift {{
  color: #c43e14;
}}

.delta.is-base {{
  font-family: "IBM Plex Sans", sans-serif;
  font-size: 16px;
  font-weight: 400;
  color: #666660;
}}

.col-scale {{
  padding-left: 18px;
  padding-right: 6px;
}}

.dial-track {{
  position: relative;
  height: 36px;
  width: 100%;
}}

.dial-wire {{
  position: absolute;
  left: 0;
  right: 0;
  top: 50%;
  height: 2px;
  margin-top: -1px;
  background: #d5d5d0;
}}

.dial-span {{
  position: absolute;
  top: 50%;
  height: 2.5px;
  margin-top: -1.25px;
  background: #8a8a84;
  z-index: 2;
}}

.dial-span.is-shift {{
  height: 3.5px;
  margin-top: -1.75px;
  background: #c43e14;
  z-index: 3;
}}

.dial-dot-other {{
  position: absolute;
  top: 50%;
  width: 11px;
  height: 11px;
  margin-left: -5.5px;
  margin-top: -5.5px;
  border-radius: 50%;
  background: #ffffff;
  border: 2px solid #4e4e4a;
  z-index: 4;
}}

.dial-tick-spec {{
  position: absolute;
  top: 50%;
  width: 2.5px;
  height: 24px;
  margin-left: -1.25px;
  margin-top: -12px;
  background: #1a1a1a;
  z-index: 5;
}}

.dial-dot-leader {{
  position: absolute;
  top: 50%;
  width: 13px;
  height: 13px;
  margin-left: -6.5px;
  margin-top: -6.5px;
  border-radius: 50%;
  background: #1a1a1a;
  box-shadow: 0 0 0 2px #ffffff;
  z-index: 6;
}}

.dial-dot-leader.is-shift {{
  background: #c43e14;
}}

.footer {{
  margin-top: 18px;
  padding-top: 18px;
  border-top: 1px solid #d4d4cf;
  display: flex;
  align-items: center;
  justify-content: space-between;
  font-size: 15px;
  color: #5b5b56;
}}

.legend {{
  display: flex;
  align-items: center;
  gap: 24px;
}}

.legend-item {{
  display: inline-flex;
  align-items: center;
  gap: 8px;
}}

.lg-dot-lead {{
  width: 11px;
  height: 11px;
  border-radius: 50%;
  background: #c43e14;
  display: inline-block;
}}

.lg-tick {{
  width: 2.5px;
  height: 16px;
  background: #1a1a1a;
  display: inline-block;
}}

.lg-dot-other {{
  width: 10px;
  height: 10px;
  border-radius: 50%;
  background: #ffffff;
  border: 2px solid #4e4e4a;
  display: inline-block;
}}

.meta-right {{
  font-family: "IBM Plex Mono", ui-monospace, monospace;
  font-size: 14.5px;
  color: #5b5b56;
}}
</style>
</head>
<body>
  <div class="card">
    <header class="masthead">
      <div class="wordmark">msis-bench</div>
      <div class="domain">msis-bench.org</div>
    </header>

    <section class="hero">
      <h1>MSIS<sub>∞</sub> Security Standings</h1>
      <p>Competing Rust attack estimators and scaled challenges for FIPS 204 ML-DSA, threshold signatures, and infinity-norm lattice schemes.</p>
    </section>

    <section class="panel">
      <div class="panel-head">
        <div>FIPS 204 Target (SUF)</div>
        <div class="col-best">Best Attack</div>
        <div class="col-delta">vs. Spec</div>
        <div class="scale-head">
          <div class="scale-title">Core-SVP Scale (bits)</div>
          <div class="scale-refs">{"".join(ref_headers)}</div>
        </div>
      </div>

      <div class="rows-wrap">
        <div class="guides-overlay">{"".join(ref_guides)}</div>
{chr(10).join(rendered_rows)}
      </div>
    </section>

    <footer class="footer">
      <div class="legend">
        <span class="legend-item"><span class="lg-dot-lead"></span>Leading solver (beats spec)</span>
        <span class="legend-item"><span class="lg-tick"></span>Spec baseline</span>
        <span class="legend-item"><span class="lg-dot-other"></span>Other solver</span>
      </div>
      <div class="meta-right">Classical Core-SVP (Zero-D4f) · ePrint 2026/3399</div>
    </footer>
  </div>
</body>
</html>
"""


def find_chrome() -> str:
    env_bin = os.environ.get("CHROME_BIN")
    if env_bin and Path(env_bin).is_file():
        return env_bin
    for name in (
        "google-chrome",
        "google-chrome-stable",
        "chromium",
        "chromium-browser",
    ):
        found = shutil.which(name)
        if found:
            return found
    mac_candidates = [
        "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome",
        "/Applications/Chromium.app/Contents/MacOS/Chromium",
    ]
    for path in mac_candidates:
        if Path(path).is_file():
            return path
    raise RuntimeError(
        "No Chrome/Chromium binary found (checked CHROME_BIN, PATH, and /Applications). "
        "Install Chrome/Chromium or set CHROME_BIN."
    )


def png_dimensions(path: Path) -> tuple[int, int]:
    data = path.read_bytes()
    if len(data) < 24 or data[:8] != b"\x89PNG\r\n\x1a\n":
        raise RuntimeError(f"Output file is not a valid PNG: {path}")
    return struct.unpack(">II", data[16:24])


def render_png(html_content: str, out_path: Path) -> None:
    chrome = find_chrome()
    out_path.parent.mkdir(parents=True, exist_ok=True)

    with tempfile.TemporaryDirectory(prefix="msis-og-") as tmpdir:
        tmp = Path(tmpdir)
        html_path = tmp / "og-card.html"
        profile_dir = tmp / "profile"
        html_path.write_text(html_content, encoding="utf-8")

        cmd = [
            chrome,
            "--headless=new",
            "--no-sandbox",
            "--disable-gpu",
            "--disable-dev-shm-usage",
            "--hide-scrollbars",
            "--force-device-scale-factor=1",
            f"--user-data-dir={profile_dir}",
            f"--window-size={WIDTH},{HEIGHT}",
            f"--screenshot={out_path.resolve()}",
            html_path.resolve().as_uri(),
        ]
        res = subprocess.run(cmd, capture_output=True, text=True, check=False)
        if res.returncode != 0 or not out_path.is_file():
            raise RuntimeError(
                f"Chrome failed (rc={res.returncode}):\n{res.stderr.strip()}"
            )

    w, h = png_dimensions(out_path)
    if (w, h) != (WIDTH, HEIGHT):
        raise RuntimeError(
            f"Expected {WIDTH}x{HEIGHT} PNG, got {w}x{h} from {chrome}"
        )


def main() -> int:
    repo_root = Path(__file__).resolve().parent.parent
    parser = argparse.ArgumentParser(
        description="Render site/og-card.png (1200x630) from site/data/standings.json."
    )
    parser.add_argument(
        "--standings",
        type=Path,
        default=repo_root / "site" / "data" / "standings.json",
        help="Path to standings.json (default: site/data/standings.json)",
    )
    parser.add_argument(
        "--fonts-dir",
        type=Path,
        default=repo_root / "site" / "fonts",
        help="Path to bundled IBM Plex woff2 fonts (default: site/fonts)",
    )
    parser.add_argument(
        "--regime",
        default="classical-nod4f-nominal",
        help="Standings regime ID to plot (default: classical-nod4f-nominal)",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=repo_root / "site" / "og-card.png",
        help="Output PNG path (default: site/og-card.png)",
    )
    args = parser.parse_args()

    standings = json.loads(args.standings.read_text(encoding="utf-8"))
    html_doc = build_html(standings, args.regime, args.fonts_dir)
    render_png(html_doc, args.out)
    print(f"Rendered {WIDTH}x{HEIGHT} OpenGraph card to {args.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
