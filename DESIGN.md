---
name: msis-bench
description: Dieter Rams / Braun industrial precision design system for the MSIS_infty post-quantum security benchmark
colors:
  ground-matte: "#f4f4f2"
  surface-white: "#ffffff"
  recess-track: "#eaeae6"
  hover-matte: "#f7f7f5"
  ink-charcoal: "#1a1a1a"
  ink-secondary: "#4e4e4a"
  ink-muted: "#666660"
  hairline: "#e2e2de"
  rule: "#cfcfca"
  signal-vermilion: "#c43e14"
  led-ok: "#237a4b"
  led-open: "#9a6700"
typography:
  display:
    fontFamily: "IBM Plex Sans, -apple-system, Helvetica Neue, sans-serif"
    fontSize: "1.875rem"
    fontWeight: 600
    lineHeight: 1.2
    letterSpacing: "-0.025em"
  section-heading:
    fontFamily: "IBM Plex Sans, -apple-system, Helvetica Neue, sans-serif"
    fontSize: "1.25rem"
    fontWeight: 600
    lineHeight: 1.25
    letterSpacing: "-0.02em"
  body:
    fontFamily: "IBM Plex Sans, -apple-system, Helvetica Neue, sans-serif"
    fontSize: "0.9375rem"
    fontWeight: 400
    lineHeight: 1.6
  tabular-data:
    fontFamily: "IBM Plex Sans, -apple-system, Helvetica Neue, sans-serif"
    fontSize: "0.84375rem"
    fontWeight: 500
    lineHeight: 1.4
    fontFeature: "tnum"
  code:
    fontFamily: "IBM Plex Mono, ui-monospace, monospace"
    fontSize: "0.78125rem"
    fontWeight: 400
    lineHeight: 1.5
rounded:
  bevel: "2px"
  track: "3px"
spacing:
  xs: "4px"
  sm: "8px"
  md: "16px"
  lg: "24px"
  xl: "36px"
---

# Design System: msis-bench

## Overview

**Creative North Star: "Precision Instrument" (Dieter Rams / Braun / Vitsœ)**

`msis-bench` is designed as a quiet, honest measurement instrument: matte neutral surfaces, one disciplined industrial grotesque typeface (`IBM Plex Sans`), proportional tabular numerals, and a single precision signal color (`#c43e14` vermilion). Monospace (`IBM Plex Mono`) is strictly reserved for actual CLI commands and file paths — never used as decorative costume on prose, counts, or tables.

## Colors

- **Ground (`#f4f4f2`):** Matte industrial off-white.
- **Surface (`#ffffff`):** Clean white data tables and manual sheets separated by `1px` hairlines (`#e2e2de` / `#cfcfca`).
- **Recess (`#eaeae6`):** Tactile segmented control tracks holding crisp white active keycaps (`2px` micro-bevel).
- **Ink (`#1a1a1a`, `#4e4e4a`, `#666660`):** Charcoal and neutral warm-gray text hierarchy.
- **Sole Signal (`#c43e14`):** Braun signal vermilion reserved exclusively for active tab underline, link hover, and leading solvers improving below the spec baseline.
- **Precision Indicator Dots (`#237a4b`, `#9a6700`):** Used strictly as `7px` circular LED dots for verified intact / solved / open status.

## Typography

- **Primary (`IBM Plex Sans`, self-hosted WOFF2, weights 400 / 500 / 600):** All headings, prose, labels, and tables (`font-variant-numeric: tabular-nums` on all numeric cells).
- **Code Only (`IBM Plex Mono`, self-hosted WOFF2, weights 400 / 500):** Strictly inside `<pre><code>`, `.cli-box`, and inline file paths.
