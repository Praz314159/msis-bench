---
name: msis-bench
description: Light-mode Public Scientific Observatory design system for the MSIS_infty Post-Quantum Security Ledger
colors:
  canvas-alabaster: "#f7f8fa"
  sheet-white: "#ffffff"
  tint-slate: "#eef1f5"
  hover-slate: "#f1f4f8"
  ink-primary: "#141619"
  ink-secondary: "#434d5b"
  ink-muted: "#5a6575"
  rule-heavy: "#141619"
  rule-mid: "#bcc4d0"
  rule-light: "#dfe4ec"
  observatory-navy: "#18304d"
  shift-terracotta: "#9e3b24"
  shift-wash: "#fbf0ec"
  verified-pine: "#17663e"
  verified-wash: "#edf7f1"
  open-ochre: "#7c4d00"
  open-wash: "#fcf6e8"
  neutral-mark: "#8d96a3"
typography:
  display:
    fontFamily: "Source Serif 4, Georgia, serif"
    fontSize: "2rem"
    fontWeight: 600
    lineHeight: 1.16
    letterSpacing: "-0.02em"
  section-heading:
    fontFamily: "Source Serif 4, Georgia, serif"
    fontSize: "1.25rem"
    fontWeight: 600
    lineHeight: 1.25
    letterSpacing: "-0.015em"
  body:
    fontFamily: "Source Sans 3, -apple-system, sans-serif"
    fontSize: "0.9375rem"
    fontWeight: 400
    lineHeight: 1.6
  tabular-data:
    fontFamily: "JetBrains Mono, ui-monospace, monospace"
    fontSize: "0.8125rem"
    fontWeight: 500
    lineHeight: 1.4
    fontFeature: "tnum"
  table-label:
    fontFamily: "Source Sans 3, -apple-system, sans-serif"
    fontSize: "0.75rem"
    fontWeight: 600
    lineHeight: 1.3
rounded:
  none: "0px"
spacing:
  xs: "4px"
  sm: "8px"
  md: "16px"
  lg: "24px"
  xl: "40px"
---

# Design System: msis-bench

## Overview

**Creative North Star: "Public Scientific Observatory"**

`msis-bench` presents post-quantum lattice cryptanalysis in the visual tradition of an authoritative public scientific broadsheet (Epoch AI, Our World in Data, NIST public bulletins). A full-width light-mode masthead opens onto a calm, hairline-ruled editorial brief paired with dense, solver-agnostic competition tables and deep-linkable Scheme and Solver dossiers.

Every design decision rejects generic developer-dashboard chrome: strictly light mode, no dark sidebar, no KPI card grids, no drop shadows, no eyebrow kickers, and no rounded pill badges.

## Colors

### Surfaces
- **Cool Alabaster (`#f7f8fa`)** page canvas paired with pure white data tables and dossiers (`#ffffff`) and subtle cool slate structural bands (`#eef1f5`), giving crisp visual lift with zero drop shadows.

### Ink & Signal Hierarchy
- **Primary Ink (`#141619`):** Headlines, numeric values, heavy `2px` masthead rules, and `1.5px` booktabs table rules.
- **Observatory Navy (`#18304d`):** Active navigation underlines, active regime controls, interactive Scheme/Solver links, focus outlines, and NIST reference labels.
- **Editorial Terracotta (`#9e3b24`) on `#fbf0ec`:** Strictly reserved for competing solvers achieving a strictly lower Core-SVP cost than the scheme's published spec baseline (`Δ < 0`). Unambiguous for both cryptographers and the general public without alarmism.
- **Archival Pine (`#17663e`) on `#edf7f1`:** Strictly reserved for verified intact status and 128-bit verified `SOLVED` challenge solutions.
- **Open Ochre (`#7c4d00`) on `#fcf6e8`:** Strictly reserved for `OPEN` challenge rungs.
- **Neutral Mark (`#8d96a3`):** Non-leading competing solver markers on the security spectrum.

## Typography

Self-hosted variable WOFF2 fonts (`site/fonts/`):
- **Headlines & Dossier Titles:** `Source Serif 4` (weights 400–600, italic 400–600).
- **Expository Prose & Navigation:** `Source Sans 3` (weights 400–600).
- **Tabular Numerals, IDs & CLI Commands:** `JetBrains Mono` (weights 400–600) with `font-variant-numeric: tabular-nums`.

## Layout

- **Full-Width Broadsheet Container:** Centered `max-width: 1380px` (`padding: 0 32px` desktop, `0 16px` mobile). No permanent dark sidebar.
- **Masthead:** Thin top provenance strip + main masthead with serif wordmark and underlined horizontal navigation (`Standings`, `Schemes`, `Solvers`, `Challenges`, `Guide`).
- **Two-Column Opener:** Asymmetric `1.55fr / 1fr` opening brief paired with a flat hairline-ruled "State of Play" summary ledger (collapses cleanly to 1 column below `920px`).
- **Fixed-Scale Security Spectrum (`88–304 b`):** Continuous `1px` dashed vertical NIST guides at `128 (L1/2)`, `192 (L3)`, and `256 (L5)` bits, plotting every competing solver simultaneously with CSS percentage positioning (zero circle distortion at any width).

## Elevation & Shapes

Strictly flat (`box-shadow: none`) and sharp architectural `0px` corners across every control, sheet, stamp, and input.
