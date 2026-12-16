# Product Context — msis-bench

## Mission
`msis-bench` is an open benchmark and public security tracker for infinity-norm Module-SIS (`MSIS∞`) and `SIS∞` — a foundational post-quantum hardness assumption underpinning NIST's standardized FIPS 204 (`ML-DSA`) signature scheme, threshold and masked signing protocols, lattice commitments, and post-quantum proof systems.

Any cryptosystem whose security reduces to `MSIS∞` can be added as a declarative TOML specification under `schemes/` (tagged with its primitive `category`) and evaluated uniformly by every competing attack estimator.

## Audience
Designed to be simultaneously legible to a **broad security-conscious public** and completely rigorous for **lattice cryptographers**:
- **Primary public readers:** Security engineers, TLS/PKI maintainers, policymakers, standards observers, journalists, and technical decision-makers tracking whether deployed post-quantum signatures maintain their security margins.
- **Specialist readers:** Lattice cryptanalysts, scheme designers, and solver authors competing to tighten attack cost estimates or solve scaled 128-bit verified `MSIS∞` challenges.

## Core Information Architecture
The ledger is organized around two symmetric, clickable, solver-agnostic entities — never hardcoded to one paper's taxonomy:
1. **Standings (`#standings`):** The front-page competition table pinning NIST Standards (`FIPS 204 ML-DSA`) above the fold, paired with a data-driven primitive category filter (`All`, `Standards`, `Threshold`, `Historical`, plus `Signatures`, `Proof Systems`, `Commitments` automatically as specs are added) and a fixed-scale Core-SVP dial against NIST's `128 / 192 / 256`-bit guides.
2. **Schemes & Targets (`#schemes`, `#scheme/<suite>`, `#target/<id>`):** Dedicated dossiers pairing a plain-English real-world assessment with a ranked head-to-head solver table, full lattice parameters (`q, d, k, ℓ, s, ρ₂, ρ₄, β_q`), and reproducible CLI commands.
3. **Solvers (`#solvers`, `#solver/<id>`):** Dedicated dossiers for every competing attack estimator (`split-expanded`, `split-strict-bdgl`, `split-strict-passive`, `dilithium-rand`, `le-zgsa`, and any future PR-submitted solver automatically), documenting its attack strategy, assumptions, source code, record count, and full scoreboard.
4. **Challenges (`#challenges`):** The scaled `MSIS∞` Challenge Hall of Fame tracking concrete, runnable implementations verified in exact 128-bit arithmetic by GitHub Actions.
5. **Guide & Contributing (`#guide`):** A plain-English primer on reading Core-SVP security numbers alongside reproducible PR instructions for submitting new schemes, solvers, or challenge records.

## Editorial & Design Principles
- **Honest, non-alarmist exposition:** Clearly distinguish Core-SVP asymptotic models from concrete gate/memory costs so readers understand both genuine cryptanalytic progress and why NIST's FIPS 204 security categories remain intact.
- **Strictly light-mode public broadsheet:** Full-width editorial masthead (no dark app sidebar), zero drop shadows, zero KPI card grids, zero rounded pill badges, zero AI dashboard clutter.
- **Data-driven & extensible:** All figures derive directly from `site/data/standings.json` and `site/data/challenges.json`; any newly registered solver or scheme appears automatically across Standings, Schemes, and Solvers.
