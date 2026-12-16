# Product Context — msis-bench

## Mission
`msis-bench` is a public scientific observatory and open-source competition ledger tracking the concrete hardness of infinity-norm Module-SIS (`MSIS∞`) — the mathematical assumption protecting NIST's standardized post-quantum digital signatures (beginning with FIPS 204 `ML-DSA`) during the global transition to post-quantum cryptography.

## Audience
Designed to be simultaneously legible to a **broad security-conscious public** and completely rigorous for **lattice cryptographers**:
- **Primary public readers:** Security engineers, TLS/PKI maintainers, policymakers, standards observers, journalists, and technical decision-makers tracking whether deployed post-quantum signatures maintain their security margins.
- **Specialist readers:** Lattice cryptanalysts, scheme designers, and solver authors competing to tighten attack cost estimates or solve scaled 128-bit verified `MSIS∞` challenges.

## Core Information Architecture
The ledger is organized around two symmetric, clickable, solver-agnostic entities — never hardcoded to one paper's taxonomy:
1. **Standings (`#standings`):** The front-page competition table showing each tracked target, its NIST security tier, the strongest (lowest-cost) known attack across all competing solvers, the leading solver ID, the shift relative to the scheme's published spec baseline, and a fixed-scale security spectrum against NIST's `128 / 192 / 256`-bit reference levels.
2. **Schemes & Targets (`#schemes`, `#scheme/<suite>`, `#target/<id>`):** Dedicated dossiers pairing a plain-English real-world assessment with a ranked head-to-head solver table, full lattice parameters (`q, d, k, ℓ, s, ρ₂, ρ₄, β_q`), and reproducible CLI commands.
3. **Solvers (`#solvers`, `#solver/<id>`):** Dedicated dossiers for every competing attack estimator (`split-expanded`, `split-strict-bdgl`, `split-strict-passive`, `dilithium-rand`, `le-zgsa`, and any future PR-submitted solver automatically), documenting its attack strategy, assumptions, source code, record count, and full scoreboard.
4. **Challenges (`#challenges`):** The scaled `MSIS∞` Challenge Hall of Fame tracking concrete, runnable implementations verified in exact 128-bit arithmetic by GitHub Actions.
5. **Guide & Contributing (`#guide`):** A plain-English primer on reading Core-SVP security numbers alongside reproducible PR instructions for submitting new schemes, solvers, or challenge records.

## Editorial & Design Principles
- **Honest, non-alarmist exposition:** Clearly distinguish Core-SVP asymptotic models from concrete gate/memory costs so readers understand both genuine cryptanalytic progress and why NIST's FIPS 204 security categories remain intact.
- **Strictly light-mode public broadsheet:** Full-width editorial masthead (no dark app sidebar), zero drop shadows, zero KPI card grids, zero rounded pill badges, zero AI dashboard clutter.
- **Data-driven & extensible:** All figures derive directly from `site/data/standings.json` and `site/data/challenges.json`; any newly registered solver or scheme appears automatically across Standings, Schemes, and Solvers.
