# Changelog

## [0.2.1] - 2026-12-22
### Fixed
- Text called the shear-buckling formula Haringx's. `verify.py` uses Engesser's, `P_E / (1 + P_E/GA)`. The two differ by 3 parts in a million or less here. The formula and every number stay as they were.
- The 12.28x `EI` per kilogram over the titanium octet read as a gain from the geometry. The K13D2U laminate's own `E/rho` gives 12.16x. In one material this mast and an octet are within 1%.
- `HANDOFF.md` counted 5 must-fail controls in `verify.py`. There are 9.
### Added
- `octet_section.py` computes that split, and `tests/test_attribution.py` pins both points. The certificate is unchanged (2.0.0).

## [0.2.0] - 2026-12-21
### Fixed
- Stowed length used the 3.3166x cell-volume ratio. A mast axis shortens by `(2+sqrt2)/sqrt6 = 1.3938x`, so the 5 m boom stows to 3.587 m, not 1.508 m, and the 15 m mast to 10.762 m, not 4.523 m.
- Stiffness came from the infinite lattice while the mast was one cell wide. That mast has no pore cables and at least `5(N-1)` mechanisms. Benchmarks now use 2 x 2 cells and the stiffness of the finite section (`EI` 365.0 kN·m², was 586.1).
- Minimum cable pretension left out root bending (86.9 N, was 17.7 N), and the strut check left out bending and most of the pretension compression (safety factor 13.9, was 803.5).
### Added
- `evaluate_finite_section`, two must-fail controls, `tests/test_finite_section.py`, a second NumPy model in `studies/finite-section-mast/`, and a CI workflow.
- `bracing_search.py`: extra cables cannot stop the last two mechanisms per bay in the family searched; four short struts can. `octet_section.py`: the like-for-like advantage over the titanium octet is about 12.1x.
### Changed
- `evaluate_incentre_mast` requires `cells_across`. Certificate version is 2.0.0.

## [0.1.0] - 2026-11-14
### Added
- Initialized `aska-physical/cfrp-masts` baseline (`README.md`, `HANDOFF.md`, `CHANGELOG.md`, `verify.py`, `results/certificate.json`).
- Verified `5.0 m` K13D2U space boom (`14.06 kg`, `14.02x` specific `EI` vs. Ti-6Al-4V octet, `38.5x` lower thermal drift vs. Al 6061, `1.51 m` stowed length) and `15.0 m` T1100G telecom mast (`4.52 m` stowed) with Timoshenko shear, Haringx buckling, and 5 must-fail controls.
