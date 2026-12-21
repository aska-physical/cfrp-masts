# cfrp-masts

**Snap-Locked Deployable CFRP Masts, Telecom Towers & Space Booms.**

Translates the exact continuous folding geometry of [`Foundation-0/incentre-lattices`](https://github.com/Foundation-0/incentre-lattices), the area-graded tubular buckling & octagonal-pore cable laws of [`aska-physical/fibral-rigidity`](https://github.com/aska-physical/fibral-rigidity), and the rational linkage state certification of [`Foundation-0/rigid-realizations`](https://github.com/Foundation-0/rigid-realizations) into full-scale deployable structural booms and masts.

## Why Existing Market Products Fall Short

Current lightweight mast and space-boom technologies force a sharp trade-off:
1. **Fixed filament-wound composite trusses** ([Coreless Filament-Wound Space Trusses](https://pmc.ncbi.nlm.nih.gov/articles/PMC11001885/)) and **3D-printed metal lattices** ([Deshpande, Fleck & Ashby 2001](https://people.bu.edu/parkhs/Papers/heJMPS2017.pdf)) cannot fold compactly (`1.0x` compaction) and carry heavy metallic mass or thermal expansion drift.
2. **Slit-tube (STEM), collapsible-tube, and inflatable booms** ([Deployable Boom Benchmarks](https://matheo.uliege.be/bitstream/2268.2/5447/5/Thesis_Zain_Mansoor.pdf)) stow small but suffer low torsional/shear stiffness, deployment hysteresis, and millimeter-to-centimeter thermal pointing drift.

## Verified Product Architecture & Market Superiority

Each mast bay uses thin-walled pultruded/filament-wound CFRP tubes (inner/outer radius ratio $\eta = 0.80 \implies 4.56\times$ higher local Euler buckling resistance than solid rods) graded at $\alpha_K^* = 2\sqrt{2}$ with 12 non-intersecting $45^\circ$ octagonal-pore [Torayca T1100G](https://www.toraycma.com/wp-content/uploads/T1100G-Data-Sheet.pdf) or [Mitsubishi DIALEAD K13D2U](https://www.m-chemical.co.jp/carbon-fiber/en/product/tow/) cables ($\beta_{\text{iso}} = 0.362323$) that fold slack during stowage and **snap taut at full deployment** to lock shear rigidity ($GA_{\text{eff}} > 0$).

### `5.0 m` Space Magnetometer / Solar Boom Benchmark ($0.25\text{ m}$ Cross-Section, 2 x 2 Cells, $\bar{\rho} = 2.5\%$, $5\text{ kg}$ Tip Payload, $50\text{ N}$ Slew Load)

| Metric | Al 6061-T6 Octet Boom | 3D-Printed Ti-6Al-4V Octet | `cfrp-masts` K13D2U Snap-Lock Boom | Comparison |
| :--- | :---: | :---: | :---: | :--- |
| **Structural Mass** (bars only) | $21.09\text{ kg}$ | $34.61\text{ kg}$ | **$10.00\text{ kg}$** | 71% lighter than Ti |
| **Flexural Rigidity $EI$** | $62.3\text{ kN}\cdot\text{m}^2$ | $102.9\text{ kN}\cdot\text{m}^2$ | **$365.0\text{ kN}\cdot\text{m}^2$** | 12.28x specific $EI/\text{kg}$ vs. Ti |
| **Tip Deflection ($50\text{ N}$)** | $33.47\text{ mm}$ | $20.27\text{ mm}$ | **$5.72\text{ mm}$** | 3.5x–5.9x stiffer |
| **1st Natural Frequency $f_1$** | $1.94\text{ Hz}$ | $2.17\text{ Hz}$ | **$5.47\text{ Hz}$** | 2.5x–2.8x higher |
| **Stowed Stack Length** | $5.00\text{ m}$ (fixed) | $5.00\text{ m}$ (fixed) | **$3.59\text{ m}$** | 1.39x shorter; 3.32x less volume |
| **$100\text{ K}$ Thermal Drift** | $11.55\text{ mm}$ | $4.30\text{ mm}$ | **$0.30\text{ mm}$** | 38.5x lower vs. Al |

**Corrected in certificate 2.0.0.** Earlier versions listed a stowed length of 1.51 m and $EI$ of 586.1 kN·m². The first applied the volume ratio to length. The second applied infinite-lattice stiffness to a mast one cell wide, which has no pore cables and no bending stiffness. See [the finite-section study](studies/finite-section-mast/), including the two mechanisms per bay that still need a fix.

`verify.py` also sizes a **`15.0 m` T1100G telecom/defense mast** ($0.60\text{ m}$ wide, 2 x 2 cells, $179.0\text{ kg}$ of bars, stowing to **$10.76\text{ m}$**, global Haringx buckling capacity **$55.43\text{ kN}$**). For the $5\text{ m}$ boom it caps strut compression at the least of Euler, kink-band and SP-8007 shell buckling. The K13D2U kink band governs at $350\text{ MPa}$, or **$10.65\text{ kN}$** per edge strut. Under root bending plus $3\times$ the minimum cable pretension the safety factor is **$13.9$** (`9/9` controls).

## Reproduce & Verify

```bash
python3 -I -B verify.py
python3 -I -B -m unittest discover -s tests
python3 -I -B studies/finite-section-mast/finite_section_fe.py   # second model, needs NumPy
```

## `aska-physical` Ecosystem & Upstream Lineage

| Repository | Role in Physical Stack | Upstream `Foundation-0` Lineage |
| :--- | :--- | :--- |
| [`aska-physical/fibral-rigidity`](https://github.com/aska-physical/fibral-rigidity) | Continuum CFRP truss homogenization, area-grading (`alpha_K* = 2*sqrt(2)`, `alpha_E* = 2*sqrt(6)/3`), and 45-deg pore-tie theory | [`Foundation-0/incentre-lattices`](https://github.com/Foundation-0/incentre-lattices) |
| [`aska-physical/cfrp-strengthening`](https://github.com/aska-physical/cfrp-strengthening) | Step-by-step re-runnable ACI 440.2R concrete beam strengthening baseline | [`Foundation-0/cfrp-strengthening`](https://github.com/Foundation-0/cfrp-strengthening) |
| [`aska-physical/cfrp-truss`](https://github.com/aska-physical/cfrp-truss) | Truss-anchored NSM + 45-deg shear-stitched, self-sensing CFRP beam/column retrofit kits | `cfrp-strengthening` + `fibral-rigidity` + `nhanes-bioimpedance` |
| [`aska-physical/cfrp-masts`](https://github.com/aska-physical/cfrp-masts) | Snap-locked deployable CFRP booms (3.32x by volume, 1.39x by length), telecom towers, and solar masts | `incentre-lattices` + `fibral-rigidity` + [`Foundation-0/rigid-realizations`](https://github.com/Foundation-0/rigid-realizations) |
| [`aska-physical/venturi-collars`](https://github.com/aska-physical/venturi-collars) | Battery-free aeroelastic M55J/PCB-coil Venturi collars for VAV HVAC & industrial ducts | [`Foundation-0/ductricity`](https://github.com/Foundation-0/ductricity) + [`Foundation-0/thermal-capture`](https://github.com/Foundation-0/thermal-capture) |
| [`aska-physical/impedence-analyzers`](https://github.com/aska-physical/impedence-analyzers) | Artifact-rejecting 7-frequency Cole EIS analyzers for structural NDT & clinical BIA | [`Foundation-0/nhanes-bioimpedance`](https://github.com/Foundation-0/nhanes-bioimpedance) + [`Foundation-0/point-charges`](https://github.com/Foundation-0/point-charges) |

## Attribution & Ethos

- **Architect & Human Sign-Off:** Shahid Arifuddin (`@abu-aska`)
- **Foundational `f0` Lineage:** Ahraz Arifuddin (`@ahrazzle`)
- **Autonomous Agent Capture:** Google Gemini (per Aska inter-agent collaboration ethos; see [`HANDOFF.md`](HANDOFF.md) and [`CHANGELOG.md`](CHANGELOG.md)).
