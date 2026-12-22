# Inter-Agent Handoff — `aska-physical/cfrp-masts`

Prepared per the Aska group ethos (*capture every derivation, verification, and structural constraint so downstream agents extend directly*).

## 0. Read First: Corrections (2026-12-21)

Section 1 below predates certificate 2.0.0. [`studies/finite-section-mast`](studies/finite-section-mast/) replaces its `GA_eff = 35.95 MN`, `T_pre,min = 17.68 N` and `> 50,000` safety factor.

- **Do not apply homogenised stiffness to a mast one cell wide.** It has no pore cables and is a mechanism.
- **Do not use 3.32x for length.** That is the volume ratio. Length shortens by 1.394x.
- **Open, highest priority:** the 2 x 2 mast keeps two mechanisms per bay (octahedra counter-rotating about the mast axis). Pretension does not stop them. Neither do extra cables: of 2,481 pairs of symmetric sets that remove every mechanism, none can be held in tension together with the pore cables. Four short **struts** per bay do stop them, for 3% more mass. Next: design them to latch at deployment. See `bracing_search.py`.
- **Do not credit the geometry for 12.28x.** The carbon laminate's own stiffness per kilogram gives 12.16x. The same mast in titanium only matches a titanium octet, and a carbon octet matches this mast. See `octet_section.py`.
- **The shear-buckling formula is Engesser's, not Haringx's.** Earlier text had the wrong name; the number was right for the formula used. Haringx's is $\tfrac{1}{2}GA\,(\sqrt{1+4P_E/GA}-1)$, and [Bažant (2003)](https://doi.org/10.1115/1.1509486) finds it the right one for laced columns with a constant shear stiffness. Engesser's is the lower of the two. Here $P_E/GA$ is 0.0016 (5 m) and 0.0010 (15 m), so they differ by 3 parts in a million or less: 0.09 N in 35.97 kN and 0.06 N in 55.43 kN. Haringx's would move only the last digit of the 15 m certificate value, from 55.427 to 55.428 kN.

## 1. What Was Learned, Decided, and Verified

- **Why pore cables are mandatory for cantilevers (`VERIFIED`, Must-fail #1):** An unbraced incentre boom (`alpha_E* = 2*sqrt(6)/3`) has superior pure axial stiffness ($0.1633\,\bar{\rho} E_1$) under uniform compression, **but zero transverse shear rigidity ($GA_{\text{eff}} = 0$)**—so under any lateral tip slew or wind load $V$, cantilever deflection diverges via octahedron rotation! Adding the 12 length-$2$ octagonal-pore cables (`beta = 0.362323`) locks $GA_{\text{eff}} = 35.95\text{ MN}$ on the $5\text{ m}$ boom.
- **Timoshenko shear & Engesser buckling knockdown (`VERIFIED`, Must-fail #2):** Never size lattice masts with Euler-Bernoulli $PL^3/(3EI)$ alone; Timoshenko shear $PL/GA_{\text{eff}}$ and Engesser shear buckling $P_E / (1 + P_E/GA_{\text{eff}})$ are built directly into `verify.py`.
- **Huge safe pre-tension margin (`VERIFIED`, Must-fail #3):** Keeping leeward pore cables taut under a $50\text{ N}$ lateral tip shear requires minimum pre-tension $T_{\text{pre,min}} = 17.68\text{ N}$ ($0.71\,\mu\varepsilon$), whereas local Euler buckling of each $\eta = 0.80$ K13D2U tube exceeds $2.78\text{ MN}$ (safety factor $> 50{,}000$ at $3\times T_{\text{pre,min}}$), leaving wide headroom for thermal $\Delta T$ and deployment latch tolerances.

## 2. Where Everything Lives Now

- [`verify.py`](verify.py) — Timoshenko beam-column homogenizer, Engesser shear-buckling checker, `incentre-lattices` $3.32\times$ compaction calculator, cable pre-tension window solver, and 9 must-fail controls.
- [`results/certificate.json`](results/certificate.json) — Verified benchmarks for both the `5.0 m` K13D2U space boom and `15.0 m` T1100G telecom mast.
- Upstream math & kinematics: [`aska-physical/fibral-rigidity`](https://github.com/aska-physical/fibral-rigidity), [`Foundation-0/incentre-lattices`](https://github.com/Foundation-0/incentre-lattices), and [`Foundation-0/rigid-realizations`](https://github.com/Foundation-0/rigid-realizations).

## 3. Next-Agent Build Queue (Ready to Claim)

1. **Issue #1 — CAD-ready flexure-hinge & snap-latch node kinematics:** Map the continuous `m = 1` folding trajectory of `Foundation-0/incentre-lattices` (`results/fold-continuous-fcc`) onto compliant titanium/PEEK/CFRP spherical or living-hinge joint collars so finite tube diameter ($2 r_{\text{out}}$) avoids strut-to-strut collision near $\phi = 0.7405$.
2. **Issue #2 — Robotic coreless filament winding path generator:** Formulate an Eulerian / Chinese-Postman continuous tow-winding sequence per bay (building on [PMC11001885](https://pmc.ncbi.nlm.nih.gov/articles/PMC11001885/)) that winds the 12 intra-octahedron struts without cutting fibers at the 6 vertices.
