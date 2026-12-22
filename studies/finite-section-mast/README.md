# A mast is a finite stack, not a block of lattice

`verify.py` used to take the stiffness of an infinite lattice, and the change in lattice *volume*, and apply both to a mast one cell wide. Neither carries over.

| 5 m boom, 0.25 m wide, 2.5% density | Before | Now (two cells across) |
|---|---:|---:|
| Stowed length | 1.508 m | **3.587 m** |
| Structural mass, bars only | 14.06 kg | **10.00 kg** |
| $EI$ | 586.1 kN·m² | **365.0 kN·m²** |
| Tip deflection at 50 N | 3.56 mm | **5.72 mm** |
| Global buckling | 57.75 kN | **35.97 kN** |
| Minimum cable pretension | 17.7 N | **86.9 N** |
| Strut safety factor at 3x pretension | 803.5 | **13.9** |

## One cell across does not work

Each pore cable joins two cells that differ along two lattice axes. A column of single cells has no such pair, so it has **no cables**. What is left is a chain of rigid octahedra, with one pinned bar between neighbours. A pinned bar removes one of six relative freedoms, so $N$ cells keep at least $5(N-1)$ mechanisms: 95 for the 20-cell boom. Its bending and shear stiffness are zero. The old benchmark had a 0.25 m cell in a 0.25 m wide mast, which is this case.

Splitting the same width into more cells restores the cables. Stiffness then approaches the lattice value from below:

| Cells across | Cables per bay | $EI$ / lattice $EI$ | Mass / lattice mass |
|---:|---:|---:|---:|
| 1 | 0 | 0 | 0.479 |
| 2 | 20 | 0.623 | 0.711 |
| 3 | 64 | 0.773 | 0.801 |
| 4 | 132 | 0.839 | 0.849 |
| 6 | 340 | 0.899 | 0.897 |
| 8 | 644 | 0.926 | 0.922 |

The benchmarks now use two cells across. The advantage in $EI$ per kilogram over the titanium octet falls from 14.0x to 12.3x.

The metal columns are still lattice values. [`octet_section.py`](octet_section.py) applies the same finite-section step to the octet: at two cells across its $EI$ is 1.185 and its mass 1.167 times the lattice value, so its $EI$ per kilogram rises by 1.6%. Like for like, the advantage is about **12.1x**. The certificate still reports 12.28x.

Nearly all of that is the carbon. K13D2U laminate along the fiber has 12.16 times the $E/\rho$ of Ti-6Al-4V. The rest is geometry. With both masts in one material it is a change of less than 1%:

| $EI$ per kg over an octet of the same material and density | This mast, 2 cells across |
|---|---:|
| Octet at its lattice value | 1.009 |
| Octet at 2 cells across | 0.994 |

So 12.28 = 12.16 × 1.009, and 12.09 = 12.16 × 0.994. `octet_section.py` computes and checks the split.

This mast is counted here with its two loose mechanisms per bay. The four struts that stop them (below) lower its $EI$ per kilogram by about 2.5%, so the two geometry ratios become about 0.985 and 0.969.

## Volume shrinks 3.32x, length shrinks 1.39x

The fold in [`fold-continuous-fcc`](https://github.com/Foundation-0/incentre-lattices/blob/9701e93a83e7f806b07b7370298e249c8ed8343c/results/fold-continuous-fcc/PROOF.md) has lattice rows $L_s=(2+a)I+uC$ with $a^2+2u^2=2$. Every row has squared length $(2+a)^2+2u^2 = 6+4a$, and $a$ runs from $\sqrt2$ to $0$. A mast axis therefore shortens by exactly

$$\frac{2+\sqrt2}{\sqrt6}=1.3938.$$

The 3.3166 figure is the ratio of cell volumes. The rest of it is the cross-section getting smaller. Turning the lattice inside the mast does not rescue the claim: over 2,001 sampled fold positions, no straight line in any direction shortens by more than 2.19x.

## How this was checked

`verify.py` solves one repeating bay with the standard library. [`finite_section_fe.py`](finite_section_fe.py) is a second model in NumPy. It finds bars by distance instead of by index, then solves the whole 40-bay cantilever.

- It recovers both lattice constants already used in `verify.py`, 0.128051509 and 0.0490981109, so both files describe the same lattice.
- Tip deflection is 5.55 mm with every bar modelled and 5.72 mm from `verify.py`. The 3% gap comes from the clamped root layer.
- Peak bar forces agree within 4%. The peak cable compression is 66.9 N, below the 86.9 N pretension.

```bash
python3 -I -B verify.py
python3 -I -B studies/finite-section-mast/finite_section_fe.py   # needs NumPy
```

## Stopping the leftover mechanisms

Octahedra in a layer can counter-rotate about the mast axis. Tip shear does not drive this, but a real mast needs something to stop it. [`bracing_search.py`](bracing_search.py) tested three ways, on a mast clamped at its base layer.

1. **Pretension alone does not work.** A linear programme over self-stresses with every pore cable taut finds none that stiffens all the mechanisms. This was run for 2×2×3, 2×2×5 and 3×3×3 cells, with pore cables between 0.05 and 1 and other bars between -5 and 5.
2. **Extra cables do not work, in the family searched.** There are 435 possible cables up to two cells long that stay slack during folding. They form 132 sets with two-fold or four-fold symmetry. On a five-layer mast with 8 mechanisms:

   | Added per bay | Mechanisms stopped | Every cable can be in tension |
   |---|---|---|
   | One set, 11 cases | all 8 | no |
   | One set, 2 cases | 4 of 8 | yes |
   | Two sets, 2,481 cases | all 8 | **no, in every case** |

   Three or more sets, asymmetric sets and longer cables were not searched.
3. **Four short struts per bay do work.** Members that can also push do not need the tension condition. The four chords between nodes (0, 8), (8, 19), (15, 19) and (0, 15), each 0.765 cells long, stop every mechanism. At pore-cable area the $EI$ ratio goes from 0.6228 to 0.6260 and the mass ratio from 0.7111 to 0.7327, so they add 3% mass.

**Suggested next step:** design those four chords as struts that latch at full deployment. Their ends move to 54% of the deployed distance in the fold, so they need a telescoping or folding joint. Latch design, strut buckling and tube clearance are not checked here.

```bash
python3 -I -B studies/finite-section-mast/octet_section.py     # needs NumPy
python3 -I -B studies/finite-section-mast/bracing_search.py    # needs NumPy and SciPy; not run in CI
```

## Still open

- **Two mechanisms per bay remain** in the two-cell mast; see the next section.
- **Joints are not modelled.** Bars are pinned, and node mass is left out of every mass above.
- **Shear stiffness** is scaled by the bending ratio, which is an assumption. Shear is under 1% of tip deflection in both benchmarks.
- The strut check covers the 5 m boom under 50 N tip shear. The 15 m mast has no strut-force check.
