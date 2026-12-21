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

The benchmarks now use two cells across. The advantage in $EI$ per kilogram over the titanium octet falls from 14.0x to 12.3x. The metal columns are still lattice values.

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

## Still open

- **Two mechanisms per bay remain** in the two-cell mast. Octahedra in a layer can counter-rotate about the mast axis. Tip shear does not drive them, but a real mast needs something to stop them. A search over symmetric sets of short extra cables found sets that stop them and stay slack during folding, but not while every cable is held in tension. Stiff joints or added struts are the next things to try. That search is not part of the checks here.
- **Joints are not modelled.** Bars are pinned, and node mass is left out of every mass above.
- **Shear stiffness** is scaled by the bending ratio, which is an assumption. Shear is under 1% of tip deflection in both benchmarks.
- The strut check covers the 5 m boom under 50 N tip shear. The 15 m mast has no strut-force check.
