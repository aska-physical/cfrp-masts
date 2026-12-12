# A tube that folds and a tube that carries load

For a bar of length $b$, a tube of outer radius $r$ clears every **nonincident** tube throughout the continuous one-cell fold if and only if $r < b/(2\sqrt 2)$. Give the tubes a common axial setback and contain each end cap in a spherical joint envelope, and the sharp existence condition becomes **$r < b/6$**. The joint can therefore rule out a tube that clears the tightest crossing in the lattice.

This advances [issue #1](https://github.com/aska-physical/cfrp-masts/issues/1). The [earlier end-state study](../fcc-end-tube-clearance/) identified the crossing. Here the proof covers every real fold parameter, all periodic images, and the incident tubes at a moving socket. We also ask what load the same section can carry once deployed. In the thin-wall example, Euler alone admits 1,432 N. The upper bound on the knocked-down shell limit is 1,431.400005992 N.

## Replay

From the repository root, with Python 3.10+ (standard library), GCC and Bash, run

```bash
export CUDA_VISIBLE_DEVICES=""
bash studies/mast-envelope/check.sh
sha256sum -c SHA256SUMS
```

The script runs both earlier checks, the unit tests, regeneration into temporary files, byte comparisons across three isolated Python modes and the mutation suite. It builds the C verifier at `-O3 -Wall -Wextra -Werror` and again with AddressSanitizer and UndefinedBehaviorSanitizer. A signal, a timeout or a sanitizer report fails the run.

For one case, the first 17 lines through `axis` are the complete input. Edit those values for another member. Set `axis none` for a load and clearance check without a crossover search.

```bash
d=studies/mast-envelope
work=$(mktemp -d)
sed '/^axis /q' "$d/certificates/shell.cert" > "$work/member"
python3 -I -B "$d/mast.py" --export "$work/member" > "$work/case.cert"
python3 -I -B "$d/mast.py" --check "$work/case.cert"
gcc -std=c11 -O3 -Wall -Wextra -Werror c/mast_cert_verify.c -o "$work/verify"
"$work/verify" "$work/case.cert"
```

Each file uses ordered ASCII records, one space between key and value, and a final LF. Numbers are reduced signed numerators over positive denominators, including `/1`. The Python checker regenerates the canonical bytes. C reads the input, reconstructs the bounds independently and checks every subsequent record through EOF. A certificate binds a conclusion to the parameters it contains. Compare the header with the intended design before using that conclusion.

## What the four certificates say

Every row uses $R=10$ mm, $b=200$ mm, setback $h=24$ mm, collar radius $H=36$ mm and a test load of 1,000 N. The interval is the governing force at the supplied parameters. The last column varies one parameter at a time from left to right, holding the others fixed.

| Case | Force enclosure in N | First whole N missed by elastic Euler | Isolated switch |
|---|---:|---:|---|
| [Kink](certificates/kink.cert) | [48869.219046550, 48869.219062300] | 48870 | kink → shell at $70.0786 < R/t < 70.0787$ |
| [Shell](certificates/shell.cert) | [1431.400002842, 1431.400005992] | 1432 | shell → column at $107.4714 < L/R < 107.4715$ |
| [Column](certificates/column.cert) | [4077.227864726, 4077.227868758] | 4078 | column → kink at $0.1248413 < \phi_0 < 0.1248414$ |
| [Brazier](certificates/brazier.cert) | [3534.247098261, 3534.247099387] | 3535 | shell → ovalisation at $1.3394 < e/R < 1.3395$ |

For a winner $w$, the certified gap is $\min_{j\ne w}P_j^- - P_w^+ > 0$. The applied force must lie strictly below $P_w^-$. The counterexample is a separate hypothetical load $n$ satisfying

$$
n-1 < P_w^- \le P_w^+ < n < P_E^-.
$$

Every smaller nonnegative integer is below **all** limits, which proves minimality on the 1 N grid for that member. An inconclusive integer witness is marked `unresolved`. Overlapping mode bounds, a nonpositive load reserve or a failed clearance check prevent certification.

## Geometry through the entire fold

We use the [explicit upstream motion](https://github.com/Foundation-0/incentre-lattices/blob/9701e93a83e7f806b07b7370298e249c8ed8343c/results/fold-continuous-fcc/PROOF.md). In units $b/\sqrt 2$, motif vertices are $\pm e_i$. Twelve edges join different axes and three bridges join $e_i$ to $-e_i$ in the next cell. For $0\le s\le1$ the lattice rows form

$$
L_s=(2+a)I+uC,\quad
a=\sqrt 2\,(1-s^2)/(1+s^2),\quad u=2s/(1+s^2),\qquad
C=\begin{pmatrix}0&-1&-1\\1&0&-1\\1&-1&0\end{pmatrix}.
$$

The bridges have squared length $a^2+2u^2=2$. The symmetric part of $L_s$ has least eigenvalue $2+a-u\ge1$, so $\|nL_s\|\ge\|n\|$. For a motif difference $v$, $\|v\|\le2$. Every integer image with $\|n\|^2\ge12$ therefore gives separation at least $\sqrt{12}-2>\sqrt2$.

For the remaining 171 images and 19 differences, omit only the coincident origin. Put $z=s/(1-s)$ and $D=1+2z+2z^2$. Then $Da=\sqrt2(1+2z)$ and $Du=2z(1+z)$. Both [Python](fold.py) and [C](../../c/fold.h) prove all 16,240 coefficients of the 3,248 quartics

$$
\|D(nL_s+v)\|^2-2D^2
$$

are nonnegative, with 114 exact zeros. Python expands dot products. C convolves integer component pairs. The sign of $p+q\sqrt2$ follows by comparing $p^2$ and $2q^2$ when the signs differ. Since $z\ge0$, this proves vertex separation at least $b$ everywhere, including the endpoint by continuity. The open and folded determinants are $(2+\sqrt2)^3$ and $12$. Their ratio $(20+14\sqrt2)/12$ lies in $[3.316582489,3.316582491]$. This is **cell volume** compaction. A finite stack's bounding box depends on how the boundary is built.

### Passing from vertices to tubes

Represent each tube by the radius-$r$ capsule around its bar trimmed by $h$ at each end. Choose one endpoint $X$ of the first full bar with probabilities $1-p,p$ and independently an endpoint $Y$ of the second with probabilities $1-q,q$. The two means run along the bars. For bars without a common node, all four endpoint distances are at least $b$, hence

$$
\|\mathbb E X-\mathbb E Y\|^2 =
\mathbb E\|X-Y\|^2 - b^2[p(1-p)+q(1-q)]\ge b^2/2.
$$

At the folded endpoint the midpoints of $e_1\to-e_2$ and $e_3\to e_3+C_3$ attain equality. Setting $p=0$ gives $3b^2/4$ for a node and an unrelated bar, attained on an equilateral face. Trimming preserves both midpoint witnesses.

At a common node the other endpoints are at least $b$ apart, so the unit rays have dot product at most $1/2$. Points at distances $x,y\ge h$ have squared separation at least $(x-y)^2+xy\ge h^2$, attained at $x=y=h$ on the same face. Thus the four strict squared margins are

$$
b^2/2-4r^2,\quad h^2-4r^2,\quad 3b^2/4-(H+r)^2,\quad b^2-4H^2.
$$

The tube occupies its own socket intentionally. We require $b>2h$ and $h+r\le H$ so the whole end cap fits. Now $2r<h\le H-r<b/2-r$ implies $6r<b$. Conversely choose $h=b/4+r/2$ and $H=h+r$ when $6r<b$. All four margins are positive. At $6r=b$ no strict solution exists.

In the translating node frame the bridge socket follows

$$
\pm h\left(\cos\theta\,e_i+\sin\theta\,C_i/\sqrt2\right),\qquad \theta=2\arctan s.
$$

The two directions are orthonormal. The maximum **squared chord** of the quarter turn is $2h^2$. A physical collar would need to accommodate this sweep while leaving the four internal edge sockets fixed. The proof assumes the joint fits in its spherical envelope and permits those motions. Flexure strain, latch and cable interference, manufacturing tolerances and local bearing stresses remain open.

## Deployed member model

All four force limits refer to **one equivalent circular column** under compression $P$ with prescribed first-order moment $M=eP$. Use mm, N, MPa and radians. The effective buckling length $L$ includes the end condition. The geometric pitch $b$ is a separate input. Taking $L$ across several bays assumes a continuous equivalent column. Mapping a lattice tip load to individual member forces requires a separate structural analysis.

| Header fields | Meaning |
|---|---|
| `radius wall length bar setback collar` | midwall radius $R$, thickness $t$, effective length $L$, bar length $b$, setback $h$, collar radius $H$ |
| `axial hoop poisson shear` | axial and hoop moduli $E_1,E_2$, $\nu_{12}$ and effective section shear stiffness per area $S=\kappa G$ |
| `tau_y gamma_y phi` | shear yield stress $\tau_Y$, yield strain $\gamma_Y$ and initial fibre misalignment magnitude $\phi_0$ |
| `offset load` | moment arm $e$ and applied compression $P$ |

The inputs are positive except that $e,\phi_0,\nu_{12}$ may vanish. The protocol restricts $4\le R/t<1500$, $\nu_{12}<1/2$, $\nu_{12}^2 E_2/E_1<1$ and $\phi_0,\gamma_Y\le1/5$. These are computational domain checks. The $R/t=4.5$ example reproduces the repository's $\eta=0.80$ radius ratio and illustrates extrapolation of thin-shell formulae to a thick wall. The material inputs are illustrative. In particular, choosing $\tau_Y=35$ MPa and $\gamma_Y+\phi_0=1/10$ gives 350 MPa by construction.

Write $x=R/t$, $\lambda=L/R$, $r=R+t/2$, $A=2\pi Rt$, $J=I/A=(R^2+t^2/4)/2$, $B=1+er/J$ and $F=E_1 E_2/(1-\nu_{12}^2 E_2/E_1)$. The peak linear compressive stress is $BP/A$.

* **Column.** $\sigma_E=\pi^2 E_1 J/L^2$ and $P_E=A\sigma_E$. The [Engesser shear correction for a Timoshenko column](https://www.sciencedirect.com/science/article/pii/S0022460X84712971) gives $P_C=A/(1/\sigma_E+1/S)$.
* **Shell.** With the orthotropic screening stress from [the repository benchmark](../../verify.py), $\sigma_{cl}=\sqrt{F/3}/x$. Use the [SP-8007 axial curve](https://ntrs.nasa.gov/citations/20205011530) $\gamma=(99+901\exp(-\sqrt x/16))/1000$ and set $P_S=A\gamma\sigma_{cl}/B$. The [NASA composite cylinder bulletin](https://ntrs.nasa.gov/citations/20240000391) explains why laminate coupling, tailoring and imperfections need separate validation.
* **Kink.** The [Budiansky–Fleck elastic, ideally plastic approximation, Eq. 3](https://metafor.uliege.be/dokuwiki/lib/exe/fetch.php?media=icogen%3Abiblio%3Abudiansky1994a.pdf) gives $K=\tau_Y/(\phi_0+\gamma_Y)$, $P_K=AK/B$ and $K'=-\tau_Y/(\phi_0+\gamma_Y)^2$. A shear modulus $G_m$ enters the numerator as $\tau_Y=G_m\gamma_Y$. Using $G_m$ alone would overstate this limit by $1/\gamma_Y$.
* **Ovalisation.** The [orthotropic Brazier moment, Eqs. 27 and 31](https://www.jstage.jst.go.jp/article/jmmp/7/1/7_92/_pdf) is $M_B=2\pi\sqrt{2F}\,Rt^2/9$. For $e>0$ add $P_B=M_B/e$. For axial loading retain the moment threshold and omit the inactive force.

Take the minimum along the prescribed load path. Using a peak-stress screen for the local modes and a pure-bending ovalisation limit is a modelling choice. It omits second-order amplification, nonlinear axial–bending coupling, laminate damage, end restraint of ovalisation and postbuckling. The enclosures bound these equations. Hardware allowables require material data, safety factors and validation.

### Why the exponents appear

**Layer 1.** Divide every limit by $A$. With $j=J/R^2=(1+1/(4x^2))/2$, under axial loading Euler scales as $j/\lambda^2$, the shell as $\gamma(x)/x$, and kink as $(\phi_0+\gamma_Y)^{-1}$. For bending, $M_B/(e A)=\sqrt{2F}/(9x(e/R))$. The shear ceiling is $S$. The SP-8007 factor varies with $x$, so the shell curve has no single exact power law.

**Layer 2.** A lateral displacement $w$ costs column bending energy of order $EIw^2/L^3$ against load work $Pw^2/L$. A shell ripple of wavenumber $k$ balances wall bending $D k^4 w^2$ against hoop stretching $E_2 t w^2/R^2$, with $D$ proportional to $E_1t^3$. Dividing their sum by $t k^2 w^2$ and minimising gives the $t/R$ stress scale. Circumferential bending resists ovalisation, giving $M_B$ proportional to $Rt^2\sqrt F$.

**Bedrock.** Beam curvature takes two spatial derivatives. A radial displacement $w$ stretches a circular hoop by $w/R$. Integrating the squared bending strain through the thickness supplies the second moment $t^3/12$, while uniform strain supplies $t$. In a misaligned band the resolved shear reaches yield when $K(\phi_0+\gamma_Y)=\tau_Y$. Those are the sources of the powers. The empirical knockdown and the material inputs still have to come from outside that balance.

### Exact switches

Let $D_*$ be the least other force divided by $A$ when varying one candidate. Only a crossing on the lower envelope counts.

* At fixed section, if $0<D_*<S$, the column switch is $\lambda_*^2=\pi^2 E_1j(1/D_*-1/S)$. For $D_*\ge S$ the column already limits at every finite length.
* Increasing misalignment gives $\phi_* = \tau_Y/(BD_*)-\gamma_Y$ when this lies inside the domain. The kink stress is strictly decreasing.
* Under axial loading at fixed $R,L$, the shell meets kink where $x/\gamma(x)=\sqrt{F/3}/K$. The left side is strictly increasing. The column stress decreases with $x$ through $j$, so checking that it still exceeds $K$ on the right excludes an intervening column failure. The shell stress decreases faster than $1/x$, whereas the magnitude of the column stress log slope is at most $2/(4x^2+1)<1$. Thus once the shell governs, it stays below both competitors.
* Let $U=\min(K,\gamma\sigma_{cl})$, $c=r/J$ and $m=M_B/A$. A local mode meets ovalisation at $e_*=m/(U-cm)$ if $U>cm$. The column meets it at $e_*=m/(P_C/A)$. As $e$ increases, $m/e$ falls faster in relative terms than $U/(1+ce)$ or the constant column stress. If the column wins on the left, the right local forces must also exceed the left column bound to exclude a second switch within the interval.

Python bisects integer ticks. C checks grid membership, adjacency, endpoint clearance and strict opposite winners with the exclusions above. These are rational isolating intervals for the true roots, which may be transcendental. The capacity is continuous even where the winning label changes. A requested search can fail when it encounters an unresolved comparison or lacks the specified transition.

| `axis` | Range | Step | Target on the right |
|---|---|---|---|
| `thinness` | $4\le x\le1499$ | $10^{-4}$ | shell from kink, $e=0$ |
| `slenderness` | $1\le\lambda\le1000$ | $10^{-4}$ | column |
| `phi` | $0\le\phi_0\le1/5$ | $10^{-7}$ | kink |
| `eccentricity` | $10^{-4}\le e/R\le100$ | $10^{-4}$ | Brazier |

### Arithmetic and limits of replay

Each square root is bracketed by integer square comparisons on a fixed grid. Machin's identity $\pi=16\arctan(1/5)-4\arctan(1/239)$ uses alternating sums with 10 and 11 terms for the first angle and 4 and 5 for the second. Subtraction reverses the bounds of the second angle.

For $u=\sqrt x/16$, evaluate the degree-23 expansion of $\exp(-u)$ at the upper $u$ and degree 24 at the lower $u$. The Lagrange remainder has the sign of the first omitted term for every $u\ge0$. Each positive term magnitude is bounded on both sides before adding or subtracting. The internal grid spacing for these series and the knockdown argument's square root is $10^{-12}$. The output grid and remaining roots use $10^{-9}$. Positive monotone operations propagate the directed endpoints. Section geometry, kink stress and its derivative remain exact fractions.

Input numerators are at most $10^7$ and denominators at most $10^5$. Python uses integers and `Fraction`. The standalone [C verifier](../../c/mast_cert_verify.c) uses checked signed `__int128`, cancels factors before multiplication and compares by continued fractions. A magnitude above $2^{127}-1$, including in an intermediate product, fails closed. The Python generator checks record sizes, scaled radicands and values before rounding. Unusual coprime inputs can still exceed C's intermediate range. Require both replays for a dual-checked result.

[Mutations](mutations.py) start from four accepted controls and change the proof data or member inputs. The 66 distinct cases include recomputed margins at tangency, a wider bracket with a valid endpoint gap, a load above the winning limit, both directions of inward rounding, and overflow during arithmetic as well as parsing. [Regression tests](../../tests/test_mast_envelope.py) also compare with higher-order exact series and exercise a real double switch inside one grid interval.
