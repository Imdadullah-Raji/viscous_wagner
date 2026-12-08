# Mid-chord pitch, early ramp: the ¾-chord rule fails in sign

2026-12-08. Re 500, E800 plate mesh, $\Delta\theta = 0.5^\circ$, smootherstep ramp, $T_p = 1$, $t_0 = 0.1$,
window $t \le 0.3$.
Design: `PITCH_DESIGN.md`. Numbers: `analysis/pitch_early.py` (all tables below), `analysis/pitch_dtcheck.py`.

Notation: $c = U = 1$, $b = \tfrac12$, plate on $x \in [0,1]$, and $\xi = (x - \tfrac12)/b \in [-1, 1]$ with the
LE at $\xi = -1$. Wagner's function is $\Phi(s)$ with $s = 2t$.

## 1. Result

During the first $0.2\,c/U$ of the ramp, a plate pitching nose-up about mid-chord carries **less** lift than its
plunge twin (the plate-frame plunge with the same angle history $\theta(t)$). The inviscid lift equation says it must
carry **more**, by between $\tfrac{\pi}{4}\dot\theta$ and $\tfrac{\pi}{2}\dot\theta$, whatever the shape of the lift
kernel. The measurement is $-0.17$ to $-0.28\,\dot\theta$.

At $t = 0.3$ the twin gives $C_L = 1.211\times10^{-2}$:
- the inviscid theory adds $+5.5\times10^{-3}$ for the pitch;
- the pre-registered viscous ¾ rule adds $+4.2\times10^{-3}$;
- the measured pitch is **$1.0\times10^{-3}$ below** the twin.

The result survives a halved time step. The gap widens by 10–19 % at $\Delta t/2$ rather than shrinking.

## 2. What the inviscid lift equation says

### 2.1 The equation

Theodorsen's lift in the time domain, for plunge velocity $v(t)$ and pitch $\theta(t)$ about
$x_p = \tfrac12 + a\,b$:

$$
C_L(t) = \frac{\pi}{2}\,\dot w_0(t) + 2\pi \int_0^t \Phi\big(2(t-\tau)\big)\,\dot w_{3/4}(\tau)\,d\tau ,
$$

$$
w_0 = v + \theta - a\,b\,\dot\theta, \qquad
w_{3/4} = v + \theta + b\left(\tfrac12 - a\right)\dot\theta .
$$

$w_0$ is the normal velocity at mid-chord and drives the added-mass (noncirculatory) part. $w_{3/4}$ is the normal
velocity at the ¾ chord and drives the circulatory part.

The ¾-chord point is not an assumption; it is the Kutta condition at work. With a trailing-edge Kutta condition,
the circulatory lift weights the normal velocity along the chord by the Glauert weight:

$$
C_{L,\mathrm{circ}} \propto \frac{1}{\pi}\int_{-1}^{1} w(\xi)\,\sqrt{\frac{1+\xi}{1-\xi}}\;d\xi ,
$$

which is singular at the TE. For any $w$ linear in $\xi$, this weighted average equals $w(\xi = \tfrac12)$, the ¾ chord.

The same weighting gives a ruler for any effective sampling point. Write it as $x_e = \tfrac12 + a_0 b$:

| chordwise weight | $a_0$ | $x_e$ |
|---|---|---|
| TE-singular, $\sqrt{(1+\xi)/(1-\xi)}$ (Kutta at the TE): the inviscid ¾ rule | $+\tfrac12$ | $\tfrac34$ |
| uniform along the chord | $0$ | $\tfrac12$ |
| LE-singular, $\sqrt{(1-\xi)/(1+\xi)}$ (mirror image) | $-\tfrac12$ | $\tfrac14$ |

### 2.2 Applied to this comparison

For the pitch about mid-chord ($a = 0$, $v = 0$) and the plunge twin ($v = \theta$, no rotation):

$$
\begin{aligned}
\text{pitch:}\quad & C_L = \frac{\pi}{2}\dot\theta + 2\pi\int_0^t \Phi\,\Big(\dot\theta + \tfrac14\ddot\theta\Big)\,d\tau ,\\
\text{twin:}\quad  & C_L = \frac{\pi}{2}\dot\theta + 2\pi\int_0^t \Phi\,\dot\theta\,d\tau ,
\end{aligned}
$$

$$
\boxed{\;\Delta C_L \equiv C_{L,\mathrm{pitch}} - C_{L,\mathrm{twin}}
= \frac{\pi}{2}\int_0^t \Phi\big(2(t-\tau)\big)\,\ddot\theta(\tau)\,d\tau\;}
$$

Three consequences follow.

1. **The added-mass terms cancel exactly.** At mid-chord, the pitch's $U\dot\theta$ term $\tfrac{\pi}{2}\dot\theta$
   equals the twin's $\tfrac{\pi}{2}\dot v$. The comparison isolates one term: the camber
   $\dot\theta\,(x - \tfrac12)$ acting through the circulatory kernel.

   In the two-kernel notation of `PITCH_DESIGN.md`, $C_L = A * \dot w_0 + B * \ddot\theta$, this means the inviscid
   values are $B = \tfrac{b}{2}A_c$ and $m_q = 0$.

   **Correction:** `PITCH_DESIGN.md` §1 said $m_q = \pi/2$. That double-counts the $U\dot\theta$ term, which already
   sits in $A * \dot w_0$. The blind-prediction code (`predict_pitch.py`, where `nc = m·θ̇` only) was correct, so the
   predictions are unaffected.

2. **The sign is fixed.** For $t \le t_0 + T_p/2 = 0.6$, $\ddot\theta \ge 0$ over the whole history. Any positive
   kernel therefore gives $\Delta C_L > 0$. This holds for Wagner's $\Phi$ and for the measured viscous $A_c$ alike.

   For Wagner the bounds are sharper. Integrating by parts,

   $$
   \Delta C_L = \frac{\pi}{2}\left[\Phi(0)\,\dot\theta(t) + \int_0^t 2\,\Phi'\big(2(t-\tau)\big)\,\dot\theta(\tau)\,d\tau\right],
   $$

   with $\Phi(0) = \tfrac12$, $\Phi' > 0$ and $\Phi < 1$. In the ramp's first half $\dot\theta \ge 0$ and is
   non-decreasing, so the integral lies between $0$ and $\dot\theta(t)\,[\Phi(2t) - \Phi(0)] < \tfrac12\dot\theta(t)$.
   Hence, throughout the ramp's first half,

   $$
   \frac{\pi}{4}\,\dot\theta \;\le\; \Delta C_L \;\le\; \frac{\pi}{2}\,\dot\theta ,
   \qquad\text{i.e. } +0.79 \text{ to } +1.57 \text{ in units of } \dot\theta .
   $$

   A negative $\Delta C_L$ therefore cannot come from a different kernel *shape*. It needs a different chordwise
   *weighting*, one that does not privilege the trailing edge.

3. **The size of the test.** At $t = 0.3$ the twin's $C_L$ is $1.21\times10^{-2}$ and the predicted $\Delta C_L$ is
   $4$–$5\times10^{-3}$, about 35–45 % of the signal. The translation check's floor is $1.25\times10^{-5}$.

### 2.3 Why two kernels suffice for every pivot, and what the ¾ rule really claims

**Rigid-body reduction (Chasles).** A rotation about any pivot equals a rotation about any other point plus a
translation of that point. Pitching about $x_p = \tfrac12 + a b$ is therefore *exactly* pitching about mid-chord plus a
plunge with velocity

$$
v_{\mathrm{extra}} = \dot\theta\,(x_{\mathrm{mid}} - x_p) = -\,a\,b\,\dot\theta .
$$

This is an identity, not an approximation. Whatever the pivot, the flow sees only two inputs: a translation history
$v - a b\dot\theta$ and a rotation history $\theta$ about mid-chord.

A uniform freestream is translation-invariant: a displaced plate gives the same flow, displaced. So only the
translation *velocity* enters, and one kernel covers it.

The base flow ($\alpha = 0$, Re 500) is steady, so the response is time-invariant. In the linear range, superposition
then gives exactly two convolution kernels:

$$
C_L = A * \frac{d}{dt}\big(v + \theta - a b\,\dot\theta\big) + B * \ddot\theta .
$$

The pivot enters only as a coefficient, never inside a kernel. A pivot-dependent kernel would break superposition:
the rotation about $P$ would differ from the identical rotation about $Q$ plus a translation.

Limits of the statement:
- **Outside the linear range.** The onset of nonlinearity depends on the pivot. The LE suction is driven by
  $v + \theta + \dot\theta\,(x_{\mathrm{LE}} - x_p)$, so each pivot leaves the linear range at a different amplitude
  (PITCHUP §4). Inside each pivot's linear range, the two kernels still hold.
- **A third input.** A 2D rigid body has three degrees of freedom: heave, surge and pitch. About $\alpha = 0$,
  up–down symmetry removes surge from the lift at first order. Linearised about a nonzero angle, surge couples into
  the lift, and a third kernel is needed.
- **The finite CFD domain.** The far-field circle is centred on mid-chord. Rotating the whole mesh about another pivot
  moves that boundary: an $O(1/R)$ numerical effect, not physics.

The second-pivot run P4 is therefore predicted by $A$ and $B$ with nothing fitted. It tests linearity, not the rule.

**The reference-point freedom.** Describe the motion by the normal velocity at a reference point
$x_q = \tfrac12 + q b$ instead of mid-chord:

$$
w(x) = w_q + \dot\theta\,(x - x_q), \qquad w_0 = w_q - q b\,\dot\theta ,
$$

$$
C_L = A * \dot w_0 + B * \ddot\theta = A * \dot w_q + \underbrace{\big(B - q b\,A\big)}_{B_q} * \ddot\theta .
$$

So the rotation kernel is defined only relative to a reference point: $B_q = B - q b A$. This is a change of input
basis. It predicts the same $C_L$ for every motion and leaves $A$ unchanged. Once the reference point is fixed,
$B$ is unique.

Mid-chord is the natural convention. The camber $\dot\theta(x - \tfrac12)$ is antisymmetric there, so $B_{\mathrm{mid}}$
has no added-mass $\delta$-part, exactly (§5: the added mass carries over to viscous flow unchanged). Its early part
is purely vortical.

**The ¾ rule is the existence of a special point.** The rule claims that the family $B_q$ contains a member with no
circulatory memory of its own. At that point $x^* = \tfrac12 + a_0 b$, all circulatory lift goes through $A$, driven by
$w(x^*)$:

$$
B_c(u) = b\,a_0\,A_c(u)\quad\text{for all } u,\qquad a_0 = \text{const}.
$$

Inviscid theory gives $a_0 = \tfrac12$, i.e. $x^* = \tfrac34$. The rule has to be stated on the circulatory parts,
because $A$ carries the added mass $m\,\delta$ and $B_{\mathrm{mid}}$ carries none.

The test quantity $a_0(u) = B_c(u)/\big(b A_c(u)\big)$ shifts by the constant $q$ under a change of reference point.
So "$a_0$ is constant in $u$" means the same for every choice:
- **if it holds,** there is a physical effective point $x^*$, the viscous analogue of the ¾ chord;
- **if it fails,** no reference point removes the rotation's own memory, and $B$ must be tabulated.

## 3. Measurement

Here $\Delta C_L = C_{L,\mathrm{pitch}} - C_{L,\mathrm{twin}}$. The twin is `matrix_cfdtest/plunge_da0.5_Tp1`, as
wind-axis lift. The last column is

$$
a_{0,\mathrm{eff}} = \frac12\,\frac{\Delta C_{L,\mathrm{meas}}}{\Delta C_{L,\mathrm{rule}}} ,
$$

the constant $a_0$ that would reproduce the measurement with the measured plunge kernel. The model's $\Delta C_L$ is
linear in $a_0$, and the rule has $a_0 = \tfrac12$.

| $t$ | $\dot\theta$ | $\ddot\theta$ | inviscid (Wagner) | viscous ¾ rule (pre-registered) | measured, $\Delta t = 5\times10^{-4}$ | measured, $\Delta t = 2.5\times10^{-4}$ | measured $/\,\dot\theta$ | $a_{0,\mathrm{eff}}$ |
|---|---|---|---|---|---|---|---|---|
| 0.12 | 1.01e-4 | 9.85e-3 | +8.0e-5 | +1.58e-4 | −2.55e-5 | −2.47e-5 | −0.25 | −0.08 |
| 0.15 | 5.91e-4 | 2.24e-2 | +4.70e-4 | +6.26e-4 | −1.41e-4 | −1.66e-4 | −0.28 | −0.13 |
| 0.20 | 2.12e-3 | 3.77e-2 | +1.70e-3 | +1.65e-3 | −4.61e-4 | −5.33e-4 | −0.25 | −0.16 |
| 0.25 | 4.26e-3 | 4.67e-2 | +3.44e-3 | +2.85e-3 | −7.97e-4 | −8.96e-4 | −0.21 | −0.16 |
| 0.30 | 6.70e-3 | 5.03e-2 | +5.46e-3 | +4.16e-3 | −1.02e-3 | −1.12e-3 | −0.17 | −0.14 |

- The inviscid result and the viscous rule agree with each other to 20–30 %. The measurement disagrees with both
  in sign.
- $a_{0,\mathrm{eff}} \approx -0.1$ to $-0.16$. Read through the ruler in §2.1, the camber is sampled slightly
  *ahead* of mid-chord. At these times the trailing edge has no privilege.
- This is a ramp-averaged diagnostic, not the kernel $a_0(u)$. The rule's $\Delta C_L$ comes mostly from the early,
  unresolved part of $A_c$, so $a_{0,\mathrm{eff}}$ can drift as the ramp proceeds. P1 (§6) measures it.

## 4. Is it real?

| check | result |
|---|---|
| Mesh motion (moveMesh) | angles exact; every point on the rigid rotation to $10^{-10}$ |
| Same base, BCs, moving mesh, but translation instead of rotation | reproduces the twin to $\le 1.25\times10^{-5}$ (0.05 %) |
| Time step halved ($\Delta t = 2.5\times10^{-4}$, 1,200 steps) | the gap does **not** shrink; it widens 10–19 %. $C_{L,\mathrm{pitch}}$ moves $\le 1.05\times10^{-4}$ |
| Pressure integral of the per-side surface pressure | reproduces the gap to 1 % ($-1.006\times10^{-3}$ vs $-1.017\times10^{-3}$) |
| Linearity | $\theta \le 0.029^\circ$ at $t = 0.3$, so linear by a wide margin |

Not yet checked:
- **The twin at $\Delta t/2$.** The moving-mesh translation at $\Delta t = 2.5\times10^{-4}$ is about 25 min on
  local. The twin would have to shift by 10× the pitch's own $\Delta t$ shift to change the sign.
- **Mesh resolution.** The rotation is rigid, so cell quality is unchanged. E800 resolves the plunge early kernel to
  the level in `EARLY_RESOLVE_DESIGN.md`. A rotation-specific mesh effect is not excluded.

## 5. Where on the chord: the loading difference at $t = 0.3$

Per-side surface pressure, sampled from the saved $t = 0.3$ fields (`foamPostProcess -dict system/sidesDict`).
Loading is $\ell(x) = C_{p,\mathrm{lower}} - C_{p,\mathrm{upper}}$, and the band entries are $\int \ell\,dx$. The
comparison is pitch minus the moving-mesh translation twin, which shares the pitch's frame and output.

The last column is the inviscid **rotational added-mass pair** alone,

$$
\Delta C_p^{(\ddot\theta)}(\xi) = 2\,b^2\,\ddot\theta\;\xi\sqrt{1-\xi^2} ,
$$

which is antisymmetric in $\xi$ and carries no net lift. Its moment about mid-chord is the classical
$-\pi b^4\ddot\theta/8$ (dimensional, per $\rho$).

| $x$ band | pitch − twin | same, $\Delta t/2$ | inviscid $\ddot\theta$ pair |
|---|---|---|---|
| 0.00–0.01 | −5.7e-4 | −5.8e-4 | −3.5e-5 |
| 0.01–0.05 | −1.08e-3 | −1.08e-3 | −3.0e-4 |
| 0.05–0.10 | −1.07e-3 | −1.08e-3 | −5.7e-4 |
| 0.10–0.25 | −2.23e-3 | −2.24e-3 | −1.80e-3 |
| 0.25–0.50 | −1.02e-3 | −1.04e-3 | −1.48e-3 |
| 0.50–0.75 | +2.14e-3 | +2.12e-3 | +1.48e-3 |
| 0.75–0.90 | +1.92e-3 | +1.90e-3 | +1.80e-3 |
| 0.90–1.00 | +8.9e-4 | +8.8e-4 | +9.1e-4 |
| **front half** | **−5.96e-3** | | −4.19e-3 |
| **rear half** | **+4.95e-3** | | +4.19e-3 |
| **net** | **−1.0e-3** | | 0 |

- **The net deficit is a small residue of a large antisymmetric pair.** The two halves are 5–6× the net, and the net
  is a 17 % imbalance between them.
- The pair has the sign and size of the inviscid added-mass pair. A nose-up angular acceleration pushes the LE up
  into the fluid above it and the TE down into the fluid below. The rear half matches the inviscid pair to 18 %, and
  the band shapes over $x > 0.75$ to 5 %.
- **The added-mass pair carries over to viscous flow exactly, so it cannot supply the net deficit.** Take the
  divergence of the momentum equation:

  $$
  \nabla^2 p = -\nabla\cdot(\mathbf u\cdot\nabla\mathbf u), \qquad
  \frac{\partial p}{\partial n}\Big|_{\mathrm{wall}} = -\,\mathbf n\cdot\mathbf a_{\mathrm{wall}}
  + \nu\,\mathbf n\cdot\nabla^2\mathbf u - \mathbf n\cdot(\mathbf u\cdot\nabla\mathbf u) .
  $$

  The time derivative $\partial\mathbf u/\partial t$ is divergence-free, so it does not enter the interior equation.
  It reaches $p$ only through the wall's normal acceleration $\mathbf n\cdot\mathbf a_{\mathrm{wall}} =
  \ddot\theta\,(x - \tfrac12)$ in the Neumann condition. By linearity, the part of $p$ proportional to
  $\ddot\theta$ solves $\nabla^2 p_a = 0$ with $\partial p_a/\partial n = -\ddot\theta\,(x-\tfrac12)$: exactly the
  potential-flow added-mass problem, with no viscosity in it. Its loading is the antisymmetric pair, and its net lift
  is exactly zero.
- So the measured **net** deficit, and the **excess** deficit near the LE, belong to the vortical part of the
  response: the shed and diffusing vorticity, circulatory and viscous.
- **The extra deficit sits at the leading edge.** Over $x < 0.1$ the measured loading is $-2.7\times10^{-3}$, against
  $-0.9\times10^{-3}$ for the pair alone. Subtracting the pair band by band leaves $-1.8\times10^{-3}$ on the front
  half and $+0.8\times10^{-3}$ on the rear.
- Inviscid theory would *add* the circulatory camber lift ($+5.5\times10^{-3}$) on top of the pair, with a
  flat-plate shape ($\propto \cot\tfrac{\varphi}{2}$, $\xi = -\cos\varphi$) concentrated at the LE. The measurement
  has the opposite sign there.

This is not yet a decomposition. The inviscid loading also has a $\dot\theta$ noncirculatory part (even in $\xi$,
zero net) and the circulatory part, and neither was subtracted. A band-by-band comparison with the full inviscid
unsteady loading is item 2 of the plan.

## 6. What it means, and how to decide

Two readings fit the $t \le 0.3$ data. They predict opposite things in the second half of the ramp, where
$\ddot\theta < 0$ ($t > 0.6$).

| hypothesis | mechanism | prediction for P1 |
|---|---|---|
| **H1: viscous $a_0 < 0$ (shifted weighting)** | early on, the viscous TE does not enforce a Kutta condition, so the camber's circulatory response is weighted towards the LE | the gap stays negative and roughly $\propto \dot\theta$ through the ramp; it relaxes towards the rule ($a_0 \to \tfrac12$) as $u$ grows past the Kutta-establishment time |
| **H2: short-memory vortical response to the wall acceleration ($B$ has a negative early part)** | the wall acceleration violates no-slip in the instantaneous potential response; the slip is removed by a vortex sheet that diffuses (a Stokes layer, $\delta \sim \sqrt{\nu u}$), and its pressure has a short memory | the gap tracks $\ddot\theta$ smoothed over that memory: negative before $t \approx 0.6$, **positive after**; then the rule's circulatory part takes over |
| ¾ rule (pre-registered) | TE Kutta from the start | gap positive: $+1.0\times10^{-2}$ at $t = 0.6$, $+3.8\times10^{-3}$ at 1.1, $+2.2\times10^{-3}$ at 1.6 |

H2 is not an added-mass effect. The added mass carries over to viscous flow exactly and has zero net lift (§5).
H2 is a viscous, vortical term that happens to be driven by $\ddot\theta$.

H1 and H2 are not exclusive. The two-kernel model,

$$
C_L = A * \dot w_0 + B * \ddot\theta ,
$$

contains both: an early negative part of $B$, plus a late part that may or may not tend to $\tfrac{b}{2}A_c$. P1
measures $B$ whole, so it tests the rule without assuming either mechanism. In the ruler of §2.1,

$$
a_0(u) = \frac{B(u) - m_q}{b\,A_c(u)} .
$$

### Plan

1. **(Optional, 25 min local) Twin at $\Delta t/2$.** Moving-mesh translation at $\Delta t = 2.5\times10^{-4}$ to
   $t = 0.3$. This closes the one open numerical check in §4.

2. **(No new runs) Full inviscid unsteady loading for this motion, band by band against §5.** That means the
   $\ddot\theta$ pair, the $\dot\theta$ noncirculatory part, and the circulatory part with Wagner wake. It tells
   how the vortical remainder (measured minus the exact added-mass pair) compares with the inviscid circulatory
   loading. The added-mass pair is the same in both theories (§5), so it is subtracted exactly.

3. **P1: the full $T_p = 1$ ramp to $t = 40$.** About 15 h on local at 3.1 s/step with correctPhi throughout. It
   decides between H1 and H2 (§6 table), runs the held-angle check (`PITCH_DESIGN.md` §4.3), and is the blind test
   (`PITCH_DESIGN.md` §6). Proposed change: write fields every 0.05 through the ramp, giving loading snapshots for
   item 2 across the $\ddot\theta$ sign change. The run would be `PHASES="5e-4:1.6:0.05 1e-3:2:2 2.5e-3:40:40"`,
   at about 30 extra writes and under 1 GB.

4. **P3: pitch rate step ($\tau = 0.01$), the early $B(u)$ directly.** Its twin is the plunge rate step R10. This is
   the pitch counterpart of the early-kernel work, and the step that turns $a_{0,\mathrm{eff}}$ into $a_0(u)$. Then
   P2 ($T_p = 0.5$), and P4/P5 (other pivot, combined motion) as in `PITCH_DESIGN.md` §5.

Machines: local is free. cfd-test runs F2 (early-resolve) until about 15:00–18:00 today. Nothing has been launched
for any of the steps above.
