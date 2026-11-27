---
title: "The viscous indicial lift function of a flat plate at Re 500"
subtitle: "How it was extracted from five plunge-ramp simulations, what it shows, and what it cannot show"
date: "27 November 2026"
geometry: margin=2.3cm
fontsize: 11pt
mainfont: "DejaVu Serif"
toc: true
toc-depth: 2
colorlinks: true
header-includes:
  - \usepackage{float}
  - \floatplacement{figure}{H}
---

\newpage

# Summary

We ran five two-dimensional Navier–Stokes simulations of a zero-thickness flat plate at Reynolds number 500. In
each, the plate starts in steady flow at zero incidence and then plunges, which turns its effective angle of attack
smoothly from 0° to 0.5° over a ramp time $T_p$ of 0.05, 0.1, 0.2, 0.5 or 1 convective time. From the five lift
histories we extracted **one function, $A(t)$: the lift that would follow a sudden unit step in incidence.** That
is the viscous counterpart of Wagner's classical function.

The main findings:

1. **The response is linear and time-invariant** at this amplitude, to about 0.1–0.2 %. Section 4 gives the two
   tests.
2. **A single kernel reproduces all five runs.** Fitted to four of them, it predicts the fifth, which it never saw,
   with a relative rms error of $1.1\times10^{-4}$ (Section 8).
3. **The viscous plate's circulatory lift is 15–41 % below Wagner's at every resolved time.** It settles to 79 % of
   the thin-airfoil value $2\pi$, which is the static result at Re 500.
4. **Normalised by its own final value, it starts lower and then settles faster:** 90 % of the final value is reached
   at $t\approx4.3$ against Wagner's 6.4.
5. **The first instant cannot be resolved.** Below $t\approx0.05$ the data fix only the total impulse,
   $I(0.02)=1.689\pm0.003$ (inviscid: 1.634). They do not fix how it divides between added mass and circulation.
   Section 9 explains why denser sampling cannot help.
6. **The added mass is consistent with the inviscid value $\pi/2$,** as theory says it must be (Section 10).
7. **One open problem:** the lift at $t=40$ is still rising, and has passed the steady value by $3.9\times10^{-4}$
   (Section 11).

Throughout, lengths are in chords $c$, velocities in freestream speed $U$, and time in convective times $c/U$. "Lift"
means the lift coefficient $C_L$ in wind axes.

# 1. What we are after

## 1.1 The indicial function

Suppose the angle of attack of a wing jumped instantly from 0 to a small $\Delta\alpha$ and then stayed there. The
lift would not jump straight to its final steady value. Part of it appears at once, and the rest builds up as the
flow, and above all the wake, adjusts. **The indicial function $A(t)$ is that lift history per unit
$\Delta\alpha$**, so the lift after a small step is $\Delta\alpha\,A(t)$.

For a thin airfoil in inviscid flow, H. Wagner worked it out in 1925. Ignoring a spike at $t=0$, discussed below,
the lift starts at exactly half its final value and creeps up toward $2\pi\,\Delta\alpha$ over tens of convective
times, as the starting vortex is carried away downstream. A good approximation (R. T. Jones) is

$$
A_{\rm Wagner}(t) = 2\pi\left(1 - 0.165\,e^{-0.0455\,(2t)} - 0.335\,e^{-0.3\,(2t)}\right).
$$

Our plate sits in a viscous flow at Re 500. Its boundary layers are thick and its wake diffuses, so there is no
reason for Wagner's function to hold. We want the viscous $A(t)$.

## 1.2 Why one function is enough, if the flow is linear

If the response is linear and does not change with time, then once $A(t)$ is known, the lift for *any* small,
smooth history of incidence $x(t)$ follows from one formula, the Duhamel integral (Section 3.1). The indicial
function is therefore a compact, complete description of the small-amplitude unsteady aerodynamics, and it is what a
reduced-order model needs.

# 2. The simulations

## 2.1 Plunge, seen from the plate

The plate moves vertically ("plunges") with velocity $-V s(t)$, where $s$ rises smoothly from 0 to 1. Seen from the
plate, the oncoming flow tilts upward, and the plate meets it at the incidence

$$
\alpha(t) = \arctan\big(V s(t)\big),\qquad V=\tan(0.5^\circ)=0.0087269 .
$$

Pure plunge changes the incidence without rotating the plate, so it isolates the response to incidence alone. A
pitching plate also responds to its rotation rate, which brings in a second, different function.

The simulations are done in the plate's own frame. The mesh is fixed, the far-field velocity turns as
$(1, V s(t))$, and a uniform body force $V\dot s(t)$ accounts for the frame's acceleration. This was validated
against a moving-mesh simulation: after the ramp the two agree to $3\times10^{-6}$ in $C_L$ (PITCHUP_DESIGN §11.1).

## 2.2 The input profile

$s$ is the "smootherstep":

$$
s(t) = \xi^3(6\xi^2-15\xi+10),\qquad \xi = \frac{t-t_0}{T_p}\ \text{clipped to }[0,1],\qquad t_0=0.1 .
$$

Its rate $\dot s$ is a smooth bump that starts and ends with zero slope (Figure 1a) and peaks at $1.875/T_p$ in the
middle of the ramp. A short quiet stretch before $t_0$ shows the zero baseline in each record.

The quantity that drives the lift is the incidence rate $\dot x(t)$, with $x(t)=V s(t)$, the small-angle incidence in
radians. Using $V s$ instead of $\arctan(V s)$ costs $2.5\times10^{-5}$ relative, which is negligible.

## 2.3 The runs

| $T_p$ | ramp time step | peak $C_L$ (time) | where run |
|---|---|---|---|
| 0.05 | $2.5\times10^{-4}$ | 0.545 (0.126) | local, 6 cores |
| 0.1  | $5\times10^{-4}$ | 0.278 (0.151) | Colab, 8 cores |
| 0.2  | $5\times10^{-4}$ | 0.144 (0.203) | local |
| 0.5  | $5\times10^{-4}$ | 0.064 (0.370) | local |
| 1    | $5\times10^{-4}$ | 0.039 (≈0.7) | Colab, rerun on cfd-test |

All runs use the same mesh (E800, 168 000 cells) and the same converged starting state. Each continues to $t=40$:
at $10^{-3}$ until $t=2$, then at $2.5\times10^{-3}$. Lift is recorded at every step. It is rotated into the
*instantaneous* wind axes, perpendicular to the flow the plate actually meets at that moment:

$$
L = \left(C_L\cos\theta - C_D\sin\theta\right)\cos^2\theta,\qquad \theta=\arctan(V s(t)).
$$

The factor $\cos^2\theta$ renormalises by the relative speed, which is slightly above 1.

![Inputs and measured lift. (a) Input rate $\dot s$ for the five ramps, each scaled to its peak. (b) Lift over the first 2.5 convective times: the faster the ramp, the taller and narrower the spike. (c) All of it on a log time axis. After the spike every run creeps up toward the same final value, and the late curves nearly coincide.](deconv/report_figs/fig1_inputs_data.png)

The tall early spikes in Figure 1b are mostly **added mass**: the force needed to accelerate the fluid next to the
plate. They scale with the plunge acceleration, so they grow like $1/T_p$. The slow climb after the spike is the
**circulatory** lift: the build-up of circulation around the plate as the wake forms.

## 2.4 Sample values of the input and the output

The deconvolution works on just two signals per run: the input $x(t)=V s(t)$, with its rate $\dot x$, and the
measured lift $L(t)$. Here is a small sample of both for $T_p=0.1$. The full records hold 160 000 values each.

| $t$ | $s$ | $x=Vs$ (rad) | $\dot x$ (rad per unit time) | $L$ (CFD) |
|---|---|---|---|---|
| 0     | 0       | 0                     | 0                     | 0 |
| 0.1   | 0       | 0                     | 0                     | 0 |
| 0.125 | 0.10352 | $9.034\times10^{-4}$  | $9.204\times10^{-2}$  | 0.150920 |
| 0.15  | 0.50000 | $4.363\times10^{-3}$  | $1.636\times10^{-1}$  | 0.278025 |
| 0.175 | 0.89648 | $7.824\times10^{-3}$  | $9.204\times10^{-2}$  | 0.170069 |
| 0.2   | 1       | $8.727\times10^{-3}$  | 0                     | 0.017631 |
| 0.25  | 1       | $8.727\times10^{-3}$  | 0                     | 0.016816 |
| 0.3   | 1       | $8.727\times10^{-3}$  | 0                     | 0.018437 |
| 0.5   | 1       | $8.727\times10^{-3}$  | 0                     | 0.024605 |
| 1     | 1       | $8.727\times10^{-3}$  | 0                     | 0.029953 |
| 2     | 1       | $8.727\times10^{-3}$  | 0                     | 0.034857 |
| 5     | 1       | $8.727\times10^{-3}$  | 0                     | 0.039333 |
| 10    | 1       | $8.727\times10^{-3}$  | 0                     | 0.041452 |
| 20    | 1       | $8.727\times10^{-3}$  | 0                     | 0.042573 |
| 40    | 1       | $8.727\times10^{-3}$  | 0                     | 0.043073 |

Three features of this table drive everything that follows.

- **The lift peaks with $\dot x$, not with $x$.** At $t=0.15$ the incidence is only half set, but the lift is 6.5
  times its final value. That is the added mass, $\approx(\pi/2)\dot x=0.257$.
- **When the ramp ends, the lift drops by 94 %** (0.278 to 0.018 within 0.05) and then dips further, to 0.0168 at
  $t=0.25$, before it climbs. The climb is the circulation building up.
- **After the ramp the input is constant, but the lift keeps changing for tens of time units.** The kernel's
  long-time behaviour is in this slow climb.

The same sample for the fastest and the slowest ramps:

| $T_p=0.05$: $t$ | $\dot x$ | $L$ | $T_p=1$: $t$ | $\dot x$ | $L$ |
|---|---|---|---|---|---|
| 0.1125 | 0.1841 | 0.29780 | 0.35 | 0.0092 | 0.01695 |
| 0.125 | 0.3273 | 0.54460 | 0.6 | 0.01636 | 0.03671 |
| 0.1375 | 0.1841 | 0.32580 | 0.85 | 0.0092 | 0.03530 |
| 0.15 | 0 | 0.02169 | 1.1 | 0 | 0.02623 |
| 0.2 | 0 | 0.01628 | 1.5 | 0 | 0.03030 |
| 0.3 | 0 | 0.01937 | 2 | 0 | 0.03335 |
| 1 | 0 | 0.03014 | 5 | 0 | 0.03895 |
| 10 | 0 | 0.04146 | 10 | 0 | 0.04135 |
| 40 | 0 | 0.04307 | 40 | 0 | 0.04307 |

All runs end at the same lift, 0.04307, because they reach the same final incidence. The fast ramps have the big
early spike. The slow ramp mixes added mass and circulation during the ramp.

# 3. The model

## 3.1 From steps to ramps: the Duhamel integral

A smooth ramp can be approximated by a staircase of small steps (Figure 2a). The step at time $\tau_j$ has height
$\Delta x_j$. If the flow is linear and time-invariant, that step adds its own response $\Delta x_j\,A(t-\tau_j)$:
the same shape, scaled by the step height and shifted to start at $\tau_j$. The lift is the sum of these responses
(Figure 2b). Make the steps infinitely small and the sum becomes an integral, the **Duhamel integral**:

$$
L(t) = \int_0^t A(t-\tau)\,\dot x(\tau)\,d\tau = \int_0^t A(u)\,\dot x(t-u)\,du .
$$

![The Duhamel integral, drawn with Wagner's function for clarity. (a) The ramp $s(t)$ (black) and a 6-step staircase approximating it (orange). (b) Each step produces a scaled copy of the indicial function, starting at that step's time (blue). Their sum (orange) approaches the convolution integral (dashed) as the steps shrink.](deconv/report_figs/fig2_duhamel.png)

## 3.2 The added-mass impulse

$A(t)$ contains one term that a smooth curve cannot show. At the instant of a step in incidence the plate's
velocity normal to itself jumps, so the fluid around it must be accelerated *infinitely fast*, for an infinitely
short time. That gives an impulse, a Dirac delta $\delta(t)$, in $A$. We therefore write

$$
A(t) = m\,\delta(t) + A_c(t),
$$

where $m$ is the **added-mass** weight (thin-airfoil theory: $m=\pi/2$) and $A_c$ is the ordinary, finite
**circulatory** part. Substituted into the Duhamel integral, the delta just picks out the current rate:

$$
\boxed{\;L(t) = m\,\dot x(t) + \int_0^t A_c(u)\,\dot x(t-u)\,du\;}
$$

This is the model fitted to all five runs. The unknowns are the number $m$ and the function $A_c(u)$ for
$0\le u\le 39.9$. In words: the lift is an added-mass term proportional to the current incidence rate, plus a
weighted memory of all earlier incidence rates.

A quick plausibility check uses the peaks. At the middle of the ramp $\dot x=1.875\,V/T_p$. With $m=\pi/2$ the
added-mass term alone is 0.514 for $T_p=0.05$, against the measured peak of 0.545, and 0.257 for $T_p=0.1$, against
0.278. The remainder is circulatory lift that has already built up.

# 4. Is the linear model allowed?

Before fitting, we test the model's two assumptions directly on the data.

## 4.1 Doubling the input doubles the output (homogeneity)

Three extra runs at $T_p=0.1$ used $\Delta\alpha=0.25^\circ$, $0.5^\circ$ and $1^\circ$. If the response is
linear, $2L_{0.25}=L_{0.5}=L_1/2$.

| $t$ | $L_{0.5}$ | $(2L_{0.25}-L_{0.5})/L_{0.5}$ | $(L_1/2-L_{0.5})/L_{0.5}$ |
|---|---|---|---|
| 0.15 (peak) | 0.27803 | $+8.6\times10^{-4}$ | $-2.9\times10^{-4}$ |
| 1  | 0.02995 | $-5.3\times10^{-4}$ | $+6.4\times10^{-4}$ |
| 10 | 0.04145 | $+1.4\times10^{-4}$ | $-5.4\times10^{-4}$ |
| 40 | 0.04307 | $+1.6\times10^{-4}$ | $-5.9\times10^{-4}$ |

The late-time deviations are exactly what the *static* lift curve predicts from its small cubic term,
$C_L=a_1\alpha+a_3\alpha^3$: $+1.5\times10^{-4}$ and $-5.9\times10^{-4}$. No *dynamic* nonlinearity shows above
about 0.1 %. This test was done only at $T_p=0.1$.

## 4.2 One kernel for every ramp (convolution consistency)

If $L_k = A * \dot x_k$ for every run $k$ ($*$ denotes the convolution integral), then for any two runs $a$ and $b$,

$$
L_a * \dot x_b = A * \dot x_a * \dot x_b = L_b * \dot x_a,
$$

because convolutions can be done in either order. Both sides use only measured lift and known inputs. **Nothing is
fitted, and $A$ is never computed.** All 10 pairs of ramps were tested. The largest mismatch, relative to the
signal, was:

| time window | worst relative mismatch |
|---|---|
| $t<2.5$ | $2.4\times10^{-3}$ |
| $2.5\le t<10$ | $7.8\times10^{-4}$ |
| $t\ge10$ | $2.2\times10^{-5}$ |

The early mismatch has the size of known numerical effects (Section 8.3). These two tests are independent. A
response $L=f(\Delta\alpha)\,(A*\dot x)$ with nonlinear $f$ would pass 4.2 and fail 4.1.

# 5. Why not just divide the Fourier transforms?

Convolution becomes multiplication under the Fourier transform: $\hat L(\omega)=\hat A(\omega)\hat X(\omega)$,
where $\hat X$ is the transform of the input rate $\dot x$. The obvious recipe is $\hat A=\hat L/\hat X$ and then
transform back. It fails here for four reasons.

1. **The input's spectrum has zeros.** $\dot s$ is symmetric about the middle of the ramp, so its transform is real
   apart from a phase factor, and it crosses zero repeatedly: at $\omega T_p\approx 11.5,\ 18.2,\ 24.7,\ \ldots$
   (Figure 3a). Between the zeros it falls like $\omega^{-3}$. Dividing by it multiplies the noise without bound.
2. **The records are not periodic.** The lift ends at 0.043, not at 0. A discrete Fourier transform treats the end
   as joined to the start, and that jump smears across every frequency.
3. **The delta.** A transform division spreads $m\,\delta(t)$ into high-frequency ringing across all of $A_c$.
4. **One run at a time wastes information.** All five runs measure the same kernel, so they should be fitted
   together. Section 6.5 shows what that gains and what it does not.

![(a) The spectrum of the smootherstep rate against $\omega T_p$. It has exact zeros and falls below the ramp-phase error floor (dotted) beyond $\omega T_p\approx 20$. (b) The same five spectra against absolute frequency. A faster ramp carries information to higher frequencies, but every ramp eventually runs out.](deconv/report_figs/fig3_spectrum.png)

# 6. The fit, step by step

The method is **regularised least squares in the time domain, with all runs fitted together**. This section builds it
one step at a time. It starts from the most direct discretisation and changes one thing at each step, saying why. The
script is `analysis/deconvolve.py`. The figures and worked numbers in this section come from
`analysis/method_figs.py`, which reuses the fit script's own definitions.

## 6.1 The direct version: a lower-triangular matrix

Put the kernel and the output on the same uniform grid, $t_i=t_0+i\,\Delta t$ and $u_j=j\,\Delta t$, with time
measured from the start of the ramp. Replace the Duhamel integral by a sum (the rectangle rule):

$$
L_i \;=\; \Delta t\sum_{j=0}^{i} A_j\,\dot x_{i-j},
\qquad A_j = A(u_j),\quad \dot x_k=\dot x(t_0+k\,\Delta t).
$$

In matrix form $\mathbf L = T\,\mathbf A$, with

$$
T_{ij} = \begin{cases}\Delta t\,\dot x\big((i-j)\Delta t\big), & i\ge j,\\ 0, & i<j.\end{cases}
$$

The matrix is **lower triangular**, because the lift at time $t_i$ cannot depend on the kernel at lags longer than
$t_i$ (causality). It is also **Toeplitz**: every diagonal is constant, because each entry depends only on $i-j$.
Every column holds the same input-rate bump, shifted down by one row per column.

Here are the top-left $8\times8$ entries for $T_p=0.1$ and a coarse $\Delta t=0.01$, in units of $10^{-4}$:

$$
T\times10^{4} = \begin{pmatrix}
0 &  &  &  &  &  &  & \\
2.12 & 0 &  &  &  &  &  & \\
6.70 & 2.12 & 0 &  &  &  &  & \\
11.55 & 6.70 & 2.12 & 0 &  &  &  & \\
15.08 & 11.55 & 6.70 & 2.12 & 0 &  &  & \\
16.36 & 15.08 & 11.55 & 6.70 & 2.12 & 0 &  & \\
15.08 & 16.36 & 15.08 & 11.55 & 6.70 & 2.12 & 0 & \\
11.55 & 15.08 & 16.36 & 15.08 & 11.55 & 6.70 & 2.12 & 0
\end{pmatrix}
$$

Every blank entry is zero. The first column is just $\Delta t\,\dot x$ sampled down the ramp: it rises from 0, peaks
at $16.36\times10^{-4}$ ($=\Delta t\cdot1.875\,V/T_p$) in the middle of the ramp, and falls back to 0 at $t_0+T_p$
(Figure 4).

![The direct discretisation. (a) The matrix $T$ for $T_p=0.1$ at a coarse $\Delta t=0.01$, starting at the ramp start $t_0$. Each column is the input-rate bump, shifted one row further down. Entries above the dotted diagonal are zero by causality, and so is the diagonal itself. (b) The input rate that fills each column. It is zero at the ramp start, which makes the diagonal zero.](deconv/report_figs/m1_toeplitz.png)

This form could in principle be solved by back-substitution, one row at a time. Row 0 gives $L_0 = T_{00}A_0$, so
$A_0=L_0/T_{00}$; row 1 then gives $A_1$, and so on. **It fails for three reasons.**

1. **The diagonal is zero.** $T_{ii}=\Delta t\,\dot x(t_0)=0$, because the smootherstep starts with zero slope. The
   first step already divides by zero. Shifting the rows by one does not help: the new diagonal, $2.12$, is 8 times
   smaller than the largest entry, and each step of the back-substitution divides the remaining error by it again. A
   $2\times10^{-3}$ error in the data then grows without bound down the record. This is the same problem as the
   zeros of $\hat X$ in Section 5, seen in the time domain.
2. **Too many unknowns.** At the simulation step $\Delta t=2.5\times10^{-4}$ the record to $t=40$ has 160 000
   samples, so $A$ would have 160 000 unknowns. Most of them would be wasted: after $t\approx1$, $A$ barely changes
   over a whole convective time.
3. **The added-mass delta does not fit on a grid.** On the grid, $m\,\delta(u)$ can only appear as an inflated first
   entry, $A_0=m/\Delta t$. Its value then depends on the grid spacing, not on the physics.

The rest of this section fixes these one at a time: fewer unknowns (6.2–6.3), a separate unknown for $m$ (6.3), a fair
measure of misfit (6.4), all runs together (6.5), and a penalty in place of the back-substitution (6.6).

## 6.2 Fewer unknowns: nodes and hat functions

We describe $A_c$ by its values at a set of **nodes** $u_0=0<u_1<\dots<u_{260}=39.9$ and join them with straight
lines. The nodes are placed where $A_c$ changes:

| range of $u$ | node spacing | number of nodes |
|---|---|---|
| $0$ to $0.2$ | uniform, $0.0025$ | 80 |
| $0.2$ to $39.9$ | each gap 3 % wider than the one before (0.0060 at $u=0.2$, 1.16 at $u=39$) | 181 |

That is 261 numbers for $A_c$ instead of 160 000.

"Joined by straight lines" can be written as a sum. Define the **hat function** $\varphi_j$ of node $j$:

$$
\varphi_j(u)=\begin{cases}
\dfrac{u-u_{j-1}}{u_j-u_{j-1}}, & u_{j-1}\le u\le u_j,\\[2ex]
\dfrac{u_{j+1}-u}{u_{j+1}-u_j}, & u_j\le u\le u_{j+1},\\[2ex]
0, & \text{otherwise.}
\end{cases}
$$

It equals 1 at its own node, 0 at every other node, and is linear in between (Figure 5a). Then

$$
A_c(u)=\sum_{j=0}^{260} c_j\,\varphi_j(u),\qquad c_j = A_c(u_j).
$$

At a node, only one hat is non-zero, so the sum returns $c_j$ exactly. Between two nodes, two hats overlap and the sum
is the straight line between their values. **The $\varphi_j$ are known shapes fixed by the node positions. The
$c_j$ are the unknowns.**

![(a) The first five hat functions on the uniform part of the node grid. Each is 1 at its own node and 0 at all the others. (b) The fitted kernel, which is a sum of hats: the dots are the node values $c_j$, and the line is the straight-line interpolation between them.](deconv/report_figs/m2_hats.png)

## 6.3 From hats to the matrix $G$

Put the hat expansion into the model of Section 3.2 and move the sum outside the integral:

$$
L(t_i) = m\,\dot x(t_i) + \int_0^{t_i}\Big(\sum_j c_j\varphi_j(u)\Big)\dot x(t_i-u)\,du
       = m\,\dot x(t_i) + \sum_j c_j\underbrace{\int \varphi_j(t_i-\tau)\,\dot x(\tau)\,d\tau}_{G_{ij}} .
$$

So with the unknown vector $\mathbf c=(m,\,c_0,\dots,c_{260})$, which has 262 entries, the predicted lift at the chosen
times is $\mathbf L = G\,\mathbf c$, where

$$
G_{i,\rm m} = \dot x(t_i),\qquad G_{ij} = \int \varphi_j(t_i-\tau)\,\dot x(\tau)\,d\tau .
$$

**What a column means.** Column $j$ is the lift this run would produce if the kernel were the single hat
$\varphi_j$ and $m$ were zero. The extra first column, for $m$, is the input rate itself. This is how the delta gets
its own unknown, independent of any grid spacing.

**The check against Section 6.1.** Take uniform nodes $u_j=j\Delta t$ and replace each hat by a box, 1 on
$[u_j,u_j+\Delta t)$ and 0 elsewhere. The integral then covers a single step of length $\Delta t$:

$$
G_{ij}=\int_{t_i-u_j-\Delta t}^{\,t_i-u_j}\dot x(\tau)\,d\tau\;\approx\;\Delta t\,\dot x(t_i-u_j)\quad (t_i\ge u_j),
\qquad 0\ \text{otherwise}.
$$

That is exactly $T_{ij}$, the lower-triangular Toeplitz matrix. A hat also has area $\Delta t$ on a uniform grid, so it
gives the same entry up to a slight smoothing of $\dot x$. A worked example from the real matrix, for $T_p=0.1$, row
$t_i=0.17$, node $u_{20}=0.05$:

| | value |
|---|---|
| $G_{ij}$ as computed in the fit (2000-point quadrature) | $1.675833\times10^{-4}$ |
| the same integral, 200 001-point quadrature | $1.675833\times10^{-4}$ |
| the uniform-grid entry, $\Delta u\,\dot x(t_i-u_j)=0.0025\cdot\dot x(0.12)$ | $1.675559\times10^{-4}$ |

The uniform-grid entry and the hat entry differ by 0.02 %.

**What changes compared with $T$.** Because the nodes are not uniform, $G$ is not Toeplitz, and because there are
fewer nodes than rows, it is not square. Figure 6a shows five columns for $T_p=0.1$. Each is the input-rate bump,
starting at the node's own lag $u_j$ after the ramp, so the columns slide to the right as $j$ increases. The late
columns are taller and wider, because a late hat covers a longer stretch of $u$ (its area is
$(u_{j+1}-u_{j-1})/2$). Figure 6b shows one column for three ramps. A fast ramp gives a narrow, tall column, so
neighbouring early columns hardly overlap and can be told apart. A slow ramp smears every early column over a
whole convective time, so neighbouring early columns look almost identical. This is where the resolution limit of
Section 9 comes from.

![Columns of $G$. (a) $T_p=0.1$, five nodes: each column is the lift the run would show if the kernel were that single hat. (b) The column of node $u_{20}=0.05$ for three ramps. Only the fast ramps separate it from its neighbours.](deconv/report_figs/m3_columns.png)

**How the integrals are computed.** $\dot x$ is zero outside the ramp, so each integral runs only over
$[t_0,\,t_0+T_p]$. We use the midpoint rule with $Q=2000$ points $\tau_q$ across the ramp, each with weight
$w_q=\dot x(\tau_q)\,T_p/Q$:

$$
G_{ij}\approx\sum_{q=1}^{Q} w_q\,\varphi_j(t_i-\tau_q).
$$

For one pair $(i,q)$ the lag $u=t_i-\tau_q$ falls between two nodes, $u_j\le u<u_{j+1}$, at the fraction
$f=(u-u_j)/(u_{j+1}-u_j)$. Only two hats are non-zero there: $\varphi_j(u)=1-f$ and $\varphi_{j+1}(u)=f$. So the
code adds $w_q(1-f)$ to $G_{ij}$ and $w_q f$ to $G_{i,j+1}$. Repeated over every $q$, this deals each input
increment out to the two nodes that bracket its lag. Lags with $u<0$ (input after $t_i$) contribute nothing. That is
causality again. As the table above shows, 2000 points are converged to 7 digits.

**Which times $t_i$.** The rows are not the simulation's own time steps. They are chosen to resolve the ramp and the
early decay finely, and the slow tail coarsely:

| range of $t$ | row spacing $\Delta t_i$ | rows |
|---|---|---|
| $0$ to $2.5$ | $5\times10^{-4}$ | 5000 |
| $2.5$ to $10$ | $5\times10^{-3}$ | 1500 |
| $10$ to $40$ | $0.05$ | 601 |

That gives 7101 rows per run. The CFD lift at those times is read off the recorded history (Section 2.4) by
linear interpolation.

**One full row, worked.** $T_p=0.1$, $t_i=0.15$, the middle of the ramp. The fitted coefficients give
$m\,G_{i,\rm m}=1.585225\times0.16363=0.259388$, and $\sum_j G_{ij}c_j=0.018890$. The model lift is the sum,
$0.278278$. The CFD gives $0.278025$. Section 6.8 tabulates this split at more times.

## 6.4 Weighting the rows

Least squares minimises the sum of squared row errors $\sum_i r_i^2$, where $r_i=L_{\rm model}(t_i)-L_{\rm CFD}(t_i)$.
That sum counts **rows**, not time. Here 5000 of the 7101 rows (70 %) lie in $t<2.5$, which is only 6 % of the
record. If the error were the same size everywhere, the first 2.5 time units would carry 70 % of the objective
(Figure 7b). The fit would then trade accuracy in the tail, where $A_c$ approaches its final value, for accuracy
in the ramp, only because the ramp has more rows.

The fix is to multiply each row (both sides: row $i$ of $G$ and the data $L_i$) by $w_i=\sqrt{\Delta t_i}$, the square root of the
local row spacing. The objective becomes

$$
\sum_i\big(w_i r_i\big)^2 = \sum_i r_i^2\,\Delta t_i \;\approx\; \int_0^{40} r(t)^2\,dt .
$$

This is the rectangle-rule approximation of the time integral of the squared error. Each stretch of the record now
counts in proportion to its length, however densely it was sampled. The square root is there because the weight is
applied *before* squaring. In matrix form, $W=\mathrm{diag}(\sqrt{\Delta t_i})$ and the objective is
$\lVert W(G\mathbf c-\mathbf L)\rVert^2$.

The weighting does not change what an exact fit would be. It only changes how the unavoidable error is spread over
the record. The relative errors in Section 8 use the same weights.

![(a) Row spacing and the row weight $\sqrt{\Delta t_i}$. (b) The share of the objective that each part of the record would carry if the error were the same everywhere: unweighted, it follows the number of rows; weighted, it follows the length of time.](deconv/report_figs/m4_weights.png)

## 6.5 All runs at once

Each run $k$ has its own matrix $G^{(k)}$, built from its own $\dot x_k$, and its own data $\mathbf L_k$. The
unknowns $\mathbf c$ are shared, because the kernel is the same for every ramp (Section 4.2). So the five systems
are stacked into one:

$$
\begin{pmatrix} WG^{(0.05)}\\ WG^{(0.1)}\\ WG^{(0.2)}\\ WG^{(0.5)}\\ WG^{(1)}\end{pmatrix}\mathbf c
\;\approx\;
\begin{pmatrix} W\mathbf L_{0.05}\\ W\mathbf L_{0.1}\\ W\mathbf L_{0.2}\\ W\mathbf L_{0.5}\\ W\mathbf L_{1}\end{pmatrix},
$$

with $5\times7101=35\,505$ equations for 262 unknowns. Far more equations than unknowns does **not** mean that every
unknown is well determined. Figure 8 shows the singular values of the stacked matrix: how strongly each independent
combination of the 262 unknowns shows up in the predicted lift. About 175 combinations show up above the data error
level of $2\times10^{-3}$ (relative to the strongest). The remaining $\approx 87$ fall to $6\times10^{-7}$. Those are
the fast wiggles of $A_c$ near $u=0$ and the trade-off between $m$ and the early $A_c$ (Section 9): changes to
$\mathbf c$ that move the predicted lift by less than the noise.

The fastest ramp, alone, already sees about as many combinations (178). **The fastest ramp sets the resolution**,
and the slower runs do not extend it. What the slower runs add is independent data on the same kernel: they
determine the long-time part with large signal, and any one of them can be left out to test the others (Sections
6.7 and 8.2).

![Singular values of the weighted data matrix, each divided by its largest. Without a penalty about a third of the combinations of the unknowns lie far below the data's error level, so the data cannot fix them. The penalty (dashed) lifts all of them.](deconv/report_figs/m5_singular.png)

## 6.6 The penalty, and solving

Least squares on its own would fill those $\approx 87$ invisible combinations with whatever best fits the noise,
usually large oscillations. Back-substitution (Section 6.1) fails for the same reason. So we add a term that
decides them: a **penalty on curvature**,

$$
\text{minimise}\quad \sum_k\big\| W(G^{(k)}\mathbf c - \mathbf L_k)\big\|^2 \;+\; \lambda\int\left(\frac{d^2A_c}{dx^2}\right)^2 dx,
\qquad x=\ln(u+0.01).
$$

Among all kernels that fit the data equally well, the penalty prefers the one that bends least. Bending is measured
against *log* time, so that the fast early changes and the slow late ones are judged on the same footing. (A first
version measured curvature by plain second differences between neighbouring nodes. Because the early nodes are close
together, it barely penalised them, and $A_c$ rang between $t=0.05$ and $0.2$.) The penalty does not act on $m$.

**Discretising the penalty.** With $x_j=\ln(u_j+0.01)$ and gaps $h_0=x_j-x_{j-1}$, $h_1=x_{j+1}-x_j$, the second
derivative at node $j$ is approximated by the standard three-point formula for unequal spacing:

$$
\frac{d^2A_c}{dx^2}\Big|_j \approx \frac{2\,c_{j-1}}{h_0(h_0+h_1)} - \frac{2\,c_j}{h_0h_1} + \frac{2\,c_{j+1}}{h_1(h_0+h_1)} .
$$

Each of these is one row of a matrix $D$, multiplied by $\sqrt{(h_0+h_1)/2}$. That factor plays the same role as
$\sqrt{\Delta t_i}$ in Section 6.4: it makes $\lVert D\mathbf c\rVert^2$ approximate the integral over $x$, rather
than a sum over nodes. $D$ has 259 rows, one for each interior node, and its column for $m$ is zero.

**Solving.** The penalty is just more rows of the same kind: "$\sqrt\lambda\,D\mathbf c\approx 0$". Appended under
the data rows, it gives one ordinary least-squares problem:

$$
\begin{pmatrix} WG^{(0.05)}\\ \vdots\\ WG^{(1)}\\ \sqrt{\lambda}\,D\end{pmatrix}\mathbf c
\;\approx\;
\begin{pmatrix} W\mathbf L_{0.05}\\ \vdots\\ W\mathbf L_{1}\\ \mathbf 0\end{pmatrix}
\qquad (35\,764\times262).
$$

It is solved with `numpy.linalg.lstsq`, which uses the singular-value decomposition, in a few seconds. It is the
same as solving the $262\times262$ normal equations

$$
\Big(\sum_k G^{(k)\top}W^2G^{(k)} + \lambda D^\top D\Big)\,\mathbf c = \sum_k G^{(k)\top}W^2\mathbf L_k,
$$

but numerically safer. With the penalty, the smallest singular value rises from $6\times10^{-7}$ to
$6\times10^{-4}$ of the largest (Figure 8, dashed), so every combination is now decided, either by the data or by
smoothness.

## 6.7 Choosing $\lambda$ without peeking

$\lambda$ trades fit against smoothness. To choose it honestly, the $T_p=0.5$ run was set aside completely. For each
trial $\lambda$, each of the remaining four runs was left out in turn, the kernel was fitted to the other three, and
the left-out run was predicted. The average error of those predictions is the **leave-one-run-out** error (Figure 9).

![Leave-one-run-out error against $\lambda$. Thin lines: the error on each left-out run. Thick line: their mean. The mean is flat over many decades, so every $\lambda$ below $\sim10^{-8}$ predicts unseen runs about equally well. The chosen value is the largest within 10 % of the minimum.](deconv/report_figs/fig4_lambda.png)

The curve is nearly flat below $\lambda\approx10^{-8}$, with its minimum at $3.2\times10^{-13}$. That minimum is
driven by the fastest run, $T_p=0.05$, which prefers very little smoothing so that it can chase its own
small non-linear, numerical errors during the ramp. Following the standard parsimony rule, we take **the largest
$\lambda$ whose error is within 10 % of the minimum: $\lambda=10^{-9}$.** Figure 10 shows why this matters: too little
smoothing makes the kernel ring, and too much flattens its real early drop.

![The fitted kernel at five values of $\lambda$. Below $t\approx0.05$ (shaded) the curves disagree completely, although all of them fit the data. Beyond about 0.1 they coincide. $\lambda=10^{-13}$ rings; $10^{-5}$ is visibly over-smoothed below $t\approx0.2$.](deconv/report_figs/fig5_kernels_vs_lambda.png)

## 6.8 The whole recipe, and what it gives for one run

1. Build $\dot x_k$ for each run from the smootherstep (Section 2.2).
2. Choose 261 nodes and 7101 row times (Sections 6.2–6.3).
3. For each run, build $G^{(k)}$ ($7101\times262$): the input rate for $m$, and the hat integrals for $A_c$.
4. Read each run's lift at the row times, $\mathbf L_k$.
5. Weight rows by $\sqrt{\Delta t_i}$, stack all runs, and append $\sqrt\lambda D$.
6. Solve the least-squares problem. Choose $\lambda$ by leave-one-run-out without $T_p=0.5$ (Section 6.7), then
   refit with all five runs.

The result for $T_p=0.1$, split into its two parts, at a few times. "Added mass" is $m\,\dot x(t_i)$ and
"circulatory" is $\sum_jG_{ij}c_j$:

| $t$ | added mass | circulatory | model $L$ | CFD $L$ | (model − CFD)/peak |
|---|---|---|---|---|---|
| 0.125 | 0.145906 | 0.005571 | 0.151477 | 0.150920 | $+2.0\times10^{-3}$ |
| 0.15  | 0.259388 | 0.018890 | 0.278278 | 0.278025 | $+9.1\times10^{-4}$ |
| 0.175 | 0.145906 | 0.023658 | 0.169564 | 0.170069 | $-1.8\times10^{-3}$ |
| 0.2   | 0        | 0.017931 | 0.017931 | 0.017631 | $+1.1\times10^{-3}$ |
| 0.5   | 0        | 0.024626 | 0.024626 | 0.024605 | $+7.6\times10^{-5}$ |
| 2     | 0        | 0.034877 | 0.034877 | 0.034857 | $+7.2\times10^{-5}$ |
| 10    | 0        | 0.041452 | 0.041452 | 0.041452 | $-4.0\times10^{-7}$ |
| 40    | 0        | 0.043074 | 0.043074 | 0.043073 | $+7.5\times10^{-7}$ |

During the ramp the added mass is 86–96 % of the lift. The circulatory part keeps growing after the ramp, while the
added mass switches off with $\dot x$. The misfit is about $2\times10^{-3}$ of the peak during the ramp and falls to
$10^{-6}$ late (Section 8).

# 7. Results

![The result. (a) The circulatory indicial function, each normalised by its own final value: viscous (blue) and Wagner (orange). It is drawn solid where it is determined, dashed where it is poorly resolved, and omitted below $t=0.05$, where only the total impulse is known. (b) A blind test: the $T_p=0.5$ lift predicted from the kernel fitted to the other four runs, against the simulation, with the error in the inset.](figs/deconv_indicial.png)

## 7.1 The circulatory function

Absolute values, per radian of incidence:

| $t$ | 0.1 | 0.25 | 0.5 | 1 | 2 | 5 | 20 | 40 |
|---|---|---|---|---|---|---|---|---|
| $A_c$, viscous | 1.92 | 2.53 | 3.10 | 3.57 | 4.04 | 4.52 | 4.88 | 4.936 |
| Wagner | 3.27 | 3.46 | 3.73 | 4.18 | 4.79 | 5.52 | 6.12 | 6.26 |
| ratio | 0.59 | 0.73 | 0.83 | 0.85 | 0.84 | 0.82 | 0.80 | 0.79 |

- **The viscous plate's circulatory lift is below Wagner's at every resolved time.** The ratio rises from 0.59 to
  about 0.85 near $t=1$, then relaxes to 0.79. That is the static ratio: at Re 500 the steady lift slope is 4.93 per
  radian, 79 % of $2\pi$.
- **The shape differs too.** Here each function is divided by its own final value:

| fraction of final value | 0.50 | 0.75 | 0.90 | 0.95 | 0.99 |
|---|---|---|---|---|---|
| $t$, viscous | 0.24 | 1.2 | 4.3 | 8.1 | 21 |
| $t$, Wagner | 0+ | 1.9 | 6.4 | 13.3 | 31 |

Wagner starts at half its final value, at $t=0^+$. The viscous function is only at about 0.39 of its final value by
$t=0.1$, though that value is near the edge of resolution. **After $t\approx0.35$ it overtakes Wagner and settles
about 1.5 times faster.**

**Possible explanations, not shown by these data:** the slow start is consistent with thick boundary layers and a
diffuse starting vortex holding back the bound circulation. The fast settling is consistent with the starting
vortex diffusing, so that its influence on the plate dies faster than that of Wagner's inviscid point vortex. Testing
either would need the vorticity fields, not just the forces.

## 7.2 The early impulse

What the data do fix in the first instant is the cumulative impulse

$$
I(u_0) = m + \int_0^{u_0} A_c(u)\,du .
$$

$I(0.02)=1.689\pm0.003$ and $I(0.1)=1.845$. The inviscid values are 1.634 and 1.892.

# 8. How good is the fit?

## 8.1 Residuals

| $T_p$ | relative rms | max error / peak, $t<2.5$ | $2.5\le t<10$ | $t\ge10$ |
|---|---|---|---|---|
| 0.05 | $8.7\times10^{-4}$ | $4.0\times10^{-3}$ | $1.2\times10^{-5}$ | $1.4\times10^{-6}$ |
| 0.1  | $5.8\times10^{-4}$ | $3.7\times10^{-3}$ | $2.8\times10^{-5}$ | $3.2\times10^{-6}$ |
| 0.2  | $2.1\times10^{-4}$ | $2.6\times10^{-3}$ | $4.4\times10^{-5}$ | $4.0\times10^{-6}$ |
| 0.5  | $1.0\times10^{-4}$ | $1.9\times10^{-3}$ | $2.2\times10^{-4}$ | $1.4\times10^{-5}$ |
| 1    | $1.5\times10^{-4}$ | $2.7\times10^{-3}$ | $7.0\times10^{-4}$ | $2.0\times10^{-5}$ |

![Fit minus simulation, divided by each run's peak. (a) Early: the largest errors are during the ramps, plus short jumps at the solver's time-step changes ($t=T_p+0.6$ and $t=2$). (b) On log axes: the error falls by about four orders of magnitude between the ramp and the end of the record.](deconv/report_figs/fig6_residuals.png)

## 8.2 The blind test

With $\lambda$ chosen as above, the kernel fitted to $T_p=0.05,0.1,0.2,1$ predicts the $T_p=0.5$ lift with a relative
rms error of $1.1\times10^{-4}$. The worst errors are $1.9\times10^{-3}$ of the peak for $t<2.5$, $2.3\times10^{-4}$
for $2.5\le t<10$, and $1.6\times10^{-5}$ after that (Figure 11b). The model never saw this run,
and the run was not used to choose $\lambda$.

## 8.3 Where the remaining error comes from

- **During ramps (up to $4\times10^{-3}$ of peak).** This is the same size as the early differences in the
  amplitude test (Section 4.1) and the dt check: halving the ramp time step of the $T_p=0.05$ run changed the record
  by a half-step time lag, $1.5\times10^{-3}$ at the peak. The solver applies the frame acceleration half a step
  late, and the ramps used different time steps, so no single kernel can absorb it. Adding a per-run lag term
  $c\,\Delta t$ to the model did *not* reduce the misfit (it was flat for $c$ from 0 to 0.5). But it moved $m$ by
  about 5 %, so $m$ carries that systematic uncertainty.
- **Jumps at $t=T_p+0.6$ and $t=2$.** These are where the solver changes time step. Each change costs one
  first-order (Euler) step, a numerical artefact, not a failure of the model.
- **Late ($\le2\times10^{-5}$).** Essentially the precision of the records.

# 9. What the data cannot determine, and why

## 9.1 Dense sampling is not the limit

The $T_p=0.05$ ramp is sampled every $2.5\times10^{-4}$, about 200 times across the ramp. Why can't that resolve
$A_c$ at times shorter than 0.05?

Because the samples measure $\hat L=\hat A\,\hat X$, and **at frequencies where the input carries almost no energy,
$\hat L$ is almost zero whatever $\hat A$ is.** Sampling it more densely only records the noise in more detail. It
is like photographing a blurred print with a better camera: you get more pixels of the blur, not more of the
original.

The numbers (Figure 3a):

| $\omega T_p$ | 0 | 5 | 10 | 15 | 20 | 30 | 60 | 100 |
|---|---|---|---|---|---|---|---|---|
| $\lvert\hat X\rvert/\hat X(0)$ | 1 | 0.62 | 0.081 | 0.037 | 0.012 | 0.002 | $5\times10^{-4}$ | $2\times10^{-5}$ |

During the ramps the data are accurate to about $2\times10^{-3}$. Beyond $\omega T_p\approx20$, $|\hat X|$ is at that
level, so the recovered $\hat A$ would be order-one noise. For $T_p=0.05$ that limits the data to features in $A_c$
**no narrower than about 0.01–0.03.** The limit is soft. Over a wide range of $\lambda$ the fitted $A_c$ varies by:

| $t$ | 0.05 | 0.1 | 0.25 | 0.5 and later |
|---|---|---|---|---|
| spread of $A_c$ | ±8 % | ±3 % | ≤0.3 % | 4 digits |

## 9.2 The added mass and the early circulation look alike

In frequency, the delta contributes a constant $m$. A narrow spike in $A_c$ of width $w$ and area $\varepsilon$
contributes about $\varepsilon(1-i\omega w/2+\dots)$, which is *also* a constant at every frequency the data can see
($\omega w\ll1$). So the data fix the **sum** $m+\varepsilon$, the impulse $I$, but not its parts. Across the
regularisation range, $m$ moved between 1.50 and 1.66 while $I(0.02)$ moved by only ±0.003. That is also why the
curve in Figure 10 is meaningless in the shaded region: every curve drawn there has the same impulse and fits equally
well.

**To push the limit**, a faster ramp is needed: the bandwidth grows as $1/T_p$. But the time step must shrink with
it, and the added-mass peak and the non-linear and numerical errors during the ramp both grow like $1/T_p$.

# 10. Should the added mass be the inviscid value?

**Yes, in principle.** Split the perturbation velocity into a potential part, which satisfies the no-penetration
condition, and a vortical part, the boundary layer and wake.

- **The potential part** adjusts everywhere at once to a change in the plate's normal velocity, because the flow is
  incompressible. Its time derivative gives a pressure impulse $\rho\,\partial\phi/\partial t$: that is the delta.
- **The vortical part** cannot jump. Vorticity only moves by advection and diffusion, at finite rates.
- **No-slip** turns the instantaneous tangential slip into a wall vortex sheet, which carries no pressure impulse.

So the delta's weight is set by the potential problem alone: $m=\pi/2$ (for $c=1$) at any Reynolds number. More
precisely, the added mass comes from the time derivative of the *potential* part. The $\partial u/\partial t$ of the
boundary layer adds no delta.

**The test.** We refitted with $m$ held fixed at a range of values, with everything else, including $\lambda$,
unchanged (Figure 13).

![Misfit of each run when the added-mass weight is held fixed. Each run's best value lies between 1.55 and 1.63, bracketing the inviscid $\pi/2$ (dashed). The free fit gives 1.585 (grey).](deconv/report_figs/fig7_m_fixed.png)

Relative rms misfit of each run, in units of $10^{-4}$:

| $m$ held at | $T_p$=0.05 | 0.1 | 0.2 | 0.5 | 1 | blind $T_p$=0.5 | $I(0.02)$ |
|---|---|---|---|---|---|---|---|
| free (1.585) | 8.7 | 5.8 | 2.1 | 1.0 | 1.5 | 1.1 | 1.689 |
| $\pi/2=1.571$ | 8.5 | 4.5 | 1.9 | 1.4 | 1.7 | 1.5 | 1.689 |
| 1.50 | 31 | 6.1 | 4.9 | 3.7 | 3.1 | 4.0 | 1.691 |
| 1.65 | 29 | 13 | 5.4 | 1.9 | 1.3 | 2.0 | 1.687 |

**The inviscid value fits as well as the free fit,** and the individual runs prefer values from 1.55 to 1.63, which
bracket it. Values further away fit visibly worse. This identification relies on the smoothness penalty: without it
the data could not tell $m$ apart at all. With the 5 % systematic from the half-step lag (Section 8.3), the honest
statement is: **$m$ is consistent with $\pi/2$ to within a few percent.**

**An open point.** If $m=\pi/2$ exactly, the remaining 0.054 of $I(0.02)$ above the inviscid 1.634 belongs to the
circulatory lift in the first 0.02, roughly twice Wagner's there. Three readings remain:

1. a real viscous transient, for example vorticity forming at the sharp leading edge as well as the trailing edge;
2. numerical error in resolving the impulsive pressure (the half-step lag, the singular flow at the edges);
3. an artefact of the penalty, which decides how the fixed impulse is shared out inside 0.02.

# 11. Open problem: the long-time value

A steady (SIMPLE) solution on the identical mesh gives $C_L=0.0430567$ at 0.5°, which is exactly the static fit
$a_1\alpha+a_3\alpha^3$. The plunge records cross that value at $t\approx35.6$ and reach 0.0430735 at $t=40$:
**$3.9\times10^{-4}$ above it, and still rising** by about $10^{-4}$ (relative) per convective time. So
$A_c(39.9)=4.936$ is the runs' own lift at $t=40$ divided by $V$. It is *not* the static slope (4.934), and the true
final value of $A_c$ is known only to about 0.1–0.4 %.

Either the response overshoots the steady value and returns later, or the time-dependent solver's long-time limit
sits slightly above the steady solver's. (In OpenFOAM the converged transient solution can depend weakly on the time
step through the Rhie–Chow flux correction.) **A cheap test:** continue the steady 0.5° solution with the
time-dependent solver, with the freestream held fixed, and watch whether $C_L$ drifts.

This affects only the lowest frequencies ($k\lesssim0.05$) of anything predicted from the kernel. The linearity
tests and the shape of $A_c$ at $t\lesssim20$ do not depend on it.

# 12. What the kernel is for

## 12.1 Frequency response

For a sinusoidal incidence $x=\hat x e^{i\omega t}$ the Duhamel integral gives $L=H(\omega)\,\hat x e^{i\omega t}$ with

$$
H(\omega) = i\omega m + A_\infty + i\omega\int_0^{39.9}\big(A_c(u)-A_\infty\big)e^{-i\omega u}du ,
$$

the viscous counterpart of Theodorsen's $i\omega\pi/2+2\pi C(k)$, where $k=\omega/2$ is the reduced frequency.
(Check: Wagner's function put through the same integral reproduces Theodorsen's $C(k)$ to 1–2 %, which is the
accuracy of Jones's approximation.) Only the total $H$ is determined. Splitting it into added-mass and circulatory
parts needs $m$.

| $k$ | 0.01 | 0.1 | 0.3 | 0.5 | 1 | 2 | 5 |
|---|---|---|---|---|---|---|---|
| $\lvert H\rvert/A_\infty$, viscous | 0.997 | 0.885 | 0.731 | 0.664 | 0.707 | 1.25 | 3.29 |
| $\lvert H\rvert/2\pi$, thin airfoil | 0.983 | 0.841 | 0.666 | 0.606 | 0.671 | 1.07 | 2.53 |
| phase, viscous | −1.4° | −5.7° | −0.5° | +10.4° | +40.2° | +69.5° | +84.5° |
| phase, thin airfoil | −2.4° | −8.4° | −2.5° | +9.4° | +36.5° | +61.4° | +78.5° |

Normalised by its own steady slope, the viscous plate lags less at low frequency and leads more at high frequency.

![Frequency response and a blind prediction. (a, b) Amplitude and phase of the lift per unit incidence, each normalised by its own steady slope: viscous (from this kernel) against thin-airfoil theory. (c) Predicted lift for a sinusoidal plunge at $k=0.5$, written down before that simulation exists.](figs/harmonic_prediction.png)

## 12.2 Blind predictions waiting for simulations

Two predictions were written and fingerprinted (sha256) *before* any simulation of their cases. Copies are on
Google Drive.

- **Sinusoidal plunge, $k=0.5$**, $0.5^\circ$, with a one-period smooth onset.
  File: `harmonic/prediction_k0.5.dat`.  Predicted steady amplitude 0.02861, which is 0.664 of quasi-steady, leading the incidence by 10.4°.
- **Pitch ramps about mid-chord, $T_p=0.5$ and 1.** Files: `pitch/prediction_mid_Tp*.dat`. These use Theodorsen's split:
  the plunge kernel driven by the three-quarter-chord incidence $\theta+\tfrac14\dot\theta$. They test whether that
  inviscid rule survives viscosity. Because the pitch-rate term feeds $\ddot\theta$ into the unresolved early kernel
  (Section 9), the predictions are uncertain by a few percent during the ramp but tight afterwards.

# 13. What is established and what is not

**Established:**

- linear, time-invariant response at $\Delta\alpha=0.5^\circ$, to about 0.1–0.2 %;
- one kernel for all ramps, confirmed by a blind prediction to $10^{-4}$;
- $A_c(t)$ for $t\gtrsim0.25$ to four digits, and to ±3 % at $t=0.1$;
- the early impulse $I(0.02)=1.689\pm0.003$;
- an added-mass weight consistent with $\pi/2$ to a few percent.

**Not established:**

- the shape of $A_c$ below $t\approx0.05$;
- the division of the early impulse between added mass and circulation;
- the final value of $A_c$, better than about 0.1–0.4 %;
- dependence on Reynolds number, mesh or amplitude: this is one Re, one mesh, one $\Delta\alpha$, and amplitude
  linearity was checked only at $T_p=0.1$.

# Appendix: reproducing the results

All paths are under `Thesis/moving_airfoil/`. Copies of the analysis and the runs are on Google Drive under
`Research/viscous_wagner_runs/`.

| file | role |
|---|---|
| `analysis/plunge_data.py` | loads the force records of every run; wind-axis lift |
| `analysis/superposition_check.py` | the convolution-consistency test (Section 4.2) |
| `analysis/deconvolve.py` | the fit (Section 6) → `analysis/deconv/A.dat`, `fit.npz`, `report.txt` |
| `analysis/plot_deconv.py` | the result figure |
| `analysis/report_figs.py` | the other figures in this report, including the fixed-$m$ refits |
| `analysis/method_figs.py` | the method figures and worked numbers of Sections 2.4 and 6 → `deconv/report_figs/m*.png`, `method_numbers.txt` |
| `analysis/predict_harmonic.py`, `plot_harmonic.py` | frequency response, sinusoid prediction |
| `analysis/predict_pitch.py`, `plot_pitch.py` | pitch predictions |
| `PITCHUP_DESIGN.md` (in `static_airfoil/zero_thickness_plate/`) | the full run log, §12 |

```
cd Thesis/moving_airfoil/analysis
python3 deconvolve.py && python3 plot_deconv.py && python3 report_figs.py && python3 method_figs.py
pandoc DECONVOLUTION_REPORT.md -o DECONVOLUTION_REPORT.pdf --pdf-engine=xelatex
```

`A.dat` lists $A_c$ at the 261 nodes, per radian of incidence. The added-mass weight is in its header.
