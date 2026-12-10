# Understanding the coupled octant flip

The coupled flip is motivated by an approximate degeneracy between
`sin2th_23` and `sin2th_13`. It changes the **theta23 octant**; it is
separate from the mass-ordering flip.

The [pilot report](coupled_theta13_octant_flip_pilot_report.md) describes the
implemented trial and its measured acceptance. The equations below explain
the intuition; they do not prove that the proposal kernel is valid.

## 1. Why are there two octants?

Write

$$
x=\sin^2\theta_{13},\qquad y=\sin^2\theta_{23},
\qquad u=y(1-x).
$$

In the leading vacuum approximation, neglecting the solar splitting,
muon-neutrino disappearance has the form

$$
P_{\mu\mu}\simeq 1-4u(1-u)\sin^2\Delta_{31}.
$$

Here $\Delta_{31}=\Delta m^2_{31}L/(4E)$ in natural units. The factor
$u=|U_{\mu3}|^2$ is the muon flavour's contribution to the third mass
state. The disappearance amplitude is unchanged if $u$ is replaced by
$1-u$:

$$
4u(1-u)=4(1-u)u.
$$

Consequently, a disappearance measurement in this approximation can
correspond to either of two branches. At a fixed $x$, they are symmetric
about

$$
y_{\rm mid}=\frac{1}{2(1-x)}.
$$

For $x=0.0218$, this is approximately **0.51114**. That is close to the
existing theta23 reflection point of 0.5112.

### The same symmetry without the substitution

The octant is simply whether $\theta_{23}$ is below or above $45^\circ$,
equivalently whether $\sin^2\theta_{23}$ is below or above 0.5. The
**disappearance ambiguity** arises because different parameter values can
produce the same disappearance amplitude.

Writing that amplitude directly in terms of the angles gives

$$
4\sin^2\theta_{23}\cos^2\theta_{13}
\left(1-\sin^2\theta_{23}\cos^2\theta_{13}\right).
$$

With $\theta_{13}$ held fixed, the second value of $\theta_{23}$ that
produces the same amplitude satisfies

$$
\sin^2\theta_{23}'\cos^2\theta_{13}
=1-\sin^2\theta_{23}\cos^2\theta_{13},
$$

or, rearranging,

$$
\boxed{\sin^2\theta_{23}'
=\frac{1}{\cos^2\theta_{13}}-\sin^2\theta_{23}.}
$$

For example, fixing $\sin^2\theta_{13}=0.0218$, the upper-octant value
$\sin^2\theta_{23}=0.528$ and lower-octant value
$\sin^2\theta_{23}'\simeq0.49429$ both give a leading disappearance
amplitude of approximately 0.99891. With the same oscillation phase, they
therefore predict the same disappearance probability in this approximation.

The familiar simpler picture appears if $\theta_{13}$ is set to zero.
Then $\cos^2\theta_{13}=1$, the partner becomes
$\sin^2\theta_{23}'=1-\sin^2\theta_{23}$, and the amplitude becomes

$$
4\sin^2\theta_{23}(1-\sin^2\theta_{23})
=\sin^2(2\theta_{23}).
$$

Thus $\theta_{23}$ and $90^\circ-\theta_{23}$ give the same leading
disappearance amplitude. Nonzero theta13 shifts the reflection centre
slightly above 0.5, so the two equal-amplitude partners are not necessarily
in opposite octants for every point close to maximal mixing. Full
three-flavour effects and additional measurements can distinguish points
that are degenerate in this simplified approximation.

## 2. Why move theta13 too?

In the same leading vacuum approximation, electron-neutrino appearance
contains

$$
P_{\mu e}\simeq 4yx(1-x)\sin^2\Delta_{31}.
$$

If $y$ decreases when moving to the opposite octant, increasing $x$ can
keep the leading appearance amplitude similar. Its constant-amplitude
curve is

$$
y'x'(1-x')=yx(1-x).
$$

Think of the original theta23-only flip as moving horizontally in a
$(y,x)$ plot. If the high-probability regions follow a downward-sloping
appearance ridge, that horizontal jump may miss the opposite region.
Moving theta13 at the same time aims the proposal closer to the ridge.

![Leading-order octant degeneracy and energy spectra animation](../octant_flipping_tests/baseline_vs_coupled_theta13/plots/octant_degeneracy_with_energy_spectra.gif)

In this animation the red point follows a triangular path: from the start
along the **constant leading appearance amplitude** curve to the partner,
then down in $\sin^2\theta_{13}$ at fixed $\sin^2\theta_{23}$, and finally
back to the start at fixed $\sin^2\theta_{13}$. The orange and purple curves
are the two branches with the same disappearance amplitude; their
intersections with the blue curve are the approximate solutions. The
intermediate positions explain the geometry; the actual MCMC flip is a jump,
not a path through them.

The middle panels show the corresponding leading-vacuum appearance and
muon-neutrino survival probabilities versus energy at 295 km, with fixed
$\Delta m^2_{31}=0.0025843$ eV². The dashed curve is the starting point;
the red curve follows the moving point. These are probabilities, not
predicted event counts. The right panels show their differences multiplied
by 1,000. Appearance is unchanged along the first leg by construction, but
changes on the other legs. Survival differs slightly along the first leg and
matches at the partner in this approximation. These spectra come from
simplified equations and do not imply exact degeneracy in a full fit.

## 3. Analytic partner in the simplified model

If both leading amplitudes are to remain fixed, choose the other
disappearance branch, $u'=1-u$. Since the appearance amplitude is
$4xu$, preserving it also requires

$$
x'u'=xu,\qquad
x'=\frac{xu}{1-u},\qquad
y'=\frac{1-u}{1-x'}.
$$

For $(y,x)=(0.528,0.0218)$, this gives approximately

$$
(y',x')=(0.49504,0.02329).
$$

This nonlinear map is an approximate physics degeneracy, **not** the
proposal used in the pilot. Its Jacobian is not generally one; invertibility
alone does not make it safe to use without the appropriate proposal-ratio,
domain and composition analysis.

## 4. How the pilot's reflection point was chosen

The pilot retained the existing fixed theta23 reflection:

$$
y'=2(0.5112)-y.
$$

At $y=0.528$ that gives $y'=0.4944$. Keeping the leading appearance
amplitude equal at $x=0.0218$ gives $x'\simeq0.02332$. The midpoint
between those two theta13 values is approximately **0.02256**. The pilot
therefore added a theta13 reflection to the same flip gate:

$$
\boxed{y'=2(0.5112)-y,\qquad x'=2(0.02256)-x.}
$$

This fixed paired reflection maps the starting example close to the
approximate partner. It is not an exact solution of the two-amplitude
equations everywhere. In the actual chain, it acts on the continuously
proposed parameters, rather than necessarily on the preceding current
state.

The paired reflection is its own inverse and has absolute Jacobian
determinant one. Those properties alone do **not** prove detailed balance
for the complete kernel, which also includes a continuous proposal, bounds,
other parameters and a separately gated functional ordering flip.

## 5. Mass ordering is a different question

Normal and inverted mass ordering concern the sign of the atmospheric
mass splitting, rather than whether theta23 lies above or below
45 degrees. Matter and interference terms change when ordering changes,
and matching a probability in the opposite ordering may require other
parameter shifts; an exact match is not guaranteed.

![Normal and inverted ordering slices as delta CP changes](../octant_flipping_tests/baseline_vs_coupled_theta13/plots/ordering_comparison_delta_cp_slices_animation.gif)

This animation compares **fixed NO and IO panels** as $\delta_{\rm CP}$
changes; it does not interpolate between orderings. Colour shows the
combined absolute difference in neutrino and antineutrino appearance
probabilities from an NO reference at $(y,x)=(0.528,0.0218)$ and
$\delta_{\rm CP}=-90^\circ$. Lighter means closer to that reference.
It uses three-flavour propagation at one energy, 0.6 GeV, with constant
density 2.6 g/cm³, baseline 295 km, fixed $\sin^2\theta_{12}=0.307$,
$\Delta m^2_{21}=7.53\times10^{-5}$ eV² and
$|\Delta m^2_{23}|=0.002509$ eV². It is an illustration of probability
slices, **not** a Hyper-K likelihood scan or a production fit.

Real spectra, matter effects, solar and CP interference terms, and priors
break the simple leading-order octant degeneracy. The short stat-only
pilot is encouraging, but neither establishes convergence nor validates
the complete sampling kernel.
