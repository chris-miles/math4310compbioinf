---
published: true
title: "Biological Switches and Cell States"
subtitle: "Lesson 22 · 2027-04-14 · Week 14"
nocite: |
  @mangelGeneNetworks
---

## Core question

How can genetically identical cells in the same conditions hold two different expression states, and keep whichever state they are in?

```{.python .execute}
#| label: setup
#| echo: false
import sys

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, "../style")
import coursefigs as cf

cf.use_style()
```

## A circuit that remembers

In Lesson 21, a protein made at a constant rate $\beta$ and removed at rate $\alpha x$ approached the single steady state $x^*=\beta/\alpha$ from every starting concentration. Any earlier treatment was forgotten within a few relaxation times $1/\alpha$. Yet a differentiated cell keeps its identity long after the signals that set it have disappeared, while neighbors with the same genome keep a different one. Describing that memory needs regulation in which the cell's current state shapes its future production.

Biologists built a circuit like this in the bacterium *Escherichia coli* in 2000 [@gardner2000]. They put two genes on a plasmid (a small circle of DNA separate from the bacterial chromosome). Each gene coded for a repressor, a protein that binds DNA to reduce transcription. One was LacI, and the other was a temperature-sensitive repressor from bacteriophage λ, a virus that infects bacteria. Each gene sat behind a promoter blocked by the other repressor.

They used green fluorescent protein (GFP) as a reporter. The cell transcribes the GFP and λ repressor genes together. A green cell is therefore making the λ repressor while LacI production is shut off. To change which gene is active, they could briefly disable LacI with the chemical IPTG or disable the λ repressor with a pulse of heat.

The readout came from a *flow cytometer*, which passes cells one at a time through a laser and records each cell's scattered light and fluorescence. One record is one cell; a culture's thousands of records are summarized as a fluorescence histogram, on a logarithmic axis because expression spans orders of magnitude.

Cells grown for 6 hours with IPTG became green. After the IPTG was washed out, they stayed green for the next 22 hours of the experiment, while a control plasmid whose GFP promoter was simply induced by IPTG, with no feedback, returned to the dark state. At an intermediate IPTG concentration near the switching threshold, a single culture split into a dark population and a bright population [@gardner2000]. @fig-switch-flow-histograms shows simulated histograms with the same three shapes.

```{.python .execute}
#| label: fig-switch-flow-histograms
#| echo: false
#| fig-width: 5
#| fig-height: 4
#| fig-cap: "Simulated single-cell GFP histograms for a toggle-switch culture never induced (top), induced with IPTG for 6 hours and then grown without it (middle), and held near the switching threshold (bottom). Cells occupy one or two distinct states, not a spread of intermediate levels."
#| fig-alt: "Three stacked histograms on a logarithmic fluorescence axis; the top has one peak near 20, the middle one near 1,000, and the bottom both peaks."
rng = np.random.default_rng(22)
n_cells = 5000
# Log10 fluorescence of the two expression states, with cell-to-cell spread.
low = rng.normal(1.3, 0.18, n_cells)
high = rng.normal(3.0, 0.20, n_cells)
mixed = np.where(rng.random(n_cells) < 0.55, low, high)
cultures = [("Never induced", low), ("IPTG pulse, then washout", high),
            ("Near-threshold IPTG", mixed)]
fig, axes = plt.subplots(3, 1, sharex=True)
bins = np.linspace(0.5, 4, 70)
for ax, (name, values) in zip(axes, cultures):
    ax.hist(values, bins=bins, color=cf.SERIES[0], edgecolor="none", alpha=0.9)
    ax.set_title(name, loc="left")
    ax.set_ylabel("Cells")
axes[-1].set_xticks([1, 2, 3, 4], ["$10^1$", "$10^2$", "$10^3$", "$10^4$"])
axes[-1].set_xlabel("GFP fluorescence (a.u., log scale)")
plt.show()
```

The middle histogram is the memory: the input is gone, yet the culture has not returned to the top histogram. The bottom one shows cells under a single condition occupying one of two states. The question for a model is which regulatory wiring produces this behavior.

::: {#def-circuit-steady-states}
## Steady states of a regulatory circuit
**Input:** a model $\dot{\mathbf{x}}=f(\mathbf{x})$ for the protein concentrations, written from the regulatory wiring.

**Output:** its steady states, which of them attract nearby states, and the parameter values for which two of them do.
:::

An attracting steady state is a candidate persistent cell state, and the boundary between their attraction regions is the threshold a transient input must push a cell across.

## Hill functions: how a repressor sets production

To model the toggle, we need to know how much protein one gene makes when the other gene is repressing it. Suppose a repressor binds next to a promoter and blocks RNA polymerase. If that site is occupied half the time, what production rate would we expect? Half the usual rate. So we need the fraction of time the site is free.

In our model the site is either free or occupied by a complex of $n$ repressor molecules. We assume binding equilibrates quickly at the current repressor concentration $r$. If all $n$ molecules have to bind together, the binding rate picks up a factor of $r$ for each of them. At equilibrium we get
$$
\frac{\text{occupied time}}{\text{free time}}\propto r^n.
$$
Write this ratio as $(r/K)^n$ for some $K>0$. The fraction of time the site is free is the free time divided by the total time. Divide top and bottom by the free time to get
$$
\frac{\text{free}}{\text{free}+\text{occupied}}=\frac{1}{1+(r/K)^n}.
$$

::: {#def-hill-repression}
## Hill repression function
For a repressor at concentration $r\ge0$, a gene with maximal production rate $\beta>0$, repression threshold $K>0$, and Hill coefficient $n>0$ has production rate
$$
\frac{\beta}{1+(r/K)^n}.
$$
:::

At $r=0$ the gene produces at its full rate $\beta$, and at $r=K$ it produces at half that rate, whatever $n$ is. Real binding is less tidy than the all-or-none picture, so measured curves are fitted with $n$ as a free parameter, which is why fitted values are often not integers. The coefficient then measures effective *cooperativity*, the degree to which repressor molecules act together.

```{.python .execute}
#| label: fig-switch-hill-curves
#| echo: false
#| fig-width: 5
#| fig-height: 3.2
#| fig-cap: "Fraction of maximal production, 1/(1 + (r/K)^n), for Hill coefficients 1, 2, and 4. All curves pass through one half at r = K; dotted lines mark r = K/2 and r = 2K. Larger n turns a gradual dial into a near on/off switch."
#| fig-alt: "Three decreasing curves from one, all crossing one half at r/K = 1; the n = 4 curve is steepest and the n = 1 curve shallowest."
ratio = np.linspace(0, 3, 301)
fig, ax = plt.subplots()
for n, line_style in [(1, ":"), (2, "--"), (4, "-")]:
    ax.plot(ratio, 1 / (1 + ratio ** n), line_style, label=f"$n={n}$")
for mark in (0.5, 2):
    ax.axvline(mark, color=cf.RULE, linestyle=":", linewidth=0.8)
ax.set(xlabel="Repressor concentration, $r/K$",
       ylabel="Fraction of maximal production")
ax.legend()
plt.show()
```

Let's plug in numbers to see what $n$ actually does. Raise the repressor fourfold across its threshold, from $r=K/2$ to $r=2K$ (@fig-switch-hill-curves). With $n=1$, production only drops by half, from $1/(1+0.5)=0.67$ of maximum to $1/(1+2)=0.33$. With $n=4$, $0.5^4=1/16$ and $2^4=16$, so production falls from $1/(1+0.5^4)=0.94$ all the way to $1/(1+2^4)=0.06$, a sixteenfold swing. Cooperativity turns a modest shift in repressor concentration into a nearly all-or-none switch on the target gene, and the switches below depend on that steepness.

An *activator* that has to bind to turn its gene on gives the complementary form $\beta (r/K)^n/(1+(r/K)^n)$ rising from zero to $\beta$.

## One gene that activates itself

Can we get two stable states with just one gene? It's worth trying because then we can see what happens on a single concentration axis. Suppose the protein activates its own promoter. More protein means faster production of that same protein. With Hill coefficient $n=2$ and linear removal as in Lesson 21,
$$
\dot x=\beta\,\frac{(x/K)^2}{1+(x/K)^2}-\alpha x .
$$
Do we have to try different values of all three parameters? We can get by with one if we change units. Measure concentration in units of $K$ and time in units of the relaxation time $1/\alpha$. Then $x=K\tilde x$ and $t=\tilde t/\alpha$. Why does $\alpha$ end up multiplying the derivative? Since $\tilde t=\alpha t$, we have $d\tilde t/dt=\alpha$. By the chain rule,
$$
\frac{dx}{dt}=K\frac{d\tilde x}{d\tilde t}\frac{d\tilde t}{dt}
=K\alpha\frac{d\tilde x}{d\tilde t}.
$$
Substitute on both sides of the ODE and divide by $K\alpha$ to get
$$
\frac{d\tilde x}{d\tilde t}=a\,\frac{\tilde x^2}{1+\tilde x^2}-\tilde x,\qquad a=\frac{\beta}{\alpha K}.
$$
The parameter $a$ is Lesson 21's steady state $\beta/\alpha$ at full production, measured in units of the threshold $K$. From here on we drop the tildes, so the model is $\dot x=f(x)$ with
$$
f(x)=P(x)-x,\qquad P(x)=\frac{a\,x^2}{1+x^2}.
$$

A steady state (Lesson 21) is a value $x^*$ with $f(x^*)=0$; here that means $P(x^*)=x^*$, production balancing removal. Graphically, steady states are the crossings of the production curve $y=P(x)$ with the removal line $y=x$. Between crossings, the sign of $f$ gives the direction of motion: where production lies above removal, $x$ increases.

::: {#exm-self-activation}
## Three steady states for $a=3$
Set $a=3$. The equation $3x^2/(1+x^2)=x$ has the root $x=0$. For $x>0$, divide by $x$ and multiply by $1+x^2$ to get $3x=1+x^2$, or $x^2-3x+1=0$, so
$$
x^*\in\Bigl\{0,\ \tfrac{3-\sqrt5}{2},\ \tfrac{3+\sqrt5}{2}\Bigr\}\approx\{0,\ 0.382,\ 2.618\}.
$$
At $x=1$, between the second and third crossings, $f(1)=3/2-1=0.5>0$, so concentration rises toward $2.618$. At $x=0.2$, $f(0.2)=0.12/1.04-0.2\approx-0.085<0$, so concentration falls toward $0$.
:::

A precise test of which steady states attract uses the slope of $f$, extending Lesson 21's deviation argument to a nonlinear rate. Let $f$ be differentiable with $f(x^*)=0$. If $f'(x^*)<0$, small deviations from $x^*$ decay and $x^*$ is *stable*; if $f'(x^*)>0$, small deviations grow and $x^*$ is *unstable*.

::: {.proof}
Sketch. Write $e=x-x^*$ for the deviation. Because $f(x^*)=0$, the tangent-line approximation gives
$$
\dot e=f(x^*+e)\approx f(x^*)+f'(x^*)\,e=f'(x^*)\,e,
\qquad\text{so}\qquad
e(t)\approx e(0)\,e^{f'(x^*)\,t}.
$$
This is Lesson 21's decay equation with $-\alpha$ replaced by $f'(x^*)$. The deviation decays when the exponent is negative and grows when it is positive, as long as $e$ stays small enough for the tangent line to be accurate.
:::

Picture a point just to the right of the crossing at $2.618$. If the graph slopes down through zero, $f(x)$ is negative there, so $x$ moves back to the left. Just to the left of the crossing the rate is positive, pushing $x$ back to the right.

Here $f'(x)=6x/(1+x^2)^2-1$. At $0$ the slope is $-1$; at $0.382$ it is $+0.745$; at $2.618$ it is $-0.745$. The off state and the on state are stable, and the middle crossing is unstable. The unstable state is the threshold. Just below it removal wins, and just above it production wins (@fig-switch-self-activation, panel A).

That unstable crossing is what creates memory. Suppose we add a transient input $s$ that boosts production for a while, changing the ODE to $\dot x=s+P(x)-x$. If $s$ is strong enough, it lifts the production curve above the removal line until the two low crossings disappear, and $x$ starts climbing. Once the input ends, we're back to the original equation, so everything depends on which side of the threshold (about $0.382$) the concentration has reached.

We can test this directly with Lesson 21's Euler method. Start an off cell at $x_0=0$ and apply a pulse of duration $d$ by setting $s_k=1$ when $1\le kh<1+d$ and $s_k=0$ otherwise. Each step adds $h$ times the starting net rate, $x_{k+1}=x_k+h\bigl(s_k+P(x_k)-x_k\bigr)$. Running with $h=0.01$ through $t=8$, we read off the concentration right when the pulse ends at $t=1+d$ to check whether it crossed the threshold, and then watch where it lands.

```{.python .execute}
#| label: code-switch-pulse
#| code-fold: true
#| code-summary: "Simulate the switch with forward Euler"
#| output: false
import numpy as np


def production(x: np.ndarray, a: float = 3.0) -> np.ndarray:
    """Self-activating production a x^2 / (1 + x^2) in scaled units."""
    return a * x ** 2 / (1 + x ** 2)


def pulse_response(duration: float, level: float = 1.0, start: float = 1.0,
                   t_end: float = 8.0, h: float = 0.01) -> np.ndarray:
    """Euler trajectory from x = 0 with input `level` during one pulse."""
    n_steps = int(round(t_end / h))
    x = np.zeros(n_steps + 1)
    for k in range(n_steps):
        in_pulse = start <= k * h < start + duration
        s = level if in_pulse else 0.0
        x[k + 1] = x[k] + h * (s + production(x[k]) - x[k])
    return x


short_pulse = pulse_response(0.25)
long_pulse = pulse_response(0.5)
# Concentration when each pulse ends (step t / h) and at t = 8.
print(f"short: {short_pulse[125]:.3f} -> {short_pulse[-1]:.3f}")
print(f"long:  {long_pulse[150]:.3f} -> {long_pulse[-1]:.3f}")
```

| Pulse length | Concentration at pulse end | Concentration at $t=8$ |
|---:|---:|---:|
| 0.25 | 0.234 | 0.001 |
| 0.50 | 0.480 | 2.512 |

The short pulse ends below the threshold of $0.382$, so the cell drifts back to the off state. The longer pulse takes the cell past the threshold, and the concentration keeps rising toward the on state at $2.618$ after the input has stopped.

```{.python .execute}
#| label: fig-switch-self-activation
#| echo: false
#| fig-width: 6
#| fig-height: 3
#| fig-cap: "The self-activating gene with a = 3. (A) Production 3x^2/(1 + x^2) and removal x; filled and open circles are stable and unstable steady states, and arrows below give the direction of change. (B) Responses to input pulses of level 1 lasting 0.25 or 0.5 (shaded) time units. Only the pulse that carries concentration past the unstable state at 0.382 (dotted) leaves a lasting change."
#| fig-alt: "Left: an S-shaped curve crosses a line at 0, 0.38, and 2.62, with arrows toward 0 and 2.62. Right: a dashed time course rises to 0.23 and decays; a solid one passes a dotted line and climbs to 2.6."
times = np.arange(len(long_pulse)) * 0.01
threshold = (3 - np.sqrt(5)) / 2
fig, axes = plt.subplots(1, 2)
cf.rate_balance(
    axes[0], production, lambda x: x, (0, 3.5),
    fixed_points=[(0.0, True), (threshold, False), ((3 + np.sqrt(5)) / 2, True)],
    xlabel="Concentration, $x$ (scaled)", ylabel="Rate (scaled)",
)
for line in axes[0].lines:
    line.set_clip_on(False)  # keep the markers at x = 0 whole
axes[1].axvspan(1, 1.5, color=cf.LIGHT)
axes[1].plot(times, long_pulse, "-", label="0.5-unit pulse")
axes[1].plot(times, short_pulse, "--", label="0.25-unit pulse")
axes[1].axhline(threshold, color=cf.RULE, linestyle=":", linewidth=1)
axes[1].set(xlabel="Time, $t$ (scaled)", ylabel="Concentration, $x$ (scaled)")
axes[1].legend(loc="upper left", bbox_to_anchor=(0.22, 1.0))
for ax, letter in zip(axes, "AB"):
    ax.set_title(letter, loc="left", fontweight="bold", fontsize=11)
plt.show()
```

## The toggle switch: two repressors in a loop

The toggle switch has no self-activating gene, but two negatives make a positive: if protein 1 rises, protein 2's production falls, and less protein 2 lets protein 1's production rise further. Mutual repression is a positive feedback loop, so we expect the same threshold behavior. Let $u$ and $v$ be the two repressor concentrations, scaled as above, and assume the two genes share the same maximal production, threshold, and Hill coefficient. With the scaled Hill repression function
$$
H(z)=\frac{a}{1+z^n},
$$
the published model of the circuit [@gardner2000], in its symmetric form, is
$$
\dot u=H(v)-u,\qquad \dot v=H(u)-v .
$$ {#eq-toggle}
Each line is Lesson 21's balance with production set by the other protein. A point $(u,v)$ describes both concentrations in one cell, and its motion is a trajectory of that cell's state.

::: {#def-bistable}
## Bistability
A system is *bistable* when, for fixed parameters, it has two stable steady states: each attracts every trajectory that starts close enough to it.
:::

A steady state of @eq-toggle means both concentrations stop changing at once, so $\dot u=\dot v=0$. Setting $\dot u=0$ gives the curve $u=H(v)$ and setting $\dot v=0$ gives $v=H(u)$. The steady states are just where these two *nullclines* cross.

Away from the curves, the signs of $\dot u$ and $\dot v$ tell you which way a trajectory drifts. Pick a point to the right of $u=H(v)$, where $u$ sits above its balance level $H(v)$. Removal of protein 1 beats its production there, so $u$ decreases.

::: {#exm-toggle-steady-states}
## Steady states of the toggle with $a=3$, $n=2$
Steady states satisfy $u(1+v^2)=3$ and $v(1+u^2)=3$. Subtracting the second equation from the first gives $u-v+uv(v-u)=0$, which factors as
$$
(u-v)(1-uv)=0 .
$$
Either the two concentrations are equal or their product is one.

*Equal concentrations.* With $u=v=s$, the condition is $s+s^3=3$. The left side increases with $s$, so there is exactly one root. At $1.2$ we get $2.928$ and at $1.22$ we get about $3.036$. So the root is between the two, at $s\approx1.213$.

*Product one.* With $v=1/u$, the first equation becomes $u+1/u=3$, so $u+v=3$ and $uv=1$. We can make a quadratic with roots $u$ and $v$ since we know their sum and product.
$$
\begin{aligned}
(w-u)(w-v)&=w^2-(u+v)w+uv\\
&=w^2-3w+1.
\end{aligned}
$$
Set this equal to zero and use the quadratic formula to get
$$
(u,v)=\Bigl(\tfrac{3+\sqrt5}{2},\tfrac{3-\sqrt5}{2}\Bigr)\approx(2.618,0.382)
$$
and its mirror image $(0.382,2.618)$. In the first, protein 1 is high and holds protein 2 low; in the second, the roles are reversed.
:::

### What does the Jacobian tell us?

Which of these three steady states will the cell return to if we perturb it slightly? In one variable we checked the slope. Here each of the two rates can change when we vary either $u$ or $v$, so we need four slopes.

For instance, in $\dot u=H(v)-u$, hold $v$ fixed and vary $u$. The slope is $-1$. Hold $u$ fixed and vary $v$ instead and we get $H'(v)$. These are *partial derivatives*. Evaluated at $(u^*,v^*)$, they give the first row of the *Jacobian* $J$. In $\dot v=H(u)-v$ the roles reverse, so the second row is $H'(u^*),-1$.
$$
J=\begin{pmatrix}\partial\dot u/\partial u & \partial\dot u/\partial v\\ \partial\dot v/\partial u & \partial\dot v/\partial v\end{pmatrix}
=\begin{pmatrix}-1 & H'(v^*)\\ H'(u^*) & -1\end{pmatrix}.
$$
Say we change the concentrations by $e_1=u-u^*$ and $e_2=v-v^*$. At the steady state both rates were zero. For a small change we use the same approximation as for a tangent line, slope times change. In the first equation we get a contribution from each protein,
$$
\dot u\approx -e_1+H'(v^*)e_2.
$$
That's the first row of $J$ times the column $\mathbf e=(e_1,e_2)^\top$. The second row gives $\dot v$. Since the steady state is constant, $\dot e_1=\dot u$ and $\dot e_2=\dot v$, so together we have $\dot{\mathbf e}\approx J\mathbf e$.

Try it at the symmetric state $u^*=v^*=s\approx1.213$. Here $H(z)=3/(1+z^2)$, so $H'(s)=-6s/(1+s^2)^2\approx-1.191$. Suppose we raise protein 1 by $0.01$ and lower protein 2 by $0.01$. What happens next?
$$
\begin{pmatrix}\dot u\\\dot v\end{pmatrix}
\approx
\begin{pmatrix}-1&-1.191\\-1.191&-1\end{pmatrix}
\begin{pmatrix}0.01\\-0.01\end{pmatrix}
=
\begin{pmatrix}0.00191\\-0.00191\end{pmatrix}.
$$
Check the first row. We remove an extra $0.01$ of protein 1 per unit time, but we produce about $1.191(0.01)=0.01191$ extra. So protein 1 keeps increasing while protein 2 keeps decreasing. The small difference we put in is growing! A little less protein 2 relieves enough repression of protein 1 to more than offset its extra removal.

### Which deviations grow?

Notice that the rates we just calculated are $0.191$ times the deviation we started with. That's why eigenvectors come up here. An *eigenvector* $\mathbf w$ is a nonzero direction that $J$ just scales, $J\mathbf w=\lambda\mathbf w$. We call the scale factor $\lambda$ the *eigenvalue*.

Try $\mathbf e(t)=c(t)\mathbf w$ in the linearized system. Then
$$
\dot c\,\mathbf w=J(c\,\mathbf w)=c\lambda\,\mathbf w,
\qquad\text{so}\qquad \dot c=\lambda c.
$$
We've already solved this equation in Lesson 21, with $-\alpha$ in place of $\lambda$. We get $c(t)=c(0)e^{\lambda t}$.

Here we can write any small deviation as a combination of two eigenvectors. If both eigenvalues are negative, both parts decay. A positive eigenvalue gives a direction in which deviations grow. With one positive and one negative eigenvalue we have a *saddle*. We approach it along one direction and move away along the other.

To find the eigenvalues, rewrite $J\mathbf w=\lambda\mathbf w$ as $(J-\lambda I)\mathbf w=0$, where $I$ is the identity matrix. For this to have a nonzero solution the matrix must have determinant zero. Taking the product down the main diagonal minus the product along the other diagonal gives
$$
\det(J-\lambda I)=(-1-\lambda)^2-H'(u^*)H'(v^*)=0,
\qquad\text{so}\qquad
\lambda=-1\pm\sqrt{H'(u^*)\,H'(v^*)} .
$$
Both slopes of the repression function are negative, so the product under the root is positive and the eigenvalues are real. With $H'(z)=-2az/(1+z^2)^2$ and $a=3$, we can check all three states.

*High $u$.* Substitute $v^*\approx0.382$ and $u^*\approx2.618$ to get
$$
\begin{aligned}
H'(v^*)&\approx\frac{-6(0.382)}{1.146^2}\approx-1.745,\\
H'(u^*)&\approx\frac{-6(2.618)}{7.854^2}\approx-0.255.
\end{aligned}
$$
Their product is about $0.444\approx 0.667^2$, so the eigenvalues are about $-0.333$ and $-1.667$. Both are negative. This state is stable, and swapping the proteins gives the same two eigenvalues.

*Equal concentrations.* Here $H'(s)\approx-1.191$, so we get $-1+1.191=0.191$ and $-1-1.191=-2.191$. The state is a saddle.

At the saddle both off-diagonal entries equal $H'(s)$, so
$$
J\begin{pmatrix}1\\-1\end{pmatrix}=\bigl(-1-H'(s)\bigr)\begin{pmatrix}1\\-1\end{pmatrix},
\qquad
J\begin{pmatrix}1\\1\end{pmatrix}=\bigl(-1+H'(s)\bigr)\begin{pmatrix}1\\1\end{pmatrix}.
$$
The first direction, $(1,-1)$, is the one we tried. Its eigenvalue is about $0.191$, so a small difference grows. If we had increased both proteins equally, we'd have seen the deviation decay along the diagonal. A cell on the diagonal stays there, because $u=v$ gives $\dot u=\dot v$ by symmetry.

The equations are smooth and give a unique trajectory through each point. Two trajectories therefore can’t cross, so no cell can move from one side of the diagonal to the other. A cell that starts with more protein 1 therefore ends in the high-$u$ state, and one that starts with more protein 2 ends in the high-$v$ state (@fig-switch-toggle-phase-plane, panel A).

For each starting pair $(u_0,v_0)$ in the figure, Euler evaluates both net rates at the current pair $(u_k,v_k)$. It adds $h[H(v_k)-u_k]$ to $u_k$ and $h[H(u_k)-v_k]$ to $v_k$ together, recording both coordinates for 3,000 steps with $h=0.01$.

```{.python .execute}
#| label: code-switch-toggle-trajectory
#| code-fold: true
#| code-summary: "Simulate toggle trajectories with forward Euler"
def simulate_toggle(start: tuple[float, float], a: float, n: float,
                    h: float = 0.01, n_steps: int = 3000) -> np.ndarray:
    """Euler trajectory of the symmetric toggle from one starting pair."""
    path = np.zeros((n_steps + 1, 2))
    path[0] = start
    for k in range(n_steps):
        u, v = path[k]
        rates = np.array([a / (1 + v ** n) - u, a / (1 + u ** n) - v])
        path[k + 1] = path[k] + h * rates
    return path


starts = [(2.0, 0.4), (0.4, 2.0), (0.2, 0.5), (2.9, 2.4)]
toggle_paths = {n: [simulate_toggle(start, 3, n) for start in starts] for n in (2, 1)}
```

```{.python .execute}
#| label: fig-switch-toggle-phase-plane
#| echo: false
#| fig-width: 6
#| fig-height: 3.3
#| fig-cap: "Phase planes of the symmetric toggle with a = 3, for n = 2 (A) and n = 1 (B), with nullclines, stable (filled) and unstable (open) steady states, and trajectories from four shared starts. With n = 2 each start reaches the stable state on its side of the diagonal; the nullclines nearly touch because a = 3 is just above the threshold a = 2. With n = 1 every start reaches the single steady state."
#| fig-alt: "Two plots of v against u. Left: two labeled curves meet at filled points near (2.62, 0.38) and (0.38, 2.62) and an open point near (1.21, 1.21); trajectories split between the filled points. Right: the curves meet once, near (1.30, 1.30), where all trajectories end."
high, low = (3 + np.sqrt(5)) / 2, (3 - np.sqrt(5)) / 2
s = 1.2134116627622127  # root of s + s^3 = 3 when n = 2
s_one = (-1 + np.sqrt(13)) / 2  # root of s + s^2 = 3 when n = 1
panels = [(2, [(high, low, True), (low, high, True), (s, s, False)]),
          (1, [(s_one, s_one, True)])]
fig, axes = plt.subplots(1, 2)
for ax, (n, fixed_points), letter in zip(axes, panels, "AB"):
    cf.phase_plane(
        ax,
        lambda u, v, n=n: 3 / (1 + v ** n) - u,
        lambda u, v, n=n: 3 / (1 + u ** n) - v,
        xlim=(0, 3), ylim=(0, 3), fixed_points=fixed_points,
        trajectories=toggle_paths[n],
        labels=("$u$ (scaled)", "$v$ (scaled)"),
    )
    ax.set_aspect("equal")
    ax.set_title(f"{letter}   $n={n}$", loc="left", fontsize=11)
pointer = dict(arrowstyle="-", color=cf.INK, lw=0.6)
axes[0].annotate(r"$\dot v=0$", xy=(0.75, 1.92), xytext=(1.1, 2.4),
                 fontsize=9, arrowprops=pointer)
axes[0].annotate(r"$\dot u=0$", xy=(0.34, 2.88), xytext=(0.65, 2.78),
                 fontsize=9, arrowprops=pointer)
plt.show()
```

With $u$ as LacI and $v$ as the λ repressor, an IPTG pulse lets $v$ rise until the state crosses the diagonal; after washout the cell keeps flowing to the green high-$v$ state, which is the persistence in the middle histogram of @fig-switch-flow-histograms.

## When is the toggle bistable?

Keep $a=3$ but change $n$ to 1. The two genes still repress one another, yet the nullclines cross just once (@fig-switch-toggle-phase-plane, panel B). We've lost the switch.

What do we need to get it back? For the two cases below, the switch appears exactly when the symmetric steady state becomes a saddle. That happens when the slope of the repression function there has magnitude greater than one.

::: {#thm-toggle-bistability}
## Cooperativity is needed for the symmetric toggle
Consider @eq-toggle with $a>0$.

1. If $n=1$, there is exactly one steady state, $(s,s)$, and it is stable.
2. If $n=2$, the system is bistable exactly when $a>2$. Then the stable states are $\bigl((a\pm\sqrt{a^2-4})/2,\,(a\mp\sqrt{a^2-4})/2\bigr)$, with eigenvalues $-1\pm2/a$, and $(s,s)$ is a saddle.
:::

A symmetric state satisfies $s(1+s^n)=a$, so $a/(1+s^n)=s$ and
$$
|H'(s)|=\frac{a\,n\,s^{n-1}}{(1+s^n)^2}=\frac{n\,s^n}{1+s^n}<n.
$$
At this state the eigenvalues are $-1\pm|H'(s)|$. To get a saddle we need one positive eigenvalue, so we need $|H'(s)|>1$. That rules out $n=1$.

:::: {.callout-note collapse="true" title="Going deeper: proof of the bistability condition"}

For $n=1$, the steady-state equations are $u(1+v)=a$ and $v(1+u)=a$. Subtracting gives $u-v=0$, so every steady state is symmetric, and $s+s^2=a$ has one positive root. There $|H'(s)|<1$, so both eigenvalues are negative.

For $n=2$, the subtraction in @exm-toggle-steady-states works for any $a$: asymmetric states satisfy $uv=1$ and $u+v=a$, so $u$ and $v$ are the roots of $w^2-aw+1=0$. These are real and distinct exactly when $a^2>4$, that is $a>2$. At such a state, $1+v^2=a/u$ and $1+u^2=a/v$, so
$$
H'(u)H'(v)=\frac{4a^2uv}{(1+u^2)^2(1+v^2)^2}=\frac{4a^2uv\cdot u^2v^2}{a^4}=\frac{4}{a^2},
$$
using $uv=1$. The eigenvalues $-1\pm2/a$ are negative when $a>2$. At the symmetric state, because $s+s^3$ increases with $s$,
$$
|H'(s)|=\frac{2s^2}{1+s^2}>1\iff s>1\iff a=s+s^3>2 .
$$
For $a\le2$, the symmetric state is the only steady state, and it is stable for $a<2$.
::::

So we need cooperativity. With $n=1$, even turning up production can't make the slope steep enough. With $n=2$ we need
$$
a=\frac{\beta}{\alpha K}>2
\quad\Longleftrightarrow\quad
\frac{\beta}{\alpha}>2K.
$$
At full production each gene has to be able to build up more than twice the concentration needed to cut its partner's production in half.

## What the switch model explains, and what it leaves out

The model accounts qualitatively for the first two histograms. What about the two groups near threshold? In @eq-toggle, cells with the same starting point follow the same trajectory, so the model alone would put a whole culture on one side of the boundary. The original study attributed the two populations to fluctuations in gene expression that scatter cells near the threshold [@gardner2000].

Mutually repressing transcription factors, such as PU.1 and GATA1 in blood progenitor cells, have been modeled with circuits of this kind as an account of how a cell-fate decision is held in place [@bhattacharya2011].

Take a cell just above the diagonal in @fig-switch-toggle-phase-plane. A small fluctuation in protein concentration could carry it across and change which steady state it reaches. A measurement error could put the *dot* on the other side of the diagonal without changing anything in the cell.

## Exercises

::: {#exr-switch-toggle-a10}
For the symmetric toggle with $n=2$ and $a=10$, show that $(2,2)$ is a steady state, compute its eigenvalues, and find the two asymmetric steady states exactly.
:::

::: {#exr-switch-hysteresis}
For the self-activating gene with $a=3$ and constant input $s\ge0$, $\dot x=s+3x^2/(1+x^2)-x$, find numerically the largest $s$ at which a low steady state exists. Explain why raising $s$ above this value and then returning it to zero leaves the cell on.
:::

::: {#exr-switch-unbalanced}
Plot the nullclines of the unbalanced toggle $\dot u=3/(1+v^2)-u$, $\dot v=2/(1+u^2)-v$ and simulate it from the starting points of @fig-switch-toggle-phase-plane. How many steady states are there, and what does this say about repressors of unequal strength?
:::

::: {#exr-switch-memory-test}
A culture shows a bright and a dim population. Describe a perturbation and a sequence of measurements that could distinguish a persistent switch from a slow return to a single steady state.
:::

::: {#refs}
**References**
:::
