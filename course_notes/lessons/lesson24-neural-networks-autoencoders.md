---
published: true
title: "Neural Networks and Autoencoders"
subtitle: "Lesson 24 · 2027-04-21 · Week 15"
nocite: |
  @hampton, @holmeshuber2019, @baldi1989
---

## Core question

How can a flexible model learn, from examples, patterns in cells and sequences that are too complicated to write down by hand?

```{.python .execute}
#| label: setup
#| echo: false
import sys

import matplotlib.pyplot as plt

sys.path.insert(0, "../style")
import coursefigs as cf

cf.use_style()
```

## Sorted cells and a rule to learn

T cells mature in the thymus, and flow cytometry can follow them there. Fluorescent stains for two surface proteins, CD4 and CD8, give one intensity per marker for each cell, as for the blood cells of Lesson 19. The most immature thymus cells carry neither marker, cells of intermediate maturity carry both, and the most mature carry exactly one [@tan2011].

@fig-network-thymus-cells shows such a sample with simulated values, one record per cell. Suppose we used an extra stain on these 400 cells to tell us which ones were mature. For the next cell, can we get by with just the CD4 and CD8 measurements? Here is one simulated record from each of the four groups.

| CD4 intensity | CD8 intensity | Mature (1 = yes) |
|---:|---:|---:|
| 1.41 | 0.85 | 0 |
| 3.74 | 3.73 | 0 |
| 4.31 | 0.92 | 1 |
| 0.42 | 3.94 | 1 |

```{.python .execute}
#| label: code-network-thymus-cells
#| code-fold: true
#| code-summary: "Simulate CD4 and CD8 readings with maturity labels"
#| output: false
import numpy as np


def thymus_cells(n_each: int, spread: float,
                 seed: int) -> tuple[np.ndarray, np.ndarray]:
    """Simulated (CD4, CD8) intensities; label 1 marks cells with exactly one marker."""
    rng = np.random.default_rng(seed)
    # neither marker, both markers, CD4 only, CD8 only
    centers = np.array([[0.8, 0.7], [4.0, 3.9], [4.0, 0.8], [0.9, 3.8]])
    clouds = []
    for center in centers:
        clouds.append(center + spread * rng.standard_normal((n_each, 2)))
    return np.vstack(clouds), np.repeat([0.0, 0.0, 1.0, 1.0], n_each)


cells, mature = thymus_cells(100, 0.45, seed=24)
print("CD4, CD8, mature:")
for i in [0, 100, 200, 300]:
    print(f"{cells[i, 0]:5.2f} {cells[i, 1]:5.2f}   {int(mature[i])}")
```

```{.python .execute}
#| label: fig-network-thymus-cells
#| echo: false
#| fig-width: 4.6
#| fig-height: 4
#| fig-cap: "Simulated CD4 and CD8 intensities for 400 thymus cells. The simulation labels a cell mature when it carries exactly one marker, and draws 100 cells of each kind, although in a mouse thymus most cells carry both [@tan2011]. No straight line separates the mature cells from the rest."
#| fig-alt: "A scatter plot of CD8 against CD4 intensity with four round clouds at the corners of a square. The lower-left cloud, labeled neither, and the upper-right cloud, labeled both, share one color and marker. The lower-right cloud, labeled CD4 only, and the upper-left cloud, labeled CD8 only, share another."
fig, ax = plt.subplots()
cf.class_scatter(ax, cells, mature, names=["immature", "mature"])
for (x, y), text in [((0.8, -0.75), "neither"), ((4.0, 5.3), "both"),
                     ((4.0, -0.75), "CD4 only"), ((0.9, 5.3), "CD8 only")]:
    ax.text(x, y, text, ha="center", fontsize=9, color=cf.RULE)
ax.set(xlabel="CD4 intensity (asinh scale)", ylabel="CD8 intensity (asinh scale)",
       ylim=(-1.1, 5.9))
ax.set_aspect("equal")
ax.legend(loc="center")
plt.show()
```

Try drawing a straight line in @fig-network-thymus-cells with all the mature cells on one side. If you manage to separate one group of mature cells from the immature ones, what happens to the other group?

We need a more flexible rule. When we grouped blood cells by CD4 and CD8, we didn't have labels. Here we have 400 *examples* for which we already know the answer, so we can use them to fit a statistical model. Some of its parameters will even let us change coordinates so we can separate the groups with a line in the new coordinates.

::: {#def-loss-minimization}
## Fitting a function to examples
**Input:** examples $(x_1,c_1),\ldots,(x_n,c_n)$, where the row $x_i\in\mathbb R^p$ holds $p$ measured features and $c_i$ is a known target; a function $f_\theta$ with adjustable parameters $\theta$; a *loss* $\mathcal L(\theta)\ge0$ that is small when the outputs $f_\theta(x_i)$ agree with the targets; and further examples kept aside for evaluation.

**Output:** parameters with small loss, and the loss on the examples kept aside.

**Assumption:** new examples arise in the same way as the given ones.
:::

How can we check whether we're learning a sensible rule? Let's first try fitting a score for DNA windows. We can generate the windows from two known Markov chains, so we can also work out the score by hand.

## Gradient descent

Suppose our first guess for the DNA scores gives a large loss. Which scores should we raise and which should we lower? We faced much the same problem in Lesson 20 when we had to decide which way to move each cell in the picture. Here's why we moved against the gradient.

The *partial derivative* $\partial\mathcal L/\partial\theta_j$ is the ordinary derivative with respect to $\theta_j$ while the other parameters are held fixed, and the *gradient* $\nabla\mathcal L(\theta)$ is the list of partial derivatives. For small changes $\Delta\theta_j$ in all the parameters at once, each contributes its slope times its change, as a tangent line does for one variable:
$$
\mathcal L(\theta+\Delta\theta)\approx\mathcal L(\theta)+\sum_j\frac{\partial\mathcal L}{\partial\theta_j}\,\Delta\theta_j .
$$
Suppose increasing $\theta_j$ makes the loss go up. We'd like to decrease $\theta_j$. If the slope is negative we'd like to do the reverse. We can do both with one rule. Pick a small *step size* $\eta>0$ and take $\Delta\theta_j=-\eta\,\partial\mathcal L/\partial\theta_j$. Substituting into the sum gives
$$
\sum_j\frac{\partial\mathcal L}{\partial\theta_j}\Delta\theta_j
=-\eta\sum_j\left(\frac{\partial\mathcal L}{\partial\theta_j}\right)^2.
$$
Every square is nonnegative. Unless all the slopes are zero, a sufficiently small step lowers the loss.

::: {.algorithm}
**Algorithm: gradient descent.**

**Input:** a function that evaluates the gradient of $\mathcal L$, starting parameters $\theta_{\mathrm{init}}$, a step size $\eta>0$, a number of steps $N$, and optionally a function of $\theta$ to record, such as the loss.

**Output:** the parameters $\theta$ after $N$ steps and the values recorded before each update if recording was enabled.

1. $\theta\leftarrow\theta_{\mathrm{init}}$. `// set starting parameters`{.algorithm-comment}
2. Initialize the list of recorded values $H\leftarrow[]$. `// start the history`{.algorithm-comment}
3. `For` step $k=0,\ldots,N-1$:
   a. `If` a recording function is supplied, evaluate it at $\theta$ and append its value to $H$. `// save value now`{.algorithm-comment}
   b. $g\leftarrow\nabla\mathcal L(\theta)$. `// slope for each parameter`{.algorithm-comment}
   c. $\theta\leftarrow\theta-\eta g$. `// step against the gradient`{.algorithm-comment}
4. `Return` the updated parameters $\theta$ and the list $H$. `// report fit and history`{.algorithm-comment}
:::

```{.python .execute}
#| label: code-network-descent
from collections.abc import Callable


def gradient_descent(theta: dict, gradient: Callable[[dict], dict], eta: float,
                     n_steps: int, record: Callable[[dict], object] | None = None
                     ) -> tuple[dict, list]:
    """Repeat theta <- theta - eta * gradient(theta); record before each step."""
    history = []
    for _ in range(n_steps):
        if record is not None:
            history.append(record(theta))
        slope = gradient(theta)
        updated = {}
        for name in theta:
            updated[name] = theta[name] - eta * slope[name]
        theta = updated
    return theta, history
```

These few lines fit every model in this lesson. Only the function that computes the gradient changes.

## Logistic regression: a score fitted to labels

In Lesson 9 we scored a 20-base DNA window by adding one number for each adjacent pair of bases. The two Markov chains told us which numbers to add. Suppose all we know now is which windows came from CpG islands (regions rich in CG pairs) and which came from the background. Can we learn those numbers?

Collect the 16 pair counts in a row $x$. These are our *features*. The label is $c=1$ for an island and $c=0$ for background. If we put one weight per pair in a column $w$, then $xw$ adds up the weights, counting each pair as often as it occurs. Add a constant $b$ and turn the score into a probability. This is *logistic regression*,
$$
f_\theta(x)=\sigma(xw+b),\qquad \sigma(u)=\frac{1}{1+e^{-u}},\qquad \theta=(w,b).
$$
The *logistic function* $\sigma$ takes values between 0 and 1. We'll use its output as our estimated probability of an island. Why this particular function? Write $u=xw+b$ and compute the *odds* of an island,
$$
\frac{\sigma(u)}{1-\sigma(u)}
=\frac{1/(1+e^{-u})}{e^{-u}/(1+e^{-u})}=e^u.
$$
Taking the natural log gets us right back to the score,
$$
\ln\frac{f_\theta(x)}{1-f_\theta(x)}=xw+b .
$$
The score $xw+b$ is the log-odds, and each weight is the log-odds added by one more pair of its kind. The logarithm is natural, so the unit is the *nat*, which is $1/\ln2\approx1.44$ bits.

A loss should be small when the model gives high probability to the observed labels. A window labeled 1 gets probability $f_\theta(x_i)$ and a window labeled 0 gets $1-f_\theta(x_i)$. Both cases can be written at once,
$$
P(c_i\mid x_i)=f_\theta(x_i)^{c_i}\,\bigl(1-f_\theta(x_i)\bigr)^{1-c_i},
$$
because an exponent of zero turns the factor that does not apply into 1. For independent windows the probability of all the labels is the product of these factors. Its logarithm is a sum, and dividing by $-n$ gives a loss to minimize:
$$
\mathcal L(\theta)=-\frac1n\sum_{i=1}^n\Bigl[c_i\ln f_\theta(x_i)+(1-c_i)\ln\bigl(1-f_\theta(x_i)\bigr)\Bigr].
$$
Minimizing this *log loss* is maximum likelihood for the labels. Answering $1/2$ for every window gives a loss of $\ln2\approx0.693$, whatever the labels are.

For the gradient, write $u=xw+b$ for one window's score and $\mathcal L_i$ for its term of the loss. The quotient rule gives
$$
\sigma'(u)=\frac{e^{-u}}{(1+e^{-u})^2}=\sigma(u)\bigl(1-\sigma(u)\bigr),
$$
so
$$
\frac{d\mathcal L_i}{du}=-c\,\frac{\sigma'(u)}{\sigma(u)}+(1-c)\,\frac{\sigma'(u)}{1-\sigma(u)}
=-c\,\bigl(1-\sigma(u)\bigr)+(1-c)\,\sigma(u)=\sigma(u)-c .
$$
The slope of a window's loss in its own score is its *error*, the output minus the label. The score changes by $x_j$ per unit of $w_j$ and by 1 per unit of $b$, so averaging over windows,
$$
\frac{\partial\mathcal L}{\partial w_j}=\frac1n\sum_{i=1}^n\bigl(f_\theta(x_i)-c_i\bigr)\,x_{ij},
\qquad
\frac{\partial\mathcal L}{\partial b}=\frac1n\sum_{i=1}^n\bigl(f_\theta(x_i)-c_i\bigr).
$$ {#eq-network-logistic-gradient}
A background window scored too high therefore pushes down the weights of the pairs it contains.

::: {#exm-descent-four-windows}
## One step on four windows
Use one feature, the number of CG pairs. Four windows have 0, 1, 2, and 4 CG pairs and the labels 0, 1, 0, 1, mixed so that no threshold separates them and the best weight is finite. At $w=b=0$ every output is $\sigma(0)=1/2$, the loss is $\ln2=0.693$, and the errors are $\tfrac12,-\tfrac12,\tfrac12,-\tfrac12$, so
$$
\frac{\partial\mathcal L}{\partial w}=\frac14\Bigl[\tfrac12(0)-\tfrac12(1)+\tfrac12(2)-\tfrac12(4)\Bigr]=-0.375,
\qquad
\frac{\partial\mathcal L}{\partial b}=\frac14\Bigl[\tfrac12-\tfrac12+\tfrac12-\tfrac12\Bigr]=0 .
$$
With $\eta=1$ the step gives $w=0.375$ and $b=0$. The outputs become $0.500$, $0.593$, $0.679$, and $0.818$, and the loss falls to $0.639$.
:::

```{.python .execute}
#| label: code-network-logistic
#| code-fold: true
#| code-summary: "Fit logistic regression to four CpG windows"
#| output: false
def sigmoid(u: np.ndarray) -> np.ndarray:
    """Logistic function 1 / (1 + exp(-u))."""
    return 1 / (1 + np.exp(-u))


def log_loss(f: np.ndarray, c: np.ndarray) -> float:
    """Average of -log(probability given to the true label)."""
    f = np.clip(f, 1e-12, 1 - 1e-12)  # keeps the logarithms finite
    return float(-np.mean(c * np.log(f) + (1 - c) * np.log(1 - f)))


def logistic_output(theta: dict, X: np.ndarray) -> np.ndarray:
    """f(x) = sigmoid(x w + b) for every row of X."""
    return sigmoid(X @ theta["w"] + theta["b"])


def logistic_gradient(theta: dict, X: np.ndarray, c: np.ndarray) -> dict:
    """Partial derivatives of the log loss: error times input, averaged."""
    error = logistic_output(theta, X) - c
    return {"w": X.T @ error / len(c), "b": float(np.mean(error))}


cg_counts = np.array([[0.0], [1.0], [2.0], [4.0]])  # one row per window
is_island = np.array([0.0, 1.0, 0.0, 1.0])
start = {"w": np.zeros(1), "b": 0.0}


def four_gradient(theta: dict) -> dict:
    return logistic_gradient(theta, cg_counts, is_island)


def four_loss(theta: dict) -> float:
    return log_loss(logistic_output(theta, cg_counts), is_island)


for n_steps in [1, 500]:
    theta, _ = gradient_descent(start, four_gradient, eta=1.0, n_steps=n_steps)
    print(f"{n_steps} steps: w = {theta['w'][0]:.3f}, b = {theta['b']:.3f}, "
          f"loss = {four_loss(theta):.3f}")
four_fit = theta
```

After 500 steps the fit settles at $w=0.842$ and $b=-1.414$ with loss $0.552$, so each additional CG pair multiplies the odds of an island by $e^{0.842}\approx2.3$ (@fig-network-descent, panel A).

```{.python .execute}
#| label: code-network-descent-paths
#| code-fold: true
#| code-summary: "Compare gradient descent at three step sizes"
def four_surface(w: np.ndarray, b: np.ndarray) -> np.ndarray:
    """Log loss of the four windows on a grid of (w, b) values."""
    total = np.zeros_like(w, dtype=float)
    for count, label in zip(cg_counts[:, 0], is_island):
        f = sigmoid(w * count + b)
        total -= label * np.log(f) + (1 - label) * np.log(1 - f)
    return total / len(is_island)


def weight_and_constant(theta: dict) -> tuple[float, float]:
    return theta["w"][0], theta["b"]


def descent_path(eta: float, n_steps: int) -> np.ndarray:
    """The (w, b) pairs visited by gradient descent from the origin."""
    _, visited = gradient_descent(start, four_gradient, eta, n_steps,
                                  record=weight_and_constant)
    return np.array(visited)



trajectory = descent_path(1.0, 80)
loss_by_step_size = {}
for eta in (0.1, 1.0, 3.0):
    visited = descent_path(eta, 41)
    loss_by_step_size[eta] = four_surface(visited[:, 0], visited[:, 1])
```

```{.python .execute}
#| label: fig-network-descent
#| echo: false
#| fig-width: 6
#| fig-height: 3.1
#| fig-cap: "Gradient descent on the four windows of the worked example. (A) Contours of the loss, with the path from w = b = 0 (square) to the minimum (red) at step size 1. (B) Loss against step for three step sizes. At 0.1 progress is slow, at 1 the fit converges, and at 3 the loss oscillates across the 40 steps shown."
#| fig-alt: "Left: nested oval contours tilted downward to the right, with a dotted path curving from a square at the origin to a red point near w = 0.84, b = -1.41. Right: three curves of loss against step from 0 to 40; one declines slowly from 0.69 to 0.60, one drops smoothly to 0.55, and one jumps to 1.2 and then alternates between about 0.60 and 0.68."
fig, axes = plt.subplots(1, 2)
cf.loss_landscape(
    axes[0], four_surface, (-0.4, 1.6), (-2.6, 0.8),
    paths=[trajectory], path_colors=[cf.SERIES[1]],
    minimum=(four_fit["w"][0], four_fit["b"]),
    labels=("Weight $w$", "Constant $b$"),
)
for (eta, style), color in zip([(0.1, "o-"), (1.0, "s-"), (3.0, "^-")], cf.SERIES):
    axes[1].plot(loss_by_step_size[eta], style, color=color,
                 linewidth=1.0, markevery=2, label=f"$\\eta={eta:g}$")
axes[1].set(xlabel="Step", ylabel="Loss")
axes[1].legend()
for ax, letter in zip(axes, "AB"):
    ax.set_title(letter, loc="left", fontweight="bold", fontsize=11)
plt.show()
```

### Step size and mini-batches

You still have to pick the step size $\eta$, and panel B shows what happens as we turn it up. At $\eta=0.1$, the loss is still far from its minimum after 40 steps. At $\eta=1$, it's nearly there. At $\eta=3$, each update jumps across the valley so the loss never settles.

There’s a reason we saw the same overshoot in Lesson 21. Gradient descent is the forward Euler method applied to $\dot\theta=-\nabla\mathcal L(\theta)$ with $\eta$ playing the role of the time step (@exr-network-step-size). In practice, you try a few values and watch the loss.

With millions of examples, computing every error at every step is costly. *Stochastic gradient descent* estimates the gradient from a small random *mini-batch* $B$ of the examples,
$$
\frac{\partial\mathcal L}{\partial w_j}\approx\frac1{|B|}\sum_{i\in B}\bigl(f_\theta(x_i)-c_i\bigr)\,x_{ij}.
$$
At each step, draw a fresh batch of example indices, average their gradient contributions at the current parameters, and use that estimate in the update. A uniformly drawn batch gives the full gradient on average, although a single step can raise the full loss. The large models at the end of this lesson are fitted this way.

### Sixteen weights and Lesson 9's table

In our four windows we counted just CG pairs. What if we fit a weight for each of the 16 possible pairs? In Lesson 9 we calculated those scores from the two chains' transition probabilities. Here we give the algorithm just 2,000 windows labeled island or background. It learns almost the same scores when we measure each one relative to CC.

:::: {.callout-note collapse="true" title="Going deeper: checking all 16 weights"}

Now fit all 16 weights to 1,000 island and 1,000 background windows simulated from Lesson 9's two chains. Both chains choose the first base uniformly and the classes are equally common, so the log-odds of an island is the sum of that lesson's pair scores, the logarithm of each island transition probability over the background one.

Every window has 19 pairs, so adding a number to all 16 weights and subtracting 19 times it from the constant changes no score. Only differences between weights can be learned, and we measure both tables from their CC entry.

```{.python .execute}
#| label: code-network-windows
#| code-fold: true
#| code-summary: "Simulate windows from Lesson 9's chains and fit 16 weights"
#| output: false
island_chain = np.array([[0.2, 0.3, 0.3, 0.2], [0.1, 0.3, 0.5, 0.1],
                         [0.2, 0.3, 0.3, 0.2], [0.2, 0.3, 0.3, 0.2]])
background_chain = np.array([[0.3, 0.2, 0.2, 0.3], [0.3, 0.3, 0.1, 0.3],
                             [0.3, 0.2, 0.2, 0.3], [0.3, 0.2, 0.2, 0.3]])


def pair_count_row(chain: np.ndarray, width: int,
                   rng: np.random.Generator) -> np.ndarray:
    """Simulate one window from a Markov chain and return its 16 pair counts."""
    counts = np.zeros((4, 4))  # rows: first base A, C, G, T; columns: second base
    previous = rng.integers(4)
    for _ in range(width - 1):
        current = rng.choice(4, p=chain[previous])
        counts[previous, current] += 1
        previous = current
    return counts.ravel()


rng = np.random.default_rng(24)
island_rows = [pair_count_row(island_chain, 20, rng) for _ in range(1000)]
background_rows = [pair_count_row(background_chain, 20, rng) for _ in range(1000)]
pair_counts = np.array(island_rows + background_rows)
window_label = np.repeat([1.0, 0.0], 1000)
batch_rng = np.random.default_rng(24)


def window_gradient(theta: dict) -> dict:
    return logistic_gradient(theta, pair_counts, window_label)


def batch_gradient(theta: dict) -> dict:
    """The same gradient, estimated from 50 randomly chosen windows."""
    chosen = batch_rng.choice(len(window_label), size=50, replace=False)
    return logistic_gradient(theta, pair_counts[chosen], window_label[chosen])


def window_loss(theta: dict) -> float:
    return log_loss(logistic_output(theta, pair_counts), window_label)


zeros = {"w": np.zeros(16), "b": 0.0}
full_fit, _ = gradient_descent(zeros, window_gradient, eta=0.5, n_steps=4000)
batch_fit, _ = gradient_descent(zeros, batch_gradient, eta=0.05, n_steps=4000)
# Every window has 19 pairs, so adding one number to all 16 weights and taking
# 19 times it from the constant changes no score. Compare weights relative to CC.
lesson9_table = np.log(island_chain / background_chain)
lesson9_table = lesson9_table - lesson9_table[1, 1]
fitted_table = full_fit["w"].reshape(4, 4)
fitted_table = fitted_table - fitted_table[1, 1]
print(f"loss: full gradient {window_loss(full_fit):.3f}, "
      f"mini-batches of 50 {window_loss(batch_fit):.3f}")
print(f"CG relative to CC: fitted {fitted_table[1, 2]:.2f} nats, "
      f"from the chains {lesson9_table[1, 2]:.2f} nats "
      f"({lesson9_table[1, 2] / np.log(2):.2f} bits)")
print(f"largest difference between the two tables: "
      f"{np.max(np.abs(fitted_table - lesson9_table)):.2f} nats")
```

```{.python .execute}
#| label: fig-network-weight-table
#| echo: false
#| fig-width: 6
#| fig-height: 2.9
#| fig-cap: "Weights fitted to 2,000 simulated windows (A) and the pair scores derived from the two chains in Lesson 9 (B), each measured from its CC entry, in nats; rows give the first base of a pair and columns the second. The fit saw only labeled windows and recovers the derived contrasts up to sampling error."
#| fig-alt: "Two four-by-four heat maps with rows and columns labeled A, C, G, T and a shared red-blue color scale centered at zero. Both show red cells in the C and G columns, blue cells in the A and T columns, and the darkest red cell in row C, column G. The left map's values vary slightly from cell to cell; the right map's values repeat exactly."
fig, axes = plt.subplots(1, 2)
for ax, table, title in zip(axes, [fitted_table, lesson9_table],
                            ["A   Fitted weights", "B   Lesson 9 scores"]):
    image = ax.imshow(table, cmap="RdBu_r", vmin=-1.8, vmax=1.8)
    for i in range(4):
        for j in range(4):
            ax.text(j, i, f"{table[i, j]:.2f}", ha="center", va="center",
                    fontsize=8)
    ax.set_xticks(range(4), list("ACGT"))
    ax.set_yticks(range(4), list("ACGT"))
    ax.tick_params(length=0)
    ax.set_title(title, loc="left", fontweight="bold", fontsize=10)
    ax.set_xlabel("Second base")
axes[0].set_ylabel("First base")
fig.colorbar(image, ax=axes, label="Weight relative to CC (nats)", shrink=0.8)
plt.show()
```

The fitted weights estimate the log-odds scores to within 0.27 nats (@fig-network-weight-table). CG gets the highest weight, 1.60 nats above CC. The chains give 1.61 nats, or 2.32 bits.
::::

Using mini-batches of 50 windows, we got nearly the same loss as with all 2,000 windows at every step (0.201 versus 0.200). Each step uses $50/2000=1/40$ of the examples, so it takes about one-fortieth of the arithmetic.

## Neural networks

### A rule no weighted sum can express

On the thymus cells of @fig-network-thymus-cells, logistic regression fails. Gradient descent ends with weights near zero, a loss of 0.6925 where answering $1/2$ gives 0.6931, and 51.5% of the cells correct.

```{.python .execute}
#| label: code-network-line
#| code-fold: true
#| code-summary: "Fit logistic regression to the thymus cells"
#| output: false
cell_mean, cell_sd = cells.mean(axis=0), cells.std(axis=0)
scaled = (cells - cell_mean) / cell_sd  # center and scale each marker


def line_gradient(theta: dict) -> dict:
    return logistic_gradient(theta, scaled, mature)


line_fit, _ = gradient_descent({"w": np.zeros(2), "b": 0.0}, line_gradient,
                               eta=0.5, n_steps=2000)
line_output = logistic_output(line_fit, scaled)
print(f"logistic regression: weights {np.round(line_fit['w'], 2)}, "
      f"loss {log_loss(line_output, mature):.4f}, "
      f"{np.mean((line_output > 0.5) == (mature == 1)):.1%} correct")
```

The reason is geometric. Idealize each marker as 0 when absent and 1 when present, and let $u(x)=xw+b$ be any linear score. Then
$$
u(1,0)+u(0,1)=w_1+w_2+2b=u(0,0)+u(1,1).
$$
A score that separated the classes would be positive at both single-marker cells and negative at the other two, which would make the left side positive and the right side negative.

### Layers, and a network worked by hand

What if we let the model change coordinates first? Think of a *unit* as one calculation. It takes a weighted sum of its inputs, adds a constant and applies a function to the result. Put several units side by side and each gives us one new coordinate.

::: {#def-neural-network}
## Layer and neural network
A *layer* with $m$ units maps a row $x\in\mathbb R^p$ to $h=\phi(xW+b)\in\mathbb R^m$, where $W\in\mathbb R^{p\times m}$ is a matrix of weights, $b\in\mathbb R^m$ is a row of constants, and $\phi$ is a fixed function applied to each entry, nonlinear except in some output layers. In a *neural network* the output of one layer becomes the input of the next. We call an intermediate layer *hidden* because we compute its values inside the network. With one hidden layer and a logistic output,
$$
h=\phi\bigl(xW^{(1)}+b^{(1)}\bigr),\qquad f_\theta(x)=\sigma\bigl(hw^{(2)}+b^{(2)}\bigr),
$$
and $\theta$ collects the weights and constants of both layers.
:::

The output is logistic regression applied to $h$. Why put a function $\phi$ in between? Try leaving it out. We get
$$
(xW^{(1)}+b^{(1)})w^{(2)}+b^{(2)}
=x\bigl(W^{(1)}w^{(2)}\bigr)+\bigl(b^{(1)}w^{(2)}+b^{(2)}\bigr).
$$
The two parentheses give us a new weight vector and a new constant. We're back to the straight line that didn't work. We'll use the *rectified linear unit* $\phi(u)=\max(0,u)$, which replaces negative values by zero.

::: {#exm-network-by-hand}
## A two-unit network for the thymus cells
Take idealized inputs $x=(\text{CD4},\text{CD8})$ with entries 0 or 1, and
$$
W^{(1)}=\begin{pmatrix}1&1\\1&1\end{pmatrix},\qquad b^{(1)}=(0,\,-1),\qquad
w^{(2)}=\begin{pmatrix}4\\-8\end{pmatrix},\qquad b^{(2)}=-2 .
$$

| cell | $x$ | $h$ | score $hw^{(2)}+b^{(2)}$ | $f_\theta(x)$ |
|---|---|---|---:|---:|
| neither marker | $(0,0)$ | $(0,0)$ | $-2$ | 0.119 |
| CD4 only | $(1,0)$ | $(1,0)$ | $2$ | 0.881 |
| CD8 only | $(0,1)$ | $(1,0)$ | $2$ | 0.881 |
| both markers | $(1,1)$ | $(2,1)$ | $-2$ | 0.119 |

In the last row, $h_1=\max(0,2)=2$ and $h_2=\max(0,2-1)=1$, so the score is $4(2)-8(1)-2=-2$.
:::

Why do those weights work? Both hidden units look only at the total $s=\text{CD4}+\text{CD8}$. The first, $h_1=\max(0,s)$, counts the markers. The second, $h_2=\max(0,s-1)$, stays at zero until $s$ passes 1. For $s\ge 0$ the score is
$$
4h_1-8h_2-2=
\begin{cases}
4s-2 & s\le 1,\\
4s-8(s-1)-2=6-4s & s>1.
\end{cases}
$$
The slope switches from $+4$ to $-4$ at exactly one marker. That's the peak we couldn't get with a single straight line. In the new coordinates the line $4h_1-8h_2=2$ separates the cells near $(1,0)$ from the others (@fig-network-hidden, panel B).

### Backpropagation

We chose those weights by hand. To learn them from the cells we use gradient descent again. For that we need the partial derivative of the loss with respect to every weight in both layers. These come from the chain rule for derivatives. When a weight affects the loss only through a chain of intermediate quantities, its derivative is the product of the slopes along the chain.

For one cell, call its contribution to the loss $\mathcal L_i$. Let's write down the steps from the measurements to the score so we can work backward through them.
$$
u=xW^{(1)}+b^{(1)},\qquad h=\phi(u),\qquad v=hw^{(2)}+b^{(2)}.
$$
The last step is the same score we used in logistic regression, with the hidden values $h$ as inputs. By the calculation behind @eq-network-logistic-gradient, the slope with respect to the score is the error. Each output weight multiplies one hidden value, so
$$
\delta^{(2)}=\frac{\partial\mathcal L_i}{\partial v}=f_\theta(x)-c,\qquad
\frac{\partial\mathcal L_i}{\partial w^{(2)}_k}=\delta^{(2)}\,h_k .
$$
A first-layer weight $W^{(1)}_{jk}$, from input $j$ to hidden unit $k$, reaches the loss through the chain
$$
W^{(1)}_{jk}\ \longrightarrow\ u_k\ \longrightarrow\ h_k\ \longrightarrow\ v\ \longrightarrow\ \mathcal L_i ,
$$
whose four slopes are $x_j$, $\phi'(u_k)$, $w^{(2)}_k$, and $\delta^{(2)}$. The slope $\phi'(u)$ is 1 for positive $u$ and 0 for negative $u$. At zero the two slopes differ, and the backward sweep uses 0 there. Multiplying the four,
$$
\frac{\partial\mathcal L_i}{\partial W^{(1)}_{jk}}=x_j\,\delta^{(1)}_k,\qquad
\delta^{(1)}_k=\delta^{(2)}\,w^{(2)}_k\,\phi'(u_k).
$$
In both layers the derivative for a weight is the input it multiplies times the error at the unit it feeds, and the constants follow the same rule with input 1. Panel A of @fig-network-hidden gives the numbers for one cell of the hand network.

::: {.algorithm}
**Algorithm: backpropagation for one hidden layer.**

**Input:** feature rows $x_i\in\mathbb R^p$ and labels $c_i\in\{0,1\}$ for cells $i=1,\ldots,n$. The network has $m$ hidden units and current weights and constants $W^{(1)},b^{(1)},w^{(2)},b^{(2)}$.

**Output:** the gradient of the mean log loss with respect to these weights and constants.

1. Initialize sums $G_1,g_1,G_2,g_2$ to zero with the shapes of $W^{(1)},b^{(1)},w^{(2)},b^{(2)}$, respectively.
2. `For` each cell $i=1,\ldots,n$:
   a. $u_i\leftarrow x_i W^{(1)}+b^{(1)}$. `// compute hidden inputs`{.algorithm-comment}
   b. $h_i\leftarrow\phi(u_i)$, applying the ReLU $\phi(t)=\max(0,t)$ to each entry. `// zero negative inputs`{.algorithm-comment}
   c. $f_i\leftarrow\sigma(h_iw^{(2)}+b^{(2)})$, where $\sigma$ is the sigmoid. `// probability of class 1`{.algorithm-comment}
   d. $\delta_i^{(2)}\leftarrow f_i-c_i$. `// output error = f − c`{.algorithm-comment}
   e. `For` each hidden unit $k=1,\ldots,m$:
      i. `If` $u_{ik}>0$, set $\delta_{ik}^{(1)}\leftarrow\delta_i^{(2)}w_k^{(2)}$. `// send output error back`{.algorithm-comment}
      ii. `Else`, set $\delta_{ik}^{(1)}\leftarrow0$. This uses a ReLU slope of zero at $u_{ik}=0$. `// block the error`{.algorithm-comment}
   f. $G_2\leftarrow G_2+h_i^\top\delta_i^{(2)}$ and $g_2\leftarrow g_2+\delta_i^{(2)}$. `// sum output-layer gradients`{.algorithm-comment}
   g. $G_1\leftarrow G_1+x_i^\top\delta_i^{(1)}$ and $g_1\leftarrow g_1+\delta_i^{(1)}$. Here $\delta_i^{(1)}$ is the row of hidden errors $\delta_{ik}^{(1)}$. The product $x_i^\top\delta_i^{(1)}$ is a $p\times m$ matrix with entries $x_{ij}\delta_{ik}^{(1)}$, matching $W^{(1)}$.
3. `Return` $(G_1/n,g_1/n,G_2/n,g_2/n)$, the averages over the $n$ cells.
:::

If we nudged each parameter in turn to see how the loss changed, we'd need 33 extra evaluations for the network below. Why 33? Each of the eight hidden units has two weights and a constant. The output has eight weights and one constant, giving $8(2+1)+(8+1)=33$.

We compute the output error once and reuse it for every first-layer weight. One forward and one backward pass give us all the derivatives at roughly the cost of evaluating the loss twice. With more hidden layers, we repeat that backward step once per layer. Libraries such as PyTorch generate the calculation automatically.

```{.python .execute}
#| label: code-network-train
#| code-fold: true
#| code-summary: "Backpropagation for one hidden layer"
def relu(u: np.ndarray) -> np.ndarray:
    """phi(u) = max(0, u), entry by entry."""
    return np.maximum(u, 0)


def network_output(theta: dict, X: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Hidden values h and outputs f for every row of X."""
    h = relu(X @ theta["W1"] + theta["b1"])
    return h, sigmoid(h @ theta["w2"] + theta["b2"])


def network_gradient(theta: dict, X: np.ndarray, c: np.ndarray) -> dict:
    """Backpropagation for one hidden layer and the log loss."""
    h, f = network_output(theta, X)
    delta2 = (f - c) / len(c)  # output errors, with the 1/n of the average
    delta1 = np.outer(delta2, theta["w2"]) * (h > 0)  # hidden errors
    return {"W1": X.T @ delta1, "b1": delta1.sum(axis=0),
            "w2": h.T @ delta2, "b2": float(delta2.sum())}
```

```{.python .execute}
#| label: code-network-fit
#| code-fold: true
#| code-summary: "Check the hand network, fit eight hidden units, and test one derivative"
#| output: false
def random_network(n_hidden: int, seed: int) -> dict:
    """Starting weights drawn from a standard normal; constants start at zero."""
    rng = np.random.default_rng(seed)
    return {"W1": rng.standard_normal((2, n_hidden)), "b1": np.zeros(n_hidden),
            "w2": rng.standard_normal(n_hidden), "b2": 0.0}


def cell_gradient(theta: dict) -> dict:
    return network_gradient(theta, scaled, mature)


def cell_loss(theta: dict) -> float:
    return log_loss(network_output(theta, scaled)[1], mature)


hand = {"W1": np.array([[1.0, 1.0], [1.0, 1.0]]), "b1": np.array([0.0, -1.0]),
        "w2": np.array([4.0, -8.0]), "b2": -2.0}
corners = np.array([[0.0, 0.0], [1.0, 0.0], [0.0, 1.0], [1.0, 1.0]])
print("hand network on the four ideal cells:",
      np.round(network_output(hand, corners)[1], 3))
on_off = (cells - 0.8) / 3.2  # rescaled so that absent is near 0, present near 1
hand_output = network_output(hand, on_off)[1]
print(f"hand network on the simulated cells: "
      f"{np.sum((hand_output > 0.5) == (mature == 1))} of 400 correct")

trained, _ = gradient_descent(random_network(8, seed=24), cell_gradient,
                              eta=1.0, n_steps=2000)
trained_output = network_output(trained, scaled)[1]
print(f"fitted network: loss {cell_loss(trained):.4f}, "
      f"{np.sum((trained_output > 0.5) == (mature == 1))} of 400 correct")

# Test one backpropagated derivative by changing that weight a little.
check = random_network(8, seed=0)
backpropagated = cell_gradient(check)["W1"][0, 1]
check["W1"][0, 1] += 1e-6
loss_up = cell_loss(check)
check["W1"][0, 1] -= 2e-6
loss_down = cell_loss(check)
print(f"backpropagation {backpropagated:.8f}, "
      f"difference quotient {(loss_up - loss_down) / 2e-6:.8f}")

# One cell with both markers, labeled immature: forward values, then errors.
x_one, c_one = np.array([[1.0, 1.0]]), 0.0
h_one, f_one = network_output(hand, x_one)
delta2_one = f_one[0] - c_one
delta1_one = delta2_one * hand["w2"] * (h_one[0] > 0)

hidden, _ = network_output(hand, on_off)
```

```{.python .execute}
#| label: fig-network-hidden
#| echo: false
#| fig-width: 6
#| fig-height: 5.2
#| fig-cap: "A hidden layer at work on the thymus cells. (A) The hand network of @exm-network-by-hand for a cell with both markers labeled immature: weights on the arrows, forward values above the units, errors below. (B) The simulated cells in that network's hidden coordinates, with the line 4h1 - 8h2 = 2 (red). (C) The region called mature (shaded) by a fitted network with eight hidden units. The hidden layer brings the two single-marker groups together, where a straight boundary separates them from the rest."
#| fig-alt: "Three panels. A, across the top: two input circles labeled CD4 and CD8, two hidden circles h1 and h2, and one output circle f, joined by arrows labeled 1, 1, 1, 1, 4, and -8; small numbers above the circles read 1, 1, 2, 1, and 0.119, and numbers below the hidden and output circles read 0.48, -0.95, and 0.12. B, lower left: points along a bent path, flat from (0,0) to (1,0) and then rising to about (2,1), with a red line cutting off the shaded stretch around (1,0). C, lower right: four clouds at the corners of a square, with shaded regions outlined in red around the lower-right and upper-left clouds."
fig = plt.figure()
grid = fig.add_gridspec(2, 2, height_ratios=[0.8, 1])
panel_a = fig.add_subplot(grid[0, :])
panel_b = fig.add_subplot(grid[1, 0])
panel_c = fig.add_subplot(grid[1, 1])

cf.network_diagram(
    panel_a, [["CD4", "CD8"], ["$h_1$", "$h_2$"], ["$f_\\theta$"]],
    weights=[hand["W1"], hand["w2"][:, None]],
    above=[["1", "1"], [f"{h_one[0, 0]:g}", f"{h_one[0, 1]:g}"],
           [f"{f_one[0]:.3f}"]],
    below=[["", ""],
           [f"$\\delta^{{(1)}}_1={delta1_one[0]:.2f}$",
            f"$\\delta^{{(1)}}_2={delta1_one[1]:.2f}$"],
           [f"$\\delta^{{(2)}}={delta2_one:.2f}$"]],
)

def hand_score(h: np.ndarray) -> np.ndarray:
    return sigmoid(h @ hand["w2"] + hand["b2"])


def fitted_rule(x: np.ndarray) -> np.ndarray:
    return network_output(trained, (x - cell_mean) / cell_sd)[1]


cf.class_scatter(panel_b, hidden, mature, names=["immature", "mature"],
                 boundary=hand_score)
panel_b.set(xlabel="Hidden value $h_1$", ylabel="Hidden value $h_2$")
panel_b.legend(loc="upper left")
cf.class_scatter(panel_c, cells, mature, boundary=fitted_rule)
panel_c.set(xlabel="CD4 intensity (asinh scale)",
            ylabel="CD8 intensity (asinh scale)")
for ax, letter in zip([panel_a, panel_b, panel_c], "ABC"):
    ax.set_title(letter, loc="left", fontweight="bold", fontsize=11)
plt.show()
```

Once we rescale each intensity so an absent marker sits near 0 and a present one near 1, our hand-built network already sorts 395 of the 400 simulated cells correctly (panel B). Letting gradient descent train an eight-unit network from random starting weights sorts all 400 with a loss of $0.0006$ (panel C).

You can check a derivative independently of the backpropagation code by shifting one weight slightly in both directions and taking the central difference quotient. Doing that here gives $0.06822012$, matching the corresponding backpropagation derivative to eight decimal places.

:::: {.callout-note collapse="true" title="Going deeper: backpropagation through more layers"}
With a second hidden layer between the first and the output, a unit of the first layer reaches the loss through every unit of the second. The chain rule then adds one product of slopes per route. If the second layer has errors $\delta^{(2)}_1,\ldots,\delta^{(2)}_m$ and the weight from first-layer unit $k$ to second-layer unit $l$ is $W^{(2)}_{kl}$, the error at unit $k$ is
$$
\delta^{(1)}_k=\Bigl(\sum_{l=1}^m\delta^{(2)}_l\,W^{(2)}_{kl}\Bigr)\,\phi'(u_k).
$$
The sum is the row of errors multiplied by the transpose of the weight matrix, which is the product that appears in the algorithm. Each further layer repeats the step, so the backward sweep costs about as much as the forward one however deep the network is.
::::

### Training loss and held-out loss

A network with enough units can fit almost any labels, which is why the problem statement keeps examples aside. Suppose only 40 cells had been sorted, on an instrument so noisy that the clouds overlap, and we fit the same eight-unit network while following its loss on 2,000 further cells.

```{.python .execute}
#| label: code-network-held-out
#| code-fold: true
#| code-summary: "Fit the network and track training and held-out loss"
#| output: false
few_cells, few_labels = thymus_cells(10, 1.0, seed=1)
held_cells, held_labels = thymus_cells(500, 1.0, seed=2)
few_mean, few_sd = few_cells.mean(axis=0), few_cells.std(axis=0)
few_scaled = (few_cells - few_mean) / few_sd
held_scaled = (held_cells - few_mean) / few_sd  # scaled with the training values


def few_gradient(theta: dict) -> dict:
    return network_gradient(theta, few_scaled, few_labels)


def both_losses(theta: dict) -> tuple[float, float]:
    """Loss on the 40 training cells and on the 2,000 held-out cells."""
    return (log_loss(network_output(theta, few_scaled)[1], few_labels),
            log_loss(network_output(theta, held_scaled)[1], held_labels))


_, curves = gradient_descent(random_network(8, seed=0), few_gradient,
                             eta=0.5, n_steps=5000, record=both_losses)
curves = np.array(curves)
best = int(np.argmin(curves[:, 1]))
print(f"training loss: {curves[0, 0]:.3f} at the start, "
      f"{curves[-1, 0]:.4f} at the end")
print(f"held-out loss: lowest {curves[best, 1]:.3f} at step {best}, "
      f"{curves[-1, 1]:.3f} at the end")
```

```{.python .execute}
#| label: fig-network-held-out
#| echo: false
#| fig-width: 5
#| fig-height: 3.2
#| fig-cap: "Loss of an eight-unit network on its 40 training cells and on 2,000 cells held out of the fit, against the number of gradient steps (logarithmic axis). The training loss keeps falling while the held-out loss reaches its minimum (red) and then rises."
#| fig-alt: "Two curves against step on a logarithmic axis from 1 to 5,000. Both start near 0.6. The training curve falls steadily toward zero. The held-out curve falls to about 0.33 near step 100, marked by a red point, then climbs to about 0.8."
steps = np.arange(1, len(curves))  # curves[k] is the loss after k steps
fig, ax = plt.subplots()
ax.semilogx(steps, curves[1:, 0], label="40 training cells")
ax.semilogx(steps, curves[1:, 1], "--", label="2,000 held-out cells")
ax.plot(best, curves[best, 1], "o", color=cf.EMPHASIS, markersize=6)
ax.set(xlabel="Gradient step", ylabel="Loss")
ax.legend()
plt.show()
```

The training loss falls from $0.779$ to $0.0016$ as the network memorizes all 40 labels, including those of cells that landed in the wrong cloud by chance [@holmeshuber2019, sec. 12.4].

You might expect the loss on the cells we set aside to keep falling too. It reaches $0.326$ at step 114, then more than doubles to $0.780$ (@fig-network-held-out). That's worse than the $0.693$ we'd get by always answering $1/2$. The network is now confidently wrong about some cells, and log loss penalizes those mistakes heavily.

Suppose we stop at step 114 because that gave the lowest loss on the cells we set aside. Can we still say we never used those cells to make any decisions? We just used them to pick 114. They're our *validation set*. To estimate how well our chosen rule works on new cells we need a third group, a *test set*, that we leave alone until we've made all our choices.

::: {.callout-note title="Key idea"}
We choose the examples, a function with adjustable parameters and a loss. Gradient descent adjusts the parameters to lower that loss. To find out how well the result works, try it on examples we've kept out of those decisions.
:::

## Autoencoders

What if we don't have labels? Say we take a tissue sample and catch cells at different stages of maturation. We'd like to put them in order, but we don't know how far along any one cell is. The name for this inferred progress is *pseudotime*, an idea introduced for single-cell RNA data [@trapnell2014].

Suppose two genes are measured in 200 cells of a maturing tissue. Gene 1 rises almost steadily as a cell matures, and gene 2 peaks midway. Each simulated cell has a hidden progress $\tau$ between 0 and 1 that sets its expected expression, to which noise is added, and no method below is shown $\tau$ (@fig-network-curve-cells, panel A). We want one number per cell from which the cell's state can be read back.

Lesson 15's answer is the score on the first principal component. Here PC1 lies almost exactly along gene 1, so its score replaces each cell by a point on a straight line (panel B), which loses gene 2 and leaves 23.0% of the squared spread unexplained.

```{.python .execute}
#| label: code-network-curve-cells
#| code-fold: true
#| code-summary: "Simulate a curved expression profile and compute its first PC"
#| output: false
def curved_cells(n: int, seed: int) -> tuple[np.ndarray, np.ndarray]:
    """Two-gene cells along an arc, and their hidden progress tau in [0, 1]."""
    rng = np.random.default_rng(seed)
    tau = np.sort(rng.uniform(0, 1, n))
    angle = np.pi / 2 + 2.0 * (1 - 2 * tau)  # the arc sweeps about 230 degrees
    arc = 3 * np.column_stack([np.cos(angle), np.sin(angle)])
    return arc + 0.3 * rng.standard_normal((n, 2)), tau


def center_and_scale(cells: np.ndarray) -> np.ndarray:
    """Center each gene, then divide both by one common scale."""
    centered = cells - cells.mean(axis=0)
    return centered / centered.std()


def pc1_fit(Z: np.ndarray) -> tuple[np.ndarray, np.ndarray, float]:
    """PC1 direction, PC1 scores, and the share of squared spread PC1 leaves."""
    _, singular_values, Vt = np.linalg.svd(Z, full_matrices=False)
    left = singular_values[1] ** 2 / np.sum(singular_values ** 2)
    return Vt[0], Z @ Vt[0], left


curve_cells, tau = curved_cells(200, seed=24)
Z_curve = center_and_scale(curve_cells)
pc1_direction, pc1_scores, pc1_left = pc1_fit(Z_curve)
print(f"PC1 direction {np.round(pc1_direction, 2)}, "
      f"squared spread left: {pc1_left:.1%}")
```

```{.python .execute}
#| label: fig-network-curve-cells
#| echo: false
#| fig-width: 6
#| fig-height: 3
#| fig-cap: "Simulated cells along a curved process, both genes centered and put on one scale. (A) The cells colored by hidden progress, which only the simulation knows. (B) Each cell (black) joined to its reconstruction from one principal component (red). Every reconstruction lies on a straight line, so gene 2 is lost."
#| fig-alt: "Two panels showing the same horseshoe-shaped arc of points opening downward. Left: the points are colored along the arc from dark at the lower left to light at the lower right. Right: black points, each joined by a grey segment to a red point on a nearly horizontal line through the middle."
fig, axes = plt.subplots(1, 2, sharey=True)
points = axes[0].scatter(Z_curve[:, 0], Z_curve[:, 1], c=tau, s=8)
axes[0].set(xlabel="Scaled gene 1", ylabel="Scaled gene 2")
axes[0].set_aspect("equal", adjustable="box")
fig.colorbar(points, ax=axes[0], label="Hidden progress $\\tau$", shrink=0.7)
line_ends = np.array([[-1.9], [1.9]]) * pc1_direction
cf.reconstruction(axes[1], Z_curve, np.outer(pc1_scores, pc1_direction),
                  curve=line_ends)
axes[1].set_ylabel("")
for ax, letter in zip(axes, "AB"):
    ax.set_title(letter, loc="left", fontweight="bold", fontsize=11)
plt.show()
```

### Encoder, decoder, and the linear case

Suppose I let you keep just one number for each cell. If you gave me that number, how close could I come to guessing the expression of *both* genes? An *autoencoder* learns to compress the measurements and then reconstruct them. Here we want to go from two numbers to one and back to two.

::: {#def-autoencoder}
## Autoencoder
**Input:** centered rows $z_1,\ldots,z_n\in\mathbb R^p$ and a code size $r<p$. An *encoder* maps each row to a *code* $t_i\in\mathbb R^r$, and a *decoder* maps the code to a reconstruction $\hat z_i\in\mathbb R^p$. Both have adjustable parameters $\theta$.

**Output:** parameters minimizing the reconstruction loss $\mathcal L(\theta)=\frac1n\sum_{i=1}^n\|z_i-\hat z_i\|^2$.
:::

In Lesson 15 a score was $t_i=z_iv$ and a reconstruction was $\hat z_i=t_iv^\top$. Let both maps be general matrices instead, $t_i=z_iW_{\rm enc}$ and $\hat z_i=t_iW_{\rm dec}$ with $W_{\rm enc}\in\mathbb R^{p\times r}$ and $W_{\rm dec}\in\mathbb R^{r\times p}$, so that the reconstructed matrix is $\hat Z=ZW_{\rm enc}W_{\rm dec}$. Could fitting these matrices find something that PCA does not?

::: {#thm-linear-autoencoder-pca}
## A linear autoencoder recovers PCA
Let the centered matrix $Z$ have singular values $d_1\ge d_2\ge\cdots$, and let $V_r$ hold its first $r$ loading directions as columns.

1. Every linear autoencoder with code size $r$ has $\|Z-\hat Z\|_F^2\ge\sum_{j>r}d_j^2$.
2. The choice $W_{\rm enc}=V_r$, $W_{\rm dec}=V_r^\top$ attains this value, with the first $r$ PCA scores as codes.
3. So does $W_{\rm enc}=V_rM$, $W_{\rm dec}=M^{-1}V_r^\top$ for any invertible $r\times r$ matrix $M$, with every code multiplied by $M$.
:::

::: {.proof}
The matrix $\hat Z=(ZW_{\rm enc})W_{\rm dec}$ is a product through $r$ columns, so its rank is at most $r$, and Lesson 15's best low-rank result gives
$$
\|Z-\hat Z\|_F^2\ \ge\ \min_{\operatorname{rank}(A)\le r}\|Z-A\|_F^2=\sum_{j>r}d_j^2 .
$$
The PCA choice gives $\hat Z=ZV_rV_r^\top=Z_r$, the best rank-$r$ matrix itself, with codes $ZV_r$. Since $(ZV_rM)(M^{-1}V_r^\top)=ZV_rV_r^\top$, inserting $M$ changes the codes and no reconstruction.
:::

Try doubling the code and halving the decoder weights. The two factors cancel, so every reconstruction stays the same. That's part 3 with $M=2I$.

The best linear reconstruction has the same squared error as PCA. On Lesson 15's four samples a gradient-descent run reaches a total squared error of 6.000, the rank-one error computed by hand there, or 1.500 per sample. For $r=1$ we can change the scale or even flip the sign of every code this way.

### A nonlinear autoencoder

To follow a curve, the encoder and the decoder each get a hidden layer, so that two inputs feed eight hidden units, one code, eight more hidden units, and two outputs. The hidden layers use $\phi=\tanh$, a smooth S-shaped function with values between $-1$ and $1$, which gives a smooth reconstructed curve where $\max(0,u)$ would give corners. The code and the output have no nonlinearity.

Fitting the autoencoder uses the same forward-and-backward sweep as before, just with squared error instead of log loss. For each cell $i$, the forward pass sends $z_i$ through the encoder to get the code $t_i$, then sends $t_i$ through the decoder to get $\hat z_i$.

For the backward pass, start with the squared-error slope $2(\hat z_i-z_i)$ and step back through the decoder and the encoder. A hidden unit now feeds several outputs. Each route contributes the error at that output times the weight on the route. If the output errors are $\delta_l$ and the weights are $W_{kl}$, unit $k$ gets $\sum_l\delta_l W_{kl}$. That's entry $k$ of $\delta W^\top$. So at each layer we multiply by the transpose of that layer's weight matrix. Then multiply each entry by its activation slope.

Those slopes are $1-h^2$ at a hidden unit with value $h=\tanh(u)$ and $1$ at the code, which has no nonlinearity. Average the weight and constant derivatives over cells to take the next gradient-descent update.

```{.python .execute}
#| label: code-network-autoencoder
#| code-fold: true
#| code-summary: "Encode and reconstruct a cell"
def encode(theta: dict, Z: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Hidden values and one-number codes for every row of Z."""
    h1 = np.tanh(Z @ theta["W1"] + theta["b1"])
    return h1, h1 @ theta["W2"] + theta["b2"]


def decode(theta: dict, codes: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Hidden values and reconstructions for every code."""
    h2 = np.tanh(codes @ theta["W3"] + theta["b3"])
    return h2, h2 @ theta["W4"] + theta["b4"]
```

```{.python .execute}
#| label: code-network-autoencoder-fit
#| code-fold: true
#| code-summary: "Backpropagation for the autoencoder, the linear check, and two fits"
#| output: false
def autoencoder_gradient(theta: dict, Z: np.ndarray) -> dict:
    """Backpropagation through decoder and encoder for the mean squared error."""
    h1, codes = encode(theta, Z)
    h2, output = decode(theta, codes)
    delta4 = 2 * (output - Z) / len(Z)  # errors at the output
    delta3 = delta4 @ theta["W4"].T * (1 - h2 ** 2)  # tanh'(u) = 1 - tanh(u)^2
    delta2 = delta3 @ theta["W3"].T  # the code has no nonlinearity
    delta1 = delta2 @ theta["W2"].T * (1 - h1 ** 2)
    # each layer: the input it multiplies, times the errors at the units it feeds
    return {"W1": Z.T @ delta1, "b1": delta1.sum(axis=0),
            "W2": h1.T @ delta2, "b2": delta2.sum(axis=0),
            "W3": codes.T @ delta3, "b3": delta3.sum(axis=0),
            "W4": h2.T @ delta4, "b4": delta4.sum(axis=0)}


def linear_gradient(theta: dict) -> dict:
    """Gradient of ||Z - Z W_enc W_dec||^2 on Lesson 15's four samples."""
    codes = Z15 @ theta["enc"]
    residual = codes @ theta["dec"] - Z15
    return {"enc": 2 * Z15.T @ residual @ theta["dec"].T,
            "dec": 2 * codes.T @ residual}


X15 = np.array([[4, 7, 5], [5, 6, 3], [7, 10, 3], [8, 9, 5]], dtype=float)
Z15 = X15 - X15.mean(axis=0)
rng = np.random.default_rng(0)
small = {"enc": 0.1 * rng.standard_normal((3, 1)),
         "dec": 0.1 * rng.standard_normal((1, 3))}
linear_fit, _ = gradient_descent(small, linear_gradient, eta=0.02, n_steps=200)
squared_error = np.sum((Z15 @ linear_fit["enc"] @ linear_fit["dec"] - Z15) ** 2)
print(f"linear autoencoder on Lesson 15's four samples: squared error "
      f"{squared_error:.3f} in total, {squared_error / 4:.3f} per sample")


def random_autoencoder(n_hidden: int, seed: int) -> dict:
    """Random starting weights for a 2 - n_hidden - 1 - n_hidden - 2 autoencoder."""
    rng = np.random.default_rng(seed)
    return {"W1": rng.standard_normal((2, n_hidden)) / np.sqrt(2),
            "b1": np.zeros(n_hidden),
            "W2": rng.standard_normal((n_hidden, 1)) / np.sqrt(n_hidden),
            "b2": np.zeros(1),
            "W3": rng.standard_normal((1, n_hidden)),
            "b3": np.zeros(n_hidden),
            "W4": rng.standard_normal((n_hidden, 2)) / np.sqrt(n_hidden),
            "b4": np.zeros(2)}


def fit_autoencoder(Z: np.ndarray, seed: int) -> tuple[dict, np.ndarray, float]:
    """Fitted parameters, the cells' codes, and the share of squared spread left."""
    def gradient(theta: dict) -> dict:
        return autoencoder_gradient(theta, Z)

    theta, _ = gradient_descent(random_autoencoder(8, seed), gradient,
                                eta=0.05, n_steps=3000)
    codes = encode(theta, Z)[1]
    left = np.sum((decode(theta, codes)[1] - Z) ** 2) / np.sum(Z ** 2)
    return theta, codes.ravel(), left


def rank_correlation(a: np.ndarray, b: np.ndarray) -> float:
    """Correlation between the ranks of a and the ranks of b."""
    return float(np.corrcoef(np.argsort(np.argsort(a)),
                             np.argsort(np.argsort(b)))[0, 1])


five_cells = [0, 50, 100, 150, 199]  # cells are sorted by progress
print("progress tau of five cells:", np.round(tau[five_cells], 2))
runs = []
for seed in [0, 1]:
    theta, codes, left = fit_autoencoder(Z_curve, seed)
    runs.append((theta, codes))
    print(f"autoencoder, start {seed}: squared spread left {left:.1%}, "
          f"codes of the five cells {np.round(codes[five_cells], 2)}, "
          f"rank correlation with tau {rank_correlation(codes, tau):+.3f}")
print(f"PC1 score: rank correlation with tau "
      f"{abs(rank_correlation(pc1_scores, tau)):.3f}")
```

```{.python .execute}
#| label: fig-network-autoencoder
#| echo: false
#| fig-width: 6
#| fig-height: 3
#| fig-cap: "The autoencoder on the cells of @fig-network-curve-cells. (A) Each cell (black) joined to its reconstruction from a one-number code (red); the reconstructions follow the curve. (B) The codes of two fits from different random starts against hidden progress. Both order the cells, in opposite directions and with uneven spacing."
#| fig-alt: "Two panels. Left: black points along a horseshoe-shaped arc with red points lying on a smooth curve through them and very short grey segments. Right: two sets of points against progress from 0 to 1, one rising from about -1.5 to 2.3 and one falling from about 1.0 to -1.4, neither exactly straight."
fig, axes = plt.subplots(1, 2)
first_theta, first_codes = runs[0]
code_grid = np.linspace(first_codes.min(), first_codes.max(), 200)[:, None]
cf.reconstruction(axes[0], Z_curve, decode(first_theta, first_codes[:, None])[1],
                  curve=decode(first_theta, code_grid)[1])
axes[1].scatter(tau, runs[0][1], s=8, marker="o", label="first start")
axes[1].scatter(tau, runs[1][1], s=8, marker="^", label="second start")
axes[1].axhline(0, color=cf.RULE, linewidth=0.8)
axes[1].set(xlabel="Hidden progress $\\tau$", ylabel="Code")
axes[1].legend()
for ax, letter in zip(axes, "AB"):
    ax.set_title(letter, loc="left", fontweight="bold", fontsize=11)
plt.show()
```

From one number per cell the autoencoder reconstructs both genes, leaving 1.4% of the squared spread on these cells where PC1 left 23.0% (@fig-network-autoencoder, panel A).

### Reading a latent coordinate

We can reconstruct both genes pretty well. But if we sort the cells by their code, do we get the order in which they mature? The code is a *latent coordinate*, a number no instrument measured. Since we simulated the cells, we can rank them by their true progress $\tau$ and compare the two rankings.

The correlation between those ranks is called the *rank correlation*. Both fits order the cells almost perfectly, with rank correlations of $+0.995$ and $-0.995$ (panel B). PC1 comes close at 0.980 because it tracks gene 1. What we gained with the autoencoder here was the ability to reconstruct gene 2.

Both the direction and the spacing of the code are arbitrary. One fit rises with $\tau$ while the other falls, and the scale can stretch along the way.

Take five cells roughly evenly spaced in $\tau$. The first fit assigns codes $-1.47$, $-0.67$, $0.09$, $0.81$, and $2.34$. The first three gaps are about $0.7$ or $0.8$ each. The last is $2.34-0.81=1.53$, about twice as large. As long as the decoder undoes the stretching, the reconstruction and the loss stay the same. That's the nonlinear counterpart of $M$ in @thm-linear-autoencoder-pca.

Nor does a code show that the tissue follows one process, because a one-unit bottleneck returns one number per cell even for cells on a branching path.

A small reconstruction error does not certify the order either. A maturing thymus cell goes from carrying neither of CD4 and CD8 to carrying both and then, in one lineage, CD4 only, a path with a sharp turn.

```{.python .execute}
#| label: code-network-sharp-turn
#| code-fold: true
#| code-summary: "Fit cells along the thymus path, which has a sharp turn"
#| output: false
def turning_cells(n: int, seed: int) -> tuple[np.ndarray, np.ndarray]:
    """Cells along neither -> both -> CD4 only; tau is the share of path length."""
    rng = np.random.default_rng(seed)
    corners = np.array([[0.8, 0.7], [4.0, 3.9], [4.0, 0.8]])
    lengths = np.linalg.norm(np.diff(corners, axis=0), axis=1)
    turn = lengths[0] / lengths.sum()  # progress at which the path turns
    tau = np.sort(rng.uniform(0, 1, n))
    path = np.empty((n, 2))
    for i, progress in enumerate(tau):
        if progress < turn:
            path[i] = corners[0] + progress / turn * (corners[1] - corners[0])
        else:
            share = (progress - turn) / (1 - turn)
            path[i] = corners[1] + share * (corners[2] - corners[1])
    return path + 0.3 * rng.standard_normal((n, 2)), tau


turn_cells, turn_tau = turning_cells(200, seed=24)
Z_turn = center_and_scale(turn_cells)
_, turn_scores, turn_left = pc1_fit(Z_turn)
print(f"PC1: squared spread left {turn_left:.1%}, rank correlation with tau "
      f"{abs(rank_correlation(turn_scores, turn_tau)):.2f}")
for seed in [0, 1, 2]:
    _, codes, left = fit_autoencoder(Z_turn, seed)
    print(f"autoencoder, start {seed}: squared spread left {left:.1%}, "
          f"rank correlation with tau {abs(rank_correlation(codes, turn_tau)):.2f}")
```

On 200 cells simulated along that path, the same autoencoder from three starts leaves 7 to 9% of the squared spread where PC1 leaves 20.7%, yet its code orders the cells worse than the PC1 score does, with rank correlations near 0.68 against 0.73.

::: {.callout-warning title="A latent coordinate is not a measured time"}
Two cells with nearby codes have similar reconstructions, and how well each reconstruction matches its cell has to be checked separately. The sign of a code, its spacing, the order it gives, and the existence of a single process all need independent evidence, such as a marker of stage.
:::

## Models for sequences and cells

We worked with two genes or a 20-base window. How do you make sense of a published model with millions or billions of parameters? Pick one of the five in @fig-network-model-cartoons and look for the same pieces as in @def-loss-minimization. What does the model get to see, what does it have to predict, and how do we score a prediction?

For these examples (as of 2026), write $c$ for the target, $\hat c=f_\theta(x)$ for the prediction and $\mathcal L_i$ for the loss on one example. Each model uses mini-batches to take gradient steps on the average loss. We'll show just the main term of each published loss.

```{.python .execute}
#| label: fig-network-model-cartoons
#| echo: false
#| fig-width: 4.8
#| fig-height: 5
#| fig-cap: "Five model families as input, fitted function, and output against target. On the right of each strip the output is drawn in black over the target in grey, and red marks what the loss measures: the probability of the true residue, distances between atoms, and gaps between predicted and measured values. The recipe of examples, function, and loss is the same in all five."
#| fig-alt: "Five horizontal strips, each with an input at the left, an arrow into a box labeled f theta, and an arrow to a comparison at the right. Protein language models: a letter sequence with two blanked positions, then five dark bars labeled A, T, S, L, V with the tall T bar in red. Structure prediction: a sequence above three grey related sequences, then a black zigzag chain over a grey one joined by short red segments. Sequence-to-function models: a DNA letter string, then grey bars with black ticks and red gaps between them. Perturbation prediction: six grey bars with a cross over one, then grey bars above and below a baseline with black ticks and red gaps. Count autoencoders: a row of five counts, an hourglass labeled code in place of the box, then a row of decimal numbers above the same five counts in grey, joined by red segments."
families = [("Protein language models", "language"),
            ("Structure prediction", "structure"),
            ("Sequence-to-function models", "track"),
            ("Perturbation prediction", "perturbation"),
            ("Count autoencoders", "autoencoder")]
fig, axes = plt.subplots(5, 1)
for ax, (title, family) in zip(axes, families):
    cf.model_cartoon(ax, family)
    ax.set_title(title, loc="left", fontsize=9, fontweight="bold", pad=2)
plt.show()
```

**Protein language models.** ESM-2 reads a protein sequence in which a random set $S$ of positions is hidden, and gives a probability to each amino acid at each hidden position [@lin2023]. With $\hat c_j$ the probability given to the true residue at position $j$,
$$
\mathcal L_i=-\frac1{|S|}\sum_{j\in S}\ln\hat c_j .
$$
This is the log loss with 20 classes in place of 2, and the sequence supplies its own labels. An earlier model of this kind scores a substitution by the difference between the log probabilities of the new and the old residue [@meier2021].

**Structure prediction.** AlphaFold 2 reads a sequence and an alignment of its relatives and outputs a position for every atom, with measured structures as targets [@jumper2021]. Let $c_{ra}$ be the position of atom $a$ as seen from residue $r$, so that turning or shifting the whole protein changes nothing. In simplified form, the loss is the average distance between predicted and measured positions,
$$
\mathcal L_i\approx\operatorname*{mean}_{r,a}\,\bigl\|\hat c_{ra}-c_{ra}\bigr\| .
$$

**Sequence-to-function models.** Enformer reads about 200,000 bases of DNA and predicts the signal of 5,313 human experiments $k$ in bins $j$ of 128 bases [@avsec2021]. It treats each measured signal $c_{jk}$ as a count whose expected value is the prediction $\hat c_{jk}$. Its loss is minus the log-probability of those counts, which apart from a constant is
$$
\mathcal L_i=\sum_{j,k}\bigl(\hat c_{jk}-c_{jk}\ln\hat c_{jk}\bigr).
$$
AlphaGenome reads a million bases and predicts more kinds of measurement [@avsec2026]. The models of this family tested in 2023 explained little of the expression differences between people at one gene, and often got the direction of a variant's effect wrong [@sasse2023; @huang2023].

**Perturbation prediction.** A proposed "virtual cell" would predict how expression changes when we change the activity of a gene [@bunne2024]. With $c$ the measured change in each gene's log expression, one representative loss is the squared error
$$
\mathcal L_i=\|\hat c-c\|^2 .
$$
In a 2025 benchmark, five foundation models and two other deep networks predicted the change after perturbing genes $A$ and $B$ together no better than the sum $c_A+c_B$ of the two changes measured by altering one gene at a time [@ahlmanneltze2025].

**Count autoencoders.** scVI is the autoencoder of this lesson with a likelihood for counts [@lopez2018]. From a cell's code $t_i$, its decoder gives a probability $P_\theta(x_{ig}\mid t_i)$ to the observed count of each gene $g$:
$$
\mathcal L_i=-\sum_{g}\ln P_\theta(x_{ig}\mid t_i)+D_i .
$$
The sum replaces squared error by minus the log-probability of the counts, and the penalty $D_i\ge0$ keeps the codes from spreading without limit. The warning above applies to these codes.

## Exercises

::: {#exr-network-second-step}
Continue @exm-descent-four-windows. From $w=0.375$ and $b=0$, compute the four errors and both partial derivatives, take one more step with $\eta=1$, and check that the loss decreased.
:::

::: {#exr-network-backprop-by-hand}
For the hand network of @exm-network-by-hand and a cell with CD4 only whose label is 1, compute the forward values $u$, $h$, and $f_\theta(x)$, then the errors $\delta^{(2)}$ and $\delta^{(1)}$ produced by the backward sweep, and from them the derivative of the cell's loss with respect to each entry of $W^{(1)}$. Which first-layer weights does a gradient step leave unchanged?
:::

::: {#exr-network-step-size}
For the quadratic loss $\mathcal L(\theta)=\tfrac\kappa2(\theta-\theta^*)^2$ with curvature $\kappa>0$, show that gradient descent gives $\theta_{k+1}-\theta^*=(1-\eta\kappa)(\theta_k-\theta^*)$, and state for which step sizes the steps converge. Which quantity in Lesson 21's analysis of Euler's method plays the role of $\kappa$?
:::

::: {#exr-network-critique}
A colleague fits a one-number autoencoder to cells from a tissue. For each claim, say whether the fit supports it and what further evidence it would need. (a) Two cells with nearly equal codes have similar measured expression. (b) A cell with code 1.0 is twice as far along as a cell with code 0.5.
:::

::: {#refs}
**References**
:::
