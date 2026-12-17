---
published: true
title: "Uncertainty in HMMs: Forward-Backward"
subtitle: "Lesson 12 · 2027-03-01 · Week 8"
nocite: |
  @durbin1998, @compeau2015
---

## Core question

How much support does each base have for belonging to an island-like region?

```{.python .execute}
#| label: setup
#| echo: false
import sys

import matplotlib.pyplot as plt

sys.path.insert(0, "../style")
import coursefigs as cf
cf.use_style()
```

## Genome labels and uncertainty

For the DNA `CGAC`, Viterbi put the first two bases in an island and the last two in background. How sure are we that the island ends right there? One of our other guesses put all four bases in the island.

Imagine trying to label an S in the middle of a long run of S's. Now imagine that half its neighbors are W's. You'd probably feel a lot less certain about the second label. If Viterbi puts an I at both positions, you can't tell from those two I's how much evidence went into each one [@compeau2015].

Before we choose regions to study for a possible role in gene regulation, we'd like to know which labels are uncertain [@durbin1998]. We'll use the whole sequence to get a probability for each label at each position.

Recall the B/I hidden Markov model from Lessons 10 and 11. We observe $S$ for C/G and $W$ for A/T. The labels $B$ and $I$ are hidden, and we fix the sequence length so there's no end-state probability. The parameters are

$$
p_B=p_I=0.5,\qquad
A=\begin{array}{c|cc}
 & B&I\\\hline
B&0.8&0.2\\
I&0.4&0.6
\end{array},
\qquad
E=\begin{array}{c|cc}
 & S&W\\\hline
B&0.3&0.7\\
I&0.8&0.2
\end{array}.
$$

Here $Q=\{B,I\}$ is the state set, $p_k$ is the initial-state probability, $a_{k\ell}$ is the probability of moving from state $k$ to state $\ell$ (rows of $A$ are source states), and $e_k(b)$ is the probability that state $k$ emits symbol $b$. Two assumptions carry the whole lesson: the hidden states form a first-order Markov chain, and given the hidden path, each emission depends only on its own state. Together they let us combine the evidence on either side of a position.

::: {#def-posterior-state}
## Posterior state probabilities
**Input:** an HMM with states $Q$ and parameters $p$, $A$, $E$, and observations $x=x_1\ldots x_n$ with $P(x)>0$.

**Output:** for every position $i$ and state $k$, the posterior probability
$$
\gamma_k(i)=P(\pi_i=k\mid x),
$$
one probability distribution over states per position.
:::

For `CGAC` we observe $x=\texttt{SSWS}$. Viterbi gave us $\texttt{IIBB}$ with joint probability $0.0129024$. Let's check that last B. Of the 16 possible paths, eight end in B and eight end in I. We know the single best path ends in B. Do the eight paths ending in B also have the larger *sum*?

## The forward algorithm

For `SSWS` we could add up the eight probabilities for each final state by hand. With $K$ states and $n$ bases we'd have $K^n$ paths. Let's draw the same table we used for Viterbi. This time we'll add up the probabilities of the paths into each node instead of keeping just the largest one.

::: {#def-forward-variable}
## Forward probability
The forward probability
$$
f_k(i)=P(x_1\ldots x_i,\pi_i=k)
$$
sums over every hidden prefix ending at state $k$.
:::

The forward probability includes the emission of $x_i$. Suppose we want $f_B(2)$ for the observations SS. We can get to B along two paths, BB and IB. Since only one of those paths could have happened, we'll add their joint probabilities.

In general, group the paths ending at $k$ by the state $\ell$ they were in one step ago. We've already added up the joint probabilities of all prefixes ending in $\ell$ and stored the sum in $f_\ell(i-1)$. Every one of them gets the same transition factor $a_{\ell k}$ and the same emission factor $e_k(x_i)$. So
$$
f_k(1)=p_ke_k(x_1),\qquad
f_k(i)=e_k(x_i)\sum_{\ell\in Q}f_\ell(i-1)a_{\ell k}.
$$
At $i=1$ there's no previous state, so the initial state emits the first symbol. At the far end, $P(x)=\sum_k f_k(n)$, since every complete path finishes in exactly one state. Notice how little we changed in the Viterbi recurrence. We swapped the maximum for a sum [@durbin1998; @compeau2015].

::: {#exm-forward-ssws}
## Summing paths for SSWS
For the second symbol,
$$
f_B(2)=0.3[0.15(0.8)+0.4(0.4)]=0.084.
$$
BB contributes $0.3(0.15)(0.8)=0.036$ and IB contributes $0.3(0.4)(0.4)=0.048$. Viterbi kept the $0.048$. Here we need both, so we get $0.036+0.048=0.084$.

| State | $S$, $i=1$ | $S$, $i=2$ | $W$, $i=3$ | $S$, $i=4$ |
|---|---:|---:|---:|---:|
| $B$ | 0.15 | 0.084 | 0.10752 | 0.0293184 |
| $I$ | 0.40 | 0.216 | 0.02928 | 0.0312576 |

Add the last two entries to get
$$
P(\texttt{SSWS})=0.0293184+0.0312576=0.060576.
$$
The best path accounts for $0.0129024/0.060576\approx21.3\%$ of that total. And the paths ending in I actually have the larger sum, $0.0312576$.
:::

Small total sequence probability is normal: a probability model spreads its mass across many possible strings. The useful comparison here is between path probabilities for the *same* observed string.

## The backward algorithm

Could we get a state probability simply by normalizing a forward column? Yes, but it answers a question about only the prefix:
$$
\frac{f_I(2)}{f_B(2)+f_I(2)}
=\frac{0.216}{0.084+0.216}=0.72
=P(\pi_2=I\mid SS).
$$
This is the support for I before seeing the remaining WS. Those later bases also inform position 2 because region labels tend to persist. To use them, we need the probability of that suffix under each possible state at the current position.

::: {#def-backward-variable}
## Backward probability
The backward probability
$$
b_k(i)=P(x_{i+1}\ldots x_n\mid\pi_i=k)
$$
is the probability of the remaining observations, given the state at $i$.
:::

This quantity excludes $x_i$, which the forward factor already contains. At $i=n$ there are no remaining observations, so $b_k(n)=1$ under our fixed-length model.

Suppose we're in $k$ and want the probability of everything we still have to see. Where could we go next? We move to state $\ell$ with probability $a_{k\ell}$. From there we emit $x_{i+1}$ with probability $e_\ell(x_{i+1})$.

Once we know $\ell$, neither $k$ nor that emission changes the probability of the remaining letters. We already have that probability in $b_\ell(i+1)$. Multiply the three factors and add over the possible next states to get
$$
b_k(i)=\sum_{\ell\in Q}a_{k\ell}e_\ell(x_{i+1})b_\ell(i+1).
$$
Watch the emission factor here. It belongs to the *destination* state $\ell$, because $b_k(i)$ only covers observations after position $i$. Using $e_k(x_i)$ would count the current observation twice. We fill the trellis from right to left, so each suffix probability we need is already in the next column [@durbin1998; @compeau2015]. We still use the transition probability from $k$ to $\ell$.

::: {#exm-backward-ssws}
## Using the suffix
At position 3, only the final $S$ remains:
$$
b_B(3)=0.8(0.3)+0.2(0.8)=0.40,\qquad
b_I(3)=0.4(0.3)+0.6(0.8)=0.60.
$$

| State | $i=1$ | $i=2$ | $i=3$ | $i=4$ |
|---|---:|---:|---:|---:|
| $B$ | 0.08896 | 0.248 | 0.40 | 1 |
| $I$ | 0.11808 | 0.184 | 0.60 | 1 |

At position 2, the suffix contains both W and S. Starting from B, it can first stay in B or switch to I:
$$
b_B(2)=\underbrace{0.8(0.7)(0.40)}_{\text{next state B}}+
\underbrace{0.2(0.2)(0.60)}_{\text{next state I}}=0.248.
$$
Each product has a transition, the W emission from the next state, and that state's probability of the final S. The factors $0.40$ and $0.60$ already sum over both choices for the final hidden state; the recurrence does not select a single suffix path.
:::

The suffix is more likely starting from $I$ at position 3, although the symbol at position 3 is $W$. That symbol is absent from the backward probability; its evidence enters through the forward factor.

## Combining the two directions

For `SSWS`, suppose we know there's an I at position 2. How many paths does that leave? We can get there along BI or II. Either one can be followed by BB, BI, IB or II. That's $2\times4=8$ complete paths.

Once we know we're in I, the probabilities for the rest of the sequence are the same for both prefixes [@compeau2015]. For example, to finish with BB and emit WS we have probability $0.4(0.7)(0.8)(0.3)=0.0672$. Including all four endings in the order listed above gives
$$
f_I(2)b_I(2)
=\underbrace{(0.024+0.192)}_{0.216}
\underbrace{(0.0672+0.0448+0.0144+0.0576)}_{0.184}.
$$
For instance, multiplying $0.192$ by $0.0672$ gives $0.0129024$, the joint probability of `IIBB` and `SSWS`. Expanding the whole product counts each path through I at position 2 exactly once.

In general, write a path through state $k$ at position $i$ as $u\,k\,u'$, where $u=\pi_1\ldots\pi_{i-1}$ and $u'=\pi_{i+1}\ldots\pi_n$.

::: {#thm-forward-backward-posterior}
## Forward-backward identity
For every position $i$ and state $k$,
$$
P(x,\pi_i=k)=f_k(i)b_k(i),\qquad
P(x)=\sum_k f_k(i)b_k(i).
$$
Consequently, $\gamma_k(i)=f_k(i)b_k(i)/P(x)$.
:::

::: {.proof}
Sketch. Given $\pi_i=k$, the Markov and emission assumptions make the suffix independent of the prefix, so each complete path probability is a prefix factor times a suffix factor, and the double sum over all pairs factors:
$$
\begin{aligned}
P(x,\pi_i=k)
&=\sum_{u}\sum_{u'}
\underbrace{P(x_1\ldots x_i,\ u\,k)}_{\text{prefix into }k}\,
\underbrace{P(x_{i+1}\ldots x_n,\ u'\mid\pi_i=k)}_{\text{suffix out of }k}\\
&=\Bigl[\sum_{u}P(x_1\ldots x_i,\ u\,k)\Bigr]\Bigl[\sum_{u'}P(x_{i+1}\ldots x_n,\ u'\mid\pi_i=k)\Bigr]
=f_k(i)\,b_k(i).
\end{aligned}
$$
Forward includes $x_i$ and backward starts at $x_{i+1}$, so no observation is counted twice. Summing over the mutually exclusive states $k$ gives $P(x)$, and dividing gives $\gamma_k(i)$.
:::

::: {#exm-posterior-ssws}
## Two answers at the last position
At position 2, $\gamma_I(2)=0.216(0.184)/0.060576\approx0.656$. With just SS we got $0.72$. Seeing the rest of the sequence, WS, made us a little less sure we were in an island at position 2.

| Position | Symbol | $P(I\mid x)$ | Most probable label |
|---|---|---:|---|
| 1 | S | 0.780 | I |
| 2 | S | 0.656 | I |
| 3 | W | 0.290 | B |
| 4 | S | 0.516 | I |

Choosing the largest posterior at each position gives $\texttt{IIBI}$. Viterbi gave $\texttt{IIBB}$. At the last position, all paths ending in $I$ together beat all paths ending in $B$, even though the strongest individual path ends in $B$.
:::

A 0.516 posterior is weak support for that last island label, and reporting the probability makes the weakness visible. The probability is conditional on our chosen emission and transition probabilities; it does not measure uncertainty about whether those assumptions are right.

@fig-forward-backward-path-groups draws the comparison responsible for the disagreement.

```{.python .execute}
#| label: fig-forward-backward-path-groups
#| echo: false
#| fig-width: 6
#| fig-height: 2.8
#| fig-cap: "Conditional probability mass of SSWS paths grouped by their final label. The red segment is the best complete path IIBB, while all I-ending paths together have slightly greater mass. A best path ending in B can coexist with a weak posterior preference for I at the final base."
#| fig-alt: "Two horizontal probability bars: B-ending paths total 0.484, including a red IIBB segment of 0.213; I-ending paths total 0.516. A vertical reference at 0.5 falls between the bar endpoints."
sequence_probability = 0.060576
best_path_mass = 0.0129024 / sequence_probability
end_B_mass = 0.0293184 / sequence_probability
end_I_mass = 0.0312576 / sequence_probability
fig, ax = plt.subplots()
ax.barh(1, best_path_mass, color=cf.EMPHASIS)
ax.barh(1, end_B_mass - best_path_mass, left=best_path_mass, color=cf.LIGHT)
ax.barh(0, end_I_mass, color="C0")
ax.text(best_path_mass / 2, 1, "IIBB", ha="center", va="center", color=cf.PAPER)
ax.text((best_path_mass + end_B_mass) / 2, 1, "other B paths",
        ha="center", va="center", fontsize=9)
ax.text(end_I_mass / 2, 0, "all I paths", ha="center", va="center", color=cf.PAPER)
for y, mass in [(1, end_B_mass), (0, end_I_mass)]:
    ax.text(mass + 0.025, y, f"{mass:.3f}", va="center", fontsize=9)
ax.axvline(0.5, color=cf.RULE, linewidth=0.8, linestyle=":")
ax.set(xlabel="Probability conditional on SSWS", xlim=(0, 1),
       yticks=[0, 1], yticklabels=["Ends in I", "Ends in B"])
plt.show()
```

::: {#def-posterior-decoding}
## Posterior decoding
Posterior decoding chooses $\widehat\pi_i=\arg\max_k\gamma_k(i)$ separately at each position.
:::

Suppose we get one point for each correct label. If we guess I at the last position, we get a point with probability $0.516$. Guessing B gives us a point with probability $1-0.516=0.484$. So on average we do a little better with I.

For labels $z_1,\ldots,z_n$, the expected score is $\sum_i\gamma_{z_i}(i)$. If we can choose the labels separately, we can maximize each term on its own. If the model forbids some transitions, those choices might give us an impossible path. Viterbi maximizes the probability of getting the *entire* path right.

### Expected island positions and boundary support

How many positions are in the island state? Let $N_I$ be that count. Give each position a 1 if the state is I and a 0 otherwise. At position 2, for instance, the average of that indicator given `SSWS` is about $1(0.656)+0(0.344)=0.656$. By *linearity of conditional expectation*, we can add the averages to get the average count,
$$
\mathbb E[N_I\mid x]=\sum_{i=1}^n\gamma_I(i).
$$
For SSWS, the displayed posteriors give approximately $0.780+0.656+0.290+0.516=2.242$ island positions. A noninteger expectation is natural: it averages the integer counts across possible paths. Viterbi reports two island positions and posterior decoding reports three; neither count is required to equal this average.

Uncertainty about a boundary involves two neighboring labels. For example, the probability of an I-to-B transition between positions 2 and 3 is
$$
P(\pi_2=I,\pi_3=B\mid x)
=\frac{f_I(2)a_{IB}e_B(W)b_B(3)}{P(x)}
=\frac{0.216(0.4)(0.7)(0.40)}{0.060576}
\approx0.399.
$$
This product joins a prefix ending in I, the specified transition and next emission, and the remaining suffix. It counts every complete path having that boundary. Multiplying the probabilities for the two positions separately, $\gamma_I(2)\gamma_B(3)$, would give about 0.466 and would incorrectly assume those labels are independent conditional on the observations.

An annotation can therefore report a likely region while assigning only moderate support to its exact endpoint. State posteriors describe positions; transition posteriors describe boundaries. Both sum over alternative paths rather than treating one decoded path as known.

## Computing and comparing the probabilities

We can check the calculation at every position in `SSWS`. Wherever we split the string, adding the two products $f_B(i)b_B(i)$ and $f_I(i)b_I(i)$ should give the same $P(x)=0.060576$. The function `forward_backward` returns both tables and $P(x)$. We use them to check this sum and compute the posteriors.

::: {.algorithm}
**Algorithm: forward-backward inference.**

**Input:** an HMM with states $Q$ and parameters $p$, $A$, $E$, and observations $x=x_1\ldots x_n$ with $n\ge 1$ and $P(x)>0$.

**Output:** forward and backward tables, sequence probability $P(x)$, and the state posteriors $\gamma_k(i)$.

1. `For` each $k\in Q$, $f_k(1)\leftarrow p_ke_k(x_1)$. `// initial × first emission`{.algorithm-comment}
2. `For` $i=2,\ldots,n$ and each $k\in Q$: `// scan left to right`{.algorithm-comment}
   a. $f_k(i)\leftarrow e_k(x_i)\sum_{\ell\in Q}f_\ell(i-1)a_{\ell k}$. `// sum over previous states`{.algorithm-comment}
3. $P(x)\leftarrow\sum_{k\in Q}f_k(n)$. `// add all final weights`{.algorithm-comment}
4. `For` each $k\in Q$, $b_k(n)\leftarrow 1$. `// empty suffix has weight 1`{.algorithm-comment}
5. `For` $i=n-1,n-2,\ldots,1$ and each $k\in Q$: `// scan right to left`{.algorithm-comment}
   a. $b_k(i)\leftarrow$ $\sum_{\ell\in Q}a_{k\ell}e_\ell(x_{i+1})b_\ell(i+1)$. `// sum over next states`{.algorithm-comment}
6. `For` $i=1,\ldots,n$:
   a. `For` each $k\in Q$, $\gamma_k(i)\leftarrow f_k(i)b_k(i)/P(x)$. `// state probability given x`{.algorithm-comment}
   b. In the worked example, `check` that $\sum_k\gamma_k(i)=1$ and $\sum_k f_k(i)b_k(i)=P(x)$ within floating-point tolerance. `// check probability totals`{.algorithm-comment}
7. `Return` the tables $f_k(i)$ and $b_k(i)$, $P(x)$, and $\gamma_k(i)$.
:::

```{.python .execute}
#| label: code-forward-backward
#| code-fold: true
#| code-summary: "forward_backward"
#| output: false
import math

def forward_backward(
    observations: str, states: list[str],
    initial: dict[str, float],
    transition: dict[str, dict[str, float]],
    emission: dict[str, dict[str, float]],
) -> tuple[list[dict[str, float]], list[dict[str, float]], float]:
    """Return forward and backward tables and the short-sequence likelihood."""
    if not observations:
        return [], [], 1.0
    forward = [{k: initial[k] * emission[k][observations[0]] for k in states}]
    for symbol in observations[1:]:
        column = {}
        for current in states:
            total = 0.0
            for previous in states:
                total += forward[-1][previous] * transition[previous][current]
            column[current] = emission[current][symbol] * total
        forward.append(column)

    backward = [{k: 1.0 for k in states} for _ in observations]
    for i in range(len(observations) - 2, -1, -1):
        for current in states:
            total = 0.0
            for following in states:
                total += (transition[current][following]
                          * emission[following][observations[i + 1]]
                          * backward[i + 1][following])
            backward[i][current] = total
    probability = sum(forward[-1].values())
    if probability == 0:
        raise ValueError("Impossible observations or numerical underflow.")
    return forward, backward, probability


states = ["B", "I"]
initial = {"B": 0.5, "I": 0.5}
transition = {"B": {"B": 0.8, "I": 0.2}, "I": {"B": 0.4, "I": 0.6}}
emission = {"B": {"S": 0.3, "W": 0.7}, "I": {"S": 0.8, "W": 0.2}}
forward, backward, probability = forward_backward(
    "SSWS", states, initial, transition, emission
)
posterior = []
for left, right in zip(forward, backward):
    cut_probability = sum(left[k] * right[k] for k in states)
    assert math.isclose(cut_probability, probability)
    column = {k: left[k] * right[k] / probability for k in states}
    assert math.isclose(sum(column.values()), 1.0)
    posterior.append(column)
probability, [round(column["I"], 3) for column in posterior]
```

### A disagreement inside a region

For `SSWS` the two methods disagreed at the very last base, where $b_k(4)=1$ and no later letter can weigh in. Is that why they disagreed? Try adding one more S to get `SSWSS`.

Now the most probable path is IIIII, with joint probability 0.005308416. With two S's on either side, the path stays in the island through the W. Let's check that middle W by extending the forward table one column and recomputing the backward table. We get
$$
P(x,\pi_3=B)=f_B(3)\,b_B(3)=0.10752(0.192)\approx0.020644,
\qquad
P(x,\pi_3=I)=f_I(3)\,b_I(3)=0.02928(0.336)\approx0.009838.
$$
These sum to $P(\texttt{SSWSS})=0.03048192$, so $\gamma_I(3)\approx0.323$ and positionwise decoding gives IIBII. IIIII alone holds more than half of the mass with I at position 3. The mass with B there is spread over 16 paths whose best member, IIBII at 0.004128768, loses to IIIII, yet together they outweigh the I paths about two to one. The two objectives can therefore disagree well away from the ends of a sequence.

```{.python .execute}
#| label: code-forward-backward-evidence
#| code-fold: true
#| code-summary: "Compare prefix and full-sequence state probabilities"
#| output: false
# Use forward_backward and the B/I model from the SSWS example.
observations = "SSWSS"
left, right, likelihood = forward_backward(
    observations, states, initial, transition, emission
)
filtered = []
smoothed = []
for prefix, suffix in zip(left, right):
    filtered.append(prefix["I"] / sum(prefix.values()))
    smoothed.append(prefix["I"] * suffix["I"] / likelihood)

print("Island probability from the prefix:", [round(value, 3) for value in filtered])
print("Island probability from the full sequence:", [round(value, 3) for value in smoothed])
```

```{.python .execute}
#| label: fig-forward-backward-evidence
#| echo: false
#| fig-cap: "Island-state probabilities for SSWSS using the observed prefix or the entire sequence. Later S observations raise support for I at the interior W, but that support remains below one half."
#| fig-alt: "Two curves over S S W S S compare normalized forward values with full posteriors. Both dip at the central W; the full posterior there is about 0.323, above the forward-only value about 0.214."
positions = list(range(1, len(observations) + 1))
fig, ax = plt.subplots()
ax.plot(positions, filtered, "o--", label="Observed prefix only")
ax.plot(positions, smoothed, "s-", label="Entire sequence")
ax.axhline(0.5, color=cf.RULE, linewidth=0.8)
ax.set_xticks(positions, [f"{i}\n{symbol}" for i, symbol in zip(positions, observations)])
ax.set(xlabel="Position and observed symbol", ylabel="Probability of island state I",
       ylim=(0, 1))
ax.legend()
plt.show()
```

At the last position the two curves meet: the prefix is the whole sequence, and every backward value is one. At earlier positions their separation measures how the remaining observations change the state probability under this model.

With $K=|Q|$ states, each table has $nK$ entries and each entry sums $K$ terms. Time is $\mathcal O(nK^2)$ and storage is $\mathcal O(nK)$. A likelihood alone needs only a rolling forward column and $\mathcal O(K)$ storage.

### Posteriors along a simulated sequence

Viterbi extended the last simulated island 11 bases into background. How sure was the model about those 11 labels? @fig-forward-backward-simulated plots $\gamma_I(i)$ alongside the true islands and the Viterbi path.

We use the same 300 positions and sticky transitions ($a_{BB}=0.98$, $a_{II}=0.95$, emissions unchanged) as in Lesson 11. Here $P(x)\approx5\times10^{-83}$ still fits in a Python float, so we can use the probabilities directly.

```{.python .execute}
#| label: code-forward-backward-simulated
#| code-fold: true
#| code-summary: "Simulate a sequence and compute its state posteriors"
#| output: false
import random

# Use forward_backward from the SSWS example with the sticky transitions.
def simulate_hmm(
    n: int,
    initial: dict[str, float],
    transition: dict[str, dict[str, float]],
    emission: dict[str, dict[str, float]],
    rng: random.Random,
) -> tuple[str, str]:
    """Draw observations and a hidden path of length n (as in Lesson 10)."""

    def draw(distribution: dict[str, float]) -> str:
        """Draw one outcome with the probabilities stored as values."""
        return rng.choices(list(distribution), weights=list(distribution.values()))[0]

    state = draw(initial)
    path = [state]
    observations = [draw(emission[state])]
    for _ in range(1, n):
        state = draw(transition[state])
        path.append(state)
        observations.append(draw(emission[state]))
    return "".join(observations), "".join(path)


sticky_transition = {"B": {"B": 0.98, "I": 0.02}, "I": {"B": 0.05, "I": 0.95}}
x_sim, path_sim = simulate_hmm(
    300, initial, sticky_transition, emission, random.Random(6)
)
left, right, likelihood = forward_backward(
    x_sim, states, initial, sticky_transition, emission
)
gamma_I = []
for prefix, suffix in zip(left, right):
    gamma_I.append(prefix["I"] * suffix["I"] / likelihood)

print(f"P(x) = {likelihood:.2g}; expected island positions = {sum(gamma_I):.1f}; "
      f"true island positions = {path_sim.count('I')}")
```

```{.python .execute}
#| label: fig-forward-backward-simulated
#| echo: false
#| fig-width: 6
#| fig-height: 2.8
#| fig-cap: "Posterior probability of the island state (blue) along the simulated sticky-variant sequence; shading marks the true islands and red bars the Viterbi islands. The posterior is near 0 or 1 where the letters are unambiguous and drops toward one half at boundaries, in W-rich islands, and in short S-rich stretches of background, places where the single Viterbi path draws sharp edges without showing any doubt."
#| fig-alt: "A blue curve over positions 1 to 300 between 0 and 1, with six light grey shaded intervals and six red bars above the curve near the top. The curve is near 1 inside most shaded intervals, near 0 between them, near 0.5 around positions 90 to 96 and 146 to 154, and between 0.55 and 0.7 at positions 264 to 273. A dotted line marks 0.5."
# (first, last) island intervals of this sequence's Viterbi path, from Lesson 11.
viterbi_islands = [(43, 64), (97, 105), (133, 145), (185, 202), (213, 229), (249, 273)]

positions = list(range(1, len(x_sim) + 1))
fig, ax = plt.subplots()
island = [i + 1 for i, state in enumerate(path_sim) if state == "I"]
ax.bar(island, 1.13, width=1, color=cf.LIGHT, linewidth=0)
for first, last in viterbi_islands:
    ax.plot([first - 0.5, last + 0.5], [1.08, 1.08],
            color=cf.EMPHASIS, linewidth=4, solid_capstyle="butt")
ax.plot(positions, gamma_I, color="C0")
ax.axhline(0.5, color=cf.RULE, linewidth=0.8, linestyle=":")
ax.set(xlim=(0.5, 300.5), ylim=(0, 1.13), yticks=[0, 0.5, 1],
       xlabel="Position", ylabel="P(island state | x)")
plt.show()
```

In islands made almost entirely of S, like positions 99 to 105, 134 to 145 and 249 to 262, the curve rises above 0.8 within a position or two of the boundary and stays there. In long stretches of background it stays near 0.

Look at the W-rich first half of the island at 215 to 228. The posterior stays between about 0.7 and 0.8. In short S-rich patches of background like 90 to 96 and 146 to 154, it hovers near one half. A small island and a chance cluster of S's in background explain those letters about equally well.

At each boundary the curve changes over several positions. The 11 background positions Viterbi added to the last island have island probabilities between about 0.56 and 0.87. You couldn't tell that from the single path. Summing the curve gives about 104 expected island positions, compared with 95 true island positions in the simulation.

### Stable sums in log space

For a long sequence the forward probabilities can get too small to store. We used logs for Viterbi, but now we have a sum inside the recurrence. How do we get the log of that sum if all we have are the logs of the individual terms?

We can undo each log, add, then take the log again. That's *log-sum-exp*, $\operatorname{LSE}(z)=\ln\sum_j e^{z_j}$. Write $F_k(i)=\ln f_k(i)$. Each term in the sum is
$$
f_\ell(i-1)a_{\ell k}=\exp\bigl(F_\ell(i-1)+\ln a_{\ell k}\bigr),
$$
so the forward update becomes
$$
F_k(i)=\ln e_k(x_i)+
\operatorname{LSE}_{\ell}\bigl(F_\ell(i-1)+\ln a_{\ell k}\bigr).
$$
Undoing the logs directly would give us the same tiny numbers we started with. Instead, for finite $m=\max_j z_j$, use
$$
\operatorname{LSE}(z)=\ln\sum_j e^{z_j}
=m+\ln\sum_j e^{z_j-m}.
$$
Factor $e^m$ out of the sum and then take its logarithm to obtain the second expression. Subtracting $m$ makes the largest exponent zero. If all entries are $-\infty$, the result is $-\infty$. The same identity stabilizes backward sums. Log posteriors are $F_k(i)+\ln b_k(i)-\ln P(x)$.

For $z=(-1000,-1000)$, direct exponentiation underflows; the stable answer is $-1000+\ln2$. Adding the two logs would give $-2000$, the log of a product, which answers the wrong question.

:::: {.callout-note collapse="true" title="Going deeper: learning from uncertain labels"}
With labeled paths, transition estimates use observed counts. Baum-Welch replaces those counts with expected counts under the current model. For example,
$$
\xi_{k\ell}(i)=
\frac{f_k(i)a_{k\ell}e_\ell(x_{i+1})b_\ell(i+1)}{P(x)}
$$
is the posterior probability of a particular transition. Sum over $i$ to estimate how often that transition was used, then normalize each source-state row. Emission counts similarly weight each observation by $\gamma_k(i)$.

Repeat inference and re-estimation. Exact unregularized updates do not decrease training likelihood, but can settle at a local optimum; the optimization proof is beyond this lesson. Better training likelihood alone does not establish better genome annotation. Initial parameters, state definitions, and held-out evaluation still matter.
::::

## Exercises

::: {#exr-forward-hand}
Compute forward and backward tables for $\texttt{SW}$. Check $P(x)$ at both cuts.
:::

::: {#exr-posterior-filter}
For $\texttt{SSWS}$, compute $P(\pi_3=I\mid x_1x_2x_3)$ by normalizing the forward column. Compare it with 0.290 and explain what information changes the answer.
:::

::: {#exr-forward-bug}
A backward implementation uses $e_k(x_i)$ in place of $e_\ell(x_{i+1})$. Identify which observation it counts twice when combined with the forward table.
:::

::: {#exr-forward-logsum}
Evaluate $\operatorname{LSE}(-1000,-1001)$ without directly exponentiating either input. Explain why replacing the sum by a maximum changes the inference.
:::

::: {#refs}
**References**
:::
