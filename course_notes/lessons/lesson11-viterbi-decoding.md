---
published: true
title: "Viterbi Decoding"
subtitle: "Lesson 11 · 2027-02-22 · Week 7"
nocite: |
  @durbin1998, @compeau2015
---

## Core question

Which map of island-like regions best explains the observed DNA?

```{.python .execute}
#| label: setup
#| echo: false
import sys

sys.path.insert(0, "../style")
import matplotlib.pyplot as plt
import coursefigs as cf
cf.use_style()
```

## The decoding problem

Suppose the assembled DNA reads `CGAC`. Do we put the first two bases in an island and the last two in background? Or could all four be in the same island? Either region can produce any of these bases. What we can ask is which annotation is most probable under our model [@compeau2015].

As in Lesson 10, write S for C or G and W for A or T. Our observations are $x=\texttt{SSWS}$. Our two possible states are background $B$ and island-like $I$, so $Q=\{B,I\}$ and $K=2$.

You might be tempted to label every S as I and every W as B. Then we'd have to leave the island for a single W and come right back. How likely are those two switches? *Viterbi decoding* takes both the transitions and the emissions into account to find a most probable complete path. We'll use much the same dynamic programming idea we used for alignment.

Recall the fixed illustrative parameters:
$$
p_B=p_I=0.5,\qquad
A=\begin{array}{c|cc}&B&I\\\hline B&0.8&0.2\\I&0.4&0.6\end{array},\qquad
E=\begin{array}{c|cc}&S&W\\\hline B&0.3&0.7\\I&0.8&0.2\end{array}.
$$
Here $p_k$ is the initial state probability, $a_{\ell k}$ is the probability of moving from $\ell$ to $k$, and $e_k(b)$ is the probability of observing $b$ in state $k$. Rows of $A$ are departure states; rows of $E$ are emitting states. The joint probability of observations and a proposed path is
$$
P(x,\pi)=p_{\pi_1}e_{\pi_1}(x_1)
\prod_{i=2}^n a_{\pi_{i-1}\pi_i}e_{\pi_i}(x_i).
$$
Given only $x$, decoding chooses the path with the largest such product.

::: {#def-viterbi-decoding}
## Decoding problem
**Input:** an HMM with states $Q$ and parameters $p$, $A$, $E$, and an observed sequence $x=x_1\ldots x_n$ with $P(x)>0$.

**Output:** a most probable hidden path, the *Viterbi path*
$$
\pi^*=\underset{\pi\in Q^n}{\operatorname{argmax}}\ P(x,\pi).
$$
:::

Here $Q^n$ means all length-$n$ paths. Read $\operatorname{argmax}$ as “which path gives us the largest value?” For instance, with `SSW` in Lesson 10 the maximum was $0.05376$ and the argmax was `IIB`.

Dividing every path's joint probability by the same $P(x)$ leaves the winner unchanged, so this also maximizes $P(\pi\mid x)=P(x,\pi)/P(x)$. With $K$ states we'd have $K^n$ paths to try, more than a million for the B/I model at $n=20$.

## Best prefixes

Remember how we drew an alignment as a path through the table $F(i,j)$? Let's draw a hidden path too. Make a grid, called a *trellis*, with one row per state and one column per position. For `SSWS` we have two rows and four columns. To draw `IIBB`, pick the I node in each of the first two columns and the B node in each of the last two.

An interior alignment cell had three possible predecessors, one for each kind of final column. Here we move one column to the right at every step and allow a transition from any state to any state [@compeau2015]. Taking logs lets us add up scores for the nodes and edges along the way, giving
$$
\ln P(x,\pi)=
\underbrace{\ln p_{\pi_1}+\ln e_{\pi_1}(x_1)}_{\text{first node}}
+\sum_{i=2}^{n}\Bigl[
\underbrace{\ln a_{\pi_{i-1}\pi_i}}_{\text{edge into column } i}
+\underbrace{\ln e_{\pi_i}(x_i)}_{\text{node in column } i}
\Bigr].
$$
We start with the score of the first node. Each time we move right, we add the score of the edge we took and the emission score of the node we reached. As in global alignment, we'd like to find the highest-scoring route by keeping just one best score per cell.

Why can we throw away the others? Suppose two paths, `BI` and `II`, have both gotten us to I at position 2. If we continue with B and emit W, both probabilities get multiplied by the very same number, $a_{IB}e_B(W)=0.4(0.7)$. The model has already forgotten how we got to I.

The same argument works for any continuation. Each transition depends only on the current state and each emission depends only on its own state. Multiplying by the same nonnegative factors can't put the worse prefix ahead. We can keep just the best prefix ending at each state and position.

::: {#def-viterbi-score}
## Viterbi score
For state $k$ at position $i$, define
$$
v_k(i)=
\max_{\pi_1,\ldots,\pi_{i-1}}
P(x_1\ldots x_i,\pi_1\ldots\pi_{i-1},\pi_i=k).
$$
It is the probability of the most likely partial path that emits $x_1\ldots x_i$ and ends in $k$.
:::

At the first position,
$$
v_k(1)=p_k e_k(x_1).
$$
For later positions, the previous state could be any $\ell\in Q$:
$$
v_k(i)=e_k(x_i)\max_{\ell\in Q}
\left[v_\ell(i-1)a_{\ell k}\right].
$$
For each previous state $\ell$, multiply its best prefix probability by the transition probability into $k$. Why does $e_k(x_i)$ sit outside the maximum? Every candidate route arrives at the same state $k$, so they all share that emission factor. We save the best history ending at $k$ and repeat this for every row. We haven't picked a single winner for the whole column.

A backpointer $\mathrm{ptr}_k(i)$ records which previous state $\ell$ attained the maximum for state $k$ at position $i$. The final maximum gives the best score, and following pointers backward reconstructs the path.

::: {.algorithm}
**Algorithm: Viterbi decoding.**

**Input:** an HMM with an ordered state set $Q$ and parameters $p$, $A$, $E$, and a nonempty sequence of observations $x=x_1\ldots x_n$.

**Output:** a path $\pi^*$ of maximum joint probability and its probability $P(x,\pi^*)$.

1. `For` each $k\in Q$, $v_k(1)\leftarrow p_ke_k(x_1)$. `// initial × first emission`{.algorithm-comment}
2. `For` $i=2,\ldots,n$ and each destination state $k\in Q$: `// fill left to right`{.algorithm-comment}
   a. $\mathrm{ptr}_k(i)\leftarrow$ a previous state $\ell$ that maximizes $v_\ell(i-1)a_{\ell k}$. Break ties by the supplied state order.
   b. $\ell^*\leftarrow\mathrm{ptr}_k(i)$. `// read the saved state`{.algorithm-comment}
   c. $v_k(i)\leftarrow v_{\ell^*}(i-1)a_{\ell^* k}e_k(x_i)$. `// extend the best prefix`{.algorithm-comment}
3. $\pi_n^*\leftarrow$ a state $k$ with largest $v_k(n)$, using the same tie rule. `// pick best final state`{.algorithm-comment}
4. $w\leftarrow v_{\pi_n^*}(n)$. `// read best path weight`{.algorithm-comment}
5. `If` $w=0$, stop and report that the model cannot emit $x$.
6. `For` $i=n,n-1,\ldots,2$, $\pi_{i-1}^*\leftarrow\mathrm{ptr}_{\pi_i^*}(i)$. `// follow backpointers`{.algorithm-comment}
7. `Return` $(\pi_1^*,\ldots,\pi_n^*)$ and $w$. `// path in sequence order`{.algorithm-comment}
:::

## A four-position trellis

For `SSWS`, is it worth leaving the island for that one W and then coming right back? Let's fill in the table with the B/I model from Lesson 10.

::: {#exm-viterbi-table}
## Filling the Viterbi table
At position 1,
$$
v_B(1)=0.5(0.3)=0.15,\qquad
v_I(1)=0.5(0.8)=0.4.
$$
For the second $S$,
$$
v_B(2)=0.3\max\{0.15(0.8),0.4(0.4)\}=0.048,
$$
$$
v_I(2)=0.8\max\{0.15(0.2),0.4(0.6)\}=0.192.
$$
At the W observation, the best route into background is
$$
v_B(3)=0.7\max\{0.048(0.8),0.192(0.4)\}=0.05376.
$$
It's twice as likely to stay in B as to switch from I to B. So why did I win? At position 2 the best path ending in I was already four times as likely as the best one ending in B. Including the transition gives
$$
\frac{0.192(0.4)}{0.048(0.8)}=4\left(\frac12\right)=2.
$$
Both paths emit W from B, so multiplying by $0.7$ leaves that ratio alone. Filling in the remaining entries gives

| state | $S$, $i=1$ | $S$, $i=2$ | $W$, $i=3$ | $S$, $i=4$ |
|---|---:|---:|---:|---:|
| $B$ | 0.150 | 0.048 | 0.053760 | **0.0129024** |
| $I$ | 0.400 | 0.192 | 0.023040 | 0.0110592 |

For the last S, the two destination scores compare different best histories:
$$
v_B(4)=0.3\max\{0.05376(0.8),0.02304(0.4)\}=0.0129024,
$$
$$
v_I(4)=0.8\max\{0.05376(0.2),0.02304(0.6)\}=0.0110592.
$$
The best route into B stays in B; the best route into I stays in I, giving the competing path IIII. The final maximum is in B. Following backpointers visits the state and position pairs $(B,4)$, $(B,3)$, $(I,2)$, and $(I,1)$, so $\pi^*=\texttt{IIBB}$. Direct multiplication gives $P(\texttt{SSWS},\texttt{IIBB})=0.0129024$.
:::

Once we've left the island for W, why don't we go back for the last S, even though $e_I(S)>e_B(S)$? Staying in B and emitting S gives a factor of $0.8(0.3)=0.24$. Switching back gives only $0.2(0.8)=0.16$.

```{.python .execute}
#| label: fig-viterbi-trellis
#| echo: false
#| fig-cap: "The Viterbi trellis for SSWS. Each circle holds the best path probability ending at that state and position; the red circles form the decoded path IIBB."
#| fig-alt: "A two-row, four-column trellis labeled B and I with observations S S W S above; a red path passes through I, I, B, B."
#| fig-width: 6
#| fig-height: 3
values = [
    [0.15, 0.048, 0.05376, 0.0129024],
    [0.4, 0.192, 0.02304, 0.0110592],
]
path = [(1, 0), (1, 1), (0, 2), (0, 3)]

fig, ax = plt.subplots()
backpointers = [
    ((1, 0), (0, 1)), ((1, 0), (1, 1)),
    ((1, 1), (0, 2)), ((1, 1), (1, 2)),
    ((0, 2), (0, 3)), ((1, 2), (1, 3)),
]
cf.trellis(
    ax, ["B", "I"], list("SSWS"), values,
    backpointers=backpointers, path=path,
)
plt.show()
```


::: {#exm-viterbi-greedy}
## Why we keep both states
For the shorter observation $\texttt{WSS}$, the two rows are

| State | $W$, $i=1$ | $S$, $i=2$ | $S$, $i=3$ |
|---|---:|---:|---:|
| $B$ | 0.35 | 0.084 | 0.02016 |
| $I$ | 0.10 | 0.056 | 0.02688 |

At position 2, the best path ending in I is BI, with probability $0.35(0.2)(0.8)=0.056$. It loses to BB at 0.084. But another S favors continuing in I: BII reaches $0.056(0.6)(0.8)=0.02688$, beating BBB at $0.084(0.8)(0.3)=0.02016$. Keeping only the column winner would discard BI before it could become the best complete path.
:::

```{.python .execute}
#| label: fig-viterbi-column-loser
#| echo: false
#| fig-cap: "Viterbi scores for WSS. The optimal path BII passes through the smaller entry in column 2, so a best prefix must be retained for each ending state."
#| fig-alt: "A two-row three-column trellis for W S S. Red nodes follow B, I, I; the middle I score 0.056 is smaller than the B score 0.084."
#| fig-width: 6
#| fig-height: 3
fig, ax = plt.subplots()
cf.trellis(
    ax, ["B", "I"], list("WSS"),
    [[0.35, 0.084, 0.02016], [0.10, 0.056, 0.02688]],
    backpointers=[((0, 0), (0, 1)), ((0, 0), (1, 1)),
                  ((0, 1), (0, 2)), ((1, 1), (1, 2))],
    path=[(0, 0), (1, 1), (1, 2)], fmt="{:.5g}",
)
plt.show()
```

### How several bases support a region

The transition probabilities express a biological modeling choice: region labels tend to persist. How much sequence evidence pays for entering and leaving an island? Consider $r\geq1$ S symbols between two positions whose labels are fixed to B. Compare labeling the whole run B with labeling it I. The flanking emissions and all factors outside the interval cancel, leaving
$$
\frac{P(\text{island candidate},x)}{P(\text{all-B candidate},x)}
=\frac{0.2(0.6)^{r-1}(0.4)}{(0.8)^{r+1}}
\left(\frac{0.8}{0.3}\right)^r
=\frac{2^{r-1}}{3}.
$$
For example, with three S's, the two candidate paths are `BIIIB` and `BBBBB`. The first takes one step into I, stays twice, then leaves. That's where the $0.2(0.6)^2(0.4)$ comes from. The second stays in B four times. Each S favors I by a factor of $0.8/0.3$.

For one, two and three S's the ratios are $1/3$, $2/3$ and $4/3$. Three S's together make the two switches worthwhile. We fixed both flanking labels here. Viterbi also tries different boundaries.

The same accounting runs in reverse inside an island. Put $r$ W symbols between two positions fixed to I, and compare keeping the whole run in I with dropping it into B:
$$
\frac{P(\text{all-I candidate},x)}{P(\text{gap candidate},x)}
=\frac{(0.6)^{r+1}}{0.4(0.8)^{r-1}(0.2)}
\left(\frac{0.2}{0.7}\right)^r .
$$
For one W the ratio is $(0.36/0.08)(2/7)\approx1.29$, so the island continues through a single W. For two W symbols it is $(0.216/0.064)(4/49)\approx0.28$, and the island breaks. With fixed flanks, then, an island under this model absorbs an isolated A or T but not two in a row.

## Log-space implementation

Multiplying probabilities worked fine for `SSWS`. Try it on a thousand bases. Even $0.25^{1000}$ is so small that a standard Python float rounds it to zero. This is called *underflow*. We'd lose the ability to compare paths if all their scores came out zero. Instead, store $V_k(i)=\ln v_k(i)$. The recurrence becomes
$$
V_k(i)=\ln e_k(x_i)+
\max_{\ell\in Q}\left[V_\ell(i-1)+\ln a_{\ell k}\right].
$$
Products become sums, and the maximizing path is unchanged because the logarithm is increasing. Initialization is $V_k(1)=\ln p_k+\ln e_k(x_1)$. The code stores the current scores and the previous-state choices needed for traceback.

```{.python .execute}
#| label: code-viterbi-decoding
#| code-fold: true
#| code-summary: "viterbi"
#| output: false
import math

def viterbi(
    observations: str,
    states: list[str],
    initial: dict[str, float],
    transition: dict[str, dict[str, float]],
    emission: dict[str, dict[str, float]],
) -> tuple[str, float]:
    """Return the Viterbi path and its natural-log joint probability."""
    if not observations:
        return "", 0.0

    def safe_log(probability: float) -> float:
        """Map an impossible event to negative infinity."""
        return -math.inf if probability == 0.0 else math.log(probability)

    scores = {
        state: safe_log(initial[state]) + safe_log(emission[state][observations[0]])
        for state in states
    }
    backpointers = []

    for symbol in observations[1:]:
        next_scores = {}
        pointers = {}
        for current in states:
            candidates = {
                previous: scores[previous]
                + safe_log(transition[previous][current])
                for previous in states
            }
            best_previous = max(candidates, key=candidates.get)
            next_scores[current] = (
                candidates[best_previous] + safe_log(emission[current][symbol])
            )
            pointers[current] = best_previous
        scores = next_scores
        backpointers.append(pointers)

    if all(score == -math.inf for score in scores.values()):
        raise ValueError("The model cannot emit this observation sequence.")

    final_state = max(scores, key=scores.get)
    path = [final_state]
    for pointers in reversed(backpointers):
        path.append(pointers[path[-1]])
    path.reverse()
    return "".join(path), scores[final_state]


states = ["B", "I"]
initial = {"B": 0.5, "I": 0.5}
transition = {
    "B": {"B": 0.8, "I": 0.2},
    "I": {"B": 0.4, "I": 0.6},
}
emission = {
    "B": {"S": 0.3, "W": 0.7},
    "I": {"S": 0.8, "W": 0.2},
}

path, log_probability = viterbi(
    "SSWS", states, initial, transition, emission
)
path, math.exp(log_probability)
```


@fig-viterbi-trellis shows ordinary probabilities for the hand calculation. In code, a zero probability becomes $-\infty$: adding it makes that candidate impossible, and a finite candidate always beats it. If every final score is $-\infty$, the model gives the observed sequence probability zero; returning an arbitrary path would conceal this failure.

## Correctness and cost

For `SSWS` we filled eight entries instead of scoring sixteen paths. For a hundred bases we'd fill just 200 entries instead of trying $2^{100}$ paths. Why is it safe to skip so many? Once two paths meet in the same state at the same position, following the same route from there multiplies both probabilities by the same factor.

::: {#thm-viterbi-correctness}
## Viterbi recurrence
For every position $i$ and state $k$, the recurrence computes the largest joint probability among all partial paths ending at $k$. Therefore
$$
\max_k v_k(n)=\max_{\pi\in Q^n}P(x,\pi).
$$
Following the stored maximizing predecessors returns a path attaining this value.
:::

::: {.proof}
Sketch. The claim holds at $i=1$ by initialization; assume it holds at $i-1$. Group the partial paths ending at $k$ by their previous state $\ell$. Each is a prefix ending at $\ell$ followed by the factor $a_{\ell k}e_k(x_i)$, which does not depend on the earlier states:
$$
\begin{aligned}
&\max_{\pi_1\ldots\pi_{i-1}}P(x_1\ldots x_i,\pi_1\ldots\pi_{i-1},\pi_i=k)\\
&\qquad=e_k(x_i)\max_{\ell\in Q}\Bigl[a_{\ell k}\max_{\pi_1\ldots\pi_{i-2}}P(x_1\ldots x_{i-1},\pi_1\ldots\pi_{i-2},\pi_{i-1}=\ell)\Bigr]\\
&\qquad=e_k(x_i)\max_{\ell\in Q}\bigl[a_{\ell k}\,v_\ell(i-1)\bigr].
\end{aligned}
$$
The inner maximum can move past the nonnegative factor because a better prefix ending at $\ell$ makes every continuation from $\ell$ better. The last line uses the assumption at $i-1$ and is the recurrence, so the claim holds at $i$, and by induction at $n$. Backpointers record the maximizing $\ell$ at each step.
:::

There are $nK$ table entries. Each entry considers $K$ previous states, one per incoming trellis edge, so the time cost is $\mathcal{O}(nK^2)$, proportional to the $K^2(n-1)$ edges of the trellis. Scores for only two columns require $\mathcal{O}(K)$ space. Reconstructing the path needs $\mathcal{O}(nK)$ stored backpointers.

### Validation by enumeration

Even with the right recurrence, we could have made a mistake in the code. On $\texttt{SSWS}$ we can check by scoring all 16 paths directly. The three largest joint probabilities are
$$
P(x,\texttt{IIBB})=0.0129024,\quad
P(x,\texttt{IIII})=0.0110592,\quad
P(x,\texttt{IIBI})=0.0086016.
$$

::: {.algorithm}
**Algorithm: check decoding by exhaustive paths.**

**Input:** a short observed sequence $x=x_1\ldots x_n$, the HMM parameters, and the Viterbi output.

**Output:** whether the largest joint probability over all paths matches the Viterbi output.

1. Let $\hat\pi$ be the path reported by Viterbi. `If` Viterbi returns a natural-log score $\hat W$, set $\hat w\leftarrow e^{\hat W}$. `Otherwise`, take $\hat w$ to be the reported joint probability. `// use probability scale`{.algorithm-comment}
2. `For` each $\pi\in Q^n$: `// enumerate all paths`{.algorithm-comment}
   a. $w_\pi\leftarrow p_{\pi_1}e_{\pi_1}(x_1)$. `// initial × first emission`{.algorithm-comment}
   b. `For` $i=2,\ldots,n$, $w_\pi\leftarrow w_\pi\cdot a_{\pi_{i-1}\pi_i}\cdot e_{\pi_i}(x_i)$. `// transition × emission`{.algorithm-comment}
3. Sort the paths by decreasing $w_\pi$. Let $w_{\max}$ be the first score. `// largest path weight`{.algorithm-comment}
4. `Return` whether $w_{\hat\pi}=w_{\max}$ and $\hat w=w_{\max}$, comparing computed probabilities within floating-point tolerance. `// tied best paths pass`{.algorithm-comment}
:::

```{.python .execute}
#| label: code-viterbi-enumeration
#| code-fold: true
#| code-summary: "Check Viterbi against exhaustive enumeration"
#| output: false
import itertools

# Use the model parameters and Viterbi result from the viterbi example.
observations = "SSWS"
ranked_paths = []
for labels in itertools.product(states, repeat=len(observations)):
    candidate = "".join(labels)
    probability = initial[labels[0]] * emission[labels[0]][observations[0]]
    for i in range(1, len(observations)):
        probability *= transition[labels[i - 1]][labels[i]]
        probability *= emission[labels[i]][observations[i]]
    ranked_paths.append((candidate, probability))
ranked_paths.sort(key=lambda item: item[1], reverse=True)
assert ranked_paths[0][0] == path
assert math.isclose(ranked_paths[0][1], math.exp(log_probability))
for candidate, probability in ranked_paths[:3]:
    print(candidate, round(probability, 10))
```

The dynamic program agrees with direct enumeration on this instance. Two additional checks catch boundary errors: a length-one sequence must return $\arg\max_k p_ke_k(x_1)$, and if each state deterministically emits its own symbol, the emissions must force the only compatible path.

## Decoding a simulated sequence

The four-position example shows the recurrence at work but cannot show whether decoding recovers regions; for that we need a sequence with known true labels. Lesson 10 simulated 300 positions from a sticky variant of the model, with $p$ and $E$ unchanged and transitions
$$
A_{\text{sticky}}=
\begin{array}{c|cc}
 & B&I\\\hline
B&0.98&0.02\\
I&0.05&0.95
\end{array}.
$$
The chunk below regenerates that sequence and decodes it with `viterbi` under the sticky transitions that generated it. For comparison, it also makes window calls in the spirit of Lesson 9: center a window of odd width $w$ at position $i$, add the emission log ratios of its symbols, and call position $i$ island when the total is positive:
$$
\Lambda_w(i)=\sum_{j=i-h}^{i+h}\log_2\frac{e_I(x_j)}{e_B(x_j)}>0,
\qquad h=\frac{w-1}{2}.
$$
Each S adds $\log_2(0.8/0.3)\approx1.42$ bits and each W adds $\log_2(0.2/0.7)\approx-1.81$ bits, so a window is called island when more than about 56% of its symbols are S; windows are truncated at the sequence ends.

```{.python .execute}
#| label: code-viterbi-simulated
#| code-fold: true
#| code-summary: "Simulate a sequence and compare Viterbi with window calls"
import random

# Decode the simulated observations with viterbi from the earlier example.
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


def window_calls(
    observations: str, width: int, emission: dict[str, dict[str, float]]
) -> str:
    """Label each position by the sign of its centered window's log ratio."""
    half = width // 2
    labels = []
    for i in range(len(observations)):
        window = observations[max(0, i - half):i + half + 1]
        score = 0.0
        for symbol in window:
            score += math.log2(emission["I"][symbol] / emission["B"][symbol])
        labels.append("I" if score > 0 else "B")
    return "".join(labels)


sticky_transition = {
    "B": {"B": 0.98, "I": 0.02},
    "I": {"B": 0.05, "I": 0.95},
}
x_sim, path_sim = simulate_hmm(
    300, initial, sticky_transition, emission, random.Random(6)
)
viterbi_sim, _ = viterbi(x_sim, states, initial, sticky_transition, emission)
rows = {
    "True states": path_sim,
    "Viterbi path": viterbi_sim,
    "Windows, w = 5": window_calls(x_sim, 5, emission),
    "Windows, w = 31": window_calls(x_sim, 31, emission),
}
```

```{.python .execute}
#| label: fig-viterbi-simulated
#| echo: false
#| fig-width: 6
#| fig-height: 2.8
#| fig-cap: "One simulated sequence of 300 positions from the sticky variant, decoded three ways. Ticks mark observed S symbols; grey bars and shading show the true island runs. Viterbi (red) recovers the six longer islands with nearly correct boundaries, while short windows (w = 5) flicker and call false islands and long windows (w = 31) miss or blur the shorter islands."
#| fig-alt: "Five rows over positions 1 to 300: tick marks for S symbols, then grey bars for true islands, red bars for the Viterbi path, and blue bars for window calls of width 5 and 31. Light grey shading behind all rows marks the true islands."
colors = [cf.RULE, cf.EMPHASIS, cf.SECOND, cf.SECOND]

fig, ax = plt.subplots()
true_island = [i + 1 for i, state in enumerate(path_sim) if state == "I"]
ax.bar(true_island, 6.1, bottom=-0.5, width=1, color=cf.LIGHT, linewidth=0)
s_positions = [i + 1 for i, symbol in enumerate(x_sim) if symbol == "S"]
ax.vlines(s_positions, 4.6, 5.4, color=cf.INK, linewidth=0.6)
# One row per labeling; each island position is a unit-width bar.
for row, (labels, color) in enumerate(zip(rows.values(), colors)):
    island = [i + 1 for i, label in enumerate(labels) if label == "I"]
    ax.bar(island, 0.6, bottom=2.7 - row, width=1, color=color, linewidth=0)
ax.set_yticks([5, 3, 2, 1, 0], ["Observed S"] + list(rows))
ax.tick_params(axis="y", length=0)
ax.spines["left"].set_visible(False)
ax.set(xlim=(0.5, 300.5), ylim=(-0.5, 5.6), xlabel="Position")
plt.show()
```

@fig-viterbi-simulated lines up all three answers with the true islands. Viterbi catches the six longer islands, usually within a few positions of their true endpoints, and every island it calls overlaps a real one. It misses the two-position island at the start and stretches the last island 11 positions into background, where 7 of those positions happened to emit S.

To see how reluctant the model is to switch, put the sticky transitions into our earlier comparison. For a run of $r$ S's with B on both sides, the ratio becomes
$$
\frac{0.02\,(0.95)^{r-1}(0.05)}{(0.98)^{r+1}}\left(\frac{0.8}{0.3}\right)^r,
$$
which first exceeds one at $r=8$. A short burst of S therefore cannot pay to open an island, while a long S-rich run can.

In the window method there's no penalty for switching labels. A window of width 5 reacts quickly to a few S symbols in a row. It splits one island in two and reports seven short islands in the background. At width 31 we avoid those extra switches, but the surrounding background now hides shorter islands. We miss the ones near positions 100 and 220 and almost all of the one at 183 to 202.

In the HMM, transition probabilities tell us how long we expect regions to last. We can put a boundary wherever the whole sequence supports it best.

Group consecutive equal labels to get intervals. For `IIBB`, positions 1 and 2 form the predicted island. The Viterbi row of @fig-viterbi-simulated gives six such intervals.

How much would you trust the last endpoint? It looks just as definite as a label in the middle of an island, even if several nearby endpoints fit almost equally well. Even for `SSWS`, the best path accounts for only $0.0129024/0.060576\approx21.3\%$ of the probability given the observations. Several of the other paths can agree on a label even if they disagree about where the island ends.

## Exercises

::: {#exr-viterbi-hand}
Fill both rows of the Viterbi table for $x=\texttt{SWS}$ and recover the path by traceback.
:::

::: {#exr-viterbi-log}
Recompute $v_B(2)$ and $v_I(2)$ in base-2 log space. Verify that the maximizing predecessors match @exm-viterbi-table.
:::

::: {#exr-viterbi-proof}
Explain why keeping only the largest score at each state is safe, but keeping only the largest score across all states at a position is not.
:::

::: {#exr-viterbi-sparse}
Suppose only $E$ of the $K^2$ state transitions have positive probability. State the time cost of Viterbi when the implementation visits only allowed transitions.
:::

::: {#refs}
**References**
:::
