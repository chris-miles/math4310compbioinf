---
published: true
title: "CpG Islands and Likelihood Ratios"
subtitle: "Lesson 9 · 2027-02-10 · Week 5"
nocite: |
  @durbin1998, @compeau2015
---

## Core question

Which stretches of DNA retain unusually many neighboring CG pairs?

```{.python .execute}
#| label: setup
#| echo: false
import math
import sys

sys.path.insert(0, "../style")
import matplotlib.pyplot as plt
import coursefigs as cf
cf.use_style()
```

## CpG islands

Suppose someone gives you a mammalian genome with none of the genes marked. Where would you start looking? Many genes have a nearby *promoter*, a stretch of DNA where the cell's machinery can start copying DNA into RNA. Some promoters lie in *CpG islands*, regions with unusually many CG pairs [@durbin1998]. That gives us a clue we can look for in the sequence itself [@compeau2015].

Why are CG pairs so scarce elsewhere? CpG means a C followed by a G along one strand. These two bases are neighbors along the DNA. The G paired with that C on the opposite strand doesn't count.

In vertebrates, the C of a CpG often carries a chemical modification called *methylation*. A methylated C is prone to mutate to T, so over many generations we lose CG pairs. Human DNA has about a quarter as many as we'd expect from the base frequencies. Many promoter regions escape this depletion [@compeau2015]. The islands typically span a few hundred to a few thousand bases [@durbin1998].

@fig-cpg-island-track shows what an island looks like along a stretch of DNA. The 1,000 bases are simulated from an island model and a background model, with one 300-base island placed around the start of a gene, and each tick marks a CG pair. Outside the shaded island, CG pairs are scattered tens of bases apart; inside it, they occur every few bases, and a count of CG pairs in a sliding 100-base window rises and falls with the island.

```{.python .execute}
#| label: code-cpg-simulate-track
#| code-fold: true
#| code-summary: "Simulate a DNA stretch with one CpG island"
#| output: false
import random

# The two synthetic chains introduced in "A synthetic CpG classifier" below.
plus_row = {"A": 0.2, "C": 0.3, "G": 0.3, "T": 0.2}
minus_row = {"A": 0.3, "C": 0.2, "G": 0.2, "T": 0.3}
transition_plus = {base: plus_row.copy() for base in "ACGT"}
transition_plus["C"] = {"A": 0.1, "C": 0.3, "G": 0.5, "T": 0.1}
transition_minus = {base: minus_row.copy() for base in "ACGT"}
transition_minus["C"] = {"A": 0.3, "C": 0.3, "G": 0.1, "T": 0.3}

# Draw each base from the previous base's row of the island chain inside
# positions 301 to 600 and of the background chain elsewhere.
length, island_start, island_end = 1000, 301, 600
rng = random.Random(1)
track = rng.choices("ACGT", k=1)
for position in range(2, length + 1):
    if island_start <= position <= island_end:
        row = transition_plus[track[-1]]
    else:
        row = transition_minus[track[-1]]
    track += rng.choices("ACGT", weights=[row[base] for base in "ACGT"], k=1)
track = "".join(track)

cg_starts = [i + 1 for i in range(length - 1) if track[i:i + 2] == "CG"]
centers = list(range(51, length - 49, 5))
window_counts = [track[c - 51:c + 49].count("CG") for c in centers]

print("background, positions 101-140:", track[100:140])
print("island,     positions 401-440:", track[400:440])
```

```{.python .execute}
#| label: fig-cpg-island-track
#| echo: false
#| fig-cap: "A simulated 1,000-base stretch with an island at positions 301 to 600 (shaded). Top: each tick is one CG pair, and the arrow marks an illustrative gene start. Bottom: number of CG pairs in a 100-base window centered at each position. CG pairs cluster inside the island and are sparse outside it."
#| fig-alt: "Two stacked panels sharing a position axis from 1 to 1000. The top panel has sparse vertical ticks outside a shaded band from 301 to 600 and dense ticks inside it, with a right-pointing arrow labeled gene start inside the band. The bottom panel shows a curve near 1 or 2 outside the band rising to about 20 inside it."
#| fig-width: 6
#| fig-height: 3.4
fig, axes = plt.subplots(2, 1, sharex=True, height_ratios=[1, 2])
for ax in axes:
    ax.axvspan(island_start - 0.5, island_end + 0.5, color=cf.LIGHT, zorder=0)
axes[0].vlines(cg_starts, 0, 1, color=cf.INK, linewidth=0.8)
axes[0].annotate("", xy=(560, 1.3), xytext=(470, 1.3),
                 arrowprops=dict(arrowstyle="-|>", color=cf.INK, lw=1))
axes[0].text(465, 1.3, "gene start", ha="right", va="center", fontsize=9)
axes[0].set(yticks=[], ylim=(0, 1.6))
axes[0].spines["left"].set_visible(False)
axes[1].plot(centers, window_counts)
axes[1].set(xlabel="Base position", ylabel="CG pairs per 100 bases")
plt.show()
```

| Simulated region | Positions | Sequence |
|---|---:|---|
| Background | 101–140 | `ATGAGCCCCGGCAAAGTTTTATGAAATAAGCAAGAATCCC` |
| Island | 401–440 | `TTCGAAGTAGTCGTCGGGTTTGACCGGAGGCGAGATTGCT` |

The background excerpt contains one CG pair, and the island excerpt contains five. If we have the genome sequence but no map of these regions, where should we look?

Our input is a stretch of consecutive bases in assembled DNA, called a *window*, together with its position in the genome. We want to score how closely a window resembles an island rather than surrounding sequence, then mark candidates for further study of gene regulation. The letters record neither methyl groups nor gene activity, so the score predicts a sequence feature; it does not measure methylation or show that a promoter is active.

Suppose we tried the independent-base model we already know. Look at `GCTA` and `CGTA`. They have the same base counts, so the model gives them the same probability. But only the second contains `CG`.

A first-order Markov chain lets us distinguish them by making each base's probability depend on the base right before it. When we used one transition table for the whole sequence, though, we gave G the same chance of following C everywhere. What if we made one table for islands and another for the rest of the DNA?

## Two models and one window

For training, suppose a separate annotation lists genomic intervals labeled island or background. We fit a first-order Markov chain to the DNA strings of each class, giving an island model $M_+$ and a background model $M_-$, and compare them on a new window $x=x_1\ldots x_n$.

As in Lesson 8, each chain has an initial distribution $q^\pm$ and a transition matrix $A^\pm$. Initial probabilities sum to one, and each transition row sums to one. We assume every parameter is strictly positive so both window likelihoods and their logarithms are defined.

::: {#def-log-likelihood-ratio}
## Log-likelihood ratio
The *log-likelihood ratio* of $M_+$ against $M_-$ for a window $x$ is
$$
S(x)=\log_2\frac{P(x\mid M_+)}{P(x\mid M_-)}.
$$
:::

Positive scores favor $M_+$ and negative scores favor $M_-$; a score of $r$ bits means a likelihood ratio of $2^r$. The ratio asks which model makes this exact window less surprising.

::: {#def-cpg-classification-problem}
## CpG window classification
**Input:** a window $x=x_1\ldots x_n$; island and background chains with initial distributions $q^+,q^-$ and transition matrices $A^+,A^-$; and a threshold $c$.

**Output:** the label island if $S(x)>c$, and background otherwise.
:::

At threshold zero, the classifier chooses the model with larger likelihood. For two first-order chains with positive parameters, the score is the initial-base log ratio plus one fixed score for each adjacent pair:
$$
S(x)=\log_2\frac{q^+_{x_1}}{q^-_{x_1}}
+\sum_{i=2}^{n}\log_2
\frac{a^+_{x_{i-1}x_i}}{a^-_{x_{i-1}x_i}}.
$$ {#eq-markov-ratio-adds}

::: {.proof}
Sketch. Each likelihood is a first-base probability times one transition probability per adjacent pair, so their ratio splits factor by factor:
$$
\frac{P(x\mid M_+)}{P(x\mid M_-)}
=\frac{q^+_{x_1}\prod_{i=2}^n a^+_{x_{i-1}x_i}}{q^-_{x_1}\prod_{i=2}^n a^-_{x_{i-1}x_i}}
=\frac{q^+_{x_1}}{q^-_{x_1}}\prod_{i=2}^{n}\frac{a^+_{x_{i-1}x_i}}{a^-_{x_{i-1}x_i}}.
$$
Taking $\log_2$ turns the product into the sum.
:::

For instance, in `ACG` the pairs `AC` and `CG` share the C. Why do we get to add their scores? We multiplied the probability of C given A by the probability of G given C in each chain. Taking logs of the ratios turns those products into sums, just as in Lesson 2. The Markov assumption is what lets us use just the preceding letter. We never needed the pairs themselves to be independent.

## A synthetic CpG classifier

Let's use numbers chosen for hand calculation. The background chain is the CG-depleted chain we simulated in Lesson 8. The island chain makes G especially likely after C. The two models also differ in how often they produce C and G overall.

For comparison, chains fitted to about 60,000 bases of labeled human DNA put G after C with probability 0.27 in islands and 0.08 elsewhere. That's $\log_2(0.27/0.08)\approx1.8$ bits of evidence per CG pair [@durbin1998, pp. 51–52].

$$
A^+=
\begin{array}{c|rrrr}
 & A&C&G&T\\\hline
A&.2&.3&.3&.2\\
C&.1&.3&.5&.1\\
G&.2&.3&.3&.2\\
T&.2&.3&.3&.2
\end{array}
\qquad
A^-=
\begin{array}{c|rrrr}
 & A&C&G&T\\\hline
A&.3&.2&.2&.3\\
C&.3&.3&.1&.3\\
G&.3&.2&.2&.3\\
T&.3&.2&.2&.3
\end{array}.
$$

We take $q_a^+=q_a^-=1/4$ for every base, so the initial term cancels. Write $\beta(a,b)=\log_2(a^+_{ab}/a^-_{ab})$ for a pair contribution. The resulting table is

| pair begins with | $A$ | $C$ | $G$ | $T$ |
|---|---:|---:|---:|---:|
| $A$ | -0.585 | 0.585 | 0.585 | -0.585 |
| $C$ | -1.585 | 0.000 | 2.322 | -1.585 |
| $G$ | -0.585 | 0.585 | 0.585 | -0.585 |
| $T$ | -0.585 | 0.585 | 0.585 | -0.585 |

Rows denote the first base of a pair and columns the second. A pair receives a positive contribution when it is more likely in the island model and a negative contribution when it is more likely in background. For example,
$$
\beta(C,G)=\log_2(0.5/0.1)=\log_2 5\approx2.322.
$$

The remaining C-row entries explain how that preference changes the whole model. CC contributes zero because both models give it probability 0.3. CA and CT each contribute $\log_2(0.1/0.3)\approx-1.585$ bits: these exits from C favor background. Outside the C row, the $\pm0.585$ scores reflect the models' differing base preferences. The score combines composition and order, with an additional effect specifically after C.

::: {#exm-cpg-two-windows}
## Equal composition, opposite classifications
For `GCTA`, the adjacent pairs are `GC`, `CT`, and `TA`:
$$
S(\texttt{GCTA})=0.585-1.585-0.585=-1.585.
$$
For `CGTA`, the pairs are `CG`, `GT`, and `TA`:
$$
S(\texttt{CGTA})=2.322-0.585-0.585=1.152.
$$
At threshold zero, the first window is background-like and the second island-like under these models. Their 2.737-bit score difference comes entirely from order because their base counts agree.
:::

@fig-cpg-order-evidence separates the contributions of the three neighboring pairs. Both windows contain one of each base, but putting G after C supplies a large positive contribution in the second window.

```{.python .execute}
#| label: fig-cpg-order-evidence
#| echo: false
#| fig-width: 6
#| fig-height: 3
#| fig-cap: "Pair contributions for GCTA and CGTA under the synthetic island and background chains. The red CG bar contributes log2(5) bits; changing order reverses the total score even though the two windows have identical base counts."
#| fig-alt: "Two bar plots with a shared bit scale. GCTA has contributions 0.585, minus1.585, minus0.585 for GC, CT, TA; CGTA has 2.322, minus0.585, minus0.585 for CG, GT, TA."
pair_ratios = {"GC": 1.5, "CT": 1 / 3, "TA": 2 / 3,
               "CG": 5, "GT": 2 / 3}
fig, axes = plt.subplots(1, 2, sharey=True)
for ax, window in zip(axes, ["GCTA", "CGTA"]):
    pairs = [window[i:i + 2] for i in range(len(window) - 1)]
    contributions = [math.log2(pair_ratios[pair]) for pair in pairs]
    colors = [cf.EMPHASIS if pair == "CG" else "C0" for pair in pairs]
    ax.bar(pairs, contributions, color=colors)
    ax.axhline(0, color=cf.RULE, linewidth=0.8)
    ax.set(xlabel="Neighboring pair", ylim=(-2, 2.7))
    ax.set_title(f"{window}: total {sum(contributions):.3f} bits")
axes[0].set_ylabel("Island-versus-background evidence (bits)")
for ax, label in zip(axes, ["A", "B"]):
    ax.text(-0.12, 1.04, label, transform=ax.transAxes,
            fontsize=11, fontweight="bold")
plt.show()
```

::: {#exm-cpg-threshold}
## The threshold changes the decision
For `CGTA`, the island model gives the window $2^{1.152}\approx2.22$ times the probability the background model gives it. That's enough to call it an island at threshold zero. If we set the threshold at two bits, we'd need a ratio larger than $2^2=4$, so we'd call the same window background.
:::

## Scoring windows

For `CGTA` we looked up three scores and added them. A 100-base window takes 99 pair lookups. We can use the same loop for either one, including the first base's contribution in case the two models start with different probabilities.

::: {.algorithm}
**Algorithm: score a window by log odds.**

**Input:** a nonempty window $x=x_1\ldots x_n$, positive island and background chain parameters $q^+,q^-,A^+,A^-$, and a threshold $c$ in bits.

**Output:** the log-likelihood ratio $S(x)$ and its window label.

1. $S\leftarrow\log_2(q^+_{x_1}/q^-_{x_1})$. `// score first base`{.algorithm-comment}
2. `For` $i=2,\ldots,n$: `// scan adjacent pairs`{.algorithm-comment}
   a. $s\leftarrow x_{i-1}$ and $t\leftarrow x_i$. `// read neighboring bases`{.algorithm-comment}
   b. $S\leftarrow S+\log_2(a^+_{st}/a^-_{st})$, using row $s$, column $t$ of each transition matrix. `// add log odds`{.algorithm-comment}
3. `If` $S>c$, `return` $S$ and “island”. `Otherwise`, `return` $S$ and “background”. `// label by threshold`{.algorithm-comment}
:::

```{.python .execute}
#| label: code-cpg-likelihood-score
#| code-fold: true
#| code-summary: "markov_log_ratio"
#| output: false
import math

def markov_log_ratio(
    sequence: str,
    initial_plus: dict[str, float],
    initial_minus: dict[str, float],
    transition_plus: dict[str, dict[str, float]],
    transition_minus: dict[str, dict[str, float]],
) -> float:
    """Return the base-2 log likelihood ratio of two chains."""
    if not sequence:
        return 0.0
    first = sequence[0]
    score = math.log2(initial_plus[first] / initial_minus[first])
    for previous, current in zip(sequence, sequence[1:]):
        numerator = transition_plus[previous][current]
        denominator = transition_minus[previous][current]
        score += math.log2(numerator / denominator)
    return score

plus_row = {"A": 0.2, "C": 0.3, "G": 0.3, "T": 0.2}
minus_row = {"A": 0.3, "C": 0.2, "G": 0.2, "T": 0.3}
transition_plus = {base: plus_row.copy() for base in "ACGT"}
transition_plus["C"] = {"A": 0.1, "C": 0.3, "G": 0.5, "T": 0.1}
transition_minus = {base: minus_row.copy() for base in "ACGT"}
transition_minus["C"] = {"A": 0.3, "C": 0.3, "G": 0.1, "T": 0.3}
initial_plus = {base: 0.25 for base in "ACGT"}
initial_minus = initial_plus.copy()

threshold = 0
for sequence in ["GCTA", "CGTA"]:
    score = markov_log_ratio(
        sequence,
        initial_plus,
        initial_minus,
        transition_plus,
        transition_minus,
    )
    label = "island" if score > threshold else "background"
    print(f"{sequence}: {score:.3f} bits, {label}")
```

One length-$w$ window costs $\mathcal{O}(w)$ time: it has one initial-base contribution and $w-1$ pair contributions.

## Likelihood ratios and prior odds

Suppose `CGTA` is about twice as likely under the island model. Would you call it an island if you knew almost all the windows you were looking at came from background?

As in Lesson 2, we need the *prior* $P(M_+)$, the fraction of island windows we'd expect to see given how we sampled them, before we look at their letters. The *posterior* $P(M_+\mid x)$ is the probability after seeing this window. Bayes' rule gives
$$
\frac{P(M_+\mid x)}{P(M_-\mid x)}
=\frac{P(x\mid M_+)}{P(x\mid M_-)}
\frac{P(M_+)}{P(M_-)}.
$$
Both posterior probabilities have the same denominator $P(x)$, so it cancels. If the two kinds of mistake cost us the same, we should pick the more probable class. For an island, that means the posterior odds have to exceed one. Substituting $2^{S(x)}$ for the likelihood ratio gives
$$
2^{S(x)}\frac{P(M_+)}{P(M_-)}>1
\quad\Longleftrightarrow\quad
2^{S(x)}>\frac{P(M_-)}{P(M_+)}.
$$

Taking $\log_2$ of both sides gives us the threshold in bits,
$$
S(x)>\log_2\frac{P(M_-)}{P(M_+)}.
$$
If islands are rare, the right side is positive, and a window needs stronger sequence evidence to overcome the prior odds. In practice, the threshold can instead be selected on validation data to meet a desired false-positive rate.

For example, suppose one window in ten comes from an island. We start with odds of 1 to 9. For `CGTA`, the exact likelihood ratio is $20/9$, so the new odds are $(1/9)(20/9)=20/81$. That's 20 island windows for every 81 background windows, or an island probability of $20/(20+81)\approx0.198$. The letters nearly doubled the probability, and we'd still choose background.

## Evidence accumulates along the sequence

A four-base window provides only three pair contributions. To see how evidence builds up over a longer stretch, score the simulated sequence of @fig-cpg-island-track one pair at a time. Write $S_i=S(x_1\ldots x_i)$ for the score of the prefix that ends at position $i$. Because our initial distributions are equal, @eq-markov-ratio-adds gives
$$
S_1=0,
\qquad
S_i=S_{i-1}+\beta(x_{i-1},x_i)\quad(i\geq2).
$$
Each step adds the table entry for the newest adjacent pair, so plotting $S_i$ against $i$ draws a walk whose steps are the pair contributions.

::: {.algorithm}
**Algorithm: accumulate evidence along a sequence.**

**Input:** a nonempty sequence $x=x_1\ldots x_n$ and the positive chain parameters $q^+,q^-,A^+,A^-$.

**Output:** $S_i$, the score in bits of each prefix $x_1\ldots x_i$.

1. $S_1\leftarrow\log_2(q^+_{x_1}/q^-_{x_1})$. This is zero for the equal initial distributions used here. `// score first base`{.algorithm-comment}
2. `For` $i=2,\ldots,n$: `// scan adjacent pairs`{.algorithm-comment}
   a. $s\leftarrow x_{i-1}$ and $t\leftarrow x_i$. `// read neighboring bases`{.algorithm-comment}
   b. $\beta(s,t)\leftarrow\log_2(a^+_{st}/a^-_{st})$. `// transition log odds`{.algorithm-comment}
   c. $S_i\leftarrow S_{i-1}+\beta(s,t)$. `// update the prefix score`{.algorithm-comment}
3. `Return` $(S_1,\ldots,S_n)$. `// keep every prefix score`{.algorithm-comment}
:::

```{.python .execute}
#| label: code-cpg-cumulative-evidence
#| code-fold: true
#| code-summary: "Accumulate pair contributions along the simulated stretch"
#| output: false
# Use track from the island simulation, and initial probabilities and
# transition matrices from the markov_log_ratio example.
prefix_scores = [math.log2(initial_plus[track[0]] / initial_minus[track[0]])]
for previous, current in zip(track, track[1:]):
    contribution = math.log2(transition_plus[previous][current]
                             / transition_minus[previous][current])
    prefix_scores.append(prefix_scores[-1] + contribution)

for label, first, last in [("background", 1, island_start - 1),
                           ("island", island_start, island_end),
                           ("background", island_end, length)]:
    slope = (prefix_scores[last - 1] - prefix_scores[first - 1]) / (last - first)
    print(f"{label} positions {first}-{last}: {slope:+.3f} bits per base")
```

```{.python .execute}
#| label: fig-cpg-cumulative-evidence
#| echo: false
#| fig-cap: "Prefix score S_i along the simulated stretch of the opening figure; the shaded interval is the island. The walk falls through background, climbs inside the island, and falls again, so its slope shows which chain explains the local pairs better."
#| fig-alt: "A jagged line against base position from 1 to 1000. It falls through the first 300 positions, rises inside a shaded band from 301 to 600, then falls again to position 1000."
fig, ax = plt.subplots()
ax.axvspan(island_start - 0.5, island_end + 0.5, color=cf.LIGHT, label="Island")
ax.plot(range(1, length + 1), prefix_scores)
ax.axhline(0, color=cf.RULE, linewidth=0.8)
ax.set(xlabel="Base position i", ylabel="Prefix score $S_i$ (bits)")
ax.legend()
plt.show()
```

Why does the walk fall in background and climb in the island? Suppose the previous base is $a$ and the next base is drawn from row $a$ of the background chain. The expected contribution of the new pair is
$$
\sum_{b}a^-_{ab}\,\beta(a,b)
=\sum_{b}a^-_{ab}\log_2\frac{a^+_{ab}}{a^-_{ab}}
\leq 0 .
$$
This is @thm-background-log-odds again, applied to two rows of our tables. Averaging a log ratio under the distribution in its denominator gives at most zero, with equality only when the rows agree. Swapping the two chains reverses the sign, so the average step in an island is nonnegative.

Try the C row by hand. In background, A, C, G and T follow C with probabilities $0.3,0.3,0.1,0.3$. Weight each pair's score by how often we'd see it,
$$
0.3(-1.585)+0.3(0)+0.1(2.322)+0.3(-1.585)\approx-0.719.
$$
So on average we lose $0.719$ bit after C, compared with just $0.117$ bit after A, G or T. In an island we gain $0.844$ bit after C and $0.117$ bit otherwise.

To get the average slope, we need to know how often we start a step at C. In an island every row gives C probability $0.3$. In background we get C with probability $0.3$ after C and $0.2$ otherwise. If the long-run fraction of C's is $f$, the next base has to be C that same fraction of the time. So
$$
f=0.3f+0.2(1-f),\qquad 0.9f=0.2,\qquad f=2/9.
$$
Weighting the steps gives us the slopes in bits per base,
$$
\begin{aligned}
\text{background:}\quad &\tfrac29(-0.719)+\tfrac79(-0.117)\approx-0.25,\\
\text{island:}\quad &0.3(0.844)+0.7(0.117)\approx+0.34.
\end{aligned}
$$
Compare that with our simulation. The two background stretches have slopes $-0.285$ and $-0.275$, and the island has slope $+0.392$ bit per base.

::: {.callout-note title="Key idea"}
The log-likelihood ratio of two Markov chains is a walk with one step per adjacent pair. It drifts upward where the island chain explains the pairs better and downward where the background chain does, and a window's score is the walk's rise across that window.
:::

The height $S_i$ scores the whole prefix $x_1\ldots x_i$, which may span several regions, so a positive height is not a label for base $i$; location is carried by the slope. The walk also need not rise at every island base, because CA and CT still favor background there. Only the trend reflects the balance of evidence.

### Window length

To decide whether to call a window an island, we want to know how far the walk climbed *within that window*. For bases 2 through 4, subtracting $S_2$ from $S_4$ keeps the steps for pairs $(2,3)$ and $(3,4)$ and drops $(1,2)$. In general, with equal initial distributions,
$$
S(x_i\ldots x_j)=S_j-S_i .
$$
We call a window an island if the walk climbs more than $c$ bits across it. A window of $w$ bases contains $w-1$ adjacent pairs, so it takes $w-1$ steps. Inside a single region, that puts the expected score near $+0.34(w-1)$ bits in an island and $-0.25(w-1)$ in background. The gap grows in proportion to $w$. Individual steps range from $-1.585$ to $+2.322$ bits, so a short window can land on the wrong side of the threshold by chance.

@fig-cpg-window-calls shows the label at the center of each window for $c=0$. At $w=20$ we mistakenly call 47 background windows islands, each with at least one CG. We also miss 18 island windows.

What happens if we use 100 bases? We still get six false island calls and miss ten island windows. But look where we make all 16 mistakes. Every misclassified window is centered within ten bases of a boundary. A window centered that close to the boundary includes a good bit of both regions, so the label depends on which side contributes more evidence.

```{.python .execute}
#| label: code-cpg-window-calls
#| code-fold: true
#| code-summary: "Call islands from prefix-score differences"
#| output: false
# Use prefix_scores from the cumulative evidence example.
def window_calls(width: int, threshold: float) -> tuple[list[float], list[bool]]:
    """Return the center and island call of every window of the given width."""
    centers, calls = [], []
    for i in range(1, length - width + 2):
        j = i + width - 1
        window_score = prefix_scores[j - 1] - prefix_scores[i - 1]
        centers.append((i + j) / 2)
        calls.append(window_score > threshold)
    return centers, calls

calls_by_width = {}
for width in (20, 100):
    centers, calls = window_calls(width, threshold=0)
    calls_by_width[width] = centers, calls
    false_calls, missed = 0, 0
    for center, is_island in zip(centers, calls):
        inside = island_start <= center <= island_end
        false_calls += is_island and not inside
        missed += inside and not is_island
    print(f"w = {width}: {false_calls} background windows called island, "
          f"{missed} island windows called background")
```

```{.python .execute}
#| label: fig-cpg-window-calls
#| echo: false
#| fig-cap: "Island calls at threshold 0 for every window of 20 and of 100 bases along the simulated stretch, each drawn at its window's center, beneath the true island. Short windows produce scattered false calls; long windows remove them but cannot place the island boundaries exactly."
#| fig-alt: "Three horizontal strips over positions 1 to 1000. The top strip, labeled true island, is filled from 301 to 600. The middle strip, labeled 20-base windows, is filled mostly across the island with a few gaps and has several thin slivers outside it. The bottom strip, labeled 100-base windows, is one filled interval close to 301 to 600."
#| fig-width: 6
#| fig-height: 2.2
fig, ax = plt.subplots()
positions = list(range(1, length + 1))
truth = [island_start <= i <= island_end for i in positions]
ax.fill_between(positions, -0.35, 0.35, where=truth, color=cf.INK, step="mid")
labels = ["true island"]
for row, (width, (centers, calls)) in enumerate(calls_by_width.items(), start=1):
    ax.fill_between(centers, -row - 0.35, -row + 0.35, where=calls,
                    color="C0", step="mid")
    labels.append(f"{width}-base windows")
ax.set_yticks([0, -1, -2], labels)
ax.set(xlabel="Base position", xlim=(1, length))
ax.spines["left"].set_visible(False)
ax.tick_params(axis="y", length=0)
plt.show()
```

Our short windows are sensitive to chance clusters of CG pairs. As we add bases, the average scores for the two kinds of windows pull apart faster than the spread in each score grows. But a 100-base window can include 50 bases of each kind, and whichever label we pick for the whole window will be wrong for half the bases. Overlapping windows can even give one base both labels [@compeau2015].

We'd like windows short enough to fit inside the islands we're looking for, which vary from a few hundred to a few thousand bases. No single width works well everywhere.

## Estimation and evaluation

So far we've picked the numbers in the two tables by hand. Given labeled DNA, we'd estimate them separately. For instance, to fill in the C row of the island table, count what follows C *inside the labeled islands*. Adding a pseudocount $\alpha>0$ to each entry gives
$$
\widehat a^{+}_{ab}
=\frac{n^{+}_{ab}+\alpha}
{\sum_c n^{+}_{ac}+4\alpha},
$$
and similarly for the background. Here $n^+_{ab}$ counts occurrences of adjacent pair $ab$ in island-labeled training fragments; the denominator counts all departures from $a$. Do not count pairs across separate fragments, where adjacency is unknown. Pseudocounts give unseen transitions positive probability; initial distributions likewise need positive estimates to keep the full score finite.

Suppose we slide a 100-base window over by one base. The two windows share 99 letters. If we put one in the training set and the other in the test set, we're testing on almost exactly what we trained on. This can make accuracy look better than it is. Set aside entire chromosomes or long genomic regions for testing, and choose the threshold before looking at the test set.

At that threshold, a *confusion matrix* counts true positives (TP), false positives (FP), true negatives (TN) and false negatives (FN). *Sensitivity* is the fraction of island windows we found, $TP/(TP+FN)$. *Specificity* is the fraction of background windows we correctly called background, $TN/(TN+FP)$. Report both.

::: {#exm-cpg-confusion}
## Evaluating a chosen threshold
Suppose a held-out set contains 20 labeled island windows and 80 background windows. At one threshold, the classifier detects 16 islands, misses 4, and incorrectly calls 8 background windows islands. Then
$$
\text{sensitivity}=\frac{16}{20}=0.80,
\qquad
\text{specificity}=\frac{72}{80}=0.90.
$$
Of the 100 windows, 88 were classified correctly, giving accuracy 0.88; the specificity of 0.90 describes only the background windows.
:::

Raising the threshold can remove false positives, but it can also turn true positives into false negatives.

The labels used for fitting define the target, and the model sees only adjacent pairs. Longer motifs, promoter context, and experimental methylation measurements would require additional information.

## Exercises

::: {#exr-cpg-table}
Recompute the four entries in row $C$ of the log-odds table. Explain why $CC$ contributes zero bits.
:::

::: {#exr-cpg-score}
Compute $S(\texttt{AAAA})$ and classify it at thresholds $-2$, $0$, and $1$ bit.
:::

::: {#exr-cpg-prior}
Suppose $P(M_+)=0.1$ and $P(M_-)=0.9$. Derive the Bayes threshold in bits and classify `CGTA`.
:::

::: {#exr-cpg-window-boundary}
A 100-base window straddles an island boundary, with a fraction $f$ of its pairs inside the island. Using the long-run slopes $+0.34$ and $-0.25$ bit per base, find the value of $f$ at which the expected window score is zero. Where, relative to the true boundary, will the centers of the first island calls tend to fall?
:::

::: {#exr-cpg-leakage}
A 500-base region is converted to all overlapping 100-base windows and the windows are randomly split. Explain why this is data leakage and propose a valid split.
:::

::: {#refs}
**References**
:::
