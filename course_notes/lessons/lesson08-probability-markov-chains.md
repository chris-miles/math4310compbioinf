---
published: true
title: "Probability and Markov Chains for DNA"
subtitle: "Lesson 8 · 2027-02-08 · Week 5"
nocite: |
  @durbin1998, @compeau2015
---

## Core question

When do neighboring DNA bases matter for a sequence model?

```{.python .execute}
#| label: setup
#| code-fold: true
#| code-summary: "Setup: imports and figure style"
import sys

sys.path.insert(0, "../style")
import matplotlib.pyplot as plt
import coursefigs as cf
cf.use_style()
```

## Sequences as random variables

Here are the first 60 bases of the bacteriophage phiX174 genome as stored in the [course FASTA file](../data/phix174-NC_001422.1.fasta):

```text
GAGTTTTATCGCTTCCATGACGCAGAAGTTAACACTTTCGGATATTTCTGATGAGTCGAA
```

When we estimated how often a $k$-mer would repeat by chance, we assumed the bases were independent. How well does that assumption work for a word as short as CG? A C followed by G on the same strand is called a *CpG*. We can count these because adjacent letters in the file are neighbors along the DNA.

In the human genome, about 42% of the bases are G or C, roughly 21% each. If the letters were independent, we'd expect about $0.21\times0.21\approx4.4\%$ of neighboring pairs to be CG. We actually see about 1% [@compeau2015].

Chemical modification of C and its subsequent conversion to T help explain the shortage. Some GC-rich stretches, called *CpG islands*, retain more CG pairs. They often lie near gene starts, so finding them can help us locate DNA involved in controlling gene activity [@durbin1998, pp. 48–49].

Does a region contain many CG neighbors simply because it contains many C and G bases, or does their order supply additional evidence? Consider the toy strings `ACGCG` and `AGCCG`. Each contains one A, two C bases, and two G bases, but the first has two CG pairs and the second has one. A model that uses only individual base frequencies assigns them the same probability. A model that uses the preceding base can distinguish them.

```{.python .execute}
#| label: fig-probability-same-counts-neighbors
#| echo: false
#| fig-cap: "Two strings have identical base counts but different numbers of adjacent CG pairs, marked by underlines. Base composition alone loses the order that a neighboring-base model needs."
#| fig-alt: "ACGCG has underlines below positions two to three and four to five; AGCCG has one underline below positions four to five."
#| fig-width: 6
#| fig-height: 1.8
fig, axes = plt.subplots(1, 2)
cf.sequence_windows(axes[0], "ACGCG", word="CG", label="x")
cf.sequence_windows(axes[1], "AGCCG", word="CG", label="y")
plt.show()
```

Our input is contiguous assembled DNA, because joining separate reads would invent neighbors that the experiment never observed. We will compare two kinds of model for such a string, independent bases and a first-order Markov chain, and simulate from both to see which can produce a CG deficit.

A genome file contains one observed string, whereas a probability model describes a whole collection of strings that could have been observed and assigns each a probability. That lets us ask whether an observed pattern is ordinary or surprising under specific assumptions. We write a *random sequence* as $X=X_1X_2\ldots X_n$: each $X_i$ is a *random variable* whose value is a letter of $\Sigma=\{A,C,G,T\}$, determined when the model draws a sequence. Lowercase $x=x_1x_2\ldots x_n$ denotes one resulting string, such as the string in the file.

::: {#def-probability-model}
## Probability model
A probability model on length-$n$ strings assigns each $x\in\Sigma^n$ a number $P(X=x)$ such that
$$
P(X=x)\geq 0
\qquad\text{and}\qquad
\sum_{x\in\Sigma^n}P(X=x)=1.
$$
:::

We abbreviate $P(X=x)$ as $P(x)$. If the file says `ACGCG`, we already know the five letters. We're asking how often our model would give us `ACGCG` if we used it to generate five letters over and over.

::: {#def-conditional-probability}
## Conditional probability
An *event* is a condition on the random outcome, such as "the second base is G." For events $A$ and $B$ with $P(B)>0$, the *conditional probability* of $A$ given $B$ is
$$
P(A\mid B)=\frac{P(A\cap B)}{P(B)}.
$$
Equivalently, $P(A\cap B)=P(A\mid B)P(B)$. Repeated application gives the chain rule
$$
P(x_1,\ldots,x_n)=P(x_1)\prod_{i=2}^n P(x_i\mid x_1,\ldots,x_{i-1}).
$$
:::

Conditional probabilities have a counting interpretation. Generate a very long sequence from a model that uses the same rule at every position and can move from any letter to any other, and look only at the positions whose preceding base is C. Among those positions, the fraction holding G approaches $P(X_i=G\mid X_{i-1}=C)$:
$$
P(X_i=G\mid X_{i-1}=C)\approx
\frac{\#\{i:\ x_{i-1}=C \text{ and } x_i=G\}}{\#\{i:\ x_{i-1}=C\}}.
$$
For instance, in `AGCCG` the pairs starting with C are `CC` and `CG`. One of the two ends in G, so the fraction is $1/2$. Why divide by 2 instead of 4? We were given that the first letter of the pair is C. The denominator $P(B)$ in the definition does the same job of restricting which cases we count. The numerator $P(A\cap B)$ is the probability of both events happening.

What does the chain rule look like for `ACG`? First ask for `AC`, then ask for G given that we already have `AC`. We can break up `AC` the same way,
$$
\begin{aligned}
P(\texttt{ACG})
&=P(\texttt{AC})\,P(X_3=G\mid X_1=A,X_2=C)\\
&=P(X_1=A)\,P(X_2=C\mid X_1=A)\,P(X_3=G\mid X_1=A,X_2=C).
\end{aligned}
$$
We haven't assumed anything about independence yet. But at position 3 there are already $4^2=16$ possible two-letter histories, and at position $i$ there are $4^{i-1}$. How much of that history do we need to keep?

## Independent and identically distributed bases

Let's try ignoring all the previous bases. If G has probability $q_G$, we use that same number whether the previous two letters were `AC`, `TT` or anything else.

::: {#def-iid-sequence-model}
## iid sequence model
In an *independent and identically distributed* (iid) model, every position has the same base probabilities $q_b=P(X_i=b)$ and the positions are independent. Therefore
$$
P(x)=\prod_{i=1}^{n}q_{x_i}.
$$
:::

Independence means that learning the earlier letters does not change the probabilities at the next position:
$$
P(X_i=b\mid X_1=x_1,\ldots,X_{i-1}=x_{i-1})=q_b
$$
So in a long iid sequence we'd expect about the same fraction of G's after C as anywhere else. In the chain rule we can replace each conditional probability by $q_b$, and “identically distributed” means the same four $q_b$ values work at every position. For two neighbors we get
$$
P(X_{i-1}=a,\ X_i=b)=q_aq_b,
$$
which is how we got our prediction of 4.4% for CG.

::: {#exm-iid-sequence}
## Likelihood under an iid model
Consider the synthetic model $q_A=q_T=0.3$ and $q_C=q_G=0.2$. For $x=\texttt{ACGCG}$,
$$
P(x)=0.3(0.2)(0.2)(0.2)(0.2)=0.00048.
$$
Changing the order to `AGCCG` leaves the probability unchanged because the model sees only base counts.
:::

::: {#def-likelihood}
## Likelihood
For fixed observed data $x$, the *likelihood* of model parameters $\theta$ is $L(\theta;x)=P_\theta(x)$.
:::

Probability and likelihood use the same number with different quantities held fixed. A probability model fixes $\theta$ and compares possible strings. A likelihood calculation fixes $x$ and compares parameter values or models. Likelihoods need not sum to one across models.

## First-order Markov chains

Our iid model gave `ACGCG` and `AGCCG` exactly the same probability. But the first has two CG pairs and the second has one. To let G be more or less likely after a C, we only need to remember one letter.

::: {#def-first-order-markov-chain}
## First-order Markov chain
A *time-homogeneous first-order Markov chain* uses the same transition probabilities at every position and satisfies, for conditioning events of positive probability,
$$
P(X_i=b\mid X_1=x_1,\ldots,X_{i-1}=a)
=P(X_i=b\mid X_{i-1}=a)=a_{ab}.
$$
The transition matrix $A=(a_{ab})$ has nonnegative entries and each row sums to one. With initial probabilities $q_b=P(X_1=b)$,
$$
P(x)=q_{x_1}\prod_{i=2}^{n}a_{x_{i-1}x_i}.
$$
:::

The simplification is in the conditioning. For a three-letter string, the chain rule and the Markov assumption give
$$
P(\texttt{ACG})
=P(X_1=A)\,P(X_2=C\mid X_1=A)\,P(X_3=G\mid X_1=A,X_2=C)
=q_A\,a_{AC}\,a_{CG}.
$$
The last factor forgets the A because only the current base C matters. Every prefix ending in C uses the same C row, so four rows replace a probability table for every possible history. Equal rows recover iid when the initial distribution also equals that common row.

::: {.callout-note title="Key idea"}
The chain rule writes the probability of any string as a product of next-base probabilities. A first-order Markov chain keeps only the previous base in each condition, so a $4\times4$ transition table and the first-base probabilities determine the probability of every DNA string.
:::

::: {#exm-markov-sequence}
## One sequence under two models
Use the initial probabilities from @exm-iid-sequence, $q=(0.3,0.2,0.2,0.3)$ in A, C, G, T order, and the synthetic transition matrix below. Rows give the current base and columns the next base.

| current | $A$ | $C$ | $G$ | $T$ |
|---|---:|---:|---:|---:|
| $A$ | 0.3 | 0.2 | 0.3 | 0.2 |
| $C$ | 0.2 | 0.3 | 0.4 | 0.1 |
| $G$ | 0.2 | 0.3 | 0.3 | 0.2 |
| $T$ | 0.2 | 0.2 | 0.3 | 0.3 |

For $x=\texttt{ACGCG}$, start with $q_A=0.3$. The next letter is C, so look in row A, column C to get $0.2$. Now we're at C, so we switch to row C to find the probability of G. Reading off `AC`, `CG`, `GC` and `CG` in order gives
$$
P_{\mathrm{MC}}(x)=0.3(0.2)(0.4)(0.3)(0.4)=0.00288.
$$
Both times a G follows a C we use $0.4$ instead of the iid model's $0.2$. For the C after G we use $0.3$ instead of $0.2$. So our chain gives this string $2\times2\times1.5=6$ times the iid probability.
:::

## Log-likelihoods

Sequence probabilities become too small for ordinary floating-point arithmetic. Even $0.25^{1000}\approx 10^{-602}$ is below the smallest positive number represented by a standard Python `float`.

The *log-likelihood* $\ell(\theta;x)=\log P_\theta(x)$ avoids the problem. For a Markov chain it is a sum,
$$
\log P(x)=\log q_{x_1}+\sum_{i=2}^{n}\log a_{x_{i-1}x_i}.
$$

The logarithm converts products into sums and preserves order. Base 2 reports evidence in bits; the natural logarithm is common in software. For the example, $\log_2(0.00288/0.00048)=\log_2 6\approx2.585$ bits.

::: {.algorithm}
**Algorithm: score a sequence under a Markov chain.**

**Input:** a sequence $x=x_1\ldots x_n$, initial probabilities $q$, and a transition matrix $A$.

**Output:** the natural-log likelihood $\ln P(x)$.

1. `If` $n=0$, `return` $0$. `// ln(1) for no bases`{.algorithm-comment}
2. `If` $q_{x_1}=0$, `return` $-\infty$. `// impossible first base`{.algorithm-comment}
3. $\ell\leftarrow\ln q_{x_1}$. `// score the first base`{.algorithm-comment}
4. `For` $i=2,\ldots,n$: `// visit adjacent pairs`{.algorithm-comment}
   a. $p\leftarrow a_{x_{i-1}x_i}$. `// previous → current base`{.algorithm-comment}
   b. `If` $p=0$, `return` $-\infty$. `// impossible transition`{.algorithm-comment}
   c. $\ell\leftarrow\ell+\ln p$. `// add the transition score`{.algorithm-comment}
5. `Return` $\ell$. `// total log-likelihood`{.algorithm-comment}
:::

```{.python .execute}
#| label: code-probability-markov-score
#| code-fold: true
#| code-summary: "Score a sequence under a Markov chain"
#| output: false
import math

def markov_log_likelihood(
    sequence: str,
    initial: dict[str, float],
    transition: dict[str, dict[str, float]],
) -> float:
    """Return the natural-log likelihood under a Markov chain."""
    if not sequence:
        return 0.0
    if initial[sequence[0]] == 0:
        return -math.inf
    score = math.log(initial[sequence[0]])
    for previous, current in zip(sequence, sequence[1:]):
        probability = transition[previous][current]
        if probability == 0:
            return -math.inf
        score += math.log(probability)
    return score

initial = {"A": 0.3, "C": 0.2, "G": 0.2, "T": 0.3}
transition = {
    "A": {"A": 0.3, "C": 0.2, "G": 0.3, "T": 0.2},
    "C": {"A": 0.2, "C": 0.3, "G": 0.4, "T": 0.1},
    "G": {"A": 0.2, "C": 0.3, "G": 0.3, "T": 0.2},
    "T": {"A": 0.2, "C": 0.2, "G": 0.3, "T": 0.3},
}

markov_log_likelihood("ACGCG", initial, transition)
```

Using the initial distribution and transition matrix from @exm-markov-sequence, the Python check gives $\ln(0.00288)\approx-5.850$ for `ACGCG`.

## Estimating a chain

Where did the numbers in the table come from? So far we've made them up. To estimate them from data, we use a *training sequence* and save a separate *held-out sequence* to see how well we predict new data.

In `ACGCG`, we used the factor $a_{CG}$ twice, so we could write it as $a_{CG}^2$. In general, if $a$ is followed by $b$ a total of $n_{ab}$ times in the training sequence, we get $n_{ab}$ copies of $a_{ab}$. Grouping the factors gives
$$
P(x)=q_{x_1}\prod_{a,b\in\Sigma}a_{ab}^{n_{ab}},\qquad
\log P(x)=\log q_{x_1}+\sum_{a\in\Sigma}\,\sum_{b\in\Sigma}n_{ab}\log a_{ab}.
$$
Each row of $A$ appears in its own inner sum, so the rows can be fitted one at a time.

::: {#def-chain-estimation}
## Estimating a transition matrix
**Input:** training DNA sequences from the population being modeled, kept as separate records.

**Output:** the transition matrix $A$, each row a probability distribution, that maximizes the likelihood of the training transitions.
:::

The natural answer is the counting ratio from the start of the lesson, the fraction of departures from $a$ that go to $b$. For every row with at least one observed transition, it is the maximum-likelihood estimate:
$$
\widehat a_{ab}=\frac{n_{ab}}{\sum_{c\in\Sigma}n_{ac}}.
$$

::: {.proof}
Sketch. Fix a row $a$ with $N=\sum_b n_{ab}>0$, observed proportions $r_b=n_{ab}/N$, and observed bases $S=\{b:n_{ab}>0\}$. Replacing $r$ by any probability row $u$ that is positive on $S$ changes that row's term in the log-likelihood by
$$
\sum_{b\in S}n_{ab}\ln u_b-\sum_{b\in S}n_{ab}\ln r_b
=N\sum_{b\in S}r_b\ln\frac{u_b}{r_b}
\le N\sum_{b\in S}r_b\Bigl(\frac{u_b}{r_b}-1\Bigr)
=N\Bigl(\sum_{b\in S}u_b-1\Bigr)\le0.
$$
We used $\ln t\le t-1$ from Lesson 2 with $t=u_b/r_b$. Multiplying through by $r_b$ gives $u_b-r_b$. The $r_b$'s sum to one over $S$ because $S$ includes every base we observed after $a$. The proposed row $u$ might put some probability outside $S$, so its sum over $S$ is at most one.

A row that assigns probability zero to an observed transition gives likelihood zero, so no row beats $r$. A row with no observations is undetermined.
:::

Try this on `ACGCGT`. The pairs are `AC`, `CG`, `GC`, `CG`, `GT`. Both times we see C, G comes next, so $\widehat a_{CG}=1$. Would you rule out `CA` on the basis of two observations? That's what a zero in the A column would do.

One way around this is to add one *pseudocount* to each entry before dividing. Now the C row has counts $(1,1,3,1)$ in A, C, G, T order. So $\widehat a_{CG}=(2+1)/(2+4)=0.5$, and the probability of A after C is $1/6$.

### Transition counts and sequence boundaries

Can our chain tell apart every ordering of the letters? Try `ACAGA` and `AGACA`. Both start with A and use AC, CA, AG and GA once each. Their likelihoods agree because we're multiplying the same factors in a different order.

When fitting separate sequence records, keep their boundaries: records `ACG` and `TAC` supply AC twice, CG once, and TA once. Concatenating them invents a GT pair between unrelated endpoints. Each record also needs its own initial-base factor.

## Simulation

So far we've used a table to score a DNA sequence. We can also go the other way and generate DNA from the table. That lets us check which patterns the model produces on its own. Try it first with `initial` and `transition` from the scoring code for @exm-markov-sequence.

::: {.algorithm}
**Algorithm: simulate a Markov chain.**

**Input:** an initial distribution $q$, a transition matrix $A$, and a length $n\geq0$.

**Output:** a random sequence $X_1\ldots X_n$ drawn from the chain.

1. `If` $n=0$, `return` the empty sequence.
2. Draw the first base $X_1$ from $q$.
3. `For` $i=2,\ldots,n$: `// generate the rest`{.algorithm-comment}
   a. $s\leftarrow X_{i-1}$. `// use the previous base`{.algorithm-comment}
   b. Draw $X_i$ from row $s$ of $A$, so that base $b$ has probability $a_{sb}$.
4. `Return` $X_1\ldots X_n$. `// one chain sample`{.algorithm-comment}
:::

```{.python .execute}
#| label: code-probability-markov-simulate
#| code-fold: true
#| code-summary: "Simulate a Markov chain"
import random

def simulate_markov_chain(
    n: int,
    initial: dict[str, float],
    transition: dict[str, dict[str, float]],
    rng: random.Random,
) -> str:
    """Simulate a length-n sequence from a first-order chain."""
    if n < 0:
        raise ValueError("Length must be nonnegative.")
    if n == 0:
        return ""
    alphabet = list(initial)
    sequence = rng.choices(alphabet, weights=[initial[base] for base in alphabet], k=1)
    while len(sequence) < n:
        row = transition[sequence[-1]]
        sequence.extend(rng.choices(alphabet, weights=[row[base] for base in alphabet], k=1))
    return "".join(sequence)

rng = random.Random(0)
print("One simulated sequence (30 bases)")
print(simulate_markov_chain(30, initial, transition, rng))
```

Scoring and simulation take $\mathcal{O}(n)$ time because each new base requires one transition lookup or draw.

### Does a simulation reproduce neighboring-base structure?

A GC-rich sequence can contain many CG pairs even if its positions are independent. To separate order from composition, let $f(a)$ be the fraction of positions holding base $a$ and $f(ab)$ the fraction of adjacent pairs equal to $ab$. Independence predicts that a pair is $ab$ with probability $q_aq_b$, so the ratio
$$
R(ab)=\frac{f(ab)}{f(a)f(b)}
$$
compares the observed frequency of the pair with the frequency predicted from composition alone. A ratio near one is consistent with independence for this pair; above one indicates enrichment and below one depletion.

Let's test whether $R(ab)$ picks up the shortage of CG pairs. Start with the iid model in @exm-iid-sequence, where $q_A=q_T=0.3$ and $q_C=q_G=0.2$. Change just what happens after C. Cut the probability of G in half to $0.1$ and give the other $0.1$ to C so the row still sums to one. The C row is now $(0.3,0.3,0.1,0.3)$ in A, C, G, T order. Every other row still equals $q$.

Simulate $N=10{,}000$ bases from each model and check all sixteen ratios. A length-$N$ string has $N$ positions and $N-1$ adjacent pairs, so divide the base counts by $N$ to get $f(a)$ and the pair counts by $N-1$ to get $f(ab)$.

```{.python .execute}
#| label: code-probability-neighbor-ratio
#| code-fold: true
#| code-summary: "Compute adjacent-pair ratios for two models"
#| output: false
def pair_ratios(sequence: str) -> dict[str, float]:
    """Return f(ab) / (f(a) f(b)) for every ordered pair of DNA bases."""
    n = len(sequence)
    pair_counts = {}
    for previous, current in zip(sequence, sequence[1:]):
        pair = previous + current
        pair_counts[pair] = pair_counts.get(pair, 0) + 1
    ratios = {}
    for a in "ACGT":
        for b in "ACGT":
            observed = pair_counts.get(a + b, 0) / (n - 1)
            expected = (sequence.count(a) / n) * (sequence.count(b) / n)
            ratios[a + b] = observed / expected
    return ratios

iid_row = {"A": 0.3, "C": 0.2, "G": 0.2, "T": 0.3}
iid_rows = {base: iid_row.copy() for base in "ACGT"}
depleted_rows = {base: iid_row.copy() for base in "ACGT"}
depleted_rows["C"] = {"A": 0.3, "C": 0.3, "G": 0.1, "T": 0.3}

rng = random.Random(1)
iid_ratios = pair_ratios(simulate_markov_chain(10000, iid_row, iid_rows, rng))
chain_ratios = pair_ratios(simulate_markov_chain(10000, iid_row, depleted_rows, rng))

print("R(CG): iid", round(iid_ratios["CG"], 2), "chain", round(chain_ratios["CG"], 2))
```

```{.python .execute}
#| label: fig-probability-neighbor-ratio
#| echo: false
#| fig-cap: "Observed-to-expected ratio R(ab) for all sixteen adjacent pairs in 10,000 simulated bases from the iid model and from the chain with a depleted C row. Only the chain dips at CG (red); dividing by composition removes the effect of how common C and G are, so the dip measures order."
#| fig-alt: "Grouped bars for sixteen pairs AA through TT with a dotted reference line at one. Blue iid bars all lie near one. Orange chain bars lie near one except a red CG bar near 0.5 and a CC bar near 1.4."
#| fig-width: 6
#| fig-height: 3
pairs = list(iid_ratios)
chain_colors = [cf.EMPHASIS if pair == "CG" else "C1" for pair in pairs]
fig, ax = plt.subplots()
ax.bar([i - 0.2 for i in range(16)], iid_ratios.values(), 0.4, label="iid model")
ax.bar([i + 0.2 for i in range(16)], chain_ratios.values(), 0.4,
       color=chain_colors, label="depleted C row")
ax.axhline(1, color=cf.RULE, linestyle=":", linewidth=1)
ax.set_xticks(range(16), pairs, fontfamily=cf.MONO)
ax.set(xlabel="Adjacent pair ab", ylabel="Observed / expected, R(ab)")
ax.legend()
plt.show()
```

In the iid sequence every ratio stays near one. In the chain, CG drops to about one half and CC rises because we gave C the probability we took from G. Why did the other ratios move by about ten percent when we left the other rows alone? We've made G a little rarer and C a little more common overall. That affects the denominator too.

Even in a GC-rich region, we'd expect $R(CG)$ near one if the bases were independent. In human DNA the numbers we started with give $R(CG)\approx1/4.4\approx0.23$. G follows C even less often, relative to its overall frequency, than in our simulation.

### Training fit and prediction

Suppose we fit an iid model and a Markov chain to one training string. Which predicts new DNA better? Compare their log-likelihoods on the same held-out sequence. When comparing across lengths, divide by the number of bases, since even a good model usually gives a longer string a smaller probability.

A chain has four transition rows to estimate, while iid has one base distribution. Unrestricted maximum likelihood cannot give the chain a worse training fit, because choosing identical rows recovers iid. Better training fit can still mean worse prediction: with little data, the extra rows can learn chance patterns instead of reproducible neighboring-base structure, and only a held-out sequence reveals the difference.

::: {#exm-markov-held-out}
## Fit both models, then predict
Use the synthetic training string `ACGCGT` and set aside `AGCCGA` before fitting. Add one pseudocount to each base count for the iid model and to each transition count for the chain. The base counts are $(1,2,2,1)$ in A, C, G, T order, giving $\widehat q=(0.2,0.3,0.3,0.2)$. The smoothed transition rows are:

| current | $A$ | $C$ | $G$ | $T$ |
|---|---:|---:|---:|---:|
| $A$ | $1/5$ | $2/5$ | $1/5$ | $1/5$ |
| $C$ | $1/6$ | $1/6$ | $3/6$ | $1/6$ |
| $G$ | $1/6$ | $2/6$ | $1/6$ | $2/6$ |
| $T$ | $1/4$ | $1/4$ | $1/4$ | $1/4$ |

No departure from T was observed, so its row is determined entirely by the pseudocounts. Use $\widehat q$ as the initial distribution for both models to isolate the effect of transition probabilities. For example, the held-out chain probability is
$$
P_{\mathrm{MC}}(\texttt{AGCCGA})
=\frac15\frac15\frac26\frac16\frac36\frac16
=\frac1{5400}.
$$
An iid model can use the same scoring function by repeating $\widehat q$ in every transition row.

```{.python .execute}
#| label: code-markov-held-out
#| code-fold: true
#| code-summary: "Score training and held-out sequences"
#| output: false
fitted_initial = {"A": 0.2, "C": 0.3, "G": 0.3, "T": 0.2}
fitted_transition = {
    "A": {"A": 1/5, "C": 2/5, "G": 1/5, "T": 1/5},
    "C": {"A": 1/6, "C": 1/6, "G": 3/6, "T": 1/6},
    "G": {"A": 1/6, "C": 2/6, "G": 1/6, "T": 2/6},
    "T": {"A": 1/4, "C": 1/4, "G": 1/4, "T": 1/4},
}
iid_transition = {}
for base in fitted_initial:
    iid_transition[base] = fitted_initial.copy()

for label, sequence in [("training", "ACGCGT"), ("held-out", "AGCCGA")]:
    iid_score = markov_log_likelihood(sequence, fitted_initial, iid_transition)
    chain_score = markov_log_likelihood(sequence, fitted_initial, fitted_transition)
    print(label, round(iid_score / len(sequence), 3),
          round(chain_score / len(sequence), 3))
```

Compare the natural-log likelihood per base for each sequence and model.

| sequence | iid | chain |
|---|---:|---:|
| training `ACGCGT` | −1.339 | −1.018 |
| held-out `AGCCGA` | −1.339 | −1.432 |
:::

Larger (less negative) values mean more probability assigned to the observed string. Notice how the winner flips once we leave the training set. The chain fits `ACGCGT` better. But look at the CC in `AGCCGA`. Our C row came from just two departures from C, both to G. It gives C after C probability $1/6$, compared with $0.3$ under iid.

We're estimating sixteen probabilities from five transitions. With genomic data, we need representative training regions and separate evaluation regions to see whether modeling neighbors actually improves prediction.

The first-order assumption retains transition counts but loses longer patterns, such as three-base coding units or a recurring sequence pattern (a *motif*) whose important bases are several positions apart. We've also used the same transition matrix everywhere. That gives G the same chance of following C inside a CpG island as outside it.

## Exercises

::: {#exr-markov-hand-score}
Compute the iid and Markov probabilities of `CGCG` using @exm-markov-sequence. Give the likelihood ratio and its base-2 logarithm.
:::

::: {#exr-markov-estimation}
Estimate a transition matrix from `ACACGTC` using one pseudocount per cell. Show the four entries in the $C$ row and verify that they sum to one.
:::

::: {#exr-iid-as-markov}
Suppose all four rows of a Markov chain are identical. Does knowing the current base help you predict the next one? Write out the probability of `ACG` when the initial distribution is that same row. Sketch why you get the iid formula for any sequence.
:::

::: {#exr-markov-validation}
State two tests for `markov_log_likelihood`: one using a length-one sequence and one using a chain with identical rows. Give the expected result of each.
:::

::: {#exr-markov-phix-ratios}
Read the phiX174 genome from [`data/phix174-NC_001422.1.fasta`](../data/phix174-NC_001422.1.fasta) and compute $R(ab)$ for all sixteen pairs. Is CG depleted in this bacteriophage? Which pairs depart most from one, and what do those departures say about an iid model for this genome?
:::

::: {#refs}
**References**
:::
