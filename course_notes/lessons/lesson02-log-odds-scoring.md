---
published: true
title: "Log-Odds Scoring"
subtitle: "Lesson 2 · 2027-01-13 · Week 1"
nocite: |
  @durbin1998, @compeau2015
---

## Core question

How much evidence does a match provide when matching bases can occur by chance?

```{.python .execute}
#| label: setup
#| code-fold: true
import sys

sys.path.insert(0, "../style")
import matplotlib.pyplot as plt
import coursefigs as cf

cf.use_style()
```

## Matches can occur by chance

Suppose we have DNA sequences from two organisms and want to ask whether their similarity points to a common ancestor. If one comes from a gene whose function we don't know, a match to a well-studied relative can suggest a role to test.

Sequencing gives us reads, and assembly stitches overlapping reads into longer strings. For now, let's take two equal-length segments whose positions are already lined up with no gaps. We could just count matches, or use Lesson 1's unit edit costs that treat every substitution the same. Neither tells us how much agreement unrelated sequences would produce by chance, or how much weight a specific pair of letters deserves.

For example, suppose the paired segments are
$$
\begin{array}{c}
\texttt{AAGAAAAACA}\\
\texttt{AAAAAAAAGA}
\end{array}
$$
with eight A/A matches and two mismatches. At $+1$ per match and $-1$ per mismatch, we'd give this pair 6 points. But what if both sequences are mostly A?

Suppose a quarter of the letters in each sequence are A. We'd expect an A in the top row a quarter of the time. If the two draws are *independent*, seeing that A tells us nothing about the bottom row. So we'd expect an A in the bottom row in a quarter of *those* columns. That's why we multiply, getting $(1/4)(1/4)=1/16$.

Each axis in @fig-log-odds-chance-pair represents one draw. The red area gives the chance of A/A. Raise the A frequency to $0.8$ and that chance jumps to $0.8^2=0.64$. An A/A match should count for less here.

```{.python .execute}
#| label: fig-log-odds-chance-pair
#| echo: false
#| fig-cap: "Each square represents all outcomes of two independent base draws; red marks A/A outcomes. Raising the A frequency from one quarter to 0.8 enlarges the chance-match area from one sixteenth to 0.64, so an A/A match carries less evidence against an A-rich background."
#| fig-alt: "Two unit squares divided into A and other outcomes along each axis. The red lower-left A/A area occupies one sixteenth of the left square and 64 percent of the right square."
#| fig-width: 6
#| fig-height: 3
fig, axes = plt.subplots(1, 2)
cf.independent_pair_area(axes[0], 0.25)
cf.independent_pair_area(axes[1], 0.8)
axes[0].set_title("A frequency 1/4: chance A/A = 1/16")
axes[1].set_title("A frequency 0.8: chance A/A = 0.64")
plt.show()
```

Let's keep the alignment fixed for now. That way we can work out how much evidence these pairs of letters give us for shared ancestry without also having to decide where to put gaps.

::: {#def-aligned-pair-data}
## Aligned pair data
For strings $x=x_1\ldots x_n$ and $y=y_1\ldots y_n$, the data are the ordered pairs $(x_i,y_i)$ for $i=1,\ldots,n$. A pair-count table $N_{ab}$ records how often pair $(a,b)$ occurs.
:::

For $\texttt{ACGT}$ aligned to $\texttt{AGGT}$, the pairs are $AA,CG,GG,TT$, so $N_{AA}=N_{CG}=N_{GG}=N_{TT}=1$ and every other count is zero. The count table discards the order of the pairs, which will not matter under the independence assumption below.

## Two probability models

Suppose we see A opposite A. How often would we expect this if the letters came from unrelated sequences? How often if they descended from the same ancestral base? We need a probability for each possible pair under each of these two explanations.

::: {#def-pair-models}
## Background and related-pair models
The background model $R$ draws the two letters independently with base probabilities $q_a>0$, where $\sum_aq_a=1$, so $r_{ab}=q_aq_b$. The related-pair model $M$ assigns each ordered pair a probability $p_{ab}>0$, with $\sum_{a,b}p_{ab}=1$.

Both models assume that distinct alignment columns are independent and use the same pair distribution at every column.
:::

Think of a probability here as a sampling frequency. If we keep generating aligned columns under $M$, about a fraction $p_{ab}$ of them will come out as $(a,b)$. Because $p_{ab}$ describes both letters at once, the whole $4\times4$ table covers every possible column and sums to 1. A probability conditional on the first letter being A only tracks frequencies among pairs that start with A, so those entries would sum to 1 across that row alone.

One way to estimate $p_{ab}$ is to count aligned pairs in sequences already known to be related and normalize the counts. Those counts require alignments, and choosing alignments requires scores. Biologists break the circle by starting with very close relatives, whose alignment is clear under almost any reasonable score, and moving to more distant comparisons once their counts give better scores [@compeau2015].

Unobserved pairs need a small positive allowance to satisfy our strictly positive model. Background letter frequencies provide $q_a$. In this lesson, we treat the probabilities as calibrated separately and supplied as inputs, rather than estimating them from the candidate pair we want to judge. The choice of related sequences matters: close relatives generally preserve more identities than distant relatives [@durbin1998], and a model for read mapping must also allow for sequencing errors.

Consider a synthetic DNA model with $q_a=1/4$ for every base. In the related model, each of the four matching pairs has probability $1/8$, and each of the twelve mismatching pairs has probability $1/24$.

| Pair type | Number of ordered pairs | $p_{ab}$ per pair | $r_{ab}$ per pair |
|---|---:|---:|---:|
| Match | 4 | $1/8$ | $1/16$ |
| Mismatch | 12 | $1/24$ | $1/16$ |

Both tables are normalized, since $4(1/8)+12(1/24)=1$ and $16(1/16)=1$. A related column is a match with probability $4/8=1/2$, twice the background rate of $4/16=1/4$. These values are chosen for arithmetic, not fitted to genomic data.

Look at AA in the table. Its probability is $1/8$ under $M$ and $1/16$ under $R$, so we expect twice as many AA pairs from $M$. That ratio of 2 captures the relative evidence. Why a ratio instead of a difference? Going from 0.01 to 0.02 doubles the probability, while going from 0.50 to 0.51 gives a ratio of just 1.02.

For CG the ratio is $(1/24)/(1/16)=2/3$, favoring $R$. Suppose we see AA followed by CG. Assuming independent columns, the ratio for both together is $2\cdot(2/3)=4/3$. We'd like to *add* scores as we go along. Taking a logarithm turns this product into a sum.

::: {#def-pair-log-odds}
## Log-odds score
The score of aligned pair $(a,b)$, in bits, is
$$
s(a,b)=\log_2\frac{p_{ab}}{q_aq_b}.
$$
The total score of the fixed alignment is $S(x,y)=\sum_{i=1}^n s(x_i,y_i)$.
:::

A positive entry means that this pair is more likely under $M$ than under $R$. It need not be a match: a sufficiently common substitution in related proteins can also receive a positive score.

## Adding evidence across columns

For AA followed by CG, we multiplied the two ratios to get $4/3$. If we add the two scores, we get $\log_2 2+\log_2(2/3)=\log_2(4/3)$. Adding the scores gives us the log of the ratio for both columns together.

Write $P(x,y\mid M)$ for the probability of seeing both strings if we draw the columns from $M$. The vertical bar tells us what we're assuming. How much more likely are we to get these same strings from $M$ than from $R$? With the independent columns in @def-pair-models, adding all the scores gives us the log of that ratio, the *log likelihood ratio*.
$$
S(x,y)=\log_2\frac{P(x,y\mid M)}{P(x,y\mid R)}.
$$

::: {.proof}
Sketch. The columns are independent, so we multiply their probabilities. The symbol $\prod$ means to multiply the terms just as $\sum$ means to add them.
$$
P(x,y\mid M)=\prod_{i=1}^n p_{x_i y_i},\qquad P(x,y\mid R)=\prod_{i=1}^n q_{x_i}q_{y_i}.
$$
The logarithm of a product is the sum of the logarithms, so
$$
\log_2\frac{P(x,y\mid M)}{P(x,y\mid R)}
=\sum_{i=1}^n\log_2\frac{p_{x_i y_i}}{q_{x_i}q_{y_i}}
=S(x,y).
$$
:::

Suppose the score is 3 bits. Then the letters we saw are $2^3=8$ times as likely under $M$ as under $R$. Does that mean $M$ is eight times as likely as $R$?

It depends on where we started. Suppose only 1 in 100 candidate pairs is related. Our *prior probabilities*, before seeing any letters, are $P(M)=1/100$ and $P(R)=99/100$. So the odds for $M$ relative to $R$ are 1 to 99. Seeing these letters multiplies the odds by 8.

To see why, the probability of picking $M$ *and* seeing $x,y$ is $P(M)P(x,y\mid M)$. For $R$ it's $P(R)P(x,y\mid R)$. Among pairs with these letters, the odds are the ratio of those two probabilities. Writing Bayes' rule this way gives
$$
\frac{P(M\mid x,y)}{P(R\mid x,y)}
=\frac{P(x,y\mid M)P(M)}{P(x,y\mid R)P(R)}
=8\times\frac{1}{99}=\frac{8}{99}.
$$
So we now expect 8 related pairs for every 99 unrelated pairs with these letters. That's 8 out of $8+99$ in all. Our updated (*posterior*) probability of $M$ is $8/(8+99)\approx0.075$. We've gone from 1% to about 7.5%, so we'd still bet on $R$.

::: {#exm-pair-log-odds}
## Three matches and one mismatch
For the synthetic table,
$$
s_{\mathrm{match}}=\log_2 2=1,\qquad
s_{\mathrm{mismatch}}=\log_2(2/3)\approx-0.585.
$$
Thus $\texttt{ACGT}/\texttt{AGGT}$ scores $3-\!0.585\approx2.415$ bits. Directly,
$$
\frac{(1/8)^3(1/24)}{(1/16)^4}=\frac{16}{3}=2^{S}\approx5.333.
$$
:::

Our mismatch costs us about $0.585$ bits. Where does that leave the $+1$ for a match and $-1$ for a mismatch we started with? We'll use these integer scores quite a bit. Let's work backward and see what we'd have to assume about related sequences to get them.

Suppose the scores are log-odds. We still have to figure out the base $u>1$. Then $s(a,b)=\log_u\bigl(p_{ab}/(q_aq_b)\bigr)$, or equivalently
$$
p_{ab}=q_aq_b\,u^{s(a,b)}.
$$
Every $u$ gives positive numbers, but only particular values make them sum to one. With the uniform background, each of the four match pairs receives $u/16$ and each of the twelve mismatch pairs receives $1/(16u)$, so normalization requires
$$
\frac{4u}{16}+\frac{12}{16u}=1
\quad\Longleftrightarrow\quad
u^2-4u+3=0
\quad\Longleftrightarrow\quad
u=1\ \text{or}\ u=3.
$$
The root $u=1$ would make $p_{ab}=q_aq_b$, the background model itself. The related model is therefore $u=3$, under which a column is a match with probability $4\cdot3/16=3/4$. Match $+1$ and mismatch $-1$ thus measure evidence for sequences that are about 75% identical, in units of $\log_23\approx1.58$ bits per point. A heavier mismatch penalty describes closer relatives. The gap score has no such interpretation until we specify a probability model for gaps.

Because the model treats columns identically and independently, the count table from @def-aligned-pair-data also suffices: $S=\sum_{a,b}N_{ab}s(a,b)$. Rearranging the columns leaves this score unchanged. A model that uses neighboring bases would need their order as well.

::: {.algorithm}
**Algorithm: score a fixed ungapped alignment.**

**Input:** strings $x$ and $y$ of equal length $n$, positive related-model pair probabilities $p_{ab}$, and positive background frequencies $q_a$.

**Output:** the log-odds score $S(x,y)$ in bits.

1. `If` $|x|\ne |y|$, report unequal lengths and stop. `// require paired positions`{.algorithm-comment}
2. $S\leftarrow 0$. `// start the running score`{.algorithm-comment}
3. `For` $i=1,\ldots,n$: `// visit each column`{.algorithm-comment}
   a. $a\leftarrow x_i$, $b\leftarrow y_i$. `// take the aligned letters`{.algorithm-comment}
   b. $S\leftarrow S+\log_2\bigl(p_{ab}/(q_aq_b)\bigr)$. `// add the pair’s log odds`{.algorithm-comment}
4. `Return` $S$. `// total evidence in bits`{.algorithm-comment}
:::

```{.python .execute}
#| label: code-log-odds-fixed-alignment
#| code-fold: true
#| code-summary: "Score a fixed ungapped alignment"
#| output: false
import math

def alignment_log_odds(
    x: str, y: str, pair: dict[tuple[str, str], float],
    background: dict[str, float],
) -> float:
    """Score an ungapped alignment using positive model probabilities."""
    if len(x) != len(y):
        raise ValueError("An ungapped alignment needs equal-length strings.")
    score = 0.0
    for a, b in zip(x, y):
        score += math.log2(pair[a, b] / (background[a] * background[b]))
    return score


background = {base: 0.25 for base in "ACGT"}
pair = {}
for a in "ACGT":
    for b in "ACGT":
        pair[a, b] = 1 / 8 if a == b else 1 / 24

score = alignment_log_odds("ACGT", "AGGT", pair, background)
assert math.isclose(sum(pair.values()), 1.0)
assert math.isclose(2 ** score, 16 / 3)
score, 2 ** score
```

There are $n$ pair lookups and additions, so with a fixed DNA alphabet, scoring takes $\mathcal O(n)$ time and constant extra space.

## Expected scores and chance matches

Our four columns favor $M$. Of course, we could get those same four columns by chance. Suppose we kept adding pairs of unrelated letters. Would our score tend to go up or down?

If we gain points on average, two unrelated strings can get a high score just by being long. Let's work out how many points we expect from one column under $R$.

::: {#def-background-expected-score}
## Expected background score
For pair probabilities $r_{ab}$ and scores $s(a,b)$, the expected score of one background column is
$$
\mathbb E_R[s]=\sum_{a,b}r_{ab}s(a,b).
$$
:::

Expectation is a probability-weighted average. It predicts the average over repeated draws, not the score of every individual draw. For our table,
$$
\mathbb E_R[s]=\tfrac14(1)+\tfrac34\log_2(2/3)\approx-0.189.
$$
For a whole alignment of $n$ background columns, the average of the sum is the sum of the column averages, and every column has the same distribution:
$$
\mathbb E_R[S]=\sum_{i=1}^n\mathbb E_R[s(x_i,y_i)]=n\,\mathbb E_R[s].
$$
One hundred unselected background columns therefore have expected total score about $-18.9$ bits. The total drifts downward along a line of slope $\mathbb E_R[s]$, with random fluctuations around that line. Averaging the same scores under the uniform related model gives $\mathbb E_M[s]=\tfrac12(1)+\tfrac12\log_2(2/3)\approx0.208$: the two origins predict opposite average directions. Individual chance alignments can still score positively, especially when we search many candidates and retain the best one.

::: {#exm-score-background-change}
## Changing the background
Use the simpler score $+1$ for a match and $-1$ for a mismatch. Uniform independent DNA has match probability $1/4$ and expected score $-1/2$.

Now let $q_A=0.8$ and $q_C=q_G=q_T=1/15$. Two independent letters match with probability
$$
\sum_a q_a^2=0.8^2+3(1/15)^2=\frac{49}{75}.
$$
The same score has expectation $49/75-26/75=23/75>0$. Unrelated A-rich strings accumulate positive scores on average.
:::

How could we give A/A less credit without changing how often A occurs in either sequence? Imagine flipping a fair coin for each column. On heads, draw two letters independently from $q$. On tails, draw one letter from $q$ and copy it. Our related model $M$ gives each possibility weight $1/2$, so
$$
p_{ab}=\tfrac12q_aq_b+\tfrac12q_a[a=b],
$$
where $[a=b]$ equals 1 for a match and 0 otherwise. This model preserves the background frequencies in each sequence but favors agreement between them.

For a mismatch, dividing by $q_aq_b$ leaves just $1/2$. For a match we get
$$
\frac{p_{aa}}{q_a^2}=\frac12+\frac{1}{2q_a}.
$$
For A that's $1/2+5/8=9/8$. For C, G or T it's $1/2+15/2=8$. Take logs to get
$$
s(A,A)=\log_2(9/8)\approx0.170,\qquad
s(C,C)=s(G,G)=s(T,T)=3,\qquad
s(a,b)=-1\quad(a\ne b).
$$
An A/A match now supplies little evidence because it is already common by chance, while a match of a rare base supplies much more. The opening pair with eight A/A matches and two mismatches scores $8\log_2(9/8)-2\approx-0.641$ bits, favoring the background model even though the simple $+1/-1$ rule awards 6 points. Compare a pair with the same numbers of matches and mismatches:
$$
\begin{array}{c}
\texttt{ACAAGAATCA}\\
\texttt{ACAAGAATGT}
\end{array}
\qquad
S=3(3)+5\log_2(9/8)-2\approx7.85\text{ bits}.
$$
Its C/C, G/G, and T/T matches each contribute 3 bits. The $+1/-1$ rule gives both pairs 6 points; the calibrated scores separate a pair that chance readily explains from one it does not. The scoring function from earlier reproduces both totals once we supply the A-rich tables.

```{.python .execute}
#| label: code-log-odds-rich-background
#| code-fold: true
#| code-summary: "Build and score with the A-rich model"
#| output: false
rich_background = {"A": 0.8, "C": 1 / 15, "G": 1 / 15, "T": 1 / 15}
rich_pair = {}
for a in "ACGT":
    for b in "ACGT":
        # half independent draws, half a copied letter
        copied = rich_background[a] if a == b else 0
        rich_pair[a, b] = 0.5 * rich_background[a] * rich_background[b] + 0.5 * copied

(alignment_log_odds("AAGAAAAACA", "AAAAAAAAGA", rich_pair, rich_background),
 alignment_log_odds("ACAAGAATCA", "ACAAGAATGT", rich_pair, rich_background))
```

Averaging this recalibrated table under $R$ gives
$$
\mathbb E_R[s]=\frac{16}{25}\log_2(9/8)+\frac{1}{75}(3)-\frac{26}{75}
\approx-0.198.
$$
Unselected A-rich background columns now decrease the score on average. The sign is a consequence of using two normalized probability models, as the next theorem shows.

::: {#thm-background-log-odds}
## Background expectation of a log-odds score
For strictly positive normalized pair distributions $p$ and $r$,
$$
\sum_{a,b}r_{ab}\log_2(p_{ab}/r_{ab})\leq0,
$$
with equality only when $p=r$.
:::

::: {.proof}
Sketch. The argument rests on $\ln u\leq u-1$ for $u>0$: the function $u-1-\ln u$ has derivative $1-1/u$, negative below $u=1$ and positive above, so its minimum value is zero at $u=1$. Apply the inequality to $u=p_{ab}/r_{ab}$, weight by $r_{ab}$, and sum:
$$
\sum_{a,b}r_{ab}\ln\frac{p_{ab}}{r_{ab}}
\leq\sum_{a,b}r_{ab}\Bigl(\frac{p_{ab}}{r_{ab}}-1\Bigr)
=\sum_{a,b}p_{ab}-\sum_{a,b}r_{ab}=1-1=0.
$$
Dividing by $\ln2$ converts to bits. Equality requires $p_{ab}/r_{ab}=1$ in every term, because each weight $r_{ab}$ is positive.
:::

Thus a properly calibrated log-odds table has negative background expectation unless its two models coincide. Exchanging the roles of $p$ and $r$ in the same argument shows that the expectation under $M$ is positive.

::: {.callout-note title="Key idea"}
A log-odds score adds, column by column, the logarithm of how many times more probable each observed pair is under relatedness than under chance. Because both models are normalized, unrelated columns lose score on average and related columns gain it.
:::

The expectation describes repeated sampling. In @fig-log-odds-composition-walk, the same simulated pairs receive two scores, so the change in behavior comes entirely from calibration.

::: {.algorithm}
**Algorithm: compare score accumulation under the two models.**

**Input:** the pair models $M$ and $R$ with respective probabilities $p_{ab}$ and $r_{ab}$ for pair $(a,b)$, and a stream length $N$.

**Output:** running score sums for a stream of pairs from each model, under both scores.

1. `For` each model $Q$ in $M,R$: `// one stream per model`{.algorithm-comment}
   a. Initialize point total $U_0\leftarrow 0$ and log-odds total $S_0\leftarrow 0$ for this model.
   b. `For` $j=1,\ldots,N$: `// advance the stream`{.algorithm-comment}
      i. Draw an ordered pair $(a,b)$ independently from $Q$.
      ii. `If` $a=b$, $U_j\leftarrow U_{j-1}+1$. `Otherwise`, $U_j\leftarrow U_{j-1}-1$. `// match +1, mismatch −1`{.algorithm-comment}
      iii. $S_j\leftarrow S_{j-1}+\log_2(p_{ab}/r_{ab})$. `// add the pair’s log odds`{.algorithm-comment}
   c. Save both sequences of totals under model $Q$.
2. Plot the saved totals against $j$ for each model. `// compare how scores drift`{.algorithm-comment}
:::

```{.python .execute}
#| label: code-log-odds-composition-walk
#| code-fold: true
#| code-summary: "Simulate and compare accumulated scores"
import numpy as np

np.random.seed(2)
# reuse the A-rich tables built in code-log-odds-rich-background
words = list(rich_pair)
related_probabilities = [rich_pair[word] for word in words]
random_probabilities = [rich_background[a] * rich_background[b] for a, b in words]

n_pairs = 300
walks = {}
for label, probabilities in [
    ("Background R", random_probabilities),
    ("Related M", related_probabilities),
]:
    draws = np.random.choice(len(words), size=n_pairs, p=probabilities)
    raw_scores, calibrated_scores = [], []
    for word_index in draws:
        a, b = words[word_index]
        raw_scores.append(1 if a == b else -1)
        calibrated_scores.append(math.log2(
            related_probabilities[word_index] / random_probabilities[word_index]))
    walks[label] = (np.cumsum(raw_scores), np.cumsum(calibrated_scores))
```

```{.python .execute}
#| label: fig-log-odds-composition-walk
#| echo: false
#| fig-cap: "Simulated pair streams under the A-rich background R and related model M, scored in two ways. Ordinary match rewards rise even for chance pairs; calibrated log-odds scores accumulate evidence in opposite directions."
#| fig-alt: "Two line plots against number of paired columns. Both cumulative point scores rise on the left; the background log-odds falls and the related-model log-odds rises on the right."
#| fig-width: 6
#| fig-height: 3.5
fig, axes = plt.subplots(1, 2)
columns = np.arange(1, n_pairs + 1)
for (label, (raw_totals, calibrated_totals)), line_style in zip(walks.items(), ("-", "--")):
    axes[0].plot(columns, raw_totals, line_style, label=label)
    axes[1].plot(columns, calibrated_totals, line_style, label=label)
for ax in axes:
    ax.set_xlabel("Paired columns")
    ax.axhline(0, color=cf.RULE, linewidth=0.8)
axes[0].set_ylabel("Cumulative points")
axes[1].set_ylabel("Cumulative log-odds (bits)")
axes[1].legend()
plt.show()
```

The simulated curves follow the slopes our calculation predicted. Under $+1/-1$ scoring, A-rich background columns match with probability $49/75$ and gain about $0.31$ points each, roughly half the related rate of $0.65$ points per column. So the chance stream still climbs steadily, and a long unrelated alignment ends up with a large positive score.

Switch to the calibrated table and the two curves head in opposite directions. Background columns lose about $0.198$ bits each, which adds up to an expected drop of about $59$ bits over 300 columns, while related columns gain about $0.27$ bits each. So with these scores, even the direction of the walk gives us a clue about which model generated the pairs.

So far we've only scored an ungapped alignment handed to us in advance. Once we let the algorithm insert gaps, the search itself can manufacture agreement. With free gaps, maximizing matches between two related protein domains (regions with a particular function) pulls in lots of chance matches and splits apart several aligned positions that biologists use to predict each domain's function [@compeau2015].

Even with a cost for gaps, the more alignments we try, the more chances we give two unrelated sequences to get a high score. That's worth remembering if we only see the best one.

## Exercises

::: {#exr-log-odds-expected-score}
Assume each ordered DNA pair is equally likely under the background. For match $+1$ and mismatch $-2$, compute the expected background score per column. Then find the base $u>1$ that makes these scores log-odds for a normalized related model, and the match probability that model implies.
:::

::: {#exr-log-odds-hand}
Using the uniform-background pair model, score $\texttt{ACGA}/\texttt{ATGT}$ in bits and check the likelihood ratio by multiplication.
:::

::: {#exr-log-odds-score-assumption}
Give one biological reason a protein scoring matrix might assign different scores to two kinds of mismatch.
:::

::: {#exr-log-odds-match-fraction}
For the uniform-background pair model, write the score of $n$ paired columns with $m$ matches. Find the smallest match fraction $m/n$ that gives positive evidence, and explain why the same fraction supplies more evidence as $n$ grows.
:::

::: {#exr-log-odds-units}
Suppose we double every column score. What happens to the total for each alignment? Sketch why multiplying by any positive constant keeps the same best alignments. To see why adding a constant need not, score A/A and A-/-A using match $+1$ and gap $-2$, then add 6 to every column score, including gaps.
:::

::: {#refs}
**References**
:::
