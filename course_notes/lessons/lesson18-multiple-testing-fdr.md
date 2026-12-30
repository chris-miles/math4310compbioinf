---
published: true
title: "Multiple Testing and False Discovery Rates"
subtitle: "Lesson 18 · 2027-03-29 · Week 12"
nocite: |
  @holmeshuber2019, @compeau2015
---

## Core question

Which genes should we follow up when we test thousands of them at once and some small p-values must arise by chance?

```{.python .execute}
#| label: setup
#| echo: false
import sys

import matplotlib.pyplot as plt

sys.path.insert(0, "../style")
import coursefigs as cf

cf.use_style()
```

## Testing every gene

In Lesson 17 we picked out the column for one stress-response gene. We compared treated and control cultures and got an effect estimate $\widehat\Delta_j$ (the difference in mean expression for gene $j$) and a permutation p-value $p_j$ (how unusual that difference was among relabelings).

What about all the other columns? We already have the RNA sequencing data. Our expression matrix $X$ has a column for each gene we measured, and human cells have roughly 20,000 protein-coding genes to choose from. We could repeat the calculation for every column. Testing every gene this way is called a *screen*.

Here are the first five rows of a simulated screen with six cultures per condition. Recall that on the $\log_2(1+\text{CPM})$ scale, $\widehat\Delta_j=1$ corresponds to roughly twice the typical abundance in treated cultures when CPM is well above 1.

| Gene | Effect estimate $\widehat\Delta_j$ | p-value $p_j$ |
|---|---:|---:|
| gene0000 | 0.02 | 0.9502 |
| gene0001 | -0.15 | 0.6991 |
| gene0002 | -0.94 | 0.0022 |
| gene0003 | -0.12 | 0.4502 |
| gene0004 | 0.46 | 0.3203 |

```{.python .execute}
#| label: code-fdr-simulate-screen
#| code-fold: true
#| code-summary: "Simulate the screen and compute permutation p-values"
#| output: false
import itertools

import numpy as np


def permutation_p_values(X: np.ndarray, n_control: int) -> tuple[np.ndarray, np.ndarray]:
    """Effect sizes and exact two-sided permutation p-values for every gene column."""
    n = X.shape[0]
    relabelings = []  # weights giving each relabeling's difference in means
    for treated in itertools.combinations(range(n), n - n_control):
        weights = np.full(n, -1 / n_control)
        weights[list(treated)] = 1 / (n - n_control)
        relabelings.append(weights)
    observed = X[n_control:].mean(axis=0) - X[:n_control].mean(axis=0)
    relabeled = np.abs(np.array(relabelings) @ X)  # relabelings x genes
    # Fraction of relabelings at least as large as observed (observed included).
    return observed, (relabeled >= np.abs(observed) - 1e-12).mean(axis=0)


def simulate_screen(rng: np.random.Generator, m: int, m_changed: int,
                    n_per_group: int = 6) -> tuple[np.ndarray, np.ndarray]:
    """Log2 expression, control rows first; returns X and the true-null indicator."""
    noise_sd = rng.uniform(0.15, 0.8, size=m)  # genes vary differently across cultures
    delta = np.zeros(m)
    changed = rng.permutation(m)[:m_changed]
    delta[changed] = rng.choice([-1, 1], size=m_changed) * rng.uniform(0.3, 2.0, size=m_changed)
    control = rng.normal(0.0, noise_sd, size=(n_per_group, m))
    treated = rng.normal(delta, noise_sd, size=(n_per_group, m))
    return np.vstack([control, treated]), delta == 0


rng = np.random.default_rng(18)
X, is_null = simulate_screen(rng, m=5000, m_changed=500)
delta_hat, p_values = permutation_p_values(X, n_control=6)
print("gene       delta_hat   p_value")
for j in range(5):
    print(f"gene{j:04d}  {delta_hat[j]:9.2f}  {p_values[j]:8.4f}")
```

Would you follow up on gene0002? Measuring it again in fresh cultures or reducing its expression to see what changes (a *knockdown* experiment) could take weeks. Before we decide, it would help to know how often we'll see a p-value that small just by chance when we test thousands of genes.

Our goal is a *discovery list* of genes that look worth following up. Given the table $(j,\widehat\Delta_j,p_j)$ for $j=1,\ldots,m$, we'd like a rule for choosing the list that tells us something about how many false leads to expect.

## What a p-value does when nothing changed

A p-value is useful because we know how it behaves when the gene's null hypothesis is true, that is, when the drug does not change the gene's measured expression. The permutation p-value $p_j$ is the fraction of relabelings whose difference is at least as large in absolute value as the observed one, and @thm-permutation-calibration showed that it is *calibrated*: whenever the null hypothesis for gene $j$ holds,
$$
P(p_j\le a)\le a\qquad\text{for every } 0\le a\le 1 .
$$
In Lesson 17 we kept the measurements fixed and drew labels at random. From here on, imagine repeating the whole experiment with fresh cultures each time. For a gene the drug doesn't change, the bound holds for every set of measurements we might get, so it still holds on average.

When we have equality for every $a$, the null p-value is *uniform* on $[0,1]$. It's just as likely to land in $[0,0.05]$ as in $[0.50,0.55]$. Permutation p-values can take only certain values, so the inequality can be strict.

Suppose we flag every gene with $p_j\le t$ for some threshold $t$. Let $\mathcal N$ be the set of *null genes*, those whose $H_0$ is true, and $m_0=|\mathcal N|$. We do not know which genes these are. The number of falsely flagged genes is
$$
V(t)=\sum_{j\in\mathcal N}\mathbf 1[p_j\le t],
$$
where the indicator $\mathbf 1[\cdot]$ is 1 when its condition holds and 0 otherwise. An expectation is a long-run average over repeated experiments; the average of a sum is the sum of the averages, and the average of an indicator is the probability of its event, so
$$
E[V(t)]=\sum_{j\in\mathcal N}P(p_j\le t)\le m_0\,t .
$$ {#eq-fdr-expected-false}

Suppose the drug does absolutely nothing to any of the 20,000 genes. How many would we flag at $t=0.05$? Each has at most a 5% chance of making the list. That's up to $20{,}000\times0.05=1{,}000$ genes on average, and close to 1,000 if the p-values are nearly uniform. Every one would be a false lead, even though each test worked as intended.

### A simulated screen with known answers

In our simulation we know which genes changed, so we can check the list. We have six control and six treated cultures for $m=5000$ genes. We center each gene's measurements at its control level, so they can be negative. For 500 genes we shift mean $\log_2$ expression up or down by between $0.3$ and $2$. The other 4500 are null. We simulate the variation across cultures independently for each gene.

For the exact two-sided p-values from Lesson 17 we have $\binom{12}{6}=924$ relabelings to try. For one relabeling, give each treated culture weight $+1/6$ and each control $-1/6$. That's just the treated mean minus the control mean written as a weighted sum. Multiply that row of weights by $X$ to get all 5000 differences at once.

```{.python .execute}
#| label: code-fdr-flag-005
#| code-fold: true
#| code-summary: "Count selections using fixed thresholds"
#| output: false
flagged = p_values <= 0.05
print("p <= 0.05:", flagged.sum(), "genes, of which null:", (flagged & is_null).sum())
print("p <= 0.05 / m (Bonferroni):", (p_values <= 0.05 / len(p_values)).sum(), "genes")
```

Flagging every gene with $p_j\le0.05$ selects 634 genes, and 225 of them are null, close to the $4500\times0.05=225$ predicted by @eq-fdr-expected-false. About 35% of this list would be wasted follow-up.

@fig-fdr-screen shows two standard pictures of such a screen. The *volcano plot* places each gene by its effect size and by $-\log_{10}p_j$, so genes with strong evidence rise toward the top.

For multiple testing, look at the *p-value histogram* [@holmeshuber2019]. If the null p-values are nearly uniform, a bar of width $w$ should contain about $m_0w$ null genes. That gives us a roughly flat floor across the plot. Genes that respond to the drug tend to pile up near zero. The first bar contains both kinds of genes, and the height of the floor helps us estimate how many are false leads.

```{.python .execute}
#| label: fig-fdr-screen
#| echo: false
#| fig-width: 6.4
#| fig-height: 3
#| fig-cap: "The simulated screen of 5000 genes, colored by the truth that real data hide. (A) Volcano plot, changed genes as orange triangles; no permutation p-value with six cultures per group falls below 2/924, which produces the flat top row. (B) Stacked p-value histogram, bar width 0.05, with the expected null count per bar dashed. Null genes form a flat floor and changed genes a spike near zero, so the first bar contains both."
#| fig-alt: "Left: scatter of effect size against minus log10 p-value; grey null points cluster near zero effect, orange triangles spread outward and upward to a flat ceiling. Right: p-value histogram with a flat grey floor, a tall orange spike in the first bar, and a dashed line at the floor height."
null_color, changed_color = cf.RULE, cf.SERIES[1]
fig, (ax_volcano, ax_hist) = plt.subplots(1, 2)
ax_volcano.scatter(delta_hat[is_null], -np.log10(p_values[is_null]), s=4, color=null_color)
ax_volcano.scatter(delta_hat[~is_null], -np.log10(p_values[~is_null]), s=6,
                   color=changed_color, marker="^")
ax_volcano.set(xlabel=r"effect size $\widehat\Delta_j$ (log$_2$ units)",
               ylabel=r"$-\log_{10} p_j$")
ax_hist.hist([p_values[is_null], p_values[~is_null]], bins=np.arange(0, 1.0001, 0.05),
             stacked=True, color=[null_color, changed_color], label=["null", "changed"])
ax_hist.axhline(is_null.sum() * 0.05, color=cf.INK, linestyle="--", linewidth=1)
ax_hist.set(xlabel=r"p-value $p_j$", ylabel="number of genes", xlim=(0, 1))
ax_hist.legend(loc="upper right")
ax_volcano.set_title("A", loc="left", fontweight="bold", fontsize=11)
ax_hist.set_title("B", loc="left", fontweight="bold", fontsize=11)
plt.show()
```

## Controlling the chance of any false discovery

Cutting at $0.05$ left 225 false leads on our list of 634 genes. Suppose even *one* false lead would be too costly. How small would we need to make the cutoff?

Write $V$ for the number of false selections and $R$ for the total number selected. The chance of at least one false discovery, $P(V\ge1)$, is called the *family-wise error rate* (FWER). If every null p-value is calibrated, the *Bonferroni* rule, which selects the genes with $p_j\le\alpha/m$, satisfies
$$
P(V\ge1)\le\alpha ,
$$
whatever the dependence between genes.

::: {.proof}
Sketch. If we flag three null genes, for instance, that counts as one experiment with a false discovery but three false discoveries. In general $\mathbf 1[V\ge1]\le V$. Average both sides and use @eq-fdr-expected-false with $t=\alpha/m$ to get
$$
P(V\ge1)\le E[V]\le m_0\,\frac{\alpha}{m}\le\alpha .
$$
Only the average $E[V]$ entered, and averages add whether or not the genes are independent.
:::

Think of $\alpha$ as the total chance of a false alarm we're willing to allow. Give each gene a share $\alpha/m$. Adding all $m$ shares gives $\alpha$, and if two genes trigger false alarms in the same experiment, we've counted that experiment twice.

For 20,000 genes at $\alpha=0.05$ the threshold is $2.5\times10^{-6}$. With six cultures per condition the smallest possible permutation p-value is $2/924\approx0.0022$, nearly a thousand times larger, so the Bonferroni list is empty however strongly a gene responds. In our screen the threshold is $10^{-5}$, and Bonferroni selects nothing although 500 genes changed, many of them by a factor of two or more.

We could live with a few false leads if we plan to retest each gene. Three false leads on a list of 100 would still leave us 97 genes worth following up. Three on a list of four would be pretty discouraging. It's the *fraction* we'd like to keep small.

## False discovery proportion and rate

::: {#def-false-discovery-rate}
## False discovery proportion and false discovery rate
A *false discovery* is a selected gene whose null hypothesis is true. If a selection rule selects $R$ genes, $V$ of them false discoveries, the *false discovery proportion* is
$$
\mathrm{FDP}=\frac{V}{\max(R,1)},
$$
and the *false discovery rate* is the average of that fraction over repeated experiments, $\mathrm{FDR}=E[\mathrm{FDP}]$. We'd like to keep this average small even though we don't know which genes are false discoveries in any one experiment.

**Input:** p-values $p_1,\ldots,p_m$ and a target $q\in(0,1)$.

**Output:** a list of selected genes, chosen by a rule whose FDR is at most $q$.
:::

The $\max(R,1)$ only handles an empty list, whose FDP is defined to be $0$. FDP is the fraction of wasted follow-ups in one particular list; it belongs to one experiment and cannot be computed from real data because $V$ is hidden. FDR is the average of FDP over repetitions of the experiment: if experiments $s=1,\ldots,N$ produce $V_s$ false and $R_s$ total selections, then for large $N$
$$
\mathrm{FDR}\approx\frac1N\sum_{s=1}^{N}\frac{V_s}{\max(R_s,1)} .
$$
A selection rule cannot control the FDP of one list, but it can guarantee something about the FDR. Thresholding our screen at $0.05$ gave FDP $=225/634\approx0.35$, far too high for a follow-up list.

## The Benjamini–Hochberg procedure

How do we estimate the fraction of false leads when we don't know which genes are null? Proteomics labs face a similar problem. When matching mass spectra to proteins, they also try matching them to a *decoy* database of random sequences. Every decoy match is false, so dividing decoy hits by hits in the real database gives an estimate [@compeau2015, ch. 11].

Here the calibrated p-values tell us how many false hits to expect. Pick a cutoff $t$ and count how many genes have $p_j\le t$. Call that number $R(t)$. By @eq-fdr-expected-false, on average at most $m_0t$ genes will be false leads. We don't know $m_0$, but we do know $m_0t\le mt$. So for a nonempty list we try
$$
\widehat{\mathrm{FDP}}(t)=\frac{m\,t}{R(t)} .
$$
At $t=0.05$ we get $5000(0.05)/634\approx0.39$. We can check this in the simulation, where the actual fraction was $225/634\approx0.35$. Using $m$ in place of $m_0$ draws the floor in the histogram as if all 5000 genes were null. That gives us a cautious estimate of how much of the area to the left of $t$ comes from null genes.

We want the longest list whose estimated false fraction is at most $q$. Between two successive p-values, increasing $t$ just raises the numerator without adding any genes. So we only need to try the observed p-values. Sort them as $p_{(1)}\le p_{(2)}\le\cdots\le p_{(m)}$. At $t=p_{(i)}$ we select exactly $i$ genes (assuming no ties), and $\widehat{\mathrm{FDP}}\le q$ becomes
$$
\frac{m\,p_{(i)}}{i}\le q
\qquad\Longleftrightarrow\qquad
p_{(i)}\le\frac{i\,q}{m}.
$$ {#eq-fdr-bh-line}

The right side of @eq-fdr-bh-line is a line through the origin with slope $q/m$ in the rank $i$. The *Benjamini–Hochberg* (BH) procedure selects every gene up to the largest rank on or below that line [@benjamini1995].

::: {.algorithm}
**Algorithm: Benjamini–Hochberg selection.**

**Input:** one p-value $p_j$ for each gene $j=1,\ldots,m$, and a target FDR $q\in(0,1)$.

**Output:** indicators $b_1,\ldots,b_m$, with $b_j=1$ if gene $j$ is selected at target $q$ and $b_j=0$ otherwise.

1. Sort the gene indices as $j_1,\ldots,j_m$ so that the p-values $p_{(i)}=p_{j_i}$ are in nondecreasing order.
2. $k\leftarrow0$. `// no passing rank yet`{.algorithm-comment}
3. `For` rank $i=1,\ldots,m$:
   a. `If` $p_{(i)}\le iq/m$, set $k\leftarrow i$. `// keep largest passing rank`{.algorithm-comment}
4. Initialize each selection indicator $b_j\leftarrow0$. `// start with no selections`{.algorithm-comment}
5. `For` rank $i=1,\ldots,k$, set $b_{j_i}\leftarrow1$. `// select ranks 1 through k`{.algorithm-comment}
6. `Return` $(b_1,\ldots,b_m)$. All entries are zero if $k=0$. `// report in gene order`{.algorithm-comment}
:::

Don't stop at the first rank that fails. The next p-value might be only slightly larger, and the next cutoff is larger too. If that rank passes, we keep the whole list up to and including that gene. Looking for the last passing rank is why BH is called a *step-up* procedure.

```{.python .execute}
#| label: code-fdr-bh
#| code-fold: true
#| code-summary: "Benjamini–Hochberg selection"
def benjamini_hochberg(p_values: np.ndarray, q: float) -> np.ndarray:
    """Boolean array marking the genes that Benjamini-Hochberg selects at target q."""
    m = len(p_values)
    order = np.argsort(p_values)  # gene indices from smallest p-value to largest
    k = 0
    for i in range(1, m + 1):  # i is the rank, starting at 1 as in the text
        if p_values[order[i - 1]] <= i * q / m:
            k = i  # keep the largest rank that passes
    selected = np.zeros(m, dtype=bool)
    selected[order[:k]] = True
    return selected
```

## Benjamini–Hochberg on ten genes

::: {#exm-bh-ten-genes}
## Selecting from ten genes at $q=0.05$
Suppose a screen of $m=10$ genes returned the values below, sorted by p-value. The line $iq/m$ rises by $0.005$ per rank.

| rank $i$ | gene | $\widehat\Delta$ | $p_{(i)}$ | $iq/m$ | pass? |
|---:|---|---:|---:|---:|---|
| 1 | g07 | 0.15 | 0.0004 | 0.005 | yes |
| 2 | g02 | $-1.30$ | 0.0042 | 0.010 | yes |
| 3 | g09 | 0.90 | 0.0180 | 0.015 | no |
| 4 | g04 | 1.10 | 0.0190 | 0.020 | yes |
| 5 | g01 | $-0.60$ | 0.0320 | 0.025 | no |
| 6 | g10 | 0.40 | 0.0410 | 0.030 | no |
| 7 | g05 | 2.10 | 0.0470 | 0.035 | no |
| 8 | g03 | 0.20 | 0.2200 | 0.040 | no |
| 9 | g08 | $-0.10$ | 0.5300 | 0.045 | no |
| 10 | g06 | 0.05 | 0.8600 | 0.050 | no |

Look at ranks 3 and 4. Adding the fourth gene barely changes the cutoff, but now we're dividing by 4 instead of 3. Our estimates are
$$
\begin{aligned}
\widehat{\mathrm{FDP}}(0.018)&=\frac{10\times0.018}{3}=\frac{0.18}{3}=0.060,\\
\widehat{\mathrm{FDP}}(0.019)&=\frac{10\times0.019}{4}=\frac{0.19}{4}=0.0475.
\end{aligned}
$$
The three-gene list misses the target of $0.05$. The four-gene list passes and no longer list does, so $k=4$. BH selects g07, g02, g09, and g04, including g09 even though it failed its own inequality.

The same table gives three different lists: thresholding each gene at $0.05$ selects seven genes, Bonferroni at $0.05/10=0.005$ selects two, and BH at $q=0.05$ selects four.
:::

```{.python .execute}
#| label: code-fdr-ten-genes
#| code-fold: true
#| code-summary: "Apply Benjamini–Hochberg to ten genes"
#| output: false
genes = np.array(["g07", "g02", "g09", "g04", "g01", "g10", "g05", "g03", "g08", "g06"])
toy_p = np.array([0.0004, 0.0042, 0.0180, 0.0190, 0.0320,
                  0.0410, 0.0470, 0.2200, 0.5300, 0.8600])
print("Selected genes:", ", ".join(genes[benjamini_hochberg(toy_p, 0.05)]))
```

@fig-fdr-ranked-cutoff draws the rules as lines over the sorted p-values. Bonferroni is a flat line at the height of the first BH threshold and the unadjusted rule a flat line at $0.05$. BH's line rises with rank, so it becomes more lenient as more genes lie below it. Panel B shows the step-up rule at work on the simulated screen.

```{.python .execute}
#| label: fig-fdr-ranked-cutoff
#| echo: false
#| fig-width: 6.4
#| fig-height: 3
#| fig-cap: "Sorted p-values against rank. (A) The ten-gene table with the BH line iq/m at q = 0.05 (solid) and the Bonferroni and unadjusted thresholds (dashed); filled points are selected. Rank 3 lies above its line, but rank 4, ringed in red, is the last rank on or below it. (B) The 450 smallest p-values of the simulated screen and the BH line at q = 0.1. The smallest attainable value, 2/924, lies above the line for about the first hundred ranks, yet those genes are selected because later ranks pass; the red line marks the cutoff."
#| fig-alt: "Left: ten points rising with rank, a sloped solid line and two horizontal dashed lines; the first four points are filled and the fourth is circled in red. Right: a step-shaped curve of sorted p-values crossing a straight sloped line, with a red vertical line at the last crossing."
fig, (ax_toy, ax_screen) = plt.subplots(1, 2)
ranks = np.arange(1, 11)
toy_selected = benjamini_hochberg(toy_p, 0.05)
ax_toy.plot(ranks, ranks * 0.05 / 10, color=cf.SERIES[0], label="BH: $iq/m$")
ax_toy.hlines([0.05, 0.005], 0.5, 10.5, color=cf.RULE, linestyle="--", linewidth=1)
ax_toy.text(10.7, 0.05, "unadjusted", va="center", fontsize=8)
ax_toy.text(10.7, 0.005, "Bonferroni", va="center", fontsize=8)
ax_toy.plot(ranks[toy_selected], toy_p[toy_selected], "o", color=cf.INK)
ax_toy.plot(ranks[~toy_selected], toy_p[~toy_selected], "o", markerfacecolor="none",
            markeredgecolor=cf.INK, markeredgewidth=1)
ax_toy.plot(4, toy_p[3], "o", markersize=12, markerfacecolor="none",
            markeredgecolor=cf.EMPHASIS, markeredgewidth=1.5)
ax_toy.set(xlabel="rank $i$", ylabel="p-value", xticks=ranks, ylim=(-0.003, 0.1),
           xlim=(0.5, 13))
ax_toy.legend(loc="upper left")

screen_ranks = np.arange(1, 451)
ax_screen.step(screen_ranks, np.sort(p_values)[:450], where="post", color=cf.INK,
               label="sorted $p_{(i)}$")
ax_screen.plot(screen_ranks, screen_ranks * 0.1 / len(p_values), color=cf.SERIES[0],
               label="BH: $iq/m$")
k_screen = benjamini_hochberg(p_values, 0.1).sum()
ax_screen.axvline(k_screen, color=cf.EMPHASIS)
ax_screen.text(k_screen + 6, 0.0108, f"$k={k_screen}$", color=cf.EMPHASIS, fontsize=8)
ax_screen.set(xlabel="rank $i$", ylabel="p-value", ylim=(0, 0.012))
ax_screen.legend(loc="upper left")
ax_toy.set_title("A", loc="left", fontweight="bold", fontsize=11)
ax_screen.set_title("B", loc="left", fontweight="bold", fontsize=11)
plt.show()
```

```{.python .execute}
#| label: code-fdr-screen-bh
#| code-fold: true
#| code-summary: "Apply Benjamini–Hochberg to the simulated screen"
#| output: false
selected = benjamini_hochberg(p_values, 0.1)
print("BH at q = 0.1:", selected.sum(), "genes, of which null:", (selected & is_null).sum())
```

On the screen, BH at $q=0.1$ selects 328 genes, 27 of them null, an FDP of $27/328\approx0.08$. Compared with the unadjusted list, it keeps 301 of the 409 real responses while cutting the false leads from 225 to 27.

## Why Benjamini–Hochberg controls the FDR

We set our target at 10% and got about 8% false leads on one list. We could check that number because we simulated the data. What can we guarantee about the average over repeated experiments?

::: {#thm-benjamini-hochberg}
## Benjamini–Hochberg controls the FDR
Suppose the null p-values are calibrated and independent of each other and of the non-null p-values. Then BH at target $q$ satisfies
$$
\mathrm{FDR}\le\frac{m_0}{m}\,q\le q .
$$
:::

If BH selects $R>0$ genes, they're exactly the ones with $p_j\le Rq/m$. Rank $R$ passes, and if one more gene met that cutoff, rank $R+1$ would pass too.

Each selected null gene contributes $1/R$ to the FDP. Suppose for a moment we replace $R$ by a fixed number $k>0$ in both the cutoff and the denominator. A null gene has probability at most $kq/m$ of passing that cutoff, so its average contribution would be at most $(kq/m)/k=q/m$. The $k$ cancels.

The tricky part is that the p-values themselves determine the list size. Under the independence assumption above we still get the same bound of $q/m$ per null gene. Adding over the $m_0$ null genes gives the result.

::: {.proof}
Sketch. The FDP is a sum over null genes,
$$
\mathrm{FDP}=\sum_{j\in\mathcal N}\frac{\mathbf 1[p_j\le Rq/m]}{\max(R,1)},
$$
but $R$ depends on $p_j$. Let's temporarily replace $p_j$ by $0$ and call the new list size $R_j$. Now $R_j\ge1$ and only the other p-values determine its value.

If gene $j$ was selected to begin with, lowering its p-value rearranges the first $R$ genes but leaves all later ranks alone. So $R_j=R$.

Conversely, suppose $p_j\le R_jq/m$. When we put $p_j$ back, all $R_j$ genes on the new list still meet that cutoff. Rank $R_j$ therefore passes. Increasing a p-value can't make any higher rank pass, so $R=R_j$ and gene $j$ is selected. We can now rewrite its contribution as
$$
\frac{\mathbf 1[p_j\le Rq/m]}{\max(R,1)}=\frac{\mathbf 1[p_j\le R_jq/m]}{R_j}.
$$
Hold the other p-values fixed. That fixes $R_j$ at some number $k$. Since the null p-value $p_j$ is independent of the others, knowing their values doesn't change its distribution. We can still use calibration, so the term averages to
$$
\frac{P(p_j\le kq/m)}{k}\le\frac{kq/m}{k}=\frac qm
$$
for every $k$. The same bound holds when we average over the other p-values. Summing over the $m_0$ null genes gives $\mathrm{FDR}\le m_0q/m$.
:::

The theorem bounds an average over experiments. To see how much an individual list can vary, repeat the simulated screen 200 times with $m=2000$ genes, 200 of them changed, and record the realized FDP of each list.

```{.python .execute}
#| label: code-fdr-repeat
#| code-fold: true
#| code-summary: "Simulate repeated screens and record their FDP"
#| output: false
rng = np.random.default_rng(1995)
fdp_bh, fdp_unadjusted = [], []
for run in range(200):
    X_run, null_run = simulate_screen(rng, m=2000, m_changed=200)
    _, p_run = permutation_p_values(X_run, n_control=6)
    for selected, record in [(benjamini_hochberg(p_run, 0.1), fdp_bh),
                             (p_run <= 0.05, fdp_unadjusted)]:
        record.append((selected & null_run).sum() / max(selected.sum(), 1))
print(f"BH: mean FDP {np.mean(fdp_bh):.3f}, range {min(fdp_bh):.3f} to {max(fdp_bh):.3f}")
print(f"p <= 0.05: mean FDP {np.mean(fdp_unadjusted):.3f}")
```

```{.python .execute}
#| label: fig-fdr-repeated-fdp
#| echo: false
#| fig-cap: "Realized false discovery proportion in 200 simulated experiments, each with 2000 genes of which 200 changed. Lists from BH at q = 0.1 (blue) vary from run to run but average below q (red line); thresholding each gene at 0.05 (orange) gives lists about a third false. FDR control describes the average over experiments, not any single list."
#| fig-alt: "Two histograms of false discovery proportion. The blue BH histogram spans about 0.02 to 0.16 and is centered just below a red vertical line at 0.1; the orange unadjusted histogram is centered near 0.35."
fig, ax = plt.subplots()
bins = np.arange(0, 0.5001, 0.0125)
ax.hist(fdp_bh, bins=bins, color=cf.SERIES[0], label="BH, $q=0.1$")
ax.hist(fdp_unadjusted, bins=bins, color=cf.SERIES[1], label=r"$p_j\leq 0.05$")
ax.axvline(0.1, color=cf.EMPHASIS)
ax.set(xlabel="realized FDP of one experiment's list", ylabel="number of experiments")
ax.legend(loc="upper right")
plt.show()
```

The BH lists average an FDP of 0.084, a little below the bound $m_0q/m=0.09$, partly because the permutation p-values are slightly *conservative*. Under the null we get small p-values a little less often than the bound allows. Individual BH lists range from 0.025 to 0.160, while the lists from the unadjusted rule average 0.357. A lab that runs the experiment once gets one draw from the blue histogram, not its mean.

::: {.callout-note title="Key idea"}
BH selects the longest list whose estimated false fraction $m\,p_{(k)}/k$ is at most $q$. Under the calibration and independence assumptions above, false discoveries make up at most a fraction $q$ of the list on average over repeated experiments.
:::

## What a controlled list does and does not say

In @exm-bh-ten-genes we selected four genes at $q=0.05$. What would $4\times0.05=0.2$ tell us? We can't have $0.2$ false discoveries on this list. The FDR describes an average over repeated lists. It doesn't give each gene a 5% chance of being a false lead either. The evidence against the null is much stronger for g07 than for g09, which made it in only because g04 followed it.

Look at g05. It missed the list despite having the largest effect estimate in the table, $\widehat\Delta=2.10$. We can't conclude it's unchanged. With more cultures we might have had enough evidence to include it.

A small p-value also does not mean a large change. Gene g07 has the strongest evidence but an estimated change of $0.15$ $\log_2$ units, about $2^{0.15}-1\approx 11\%$. Its cultures vary so little that we can detect even this small shift. Such genes sit high and near the center of the volcano plot in @fig-fdr-screen.

We'd usually like evidence of a change *and* a change large enough to matter biologically. If we shorten the BH list by keeping only the largest effects, the theorem still applies to the original list. It gives us no such guarantee for the shorter one.

Before trusting a real screen, check the theorem's two assumptions. First, BH takes each p-value at face value. If confounded batches or pseudoreplication from Lesson 17 make null p-values too small, the guarantee is gone. BH can't fix a miscalibrated test.

The second assumption is independence. Co-regulated genes can rise and fall together, so their p-values can move together too. BH still controls the FDR under a form of positive dependence that covers many such cases, and a stricter variant works under any dependence [@benjamini2001]. Even so, strong dependence can make the realized FDP vary more widely from one run to the next.

Finally, the design must be able to produce small p-values: with Lesson 17's three cultures per condition every permutation p-value is at least $0.1$, so BH at $q=0.05$ selects nothing however many genes are tested.

## Exercises

::: {#exr-fdr-by-hand}
Apply BH at $q=0.1$ to the p-values $0.001$, $0.006$, $0.021$, $0.055$, $0.060$, $0.120$, $0.400$, $0.800$. Identify the selected genes, point out any gene selected despite failing its own inequality, and compare with Bonferroni at $0.1$.
:::

::: {#exr-fdr-equal-p}
Suppose all $m$ p-values equal the same value $p_0$. Show that BH at target $q$ selects every gene if $p_0\le q$ and none otherwise. Compare with Bonferroni, and check that both reduce to the single test $p\le q$ when $m=1$.
:::

::: {#exr-fdr-all-null}
When every null hypothesis is true, explain why the FDP of any list is either $0$ or $1$, and deduce that the FDR then equals the family-wise error rate $P(V\ge1)$.
:::

::: {#exr-fdr-interpret}
A collaborator reports: "BH at $q=0.05$ gave 200 genes, so exactly 10 of them are false, and the 4800 genes not on the list are unaffected by the treatment." Explain what is wrong with each part of the claim and state what the BH result does support.
:::

::: {#refs}
**References**
:::
