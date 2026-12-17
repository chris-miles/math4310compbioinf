---
published: true
title: "Comparing Biological Conditions"
subtitle: "Lesson 17 · 2027-03-24 · Week 11"
nocite: |
  @holmeshuber2019
---

## Core question

Does a treatment change one gene's expression by more than independent cultures already differ from one another?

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

## One gene in treated and control cultures

Suppose we want to know whether a drug switches on a particular stress-response gene in a human cell line. We grow six cultures separately from the same frozen stock, give the drug to three and leave three as controls.

As in Lesson 16, we sequence RNA from each culture, count the reads, normalize and take logs. We get a matrix $X$ with a row per culture and a column per gene, on the $\log_2(1+\text{CPM})$ scale. A separate table tells us which cultures got the drug.

If the treated samples are off by themselves in a PCA plot, the loadings can help us see which genes contribute to that separation. But how much did expression of this one gene differ between groups? Let's pull out its column. Here are six made-up values.

| culture | condition | expression |
|---|---|---:|
| c1 | control | 2 |
| c2 | control | 3 |
| c3 | control | 4 |
| t1 | treated | 5 |
| t2 | treated | 6 |
| t3 | treated | 7 |

```{.python .execute}
#| label: code-conditions-data
#| code-fold: true
#| code-summary: "Enter the six culture measurements"
culture_names = ["c1", "c2", "c3", "t1", "t2", "t3"]
culture_values = [2, 3, 4, 5, 6, 7]
treated_cultures = {3, 4, 5}  # list positions of t1, t2, t3
```

Look at panel A of @fig-conditions-one-gene. Every treated culture is above every control. The two groups differ by 3 on average. That looks pretty convincing until you notice that c1 and c3 differ by 2, and we did exactly the same thing to both of them. How often could we get a difference of 3 between the averages just by chance? We have few enough cultures to work this out by hand.

```{.python .execute}
#| label: fig-conditions-one-gene
#| echo: false
#| fig-width: 6
#| fig-height: 3.2
#| fig-cap: "One gene's expression in six cultures; blue circles are labeled control, orange triangles treated, and grey bars mark the labeled means. (A) The experiment's labels: the treated mean is 3 units higher, while the controls alone span 2 units. (B, C) Two relabelings of the same six values; moving one culture across the line shrinks the difference."
#| fig-alt: "Three panels of the same six values 2 to 7 named c1 to c3 and t1 to t3. Panel A labels t1, t2, t3 treated with difference 3; panel B labels c3, t1, t3 treated with difference 5/3; panel C labels c1, c2, c3 treated with difference minus 3."
labelings = [
    ("A  observed", {3, 4, 5}, "3"),
    ("B  c3, t1, t3 treated", {2, 3, 5}, "5/3"),
    ("C  reversed", {0, 1, 2}, "-3"),
]
fig, axes = plt.subplots(1, 3, sharey=True)
for ax, (title, treated_set, difference) in zip(axes, labelings):
    groups = {0: [], 1: []}
    for i, (name, value) in enumerate(zip(culture_names, culture_values)):
        position = 1 if i in treated_set else 0
        groups[position].append(value)
        ax.plot(position, value, "^" if position else "o",
                color="C1" if position else "C0", markersize=7)
        ax.text(position + 0.1, value, name, va="center", fontsize=9)
    for position, group in groups.items():
        mean = sum(group) / len(group)
        ax.plot([position - 0.35, position - 0.1], [mean, mean], color=cf.RULE)
    ax.set(xticks=[0, 1], xticklabels=["control", "treated"], xlim=(-0.5, 1.5),
           ylim=(1, 8), title=title + "\n" + rf"$\widehat\Delta(a)={difference}$")
axes[0].set_ylabel(r"Expression, $\log_2(1+\mathrm{CPM})$")
plt.show()
```

## Biological and technical replicates

Why grow three control cultures rather than measure one control culture three times? The question concerns cells of this line in general, not one particular dish. Each culture has its own small differences in cell density, growth phase, and handling, which change its RNA content, and only several independently grown cultures per condition show how large those differences are [@holmeshuber2019].

::: {#def-replicates}
## Biological and technical replicates
An *experimental unit* is the smallest entity to which a condition is independently applied; here it is one culture. *Biological replicates* are distinct experimental units in the same condition. *Technical replicates* are repeated measurements of one unit, such as sequencing one culture's RNA several times.
:::

In @fig-conditions-culture-replication we get $(2,3,4)$ by measuring c1, c2, and c3 once each. If we measured c1 three times, we might get $(1.9,2.0,2.1)$. That tells us how repeatable the measurement is. It tells us very little about what we'd get if we grew another culture.

Either way we have three rows in a table. To learn whether the drug's effect extends beyond these particular dishes, we count independent cultures. In our experiment that's $n_C=3$ controls and $n_T=3$ treated cultures, so $n=n_C+n_T=6$.

```{.python .execute}
#| label: fig-conditions-culture-replication
#| echo: false
#| fig-width: 6
#| fig-height: 3.4
#| fig-cap: "Three control cultures assayed once each, compared with one culture assayed three times; boxes give illustrative expression values. Three recorded values carry different biological evidence when they come from different numbers of independent cultures."
#| fig-alt: "One panel shows separate cultures c1, c2, c3 leading to measurements two, three, four; another shows only c1 leading to three measurements 1.9, 2.0, 2.1."
fig, ax = plt.subplots()
cf.replicate_sampling(
    ax, biological_values=[2, 3, 4], technical_values=[1.9, 2.0, 2.1],
    culture_labels=["c1", "c2", "c3"],
)
plt.show()
```

## Effect size and variability

For our stress-response gene, let's compare the average of the three treated cultures to the average of the three controls. Write $x_i$ for culture $i$'s expression measurement and $g_i\in\{C,T\}$ for its condition. The group means are
$$
\bar x_C=\frac1{n_C}\sum_{i:\,g_i=C}x_i,
\qquad
\bar x_T=\frac1{n_T}\sum_{i:\,g_i=T}x_i,
$$
and the observed *effect size* is their difference,
$$
\widehat\Delta=\bar x_T-\bar x_C .
$$
For our cultures, $\bar x_C=(2+3+4)/3=3$ and $\bar x_T=(5+6+7)/3=6$, so $\widehat\Delta=3$.

$\widehat\Delta$ estimates an unknown quantity. Imagine every culture this lab could grow and assay under each condition, and let $\mu_C$ and $\mu_T$ be the average measurements over the possible control and treated cultures. The biological question concerns $\Delta=\mu_T-\mu_C$. Our six cultures are a small sample from those populations, and new cultures would give a different $\widehat\Delta$.

The sign tells us which way the gene moved. How big an increase is 3? Each step of 1 on the $\log_2$ scale doubles the typical $1+\text{CPM}$ value, so three steps give a factor of $2^3=8$. Undo the log on each group mean to check. We get $2^6=64$ for treated cultures and $2^3=8$ for controls.

Averaging the logs and then undoing the log gives what's called the *geometric mean* of $1+\text{CPM}$. For genes well above one count per million the extra 1 matters little, so we'd call this roughly an eightfold increase in CPM. A difference of 3 *counts per million* could mean very little for an abundant gene.

How far would $\widehat\Delta$ move between repetitions? That depends on how much cultures within one condition vary. Measure the spread in condition $C$ by the sample variance
$$
s_C^2=\frac{1}{n_C-1}\sum_{i:\,g_i=C}(x_i-\bar x_C)^2 ,
$$
and define $s_T^2$ the same way. The square root of $s_C^2$, the *standard deviation* $s_C$, tells us roughly how far a control culture falls from the control mean. We divide by $n_C-1$ by convention when we estimate the mean from the same data.

For the controls, $s_C^2=\bigl((2-3)^2+0^2+(4-3)^2\bigr)/2=1$, and the treated cultures also give $s_T^2=1$. Our difference of 3 is three standard deviations. Now suppose the controls were $(0,3,6)$. Same mean, same $\widehat\Delta$, but now $s_C=3$. Would you be as convinced? We'd like a way to weigh the difference against the spread using just the six numbers and how we assigned treatment.

## A null hypothesis and relabeled cultures

Suppose the lab chose the three treated cultures at random, say by drawing names from a hat, and suppose the drug has no effect on this gene. Each culture would then have given the same measurement whether or not it received the drug, since its RNA content was set by its own growth history. The six numbers $(2,3,4,5,6,7)$ would be fixed; only their labels would be random.

::: {#def-permutation-null}
## Null hypothesis and relabelings
The *null hypothesis* $H_0$ states that the treatment does not change this gene's measured expression in any culture. A *relabeling* $a$ is a choice of $n_T$ of the $n$ cultures to call treated. The set $\mathcal A$ contains every relabeling with the experiment's group sizes, so $|\mathcal A|=\binom{n}{n_T}$.
:::

Try putting all six names back in the hat and drawing three again. Under $H_0$ we can leave all six numbers alone and change just the labels.

There are $6\times5\times4$ ways to draw three names in order. But drawing c1, c2, c3 or c3, c1, c2 gives the same group. Each group comes up in $3\times2\times1$ orders, so
$$
|\mathcal A|=\binom63=\frac{6\times5\times4}{3\times2\times1}=20.
$$
Each has probability $1/20$. Computing $\widehat\Delta(a)$ for each gives all the differences the hat alone could produce. If our difference is unusually far from zero, either the drug made a difference or we got an unusual draw.

We can't assign some conditions, like tumor versus normal tissue, by drawing names from a hat. To use the same calculation we'd have to assume that under the null, all six measurements were generated the same way and every split into two groups of three is equally plausible. We call such labels *exchangeable*. In this case the assumption does the work that random assignment did for us before.

To measure how far out a difference lies, use the two-sided statistic $S(a)=|\widehat\Delta(a)|$, since a drug could lower expression as well as raise it.

::: {#def-permutation-p-value}
## Permutation p-value
**Input:** one gene's measurements $x_1,\ldots,x_n$ and the observed labeling $a_{\mathrm{obs}}\in\mathcal A$.

**Output:** the exact permutation p-value
$$
p=\frac{\#\{a\in\mathcal A:\ S(a)\ge S_{\mathrm{obs}}\}}{|\mathcal A|},
\qquad S_{\mathrm{obs}}=S(a_{\mathrm{obs}}).
$$
:::

We count every relabeling whose absolute difference is at least as large as the one we saw. Ties count. In particular, our original labeling ties itself, so $p\ge 1/|\mathcal A|$. Under $H_0$, each relabeling has probability $1/|\mathcal A|$. Adding up those probabilities gives us the chance that the hat alone produces a difference at least this large in either direction.

::: {.algorithm}
**Algorithm: exact permutation test for one gene.**

**Input:** one measurement $x_i$ for each culture $i=1,\ldots,n$, and the indices $a_{\mathrm{obs}}$ of the $n_T$ treated cultures, with $0<n_T<n$.

**Output:** the exact permutation p-value $p$ and the list of relabeled differences for plotting.

1. Let $\mathcal A$ contain all subsets of $n_T$ culture indices. For each $a\in\mathcal A$, define the signed difference
   $$
   \widehat\Delta(a)=\frac{1}{n_T}\sum_{i\in a} x_i
   -\frac{1}{n-n_T}\sum_{i\notin a}x_i.
   $$
2. $S_{\mathrm{obs}}\leftarrow|\widehat\Delta(a_{\mathrm{obs}})|$. `// observed absolute difference`{.algorithm-comment}
3. Initialize the count $r\leftarrow0$ and the list $D\leftarrow[]$. `// start tally and list`{.algorithm-comment}
4. `For` each $a\in\mathcal A$:
   a. $d\leftarrow\widehat\Delta(a)$. `// relabeled mean difference`{.algorithm-comment}
   b. Append $d$ to $D$. `// save for null histogram`{.algorithm-comment}
   c. `If` $|d|\ge S_{\mathrm{obs}}$, set $r\leftarrow r+1$. This includes ties. `// count both tails`{.algorithm-comment}
5. `Return` $r/\binom{n}{n_T}$ and $D$. `// fraction at least as extreme`{.algorithm-comment}
:::

```{.python .execute}
#| label: code-conditions-permutation
#| code-fold: true
#| code-summary: "Exact permutation test"
#| output: false
from itertools import combinations


def mean_difference(values: list[float], treated: set[int]) -> float:
    """Treated mean minus control mean under one labeling of the cultures."""
    treated_values = [values[i] for i in range(len(values)) if i in treated]
    control_values = [values[i] for i in range(len(values)) if i not in treated]
    return (sum(treated_values) / len(treated_values)
            - sum(control_values) / len(control_values))


def permutation_p_value(values: list[float],
                        treated: set[int]) -> tuple[float, list[float]]:
    """Exact two-sided permutation p-value and the relabeled differences."""
    observed = abs(mean_difference(values, treated))
    relabeled_differences = []
    at_least_as_large = 0
    for assignment in combinations(range(len(values)), len(treated)):
        difference = mean_difference(values, set(assignment))
        relabeled_differences.append(difference)
        # the small tolerance counts exact ties despite floating-point rounding
        if abs(difference) >= observed - 1e-9:
            at_least_as_large += 1
    return at_least_as_large / len(relabeled_differences), relabeled_differences


p_value, relabeled_differences = permutation_p_value(culture_values, treated_cultures)
print("observed difference:", mean_difference(culture_values, treated_cultures))
print("relabelings:", len(relabeled_differences), "  p-value:", p_value)
```

## Worked example: all twenty relabelings

::: {#exm-conditions-permutation}
## Twenty relabelings of six cultures
We could compute two averages for each of the twenty ways to label the cultures. There's a shortcut. The six values sum to 27. Once we know the sum $t$ for the three cultures we call treated, the controls must sum to $27-t$. So
$$
\widehat\Delta(a)=\frac{t}{3}-\frac{27-t}{3}=\frac{2t-27}{3}.
$$
Try swapping c3 and t2 (@fig-conditions-one-gene, panel B). Now c3, t1, and t3 count as treated, so $t=4+5+7=16$. The difference drops to $(2\cdot16-27)/3=5/3$.

Which draws give us a difference at least as large as 3 in either direction? We need $2t-27\ge9$ or $2t-27\le-9$, so $t\ge18$ or $t\le9$. The three largest numbers give $5+6+7=18$, our original labeling. The three smallest give $2+3+4=9$, the reversed labeling in panel C. Those are the only two possibilities, so
$$
p=\frac{2}{20}=0.1 .
$$
:::

In @fig-conditions-permutation-null, most relabelings mix high and low values and give differences near zero; only the observed labeling and its reversal reach the tails.

```{.python .execute}
#| label: fig-conditions-permutation-null
#| echo: false
#| fig-width: 6
#| fig-height: 2.8
#| fig-cap: "The twenty values of the relabeled difference for the six-culture experiment, one dot per relabeling. Red dots have absolute difference at least the observed 3; they are the observed labeling and its reversal, giving p = 2/20."
#| fig-alt: "Stacked dots at ten values from minus 3 to 3 in steps of two thirds, with stack heights 1, 1, 2, 3, 3, 3, 3, 2, 1, 1. The single dots at minus 3 and plus 3 are red and labeled."
stack_heights = {}
fig, ax = plt.subplots()
for difference in sorted(relabeled_differences):
    key = round(difference, 6)
    stack_heights[key] = stack_heights.get(key, 0) + 1
    extreme = abs(difference) >= 3 - 1e-9
    ax.plot(difference, stack_heights[key], "o", markersize=9,
            color=cf.EMPHASIS if extreme else "C0")
ax.annotate("observed:\nt1, t2, t3 treated", (3, 1), xytext=(2.15, 2.6),
            ha="center", fontsize=9, arrowprops={"arrowstyle": "-", "color": cf.RULE})
ax.annotate("reversed:\nc1, c2, c3 treated", (-3, 1), xytext=(-2.15, 2.6),
            ha="center", fontsize=9, arrowprops={"arrowstyle": "-", "color": cf.RULE})
ax.set(xlabel=r"Relabeled difference $\widehat\Delta(a)$",
       ylabel="Relabelings", xticks=range(-3, 4), yticks=[1, 2, 3],
       xlim=(-3.5, 3.5), ylim=(0.4, 3.6))
plt.show()
```

The observed labeling is as extreme as six numbers allow, yet $p=0.1$. With equal group sizes, reversing every label is also an allowed relabeling and turns $\widehat\Delta$ into $-\widehat\Delta$, so the two-sided count always includes the observed labeling and its reversal. With $n_C=n_T$ cultures per condition, the smallest attainable p-value is therefore
$$
p_{\min}=\frac{2}{\binom{2n_C}{n_C}},
$$
which is $2/20=0.1$ for $n_C=3$, $2/70\approx0.029$ for $n_C=4$, and $2/252\approx0.008$ for $n_C=5$. With three cultures per condition, no data can give this test a p-value below 0.1. That limit belongs to the experimental design and can be computed before any RNA is sequenced.

::: {.callout-note title="Key idea"}
A permutation p-value ranks the observed difference among the differences produced by relabeling whole experimental units. The number of independent units, not the number of measurements, determines how finely that ranking can resolve evidence.
:::

## Why the permutation p-value is calibrated

Suppose the drug does nothing. How often would we report $p\le0.1$? In our example just two of the twenty equally likely draws give a p-value that small. That's $2/20=0.1$. At a cutoff of $0.05$, none do. We'd like to know that whatever cutoff we pick in advance, the chance of a false alarm is at most that cutoff.

::: {#thm-permutation-calibration}
## Permutation p-values are calibrated
Suppose $H_0$ holds and the observed labeling was drawn uniformly at random from $\mathcal A$. Then for every $\alpha\in[0,1]$,
$$
P(p\le\alpha)\le\alpha .
$$
:::

::: {.proof}
Under $H_0$ the measurements do not depend on which labeling was drawn, so the statistics $S(a)$, $a\in\mathcal A$, form one fixed list. The p-value that labeling $a$ would report is
$$
p(a)=\frac{\#\{a'\in\mathcal A:\ S(a')\ge S(a)\}}{|\mathcal A|},
$$
and the reported p-value is $p(a_{\mathrm{obs}})$. Collect the labelings that would report $p\le\alpha$ in $\mathcal R=\{a\in\mathcal A: p(a)\le\alpha\}$; if $\mathcal R$ is empty there is nothing to prove. Otherwise let $b\in\mathcal R$ have the smallest statistic. Every member of $\mathcal R$ has a statistic at least $S(b)$, so
$$
|\mathcal R|\le\#\{a':\ S(a')\ge S(b)\}=p(b)\,|\mathcal A|\le\alpha\,|\mathcal A| .
$$
Since $a_{\mathrm{obs}}$ is uniform on $\mathcal A$,
$$
P(p\le\alpha)=\frac{|\mathcal R|}{|\mathcal A|}\le\alpha.
$$
:::

A p-value with this property is called *calibrated*. The randomness here is in the draw of labels, with the measurements held fixed: with an inactive drug, a rule that reports a change whenever $p\le0.05$ does so in at most 5% of experiments. The bound can be loose, since in the six-culture design no labeling gives $p\le0.05$ at all.

In the example, $p=0.1$ answers one question: how often the hat alone produces a difference this large. The estimated change, roughly eightfold, is a separate number, and $p=0.1$ says only that three cultures per condition cannot separate that change from a lucky draw at the 0.05 level. It is not the probability that the drug has no effect, which would require a model of how often drugs affect genes.

Exact enumeration costs $\mathcal O(n)$ work for each of the $\binom{n}{n_T}$ relabelings, about $1.4\times10^{11}$ relabelings for twenty cultures per condition, so large designs sample relabelings at random instead.

## Variability and the number of cultures

We saw two sets of controls with the same mean but different spreads. How much does that spread matter for the p-value? In our six-culture example, $p=0.1$ was already as small as it could get. With five cultures per condition we have $\binom{10}{5}=252$ labelings, so the smallest possible two-sided p-value is $2/252$.

In both experiments below, $\bar x_C=4$, $\bar x_T=5$, and $\widehat\Delta=1$. The within-condition standard deviation is about 0.3 in the first and about 1.1 in the second.

```{.python .execute}
#| label: code-conditions-compare-spread
#| code-fold: true
#| code-summary: "Compare permutation tests at two levels of variability"
experiments = {
    "Low spread": ([3.6, 3.8, 4.0, 4.2, 4.4], [4.6, 4.9, 5.0, 5.1, 5.4]),
    "High spread": ([2.6, 3.4, 3.9, 4.6, 5.5], [3.3, 4.4, 5.3, 5.8, 6.2]),
}

permutation_results = {}
for title, (control, treated) in experiments.items():
    values = control + treated
    treated_indices = set(range(len(control), len(values)))
    permutation_results[title] = permutation_p_value(values, treated_indices)
```

```{.python .execute}
#| label: fig-conditions-spread
#| echo: false
#| fig-width: 6
#| fig-height: 4.6
#| fig-cap: "Two experiments with five cultures per condition and the same difference in means, 1 (top), and the 252 relabeled differences for each (bottom); red lines mark the observed difference and its negative. Larger culture-to-culture spread widens the relabeling distribution, so the same difference becomes far less unusual."
#| fig-alt: "Top left: tightly clustered control values near 4 and treated values near 5 with no overlap. Top right: widely spread overlapping values. Bottom left: a narrow histogram with red lines at plus and minus 1 in its extreme tails, p = 0.008. Bottom right: a wide histogram with the red lines inside its bulk, p = 0.206."
fig, axes = plt.subplots(2, 2)
for column, (title, (control, treated)) in enumerate(experiments.items()):
    p, differences = permutation_results[title]
    top, bottom = axes[0, column], axes[1, column]
    top.plot([0] * 5, control, "o", color="C0", alpha=0.8)
    top.plot([1] * 5, treated, "^", color="C1", alpha=0.8)
    top.set(xticks=[0, 1], xticklabels=["control", "treated"], xlim=(-0.6, 1.6),
            ylim=(2, 7), title=title)
    bottom.hist(differences, bins=np.arange(-2.3, 2.4, 0.2), color="C0",
                edgecolor="none", alpha=0.9)
    for observed in (-1, 1):
        bottom.axvline(observed, color=cf.EMPHASIS, linestyle="--")
    bottom.set(xlim=(-2.3, 2.3), ylim=(0, 60), title=f"p = {p:.3f}",
               xlabel=r"Relabeled difference $\widehat\Delta(a)$")
for observed in (-1, 1):
    axes[1, 0].annotate("1 relabeling", (observed, 1), xytext=(observed * 1.15, 14),
                        ha="left" if observed > 0 else "right", fontsize=8,
                        arrowprops={"arrowstyle": "-", "color": cf.RULE})
axes[0, 0].set_ylabel(r"Expression, $\log_2(1+\mathrm{CPM})$")
axes[1, 0].set_ylabel("Relabelings")
plt.show()
```

Compare the two experiments in @fig-conditions-spread. When cultures cluster tightly, swapping even one pair pulls the means closer together. Only the observed labeling and its reversal give a difference as large as 1 in absolute value, so $p=2/252\approx0.008$.

Now let the two groups overlap. Swapping a high control with a low treated culture barely changes the means if their measurements are close. Here 52 relabelings give differences of at least 1 in absolute value, so $p=52/252\approx0.21$. As the within-condition spread grows, the relabeling distribution widens. Growing more cultures helps twice over. It lowers $p_{\min}$ and makes each mean less sensitive to one unusual culture.

## When relabeling is not justified

Could we get a smaller p-value by sequencing the same six cultures three times each? Suppose the technical deviations are $-0.1$, $0$, and $+0.1$. Let's see what goes wrong if we count all eighteen assays as independent replicates.

```{.python .execute}
#| label: code-conditions-pseudoreplication
#| code-fold: true
#| code-summary: "Relabel technical assays as if they were independent"
#| output: false
assay_offsets = [-0.1, 0.0, 0.1]  # repeatability of the assay on one culture
assay_values = []
for value in culture_values:
    for offset in assay_offsets:
        assay_values.append(value + offset)
treated_assays = set(range(9, 18))  # the nine assays of t1, t2, t3
assay_p, assay_differences = permutation_p_value(assay_values, treated_assays)
print("observed difference:", round(mean_difference(assay_values, treated_assays), 3))
print("relabelings:", len(assay_differences), "  p-value:", round(assay_p, 6))
```

Our estimate of the change is still 3. Somehow we've gone from $p=0.1$ to $p=2/48620\approx0.00004$ without growing a single new culture. Where did all those extra relabelings come from?

We're allowing one assay of c1 to be treated and another assay of the *same culture* to be a control. We could never have done that in the experiment. The drug went into the whole dish.

Measurements of that dish differ by about $0.1$, much less than measurements of different cultures. Treating them as independent makes the relabeling distribution too narrow and the observed difference look unusually large [@holmeshuber2019]. This is called *pseudoreplication*. Relabel whatever we assigned to treatment. Here we assigned whole cultures, so we can average the measurements of each culture first, then relabel the six cultures.

What if we sequenced all treated cultures on one day and all controls on another? We'd still calculate $p=0.1$ for these six values. But the same calculation could just as well be testing for a difference between days. We can't separate the two effects (@thm-pca-confounding). In a paired experiment, we also need to restrict which labels we swap (@exr-conditions-paired).

## Exercises

::: {#exr-conditions-enumerate}
List all twenty relabelings of the six-culture example with their treated sums $t$ and differences $\widehat\Delta(a)$, and check the stack heights in @fig-conditions-permutation-null. What would the one-sided p-value be for a statistic $\widehat\Delta(a)$ chosen in advance to detect an increase?
:::

::: {#exr-conditions-spread}
Replace the cultures by controls $(1,3,5)$ and treated $(4,6,8)$. Show that $\widehat\Delta$ is unchanged, compute both sample variances, and find the exact two-sided permutation p-value by hand. Explain why it differs from $0.1$.
:::

::: {#exr-conditions-unit}
A study feeds four mice a test diet and four a control diet, then measures a gene in three tissue sections from each mouse. Identify the experimental unit, the number of allowed relabelings, and the smallest attainable two-sided p-value.
:::

::: {#exr-conditions-paired}
Cells from each of three donors are split into a control and a treated dish, giving (control, treated) measurements $(2,4)$, $(5,6)$, and $(3,5)$. Using the mean within-donor difference as the statistic and swapping labels only within donors, list the allowed relabelings and compute the exact two-sided p-value.
:::

::: {#exr-conditions-interpret}
A collaborator summarizes the six-culture experiment as "$p=0.1$, so there is a 10% chance the drug works, and the gene does not respond." Rewrite the summary correctly, reporting both the effect size and the p-value.
:::

::: {#refs}
**References**
:::
