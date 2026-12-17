---
published: true
title: "Evolutionary Distances and UPGMA"
subtitle: "Lesson 13 · 2027-03-03 · Week 8"
nocite: |
  @compeau2015, @durbin1998
---

## Core question

Which samples share a more recent ancestor?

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

## From sampled sequences to shared ancestry

Suppose we've sequenced DNA from several organisms or viruses. Which two shared an ancestor most recently?

We'd like to compare each sequence to its ancestor's, but we usually can't go back and sequence the ancestor. We can compare the descendants. Substitutions along the way can leave different letters at corresponding positions. We use those differences to infer a *phylogeny*, or evolutionary tree. Its branching pattern tells us which samples we think share a more recent ancestor, and the lengths of the branches can tell us how much the sequences changed.

During the 2003 SARS outbreak, researchers wanted to know which animal the new coronavirus had come from. An early guess was birds, by analogy with bird flu. The viral genome sequenced in April 2003 ruled them out.

Coronavirus genomes differ in which genes they contain and in what order. So researchers picked one gene the viruses shared, the gene for the Spike protein the virus uses to attach to host cells. They aligned that gene across coronaviruses from patients and animals. The closest relatives of the human viruses came from palm civets [@compeau2015].

That comparison can only rank the viruses we actually sampled. Later sampling of bats suggested that the virus passed through civets on its way to humans. The closest match in the first sample didn't tell us where the virus originated.

The sequences must be *homologous*: descended from a corresponding sequence in a common ancestor. Our input is a supplied *multiple alignment*, with one sequence per row and corresponding positions in the same columns. @fig-upgma-data shows a made-up alignment of four samples beside the kind of tree we want to infer from it.

```{.python .execute}
#| label: fig-upgma-data
#| echo: false
#| fig-width: 6
#| fig-height: 2
#| fig-cap: "A made-up alignment of four sampled sequences (left), with shaded columns where the rows differ, and the rooted tree these differences suggest (right). Tips are the samples, internal nodes are unobserved ancestors, and branch extents are drawing coordinates. A and B, which differ at one column, share the most recent ancestor."
#| fig-alt: "Four rows of eight DNA letters labeled A to D, with five shaded columns. To the right, a tree with root at the left: D branches off first, then C, then A and B as sister tips."
samples = {"A": "ACGTACGT", "B": "ACGTTCGT", "C": "ATGTTCGA", "D": "ACGACCAA"}
target_tree = {"name": "", "length": 0, "children": [
    {"name": "", "length": 1, "children": [
        {"name": "", "length": 1, "children": [
            {"name": "A", "length": 1}, {"name": "B", "length": 1}]},
        {"name": "C", "length": 2}]},
    {"name": "D", "length": 3},
]}
fig, axes = plt.subplots(1, 2, width_ratios=[2.2, 1])
cf.multiple_alignment(axes[0], samples)
cf.tree(axes[1], target_tree)
axes[1].set_ylim(axes[0].get_ylim())  # put each tip level with its row
plt.show()
```

Try counting the differences in @fig-upgma-data. A and B disagree in just one column (column 5), A and C in three, and D differs from each of the others in four.

If we lined up the wrong positions, we'd count some of our alignment mistakes as evolutionary changes. Here we'll take the alignment as given and keep only columns where we know all four bases. That way every pair gets compared at the same positions. Can we build a tree from a table of these differences?

## Observed differences and evolutionary distance

The Hamming distance between A and B is 1. But we'd get the same answer for one mismatch in a thousand bases as we did for one in eight. Divide by the number $L$ of columns we kept to get the *mismatch fraction*
$$
f_{ij}=\frac{1}{L}\sum_{\ell=1}^L
\mathbf{1}\{x^{(i)}_\ell\ne x^{(j)}_\ell\}.
$$
The indicator contributes one at a mismatch and zero otherwise, so $f_{ij}$ is the fraction of columns where samples $i$ and $j$ differ. For A and B the only 1 is in column 5, so
$$
f_{AB}=\frac{0+0+0+0+1+0+0+0}{8}=\frac18.
$$
In the same way, $f_{BC}=2/8$, $f_{AC}=3/8$, and $f_{AD}=f_{BD}=f_{CD}=4/8$ (@fig-upgma-data).

The matrix is symmetric and nonnegative with zeros on the diagonal. Since we're using the same columns for every comparison, it also satisfies the triangle inequality $f_{ij}\leq f_{ik}+f_{kj}$. Wherever $i$ and $j$ differ, at least one must differ from $k$.

Mismatch fractions describe the observed letters, not the full history of substitutions. Along a lineage, A could change to G and later back to A, leaving no mismatch. A change to G followed by T leaves one mismatch after two substitutions. This loss of historical information becomes substantial for divergent sequences [@durbin1998].

An *evolutionary distance* estimates the expected number of substitutions per site along the path between two samples. Unlike a mismatch fraction, it can exceed one. The tree algorithm takes these distances as input, whether they come from a substitution model or from raw mismatch counts.

### A correction for hidden substitutions
For A and D we saw four mismatches in eight columns. How many substitutions might we have missed? We need a model for how bases change. The Jukes–Cantor model assumes equal base frequencies and equal rates for changes between each pair of different bases. Its predicted mismatch fraction after total path distance $d$ is
$$
f=\frac34\left(1-e^{-4d/3}\right).
$$
We have the opposite problem. We can count mismatches in the alignment, and we'd like to estimate $d$. Taking the model formula as given, first solve for the exponential, $e^{-4d/3}=1-\tfrac43 f$. Now take the natural log of both sides and multiply by $-3/4$ to get
$$
d=-\frac34\ln\left(1-\frac43f\right),\qquad 0\leq f<\frac34.
$$
When two sequences barely differ, we'd expect few hidden substitutions. Check A and B, where $f=1/8$ gives $d\approx0.137$. For A and D, $f=1/2$ gives $d=-\tfrac34\ln\tfrac13\approx0.824$, so raw mismatches already miss about two-fifths of the estimated substitutions (@fig-upgma-saturation).

Why does the curve level off at $3/4$? Imagine drawing the two bases independently, with A, C, G, and T equally likely. Whatever you draw first, three of the four choices for the second base give a mismatch. As the lineages diverge, the model approaches that situation.

We say the mismatch fraction *saturates*. Even a large increase in $d$ barely changes $f$. Going the other way, a small sampling error in $f$ can make a big difference in our estimate of $d$. The correction grows without bound as $f$ approaches $3/4$ and gives no finite real estimate at or above $3/4$ [@durbin1998].

```{.python .execute}
#| label: fig-upgma-saturation
#| echo: false
#| fig-cap: "Expected mismatch fraction under the Jukes-Cantor model (blue) and the line on which every substitution stays visible (dashed). The red arrow is the correction for samples A and D, from an observed fraction of 1/2 to about 0.82 substitutions per site. Near the 3/4 level, extra substitutions barely change the observed fraction."
#| fig-alt: "A rising concave curve of mismatch fraction against substitutions per site approaches a dotted horizontal line at 0.75; a dashed diagonal line rises above it. A red horizontal arrow at height 0.5 runs from the diagonal at 0.5 to the curve at about 0.82."
distance = np.linspace(0, 3, 301)
mismatch = 0.75 * (1 - np.exp(-4 * distance / 3))
f_ad = 0.5
d_ad = -0.75 * np.log(1 - 4 * f_ad / 3)
fig, ax = plt.subplots()
ax.plot(distance, mismatch, label="Expected mismatch fraction")
ax.plot([0, 1], [0, 1], "--", color=cf.RULE, label="Every change remains visible")
ax.axhline(0.75, color=cf.RULE, linewidth=0.8, linestyle=":")
ax.text(3, 0.77, "3/4", ha="right", va="bottom", fontsize=9, color=cf.RULE)
ax.annotate("", xy=(d_ad, f_ad), xytext=(f_ad, f_ad),
            arrowprops={"arrowstyle": "->", "color": cf.EMPHASIS, "lw": 1.5})
ax.text((f_ad + d_ad) / 2, f_ad + 0.02, "A, D", ha="center", va="bottom",
        fontsize=9, color=cf.EMPHASIS)
ax.set(xlabel="Evolutionary distance (substitutions per site)",
       ylabel="Mismatch fraction", ylim=(0, 1))
ax.legend(loc="lower right")
plt.show()
```

## What the tree must explain

We have distances like $d_{AB}\approx0.137$ and $d_{AD}\approx0.824$. How would we check whether a tree agrees with those numbers?

In a rooted tree, one node represents the ancestor of all our samples. We call it the *root*. Its *leaves* or *tips* are the sampled sequences. Internal nodes represent inferred common ancestors. Give each edge $e$ a nonnegative length $\ell_e$. To get from tip $i$ to tip $j$ in tree $T$, follow the unique path $P_T(i,j)$ between them and add the lengths,
$$
d_T(i,j)=\sum_{e\in P_T(i,j)}\ell_e.
$$
These are *additive tree distances*. Given the tree, we could trace the path from A to B and add up the branch lengths. We'd like to go the other way and work out the tree from the sums [@compeau2015].

::: {#def-distance-tree-problem}
## Distance-based tree reconstruction
**Input:** an $n\times n$ distance matrix $D=(d_{ij})$ for $n$ sampled sequences.

**Output:** a tree $T$ with the samples as tips and nonnegative branch lengths that *fits* $D$: $d_T(i,j)=d_{ij}$ for every pair $i,j$.
:::

Some tables of distances won't fit any tree exactly. Even if we get every distance right, where do we put the root? Sliding it along an edge doesn't change the distance between any two tips. UPGMA adds a *molecular-clock assumption*. All lineages accumulate substitutions at the same rate and we sample the tips at the same time. Equal rates over equal times give every root-to-tip path the same length [@durbin1998].

From any node $u$, the distance down to a tip below it is the same whichever tip we pick. Call this distance its *height* $h_u$. Tips have height zero. Going from $u$ through its child $v$ to a tip gives $h_u=\ell_{uv}+h_v$, so the branch length is $\ell_{uv}=h_u-h_v$.

If $u$ is the most recent common ancestor of tips $i,j$, their paths to $u$ have equal length. Therefore
$$
d_{ij}=2h_u.
$$
Heights are measured in substitutions per site; converting them to calendar ages requires a calibrated substitution rate.

::: {.callout-note title="Key idea"}
Under a molecular clock, the distance between two tips is twice the height of their most recent common ancestor. The smallest distance in the matrix therefore marks the most recent split, so merging the closest pair first recovers that split.
:::

::: {#def-ultrametric}
## Ultrametric distances
A symmetric, nonnegative matrix with zero diagonal is *ultrametric* if
$$
d_{ij}\leq\max(d_{ik},d_{jk})
\quad\text{for every }i,j,k.
$$
Equivalently, among the three distances for any three tips, the largest two are equal. All three may be equal.
:::

A clock tree has this property. For three tips, either all share the same most recent common ancestor, or two meet below the ancestor they share with the third. In the latter case, the two distances to the third tip are equal and larger. This gives an observable constraint on the matrix, stronger than the ordinary triangle inequality.

## UPGMA: merge the closest clusters

Suppose we join A and B first. How far is this new group from C? We know how far A is from C and how far B is from C, so let's average those two numbers.

UPGMA starts with one cluster per tip and merges clusters into groups with a shared ancestor. It builds a clock tree even when the distances don't fit one exactly [@compeau2015]. For clusters $P$ and $Q$, average over all pairs with one tip in each cluster,
$$
d(P,Q)=\frac{1}{|P||Q|}\sum_{i\in P}\sum_{j\in Q}d_{ij}.
$$
The U in UPGMA stands for *unweighted* (the full name is *unweighted pair group method with arithmetic mean*). So why are there weights in the update below? We're giving each pair of tips the same weight. A cluster of two tips contributes twice as many pairs as a cluster of one.

After merging $P$ and $Q$, we have $|P||K|$ pairs from $P$ to $K$ and $|Q||K|$ from $Q$ to $K$. Multiply each average by its number of pairs to get the sum, then divide by the total number of pairs.
$$
\begin{aligned}
d(P\cup Q,K)
&=\frac{|P||K|d(P,K)+|Q||K|d(Q,K)}{(|P|+|Q|)|K|}\\
&=\frac{|P|d(P,K)+|Q|d(Q,K)}{|P|+|Q|}.
\end{aligned}
$$
This update avoids revisiting every original pair.

::: {.algorithm}
**Algorithm: UPGMA.**

**Input:** a symmetric $n\times n$ matrix of nonnegative tip distances $d_{ij}$ with $d_{ii}=0$, for $n\geq 1$ distinctly named samples.

**Output:** a rooted tree with the $n$ samples as tips, node heights and branch lengths, plus the merge history.

1. Initialize the active list to $(\{1\},\ldots,\{n\})$ in sample order. `// one cluster per tip`{.algorithm-comment}
2. `For` each singleton $P=\{i\}$, set its size $m_P\leftarrow 1$ and its height $h_P\leftarrow 0$. `// tips have height zero`{.algorithm-comment}
3. `For` each pair $i<j$, set $d(\{i\},\{j\})\leftarrow d_{ij}$. Use this value in both orders. `// copy the tip distances`{.algorithm-comment}
4. `While` the active list contains at least two clusters:
   a. Choose distinct active clusters $P,Q$ with smallest $d(P,Q)$. Among tied pairs with $P$ before $Q$, take the earliest $P$ in the active list, then the earliest $Q$ after it.
   b. $\delta\leftarrow d(P,Q)$, $M\leftarrow P\cup Q$, $m_M\leftarrow m_P+m_Q$, and $h_M\leftarrow\delta/2$. `// merge at height δ/2`{.algorithm-comment}
   c. Add branches from $M$ to $P$ and $Q$ with lengths $h_M-h_P$ and $h_M-h_Q$. `// subtract heights`{.algorithm-comment}
   d. `For` each other active cluster $K$,
      $$d(M,K)\leftarrow\frac{m_P\,d(P,K)+m_Q\,d(Q,K)}{m_M}.$$
      `// weight by cluster size`{.algorithm-comment}
   e. Record the merge $(P,Q,\delta,h_M)$. Remove $P,Q$ from the active list and append $M$.
5. `Return` the tree rooted at the sole remaining cluster and the merge history.
:::

The merge distances never decrease. If $\delta$ is the current minimum, each distance from the new cluster is a weighted average of two distances that are both at least $\delta$:
$$
d(P\cup Q,K)\geq\min\{d(P,K),\,d(Q,K)\}\geq\delta,
$$
and the retained distances are also at least $\delta$. Parent heights therefore never lie below child heights, so the algorithm produces nonnegative branches even when its input is not ultrametric.

## Four samples, three merges

Distances estimated from finite sequences are rarely exactly ultrametric, because sampling noise and departures from a clock perturb them. Suppose a distance estimator supplies the matrix below, in units of $0.01$ substitutions per site for convenient hand arithmetic (an entry 4 means 0.04). It is close to ultrametric but not exactly so: in the triple A, B, C the two largest distances are 7 and 9.

::: {#exm-upgma-four-samples}
## UPGMA on four samples

| | A | B | C | D |
|---|---:|---:|---:|---:|
| A | 0 | 4 | 7 | 16 |
| B | 4 | 0 | 9 | 18 |
| C | 7 | 9 | 0 | 20 |
| D | 16 | 18 | 20 | 0 |

The closest pair is A,B at distance 4. Their parent U has height 2, and both terminal branches have length 2. Averaging over tip pairs gives
$$
d(AB,C)=\frac{7+9}{2}=8,
\qquad d(AB,D)=\frac{16+18}{2}=17.
$$
The smallest remaining distance is $d(AB,C)=8$, so AB merges with C. Their parent V has height 4; the branch V→U has length $4-2=2$, while V→C has length 4. The clusters now have unequal sizes, and the weights matter:
$$
d(ABC,D)=\frac{2\,d(AB,D)+1\,d(C,D)}{3}
=\frac{2(17)+20}{3}=18.
$$
A quick check is to average the three original distances from D. We get $(16+18+20)/3=18$. If we skipped the weights and used $(17+20)/2=18.5$, we'd count the pair C,D as heavily as A,D and B,D combined. The root R has height 9, with branch lengths 5 to V and 9 to D.
:::

Under the clock model, A and B share the most recent ancestor, C joins their lineage earlier, and D separates earlier still; the heights 0.02, 0.04, and 0.09 substitutions per site are not dates. A is not inferred to be the ancestor of B: both are observed tips descending from U.

The tree cannot reproduce every input. Its paths from A and from B to C both have length $2+2+4=8$, where the matrix has 7 and 9, and all three paths to D have length 18, where it has 16, 18, and 20. Each path distance between two merged clusters is the average of the input distances it replaces, so comparing input and path distances shows how far the data depart from a clock.

## Computing and drawing the result

The implementation stores a size, a height, and the distances for each active cluster. It returns a nested tree, with each node's name, children, and branch length from its parent, and the merge history for comparison with the hand calculation.

```{.python .execute}
#| label: code-upgma
#| code-fold: true
#| code-summary: "upgma"
#| output: false
import numpy as np

def upgma(labels: list[str], matrix: np.ndarray) -> tuple[dict, list[tuple]]:
    """Return an average-linkage clock tree and its merge history."""
    matrix = np.asarray(matrix, dtype=float)
    n = len(labels)
    if n == 0 or len(set(labels)) != n or matrix.shape != (n, n):
        raise ValueError("Use distinct labels and a matching nonempty square matrix.")

    active = list(range(n))
    sizes = dict.fromkeys(active, 1)
    heights = dict.fromkeys(active, 0.0)
    members = {i: (labels[i],) for i in active}
    nodes = {i: {"name": labels[i], "length": 0.0, "children": []} for i in active}
    distances = {}
    for i in range(n):
        for j in range(i + 1, n):
            distances[i, j] = matrix[i, j]
    history = []
    next_id = n

    while len(active) > 1:
        # Sorted identifiers make the first minimizing pair the tie rule.
        pairs = []
        for position, i in enumerate(active):
            for j in active[position + 1:]:
                pairs.append((i, j))
        i, j = min(pairs, key=lambda pair: distances[pair])
        delta = distances[i, j]
        height = delta / 2
        history.append((members[i], members[j], float(delta), float(height)))

        nodes[i]["length"] = height - heights[i]
        nodes[j]["length"] = height - heights[j]
        nodes[next_id] = {"name": "", "length": 0.0,
                          "children": [nodes[i], nodes[j]]}
        sizes[next_id] = sizes[i] + sizes[j]
        heights[next_id] = height
        members[next_id] = members[i] + members[j]
        remaining = [k for k in active if k not in (i, j)]
        for k in remaining:
            distance_i = distances[tuple(sorted((i, k)))]
            distance_j = distances[tuple(sorted((j, k)))]
            distances[k, next_id] = (
                sizes[i] * distance_i + sizes[j] * distance_j
            ) / sizes[next_id]
        active = remaining + [next_id]
        next_id += 1

    return nodes[active[0]], history


labels = ["A", "B", "C", "D"]
distances = np.array([
    [0, 4, 7, 16],
    [4, 0, 9, 18],
    [7, 9, 0, 20],
    [16, 18, 20, 0],
])
clock_tree, merge_history = upgma(labels, distances)
assert [step[2] for step in merge_history] == [4, 8, 18]
assert [step[3] for step in merge_history] == [2, 4, 9]
merge_history
```

```{.python .execute}
#| label: fig-upgma-clock-tree
#| echo: false
#| fig-width: 6
#| fig-height: 3
#| fig-cap: "UPGMA tree for the matrix of @exm-upgma-four-samples. Parentheses give node heights in units of 0.01 substitutions per site; all tips have height zero, and internal branches carry their lengths. The tips line up because UPGMA imposes a clock, even though the input distances were not exactly ultrametric."
#| fig-alt: "Root at the left branches to D and a cluster containing C and the sister tips A and B; all four tips have the same horizontal coordinate."
fig, ax = plt.subplots()
# Label the internal nodes of clock_tree from the upgma example.
clock_tree["name"] = "R (9)"
clock_tree["children"][1]["name"] = "V (4)"
clock_tree["children"][1]["children"][1]["name"] = "U (2)"
cf.tree(ax, clock_tree, show_lengths=True)
plt.show()
```

## Why exact ultrametric input is recovered

In our example we averaged 7 and 9 to get 8. If the distances came from an exact clock tree, could we have two different numbers to average?

Under a clock, the closest tips meet at the youngest ancestral height because their distance is twice that height. Once we merge them, every tip in the new cluster meets a given outside tip at the same older ancestor. So all their distances to that tip are identical. Averaging keeps that distance, and we can repeat the argument at the next merge.

::: {#thm-upgma-recovery}
## Exact distance recovery
Given an ultrametric distance matrix, UPGMA constructs a rooted tree whose tip-to-tip path distances equal every input distance. Tied merges may resolve a group in different orders, which only adds internal edges of length zero.
:::

::: {.proof}
Here's the property we'll check after each merge (an *invariant*). Pick any two active clusters $P,Q$. Every distance from a tip in one to a tip in the other should agree with the distance we stored,
$$
d_{ij}=d(P,Q)\qquad\text{for every }i\in P,\ j\in Q,
$$
which holds initially for singletons. Suppose $P,Q$ merge at minimum distance $\delta$, and let $K$ be another active cluster. For tips $i\in P$, $j\in Q$, $k\in K$, the invariant gives the triple
$$
d_{ij}=\delta,\qquad d_{ik}=d(P,K)\geq\delta,\qquad d_{jk}=d(Q,K)\geq\delta.
$$
If the last two differed, the larger would be the unique largest distance in the triple, which ultrametricity forbids. Hence
$$
d(P\cup Q,K)=\frac{|P|\,d(P,K)+|Q|\,d(Q,K)}{|P|+|Q|}=d(P,K)=d(Q,K),
$$
so every original distance from $P\cup Q$ to $K$ equals the stored one, and the invariant survives the merge.

When $i,j$ first share a cluster, the merge distance is therefore $\delta=d_{ij}$. The new node has height $\delta/2$. On the way down to either tip we're adding differences of heights, so the intermediate heights cancel and the tip has height zero. This gives
$$
d_T(i,j)=\frac{\delta}{2}+\frac{\delta}{2}=d_{ij}.
$$
:::

When the distances are ultrametric, the two numbers we're averaging are equal. Weighting them differently can't change the result. The weights changed a distance in @exm-upgma-four-samples only because that matrix is not ultrametric.

### Computational cost

With $k$ active clusters, searching all pairs costs $\mathcal{O}(k^2)$ and updating distances costs $\mathcal{O}(k)$. Summing over the $n-1$ merges gives $\mathcal{O}(n^3)$ time and $\mathcal{O}(n^2)$ space for this straightforward implementation, assuming constant-time arithmetic and dictionary lookups.

## When evolutionary rate changes the answer

A small distance can reflect a recent ancestor, a slow rate, or both. Without a clock, the smallest entry of a matrix need not pair two tips that are neighbors in the tree that produced it [@compeau2015]. Suppose the true tree separates the pair A,B from the pair C,D. Give A and C terminal branches of length 1, B and D terminal branches of length 8, and the edge connecting the pairs length 1, all in the same hundredths-of-a-substitution units. Summing along the paths gives

| | A | B | C | D |
|---|---:|---:|---:|---:|
| A | 0 | 9 | 3 | 10 |
| B | 9 | 0 | 10 | 17 |
| C | 3 | 10 | 0 | 9 |
| D | 10 | 17 | 9 | 0 |

A and C have the smallest distance, 3, even though they belong to different pairs in the true tree. UPGMA joins these slowly changing tips first. This changes the branching pattern, not merely its branch lengths.

```{.python .execute}
#| label: code-upgma-clock-failure
#| code-fold: true
#| code-summary: "Run UPGMA on the unequal-rate distances"
#| output: false
# Reuse upgma and the sample labels A through D from the first example.
unequal_rate_distances = np.array([
    [0, 9, 3, 10],
    [9, 0, 10, 17],
    [3, 10, 0, 9],
    [10, 17, 9, 0],
])
wrong_tree, wrong_merges = upgma(labels, unequal_rate_distances)
wrong_merges
```

Once UPGMA merges A and C, you can check that the average distances to B and D are both 9.5. The tie rule brings B in next, and the final merge happens at distance 12. The A-to-C path still has length 3, while the A-to-B path now has length 9.5 instead of 9. Sequencing longer stretches of DNA wouldn't fix this mistake. Our input distances were already exact. The clock assumption was wrong.

```{.python .execute}
#| label: fig-upgma-rate-failure
#| echo: false
#| fig-width: 6
#| fig-height: 6
#| fig-cap: "An unequal-rate tree and UPGMA's reconstruction from its exact distances. The true tree pairs A with B and C with D; UPGMA instead joins the slowly changing A and C. Horizontal extents show branch lengths in both panels."
#| fig-alt: "Two trees with root drawn at the left. In the true tree A and C have short terminal branches and B and D long ones. UPGMA pairs A and C and places all tips at the same horizontal coordinate."
# Compare the known tree to wrong_tree computed from the unequal-rate distances.
true_tree = {"name": "", "length": 0, "children": [
    {"name": "", "length": 0.5, "children": [
        {"name": "A", "length": 1}, {"name": "B", "length": 8}]},
    {"name": "", "length": 0.5, "children": [
        {"name": "C", "length": 1}, {"name": "D", "length": 8}]},
]}
fig, axes = plt.subplots(2, 1)
cf.tree(axes[0], true_tree)
cf.tree(axes[1], wrong_tree)
axes[0].set_title("True tree: root drawn at the middle of the connecting edge")
axes[1].set_title("UPGMA: closest tips are joined")
for ax in axes:
    ax.set_xlim(-0.5, 10)
plt.show()
```

We can still learn something from these distances. Adding $d_{AB}+d_{CD}=9+9=18$ counts each outer branch once. The other two pairings give $d_{AC}+d_{BD}=3+17=20$ and $d_{AD}+d_{BC}=10+10=20$. They count the same four branches and cross the connecting edge twice. So we can even recover that edge's length, $(20-18)/2=1$.

Methods for additive distances can use such relationships without imposing a clock. Neighbor joining is one example and normally returns an unrooted tree [@durbin1998; @compeau2015].

Think back to the SARS example. The civet viruses had the smallest distances to the human viruses in that sample. If some lineages accumulated changes more slowly than others, the smallest distance needn't point to the most recent common ancestor. And from the distances alone we can't tell which columns of the alignment differed.

## Exercises

::: {#exr-upgma-mismatches}
Apply the Jukes–Cantor correction to the mismatch fractions of the alignment in @fig-upgma-data, then run UPGMA on the corrected distances. Does the result agree with the tree drawn there? Which triple of samples violates the ultrametric condition?
:::

::: {#exr-upgma-path-checks}
For the tree in @exm-upgma-four-samples, list all six edge lengths and all six tip-to-tip path distances, and compare the path distances with the input matrix. If the substitution rate is 0.01 substitutions per site per million years, what calendar age corresponds to the inferred root height?
:::

::: {#exr-upgma-weights}
In @exm-upgma-four-samples, set $d_{AC}=d_{BC}=8$ and $d_{AD}=d_{BD}=d_{CD}=18$. Trace UPGMA once with size-weighted updates and once with unweighted averages of cluster distances. Show that the traces agree, and explain using the ultrametric condition why they must.
:::

::: {#exr-upgma-ties}
For three tips with all off-diagonal distances equal to 6, draw two possible binary outputs. Which branches have length zero? What information about branching order is missing from the matrix?
:::

::: {#exr-upgma-rate-change}
In the unequal-rate example, change both long terminal branches, to B and D, from 8 to $b\geq0$. Find the range of $b$ for which A,C is the unique first merge. Explain why knowing the true distances perfectly is not enough to justify that merge biologically.
:::

::: {#refs}
**References**
:::
