---
published: true
title: "Distances, Clustering, and Neighborhood Graphs"
subtitle: "Lesson 19 · 2027-04-05 · Week 13"
nocite: |
  @holmeshuber2019, @compeau2015
---

## Core question

If we group cells by how similar their measurements are, how do we tell whether we've found distinct cell types?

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

## Finding cell populations without labels

When we compared gene expression in treated and control cultures, we knew which cultures got the drug. What if we don't know the groups ahead of time?

A blood sample mixes helper T cells, cytotoxic T cells, B cells, and other types, and nothing in the tube says which cell is which. We want to find groups of cells with similar measurements, then ask whether each group is a known cell type, an unrecognized one, or nothing in particular.

*Flow cytometry* measures cells one at a time as a fluid stream carries them past a laser. The cells are first stained with antibodies that bind particular surface proteins, called *markers*. Each antibody carries a fluorescent dye, and detectors record how brightly each cell glows in each dye's color.

A row gives the cell's ID and one intensity per marker. We usually transform the intensities with $\operatorname{asinh}$ (inverse hyperbolic sine). What matters here is that it compresses large values much as a logarithm does. A typical experiment measures about ten markers on many thousands of cells [@holmeshuber2019, sec. 5.5].

Helper T cells carry the marker CD4, and cytotoxic T cells carry CD8. Nobody has labeled the simulated cells in @fig-clustering-cytometry-cloud, yet the eye finds three clouds. Immunologists traditionally *gate* such data by drawing a polygon around each cloud. With forty markers, or the thousands of genes per cell measured by single-cell RNA sequencing, there is no single plot on which to draw, and we need a computational definition of a group of similar cells.

```{.python .execute}
#| label: fig-clustering-cytometry-cloud
#| echo: false
#| fig-width: 4.5
#| fig-height: 4
#| fig-cap: "Simulated CD4 and CD8 intensities for 750 unlabeled cells; each point is one cell. The instrument supplies only coordinates, and the grey annotations are what an analyst would infer from the three clouds."
#| fig-alt: "Scatter plot of CD4 against CD8 with three dense clouds: high CD4 only, high CD8 only, and low values of both."
rng = np.random.default_rng(19)
cloud_centers = np.array([[4.0, 0.8], [0.9, 3.8], [0.8, 0.7]])
clouds = []
for center, size in zip(cloud_centers, [320, 180, 250]):
    clouds.append(center + 0.45 * rng.standard_normal((size, 2)))
cytometry = np.vstack(clouds)

fig, ax = plt.subplots()
ax.scatter(cytometry[:, 0], cytometry[:, 1], s=5, alpha=0.5, edgecolors="none")
for (x, y), text in zip(cloud_centers, ["CD4+ CD8−", "CD4− CD8+", "CD4− CD8−"]):
    ax.text(x + 0.6, y + 1.0, text, fontsize=9, color=cf.RULE)
ax.set(xlabel="CD4 intensity (asinh scale)", ylabel="CD8 intensity (asinh scale)")
ax.set_aspect("equal")
plt.show()
```

Our input is a matrix $X\in\mathbb R^{n\times p}$ oriented just like the expression matrices of Lessons 15 and 16, with row $x_i$ holding the $p$ transformed measurements of cell $i$. The rows can also be bulk samples, and clustering tumors by expression has split tumors that looked alike under the microscope into molecularly distinct groups [@holmeshuber2019, sec. 5.2].

The output is either a label $c_i\in\{1,\ldots,K\}$ for each cell or a graph recording which cells are neighbors. We have to decide how to measure *distance* between two rows and what *criterion* to use for grouping cells. Whether one of our groups is a particular cell type is a biological question we can check with a known marker.

## Cells as points: what "near" means

### Euclidean distance and the scale of each marker

Suppose we measured just two markers. Plot one on each axis and we can measure the distance between two cells with the Pythagorean theorem. With $p$ markers we do the same calculation in $\mathbb R^p$, one coordinate per marker. The *Euclidean distance* between cells $i$ and $i'$ is
$$
d(x_i,x_{i'})=\|x_i-x_{i'}\|=\Bigl(\sum_{j=1}^p (X_{ij}-X_{i'j})^2\Bigr)^{1/2}.
$$
Every feature adds its squared difference, so a feature whose numbers span a wide range outweighs one with a narrow range, even when the range reflects the instrument rather than the biology. Suppose six cells were measured on two markers, and marker 2's dye is brighter, so its intensities come out about ten times larger (@tbl-clustering-six-cells).

| cell | marker 1 | marker 2 | marker 2 ÷ 10 |
|---|---:|---:|---:|
| A | 0 | 10 | 1 |
| B | 1 | 0 | 0 |
| C | 2 | 20 | 2 |
| D | 5 | 20 | 2 |
| E | 6 | 30 | 3 |
| F | 7 | 10 | 1 |

: Six toy cells measured on two markers; the last column rescales marker 2. {#tbl-clustering-six-cells}

Which cell is nearest to A? On the recorded values, $d(A,F)=7$ and $d(A,B)=\sqrt{1^2+10^2}\approx10.05$, so F is nearest. After dividing marker 2 by ten, $d(A,B)=\sqrt{1^2+1^2}\approx1.41$ while $d(A,F)=7$ is unchanged, so B is nearest. No cell changed; only the weight of each marker did. A weighted Euclidean distance makes that choice explicit:
$$
d_w(x_i,x_{i'})^2=\sum_{j=1}^p w_j\,(X_{ij}-X_{i'j})^2,\qquad w_j>0.
$$
The raw comparison uses $w=(1,1)$ and the rescaled one uses $w=(1,1/100)$. Why $1/100$? Dividing marker 2 by ten divides its *squared* difference by 100. Standardizing, as in Lesson 16, sets $w_j=1/\sigma_j^2$.
If a marker varies a lot because it distinguishes two populations, standardizing can shrink the very difference we're looking for. We'll use the rescaled coordinates for the six cells.

### Correlation distance compares profile shape

If we captured twice as much RNA from the same cell, would we want to call it a different type? Suppose three cells have RNA counts $u=(1,2,3)$, $v=(2,4,6)$, and $w=(3,2,1)$ for three genes. Cell $v$ has the composition of $u$ with twice as many captured molecules, the depth effect of Lesson 16, while $w$ reverses the pattern.

Euclidean distance gives $d(u,v)=\sqrt{14}\approx3.74$ and $d(u,w)=\sqrt8\approx2.83$, so it calls $w$ the nearer cell.

Correlation compares shapes. Center each profile on its own mean across genes (not the gene-by-gene centering of PCA) and scale it to unit length:
$$
\tilde x=\frac{x-\bar x\,\mathbf 1}{\|x-\bar x\,\mathbf 1\|},
\qquad r(x,y)=\tilde x\cdot\tilde y,
\qquad d_r(x,y)=1-r(x,y),
$$
where $\bar x$ is the mean of the entries of $x$, $\mathbf 1$ is the all-ones vector, and $r$ is the Pearson correlation.

Centering gives $(-1,0,1)$ for $u$ and $(-2,0,2)$ for $v$, which normalize to the same unit vector, so $d_r(u,v)=0$. Centering $w$ gives $(1,0,-1)$, the opposite direction, so $d_r(u,w)=2$, the largest possible value.

Because the normalized profiles have unit length, $\|\tilde x-\tilde y\|^2=2-2\,\tilde x\cdot\tilde y=2(1-r)$: correlation distance is half the squared Euclidean distance between centered, normalized profiles, so it ranks pairs exactly as that Euclidean distance does.

Which answer is right depends on why $v$ is larger. Deeper sampling is technical, and correlation, like depth normalization, rightly removes it. A larger cell making more of every RNA is biology, and correlation discards it. Correlation is popular for comparing genes, which can rise and fall together from different baseline levels; for cells, Euclidean distance on normalized, log-transformed data is a frequent choice.

::: {.callout-note title="Key idea"}
Each distance in this lesson is a Euclidean distance, or a function of one, after some transformation of the rows: rescaling features, normalizing depth, or centering and normalizing profiles. Choosing a distance is choosing which measured differences count as biological.
:::

## K-means: groups around centers

What should a good group look like? A natural first guess, which @compeau2015 call the good clustering principle, says every within-cluster distance should be smaller than every between-cluster distance. Try that on @fig-clustering-cytometry-cloud. Even those three clouds fail the test. Each cloud is almost 3 units wide, yet two of them come within 0.4 units of each other.

Real populations spread out and touch, so we can't demand perfect separation. Instead, we assign every partition a score and search for a good one. One computational version of gating picks $K$ centers, assigns each cell to its nearest center, and scores the clustering by how close the cells sit to their own center. We'll use uppercase $K$ for the number of clusters and keep lowercase $k$ for neighbors.

::: {#def-kmeans-objective}
## K-means problem
For labels $c_i\in\{1,\ldots,K\}$ and centers $m_1,\ldots,m_K\in\mathbb R^p$, the *within-cluster sum of squares* is
$$
W(c,m)=\sum_{i=1}^n\|x_i-m_{c_i}\|^2 .
$$ {#eq-clustering-within}

**Input:** cell profiles $x_1,\ldots,x_n\in\mathbb R^p$ and a number of clusters $K$.

**Output:** labels and centers minimizing $W(c,m)$.
:::

Cluster $\ell$ is $C_\ell=\{i:c_i=\ell\}$, with $n_\ell$ members. $W$ cannot choose $K$ by itself, since one cluster per cell gives $W=0$. Trying all $K^n$ labelings is hopeless, but $W$ is easy to minimize over labels with the centers held fixed, or over centers with the labels held fixed.

*Best labels for fixed centers.* Cell $i$ appears in one term of @eq-clustering-within, which depends only on its own label, so the best label is the nearest center.

*Best centers for fixed labels.* The sum splits into one sum per cluster. For any set $C$ of cells with mean $\bar x_C$ and any point $m$,
$$
\sum_{i\in C}\|x_i-m\|^2=\sum_{i\in C}\|x_i-\bar x_C\|^2+|C|\,\|\bar x_C-m\|^2 .
$$ {#eq-clustering-mean-split}
Write $x_i-m=(x_i-\bar x_C)+(\bar x_C-m)$ and expand the square. What happened to the cross term? The factor $\bar x_C-m$ is the same for every cell, so the cross terms add up to
$$
2(\bar x_C-m)\cdot\sum_{i\in C}(x_i-\bar x_C)
=2(\bar x_C-m)\cdot\bigl(|C|\bar x_C-|C|\bar x_C\bigr)=0.
$$
That leaves just one term in @eq-clustering-mean-split that depends on $m$. It's a squared distance times the number of cells, so we make it as small as possible (zero) by choosing $m=\bar x_C$.

::: {.algorithm}
**Algorithm: Lloyd's algorithm for K-means.**

**Input:** cell profiles $x_1,\ldots,x_n\in\mathbb R^p$ and $K$ starting centers $m_1,\ldots,m_K$, for example the profiles of $K$ distinct cells.

**Output:** the final cluster label $c_i$ for each cell $i$ and the final center $m_\ell$ for each cluster $\ell$.

1. `For` each cell $i=1,\ldots,n$, set $c_i\leftarrow$ the index $\ell$ minimizing $\|x_i-m_\ell\|^2$. Break ties by the smallest center index. `// label by nearest center`{.algorithm-comment}
2. `Repeat`:
   a. `For` each center $\ell=1,\ldots,K$:
      i. $C_\ell\leftarrow\{i:c_i=\ell\}$. `// gather cluster members`{.algorithm-comment}
      ii. `If` $C_\ell\ne\varnothing$, set $m_\ell\leftarrow \frac{1}{|C_\ell|}\sum_{i\in C_\ell}x_i$. An empty cluster keeps its center. `// center = mean`{.algorithm-comment}
   b. `For` each cell $i=1,\ldots,n$:
      i. Let $A_i$ be the set of center indices minimizing $\|x_i-m_\ell\|^2$ with the updated centers.
      ii. `If` $c_i\in A_i$, set $c_i'\leftarrow c_i$ to keep its current label on a tie.
      iii. `Else`, set $c_i'\leftarrow\min A_i$. `// lowest-index nearest center`{.algorithm-comment}
   c. `If` $c_i'=c_i$ for every $i$, `return` $(c_1,\ldots,c_n)$ and $(m_1,\ldots,m_K)$. `// stop at stable labels`{.algorithm-comment}
   d. Set $c_i\leftarrow c_i'$ for every $i$. `// use the new labels`{.algorithm-comment}
:::

::: {#thm-lloyd-descent}
## Lloyd's algorithm descends and stops
Neither step of Lloyd's algorithm increases $W$. The algorithm stops after finitely many steps, at labels and centers that neither step can improve.
:::

::: {.proof}
The assignment step gives each cell the smallest term available to it. By @eq-clustering-mean-split, moving center $\ell$ from $m_\ell$ to its cluster mean $\bar x_\ell$ changes that cluster's sum by
$$
-\,n_\ell\,\|\bar x_\ell-m_\ell\|^2\le0 .
$$
After each update the centers are the means of the current partition, so $W$ is then a function of the partition alone, $W(c)=\sum_\ell\sum_{i\in C_\ell}\|x_i-\bar x_\ell\|^2$. A label changes only when another center is strictly closer, so each change of partition lowers $W$ strictly and the following update cannot raise it. The partitions $c^{(1)},c^{(2)},\ldots$ seen after successive updates therefore satisfy
$$
W(c^{(1)})>W(c^{(2)})>\cdots .
$$
No partition recurs in a strictly decreasing sequence, and there are at most $K^n$ partitions.
:::

A cell only switches when another center is closer. Moving a center to the mean can only help too. Once we change groups we can't cycle back to the same grouping with a lower cost, since the same groups would give us the same means.

Our Python function also records $W$ after the initial assignment, every center update, and every reassignment that changes a label, so you can check that it never goes up. Have we found the smallest possible $W$? We don't know. Lloyd's algorithm stops at the first partition that neither step can improve, which may not minimize $W$ overall (@exr-clustering-local-optimum).

Software deals with that by running from several starts and keeping the smallest $W$, often picking starting centers with the k-means++ rule to spread each new center away from the ones already chosen. Each iteration checks $n$ cells against $K$ centers across $p$ coordinates, costing $\mathcal O(nKp)$ operations.

::: {#exm-kmeans-six-cells}
## Two iterations on the six cells
Use the rescaled cells A $(0,1)$, B $(1,0)$, C $(2,2)$, D $(5,2)$, E $(6,3)$, F $(7,1)$ with $K=2$, and start the centers at B and C. Both lie in the left group, a poor start that the algorithm must repair.

*Assign.* For A, $\|A-B\|^2=1+1=2$ and $\|A-C\|^2=4+1=5$, so A joins B. For D, $\|D-B\|^2=16+4=20$ and $\|D-C\|^2=9$, so D joins C, as do E and F. With clusters $\{A,B\}$ and $\{C,D,E,F\}$, $W=2+0+0+9+17+26=54$.

*Update.* The means are $m_1=(0.5,0.5)$ and $m_2=\bigl(\tfrac{2+5+6+7}{4},\tfrac{2+2+3+1}{4}\bigr)=(5,2)$, and $W$ falls to 17. Center 2 has left C for the middle of D, E, and F, and C now contributes 9 of the total.

*Assign again.* For C we get $\|C-m_1\|^2=1.5^2+1.5^2=4.5$. That's less than $\|C-m_2\|^2=9$, so C switches and $W$ falls to 12.5.

*Update again.* The centers move to $(1,1)$ and $(6,2)$, and $W=8$. The next assignment changes nothing, so the algorithm stops with $\{A,B,C\}$ and $\{D,E,F\}$, the cells with low and high marker 1.
:::

```{.python .execute}
#| label: code-clustering-kmeans
#| code-fold: true
#| code-summary: "Lloyd’s algorithm for K-means"
#| output: false
import numpy as np


def assign(X: np.ndarray, centers: np.ndarray,
           labels: np.ndarray | None = None) -> np.ndarray:
    """Label each cell with its nearest center, keeping its label on a tie."""
    new_labels = np.zeros(len(X), dtype=int)
    for i in range(len(X)):
        squared = np.sum((centers - X[i]) ** 2, axis=1)
        best = int(np.argmin(squared))
        if labels is not None and squared[labels[i]] == squared[best]:
            best = int(labels[i])
        new_labels[i] = best
    return new_labels


def update(X: np.ndarray, labels: np.ndarray, centers: np.ndarray) -> np.ndarray:
    """Move each center to the mean of its cells; an empty cluster keeps its center."""
    new_centers = centers.astype(float).copy()
    for g in range(len(centers)):
        members = X[labels == g]
        if len(members) > 0:
            new_centers[g] = members.mean(axis=0)
    return new_centers


def kmeans(X: np.ndarray, centers: np.ndarray) -> tuple[np.ndarray, np.ndarray, list]:
    """Lloyd's algorithm; also returns W after every step."""
    labels = assign(X, centers)
    history = [np.sum((X - centers[labels]) ** 2)]
    while True:
        centers = update(X, labels, centers)
        history.append(np.sum((X - centers[labels]) ** 2))
        new_labels = assign(X, centers, labels)
        if np.array_equal(new_labels, labels):
            return labels, centers, history
        labels = new_labels
        history.append(np.sum((X - centers[labels]) ** 2))


names = ["A", "B", "C", "D", "E", "F"]
X = np.array([[0, 1], [1, 0], [2, 2], [5, 2], [6, 3], [7, 1]], dtype=float)
labels, centers, history = kmeans(X, X[[1, 2]])
print("W after each step:", [float(W) for W in history])
print("labels:", labels, " centers:", centers.tolist())
```

@fig-clustering-kmeans-steps shows how the objective drops from $54$ to $8$ as the centers move and C changes groups.

```{.python .execute}
#| label: fig-clustering-kmeans-steps
#| echo: false
#| fig-width: 6
#| fig-height: 3.7
#| fig-cap: "Lloyd's algorithm on the six rescaled cells from centers at B and C. Crosses are centers, red arrows show the update step moving them, and color and shape give each cell's cluster. W falls at every step, and C changes cluster once the orange center has moved toward D, E, and F."
#| fig-alt: "Four panels of six labeled points. First: A, B blue and C to F orange, centers at B and C. Second: red arrows move the centers to the means. Third: C turns blue. Fourth: centers move to (1,1) and (6,2)."
step_labels = [assign(X, X[[1, 2]])]
step_centers = [X[[1, 2]], update(X, step_labels[0], X[[1, 2]])]
step_labels.append(assign(X, step_centers[1], step_labels[0]))
step_centers.append(update(X, step_labels[1], step_centers[-1]))
# (labels, centers, previous centers) for each panel, in the order of the steps
states = [(0, 0, None), (0, 1, 0), (1, 1, None), (1, 2, 1)]
fig, axes = plt.subplots(2, 2, sharex=True, sharey=True)
for ax, (a, c, p) in zip(axes.flat, states):
    previous = None if p is None else step_centers[p]
    cf.cluster_step(ax, X, step_labels[a], step_centers[c], names=names,
                    previous_centers=previous)
    W = np.sum((X - step_centers[c][step_labels[a]]) ** 2)
    ax.set_title(f"W = {W:g}", loc="left")
for ax in axes[1]:
    ax.set_xlabel("marker 1")
for ax in axes[:, 0]:
    ax.set_ylabel("marker 2 ÷ 10")
plt.show()
```

The last panel also shows what kind of group K-means can report. A cell $x$ goes to $m_1$ rather than $m_2$ when $\|x-m_1\|^2<\|x-m_2\|^2$; expanding, the $\|x\|^2$ terms cancel and leave
$$
2\,x\cdot(m_2-m_1)<\|m_2\|^2-\|m_1\|^2 .
$$
The right side is $(m_1+m_2)\cdot(m_2-m_1)$. Divide by 2 and move everything to the left to get
$$
\left(x-\frac{m_1+m_2}{2}\right)\cdot(m_2-m_1)<0.
$$
The point we're subtracting from $x$ is halfway between the centers. In two dimensions, draw a line through it perpendicular to $m_2-m_1$. The dot product is zero on the line and negative on $m_1$'s side. In higher dimensions the same flat boundary is called a *hyperplane*.

With more centers, a cell joins a cluster if it lies on the same side as that center in every pairwise comparison (with ties settled as before). The resulting region is *convex*. Draw a straight segment between any two points in it and the segment stays inside. K-means therefore works best when the true groups are compact and round [@holmeshuber2019, sec. 5.4.1].

## Hierarchical clustering revisits UPGMA

K-means makes us pick $K$ ahead of time. To put that off, we can reuse *average-linkage hierarchical clustering* from Lesson 13. Start with one cluster per cell. For each pair of clusters $A,B$, average the distances $d_{ij}$ over all pairs with $i\in A$ and $j\in B$. Merge the pair with the smallest average, then repeat until one cluster remains. The resulting tree records the mergers at their average distances.

On the six rescaled cells, the pairs A,B and D,E merge at $\sqrt2$, C and F join them at $\sqrt5$, and the final merge comes at about $5.23$. Cutting between $\sqrt5$ and $5.23$ returns the K-means clusters. We'll get a tree even for data with no distinct groups. We still have to decide whether to cut it and where [@holmeshuber2019, sec. 5.6].

## Neighborhood graphs

K-means and average linkage summarize each group by averages over all its cells. Cells changing gradually between states may form a curved chain rather than a compact cloud, so one group center can describe them poorly. A neighborhood graph keeps only each cell's nearest neighbors, which lets a group follow that chain.

::: {#def-knn-graph}
## k-nearest-neighbor graph
For cell $i$, let $N_k(i)$ be the $k$ other cells nearest to $x_i$, breaking ties by row order. The *union $k$-nearest-neighbor graph* has one vertex per cell and an undirected edge $\{i,i'\}$ whenever $i'\in N_k(i)$ or $i\in N_k(i')$.
:::

Cell $i$ can pick $i'$ without being picked in return. Maybe $i'$ has $k$ closer neighbors of its own. The union convention keeps the edge either way. The *mutual* convention requires both cells to pick each other and can give a sparser graph, so we have to say which we used.

With the union rule, every cell keeps at least its own $k$ edges. Altogether we made $n\cdot k$ choices. Two cells picking each other give just one edge, so we have at most $nk$ edges.

::: {.algorithm}
**Algorithm: construct a union k-nearest-neighbor graph.**

**Input:** cell profiles $x_1,\ldots,x_n$ and a neighbor count $1\le k<n$.

**Output:** the edge set $E$ of the union $k$-nearest-neighbor graph on vertices $1,\ldots,n$.

1. $E\leftarrow\varnothing$. `// start with no edges`{.algorithm-comment}
2. `For` each cell $i=1,\ldots,n$:
   a. `For` each cell $j\ne i$, set $d_{ij}\leftarrow\|x_i-x_j\|$. `// measure profile distance`{.algorithm-comment}
   b. Sort the other indices $j$ by increasing $d_{ij}$, breaking ties by increasing $j$. Let $N_k(i)$ contain the first $k$ indices.
   c. `For` each $j\in N_k(i)$, insert the unordered edge $\{i,j\}$ into $E$. A set keeps one copy of each edge.
3. `Return` $E$. `// report graph edges`{.algorithm-comment}
:::

::: {#exm-knn-six-cells}
## Neighbors of the six cells for $k=2$
On the rescaled coordinates, A's distances to B, C, D, E, F are $1.41$, $2.24$, $5.10$, $6.32$, and $7.00$, so $N_2(A)=\{B,C\}$. B selects A and C; C, at distance $\sqrt5$ from both, selects A and B; and D, E, F select one another. The graph is two separate triangles.

On the raw intensities, A's nearest cells are F at distance $7$ and B at $10.05$. B selects A and F, C selects D and A, D selects C and E, E selects D and C, and F selects A and D. The eight edges $AB, AC, AF, BF, CD, CE, DE, DF$ form triangles $\{A,B,F\}$ and $\{C,D,E\}$ joined by $AC$ and $DF$: this graph groups cells by marker 2.
:::

```{.python .execute}
#| label: code-clustering-knn
#| code-fold: true
#| code-summary: "Build the union k-nearest-neighbor graph"
#| output: false
def knn_edges(X: np.ndarray, k: int) -> list[tuple[int, int]]:
    """Union k-nearest-neighbor graph: join i and j if either selects the other."""
    edges = set()
    for i in range(len(X)):
        distances = np.linalg.norm(X - X[i], axis=1)
        distances[i] = np.inf  # a cell is not its own neighbor
        for j in np.argsort(distances, kind="stable")[:k]:  # ties by row order
            edges.add((min(i, int(j)), max(i, int(j))))
    return sorted(edges)


raw_edges = knn_edges(X * np.array([1, 10]), k=2)  # undo the rescaling
rescaled_edges = knn_edges(X, k=2)
print("raw:     ", [names[i] + names[j] for i, j in raw_edges])
print("rescaled:", [names[i] + names[j] for i, j in rescaled_edges])
```

@fig-clustering-scaled-neighbors draws both graphs at the rescaled positions, so only the distance used to choose neighbors differs. The raw graph's edges run across the gap in marker 1, joining cells at similar heights.

```{.python .execute}
#| label: fig-clustering-scaled-neighbors
#| echo: false
#| fig-width: 6
#| fig-height: 2.8
#| fig-cap: "Union two-nearest-neighbor graphs of the six cells, both drawn at the rescaled coordinates, with neighbors chosen from raw intensities (left) or after dividing marker 2 by ten (right). Red marks the highest-modularity community containing A, which changes with the marker scale."
#| fig-alt: "Two panels with the same six labeled nodes. Left: edges cross between the left and right groups, and A, B, F are red. Right: two separate triangles, with A, B, C red."
fig, axes = plt.subplots(1, 2, sharey=True)
panels = [(axes[0], raw_edges, [0, 1, 5], "Neighbors from raw intensities"),
          (axes[1], rescaled_edges, [0, 1, 2], "Neighbors after marker 2 ÷ 10")]
for ax, edges, community, title in panels:
    cf.neighbor_graph(ax, X, edges, names=names, highlight=community)
    ax.set(title=title, xlabel="marker 1")
axes[0].set_ylabel("marker 2 ÷ 10")
plt.show()
```

### Communities in a graph

The graph tells us who's near whom. How do we get from there to a label for each cell? In the rescaled graph we'd probably put each triangle in its own group. All the edges stay inside the groups. That's what we'd expect if the good clustering principle held and $k$ were smaller than every group.

Try splitting the raw graph in two. However we do it, some edges cross between groups. We'd like to find *communities*, groups with many edges inside and few going out. We need a way to compare different splits.

::: {#def-modularity}
## Modularity
Let a graph have $m$ edges, and let $\deg(i)$ count the edges at vertex $i$. For a partition into communities $\ell=1,\ldots,L$, let $e_\ell$ be the number of edges with both ends in community $\ell$ and $D_\ell=\sum_{i\in\ell}\deg(i)$. The *modularity* of the partition is
$$
Q=\sum_{\ell=1}^L\left[\frac{e_\ell}{m}-\left(\frac{D_\ell}{2m}\right)^2\right].
$$
:::

The first term, $e_\ell/m$, is the fraction of edges inside community $\ell$. What fraction would we expect there just by chance?

Imagine rewiring the edges at random, keeping each cell's degree fixed. Each of the $m$ edges has two ends, so $D_\ell/(2m)$ is the fraction of all ends in community $\ell$. Why square it? For an edge to stay inside the community, *both* ends have to land there. That gives us the approximation $(D_\ell/(2m))^2$. Modularity adds up the differences between the observed and expected fractions.

In the raw graph, $m=8$. Grouping by marker 2 as $\{A,B,F\}$ and $\{C,D,E\}$ gives two triangles, each with $e_\ell=3$ and $D_\ell=8$, so
$$
Q=2\left[\frac38-\left(\frac{8}{16}\right)^2\right]=\frac14 .
$$
Grouping by marker 1 as $\{A,B,C\}$ and $\{D,E,F\}$ keeps only $AB, AC$ and $DE, DF$ inside, so $Q=2(2/8-1/4)=0$, no better than random wiring. In the rescaled graph the marker 1 grouping has $Q=2(3/6-1/4)=1/2$.

The marker 2 grouping is the best two-group partition of the raw graph and the marker 1 grouping is the best of the rescaled graph, so the distance chosen before the graph was built decided which grouping won. For thousands of cells, single-cell software searches for high-modularity partitions with greedy algorithms such as Louvain and Leiden, which move cells between communities while $Q$ increases.

## Why cells are clustered on graphs

On our six rescaled cells, K-means, average linkage and graph communities all gave us the same two groups. Why go to the trouble of building a graph? Think about what else a population of cells might look like.

*Shape.* A K-means cluster is a convex region around a center, while a graph community grows along chains of neighbors. In @fig-clustering-shape, simulated cells spread along a curve, as cells partway through a gradual change of state might be, bend around a compact population. K-means with $K=2$ must draw a straight boundary through them.

```{.python .execute}
#| label: code-clustering-shape
#| code-fold: true
#| code-summary: "Cluster a curved population with K-means and a neighbor graph"
#| output: false
import networkx as nx

rng = np.random.default_rng(3)
angles = rng.uniform(np.pi / 2 - 1.2, np.pi / 2 + 1.2, 60)
curve = 3 * np.column_stack([np.cos(angles), np.sin(angles)])
curve += 0.3 * rng.standard_normal((60, 2))
compact = np.array([0, 1.05]) + 0.45 * rng.standard_normal((30, 2))
cells = np.vstack([curve, compact])
is_compact = np.arange(90) >= 60

best_W = np.inf
for seed in range(10):  # several random starts; keep the smallest W
    starts = np.random.default_rng(seed).choice(90, 2, replace=False)
    run_labels, run_centers, run_history = kmeans(cells, cells[starts])
    if run_history[-1] < best_W:
        best_W, km_labels, km_centers = run_history[-1], run_labels, run_centers
shape_edges = knn_edges(cells, k=10)
communities = nx.community.louvain_communities(nx.Graph(shape_edges), seed=0)
print("K-means (curve, compact) per cluster:",
      [(int(np.sum(~is_compact & (km_labels == g))),
        int(np.sum(is_compact & (km_labels == g)))) for g in range(2)])
print("graph (curve, compact) per community:",
      [(int(np.sum(~is_compact[list(c)])), int(np.sum(is_compact[list(c)])))
       for c in communities])
```

```{.python .execute}
#| label: fig-clustering-shape
#| echo: false
#| fig-width: 6
#| fig-height: 2.9
#| fig-cap: "Simulated cells along a curve around a compact population. Left: the best of ten K-means runs with K = 2; its straight boundary mixes the populations. Right: the union ten-nearest-neighbor graph, with the highest-modularity community containing the compact cells in red. Local neighbors follow a shape that center-based clusters cannot."
#| fig-alt: "Two panels of the same 90 points, an arc of 60 above a round cloud of 30. Left: blue and orange groups split by a diagonal through both. Right: grey edges join nearby points, and the round cloud is red."
compact_community = max(communities, key=lambda c: np.sum(is_compact[list(c)]))
fig, axes = plt.subplots(1, 2, sharex=True, sharey=True)
cf.cluster_step(axes[0], cells, km_labels, km_centers)
cf.neighbor_graph(axes[1], cells, shape_edges, highlight=compact_community)
axes[0].set(title="K-means, K = 2", xlabel="feature 1", ylabel="feature 2")
axes[1].set(title="10-nearest-neighbor graph", xlabel="feature 1")
plt.show()
```

K-means puts 27 of the 30 compact cells in a cluster with 27 curve cells, while every graph community lies within one population. The curve itself is split into four communities: modularity has no notion of a continuous process, so a gradual change of state still gets cut into pieces.

*Scale.* For $n=10^5$ cells, average linkage needs all $n(n-1)/2\approx5\times10^9$ pairwise distances, while a $k$-nearest-neighbor graph stores at most $nk$ edges, $10^6$ for $k=10$. Large analyses find neighbors approximately, without comparing every pair, and run community search on the resulting *sparse* graph (only a small fraction of possible edges are present).

*Dimension.* With thousands of noisy genes, distances between cells tend to look alike, so noise can decide which cell is nearest. Single-cell workflows therefore reduce the matrix with PCA first, keeping 10 to 50 component scores in which coordinated variation across many genes is concentrated, and build the neighbor graph on those scores.

:::: {.callout-note collapse="true" title="Going deeper: why distances concentrate"}
A cell measured on thousands of genes accumulates noise in every coordinate. Suppose two cells differ only by independent noise, each coordinate drawn from a standard normal distribution (a bell-shaped distribution with mean 0 and variance 1). The two variances add, so each difference has variance 2. Its mean is zero, so its square has mean 2. We'll take one fact about the normal distribution for granted here. The variance of that square is 8.

Adding across independent coordinates, the squared distance over $p$ coordinates has mean $2p$ and standard deviation $\sqrt{8p}$. The relative spread
$$
\frac{\sqrt{8p}}{2p}=\sqrt{\frac2p}
$$
is $1$ for $p=2$ but $0.01$ for $p=20{,}000$: all distances look alike, and noise largely decides which cell is "nearest."
::::

## What a cluster supports

Every method in this lesson returns groups whether or not the cells form groups. K-means applied to cells spread evenly over a square still reports $K$ clusters, and a neighbor graph of such cells still has a highest-modularity partition [@holmeshuber2019, sec. 5.7]. The curve in @fig-clustering-shape shows the opposite risk, one continuous process cut into apparent types.

Suppose we're tempted to label a cluster "helper T cells." Do the same cells group together if we change the starting centers, try a different $k$ or distance, or leave out some cells? That checks how stable the cluster is.

To check the name, we'd like some evidence we didn't use to form the cluster. If we left CD4 out of the analysis, for instance, we can go back and see whether the cells in this group carry it. An independent measurement can serve the same purpose.

## Exercises

::: {#exr-clustering-knn-components}
Five cells have PCA scores A $(0,0)$, B $(2,0)$, C $(0,3)$, D $(7,7)$, E $(9,8)$. Build the union $k$-nearest-neighbor graph for $k=1$ and $k=2$, and count the connected components of each. What decided whether these cells form one group or two?
:::

::: {#exr-clustering-correlation}
Construct three cells measured on three genes for which Euclidean and correlation distance disagree about which cell is nearest the first. Describe a biological situation in which each distance gives the better answer.
:::

::: {#exr-clustering-local-optimum}
Four cells lie at $(0,0)$, $(0,2)$, $(6,0)$, and $(6,2)$, with $K=2$. Show that the left/right and bottom/top partitions, each with centers at its means, are both stopping points of Lloyd's algorithm. Compute $W$ for each, and give starting centers that lead to the worse one.
:::

::: {#exr-clustering-choose-k}
Let $W_K^*$ be the smallest $W$ achievable with $K$ clusters. Try giving one cell a cluster of its own. Sketch why $W_{K+1}^*\leq W_K^*$ for $K<n$ and that $W_n^*=0$. Why can minimizing $W$ not choose the number of cell populations?
:::

::: {#exr-clustering-single-linkage}
**Optional challenge.** Single linkage measures the distance between clusters by the smallest distance between their members. Show that the single-linkage clusters formed by merges at heights at most $r$ are the connected components of the graph joining two cells whenever their distance is at most $r$.
:::

::: {#refs}
**References**
:::
