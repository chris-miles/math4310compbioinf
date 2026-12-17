---
published: true
title: "Single-Cell Data and Embeddings"
subtitle: "Lesson 20 · 2027-04-07 · Week 13"
nocite: |
  @holmeshuber2019, @macosko2015, @vandermaaten2008, @kobak2019, @wattenberg2016, @mcinnes2018
---

## Core question

Which cells show similar RNA expression, and how faithfully can a two-dimensional picture display those relationships?

```{.python .execute}
#| label: setup
#| echo: false
import sys

import matplotlib
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, "../style")
import coursefigs as cf

cf.use_style()
```

## Seeing the cells inside a tissue

Suppose we find a gene that's highly expressed in a mouse retina. Which cells are making all that RNA? The retina contains rods, cones, bipolar cells and several other kinds of neurons and support cells, each with a different role in turning light into a nerve signal. A bulk measurement averages over all of them.

Single-cell RNA sequencing measures RNA separately in thousands of cells. Each dot in @fig-single-cell-retina-atlas is one of 44,808 cells measured with a method called Drop-seq [@macosko2015]. The colors tell us which cell class the original study assigned. A method called t-SNE decided where to put the dots.

::: {#fig-single-cell-retina-atlas .course-figure}

<img src="../assets/borrowed/kobak-berens-2019-retina-tsne.png" alt="A scatter plot of tens of thousands of small dots forming colored islands. A very large light-blue island is labeled Rods, a smaller light-blue island at the left is labeled Cones, dark-blue islands at the lower right are labeled Bipolar cells, green islands Amacrine cells, and smaller islands are labeled Ganglion cells, Horizontal cells, MG, and single letters." loading="lazy">

A t-SNE embedding of 44,808 mouse retina cells from a Drop-seq experiment, colored by the cell classes assigned in the original study; single letters mark smaller groups named there. Cells of one class form compact islands, while the axes, island areas, and gaps have no units. Reproduced, cropped to panel a, from @kobak2019 (CC BY 4.0); data from @macosko2015.

:::

Look at the rods and cones. What did we measure that put them in separate groups? And does the size of the gap between them mean anything? To answer those questions we'll need to know how we got a list of numbers for each cell and how t-SNE uses the neighbor relationships from Lesson 19 to draw the picture.

### From droplets to a count matrix

In Drop-seq, fluid moves through tiny channels to form droplets just a few billionths of a liter in volume. We'd like one cell and one bead in each droplet. Each bead carries many DNA capture strands. All strands on one bead share a *cell barcode* sequence that differs between beads, and each strand also carries its own random *unique molecular identifier* (UMI).

Inside a droplet the cell bursts, its messenger RNA sticks to the bead's strands, and copying each captured RNA into DNA attaches the barcode and one UMI to it. The droplets are then broken, and everything is amplified and sequenced together [@macosko2015].

Once we've mixed everything together, how do we know what came from where? We can match a read to a gene as in Lesson 15. Its barcode tells us which cell it came from. What about the UMI? Amplification gives us many copies of a molecule, all with the same UMI. For a given gene in a given cell, counting distinct UMIs gives us an estimate of how many molecules we captured.

In @fig-single-cell-barcode-counts, cell A contributes three molecules from gene 1 and one from gene 2. Cell B does the reverse. If all we had was the average row $(2,2)$, we'd miss both patterns.

```{.python .execute}
#| label: fig-single-cell-barcode-counts
#| echo: false
#| fig-width: 6
#| fig-height: 3.4
#| fig-cap: "A toy capture-and-tag schematic connects two cells' RNA molecules to barcode-labeled records and count rows. Retaining cell identity reveals expression differences hidden by the average row (2, 2)."
#| fig-alt: "Two cells contribute four molecules each, with opposite three-to-one gene patterns; tags AA and CC identify their records, which become count rows (3, 1) and (1, 3)."
captured_counts = np.array([[3, 1], [1, 3]])
fig, ax = plt.subplots()
cf.cell_barcode_records(
    ax, captured_counts, cells=["Cell A", "Cell B"],
    genes=["gene 1", "gene 2"], barcodes=["AA", "CC"],
)
plt.show()
```

The result is a count matrix $C\in\mathbb Z_{\geq0}^{n\times p}$, where $C_{ij}$ is the number of distinct UMIs for gene $j$ in cell $i$. Cells take the rows that samples occupied in Lessons 15 and 16, and an experiment can have thousands to millions of them.

### Why most entries are zero

Suppose we see a zero for gene $j$ in cell $i$. Was the gene off, or did we miss its RNA? We're spreading relatively few captured molecules over thousands of genes. In Lesson 16's model, if we capture $L_i=\sum_j C_{ij}$ molecules and expect a fraction $\rho_{ij}$ from gene $j$, we'd expect $\mathbb E[C_{ij}\mid L_i]=L_i\rho_{ij}$ of them from that gene.

Suppose the cell holds $N$ copies of gene $j$'s RNA and each is captured independently with small probability $q$. We miss one copy with probability $1-q$. To get a zero we have to miss *all* $N$ copies, so we multiply
$$
(1-q)^N=e^{N\ln(1-q)}\approx e^{-Nq}=e^{-m},
$$
where $m=Nq$ is the expected count and we used $\ln(1-q)\approx-q$. Suppose this gene accounts for one molecule in a thousand and we capture 300 molecules. Then $m=300(1/1000)=0.3$. Even with the gene on, we'd record a zero about $e^{-0.3}\approx 74\%$ of the time. These sampling zeros are often called *dropouts*.

To have data with a known answer, we simulate an experiment. Six cell types share a baseline profile over $p=300$ genes. Types 1 to 4 each raise their own block of 12 marker genes eightfold; types 5a and 5b share a fifth block and differ only in four genes each. The types have 150, 80, 50, 40, 20, and 20 cells, every cell has the same amount of random variation around its type's profile, and each captures about 300 molecules by the independent-capture model.

```{.python .execute}
#| label: code-single-cell-simulate
#| code-fold: true
#| code-summary: "Simulate UMI counts for six cell types"
import numpy as np

TYPE_NAMES = ["1", "2", "3", "4", "5a", "5b"]
TYPE_MARKERS = ["o", "s", "^", "D", "v", "P"]


def simulate_counts(seed: int = 0) -> tuple[np.ndarray, np.ndarray]:
    """Simulated UMI counts (cells x genes) and the true type of each cell."""
    rng = np.random.default_rng(seed)
    n_genes, block, fold = 300, 12, np.log(8)
    log_profile = np.tile(rng.normal(0, 1.5, n_genes), (6, 1))
    for t in range(5):  # types 1-4, then the program shared by 5a and 5b
        log_profile[t, block * t:block * (t + 1)] += fold
    log_profile[5, 4 * block:5 * block] += fold
    log_profile[4, 60:64] += fold  # 5a and 5b differ in four genes each
    log_profile[5, 64:68] += fold
    counts, labels = [], []
    for t, size in enumerate([150, 80, 50, 40, 20, 20]):
        for _ in range(size):
            rho = np.exp(log_profile[t] + rng.normal(0, 0.25, n_genes))
            depth = rng.lognormal(np.log(300), 0.4)
            # independent capture of many copies gives Poisson counts
            counts.append(rng.poisson(depth * rho / rho.sum()))
            labels.append(t)
    return np.array(counts), np.array(labels)


counts, cell_type = simulate_counts()
```

```{.python .execute}
#| label: fig-single-cell-count-heatmap
#| echo: false
#| fig-width: 6
#| fig-height: 3.2
#| fig-cap: "Simulated UMI counts for five cells of each type over the first 72 genes, which contain every marker block; white entries are zeros. Even marker genes are often recorded as zero, so a cell's type shows only as a pattern across many genes."
#| fig-alt: "A heat map with 30 rows grouped by cell type and 72 gene columns. Many entries are white; colored counts concentrate in diagonal blocks where each type's marker genes lie, with white gaps inside the blocks."
shown_cells = np.concatenate([np.flatnonzero(cell_type == t)[:5] for t in range(6)])
shown = np.ma.masked_equal(counts[shown_cells, :72], 0)
fig, ax = plt.subplots()
image = ax.imshow(shown, aspect="auto", interpolation="nearest",
                  norm=matplotlib.colors.LogNorm(vmin=1))
ax.set_yticks(np.arange(2, 30, 5), [f"type {name}" for name in TYPE_NAMES])
ax.set_xlabel("gene")
fig.colorbar(image, ax=ax, label="UMI count (log scale)")
plt.show()
```

In @fig-single-cell-count-heatmap the marker blocks form a diagonal pattern, but each cell shows only scattered counts within its block, and types 5a and 5b look nearly identical. Real data over twenty thousand genes is sparser still. The task is to recover groups of similar cells from many such noisy rows and to draw them faithfully.

## From counts to a cell-by-cell comparison

We might capture twice as many molecules from one cell as from another. As in Lesson 16, we can put the cells on a common scale by using each gene's fraction of the total. We take logs to keep a few very large counts from dominating the comparison.
$$
X_{ij}=\log_2\!\Bigl(1+10^4\,\frac{C_{ij}}{L_i}\Bigr).
$$
We use $10^4$ here in place of the million we used for bulk samples, since a cell yields only hundreds to thousands of molecules.

To decide which cells are neighbors, let's center the columns to form $Z$ and keep the first $r=20$ principal components. We're hoping the genes that vary together tell us more about cell type than the fluctuations in thousands of individual counts.

In Lesson 15 we computed one score $t_i=z_iv$. Here we do it in 20 directions at once, giving $t_i=z_iV_r\in\mathbb R^r$. We use $d_{ij}=\|t_i-t_j\|$ to find neighbors, with $t_i$ playing the role of $x_i$ in Lesson 19.

```{.python .execute}
#| label: code-single-cell-pca
#| code-fold: true
#| code-summary: "Normalize counts and compute PCA scores"
#| output: false
totals = counts.sum(axis=1)
X = np.log2(1 + 1e4 * counts / totals[:, None])
Z = X - X.mean(axis=0)
_, singular_values, Vt = np.linalg.svd(Z, full_matrices=False)
T = Z @ Vt[:20].T  # row i is the score vector t_i
explained = singular_values**2 / np.sum(singular_values**2)
print("fraction of zero counts:", round(np.mean(counts == 0), 3))
print("explained by PC1-PC5:", np.round(explained[:5], 3))
```

Of the simulated counts, 65.4% are zero. The first five PCs explain 4.7%, 3.8%, 2.4%, 2.2%, and 1.8% of the variance. Five expression programs raise disjoint gene blocks, so the type means differ along about five directions of comparable size. A PCA plot shows two of them, and types separated only along the other three land on top of each other, as in panel A of @fig-single-cell-embeddings below. Most of the remaining variance is sampling noise spread over all 300 genes.

Do we lose the distinction between cell types when we do PCA? Try using all 20 scores. On average, 92% of each cell's ten nearest neighbors in $\mathbb R^{20}$ share its type (we'll check this below). We lost information when we stopped at two scores for the picture.

We'd like to draw one point $y_i\in\mathbb R^2$ per cell and keep those neighbors close together. We'll let larger distances change. The matrix $Y\in\mathbb R^{n\times2}$ of these points is called an *embedding*.

## Neighbor probabilities

The first step turns each cell's distances into a statement about who its neighbors are. Instead of the yes-or-no choice of a $k$-nearest-neighbor graph, t-SNE gives every other cell a probability of being chosen that falls quickly with distance [@vandermaaten2008].

::: {#def-neighbor-probabilities}
## Neighbor probabilities and perplexity
For score vectors $t_1,\ldots,t_n$ with distances $d_{ij}$ and a bandwidth $\sigma_i>0$ for each cell, the *conditional neighbor probabilities* are
$$
p_{j\mid i}=\frac{\exp\bigl(-d_{ij}^2/2\sigma_i^2\bigr)}{\sum_{k\ne i}\exp\bigl(-d_{ik}^2/2\sigma_i^2\bigr)}\quad(j\ne i),
\qquad p_{i\mid i}=0.
$$
The *perplexity* of row $i$ is $\operatorname{Perp}_i=\exp\bigl(-\sum_{j}p_{j\mid i}\ln p_{j\mid i}\bigr)$, with $0\ln0=0$. The *joint neighbor probabilities* are $p_{ij}=(p_{j\mid i}+p_{i\mid j})/(2n)$.
:::

To get $p_{j\mid i}$, give each cell other than $i$ a weight that decreases with distance (the Gaussian in the numerator). Divide by the total weight so the row sums to one.

Perplexity tells us how many neighbors we effectively have. Try giving each of $k$ cells the same probability $1/k$. Then
$$
-\sum_j p_{j\mid i}\ln p_{j\mid i}=-k\,\frac1k\ln(1/k)=\ln k,
$$
so taking the exponential gives us back $k$. If almost all the probability goes to one cell, the perplexity is close to one.

t-SNE fixes a target perplexity, typically between 5 and 50, and tunes each $\sigma_i$ to reach it. A cell in a dense region gets a small $\sigma_i$ and a cell in a sparse region gets a large one, so it takes roughly the same number of neighbors to account for the probability in either case. So we've deliberately smoothed out differences in how densely the cells were packed. Perplexity plays a role much like $k$ in Lesson 19.

Why divide by $2n$ in $p_{ij}$? We're combining both directions of choice. Each of the $n$ rows sums to one, and we count the same entries again in reverse order. Summing over ordered pairs gives
$$
\sum_{i\ne j}p_{ij}
=\frac{\sum_{i\ne j}p_{j\mid i}+\sum_{i\ne j}p_{i\mid j}}{2n}
=\frac{n+n}{2n}=1.
$$

::: {#exm-tsne-three-cells}
## Three cells on a line
Place cells at $t=0,1,3$ and, to compute by hand, fix $\sigma_i=1$ instead of calibrating. From cell 1 the squared distances are 1 and 9, with weights $e^{-1/2}=0.607$ and $e^{-9/2}=0.011$; dividing by their sum $0.618$ gives $p_{2\mid1}=0.982$ and $p_{3\mid1}=0.018$. The other rows follow in the same way:

| from cell | to cell 1 | to cell 2 | to cell 3 |
|---|---:|---:|---:|
| 1 | 0 | 0.982 | 0.018 |
| 2 | 0.818 | 0 | 0.182 |
| 3 | 0.076 | 0.924 | 0 |

Combining both directions gives $p_{12}=(0.982+0.818)/6=0.300$, $p_{23}=(0.182+0.924)/6=0.184$, and $p_{13}=0.016$. Each unordered pair appears twice in the sum over $i\ne j$, and $2(0.300+0.184+0.016)=1$.
:::

Cell 3's nearest cell is two units away, yet it gives that cell 92% of its probability: neighbor probabilities are relative to each cell's surroundings. For a cell with unequal distances to its neighbors, increasing $\sigma_i$ makes its probabilities more uniform and raises its perplexity. This gives a direction for adjusting a trial bandwidth.

::: {.algorithm}
**Algorithm: calibrate neighbor probabilities by bisection.**

**Input:** squared distances $d_{ij}^2$ between cells $i,j=1,\ldots,n$ and a target perplexity $\tau$.

**Output:** the joint neighbor probabilities $p_{ij}$.

1. `For` each cell $i=1,\ldots,n$:
   a. Choose bounds $a,b$ on $\ln\sigma_i$ whose perplexities bracket $\tau$. Use $a\leftarrow-10$ and $b\leftarrow10$ for these data.
   b. `Repeat` 50 times:
      i. $s\leftarrow(a+b)/2$. `// bisect the log interval`{.algorithm-comment}
      ii. $\sigma_i\leftarrow e^s$. `// get trial bandwidth`{.algorithm-comment}
      iii. Compute and store the row $p_{j\mid i}$ and its perplexity $\operatorname{Perp}_i$ using @def-neighbor-probabilities.
      iv. `If` $\operatorname{Perp}_i>\tau$, set $b\leftarrow s$. `// lower the upper bound`{.algorithm-comment}
      v. `Else`, set $a\leftarrow s$. `// raise the lower bound`{.algorithm-comment}
2. `For` each pair $i,j$, set $p_{ij}\leftarrow(p_{j\mid i}+p_{i\mid j})/(2n)$ using the last stored rows. `// pool both directions`{.algorithm-comment}
3. `Return` the matrix $(p_{ij})$. `// report symmetric matrix`{.algorithm-comment}
:::

```{.python .execute}
#| label: code-single-cell-neighbor-probabilities
#| code-fold: true
#| code-summary: "Compute neighbor probabilities at a target perplexity"
#| output: false
def neighbor_row(sq_dists: np.ndarray, sigma: float) -> np.ndarray:
    """Conditional probabilities p_{j|i} from cell i's squared distances to others."""
    # subtracting the minimum rescales every weight equally and avoids underflow
    weights = np.exp(-(sq_dists - sq_dists.min()) / (2 * sigma**2))
    return weights / weights.sum()


def perplexity(p: np.ndarray) -> float:
    """Effective number of neighbors: exp of the entropy of a probability row."""
    p = p[p > 0]
    return float(np.exp(-np.sum(p * np.log(p))))


def calibrate_row(sq_dists: np.ndarray, target: float) -> np.ndarray:
    """Bisect on log(sigma) until the row's perplexity matches the target."""
    low, high = -10.0, 10.0
    for _ in range(50):
        row = neighbor_row(sq_dists, np.exp((low + high) / 2))
        if perplexity(row) > target:
            high = (low + high) / 2
        else:
            low = (low + high) / 2
    return row


def squared_distances(A: np.ndarray) -> np.ndarray:
    """All pairwise squared Euclidean distances between the rows of A."""
    sq = np.sum(A**2, axis=1)
    return np.maximum(sq[:, None] + sq[None, :] - 2 * A @ A.T, 0)


def joint_probabilities(T: np.ndarray, target: float) -> np.ndarray:
    """Symmetric neighbor probabilities p_ij, summing to one over all pairs."""
    n = len(T)
    D2 = squared_distances(T)
    conditional = np.zeros((n, n))
    for i in range(n):
        others = np.arange(n) != i
        conditional[i, others] = calibrate_row(D2[i, others], target)
    return (conditional + conditional.T) / (2 * n)


row_from_cell_1 = neighbor_row(np.array([1.0, 9.0]), sigma=1.0)
print(np.round(row_from_cell_1, 3), round(perplexity(row_from_cell_1), 3))
```

The hand-calculated row for cell 1 has perplexity $1.09$, or about one effective neighbor.

## Placing cells in the plane

Now we have to score a proposed picture. Put cell $i$ at $y_i$ and turn the distances on the page into probabilities $q_{ij}$. We'll use a different rule (or *kernel*) to convert distance into a weight,
$$
q_{ij}=\frac{w_{ij}}{\sum_{k\ne l}w_{kl}},
\qquad w_{ij}=\frac{1}{1+\|y_i-y_j\|^2}\quad(i\ne j),
\qquad q_{ii}=0.
$$
We compute $w_{ij}$ for each pair of dots and normalize over all ordered pairs. Why change the formula for similarity? In 20 dimensions we can have dozens of cells about equally far from one another. Try arranging even four dots in the plane so *all six* distances are the same.

We need some room to spread the dots out. At distance $d=3$, the Gaussian weight with $\sigma_i=1$ was $e^{-9/2}\approx0.011$. Here we get $1/(1+3^2)=0.1$. For large $d$, this weight falls off like $1/d^2$, much more slowly than the Gaussian. To get the same moderate weight, we can now put the dots farther apart on the page. Gaps can open up between groups [@vandermaaten2008].

::: {#def-tsne-cost}
## t-SNE embedding
**Input:** joint neighbor probabilities $p_{ij}$ for $n$ cells.

**Output:** a configuration $Y=(y_1,\ldots,y_n)$ in $\mathbb R^2$, a *t-SNE embedding*, that locally minimizes
$$
\mathcal C(Y)=\sum_{i\ne j,\;p_{ij}>0}p_{ij}\ln\frac{p_{ij}}{q_{ij}}.
$$
:::

We call $\mathcal C$ the *Kullback-Leibler divergence*. When $q_{ij}=p_{ij}$ for every pair, each log ratio is $\ln 1=0$. What if we put two close neighbors far apart? Then $p_{ij}$ is large and $q_{ij}$ is small, so $p_{ij}\ln(p_{ij}/q_{ij})$ is large.

Putting two unrelated cells together has a less direct effect. Their $p_{ij}$ is near zero, so their own term usually contributes very little. But all the $q_{ij}$ have to sum to one. Giving more probability to this pair leaves less for neighbors.

Continuing @exm-tsne-three-cells, let's test a direct copy of the input, $y=(0,1,3)$. Since the display uses a different kernel from the input, $q_{ij}$ won't match $p_{ij}$ exactly, so expect a small positive cost. The kernel values for pairs 12, 13, and 23 are $1/2$, $1/10$, and $1/5$, so the sum over *ordered* pairs is $2(1/2+1/10+1/5)=1.6$. Dividing by this gives $q_{12}=0.3125$, $q_{13}=0.0625$, and $q_{23}=0.125$.

Their pair terms are $0.300\ln(0.300/0.3125)=-0.0122$, $0.016\ln(0.016/0.0625)=-0.0218$, and $0.184\ln(0.184/0.125)=0.0712$. Summing over ordered pairs counts each one twice, giving $\mathcal C\approx0.074$. Using those same rounded probabilities, we can now change the placement three ways and watch what happens to $\mathcal C$.

```{.python .execute}
#| label: code-single-cell-cost
#| code-fold: true
#| code-summary: "Compute the t-SNE cost for four placements"
#| output: false
def low_dim_affinities(Y: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Kernel values w_ij and normalized probabilities q_ij for an embedding."""
    W = 1 / (1 + squared_distances(Y))
    np.fill_diagonal(W, 0)
    return W, W / W.sum()


def tsne_cost(P: np.ndarray, Y: np.ndarray) -> float:
    """C(Y): sum of p_ij log(p_ij / q_ij) over pairs with p_ij > 0."""
    _, Q = low_dim_affinities(Y)
    keep = P > 0
    return float(np.sum(P[keep] * np.log(P[keep] / Q[keep])))


P_line = np.array([[0, 0.300, 0.016], [0.300, 0, 0.184], [0.016, 0.184, 0]])
for y in [(0, 1, 3), (0, 2, 6), (0, 1, 1.5), (0, 3, 1)]:
    print(y, round(tsne_cost(P_line, np.array(y, dtype=float)[:, None]), 3))
```

| Placement $(y_1,y_2,y_3)$ | Change from $(0,1,3)$ | Cost $\mathcal C$ |
|---|---|---:|
| $(0,1,3)$ | Copy the input | 0.074 |
| $(0,2,6)$ | Double every distance | 0.087 |
| $(0,1,1.5)$ | Move cell 3 toward cell 1 | 0.226 |
| $(0,3,1)$ | Swap cells 2 and 3 | 0.988 |

Doubling every distance raises the cost slightly. Swapping cells 2 and 3 moves cell 2 away from both of its neighbors and multiplies the cost by thirteen. The objective cares a great deal about who is next to whom and much less about how far apart things are.

### How the cost moves the points

Suppose we move one dot a little to the right. Does the cost go up or down? The derivative with respect to its horizontal coordinate tells us. We can ask the same question vertically. These two derivatives make up the *gradient* with respect to $y_i$. For t-SNE the result is [@vandermaaten2008]
$$
\frac{\partial\mathcal C}{\partial y_i}=4\sum_{j\ne i}\bigl(p_{ij}-q_{ij}\bigr)\,w_{ij}\,(y_i-y_j).
$$ {#eq-tsne-gradient}
The gradient points uphill, so we take a small step in the opposite direction. This is *gradient descent*. Look at just one pair. If $p_{ij}>q_{ij}$, we subtract a positive multiple of $y_i-y_j$ from $y_i$. That moves dot $i$ toward dot $j$. If $p_{ij}<q_{ij}$, we push them apart.

For cells in well-separated groups, $p_{ij}\approx0$. At distance $d=\|y_i-y_j\|$, the size of the push is then about $4q_{ij}w_{ij}d$. Since $q_{ij}$ is $w_{ij}$ divided by the same total for every pair, we get two factors of $w_{ij}$, giving a push proportional to $w_{ij}^2d$. For large $d$ that falls like $(d^{-2})^2d=d^{-3}$.

Doubling the gap cuts the push by about a factor of eight. Once two islands are far apart they barely move each other, so their final separation tells us little about how different the cells are [@kobak2019].

Try turning the whole picture upside down. Did we change the cost? Rotating, reflecting or shifting every point by $y_i'=Ry_i+b$ (with $R$ an orthogonal $2\times2$ matrix) preserves all distances. Every $w_{ij}$ and $q_{ij}$ stays the same. So there are many equally good pictures. Unlike a PCA axis, a t-SNE axis has no fixed interpretation in terms of genes.

Different starts can even give different costs. We can get stuck at a *local minimum*, where moving a little in any direction won't help even if a better arrangement exists elsewhere. This can happen because the cost isn't convex. The algorithm below uses *momentum*, keeping a fraction $\mu$ of the previous move as we take the next step.

::: {.algorithm}
**Algorithm: t-SNE by gradient descent.**

**Input:** score vectors $t_1,\ldots,t_n$, a target perplexity, step size $\eta$, number of iterations $N$, and a random seed.

**Output:** the final embedding $Y$, with row $y_i\in\mathbb R^2$ for each cell $i$.

1. Set $d_{ij}^2\leftarrow\|t_i-t_j\|^2$ for each pair $i,j$. Calibrate the $p_{ij}$ by bisection at the target perplexity.
2. Seed the random generator once. `For` each cell $i=1,\ldots,n$:
   a. Draw both coordinates of $y_i$ independently from a normal distribution with mean 0 and standard deviation $10^{-4}$. `// start near the origin`{.algorithm-comment}
   b. Set the previous move $v_i\leftarrow(0,0)$. `// start with no motion`{.algorithm-comment}
3. `For` iteration $k=1,\ldots,N$:
   a. `If` $k\le250$, set the attraction multiplier $\gamma\leftarrow12$ and momentum $\mu\leftarrow0.5$. This *early exaggeration* strengthens attraction while groups form.
   b. `Else`, set $\gamma\leftarrow1$ and $\mu\leftarrow0.8$. `// end early exaggeration`{.algorithm-comment}
   c. Set $w_{ij}\leftarrow 1/(1+\|y_i-y_j\|^2)$ for $i\ne j$ and $w_{ii}\leftarrow0$. `// weight embedding pairs`{.algorithm-comment}
   d. `For` each pair $i,j$, set $q_{ij}\leftarrow w_{ij}/\sum_{a\ne b}w_{ab}$. `// normalize over ordered pairs`{.algorithm-comment}
   e. `For` each cell $i$, compute the gradient term with $p_{ij}$ replaced by $\gamma p_{ij}$ in @eq-tsne-gradient:
      $$
      g_i\leftarrow 4\sum_{j\ne i}(\gamma p_{ij}-q_{ij})w_{ij}(y_i-y_j).
      $$
   f. After all $g_i$ have been computed, `for` each cell $i$: `// use pre-move gradients`{.algorithm-comment}
      i. $v_i\leftarrow\mu v_i-\eta g_i$. `// step with momentum`{.algorithm-comment}
      ii. $y_i\leftarrow y_i+v_i$. `// move the embedded cell`{.algorithm-comment}
4. `Return` $Y$ with rows $y_1,\ldots,y_n$. `// report cell coordinates`{.algorithm-comment}
:::

The Python implementation stores $F_{ij}=(\gamma p_{ij}-q_{ij})w_{ij}$ in a matrix $F$. It computes the sum $\sum_j F_{ij}(y_i-y_j)$ as $\bigl(\sum_jF_{ij}\bigr)y_i-(FY)_i$, where $(FY)_i$ is row $i$ of the matrix product of $F$ and $Y$.

```{.python .execute}
#| label: code-single-cell-tsne
#| code-fold: true
#| code-summary: "t-SNE by gradient descent"
def tsne(T: np.ndarray, target: float, seed: int = 0,
         n_iter: int = 1000, step: float = 200.0) -> np.ndarray:
    """Two-dimensional t-SNE embedding of the rows of T by gradient descent."""
    rng = np.random.default_rng(seed)
    P = joint_probabilities(T, target)
    Y = rng.normal(0, 1e-4, size=(len(T), 2))
    velocity = np.zeros_like(Y)
    for iteration in range(n_iter):
        boost, momentum = (12.0, 0.5) if iteration < 250 else (1.0, 0.8)
        W, Q = low_dim_affinities(Y)
        F = (boost * P - Q) * W
        gradient = 4 * (F.sum(axis=1)[:, None] * Y - F @ Y)
        velocity = momentum * velocity - step * gradient
        Y = Y + velocity
    return Y


embeddings = {target: tsne(T, target, seed=0) for target in (5, 30, 100)}
```

## t-SNE on the simulated cells

Several cell types landed on top of each other when we drew just the first two PCA scores. Can t-SNE separate them using all 20 scores? @fig-single-cell-embeddings shows what happens at three perplexities. At perplexity 30 (panel C), types 1 to 4 each form an island, and 5a and 5b share a fifth. We made those two subtypes differ in just eight genes, so we'd expect them to be close.

```{.python .execute}
#| label: fig-single-cell-embeddings
#| echo: false
#| fig-width: 6
#| fig-height: 5.2
#| fig-cap: "The simulated cells drawn by their first two PCA scores (A) and by t-SNE from 20 PCA scores at perplexity 5, 30, and 100 (B to D); color and marker show the true type. The linear projection overlaps several types, while every embedding separates the same five groups in a different arrangement."
#| fig-alt: "Four scatter plots of 360 points in six colors and marker shapes. In panel A, type 1 separates at positive PC1 while the other types overlap at negative PC1. Panels B, C, and D each show five colored islands, with 5a and 5b sharing one island; a few points sit between islands at perplexity 5, and the islands are placed differently in each panel."
fig, axes = plt.subplots(2, 2)
panels = [(T[:, :2], "A  PCA")] + [
    (Y, f"{label}  t-SNE, perplexity {target}")
    for label, (target, Y) in zip("BCD", embeddings.items())]
for ax, (coords, title) in zip(axes.flat, panels):
    for t, name in enumerate(TYPE_NAMES):
        chosen = cell_type == t
        ax.scatter(coords[chosen, 0], coords[chosen, 1], s=6, color=f"C{t}",
                   marker=TYPE_MARKERS[t], label=f"type {name}")
    ax.set_title(title, loc="left", fontweight="bold")
    if title.startswith("A"):
        ax.set(xlabel=f"PC1 ({100 * explained[0]:.1f}%)",
               ylabel=f"PC2 ({100 * explained[1]:.1f}%)")
    else:
        ax.set(xticks=[], yticks=[])
handles, labels = axes[0, 0].get_legend_handles_labels()
fig.legend(handles, labels, loc="outside lower center", ncol=6,
           handletextpad=0.2, columnspacing=0.8)
plt.show()
```

Because we simulated the data, we can test the picture against the truth. For each representation, measure the average fraction of each cell’s ten nearest neighbors that share its type. To compare island spacing, take the smallest and largest distances among the six pairs of centers for types 1 through 4.

```{.python .execute}
#| label: code-single-cell-checks
#| code-fold: true
#| code-summary: "Measure same-type neighbors and gaps between cell types"
def same_type_fraction(A: np.ndarray, k: int = 10) -> float:
    """Average fraction of each cell's k nearest neighbors that share its type."""
    D2 = squared_distances(A)
    np.fill_diagonal(D2, np.inf)
    neighbors = np.argsort(D2, axis=1, kind="stable")[:, :k]
    return float(np.mean(cell_type[neighbors] == cell_type[:, None]))


def center_gaps(A: np.ndarray) -> dict[str, float]:
    """Distances between the centers of types 1-4, keyed by the pair of types."""
    centers = [A[cell_type == t].mean(axis=0) for t in range(4)]
    gaps = {}
    for a in range(4):
        for b in range(a + 1, 4):
            gaps[f"{a + 1}-{b + 1}"] = round(float(np.linalg.norm(centers[a] - centers[b])), 1)
    return gaps


print(f"{'Representation':14s} {'Same type':>9s} {'Min gap':>8s} {'Max gap':>8s}")
for name, A in [("First 20 PCs", T), ("PC1 and PC2", T[:, :2]), ("t-SNE 30", embeddings[30])]:
    gaps = center_gaps(A).values()
    print(f"{name:14s} {same_type_fraction(A):9.0%} {min(gaps):8.1f} {max(gaps):8.1f}")
```

Neighbors in the t-SNE embedding share a type about as often as neighbors in the 20 scores and far more often than neighbors in the PCA plane. This agreement supports the island memberships. The type centers in 20 dimensions are close to equidistant, whereas the embedded gaps are more uneven. Their spread reflects how attraction and repulsion placed the islands in the plane.

## Reading an embedding

Changing perplexity changes the picture even though we used the same data. All three t-SNE panels in @fig-single-cell-embeddings recover the same five groups, yet their shapes and layout shift every time. At perplexity 5 each cell pays attention to only a handful of neighbors, leaving a few cells stranded between islands. On noisier real data, a small perplexity can break one population into pieces, and even random noise can gather into convincing clumps [@wattenberg2016].

There's no single true perplexity setting. The five groups are worth reporting because they show up at every perplexity we tried. Their relative positions change with perplexity, so we have much less reason to trust those.

Island area is unreliable too. Every simulated type has the same variation around its profile, yet type 1, with 150 cells, covers a far larger area than type 5b, with 20. Because each $\sigma_i$ was tuned to give every cell the same number of effective neighbors, differences in local density were removed in the first step, and area tracks the number of cells more than their variability [@wattenberg2016]. The large rod island in @fig-single-cell-retina-atlas reflects at least partly how many rods were captured.

::: {.callout-warning title="Gaps and areas in an embedding are not measurements"}
A t-SNE or UMAP plot can support the claim that cells in one island were each other's neighbors in the input. It does not show how different two islands are, how variable a group is, or that an empty region contains no intermediate cells.
:::

UMAP, the other widely used embedding, builds the $k$-nearest-neighbor graph of Lesson 19 explicitly, with $k$ playing the role of perplexity, and lays it out by pulling neighbors together and pushing sampled non-neighbors apart [@mcinnes2018]. The warning above applies to it unchanged.

In a typical analysis, clusters are computed on the neighbor graph built from PCA scores, as in Lesson 19, and the embedding is drawn alongside for display, not used to define them. Naming a cluster as a cell type is a further biological claim, made from marker genes; the colors in @fig-single-cell-retina-atlas are such claims [@macosko2015].

## Exercises

::: {#exr-tsne-three-cells}
Three cells lie on a line at $t=0,2,3$. With $\sigma_i=1$ for every cell, compute all $p_{j\mid i}$ and $p_{ij}$. Which pair has the largest joint probability, and is it the closest pair?
:::

::: {#exr-tsne-perplexity}
Compute the perplexity of the conditional row $(1/2,1/4,1/4)$ and explain why it lies between 2 and 3.
:::

::: {#exr-tsne-gradient}
**Optional challenge.** Derive @eq-tsne-gradient. Write $S=\sum_{k\ne l}w_{kl}$ and $\ln q_{kl}=\ln w_{kl}-\ln S$, use $\sum_{k\ne l}p_{kl}=1$, and show that the repulsion comes entirely from $\ln S$.
:::

::: {#exr-tsne-neighbor-check}
In real data the types are unknown. Write a label-free check: for each cell, the fraction of its ten nearest neighbors in the 20 PCA scores that remain among its ten nearest in an embedding. Compare the first two PCA scores with the perplexity-30 embedding, then rerun t-SNE with `seed=1` and compare the center gaps.
:::

::: {#exr-tsne-atlas-critique}
For each statement about @fig-single-cell-retina-atlas, decide whether the figure supports it, and name the additional evidence needed if not. (a) Cones are more similar in expression to rods than bipolar cells are. (b) Bipolar cells comprise several distinct groups of similar cells. (c) Rods vary more in expression than amacrine cells. (d) The cells labeled amacrine are amacrine cells.
:::

::: {#refs}
**References**
:::
