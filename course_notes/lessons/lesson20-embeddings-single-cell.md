---
published: true
title: "Single-Cell Data and Embeddings"
subtitle: "Lesson 20 · 2027-04-07 · Week 13"
nocite: |
  @holmeshuber2019, @macosko2015, @kobak2019, @mcinnes2018, @chari2023, @lause2024, @dasgupta2003
---

## Core question

Which cells show similar RNA expression, and how faithfully can a two-dimensional picture display those relationships?

```{.python .execute}
#| label: setup
#| echo: false
import sys
import warnings

import matplotlib
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, "../style")
import coursefigs as cf

cf.use_style()
warnings.filterwarnings("ignore", message="n_jobs value.*overridden", module="umap.umap_")
warnings.filterwarnings("ignore", category=FutureWarning, module="umap")
```

## Single-cell RNA counts

Suppose we find a gene that's highly expressed in a mouse retina. Which cells are making all that RNA? The retina contains rods, cones, bipolar cells and many other kinds of cells, and a bulk measurement averages over all of them.

Single-cell RNA sequencing measures each cell separately. Each dot in @fig-single-cell-retina-atlas is one of 44,808 mouse retina cells [@macosko2015], colored by cell class. A method called t-SNE decided where to put the dots [@kobak2019].

::: {#fig-single-cell-retina-atlas .course-figure}

<img src="../assets/borrowed/kobak-berens-2019-retina-tsne.png" alt="A scatter plot of tens of thousands of small dots forming colored islands. A very large light-blue island is labeled Rods, a smaller light-blue island at the left is labeled Cones, dark-blue islands at the lower right are labeled Bipolar cells, green islands Amacrine cells, and smaller islands are labeled Ganglion cells, Horizontal cells, MG, and single letters." loading="lazy">

Mouse retina cells colored by class; single letters mark smaller groups. Reproduced, cropped to panel a, from @kobak2019 (CC BY 4.0); data from @macosko2015.

:::

Rods and cones sit in separate islands, and the rod island is huge. Do the gap and the sizes mean anything? Let's start with what was measured for each cell.

These cells were measured with Drop-seq, which seals cells into tiny droplets, ideally with one cell and one bead in each. The cell bursts, and its messenger RNA sticks to DNA strands on the bead. All strands on a bead share a *cell barcode*, and each strand also has its own random *unique molecular identifier* (UMI). Copying a captured RNA into DNA attaches both, and then everything is amplified (copied many times) and sequenced together.

In @fig-single-cell-barcode-counts we follow five molecules from two cells. Every read with the barcode `ACT` came from cell A, and we match it to a gene as in Lesson 15. Barcode `ACT` with UMI `TA` shows up three times. Those reads are copies of one molecule, so we count it once.

```{.python .execute}
#| label: fig-single-cell-barcode-counts
#| echo: false
#| fig-width: 6
#| fig-height: 3
#| fig-cap: "From two cells to a table of counts. The barcode tells us which cell a read came from. A faded read repeats the barcode, UMI and gene of an earlier one, so we don't count it again."
#| fig-alt: "Two droplets, a blue one holding cell A with barcode ACT and an orange one holding cell B with barcode GGA, lead to a list of eight mixed reads, each a strip showing barcode, UMI and gene. Three faded reads that repeat an earlier strip are tagged copy. The table reads 2 and 1 for cell A, 0 and 2 for cell B, and 2 and 3 for both cells together."
reads = [("ACT", "TA", 0), ("GGA", "CG", 1), ("ACT", "TA", 0), ("ACT", "GC", 1),
         ("GGA", "AT", 1), ("ACT", "CC", 0), ("GGA", "CG", 1), ("ACT", "TA", 0)]
fig, ax = plt.subplots()
cf.barcode_figure(ax, reads, barcodes=["ACT", "GGA"],
                  cells=["Cell A", "Cell B"], genes=["gene 1", "gene 2"])
plt.show()
```

Without the barcodes we'd only have the bottom row, and we couldn't tell that all of the gene 1 RNA came from cell A.

For $n$ cells and $p$ genes, the result is a count matrix $C\in\mathbb Z_{\geq0}^{n\times p}$, where $C_{ij}$ is the number of distinct UMIs for gene $j$ in cell $i$.

### Why most entries are zero

Suppose we see a zero for a gene. Was the gene off, or did we miss its RNA? Say one in a thousand of the cell's RNA molecules comes from this gene, and we capture 300 molecules. Each one comes from some other gene with probability $999/1000$, independently of the others. All 300 miss our gene with probability $(999/1000)^{300}\approx0.74$. Even with the gene on, we'd record a zero about 74% of the time.

To have data with a known answer, we simulate 360 cells of six types, with 300 genes and about 300 molecules per cell. Types 1 to 4 have 150, 80, 50 and 40 cells, and each type raises its own 12 marker genes eightfold. Types 5a and 5b have 20 cells each. They share 12 marker genes and differ only in four extra genes each.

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
            counts.append(rng.poisson(depth * rho / rho.sum()))
            labels.append(t)
    return np.array(counts), np.array(labels)


counts, cell_type = simulate_counts()
```

```{.python .execute}
#| label: fig-single-cell-count-heatmap
#| echo: false
#| fig-width: 6
#| fig-height: 3
#| fig-cap: "Simulated UMI counts for five cells of each type over the first 72 of 300 genes. Pale red marks a zero at one of a type's own marker genes."
#| fig-alt: "A heat map with 30 rows in six groups by cell type and 72 gene columns. Most entries are white. Dark blue entries concentrate in a staircase of blocks where each type's marker genes lie, and each block also contains scattered pale red squares marking zeros. A few columns are blue in every type."
shown_cells = np.concatenate([np.flatnonzero(cell_type == t)[:5] for t in range(6)])
fig, ax = plt.subplots()
cf.count_heatmap(ax, counts[shown_cells, :72], TYPE_NAMES)
plt.show()
```

The pale red squares in @fig-single-cell-count-heatmap are zeros at a cell's own marker genes. Every type has some. The vertical stripes are genes that are high in every type, so they don't help us tell the types apart. Types 5a and 5b look the same except around genes 61 to 68.

## PCA scores

We might capture twice as many molecules from one cell as from another. As in Lesson 16, we divide by each cell's total $L_i=\sum_j C_{ij}$, then take logs to keep a few very large counts from dominating.
$$
X_{ij}=\log_2\!\Bigl(1+10^4\,\frac{C_{ij}}{L_i}\Bigr).
$$
We use $10^4$ in place of the million from bulk samples, since a cell yields only hundreds to thousands of molecules.

Next we center the columns and keep the first $r=20$ principal components, hoping that what we drop is mostly noise in individual counts. Each cell now has a row of 20 scores, $t_i\in\mathbb R^r$. We use $d_{ij}=\|t_i-t_j\|$ to find neighbors as in Lesson 19.

```{.python .execute}
#| label: code-single-cell-pca
#| code-fold: true
#| code-summary: "Normalize counts and compute PCA scores"
totals = counts.sum(axis=1)
X = np.log2(1 + 1e4 * counts / totals[:, None])
Z = X - X.mean(axis=0)
_, _, Vt = np.linalg.svd(Z, full_matrices=False)
loadings = Vt[:20].T
# As in Lesson 15, make each component's largest loading positive.
for j in range(20):
    if loadings[np.argmax(np.abs(loadings[:, j])), j] < 0:
        loadings[:, j] *= -1
T = Z @ loadings  # row i is the score vector t_i
print("fraction of zero counts:", round(np.mean(counts == 0), 3))
```

Even with 65.4% of the counts equal to zero, the scores bring cells of the same type together. On average, 92% of a cell's ten nearest neighbors share its type. With only PC1 and PC2, it's 68%.

We'd still like a picture, so we need two numbers for each cell. In Lesson 16 we used PC1 and PC2, and called the picture an embedding.

::: {#def-cell-embedding}
## Two-dimensional embedding
A *two-dimensional embedding* of $n$ cells assigns each cell $i$ a point $y_i\in\mathbb R^2$. The points are the rows of a matrix $Y\in\mathbb R^{n\times2}$, in the same order as the cells.
:::

So PCA gives us an embedding, with $y_i$ the first two scores in $t_i$. Each score is a weighted sum of the centered gene values, with the same weights for every cell, so we call this embedding *linear*. The weights are the loadings, and they tell us what each axis measures. But as we just saw, two weighted sums may not keep every cell near its neighbors.

## UMAP

What if a coordinate didn't have to be a weighted sum? In a *nonlinear* embedding we can move individual dots around to bring neighbors together. The price is that the axes no longer stand for combinations of genes.

*Uniform Manifold Approximation and Projection* (UMAP) starts from a neighbor graph like the ones in Lesson 19, with stronger links between closer cells [@mcinnes2018]. The t-SNE method behind the retina plot is an older relative.

::: {#def-umap}
## UMAP embedding
**Input:** score vectors $t_1,\ldots,t_n\in\mathbb R^r$, a neighborhood size `n_neighbors` and a random seed.

**Output:** an embedding $Y\in\mathbb R^{n\times2}$, found by repeatedly pulling linked cells together and pushing randomly chosen pairs apart.
:::

If we only pulled on the links, the dots could all collapse into one clump. Pushing keeps them spread out. The setting `n_neighbors` controls how far out each cell looks for neighbors, much as $k$ did in Lesson 19. The *seed* fixes UMAP's random choices, so we can repeat a run. In @fig-single-cell-embeddings we change `n_neighbors` between panels B and C, and only the seed between C and D.

```{.python .execute}
#| label: code-single-cell-umap
#| code-fold: true
#| code-summary: "Draw the same cells with three UMAP settings"
from umap import UMAP


def embed(scores: np.ndarray, size: int, seed: int) -> np.ndarray:
    """Place one dot per row, using only the scores to find neighbors."""
    model = UMAP(n_neighbors=size, random_state=seed, n_jobs=1)
    return model.fit_transform(scores)


plots = {
    "A": T[:, :2],
    "B": embed(T, 5, 0),
    "C": embed(T, 50, 0),
    "D": embed(T, 50, 1),
}
```

```{.python .execute}
#| label: fig-single-cell-embeddings
#| echo: false
#| fig-width: 6
#| fig-height: 5.6
#| fig-cap: "The same 360 cells drawn with their first two PCA scores (A) and with UMAP on all 20 scores (B to D). Color and shape show the simulated types, which UMAP never saw. The gaps between types change from panel to panel."
#| fig-alt: "Four scatter plots of the same cells. Several types overlap in the PCA plot. In the UMAP plots, blue circles, orange squares, green triangles and pink diamonds form groups in different positions. Vermilion downward triangles and sky-blue crosses mark types 5a and 5b."
titles = ["PC1 and PC2", "n_neighbors=5, seed 0", "n_neighbors=50, seed 0",
          "n_neighbors=50, seed 1"]
fig, axes = plt.subplots(2, 2)
for ax, (letter, Y), title in zip(axes.flat, plots.items(), titles):
    for t, name in enumerate(TYPE_NAMES):
        group = Y[cell_type == t]
        ax.scatter(group[:, 0], group[:, 1], s=7, color=f"C{t}", alpha=0.7,
                   marker=TYPE_MARKERS[t], label=f"type {name}")
    ax.set_aspect("equal", adjustable="datalim")
    ax.set_title(f"{letter}  {title}", loc="left", fontsize=10, fontweight="bold")
    if letter == "A":
        ax.set(xlabel="PC1", ylabel="PC2")
    else:
        ax.set_axis_off()
handles, labels = axes[0, 0].get_legend_handles_labels()
fig.legend(handles, labels, loc="outside lower center", ncol=6, markerscale=1.8,
           handletextpad=0.2, columnspacing=0.8)
plt.show()
```

Panels B to D have no axes because a UMAP coordinate has no units and no loadings to look up.

Island sizes can mislead us. In the 20 scores, two type 1 cells are typically about as far apart as two type 4 cells. Yet the blue circles cover more of the page, because there are 150 of them and only 40 pink diamonds.

## Which neighbors stayed together?

In every panel, most blue circles sit next to other blue circles. Are they the *same* blue circles we'd find using the 20 scores?

Let's pick one cell and look. Cells 1 through 150 are type 1, and the star in @fig-single-cell-neighbors is cell 1. The red dots are its ten nearest neighbors in the 20 scores, and the disc holds the ten dots closest to it on the page. If a plot kept cell 1's neighbors, all the red dots would be in the disc.

```{.python .execute}
#| label: code-single-cell-neighbors
#| code-fold: true
#| code-summary: "Find a cell's nearest neighbors"
#| output: false
def neighbors(A: np.ndarray, i: int, k: int = 10) -> np.ndarray:
    """Indices of the k nearest other rows to row i."""
    distances = np.linalg.norm(A - A[i], axis=1)
    distances[i] = np.inf
    return np.argsort(distances, kind="stable")[:k]


# Python counts from 0, so cell 1 is row 0.
print("20 scores:  ", neighbors(T, 0) + 1)
print("PC1 and PC2:", neighbors(plots["A"], 0) + 1)
```

```{.python .execute}
#| label: fig-single-cell-neighbors
#| echo: false
#| fig-width: 6
#| fig-height: 3.2
#| fig-cap: "Cell 1 and its ten nearest neighbors in the 20 scores, in close-ups of panels A and C of @fig-single-cell-embeddings. A red dot outside the disc is a real neighbor that was pushed away. A grey dot inside the disc only looks close."
#| fig-alt: "Two close-ups of pale blue dots with a black star. Red lines run from the star to ten red dots, and a grey disc around the star holds the ten closest dots. In the PCA panel only two red dots are in the disc and most of the others are strung out far above it. In the UMAP panel some red dots are in the disc and some are outside. In the PCA panel the dot nearest the star is labeled cell 58."
fig = plt.figure()
cf.neighbor_figure(fig, {f"A  {titles[0]}": plots["A"], f"C  {titles[2]}": plots["C"]},
                   neighbors(T, 0), cell_type, TYPE_MARKERS,
                   label={f"A  {titles[0]}": 57})
plt.show()
```

In the PCA plot, most of the red dots are far from the star along PC2. UMAP keeps all ten in cell 1's island, but they're mixed in with cells that aren't on the list.

::: {#exm-cell-neighbors}
## Neighbors of cell 1
Here are the red dots and the dots in the disc for panel A, each in order of distance.

| Coordinates | Neighbor IDs |
|---|---|
| 20 scores (red) | 95, 96, 122, 144, 106, 28, 93, 29, 33, 10 |
| PC1 and PC2 (disc) | 58, 96, 150, 27, 33, 112, 138, 114, 75, 42 |

All ten IDs in the second row are at most 150, so the plot gets $10/10$ for matching type. Only 96 and 33 are also in the first row, so it gets $2/10$ for keeping the same neighbors.

Cell 58 is the closest dot to cell 1 in the PCA plot. With all 20 scores, 178 cells are closer. The two cells nearly agree on PC1 and PC2 and differ on the other 18 scores, which the plot doesn't show.
:::

We can do the same for every cell in every plot and average the two fractions.

```{.python .execute}
#| label: code-single-cell-checks
#| code-fold: true
#| code-summary: "Compare neighbor IDs and cell types"
def same_ids(A: np.ndarray, B: np.ndarray, k: int = 10) -> float:
    """Average fraction of a row's neighbors in A that are also neighbors in B."""
    fractions = []
    for i in range(len(A)):
        shared = set(neighbors(A, i, k)) & set(neighbors(B, i, k))
        fractions.append(len(shared) / k)
    return float(np.mean(fractions))


def same_type(A: np.ndarray, labels: np.ndarray, k: int = 10) -> float:
    """Average fraction of a row's neighbors that share its label."""
    fractions = []
    for i in range(len(A)):
        fractions.append(np.mean(labels[neighbors(A, i, k)] == labels[i]))
    return float(np.mean(fractions))


comparisons = {"20 scores": T, **plots}
print("Plot        Same IDs   Same type")
for name, Y in comparisons.items():
    print(f"{name:10} {same_ids(T, Y):9.1%} {same_type(Y, cell_type):11.1%}")
```

The PCA plot keeps only 15% of the neighbors and matches type 68% of the time. UMAP does better on both. It keeps about 35% to 40% of the neighbors and matches type about 95% of the time. Even so, most of a cell's neighbors in the picture are new.

That 95% is an average, and most of the cells belong to types 1 through 4. The 20 cells of type 5a sit mixed in with type 5b in every panel. Were they already mixed in the 20 scores? And do their four extra marker genes, 61 through 64, still show up in the counts?

```{.python .execute}
#| label: code-single-cell-markers
#| code-fold: true
#| code-summary: "Neighbors and markers for types 5a and 5b"
marker_share = counts[:, 60:64].sum(axis=1) / totals  # genes 61 to 64
for t in (4, 5):
    members = np.flatnonzero(cell_type == t)
    matches = 0
    for i in members:
        nearest = neighbors(T, i)
        matches += np.sum(cell_type[nearest] == t)
    print(f"type {TYPE_NAMES[t]}: {matches} of {10 * len(members)} neighbors match,",
          f"genes 61-64 are {marker_share[members].mean():.1%} of molecules")
```

Each of the 20 type 5a cells has ten neighbors. With the 20 scores, only 89 of those 200 are type 5a, and for type 5b it's 125 of 200. The two types were already mixed before we ran UMAP.

The counts still tell them apart. On average, genes 61 through 64 make up 9.6% of the molecules in a type 5a cell and 1.3% in a type 5b cell. If we'd only looked for separate islands, we'd have missed that.

## Distances between groups

UMAP works from a neighbor graph. If two groups have no edges between them, we could slide one farther away without stretching any edge. So do the gaps in a UMAP plot mean anything?

Let's check types 1 through 4. As in K-means, we average the rows of each type to get its center. Four centers make six pairs, so we have six distances.

```{.python .execute}
#| label: code-single-cell-gaps
#| code-fold: true
#| code-summary: "Distances between the centers of types 1 through 4"
#| output: false
def type_centers(A: np.ndarray, labels: np.ndarray) -> np.ndarray:
    """Average the rows of types 1 through 4; one center per row."""
    centers = []
    for t in range(4):
        centers.append(A[labels == t].mean(axis=0))
    return np.array(centers)


score_centers = type_centers(T, cell_type)
lengths = {}
for a in range(4):
    for b in range(a + 1, 4):
        lengths[a, b] = np.linalg.norm(score_centers[a] - score_centers[b])
        print(f"types {a + 1} and {b + 1}: {lengths[a, b]:.1f}")
```

```{.python .execute}
#| label: fig-single-cell-center-distances
#| echo: false
#| fig-width: 6
#| fig-height: 3
#| fig-cap: "Left, the six distances between the centers of types 1 through 4 in the 20 scores. Right, two of those pairs in panel C of @fig-single-cell-embeddings. UMAP draws the longer distance (red) as the shorter line."
#| fig-alt: "Left, six horizontal bars of nearly equal length, from 17.6 to 20.5. The longest, for types 3 and 4, is red, and the bar for types 1 and 2, 18.5, is dark grey. Right, a UMAP plot with a long dark grey line joining islands 1 and 2 and a much shorter red line joining islands 3 and 4."
fig = plt.figure()
cf.center_distance_figure(fig, lengths, plots["C"], cell_type, TYPE_NAMES[:4],
                          TYPE_MARKERS, title=f"C  {titles[2]}")
plt.show()
```

In @fig-single-cell-center-distances, no pair of types is much closer than another in the 20 scores, and types 3 and 4 are the farthest apart. UMAP draws types 3 and 4 much closer together than types 1 and 2, which is backwards.

Part of the trouble is that we only have two dimensions. If the six distances were exactly equal, could we put four dots on the page and keep all six?

::: {#exm-four-centers}
## Four centers a unit apart
Draw a horizontal segment of length 1. A third point at distance 1 from both ends has only two places to go, one above the segment and one below.

If the third point goes above, the fourth has to go below. Each one makes a right triangle with half of the segment, with hypotenuse 1 and base $1/2$. So each is $\sqrt{1^2-(1/2)^2}=\sqrt3/2$ from the segment, and they're $\sqrt3\approx1.73$ apart instead of 1.
:::

With three dimensions we could put the fourth point above the middle of the triangle and keep all six distances.

The same thing can happen to single cells. A group of cells that are all close together and a group that are all far apart can look alike in a UMAP plot [@chari2023].

We can find groups like that among our type 1 cells. We look for four cells whose six distances in the 20 scores are all between 18.5 and 21.5, and four more whose distances are all between 27.5 and 30.5.

```{.python .execute}
#| label: code-single-cell-equal-groups
#| code-fold: true
#| code-summary: "Find four close cells and four far cells"
def equal_groups(D: np.ndarray, low: float, high: float, size: int = 4) -> np.ndarray:
    """Every group of `size` rows whose distances in D are all in [low, high]."""
    fits = (D >= low) & (D <= high)
    groups = [(i,) for i in range(len(D))]
    for _ in range(size - 1):
        longer = []
        for group in groups:
            for j in range(group[-1] + 1, len(D)):
                if fits[j, list(group)].all():  # j fits with everyone so far
                    longer.append(group + (j,))
        groups = longer
    return np.array(groups)


def drawn_width(Y: np.ndarray, groups: np.ndarray) -> np.ndarray:
    """Average distance on the page between the cells of each group."""
    width = np.zeros(len(groups))
    size = groups.shape[1]
    for a in range(size):
        for b in range(a + 1, size):
            width += np.linalg.norm(Y[groups[:, a]] - Y[groups[:, b]], axis=1)
    return width / (size * (size - 1) / 2)


type1 = cell_type == 0
D = np.linalg.norm(T[type1][:, None] - T[type1][None], axis=2)
bands = {"close": (18.5, 21.5), "far": (27.5, 30.5)}
found = {name: equal_groups(D, *band) for name, band in bands.items()}
widths = {name: drawn_width(plots["C"][type1], found[name]) for name in found}

# Show one group of each kind, both drawn about as wide as the middle of the two medians.
target = (np.median(widths["close"]) + np.median(widths["far"])) / 2
picks = {name: found[name][np.argmin(np.abs(widths[name] - target))] for name in found}

wider = np.mean(widths["close"][:, None] > widths["far"][None])
print(f"{len(found['close'])} close groups and {len(found['far'])} far groups")
print(f"UMAP draws the close group wider in {wider:.0%} of pairings")
```

```{.python .execute}
#| label: fig-single-cell-near-far
#| echo: false
#| fig-width: 6
#| fig-height: 2.8
#| fig-cap: "Left, the distances between type 1 cells in the 20 scores. Right, four cells whose six distances are all in the close band and four whose distances are all in the far band, on the type 1 island of panel C. We picked two groups that UMAP draws equally spread out."
#| fig-alt: "Left, a bell-shaped histogram of distances from about 10 to 40, with a grey band near 20 labeled close and a red band near 29 labeled far. Right, the same island of pale blue dots twice, once with four dark dots joined by six lines and once with four red dots joined by six lines. The two groups cover about the same amount of the island."
fig = plt.figure()
cf.near_far_figure(fig, D, plots["C"][type1], picks, bands)
plt.show()
```

Without the colors, could you tell which four cells in @fig-single-cell-near-far are really farther apart? If we pick a close group and a far group at random, UMAP draws the close one wider about a quarter of the time.

## How many dimensions suffice?

Two dimensions weren't enough for four centers. What about thousands of cells, each with measurements for 20,000 genes? How short can we make each cell's row and still get nearly the right distance for *every* pair?

Here's an idea. Pick a direction at random, and score every cell along it the way we did for PC1. Two cells that are far apart could land on almost the same spot if we're unlucky, so let's average over many directions.

Let $g\in\mathbb R^p$ be a direction whose entries are independent random draws from a normal distribution with mean 0 and variance 1. Cells $u$ and $v$ get the scores $g\cdot u$ and $g\cdot v$. The *average* squared gap between their scores is just what we want,
$$
\mathbb E\bigl[(g\cdot u-g\cdot v)^2\bigr]=\|u-v\|^2.
$$
To see why, write the gap as $\sum_j g_j(u_j-v_j)$ and square it. When $j\ne k$, the product $g_jg_k$ is as likely to be negative as positive, so it averages to 0. Each $g_j^2$ averages to 1, the variance. We're left with $\sum_j(u_j-v_j)^2$.

So we draw $m$ random directions and average the $m$ squared gaps, just as we'd average repeated measurements. Dividing each score by $\sqrt m$ takes care of the averaging, and each cell gets a new row of $m$ numbers.

```{.python .execute}
#| label: code-single-cell-random-directions
#| code-fold: true
#| code-summary: "Shorten the rows with random directions"
def shorten(A: np.ndarray, m: int, seed: int = 0) -> np.ndarray:
    """Score every row of A along m random directions."""
    rng = np.random.default_rng(seed)
    directions = rng.standard_normal((A.shape[1], m))
    return A @ directions / np.sqrt(m)


def pair_distances(A: np.ndarray) -> np.ndarray:
    """Distance between every pair of rows, each pair once."""
    distances = []
    for i in range(len(A) - 1):
        distances.append(np.linalg.norm(A[i + 1:] - A[i], axis=1))
    return np.concatenate(distances)


ratios = {}
for m in (2, 20, 200):
    ratios[m] = pair_distances(shorten(X, m)) / pair_distances(X)
    print(f"m = {m:3}: new/old distance from {ratios[m].min():.2f} to {ratios[m].max():.2f}")
```

```{.python .execute}
#| label: fig-single-cell-random-directions
#| echo: false
#| fig-width: 6
#| fig-height: 2.8
#| fig-cap: "New distance divided by old distance for all 64,620 pairs of our 360 cells, after replacing their 300 normalized gene values with scores along random directions. The black bars span the middle 95% of pairs."
#| fig-alt: "Three stacked histograms on one axis running from 0 to 3.5, with a dashed line at ratio 1 labeled distance unchanged. With 2 directions the ratios spread from near 0 to beyond 3. With 20 they lie between about 0.5 and 1.5. With 200 they form a narrow peak at 1."
fig = plt.figure()
cf.ratio_histograms(fig, ratios)
plt.show()
```

In @fig-single-cell-random-directions, with two directions, some pairs land almost on top of each other and others end up more than three times as far apart as they should be. With 200, every distance is within about 21% of the original. And we never looked at the cells when we picked the directions.

How many directions are enough? The next result answers that for *squared* distances, since those are what we averaged [@dasgupta2003].

::: {#thm-johnson-lindenstrauss}
## Johnson-Lindenstrauss lemma
Take any $n$ points in $\mathbb R^p$ and an allowed error $0<\varepsilon\le1/2$. If
$$
m\ge\frac{12\ln n}{\varepsilon^2},
$$
we can replace each point $u$ by a point $f(u)$ with only $m$ coordinates so that every squared distance changes by at most a fraction $\varepsilon$:
$$
(1-\varepsilon)\|u-v\|^2\le\|f(u)-f(v)\|^2\le(1+\varepsilon)\|u-v\|^2
\quad\text{for every pair }u,v.
$$
:::

Random directions are one way to get such an $f$. Why does $n$ only show up inside a logarithm? For any one pair, the chance of a bad distance shrinks exponentially in $m$, like $e^{-cm}$ for some $c>0$. There are about $n^2/2$ pairs, and all of them have to come out right. To make $n^2e^{-cm}$ small, we only need $m$ to grow like $\ln n$.

::: {#exm-jl-cells}
## Ten thousand cells
Take $n=10{,}000$ cells and allow a 20% error in each squared distance. Two cells at distance 10 have squared distance 100, so their new squared distance must be between 80 and 120. With $\varepsilon=0.2$ the bound is
$$
\frac{12\ln(10{,}000)}{0.2^2}\approx2763.1,
$$
so 2,764 coordinates are enough for every pair of cells.
:::

The number of genes doesn't appear in the bound, so the answer is the same for 20,000 genes or 200,000. Doubling the number of cells adds only about 200. With only 300 genes, as in our example, the bound doesn't save us anything.

Then aren't 20 PCA scores too few? They would be if we wanted every distance between the gene values. We dropped the other components on purpose, hoping they were mostly noise.

Two coordinates are another matter. No choice of two can keep even four equally spaced centers, so to compare distances we go back to the 20 scores.

## Comparing embeddings of real cells

How misleading can an embedding get? All four plots in @fig-single-cell-elephant show the same mouse embryo cells. For the elephant, called Picasso, the outline was drawn first, and a model was trained to place the cells along it [@chari2023].

::: {#fig-single-cell-elephant .course-figure}

<img src="../assets/borrowed/lause-2024-embryo-embeddings.png" alt="Four scatter plots labeled Picasso, 2D PCA, t-SNE and UMAP. Colors overlap along the outline of an elephant and near the bottom of the PCA plot. In the last two plots many colors occupy separate groups." loading="lazy">

Four embeddings of the same mouse embryo cells, colored by their assigned types. Many types that overlap in the elephant and in the PCA plot form separate groups in t-SNE and UMAP. Reproduced from @lause2024, cropped to the top row of Figure 1 (CC BY 4.0).

:::

The elephant's shape has nothing to do with the cells. Yet the distances between its type centers match the expression data about as well as the distances in UMAP and t-SNE do. PCA does better than all three [@chari2023; @lause2024]. So we shouldn't read much into how far apart two islands are.

Neighbors are a different story. In UMAP and t-SNE, more than 90% of a cell's ten nearest neighbors share its type on average, compared with about 60% at best in PCA and the elephant [@lause2024]. So UMAP and t-SNE do a better job of showing which cells belong together, though fewer than 40% of a cell's original neighbors are still next to it.

So we can use these pictures to spot a group worth investigating, and then go back to the scores or the counts to measure how it differs. If a group catches your eye, change the seed and `n_neighbors` and check whether the same cells still end up together. Finding the group again as a community in the neighbor graph isn't new evidence, since UMAP starts from the same kind of graph. To call it a cell type, we'd want evidence we didn't use to form it.

Go back to the retina in @fig-single-cell-retina-atlas. The gap between the rods and the cones doesn't tell us how different they are, and there are many more rods, which makes their island bigger. To find out which cells were making all that RNA, we need the counts. Take the gene's column, divide each entry by the cell's total as we did for type 5a, and compare the rods, the cones and the other classes.

## Exercises

::: {#exr-embedding-claim}
A student looking at @fig-single-cell-retina-atlas says that rods vary more in gene expression than cones because the rod island covers more of the page. Describe a calculation on the expression data that would check the claim.
:::

::: {#exr-embedding-size}
What fraction of a cell's ten nearest neighbors in panel B of @fig-single-cell-embeddings are still among its ten nearest in panel C? Find the average over cells with `same_ids(plots["B"], plots["C"])`.
:::

::: {#exr-embedding-noise}
Make 360 rows of 20 random numbers with `noise = np.random.default_rng(20).standard_normal((360, 20))`, then plot `embed(noise, 3, 0)` and `embed(noise, 50, 0)`. Which plot shows strings and clumps, even though every row was made the same way?
:::

::: {#exr-embedding-jl}
Cell B is at distance 10 from cell A, and cell C is at distance 11. We shorten the rows as in @thm-johnson-lindenstrauss with $\varepsilon=0.2$. Could C end up closer to A than B is?
:::

::: {#exr-embedding-labels}
Suppose the cells on one island all came from a single sequencing run. Propose a comparison that would help distinguish a batch effect from a cell type.
:::

::: {#refs}
**References**
:::
