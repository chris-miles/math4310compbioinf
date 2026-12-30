---
published: true
title: "PCA in Practice"
subtitle: "Lesson 16 · 2027-03-22 · Week 11"
nocite: |
  @holmeshuber2019
---

## Core question

Does a separation in a PCA plot reflect biology or how the samples were measured?

```{.python .execute}
#| label: setup
#| echo: false
import sys

import matplotlib.pyplot as plt

sys.path.insert(0, "../style")
import coursefigs as cf

cf.use_style()
```

## Which matrix describes the experiment?

Suppose all the treated samples end up on one side of a PCA plot and the controls on the other. That looks like a treatment effect. But what if we happened to sequence twice as many reads for each treated sample? Or we processed all the controls on a different day? PCA picks out directions of large variation regardless of what caused it [@holmeshuber2019].

When we did PCA on the T cells, the expression values were already on a log scale. Let's back up to the counts. We copy the RNA into DNA, sequence fragments of that DNA, and match the reads to genes. Entry $C_{ij}$ counts the reads assigned to gene $j$ in sample $i$. As before, samples are rows and genes are columns.

We'd like to know whether the treated samples share an expression pattern the controls lack. We'll need a second table with information about each sample, called *metadata*. Along with the sample ID and condition, we'll keep track of the *batch*, the group of samples processed together on the same day or instrument. A difference in processing can shift many genes at once [@holmeshuber2019].

Write $C\in\mathbb Z_{\geq0}^{n\times p}$ for counts from $n\geq2$ samples and $p$ genes. For a synthetic example, keep metadata separate from the numeric counts:

| sample | condition | sequencing run |
|---|---|---|
| s1 | control | 1 |
| s2 | control | 2 |
| s3 | treated | 1 |
| s4 | treated | 2 |

| sample | gene 1 | gene 2 | gene 3 | total assigned reads |
|---|---:|---:|---:|---:|
| s1 | 10 | 20 | 70 | 100 |
| s2 | 20 | 40 | 140 | 200 |
| s3 | 20 | 20 | 60 | 100 |
| s4 | 40 | 40 | 120 | 200 |

Compare s1 and s2. Gene 1 has twice as many reads in s2. Would you say the cells made twice as much RNA from that gene? Genes 2 and 3 doubled too. We sequenced twice as many reads in run 2, and gene 1 accounts for $10/100=20/200$ of them. The same doubling occurs in the treated samples. PCA on the raw counts can easily pick up that difference in sequencing depth.

## Sequencing depth, relative abundance, and logarithms

Let $L_i=\sum_j C_{ij}>0$ be the total number of reads assigned in sample $i$. Suppose each of them belongs to gene $j$ with probability $\rho_{ij}$, with $\sum_j\rho_{ij}=1$. If we got 100 reads and each had a 10% chance of coming from gene 1, we'd expect $100\times0.1=10$ for that gene. In general the average count at a given depth is
$$
\mathbb E[C_{ij}\mid L_i]=L_i\rho_{ij}.
$$
The vertical bar means we're holding $L_i$ fixed. Doubling the number of reads doubles the expected count without changing the fraction $\rho_{ij}$ [@holmeshuber2019]. To compare samples, divide by the total and report the result as *counts per million* (CPM),
$$
R_{ij}=10^6\frac{C_{ij}}{L_i}.
$$
Each row sums to one million. In the table, s1 and s2 both become $(100000,200000,700000)$, while s3 and s4 become $(200000,200000,600000)$. The representation removes their depth difference and keeps their different composition.

We're measuring composition, each gene's share of the reads. Suppose a gene accounts for 10 out of every 100 RNA molecules. If *all* RNA abundances double, its share stays at $20/200=10/100$. If a different gene alone adds 100 molecules, the first gene's share falls to $10/200$ even though it still has all 10 molecules.

We'd need more information to infer absolute changes. Other normalization methods make assumptions about a stable reference set or the majority of genes [@holmeshuber2019]. For CPM we compute $L_i$ before filtering genes. Otherwise dropping a column can change the denominator for every gene we keep.

Counts also span a wide range. On the original scale, changing a value from 1000 to 2000 contributes a much larger squared difference than changing it from 10 to 20. For this illustration, choose
$$
X_{ij}=\log_2(1+R_{ij}).
$$
Why base 2? For positive $R$, $\log_2(2R)-\log_2 R=1$. When $R_{ij}$ is large enough that the extra 1 hardly matters, a doubling adds about 1 to $X_{ij}$ and a halving subtracts about 1. So the two doublings above now count about equally.

We add 1 so a gene with no reads gives $\log_2(1)=0$. Near zero, though, that choice matters. Going from 1 to 2 counts per million adds only $\log_2(3)-\log_2(2)\approx0.58$.

::: {.algorithm}
**Algorithm: compare PCA of raw counts and log-CPM.**

**Input:** a matrix $C$ of raw assigned-read counts, where $C_{ij}$ is the count for sample $i$ and gene $j$. The $n\ge 2$ rows have positive totals and distinct sample IDs $s_i$, with one metadata record per ID. The $p$ columns are genes. Let $J\subseteq\{1,\ldots,p\}$ be the nonempty set of gene columns to retain in their original order. Here $J=\{1,2,3\}$.

**Output:** sample scores $T$, gene loadings $V$, and component variances for both representations, with the metadata aligned to the score rows.

1. `For` each sample row $i=1,\ldots,n$:
   a. $m_i\leftarrow$ the metadata record with sample ID $s_i$. Pair $m_i$ with score row $i$ in both fits. `// match IDs`{.algorithm-comment}
   b. $L_i\leftarrow\sum_{j=1}^{p}C_{ij}$, using **all** genes before filtering. `// library size before filtering`{.algorithm-comment}
2. `For` each $i=1,\ldots,n$ and each retained gene $j\in J$:
   a. $Y^{\mathrm{raw}}_{ij}\leftarrow C_{ij}$ and $R_{ij}\leftarrow 10^6 C_{ij}/L_i$. `// convert counts to CPM`{.algorithm-comment}
   b. $X_{ij}\leftarrow\log_2(1+R_{ij})$. `// add one, then take log`{.algorithm-comment}
3. `For` each matrix $Y$ in $(Y^{\mathrm{raw}},X)$: `// fit each representation`{.algorithm-comment}
   a. `For` each $j\in J$, set $\bar Y_j\leftarrow\frac1n\sum_{i=1}^{n}Y_{ij}$. `// average across samples`{.algorithm-comment}
   b. `For` each $i=1,\ldots,n$ and $j\in J$, set $Z_{ij}\leftarrow Y_{ij}-\bar Y_j$. `// center each gene`{.algorithm-comment}
   c. From the reduced SVD of $Z$, take the singular values $d_k$ and loading matrix $V$. `// get loadings`{.algorithm-comment}
   d. `For` each loading column $v_k$, find its first entry of largest magnitude. `If` that entry is negative, $v_k\leftarrow -v_k$. `// set loading signs`{.algorithm-comment}
   e. $T\leftarrow ZV$ and $\lambda_k\leftarrow d_k^2/(n-1)$ for each singular value $d_k$. `// scores and variances`{.algorithm-comment}
   f. Store $T$, $V$, and the $\lambda_k$ as the fit for $Y$.
4. `Return` both fits and the aligned metadata rows $(m_1,\ldots,m_n)$.
:::

```{.python .execute}
#| label: code-pca-count-preparation
#| code-fold: true
#| code-summary: "Compare PCA of counts and log-CPM"
#| output: false
import numpy as np

def pca_summary(X: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return scores, loadings, and component variances for centered columns."""
    Z = X - X.mean(axis=0)
    _, singular_values, vt = np.linalg.svd(Z, full_matrices=False)
    loadings = vt.T
    for k in range(loadings.shape[1]):
        largest = np.argmax(np.abs(loadings[:, k]))
        if loadings[largest, k] < 0:
            loadings[:, k] *= -1
    scores = Z @ loadings
    variances = singular_values ** 2 / (X.shape[0] - 1)
    return scores, loadings, variances


sample_ids = ["s1", "s2", "s3", "s4"]
metadata_by_id = {
    "s1": {"condition": "control", "sequencing_run": 1},
    "s2": {"condition": "control", "sequencing_run": 2},
    "s3": {"condition": "treated", "sequencing_run": 1},
    "s4": {"condition": "treated", "sequencing_run": 2},
}
aligned_metadata = [metadata_by_id[sample_id] for sample_id in sample_ids]
counts = np.array([
    [10, 20, 70],
    [20, 40, 140],
    [20, 20, 60],
    [40, 40, 120],
], dtype=float)
totals = counts.sum(axis=1)
# Select columns only after computing the full sample totals.
gene_indices = [0, 1, 2]
retained_counts = counts[:, gene_indices]
relative_counts = 1_000_000 * retained_counts / totals[:, None]
X = np.log2(1 + relative_counts)
print("log-CPM values:\n", np.round(X, 3))
raw_scores, _, raw_variances = pca_summary(retained_counts)
normalized_scores, _, normalized_variances = pca_summary(X)
print("raw explained fractions:", np.round(raw_variances / raw_variances.sum(), 3))
print("log-CPM fractions:",
      np.round(normalized_variances / normalized_variances.sum(), 3))
```

On raw counts PC1 explains 93.3% of the spread and separates the two sequencing depths. Now compare the four rows after converting to log-CPM (rounded here).
$$
\begin{aligned}
\text{s1 and s2}\quad &(16.610,17.610,19.417),\\
\text{s3 and s4}\quad &(17.610,17.610,19.195).
\end{aligned}
$$
All four samples now sit at just two points, and one line goes right through both. So we have one nonzero component explaining 100% of the spread, all of it a difference in composition between conditions. Our made-up ratios match exactly within each condition. Real replicates vary.

Does 100% make log-CPM better? No. The percentages tell us how well one line fits each of two different matrices. They can't tell us which matrix better represents the biology.

In @fig-pca-depth-comparison we use each sample's PC1 and PC2 scores as its position on the page. A picture like this, with one point for each sample, is called an *embedding*. PCA is one way to make one.

```{.python .execute}
#| label: fig-pca-depth-comparison
#| echo: false
#| fig-width: 6
#| fig-height: 3
#| fig-cap: "The same count table summarized by PCA before and after depth normalization and a logarithm. Blue circles denote controls and orange triangles treated samples. Raw PC1 separates sequencing depths; the normalized representation retains the condition-associated composition difference."
#| fig-alt: "Left panel shows four samples in two columns: s1 and s3 at low raw PC1, s2 and s4 at high raw PC1. Right panel shows coincident controls at negative PC1 and coincident treated samples at positive PC1, with PC2 zero."
fig, axes = plt.subplots(1, 2)
for i, (sample_id, record) in enumerate(zip(sample_ids, aligned_metadata)):
    treated = record["condition"] == "treated"
    axes[0].scatter(raw_scores[i, 0], raw_scores[i, 1],
                    color="C1" if treated else "C0",
                    marker="^" if treated else "o", s=30)
    axes[0].annotate(f"{sample_id}: depth {int(totals[i])}",
                     raw_scores[i, :2], xytext=(0, 7 if treated else -15),
                     textcoords="offset points", ha="center", fontsize=9)
for i, label in [(0, "control: s1, s2"), (2, "treated: s3, s4")]:
    treated = aligned_metadata[i]["condition"] == "treated"
    axes[1].scatter(normalized_scores[i, 0], 0,
                    color="C1" if treated else "C0",
                    marker="^" if treated else "o", s=30)
    axes[1].annotate(label, (normalized_scores[i, 0], 0),
                     xytext=(0, 9), textcoords="offset points",
                     ha="center", fontsize=9)
axes[0].set(xlabel="Raw PC1 (93.3%)", ylabel="Raw PC2 (6.7%)")
axes[1].set(xlabel="log-CPM PC1 (100%)", ylabel="log-CPM PC2 (0%)")
axes[0].set_title("Raw counts")
axes[1].set_title("Normalized and transformed")
axes[0].set(xlim=(-80, 90), ylim=(-85, 85))
axes[1].set(xlim=(-1.15, 1.15), ylim=(-1.15, 1.15), yticks=[-1, 0, 1])
for ax, label in zip(axes, ["A", "B"]):
    ax.set_aspect("equal", adjustable="box")
    ax.text(-0.12, 1.04, label, transform=ax.transAxes,
            fontsize=11, fontweight="bold")
plt.show()
```

## Scaling changes the optimization problem

To account for sequencing depth we rescaled whole rows. What happens if we rescale one column instead, say by multiplying all the measurements of gene 3 by ten?

For $n\geq2$ samples and $p$ retained genes, recall the centered matrix $Z_{ij}=X_{ij}-\bar x_j$ and covariance $S=Z^\top Z/(n-1)$. Unscaled PCA chooses a unit loading $v\in\mathbb R^p$ to maximize
$$
\frac{\|Zv\|^2}{n-1}=v^\top Sv
=\sum_{j=1}^p S_{jj}\,v_j^2+\sum_{j\ne k}S_{jk}\,v_jv_k .
$$
The first sum weights each gene's variance by its squared loading. What if we change units so each measurement for gene $j$ gets multiplied by $c>0$? Its centered column gets multiplied by $c$ too. That column appears twice in $S_{jj}$ and once in each $S_{jk}$ for $k\ne j$. So its variance scales by $c^2$ and those covariances by $c$. For large enough $c$, a single varying gene can dominate PC1 without changing the order of any samples.

To put genes on a common scale, we can divide each centered column by its *sample standard deviation* $\sigma_j$. That's the square root of its variance, so it's in the same units as the original measurements. For each gene with $\sigma_j>0$, set
$$
\sigma_j=\sqrt{\frac{1}{n-1}\sum_i Z_{ij}^2},
\qquad W_{ij}=\frac{Z_{ij}}{\sigma_j}.
$$
Each column of $W$ has variance one. Constant genes have $\sigma_j=0$ and must be omitted before division. Standardization makes each retained gene contribute equal marginal variance; it does not make their measurements equally reliable.

The change can be read directly from a sample distance. After standardization,
$$
\|w_i-w_k\|^2=\sum_j\frac{(X_{ij}-X_{kj})^2}{\sigma_j^2}.
$$
A difference of one standard deviation adds one to the squared distance whatever the gene's original units. Scaling changes how PCA weights genes and which directions it favors. It can bring out a coordinated pattern or amplify unreliable low-count measurements.

If you filter genes first, give a reason related to the measurements, like dropping genes with too little coverage. If you pick genes because they already separate the conditions, you've built some of that separation into the plot.

The four-sample matrix of Lesson 15 shows how much this choice can change the answer.

::: {#exm-pca-rescaling}
## Rescaling one gene of the four-sample matrix
Use the same supplied transformed values:
$$
X=\begin{pmatrix}4&7&5\\5&6&3\\7&10&3\\8&9&5\end{pmatrix},
\qquad
Z=\begin{pmatrix}-2&-1&1\\-1&-2&-1\\1&2&-1\\2&1&1\end{pmatrix}.
$$
Its covariance is
$$
S=\frac13\begin{pmatrix}10&8&0\\8&10&0\\0&0&4\end{pmatrix}.
$$
The first direction combines genes 1 and 2 equally, with variance 6 and explained fraction $3/4$. Suppose we multiply gene 3 by ten. Its variance becomes $400/3$; it now supplies PC1 and explains $400/(400+20)=20/21$ of the total. We have changed no samples or correlations, but changed which variation the objective favors.

When we standardize, each covariance gets divided by both genes' standard deviations. The result is called their *correlation*. For genes 1 and 2 we get $(8/3)/(\sqrt{10/3}\sqrt{10/3})=0.8$. Doing this for every pair gives
$$
S_W=\begin{pmatrix}1&0.8&0\\0.8&1&0\\0&0&1\end{pmatrix}.
$$
Its eigenvalues are $1.8,1,0.2$, so PC1 again combines genes 1 and 2 but now explains $1.8/3=60\%$. Multiplying gene 3 by ten before standardizing gives the same $W$, because its standard deviation also increases tenfold. Standardization removes that change of units, at the cost of replacing the original variance weighting.
:::

```{.python .execute}
#| label: code-pca-scaling-check
#| code-fold: true
#| code-summary: "Check explained fractions under three scalings"
#| output: false
import numpy as np

example_X = np.array([[4, 7, 5], [5, 6, 3], [7, 10, 3], [8, 9, 5]], dtype=float)
example_Z = example_X - example_X.mean(axis=0)
rescaled_Z = example_Z * np.array([1, 1, 10])
W = example_Z / example_Z.std(axis=0, ddof=1)
rescaled_W = rescaled_Z / rescaled_Z.std(axis=0, ddof=1)
assert np.allclose(W, rescaled_W)
assert np.allclose(W.T @ W / 3, [[1, 0.8, 0], [0.8, 1, 0], [0, 0, 1]])
for representation in (example_Z, rescaled_Z, W):
    squared_singular = np.linalg.svd(representation, compute_uv=False) ** 2
    print(np.round(squared_singular / squared_singular.sum(), 3))
```

The explained fractions shift from $(0.750,0.167,0.083)$ in the original units to $(0.952,0.043,0.005)$ after multiplying gene 3 by ten, and to $(0.600,0.333,0.067)$ after standardization.

To see what changed, take just genes 1 and 3, which are uncorrelated (@fig-pca-scaling-swing). Gene 1 has the larger variance ($10/3$ versus $4/3$), so the best-fitting line lies along it. Multiplying gene 3 by ten scales its variance by $10^2$ to $400/3$, and the line turns a full right angle. Whether we keep the original variances or give the genes equal weight depends on which differences we want to summarize.

```{.python .execute}
#| label: fig-pca-scaling-swing
#| echo: false
#| fig-width: 6
#| fig-height: 3.3
#| fig-cap: "Centered genes 1 and 3 of the four-sample matrix, each projected onto its own first principal direction (red crosses), before and after gene 3 is multiplied by ten. The same four samples (in B, s1 and s4 at the top) give a horizontal PC1 in the original units and a vertical PC1 after rescaling: the units decide which gene PCA follows."
#| fig-alt: "Left panel: points at minus2,1; minus1,minus1; 1,minus1; 2,1 projected onto the horizontal axis. Right panel: the same points with the vertical coordinate scaled to plus or minus 10, projected onto the vertical axis."
genes_1_and_3 = example_Z[:, [0, 2]]
panels = [genes_1_and_3, genes_1_and_3 * np.array([1, 10])]
labels = [["s1", "s2", "s3", "s4"], []]  # right-panel labels would sit on the axis
fig, axes = plt.subplots(1, 2)
for ax, points, point_labels in zip(axes, panels, labels):
    _, _, vt = np.linalg.svd(points)  # vt[0] is the first loading direction
    cf.pca_projection(ax, points, vt[0], point_labels)
axes[0].set(ylabel="Centered gene 3", title="Original units")
axes[1].set(ylabel="10 × centered gene 3", title="Gene 3 multiplied by 10")
for ax, label in zip(axes, ["A", "B"]):
    ax.text(-0.12, 1.04, label, transform=ax.transAxes,
            fontsize=11, fontweight="bold")
plt.show()
```

## A dominant component can be a processing batch

Suppose we took care of sequencing depth and the samples still split into two groups. Are we seeing the effect of treatment or the difference between the days we processed the samples? Let's make up a dataset where we know the answer. Each batch includes a control and a treated sample, and the values are already transformed.

| sample | batch sign $b_i$ | condition sign $\tau_i$ | gene 1 | gene 2 | gene 3 |
|---|---:|---:|---:|---:|---:|
| s1 | −1 | −1 (control) | 7 | 7 | 9 |
| s2 | −1 | +1 (treated) | 7 | 7 | 11 |
| s3 | +1 | −1 (control) | 13 | 13 | 9 |
| s4 | +1 | +1 (treated) | 13 | 13 | 11 |

We planted an additive model
$$
x_i=\mu+b_i a+\tau_i c,
\qquad \mu=(10,10,10),\quad a=(3,3,0),\quad c=(0,0,1).
$$
Here $a$ describes how batch affects each gene and $c$ does the same for treatment. Try s1. Both signs are negative, so its row is $\mu-a-c=(7,7,9)$. The two effects act on different genes, so the row vectors are perpendicular, $ac^\top=0$.

Both sign columns sum to zero, so the shifts cancel in the sample mean. That leaves $\bar x=\mu$ and $z_i=b_i a+\tau_i c$. Each row contributes a $3\times 3$ matrix to $Z^\top Z$. Multiply out one of them,
$$
z_i^\top z_i=b_i^2a^\top a+b_i\tau_i(a^\top c+c^\top a)+\tau_i^2c^\top c.
$$
Now add the four matrices. The middle terms cancel since $\sum_i b_i\tau_i=1-1-1+1=0$. The squared signs are all 1, which is where the two 4s come from.
$$
Z^\top Z=4a^\top a+4c^\top c
=\begin{pmatrix}36&36&0\\36&36&0\\0&0&4\end{pmatrix}.
$$
Try multiplying $Z^\top Z$ by the batch direction $(1,1,0)^\top/\sqrt2$. You get $36+36=72$ times that same vector, so dividing by $n-1=3$ gives variance $72/3=24$. The condition direction $(0,0,1)^\top$ has variance $4/3$.

PC1 explains $72/76=18/19\approx94.7\%$ and separates batches. PC2 explains just $1/19\approx5.3\%$ and separates conditions. If we stopped as soon as we had 90% of the variance, we'd throw away the very difference we wanted to find.

Calling `pca_summary` from the count example gives PC1 scores of $-3\sqrt{2}$ for s1 and s2 and $3\sqrt{2}$ for s3 and s4. PC2 scores are $-1$ for controls and $+1$ for treated samples. The function's sign convention determines which side of each plot these groups occupy.

```{.python .execute}
#| label: code-pca-batch
#| code-fold: true
#| code-summary: "Compute scores for the planted batch and condition effects"
#| output: false
batch_X = np.array([[7, 7, 9], [7, 7, 11], [13, 13, 9], [13, 13, 11]], dtype=float)
batch = np.array([-1, -1, 1, 1])
condition = np.array([-1, 1, -1, 1])
scores_before, loadings_before, variance_before = pca_summary(batch_X)
assert np.allclose(variance_before, [24, 4 / 3, 0])
assert np.allclose(scores_before[:, 0], 3 * np.sqrt(2) * batch)
assert np.allclose(scores_before[:, 1], condition)
np.round(scores_before[:, :2], 3)
```

The scores agree with the planted contrasts: the largest spread is technical by construction. In real data we do not know the planted effects. Plotting measured batch and condition metadata helps investigate what a component is associated with; loadings identify the genes involved, but neither association alone proves a cause [@holmeshuber2019].

## What batch adjustment assumes

We'd like to remove the difference between batches and keep the difference between conditions. Look at s1 and s2. Their mean is $(7,7,10)$, so the $-1$ and $+1$ shifts in gene 3 have canceled. In each batch we have one sample of each kind. This *balanced* design gives a batch mean of $\mu+b_i a$. Subtract that mean and add back the overall mean to get
$$
x_i^{\mathrm{adj}}=x_i-\bar x_{\mathrm{batch}(i)}+\bar x
=\mu+\tau_i c.
$$
Under this additive model the batch shift drops out. The treatment difference survives because the two conditions were equally represented in each batch.

::: {.algorithm}
**Algorithm: center known batches in the balanced example.**

**Input:** an $n\times p$ matrix $X$ with expression value $X_{ij}$ for sample $i$ and gene $j$, and the known batch label $b_i$ for row $i$.

**Output:** the adjusted rows $x_i^{\mathrm{adj}}$ and their PCA.

1. `For` each gene $j$, $\bar X_j\leftarrow\frac1n\sum_{i=1}^{n}X_{ij}$. `// mean over all samples`{.algorithm-comment}
2. `For` each distinct batch label $b$:
   a. $I_b\leftarrow\{i:b_i=b\}$. `// find rows in this batch`{.algorithm-comment}
   b. `For` each gene $j$, set $\bar X_j^{(b)}\leftarrow\frac1{|I_b|}\sum_{i\in I_b}X_{ij}$. `// mean within this batch`{.algorithm-comment}
   c. `For` each $i\in I_b$ and gene $j$, set $X_{ij}^{\mathrm{adj}}\leftarrow X_{ij}-\bar X_j^{(b)}+\bar X_j$. `// remove the batch offset`{.algorithm-comment}
3. Apply step 3 of “Compare PCA of raw counts and log-CPM” with the sole matrix $Y=X^{\mathrm{adj}}$ and $J=\{1,\ldots,p\}$. `// fit PCA after adjustment`{.algorithm-comment}
4. `Return` $X^{\mathrm{adj}}$ and its PCA scores, loadings, and component variances.
:::

```{.python .execute}
#| label: code-pca-batch-adjustment
#| code-fold: true
#| code-summary: "Subtract batch means and refit PCA"
#| output: false
adjusted_X = batch_X.copy()
grand_mean = batch_X.mean(axis=0)
for group in np.unique(batch):
    selected = batch == group
    adjusted_X[selected] = batch_X[selected] - batch_X[selected].mean(axis=0) + grand_mean
scores_after, loadings_after, variance_after = pca_summary(adjusted_X)
expected_adjusted = np.column_stack([np.full(4, 10), np.full(4, 10), 10 + condition])
assert np.allclose(adjusted_X, expected_adjusted)
assert np.allclose(scores_after[:, 0], condition)
assert np.allclose(variance_after, [4 / 3, 0, 0])
adjusted_X
```

The first two adjusted gene values are $10$ in every sample. Gene 3 is $9$ in the controls and $11$ in the treated samples, so the refitted PC1 scores are $-1$ and $+1$, respectively.

```{.python .execute}
#| label: fig-pca-batch-comparison
#| echo: false
#| fig-width: 6
#| fig-height: 2.5
#| fig-cap: "PCA before and after batch-mean adjustment of the balanced additive example, using equal data-unit scales. Blue denotes control and orange treated; circles denote batch -1 and squares batch +1 before adjustment. PCA is refitted afterward. The larger technical contrast disappears while the smaller condition contrast remains."
#| fig-alt: "Before adjustment, four samples occupy two batch-separated columns with controls below treated samples. After adjustment, controls s1 and s3 coincide at minus1 and treated s2 and s4 coincide at plus1, all with PC2 zero."
fig, axes = plt.subplots(1, 2)
condition_colors = {-1: "C0", 1: "C1"}
batch_markers = {-1: "o", 1: "s"}
for i in range(4):
    axes[0].scatter(scores_before[i, 0], scores_before[i, 1],
                    color=condition_colors[condition[i]], marker=batch_markers[batch[i]], s=30)
    axes[0].annotate(f"s{i + 1}", scores_before[i, :2],
                     xytext=(4, 5), textcoords="offset points")
for sign, label in [(-1, "control\ns1, s3"), (1, "treated\ns2, s4")]:
    axes[1].scatter(sign, 0, color=condition_colors[sign], s=30)
    axes[1].annotate(label, (sign, 0), xytext=(8 * sign, 8),
                     textcoords="offset points", ha="right" if sign < 0 else "left",
                     fontsize=9)
axes[0].set(xlabel="PC1 (94.7%)", ylabel="PC2 (5.3%)")
axes[1].set(xlabel="PC1 (100%)", ylabel="PC2 (0%)")
for ax, label in zip(axes, ["A  Before", "B  Adjusted"]):
    ax.set(xlim=(-6, 6), ylim=(-2, 2))
    ax.set_aspect("equal", adjustable="box")
    ax.text(0, 1.04, label, transform=ax.transAxes, fontsize=11, fontweight="bold")
plt.show()
```

The adjusted example has rank one, so PC2 scores are all zero and its loading direction is arbitrary. The disappearance of batch separation is expected here; in real data it does not by itself prove that biology was preserved.

## When batch and condition coincide

Suppose all controls were processed in one batch and all treated samples in another. Then $b_i=\tau_i$, and the model becomes
$$
x_i=\mu+\tau_i(a+c).
$$
In the balanced experiment, comparing control and treatment within the same batch held processing fixed. That comparison is now missing. A treated sample differs from a control in both condition and batch, so the data reveal only their combined profile $a+c$.

For example, if $a+c=(3,3,1)$, both of these explanations produce the same measurements and the same PCA plot:

| explanation | batch profile $a$ | condition profile $c$ |
|---|---|---|
| entirely technical | $(3,3,1)$ | $(0,0,0)$ |
| entirely biological | $(0,0,0)$ | $(3,3,1)$ |

::: {#thm-pca-confounding}
## Confounded effects cannot be separated from these measurements
In the model $x_i=\mu+b_i a+\tau_i c$, if $b_i=\tau_i$ for every sample, the batch and condition profiles are unidentifiable: distinct pairs $(a,c)$ give the same data.
:::

::: {.proof}
For any row vector $h$, set $a'=a+h$ and $c'=c-h$. Then
$$
\mu+b_i a'+\tau_i c'
=\mu+\tau_i(a+h+c-h)
=\mu+\tau_i(a+c)=x_i.
$$
Thus even exact measurements cannot determine the two profiles separately.
:::

Subtracting batch means in this design subtracts $\mu+\tau_i(a+c)$, leaving only the restored grand mean. It removes the entire condition-associated contrast, including any true biological contribution. Leaving the contrast untouched can retain a technical contribution. Neither choice resolves the missing comparison.

We need to make this comparison possible when we design the experiment. Include controls and treated samples in each batch, with biological replication. For less balanced designs, adjustment requires a model and enough overlap to tell the effects apart [@holmeshuber2019].

::: {.callout-note title="Key idea"}
PCA looks for the direction of greatest spread. Changing how we scale the counts can change that direction. Before adjusting for batch, try to find a treated sample and a control you can compare within a batch. If you can't find even one, what would tell you how much of the difference to subtract?
:::

## Reading a PCA result as evidence

For the T cells, PC1 accounted for about 97% of the variance and separated the naive and effector samples. In the balanced batch example, PC1 accounted for almost 95% of the variance and missed the entire treatment difference. A sharp drop in the variances can help us decide how many components to plot. It can't tell us which ones matter biologically.

Try coloring the same plot by treatment, then by batch or sequencing depth. Which of those follows the separation you see? The loadings tell you which genes contribute to it. If there are several reasonable ways to scale the data, check whether you see the same pattern each time. It's tempting to keep the one that separates the groups you expected, but then you can't use that separation as evidence [@holmeshuber2019].

## Exercises

::: {#exr-pca-composition}
Two samples have absolute RNA abundances $(10,10,10)$ and $(10,10,30)$. Suppose reads sample these proportions. Calculate the expected relative abundances. Which genes look reduced after total-count normalization even though their absolute abundance did not change? What extra measurement could distinguish a global abundance change from a depth change?
:::

::: {#exr-pca-scaling}
Reproduce the three explained-fraction vectors in the scaling example. Derive the standardized sample distance formula and explain what is gained and lost by giving every retained gene unit variance. What must happen to a constant gene?
:::

::: {#exr-pca-balanced-batch}
In the planted batch example, verify $\sum_i b_i\tau_i=0$ and derive both score vectors by multiplying $Z$ by their loading directions. Change the batch profile from $(3,3,0)$ to $(1/2,1/2,0)$. Which contrast becomes PC1? Does this change which effect is biologically meaningful?
:::

::: {#exr-pca-confounding}
Give two different pairs of batch and condition profiles that produce the same fully confounded data. Explain why overlapping batches in an adjusted PCA plot does not prove that an adjustment preserved the condition effect. Propose a design change that supplies the missing comparison.
:::

::: {#refs}
**References**
:::
