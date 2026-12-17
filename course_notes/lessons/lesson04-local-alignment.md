---
published: true
title: "Local Alignment"
subtitle: "Lesson 4 · 2027-01-25 · Week 3"
nocite: |
  @smith1981, @durbin1998, @compeau2015
---

## Core question

Which regions of two proteins have similar sequences?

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

## Substrings instead of whole strings

Suppose we've found a gene in a DNA assembly. What does its protein do? Reading its coding sequence in three-base groups gives us the predicted string of amino acids (also called residues), which we can compare with a protein whose function has already been studied. A *domain* is a protein region that often folds as a unit and carries a particular activity, like binding another molecule [@ebi-domains]. Spotting a shared domain can give us an activity to test, even when the regions around it differ.

Homeobox proteins, which direct body patterning in animal embryos, are a classic example. Two of them from distant species can share little beyond the homeodomain, a DNA-binding segment of roughly 60 amino acids that has barely changed over evolution [@compeau2015]. Finding a homeodomain in a new protein suggests it binds DNA to control other genes.

When we compared two copies of the same bacterial gene, we wanted to line them up from beginning to end. Here a global alignment makes us score the amino acids on either side of the homeodomain too, and the penalties can outweigh the matches in the domain (@fig-local-shared-domain).

```{.python .execute}
#| label: fig-local-shared-domain
#| echo: false
#| fig-cap: "Two hypothetical homeobox proteins, 360 and 280 residues long, share a 60-residue homeodomain (red) at different positions. A global alignment must pair them end to end (left, grey band), so it scores mostly unrelated residues and can set each domain opposite unrelated sequence; a local alignment pairs only the domains (right)."
#| fig-alt: "Two panels, each with two horizontal bars labeled protein 1 and protein 2; the upper bar has a red block near its right end and the lower bar has one near its left end. On the left, a wide grey band joins the bars along their full lengths. On the right, a narrow grey band joins only the two red blocks."
#| fig-width: 6
#| fig-height: 1.7
fig, ax = plt.subplots()
cf.shared_domain(ax, lengths=(360, 280), starts=(270, 40), width=60)
plt.show()
```

Let's do the arithmetic with short DNA strings. Take $x=\texttt{TTACGCC}$ and $y=\texttt{GGACGAA}$ with match $+1$, mismatch $-1$, and gap $-2$. Line them up and you get three matches in the middle and four mismatches, for a total of $3-4=-1$. If all we're interested in is the stretch ACG, why charge ourselves for the letters on either side? ACG/ACG on its own scores 3.

```{.python .execute}
#| label: fig-local-whole-versus-region
#| echo: false
#| fig-cap: "The toy DNA strings paired end to end (left) and restricted to their shared ACG region (right). Four flank mismatches cancel the full alignment's three match rewards; selecting the interior retains the shared-region score of 3."
#| fig-alt: "TTACGCC over GGACGAA has mismatches at the first two and last two positions. A second pair of rows contains only ACG over ACG, with three match marks."
#| fig-width: 6
#| fig-height: 1.8
fig, axes = plt.subplots(1, 2)
cf.alignment(axes[0], "TTACGCC", "GGACGAA")
cf.alignment(axes[1], "ACG", "ACG")
plt.show()
```

The input is still two strings and column scores, but the output must now say where the matching region starts and ends in each string, leaving the prefixes and suffixes outside it unused. This problem is *local alignment*; the Smith-Waterman algorithm solves it with one table that finds the endpoints along with the score.

Which letters must appear in the answer depends on the biological task:

| Input and intended comparison | Letters required | Alignment choice |
|---|---|---|
| Two complete versions of a corresponding gene | both full records | global |
| Two proteins sharing a domain | the shared regions | local |
| A read placed within a reference chromosome | the whole read, a reference interval | fitting (free reference ends) |

: Biological tasks determine alignment boundaries. {#tbl-alignment-biological-tasks}

::: {#def-local-alignment}
## Local alignment problem
**Input:** strings $x$ and $y$ and additive column scores.

**Output:** a substring of $x$, a substring of $y$, and an alignment of the two with maximum score over all such choices. The empty alignment, with score zero, is allowed.
:::

We don't know where to start or where to stop. Let's fix the end for a moment. Suppose we stop at $(5,5)$ in our example. That gives us TTACG and GGACG to work with. We could keep everything, skip the first two letters of each to get ACG and ACG, or skip different amounts in the two strings.

In general, if we stop at $(i,j)$, the parts we keep are *suffixes* of $x_1\cdots x_i$ and $y_1\cdots y_j$. Write $\operatorname{opt}(u,v)$ for the best global score of strings $u$ and $v$, with score zero when both are empty. We want
$$
H(i,j)=\max_{0\le i_0\le i,\ 0\le j_0\le j}\ \operatorname{opt}\bigl(x_{i_0+1}\cdots x_i,\ y_{j_0+1}\cdots y_j\bigr).
$$
Here $i_0$ and $j_0$ count how many letters we skip at the beginning. In our example $i_0=j_0=2$ gives us the score 3 for ACG/ACG. Choosing $i_0=i$ and $j_0=j$ skips everything and scores zero, so $H(i,j)\geq0$. The largest entry $\max_{i,j}H(i,j)$ gives us the best score over all endpoints.

There are $i+1$ choices for $i_0$ (zero through $i$) and $j+1$ for $j_0$. We could run global alignment $(i+1)(j+1)$ times for this one cell, or we can add one choice to the recurrence.

## The Smith-Waterman recurrence

In global alignment we could pair two letters or put a gap in either row. What if all three choices give us a negative score? Here we can do better by starting over with a score of zero. That's how we get to skip the TT and GG and start with ACG.

::: {#def-local-recurrence}
## Local alignment recurrence
For $i,j\geq1$, with substitution score $s$ and linear gap score $g<0$,
$$
H(i,j)=\max\begin{cases}
0,\\
H(i-1,j-1)+s(x_i,y_j),\\
H(i-1,j)+g,\\
H(i,j-1)+g,
\end{cases}
$$
with $H(i,0)=H(0,j)=0$.
:::

The global and local algorithms differ in four connected rules:

| Rule | Global | Local |
|---|---|---|
| Interior recurrence | three predecessor extensions | those extensions plus zero |
| Border | cumulative gap scores | zero |
| Answer | bottom-right cell | largest cell anywhere |
| Traceback stop | $(0,0)$ | first zero |

: Four changes from global to local alignment. {#tbl-global-local}

That zero option lets us drop the alignment built so far and start fresh after this cell. Say a prefix has score $-2$ and a later run would add 3. Keeping the prefix leaves you with 1, while restarting gives the full 3. On the grid, the zero acts as a free ride from $(0,0)$ to $(i,j)$ that skips the unused prefixes, and taking the answer at the largest cell is a second free ride from the region's end to $(n,m)$ [@compeau2015].

::: {.callout-note title="Key idea"}
The zero candidate starts a new alignment wherever every way of continuing the old one has a negative score. One table therefore maximizes over all starting points at once, and its largest entry chooses where the shared region ends.
:::

::: {.algorithm}
**Algorithm: find one optimal local alignment.**

**Input:** strings $x$ and $y$ of lengths $n$ and $m$, a substitution score $s$, and a linear gap score $g<0$.

**Output:** the best local score, a gapped alignment attaining it, and its boundary coordinates expressed as prefix lengths. The aligned regions use positions $i_0+1,\ldots,i_1$ in $x$ and $j_0+1,\ldots,j_1$ in $y$.

1. Create score and predecessor tables $H$ and $B$ with rows $0,\ldots,n$ and columns $0,\ldots,m$.
2. `For` $i=0,\ldots,n$, $H(i,0)\leftarrow 0$. `For` $j=0,\ldots,m$, $H(0,j)\leftarrow 0$. `// empty prefix scores zero`{.algorithm-comment}
3. Best endpoint $(i_1,j_1)\leftarrow (0,0)$. `// begin with empty result`{.algorithm-comment}
4. `For` $i=1,\ldots,n$, and `for` $j=1,\ldots,m$ within each row: `// fill the interior`{.algorithm-comment}
   a. Diagonal candidate $d\leftarrow H(i-1,j-1)+s(x_i,y_j)$. `// pair the final letters`{.algorithm-comment}
   b. Upward candidate $u\leftarrow H(i-1,j)+g$. `// add a gap in y`{.algorithm-comment}
   c. Leftward candidate $\ell\leftarrow H(i,j-1)+g$. `// add a gap in x`{.algorithm-comment}
   d. $H(i,j)\leftarrow\max\{0,d,u,\ell\}$. `// allow a fresh start`{.algorithm-comment}
   e. `If` $H(i,j)>0$, $B(i,j)\leftarrow$ a predecessor attaining $H(i,j)$. In ties, prefer diagonal, then up, then left. `// no pointer at zero`{.algorithm-comment}
   f. `If` $H(i,j)>H(i_1,j_1)$, $(i_1,j_1)\leftarrow(i,j)$. `// track the best endpoint`{.algorithm-comment}
5. $(i,j)\leftarrow(i_1,j_1)$. Create an empty list $C$ of alignment columns. `// start at the best cell`{.algorithm-comment}
6. `While` $H(i,j)>0$: `// stop at a zero score`{.algorithm-comment}
   a. `If` $B(i,j)=(i-1,j-1)$, append $x_i/y_j$ to $C$. `// pair the final letters`{.algorithm-comment}
   b. `Otherwise`, `if` $B(i,j)=(i-1,j)$, append $x_i/-$ to $C$. `// add a gap in y`{.algorithm-comment}
   c. `Otherwise`, append $-/y_j$ to $C$. `// add a gap in x`{.algorithm-comment}
   d. $(i,j)\leftarrow B(i,j)$. `// step to the predecessor`{.algorithm-comment}
7. $(i_0,j_0)\leftarrow(i,j)$. Reverse $C$. `Return` $H(i_1,j_1)$, the alignment in $C$, and the boundary coordinates $(i_0,j_0)$ and $(i_1,j_1)$. `// save the start boundary`{.algorithm-comment}
:::

## A shared interior region

Look at `TTACGCC` and `GGACGAA`. We'd like to pick out the ACG in the middle of both strings. Let's see where the table tells us to start and stop if a match scores $+1$, a mismatch $-1$, and a gap $-2$.

::: {#exm-local-reset}
## Discarding a poor prefix
At $H(1,1)$, T meets G:
$$
H(1,1)=\max\{0,-1,-2,-2\}=0.
$$
The next diagonal T/G mismatch is also discarded. Pairing the following A/A, C/C, and G/G gives $H(3,3)=1$, $H(4,4)=2$, and $H(5,5)=3$. Continuing through the two C/A mismatches lowers the diagonal scores to 2 and then 1. The largest score, rather than the final cell, selects the end of the core.
:::

Local alignment gives us ACG/ACG with score 3, while global alignment on TTACGCC/GGACGAA scores $-2+3-2=-1$ because the four mismatches cost us four points. The core happens to sit at positions 3 to 5 in both strings, so global alignment still pairs the right letters despite that negative score. When the shared region sits at different positions in the two records, global alignment can even pair the wrong letters.

::: {#exm-local-global-shift}
## A shared core that global alignment misplaces
Suppose the domain lies near the start of one record and near the end of the other. Removing the first two letters of $x$ and the last two of $y$ gives $x=\texttt{ACGCC}$ and $y=\texttt{GGACG}$, so the core is now $x_1x_2x_3$ and $y_3y_4y_5$. A global alignment must use every letter, and pairing the two copies of ACG then needs two gap columns on each side. Compare it with the ungapped alignment:
$$
\begin{array}{ccc}
\text{alignment} & \text{columns} & \text{score}\\[2pt]
\begin{array}{c}\texttt{--ACGCC}\\\texttt{GGACG--}\end{array} & \text{3 matches, 4 gaps} & 3-8=-5\\[10pt]
\begin{array}{c}\texttt{ACGCC}\\\texttt{GGACG}\end{array} & \text{1 match, 4 mismatches} & 1-4=-3
\end{array}
$$
The ungapped alignment is the unique global optimum. It pairs A with G and G with A, and its one match is a coincidental C/C in column 4. Local alignment pays for none of those gaps: $H$ climbs along the diagonal from $(0,2)$ to $H(3,5)=3$, and traceback selects $x_1x_2x_3=y_3y_4y_5=\texttt{ACG}$.
:::

For two homeobox proteins, global alignment can report a low score and can line up the homeodomain of one with unrelated residues of the other. Local alignment reports the shared region and its coordinates in both proteins, which is what we need to choose a region whose activity to test.

The function returns the score, the two gapped strings, and the grid coordinates $(i_0,j_0)$ where traceback stops and $(i_1,j_1)$ where it starts. The selected letters are $x_{i_0+1}\cdots x_{i_1}$ and $y_{j_0+1}\cdots y_{j_1}$, which are exactly the Python slices `x[i_0:i_1]` and `y[j_0:j_1]` because Python slices include the start index and exclude the end.

```{.python .execute}
#| label: code-local-alignment
#| code-fold: true
#| code-summary: "Find an optimal local alignment"
#| output: false
def local_alignment(x: str, y: str, match: int = 1,
                    mismatch: int = -1, gap: int = -2
                    ) -> tuple[int, str, str, tuple[int, int], tuple[int, int]]:
    """Return an optimal local score, alignment, and region boundary coordinates."""
    table = [[0] * (len(y) + 1) for _ in range(len(x) + 1)]
    pointer = [["stop"] * (len(y) + 1) for _ in range(len(x) + 1)]
    best_score, best_cell = 0, (0, 0)

    for i in range(1, len(x) + 1):
        for j in range(1, len(y) + 1):
            pair = match if x[i - 1] == y[j - 1] else mismatch
            candidates = [
                (0, "stop"),
                (table[i - 1][j - 1] + pair, "diag"),
                (table[i - 1][j] + gap, "up"),
                (table[i][j - 1] + gap, "left"),
            ]
            table[i][j], pointer[i][j] = max(candidates, key=lambda item: item[0])
            if table[i][j] > best_score:
                best_score, best_cell = table[i][j], (i, j)

    top, bottom = [], []
    i, j = best_cell
    while table[i][j] > 0:
        move = pointer[i][j]
        if move == "diag":
            top.append(x[i - 1])
            bottom.append(y[j - 1])
            i -= 1
            j -= 1
        elif move == "up":
            top.append(x[i - 1])
            bottom.append("-")
            i -= 1
        else:
            top.append("-")
            bottom.append(y[j - 1])
            j -= 1
    aligned_x = "".join(reversed(top))
    aligned_y = "".join(reversed(bottom))
    return best_score, aligned_x, aligned_y, (i, j), best_cell

x, y = "TTACGCC", "GGACGAA"
result = local_alignment(x, y)
score, aligned_x, aligned_y, start, end = result
assert aligned_x.replace("-", "") == x[start[0]:end[0]]
assert aligned_y.replace("-", "") == y[start[1]:end[1]]
result, local_alignment("ACGCC", "GGACG")
```

For TTACGCC/GGACGAA, the function returns score 3 and ACG/ACG, with boundaries $(2,2)$ and $(5,5)$. For the shifted pair of @exm-local-global-shift, the coordinates `(0, 2)` and `(3, 5)` locate the same core at the start of one string and the end of the other. The `stop` entry comes first in the Python score comparison, so a zero tie stops traceback and discards a neutral prefix. The endpoint $(i_1,j_1)$ is stored as `best_cell` and updates only when the score increases, keeping the first maximizing endpoint.


```{.python .execute}
#| label: fig-local-traceback
#| echo: false
#| fig-cap: "Computed local-alignment table for TTACGCC and GGACGAA, with the ACG traceback in red. The zero restart drops the leading mismatches, and the interior maximum excludes the trailing mismatches."
#| fig-alt: "An eight-by-eight table with zero borders. Red diagonal cells run from a zero at (2,2) through scores one, two, and three at (5,5)."
#| fig-width: 6
#| fig-height: 5.5
local_scores = [[0] * (len(y) + 1) for _ in range(len(x) + 1)]
for i in range(1, len(x) + 1):
    for j in range(1, len(y) + 1):
        pair = 1 if x[i - 1] == y[j - 1] else -1
        local_scores[i][j] = max(0, local_scores[i - 1][j - 1] + pair,
                                 local_scores[i - 1][j] - 2,
                                 local_scores[i][j - 1] - 2)
fig, ax = plt.subplots()
cf.dp_table(ax, list(x), list(y), local_scores,
            path=[(2, 2), (3, 3), (4, 4), (5, 5)])
plt.show()
```

::: {#exm-local-no-match}
## No positive region
For $x=\texttt{AAA}$ and $y=\texttt{CCC}$ with these scores, every nonzero candidate is negative. The whole table is zero, so the reported score is 0 and the optimal local alignment is empty.
:::

### Local-alignment coordinates

For TTACGCC/GGACGAA, traceback starts at $(5,5)$ and stops at $(2,2)$. Why does the answer start at letter 3? The 2 counts the letters we skipped. We keep positions 3 through 5 in each string, so $x_3x_4x_5=y_3y_4y_5=\texttt{ACG}$. In a protein comparison these positions tell us where to look for a shared domain. Several regions can tie for the best score.

::: {#exm-local-two-islands}
## Two separated matches
For AAACCCAAA and AAAGGGAAA, each AAA block scores 3. Joining the corresponding blocks crosses three $-1$ mismatches, so the full ungapped alignment also scores $3-3+3=3$. The diagonal table reaches 3, drops to zero, and reaches 3 again. Stopping at that zero returns the final block; retaining the neutral prefix would give a longer tied optimum. Our code selects the first maximum and returns the first block. A best score therefore need not specify a unique region or length.
:::

## Correctness and cost

We never told the algorithm where ACG started or stopped. The zero in the recurrence lets us start anywhere. Looking for the largest entry lets us stop anywhere.

::: {#thm-local-correctness}
## Correctness of local alignment
$H(i,j)$ is the maximum score among all alignments of suffixes of $x_1\cdots x_i$ and $y_1\cdots y_j$, including empty suffixes. Therefore the largest table entry is the best score over every pair of substrings.
:::

::: {.proof}
Check the cells in order of increasing $i+j$. Each step to a predecessor decreases that sum by one or two, so we'll have checked the predecessors by the time we need them. This is induction on $i+j$. On a boundary, any nonempty alignment consists only of negative-score gap columns, so the empty alignment attains the maximum zero.

For an interior cell, an optimal suffix alignment $\mathcal A$ ending at $(i,j)$ is either empty or ends in one of the three final columns. In the second case, removing that column, with score $c$, leaves an alignment of suffixes at the matching predecessor $(i',j')$, which must be optimal there; a better one would improve $\mathcal A$. So
$$
\operatorname{score}(\mathcal A)=0\qquad\text{or}\qquad\operatorname{score}(\mathcal A)=H(i',j')+c,
$$
and either way it is at most the maximum in @def-local-recurrence. Conversely, each candidate is attained, zero by the empty alignment and the others by appending the final column to an optimal predecessor alignment, so the two are equal.

Every pair of substrings ends at some $(i,j)$, so the largest cell is the best local score. Traceback recovers it: each pointer satisfies $H(i,j)=H(i',j')+c$, so, as in global traceback, the columns emitted from the best cell $(i_1,j_1)$ down to the first zero cell $(i_0,j_0)$ have total score
$$
H(i_1,j_1)-H(i_0,j_0)=H(i_1,j_1),
$$
even when the stop omits a tied neutral prefix.
:::

How much work did the restart save us? In a string of length $n$, we have $n$ possible ends if we start at letter 1, $n-1$ if we start at letter 2, and so on. That's $n+(n-1)+\cdots+1=n(n+1)/2$ nonempty intervals. Pairing each with every interval of the other string gives on the order of $n^2m^2$ pairs to align.

We filled just $(n+1)(m+1)$ cells with constant work per cell and traced back at most $n+m$ moves. For positive $n,m$ and constant-time arithmetic, the time and memory costs are $\mathcal O(nm)$.

:::: {.callout-note collapse="true" title="Going deeper: free ends and fitting an entire read"}

### Free-end alignment variants

Suppose we want to find a whole read somewhere in a genome. Global alignment would charge us for all the extra DNA on either side. Local alignment might give us only the middle of the read. We'd like to skip the ends of the reference for free but keep every letter of the read.

We can keep the three choices from global alignment. Where we put zeros along the borders tells us which beginnings we can skip. Where we look for the answer along the last row or column tells us which ends we can skip. We never restart in the middle.

### Fitting an entire read inside a reference

Let $x$ be the read of length $n$ and $y$ the reference of length $m$. Use the global recurrence for $Q(i,j)$ with a row for each read prefix and a column for each reference prefix. Choose
$$
Q(0,j)=0,\qquad Q(i,0)=ig,\qquad
\text{answer}=\max_{0\leq j\leq m}Q(n,j).
$$
The zero top row lets us skip a reference prefix. The penalized first column prevents skipping a read prefix for free. Taking the answer anywhere in the last row leaves the unused reference suffix uncharged but requires consuming the whole read. Traceback stops on the top row, where $i=0$; it does not stop at an arbitrary interior zero.

For read $\texttt{AC}$ and reference $\texttt{TTACGG}$, using match $+1$, mismatch $-1$, and gap $-2$, the fitting alignment scores 2 and places the read at reference positions 3 and 4. Global alignment instead must account for four additional reference letters; local alignment is allowed to omit part of the read.

These boundary choices express a biological requirement in the table. Before modifying an alignment routine, state which input letters the output must consume, then choose its initialization and endpoint to enforce that requirement.

::::

## Scoring and region length

Why did we stop at ACG instead of including the letters on either side? Those extra letters cost us points. If we usually *gained* points by including unrelated letters, we'd have trouble finding where the shared region ends.

We can check this with the average score of one background column from Lesson 2. If we draw the two letters independently with probabilities $q_a$ and $q_b$, then
$$
\mathbb E_R[s]=\sum_{a,b}q_aq_b\,s(a,b).
$$
For uniform DNA with match $+1$ and mismatch $-1$, we expect a match a quarter of the time. Weighting each score by how often we get it gives $\mathbb E_R[s]=\tfrac14(1)+\tfrac34(-1)=-\tfrac12$. So we'd expect to lose about $\ell/2$ points by including $\ell$ unrelated columns. As we saw in Lesson 2, a log-odds table gives a negative background average whenever the two models differ.

To see what this does to the recurrence, follow one diagonal of a longer simulated pair and ignore gaps. With $s_k$ the score of column $k$, the running total and the restarted score are
$$
C_k=C_{k-1}+s_k,\qquad H_k=\max\{0,\ H_{k-1}+s_k\},\qquad C_0=H_0=0.
$$
Both add the new column's score; $H_k$ then replaces a negative result by zero, as the local recurrence does along diagonal moves. In @fig-local-score-drift, columns 81 to 110 come from a shared region with 90% identity and the flanks are unrelated. The running total drifts down through the flanks, while the restarted score waits near zero, climbs through the shared region, and peaks where it ends. Chance runs of matches still raise small bumps in the flanks, so a small positive local score is weak evidence.

```{.python .execute}
#| label: code-local-score-drift
#| code-fold: true
#| code-summary: "Simulate one diagonal through unrelated and shared columns"
import numpy as np

rng = np.random.default_rng(4)
flank_length, core_length = 80, 30
# Unrelated columns match with probability 1/4; shared-region columns with 0.9.
match_probability = ([0.25] * flank_length + [0.9] * core_length
                     + [0.25] * flank_length)
column_scores = np.where(rng.random(len(match_probability)) < match_probability, 1, -1)

running_total, restarted = [], []
c_k, h_k = 0, 0
for s_k in column_scores:
    c_k = c_k + s_k
    h_k = max(0, h_k + s_k)
    running_total.append(c_k)
    restarted.append(h_k)
```

```{.python .execute}
#| label: fig-local-score-drift
#| echo: false
#| fig-cap: "Running total C_k (blue) and restarted score H_k (red) along one simulated ungapped diagonal, using match +1 and mismatch -1. Columns 81 to 110 (shaded) match with probability 0.9 and the rest with probability 1/4. Negative background expectation pulls the running total down in both flanks, while the restart holds the local score near zero until the shared region, so its maximum marks the region's end."
#| fig-alt: "Two score curves against column number from 1 to 190. A blue line falls steadily to about minus 50, rises across a shaded band from 81 to 110, and falls again to about minus 75. A red line stays near zero with small bumps, rises across the shaded band to a peak of 28 at column 110, and declines back to zero."
columns = range(1, len(column_scores) + 1)
fig, ax = plt.subplots()
ax.axvspan(flank_length + 0.5, flank_length + core_length + 0.5,
           color=cf.LIGHT, label="shared region")
ax.axhline(0, color=cf.RULE, linewidth=0.8)
ax.plot(columns, running_total, label="running total $C_k$")
ax.plot(columns, restarted, color=cf.EMPHASIS, label="restarted score $H_k$")
ax.set(xlabel="Column $k$ along the diagonal", ylabel="Score")
ax.legend(loc="lower left")
plt.show()
```

If background columns instead had positive average score, both curves would climb through the flanks, and the maximum would move toward the end of the sequence; the selected region would expand into unrelated material. A zero mismatch score does not by itself force the whole sequence into the answer, but it can make neutral columns free and produce long, poorly localized optima.

::: {.callout-warning title="Similarity is not evidence by itself"}
A repetitive stretch like ACACAC can give a high local score by chance. Database tools often ignore these *low-complexity* regions or give their matches less weight.
:::

Smith-Waterman finds the best region under its score. It does not supply a probability that the sequences are *homologous*, meaning they descended from a sequence in a common ancestor. Significance also depends on sequence lengths, composition, and how many database records were searched.

## Limitations

1. **Only the best region is returned.** Two disjoint domains require repeated searches or methods designed for multiple hits.
2. **The score controls length.** Weak mismatch or gap penalties allow unrelated columns to join nearby good regions.
3. **Quadratic time remains.** Searching a database this way means filling a whole alignment table for every record, even if most records have very little in common with our query.

## Exercises

::: {#exr-local-table}
Fill the local table for $x=\texttt{GAC}$ and $y=\texttt{TGA}$ using match $+2$, mismatch $-1$, and gap $-2$. Give the start and end coordinates of one best region.
:::

::: {#exr-local-global}
Construct two strings whose best local score is positive while their best global score is negative under match $+1$, mismatch $-1$, gap $-2$. Explain the flanks' effect.
:::

::: {#exr-local-zero}
Remove the zero candidate from @def-local-recurrence while leaving the zero borders. State which part of @thm-local-correctness fails.
:::

::: {#exr-local-tie}
Find an example with two disjoint local alignments tied for best score. What additional output should a program provide if both matter biologically?
:::

::: {#refs}
**References**
:::
