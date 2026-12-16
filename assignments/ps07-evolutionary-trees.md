---
published: false
title: "Problem Set 7: Evolutionary Distances and Trees"
subtitle: "Lessons 13 and 14"
nocite: |
  @durbin1998, @compeau2015, @felsenstein1978
---

Submit a short writeup on Canvas. You may use any language, adapt the course code and use AI. Briefly [credit any help you used](../syllabus/index.html#tools-data-and-ai-use).

::: {.task-key}
[**By hand.**]{.by-hand} Show your reasoning. Try these without tools first as quiz practice.

[**Computing.**]{.computing} Show what you found and how you checked it. A graph, table or a few lines of output may be enough. You can include code in an appendix, but it’s optional.
:::

## 1. Building a tree [25 pts]{.task-points} [(By hand)]{.sr-only} {.by-hand}

Here are estimated distances between five samples, in units of 0.01 substitutions per site.

|   | A | B | C | D | E |
|---|---:|---:|---:|---:|---:|
| A | 0 | 4 | 14 | 20 | 36 |
| B | 4 | 0 | 14 | 20 | 36 |
| C | 14 | 14 | 0 | 32 | 36 |
| D | 20 | 20 | 32 | 0 | 25 |
| E | 36 | 36 | 36 | 25 | 0 |

a. Which pair does UPGMA join first? At what height?

b. Finish the tree by hand. When you combine clusters, weight their distances by the number of samples in each cluster. Label the height of each new parent.

c. Compare the distances from A and C to D in the original table and in your tree. Can the tree reproduce both? Explain.

## 2. Finding a split without a clock [20 pts]{.task-points} [(By hand)]{.sr-only} {.by-hand}

Four tips have the unrooted split $AB\mid CD$. A and B meet at one node, C and D at another. An edge of length $\beta$ joins the nodes.

a. Draw the tree. Label the four outer edges $a,b,c,d$. Write $d_{AB}+d_{CD}$ and $d_{AC}+d_{BD}$ in terms of the edge lengths, where $d_{XY}$ is the path length between X and Y.

b. Which sum is smaller when $\beta>0$? What about $d_{AD}+d_{BC}$?

c. Do the four outer edges need to have equal lengths for your argument to work?

## 3. One site, three trees [20 pts]{.task-points} [(By hand)]{.sr-only} {.by-hand}

At one position in an alignment, samples A and B have base G. Samples C and D have base T.

a. Use Fitch’s algorithm to find the minimum number of changes for each split, $AB\mid CD$, $AC\mid BD$ and $AD\mid BC$. Put the root in the middle of the internal edge.

b. Change sample B’s base to T. Does the site still favor one split? Explain.

## 4. When two long branches look alike [35 pts]{.task-points} [(Computing)]{.sr-only} {.computing}

We simulated 1,000 sites on a tree with split $AB\mid CD$. The branches leading to A and C were ten times as long as those leading to B and D. Could repeated changes on the long branches make A and C look like close relatives?

The table groups samples that share a base at one site. For example, `AB | CD` means A and B share one base, while C and D share a different base.

| Pattern | Columns | Pattern | Columns | Pattern | Columns |
|---|---:|---|---:|---|---:|
| ABCD | 343 | AB \| CD | 31 | AD \| B \| C | 14 |
| BCD \| A | 204 | AC \| BD | 44 | BC \| A \| D | 10 |
| ACD \| B | 22 | AD \| BC | 6 | BD \| A \| C | 79 |
| ABD \| C | 192 | AB \| C \| D | 9 | CD \| A \| B | 20 |
| ABC \| D | 21 | AC \| B \| D | 1 | A \| B \| C \| D | 4 |

a. Only the three patterns with two pairs of equal bases favor one split over another. Use your scores from Problem 3 to decide which split parsimony favors across the table.

b. Calculate the fraction $p$ of sites at which each pair differs. For instance, `BCD|A` contributes 204 differences to A versus B and none to B versus C. You can use a spreadsheet or the starter below. Compare the three sums from Problem 2 using these fractions as distances. Which split has the smallest sum?

<details class="code-fold"><summary>Python starter</summary>

```python
def differs(pattern, x, y):
    groups = pattern.split("|")
    return not any(x in group and y in group for group in groups)

# Each pattern contributes its count if the samples differ.
counts = {"ABCD": 343, "BCD|A": 204}  # add the remaining patterns
p_ab = sum(n for pat, n in counts.items() if differs(pat, "A", "B")) / 1000
```

</details>

c. Replace each fraction by its Jukes–Cantor distance $d=-\frac34\ln(1-4p/3)$ and repeat the comparison. Which methods recovered the simulated split? Why might a mismatch count miss some changes?

::: {.assignment-credit}
Problem 2 adapted from @durbin1998 and @compeau2015. Problem 4 adapted from @felsenstein1978.
:::

::: {#refs}
**References**
:::
