---
published: true
title: "Problem Set 2: Global Alignment"
subtitle: "Lesson 3"
nocite: |
  @compeau2015
---

Submit a short writeup on Canvas. You may use any language, adapt the course code and use AI. Briefly [credit any help you used](../syllabus/index.html#tools-data-and-ai-use).

::: {.task-key}
[**By hand.**]{.by-hand} Show your reasoning. Try these without tools first as quiz practice.

[**Computing.**]{.computing} Show what you found and how you checked it. A graph, table or a few lines of output may be enough. You can include code in an appendix, but it’s optional.
:::

Unless stated otherwise, score a match $+1$, a mismatch $-1$ and a gap column $g=-2$.

## 1. A tie in the table [25 pts]{.task-points} [(By hand)]{.sr-only} {.by-hand}

Align `GAAT` and `GAT` globally.

a. Fill the score table, including the boundary row and column.

b. Trace back every optimal alignment. Where do you have a choice?

c. Can the score tell you which A to leave unpaired? Explain.

## 2. Can we just take the best next step? [15 pts]{.task-points} [(By hand)]{.sr-only} {.by-hand}

Starting at the left, choose the next column with the highest immediate score. Break ties in favor of pairing letters. Finish with gaps if one string runs out.

a. Try this rule on `ACGT` and `AGT`. Give its score and a better alignment.

b. True or false? The rule always works when the strings have the same length. Try `ACGT` and `CGTA` and explain your answer.

## 3. Changing the substitution scores [25 pts]{.task-points} [(Computing)]{.sr-only} {.computing}

Transitions (A↔G, C↔T) are more common than transversions in many genomes. Use the scores
$$
s(a,b)=\begin{cases}+2 & a=b,\\ -1 & \text{transition},\\ -2 & \text{transversion},\end{cases}
\qquad g=-3 .
$$

In `global_score` from Lesson 3, replace the line that sets `pair` with a call to a function `s(a, b)` that implements these scores. A transversion is any mismatch that isn’t a transition. Remember to pass $-3$ as the gap score. Use the helper below as `traceback(table, x, y, s, -3)`.

<details class="code-fold"><summary>Python starter · Trace back an alignment</summary>

```python
def traceback(table, x, y, s, gap):
    """Recover one optimal global alignment from a filled score table."""
    i, j, top, bottom = len(x), len(y), [], []
    while i > 0 or j > 0:
        if i > 0 and j > 0 and table[i][j] == table[i - 1][j - 1] + s(x[i - 1], y[j - 1]):
            top.append(x[i - 1]); bottom.append(y[j - 1]); i -= 1; j -= 1
        elif i > 0 and table[i][j] == table[i - 1][j] + gap:
            top.append(x[i - 1]); bottom.append("-"); i -= 1
        else:
            top.append("-"); bottom.append(y[j - 1]); j -= 1
    return "".join(reversed(top)), "".join(reversed(bottom))
```

</details>

a. Find one optimal alignment and its score for each pair.

- $x=\texttt{GAAT}$, $y=\texttt{GAT}$;
- $x$ empty, $y=\texttt{ACG}$;
- $x=\texttt{ACGTTGCA}$, $y=\texttt{ATGTCA}$.

b. Check one result without using the score table. If the printed alignment adds up to the reported score, have you established that it’s optimal? Explain.

## 4. When does a gap pay off? [15 pts]{.task-points} [(By hand)]{.sr-only} {.by-hand}

Return to $+1$ for a match and $-1$ for a mismatch. Compare these alignments of the same two strings.

```
CTAGGT      CTAGG-T
CTGGAT      CT-GGAT
```

a. Write each score as a function of $g$. Which alignment scores higher at $g=-1$? At $g=-2$?

b. Where do they tie? What different changes do the two alignments suggest?

## 5. Comparing two copies of gene D [20 pts]{.task-points} [(Computing)]{.sr-only} {.computing}

Gene D encodes a protein involved in capsid assembly. Use `read_fasta` from [Problem Set 1](ps01-scoring-kmers.html) to load [phiX174](../data/phix174-NC_001422.1.fasta) and [G4](../data/g4-NC_001420.2.fasta). The annotated gene sequences are `phix[389:848]` and `g4[1975:2434]` in Python. Each has 459 bases.

<details class="code-fold"><summary>Python helper · Count matches, mismatches and gaps</summary>

```python
PURINES = set("AG")

def summarize_alignment(top: str, bottom: str) -> dict:
    """Count matches, mismatch types, and gaps in two aligned rows."""
    summary = {"matches": 0, "transitions": 0, "transversions": 0, "gaps": []}
    for column, (a, b) in enumerate(zip(top, bottom), start=1):
        if a == "-" or b == "-":
            summary["gaps"].append((column, "top" if a == "-" else "bottom"))
        elif a == b:
            summary["matches"] += 1
        elif (a in PURINES) == (b in PURINES):
            summary["transitions"] += 1
        else:
            summary["transversions"] += 1
    return summary
```

</details>

a. Use `global_alignment` from Lesson 3 to align the genes globally with match $+1$, mismatch $-1$ and $g=-2,-3,-4$. Compare the scores and numbers of gap columns with the ungapped alignment.

b. Why must the two rows have the same number of gap characters? The sequence is read in groups of three bases called codons. Between two single-base gaps in opposite rows, do the codon boundaries line up?

::: {.assignment-credit}
Problem 2 adapted from @compeau2015, Ch. 5.
:::

::: {#refs}
**References**
:::
