---
published: true
title: "Problem Set 3: Local Alignment, Gap Costs, and Seeds"
subtitle: "Lessons 4 and 5"
nocite: |
  @compeau2015
---

Submit a short writeup on Canvas. You may use any language, adapt the course code and use AI. Briefly [credit any help you used](../syllabus/index.html#tools-data-and-ai-use).

::: {.task-key}
[**By hand.**]{.by-hand} Show your reasoning. Try these without tools first as quiz practice.

[**Computing.**]{.computing} Show what you found and how you checked it. A graph, table or a few lines of output may be enough. You can include code in an appendix, but it’s optional.
:::

Use $+1$ for a match, $-1$ for a mismatch and $-2$ per gap column unless stated otherwise.

## 1. Where is the shared region? [20 pts]{.task-points} [(By hand)]{.sr-only} {.by-hand}

Let $x=\texttt{CCGATG}$ and $y=\texttt{GATGAA}$.

a. Fill the local alignment table. Why can a negative entry be replaced by zero?

b. Trace back the best alignment. Give its score and the first and last positions it uses in each string, numbering from 1.

c. Would the same alignment be a valid global alignment? Why?

## 2. One long gap or three short ones? [15 pts]{.task-points} [(By hand)]{.sr-only} {.by-hand}

Two alignments have the same matched letters. One has a single gap of length 3. The other has three separate gaps of length 1.

a. Compare their gap costs at 2 per missing base.

b. Repeat with the affine cost $G(\ell)=4+(\ell-1)$ for each gap of length $\ell$. Which alignment does this favor?

c. What would you need to remember about the preceding column to charge the right cost for the next gap character?

## 3. How long a seed can we count on? [20 pts]{.task-points} [(By hand)]{.sr-only} {.by-hand}

A 24-base read matches its reference except for three substitutions. An exact seed here means a run of matches at the same positions in both strings.

a. The three mismatches divide the matches into at most four runs. Why must at least one run have length 6 or more?

b. Can you guarantee a run of length 7? Justify your answer with a bound or a choice of mismatch positions.

## 4. Locating a gene [30 pts]{.task-points} [(Computing)]{.sr-only} {.computing}

Find the region in [G4](../data/g4-NC_001420.2.fasta) that best matches gene F from [phiX174](../data/phix174-NC_001422.1.fasta). Use the sequences as given, without wrapping or reversing them. Gene F occupies bases 1001–2284 of phiX174, counting from 1.

<details class="code-fold"><summary>Python starter · Read the sequences and select a G4 segment</summary>

```python
def read_fasta(path: str) -> str:
    """Return the sequence of a one-record FASTA file as one string."""
    with open(path) as handle:
        return "".join(line.strip() for line in handle if not line.startswith(">"))

phix = read_fasta("data/phix174-NC_001422.1.fasta")
g4 = read_fasta("data/g4-NC_001420.2.fasta")
gene_f = phix[1000:2284]            # 1-based positions 1001-2284

def g4_segment(d: int, flank: int = 50) -> tuple[int, str]:
    """Return the 1-based G4 position of the segment's first letter, and the segment,
    covering G4 positions d+1-flank through d+len(gene_f)+flank."""
    first = max(1, d + 1 - flank)
    last = min(len(g4), d + len(gene_f) + flank)
    return first, g4[first - 1:last]

# Letters segment[j0:j1] of a local alignment are G4 positions first + j0 through first + j1 - 1.
```

</details>

a. Use `exact_seed_hits` from Lesson 5 for $k=8,11,14,20$. For each $k$, how many hits do you find? Which offset (target start minus query start) occurs most often, and how many hits support it? Record any case with no hits. In Python, `Counter(j - i for i, j in hits)` from `collections` counts hits by offset.

b. Use the most frequent offset at $k=11$ to select a G4 segment with `g4_segment`. Use `local_alignment` from Lesson 4 on gene F and this segment. If the segment starts at base $b$ and the matched slice is `segment[j0:j1]`, the G4 bases run from $b+j_0$ through $b+j_1-1$. How close are your G4 coordinates to the annotated gene at bases 2600–3883?

c. From your results, what do you gain and what might you miss by using longer seeds?

## 5. Local alignment of unrelated sequences [15 pts]{.task-points} [(Computing)]{.sr-only} {.computing}

Use the random string example in [Problem Set 1](ps01-scoring-kmers.html) to generate two independent, uniformly random DNA strings of length 200. Align the same pair locally twice, first with a match score of $+1$ and then with $+5$. Keep the other scores fixed.

a. How much of each string does each alignment cover?

b. Compute the expected score of a single pair of unrelated bases under each rule. How does that help explain the lengths you observed?

::: {.assignment-credit}
Problem 3 adapted from @compeau2015, Ch. 9.
:::

::: {#refs}
**References**
:::
