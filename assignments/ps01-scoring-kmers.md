---
published: true
title: "Problem Set 1: Comparing Sequences and Checking Results"
subtitle: "Lessons 1 and 2"
nocite: |
  @compeau2015
---

Submit a short writeup on Canvas. You may use any language, adapt the course code and use AI. Briefly [credit any help you used](../syllabus/index.html#tools-data-and-ai-use).

::: {.task-key}
[**By hand.**]{.by-hand} Show your reasoning. Try these without tools first as quiz practice.

[**Computing.**]{.computing} Show what you found and how you checked it. A graph, table or a few lines of output may be enough. You can include code in an appendix, but it’s optional.
:::

## 1. Counting changes [20 pts]{.task-points} [(By hand)]{.sr-only} {.by-hand}

Compare `ACGTA` and `CGTAA`.

a. Mark the positions that disagree. What’s the Hamming distance?

b. Turn the first string into the second with two edits (insertions, deletions or substitutions). Why can’t you do it with one?

c. If the strings represent DNA, why might the Hamming distance overstate the number of mutations here?

## 2. Scoring a match [20 pts]{.task-points} [(By hand)]{.sr-only} {.by-hand}

In the background model, every ordered pair of bases has probability $1/16$. In the related model, each matching pair has probability $1/8$ and each mismatching pair has probability $1/24$. Assume independent columns.

| Candidate | Top | Bottom |
|---|---|---|
| A | ACGT | ACGA |
| B | ACGT | AGGA |

a. For each column, take the base-2 logarithm of the related probability divided by the background probability. Add the column scores to score each alignment in bits. You can leave logarithms unevaluated.

b. Suppose we score matches $+1$ and mismatches $-1$. Does the ranking change? Are the new scores still log-likelihood ratios in bits for these models?

c. Does the higher score prove the sequences are related? Explain.

## 3. What gets lost in a word count? [10 pts]{.task-points} [(By hand)]{.sr-only} {.by-hand}

List the overlapping 2-mers of `AACAA` and `ACAAA`. Could you tell the strings apart from their 2-mer counts alone? Find a 3-mer that distinguishes them.

## 4. A counting bug [20 pts]{.task-points} [(Computing)]{.sr-only} {.computing}

This function should count every overlapping word of length $k$.

```python
def count_kmers(sequence: str, k: int) -> dict[str, int]:
    """Count overlapping length-k words; this version contains a bug."""
    if k < 1:
        raise ValueError("k must be positive.")
    counts = {}
    for start in range(len(sequence) - k):
        word = sequence[start:start + k]
        counts[word] = counts.get(word, 0) + 1
    return counts
```

a. For `AAAA` and $k=2$, what does the function return? Which starting position does it miss?

b. Fix the loop and show the counts for `AAAA`. Try your function on a different string, including the case where $k$ equals the string length.

c. A classmate checks only that the counts sum to $n-k+1$ for a string of length $n\ge k$. Give an example of a wrong answer that would pass.

## 5. How unusual is the most frequent word? [30 pts]{.task-points} [(Computing)]{.sr-only} {.computing}

Count overlapping 9-mers in the [phiX174 genome](../data/phix174-NC_001422.1.fasta). Treat the 5,386 bases as one linear string.

<details class="code-fold"><summary>Python starter · Read the file and generate one random sequence</summary>

```python
import random

def read_fasta(path: str) -> str:
    """Return the sequence of a one-record FASTA file as one string."""
    with open(path) as handle:
        return "".join(line.strip() for line in handle if not line.startswith(">"))

phix = read_fasta("data/phix174-NC_001422.1.fasta")   # path from the repository root

rng = random.Random(4310)
random_genome = "".join(rng.choice("ACGT") for _ in range(len(phix)))
```

</details>

a. How many distinct 9-mers occur? Which word occurs most often, and how often?

b. Generate 20 independent random strings of the same length with equally likely bases. Set the random seed once, before the loop. Compare their largest 9-mer counts with the one you found in phiX174.

c. A particular 9-mer has probability $1/4^9$ at each starting position. How many times do you expect it to occur in a random string of this length? Why is that a poor benchmark for the largest count?

::: {.assignment-credit}
Problem 5 adapted from @compeau2015, Ch. 1.
:::

::: {#refs}
**References**
:::
