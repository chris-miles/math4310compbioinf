---
published: false
title: "Problem Set 4: Assembling a Genome from Short Words"
subtitle: "Lessons 6 and 7"
---

Submit a short writeup on Canvas. You may use any language, adapt the course code and use AI. Briefly [credit any help you used](../syllabus/index.html#tools-data-and-ai-use).

::: {.task-key}
[**By hand.**]{.by-hand} Show your reasoning. Try these without tools first as quiz practice.

[**Computing.**]{.computing} Show what you found and how you checked it. A graph, table or a few lines of output may be enough. You can include code in an appendix, but it’s optional.
:::

## 1. Draw the graph and spell the sequence [25 pts]{.task-points} [(By hand)]{.sr-only} {.by-hand}

Here are all the overlapping 3-mers of a short linear sequence, in alphabetical order.

`ACG  ACT  CAC  CAC  CCA  CGC  CTA  GCC  TAA`

a. Draw the de Bruijn graph. How many edges should you have? Keep both copies of `CAC`.

b. Use the in- and out-degrees to find the start and end of an Eulerian path. Spell the sequence.

c. At `AC`, what goes wrong if you take the edge labeled `ACT` first?

## 2. Same words, different sequences [20 pts]{.task-points} [(By hand)]{.sr-only} {.by-hand}

Consider `AAACAA` and `AACAAA`.

a. Compare their 3-mer counts. Which node of the graph lets you take the edges in a different order?

b. Find a 4-mer that distinguishes the sequences.

c. True or false? If two strings have identical 3-mer counts, their 2-mer counts must also agree. Try `ACAC` and `CACA` before deciding.

## 3. Does reconstruction recover the original? [30 pts]{.task-points} [(Computing)]{.sr-only} {.computing}

Use the [phiX174 reference](../data/phix174-NC_001422.1.fasta) as a linear string. Ignore words that cross the ends. You can use `read_fasta` from [Problem Set 1](ps01-scoring-kmers.html) and this example to get started.

<details class="code-fold"><summary>Python starter</summary>

```python
from collections import Counter

def words_and_edges(sequence, k):
    words = [sequence[i:i+k] for i in range(len(sequence)-k+1)]
    edges = [(word[:-1], word[1:]) for word in words]
    return Counter(words), edges
```

</details>

a. For $k=10,11,12,13,14$, how many distinct $k$-mers occur more than once?

b. For $k=13$ and $14$, build the de Bruijn edges in genome order and reconstruct a sequence with `eulerian_path` and `spell_node_path` from Lesson 7.

c. Compare each reconstruction with the reference. Could a different sequence still be a correct answer? Use the word counts to decide.

## 4. Which words should we discard? [25 pts]{.task-points} [(By hand)]{.sr-only} {.by-hand}

We counted 21-mers in simulated reads from phiX174. Because we know the original sequence, we can tell which words actually belong there. Two of its 5,366 distinct 21-mers never appear in the reads.

| Count in reads | Distinct 21-mers | Of these, in the reference |
|---|---:|---:|
| 1 | 12,245 | 9 |
| 2 | 247 | 7 |
| 3–5 | 13 | 13 |
| 6–10 | 77 | 77 |
| 11–15 | 338 | 338 |
| 16–20 | 1,676 | 1,676 |
| 21–25 | 2,106 | 2,106 |
| 26–30 | 986 | 986 |
| 31–37 | 152 | 152 |
| Total | 17,840 | 5,364 |

a. Why might an assembler discard words seen only once? How many genuine words would that remove?

b. Suppose you keep only words seen at least $t$ times. For $t=2$ and $t=3$, how many genuine words are missing from the final set, including the two never observed? How many erroneous words remain?

c. Which threshold would you choose? Explain the tradeoff.

::: {.assignment-credit}
Problems 2 and 4 adapted from @compeau2015.
:::

::: {#refs}
**References**
:::
