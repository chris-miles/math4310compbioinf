---
published: false
title: "Problem Set 5: Markov Chains and CpG Scores"
subtitle: "Lessons 8 and 9"
---

Submit a short writeup on Canvas. You may use any language, adapt the course code and use AI. Briefly [credit any help you used](../syllabus/index.html#tools-data-and-ai-use).

::: {.task-key}
[**By hand.**]{.by-hand} Show your reasoning. Try these without tools first as quiz practice.

[**Computing.**]{.computing} Show what you found and how you checked it. A graph, table or a few lines of output may be enough. You can include code in an appendix, but it’s optional.
:::

## 1. Which denominator? [20 pts]{.task-points} [(By hand)]{.sr-only} {.by-hand}

The training sequence is `ACACCG`. Use adjacent pairs and no pseudocounts.

a. Estimate the transition probabilities from C to each of A, C, G and T. Why do you divide by the number of departures from C?

b. A classmate divides every pair count by the total number of pairs in the sequence. What does the C row sum to now?

c. If the first base is uniform, what total probability does your classmate’s model assign to all 16 two-base strings? What should the total be?

## 2. Does the previous base help? [30 pts]{.task-points} [(Computing)]{.sr-only} {.computing}

Use the first 2,693 bases of [phiX174](../data/phix174-NC_001422.1.fasta) for training and the remaining 2,693 for testing. Treat the halves as separate linear sequences.

Use the `read_fasta` helper from [Problem Set 1](ps01-scoring-kmers.html). Pass the estimates below to `markov_log_likelihood` from Lesson 8. We add one to every count so that an unseen pair never gets probability zero.

<details class="code-fold"><summary>Python starter</summary>

```python
from collections import Counter

def fit_models(train):
    bases = "ACGT"
    pairs = Counter(zip(train, train[1:]))
    q = {b: (train.count(b) + 1) / (len(train) + 4) for b in bases}
    chain = {}
    for a in bases:
        total = sum(pairs[a, b] for b in bases)
        chain[a] = {b: (pairs[a, b] + 1) / (total + 4) for b in bases}
    independent = {a: q for a in bases}
    return q, independent, chain
```

</details>

a. Both models start with the same base frequencies `q`. Why does using `q` for every row make the bases independent? Compare the fitted probability of G after C with the overall probability of G.

b. For each model, compute the log-likelihood in bits per base on both halves. The Lesson 8 function returns a natural logarithm. Divide by $n\ln 2$ for a sequence of length $n$. Which model predicts the held-out sequence better?

c. Convert the held-out difference per base to a likelihood ratio for the whole test sequence. How can a small difference per base matter?

## 3. From a score to a probability [25 pts]{.task-points} [(By hand)]{.sr-only} {.by-hand}

A window of DNA scores 3 bits in favor of the island model over the background model.

a. What likelihood ratio does that represent? Recall that a score in bits is the base-2 logarithm of the likelihood ratio.

b. Two researchers assign the window island probabilities of about 89% and 7.5%. One started with equal prior odds and the other with a 1% prior probability of an island. Show how each got their answer.

c. With the 1% prior and equal costs for the two types of error, how many bits do you need to favor the island model?

## 4. Reading a threshold table [25 pts]{.task-points} [(By hand)]{.sr-only} {.by-hand}

A simulation gives 33 island windows and 113 background windows. Call a window an island if its score exceeds $c$. The table counts true positives, false negatives, false positives and true negatives.

| Threshold $c$ | TP | FN | FP | TN |
|---:|---:|---:|---:|---:|
| −2 | 31 | 2 | 21 | 92 |
| 0 | 27 | 6 | 10 | 103 |
| 2 | 27 | 6 | 2 | 111 |
| 4 | 23 | 10 | 0 | 113 |

a. At $c=0$, compute sensitivity and specificity.

b. A classmate says, “About 91% of the windows we called islands really were islands.” Do you agree? Which denominator did you use?

c. Which of the four thresholds makes the fewest errors? Would you choose the same threshold if missing an island cost five times as much as a false alarm?

::: {.assignment-credit}
Problem 1 adapted from @durbin1998.
:::

::: {#refs}
**References**
:::
