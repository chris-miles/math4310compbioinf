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

## 1. When does more data help? [10 pts]{.task-points} {#crawford-seminar}

**We won’t have class on Wednesday, January 13.** Go to Lorin Crawford’s seminar instead. He’s a world expert in machine learning and statistics for genomics, which is close to what we’ll study this semester, and he’s a very good speaker. I strongly encourage you to go, and I’ll be there too.

If you can’t make it, [watch a recording or read part of the paper](#other-options). Any of these prepares you for the questions, and I won’t take attendance.

<div class="event-card">
<p class="event-label">Seminar</p>
<p class="event-title">When more isn’t better: a lesson from rethinking scale in single-cell foundation models</p>
<p class="event-speaker">Lorin Crawford, PhD · Principal Research Manager, Microsoft Research</p>
<dl>
<div><dt>When</dt><dd><time datetime="2027-01-13T16:00-07:00">Wednesday, January 13, 4:00–5:00 PM</time><small>Reception at 3:30 PM</small></dd></div>
<div><dt>Where</dt><dd>Huntsman Cancer Institute<small>Research South, 1st Floor Auditorium</small></dd></div>
<div class="event-travel"><dt>Getting there</dt><dd>Take the free <strong>Red</strong> shuttle from the Merrill Engineering Building, near our classroom, one stop to University Hospital. Huntsman is about a 10-minute walk from there. I’d leave around 3:30 to make the 4:00 talk. Check the <a href="https://uofubus.com/routes">live shuttle tracker</a> before you go.</dd></div>
</dl>
<p class="event-links"><a href="https://healthcare.utah.edu/huntsmancancerinstitute/events/seminar-series">Seminar series page</a></p>
</div>

### What to listen for

This is a research talk, and you’ll have had one day of class. Much of the technical detail will probably go over your head, and that’s fine. You should still be able to follow the main point. What did they change, what did they measure and what happened?

A few terms will help:

- The **single-cell data** in this work record how much RNA was detected from each gene in each cell.
- A **foundation model** first learns general patterns from a very large dataset. That step is called **pre-training**. People then use the model for particular jobs, such as identifying cell types.
- **Zero-shot** means using the pre-trained model as is. **Fine-tuned** means training it further for a particular job.
- A **baseline** is a simpler method run on the same job for comparison.

### If you can’t make it {#other-options}

Pick one.

- **Watch** [an earlier version of the talk on YouTube](https://www.youtube.com/watch?v=Osdg-bjKL9o) (45 minutes). The part from about 7 to 25 minutes matters most for the questions.
- **Read** [Evaluating the role of pre-training dataset size and diversity on single-cell foundation model performance](https://pmc.ncbi.nlm.nih.gov/articles/PMC13412022/), the paper behind the talk (20–30 minutes). Focus on the abstract, Figure 2 with the section that discusses it, and the start of the discussion. Skim or skip the rest.

### Questions

Write a few sentences for each part. There isn’t one right answer, and I’m looking for a thoughtful attempt.

a. In your own words, what was the main point? Describe one result from the talk, video or paper that helped you see it.

b. You want a model that can spot cancer cells in a patient’s biopsy, but you can only afford to measure 10,000 cells. Which cells would you collect, and from whom? Explain your choices.

c. A friend says, “This model was trained on 22 million cells. That’s 10 million more than the last version, so it must be better!” What’s one question you’d ask before believing that? Use something from the talk, video or paper to explain why it matters.

## 2. Counting changes [20 pts]{.task-points} [(By hand)]{.sr-only} {.by-hand}

Compare `ACGTA` and `CGTAA`.

a. Mark the positions that disagree. What’s the Hamming distance?

b. Turn the first string into the second with two edits (insertions, deletions or substitutions). Why can’t you do it with one?

c. If the strings represent DNA, why might the Hamming distance overstate the number of mutations here?

## 3. Scoring a match [20 pts]{.task-points} [(By hand)]{.sr-only} {.by-hand}

In the background model, every ordered pair of bases has probability $1/16$. In the related model, each matching pair has probability $1/8$ and each mismatching pair has probability $1/24$. Assume independent columns.

| Candidate | Top | Bottom |
|---|---|---|
| A | ACGT | ACGA |
| B | ACGT | AGGA |

a. For each column, take the base-2 logarithm of the related probability divided by the background probability. Add the column scores to score each alignment in bits. You can leave logarithms unevaluated.

b. Suppose we score matches $+1$ and mismatches $-1$. Does the ranking change? Are the new scores still log-likelihood ratios in bits for these models?

c. Does the higher score prove the sequences are related? Explain.

## 4. What gets lost in a word count? [10 pts]{.task-points} [(By hand)]{.sr-only} {.by-hand}

List the overlapping 2-mers of `AACAA` and `ACAAA`. Could you tell the strings apart from their 2-mer counts alone? Find a 3-mer that distinguishes them.

## 5. A counting bug [20 pts]{.task-points} [(Computing)]{.sr-only} {.computing}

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

## 6. How unusual is the most frequent word? [20 pts]{.task-points} [(Computing)]{.sr-only} {.computing}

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
Problem 6 adapted from @compeau2015, Ch. 1.
:::

::: {#refs}
**References**
:::
