---
published: false
title: "Problem Set 6: Hidden Regions, Decoding, and Uncertainty"
subtitle: "Lessons 10–12"
nocite: |
  @durbin1998, @mit6047
---

Submit a short writeup on Canvas. You may use any language, adapt the course code and use AI. Briefly [credit any help you used](../syllabus/index.html#tools-data-and-ai-use).

::: {.task-key}
[**By hand.**]{.by-hand} Show your reasoning. Try these without tools first as quiz practice.

[**Computing.**]{.computing} Show what you found and how you checked it. A graph, table or a few lines of output may be enough. You can include code in an appendix, but it’s optional.
:::

For Problems 1–3, use the model from Lessons 10–12. The hidden state is background ($B$) or island-like ($I$). We observe $S$ for C or G and $W$ for A or T.

$$
p_B=p_I=0.5,
\qquad
A=\begin{array}{c|cc}
 & B&I\\\hline
B&0.8&0.2\\
I&0.4&0.6
\end{array},
\qquad
E=\begin{array}{c|cc}
 & S&W\\\hline
B&0.3&0.7\\
I&0.8&0.2
\end{array}.
$$

Read each row of $A$ from the current state to the next state. Each row of $E$ gives the probabilities of the two observations in that state.

## 1. Two observations [20 pts]{.task-points} [(By hand)]{.sr-only} {.by-hand}

You observe `SW`.

a. List the four possible hidden paths. For instance, the path $BI$ starts in $B$, emits $S$, moves to $I$ and emits $W$. For each path, multiply the initial, emission and transition probabilities to find the probability of that path **and** `SW`.

b. Which path would Viterbi choose? What’s the probability of observing `SW` regardless of the path?

c. Given `SW`, what’s the probability that the first state was $I$?

## 2. An extra base [25 pts]{.task-points} [(By hand)]{.sr-only} {.by-hand}

The fragment `ACGT` becomes `WSSW`.

a. Fill in the Viterbi table for `WSSW` using ordinary probabilities. Mark which state each winning entry came from and trace back the best path.

b. Insert a C before the final T to get `ACGCT`. Which columns can you reuse? Finish the table for `WSSSW`.

c. How did one more $S$ affect the labels of the two original $S$ positions?

## 3. A program that passes its tests [35 pts]{.task-points} [(Computing)]{.sr-only} {.computing}

A classmate’s version of `forward_backward` passes two checks. The posterior probabilities at each position sum to one, and every cut through the forward and backward tables gives the same observation probability. Is that enough?

<details class="code-fold"><summary>Python · Classmate’s version to test</summary>

```python
def forward_backward(observations, states, initial, transition, emission):
    """Return forward and backward tables and P(x); this version has a defect."""
    forward = [{k: initial[k] * emission[k][observations[0]] for k in states}]
    for symbol in observations[1:]:
        column = {}
        for current in states:
            total = 0.0
            for previous in states:
                total += forward[-1][previous] * transition[current][previous]
            column[current] = emission[current][symbol] * total
        forward.append(column)

    backward = [{k: 1.0 for k in states} for _ in observations]
    for i in range(len(observations) - 2, -1, -1):
        for current in states:
            total = 0.0
            for following in states:
                total += (transition[following][current]
                          * emission[following][observations[i + 1]]
                          * backward[i + 1][following])
            backward[i][current] = total
    probability = sum(forward[-1].values())
    if probability == 0:
        raise ValueError("Impossible observations or numerical underflow.")
    return forward, backward, probability
```

</details>

a. Run the supplied function on `SW` with the parameters above. It returns the forward table, backward table and observation probability. Compare the last value with Problem 1.

b. Look at how the function reads the transition matrix in both loops. What’s wrong? Fix it and check your answer on a second short sequence. You can use the parameter dictionaries from Lesson 12.

c. Why would testing a single observed letter miss this bug?

## 4. Can the most likely labels form an impossible path? [20 pts]{.task-points} [(By hand)]{.sr-only} {.by-hand}

A different model has three states, A, B and C. Given two observations, only these paths have positive posterior probability.

| Path | Probability |
|:--|--:|
| A → C | 0.40 |
| B → B | 0.35 |
| C → B | 0.25 |

a. Which complete path is most likely?

b. Add up the probabilities for each state at the first position, then at the second. What happens if you choose the most likely state at each position separately?

c. If you need a path the model allows, which decoding rule would you use? Why?

::: {.assignment-credit}
Problem 4 adapted from @durbin1998 and @mit6047.
:::

::: {#refs}
**References**
:::
