---
published: true
title: "Hidden Markov Models"
subtitle: "Lesson 10 · 2027-02-17 · Week 6"
nocite: |
  @durbin1998, @compeau2015
---

## Core question

Where do island-like regions begin and end along the DNA?

```{.python .execute}
#| label: setup
#| echo: false
import sys

sys.path.insert(0, "../style")
import matplotlib.pyplot as plt
import coursefigs as cf
cf.use_style()
```

## Observations and hidden states

We can score a window of DNA for how much it looks like a CpG island. Since many islands lie near promoters, that gives us places to look for DNA involved in controlling when a gene gets copied into RNA. But where exactly would you draw the boundaries of an island?

Try a simpler rule than the one in Lesson 9. Call a ten-base window island-like if more than half the bases are C or G. In `GCGCCATGCGTATAA`, the first ten bases have eight C's or G's. The last ten have three. What should we do with `ATGCG`, the five bases that got both labels?

Changing the width only helps so much. A narrow window picks up chance clusters of C and G. A wide one blurs the boundaries [@durbin1998; @compeau2015].

We'd like to take the same DNA string with its genomic coordinates and give each position one label, island or background. Then we can report each uninterrupted run of island labels as an interval, say bases 1,204 to 1,890. Real CpG islands typically span a few hundred to a few thousand bases [@durbin1998].

Compeau and Pevzner give a nice analogy [@compeau2015]. A dealer flips a fair coin and every so often secretly switches to a loaded one or back again. You see every flip. Can you tell which coin the dealer used? One head won't tell you much. A long run of heads might make you suspicious.

A C or G can likewise occur in either region. We'll use the neighboring letters to help decide which map of the regions is most likely, allowing for the fact that we usually stay in the same region from one base to the next.

To keep the arithmetic short, collapse the DNA alphabet into $S$ for $C$ or $G$ and $W$ for $A$ or $T$. We can still count how many C's and G's we have in total. But `GCTA` and `CGTA`, which got different scores in Lesson 9, both become `SSWW`.

::: {#def-hmm-data}
## Observed sequence and hidden path
An observed sequence is $x=x_1\ldots x_n$ over an alphabet $\Sigma$. A hidden path is $\pi=\pi_1\ldots\pi_n$ over a finite state set $Q$. State $\pi_i$ is the unobserved label associated with observation $x_i$.
:::

Our state set is $Q=\{B,I\}$: background and island-like sequence. For example, DNA `CGA` becomes the observation $x=\texttt{SSW}$. A proposed path $\pi=\texttt{IIB}$ assigns its first two bases to an island and its third to background; $\texttt{BBB}$ proposes no island. Both paths can produce the same letters. A *hidden Markov model* assigns probabilities to these competing explanations, using how often each region emits S or W and how often the region changes.

@fig-hidden-markov-model-observed-hidden keeps the recorded bases separate from the proposed region labels: converting C/G to S is a known recoding, whereas choosing between I and B is an inference.

```{.python .execute}
#| label: fig-hidden-markov-model-observed-hidden
#| echo: false
#| fig-width: 6
#| fig-height: 2.8
#| fig-cap: "Recorded DNA, its S/W recoding, and two proposed region maps at the same three positions. The red I cells mark a candidate island; those labels are an explanation of the letters, not an additional sequencing measurement."
#| fig-alt: "Four aligned rows: recorded DNA C G A, recoded observations S S W, candidate map I I B, and alternative map B B B. The first two I cells in the candidate map are red."
fig, ax = plt.subplots()
cf.sequence_tracks(
    ax,
    {"Recorded DNA": "CGA", "Recoded letters": "SSW",
     "Candidate map": "IIB", "Alternative map": "BBB"},
    highlighted_row="Candidate map", highlighted_positions=[0, 1],
)
plt.show()
```

## The B/I hidden Markov model

To compare the two paths `IIB` and `BBB` for `SSW`, we need three things. How likely are we to start in each region, how often do we switch regions, and how often does each region give us S or W?

::: {#def-hidden-markov-model}
## Hidden Markov model
A hidden Markov model (HMM) consists of initial probabilities $p_k=P(\pi_1=k)$, transition probabilities $a_{k\ell}=P(\pi_i=\ell\mid\pi_{i-1}=k)$, and emission probabilities $e_k(b)=P(x_i=b\mid\pi_i=k)$. The hidden states form a first-order Markov chain, and conditional on the entire hidden path, the observations are independent, and the distribution of $x_i$ depends only on $\pi_i$.
:::

Let's put some numbers in the model.
$$
p_B=p_I=0.5,
\qquad
A=
\begin{array}{c|cc}
 & B&I\\\hline
B&0.8&0.2\\
I&0.4&0.6
\end{array},
\qquad
E=
\begin{array}{c|cc}
 & S&W\\\hline
B&0.3&0.7\\
I&0.8&0.2
\end{array}.
$$

Think of the model as a machine that prints one letter at a time [@compeau2015]. First we pick a region using $p$. Suppose we get $I$. Row $I$ of the emission table $E$ says we'll print S with probability $0.8$ and W with probability $0.2$.

Do we stay in the island for the next letter? Look at row $I$ of the transition table $A$. We stay with probability $0.6$ or switch to background with probability $0.4$. Background is even more persistent ($a_{BB}=0.8$). Whichever state we end up in tells us which row of $E$ to use next. Every row in either table sums to one. All we get to see is the string the machine printed.

```{.python .execute}
#| label: fig-hidden-markov-model-diagram
#| echo: false
#| fig-cap: "The two-state hidden Markov model for background (B) and island (I). Transitions describe region changes; emission tables describe the observed symbol within each region."
#| fig-alt: "Two circular states labeled B and I with self-loops and arrows in both directions; beneath each state is a table of S and W emission probabilities."
#| fig-width: 5
#| fig-height: 3
transitions = {
    ("B", "B"): 0.8, ("B", "I"): 0.2,
    ("I", "B"): 0.4, ("I", "I"): 0.6,
}
emissions = {
    "B": {"S": 0.3, "W": 0.7},
    "I": {"S": 0.8, "W": 0.2},
}

fig, ax = plt.subplots()
cf.state_diagram(ax, ["B", "I"], transitions, emissions)
plt.show()
```

If emissions are independent, how can this model capture patterns between neighboring bases? It matters what we're conditioning on. If we know we're in an island, the chance of seeing S here is $0.8$ whether we just saw S or W. If we *don't* know the state, seeing S makes us suspect we're in an island. And since we tend to stay there, that changes what we'd expect to see next.

### Why observations can be dependent

We can quantify the dependence between observations using the same B/I model. The first observation is S with probability
$$
P(X_1=S)=0.5(0.3)+0.5(0.8)=0.55.
$$
Before observing anything, the second hidden state is B with probability $0.5(0.8)+0.5(0.4)=0.6$, and I with probability 0.4. Thus $P(X_2=S)=0.6(0.3)+0.4(0.8)=0.50$.

There are four possible paths for SS. For BB we start in B, emit S, stay in B and emit S again. Multiplying in that order gives $0.5(0.3)(0.8)(0.3)=0.036$. For BI, we get $0.5(0.3)(0.2)(0.8)=0.024$. They share the first two factors, so let's pull those out. Doing the same for IB and II gives
$$
\begin{aligned}
P(SS)&=0.5(0.3)[0.8(0.3)+0.2(0.8)]\\
&\quad+0.5(0.8)[0.4(0.3)+0.6(0.8)]\\
&=0.06+0.24=0.30.
\end{aligned}
$$
Independence would instead give $0.55(0.50)=0.275$. Observing the first S raises the probability of a second S to $0.30/0.55\approx0.545$. The first observation supplies evidence for I; persistence of that hidden state carries some of the evidence to the next position.

### How long does a region persist?

If we're going to use this model to find islands hundreds of bases long, we'd better check how long it tends to stay in I. For a run of three I's, we need to stay twice and then leave.

In general, let $L$ be the length of a completed run in a state with probability $r<1$ of staying there. A run of exactly $\ell$ positions requires $\ell-1$ stays followed by an exit, so
$$
P(L=\ell)=r^{\ell-1}(1-r),\qquad \ell=1,2,\ldots.
$$
For the island state, run lengths 1, 2 and 3 have probabilities $0.4$, $0.24$ and $0.144$. A run of length one is the most likely. What's the *average* length?

Think about counting the positions in a run one at a time. We always get the first position, we get a second with probability $r$, and we get a third with probability $r^2$. To reach position $j$ we need $j-1$ consecutive stays, so $P(L\ge j)=r^{j-1}$. Each position adds one to the length if we reach it and zero otherwise. Adding up their average contributions gives
$$
\mathbb E[L]=\sum_{j\ge1}P(L\ge j)
=1+r+r^2+\cdots=\frac{1}{1-r}.
$$
To check that last step, call the sum $s=1+r+r^2+\cdots$. Multiplying by $r$ gives the same sum without the first term, so $s-rs=1$. For background we get a mean length of $1/(1-0.8)=5$ symbols and for islands $1/(1-0.6)=2.5$. These short runs keep the arithmetic manageable. For regions hundreds of bases long we'd need self-transition probabilities much closer to one.

This is the *geometric duration* assumption. The exit probability stays $1-r$ even after a long run, so the model has no preferred minimum biological length. Increasing $r$ lengthens the mean but preserves that constant exit chance. A run cut off by the end of our recorded sequence may continue beyond it and is not a completed duration.

### Simulating sequences from the model

Running the machine on a computer shows what kind of data the model treats as typical. If simulated sequences look nothing like a genome, its inferences about a genome deserve suspicion.

::: {.algorithm}
**Algorithm: simulate an HMM.**

**Input:** an HMM with states $Q$ and parameters $p$, $A$, $E$, and a length $n\geq 1$.

**Output:** observations $x=x_1\ldots x_n$ and a hidden path $\pi=\pi_1\ldots\pi_n$.

1. $\pi_1\leftarrow$ a draw from $Q$ with probabilities $p_k$ for state $k$. `// draw the starting state`{.algorithm-comment}
2. `For` $i=1,\ldots,n$:
   a. $x_i\leftarrow$ a draw from the alphabet with probabilities $e_{\pi_i}(b)$ for symbol $b$. `// emit from this state`{.algorithm-comment}
   b. `If` $i<n$, $\pi_{i+1}\leftarrow$ a draw from $Q$ with probabilities $a_{\pi_i k}$ for state $k$. `// advance the hidden state`{.algorithm-comment}
3. `Return` $(x_1,\ldots,x_n)$ and $(\pi_1,\ldots,\pi_n)$. `// observations and path`{.algorithm-comment}
:::

With a mean island length of 2.5 symbols, 300 positions simulated from our parameters contain dozens of island runs, most too short to look like regions. To see the model's structure at a scale closer to a chromosome map, we also simulate a *sticky variant* that keeps $p$ and $E$ and raises both self-transitions:
$$
A_{\text{sticky}}=
\begin{array}{c|cc}
 & B&I\\\hline
B&0.98&0.02\\
I&0.05&0.95
\end{array},
$$
so the mean background and island lengths are $1/0.02=50$ and $1/0.05=20$. These are still far shorter than real islands but let several islands fit in 300 positions. Every hand calculation continues to use the original table $A$.

```{.python .execute}
#| label: code-hidden-markov-model-simulate
#| code-fold: true
#| code-summary: "simulate_hmm and the B/I model parameters"
#| output: false
import random

def simulate_hmm(
    n: int,
    initial: dict[str, float],
    transition: dict[str, dict[str, float]],
    emission: dict[str, dict[str, float]],
    rng: random.Random,
) -> tuple[str, str]:
    """Draw observations and a hidden path of length n from an HMM."""

    def draw(distribution: dict[str, float]) -> str:
        """Draw one outcome with the probabilities stored as values."""
        outcomes = list(distribution)
        weights = list(distribution.values())
        return rng.choices(outcomes, weights=weights)[0]

    state = draw(initial)
    path = [state]
    observations = [draw(emission[state])]
    for _ in range(1, n):
        # The next region depends only on the current region.
        state = draw(transition[state])
        path.append(state)
        observations.append(draw(emission[state]))
    return "".join(observations), "".join(path)


initial = {"B": 0.5, "I": 0.5}
transition = {
    "B": {"B": 0.8, "I": 0.2},
    "I": {"B": 0.4, "I": 0.6},
}
emission = {
    "B": {"S": 0.3, "W": 0.7},
    "I": {"S": 0.8, "W": 0.2},
}
sticky_transition = {
    "B": {"B": 0.98, "I": 0.02},
    "I": {"B": 0.05, "I": 0.95},
}
x_toy, path_toy = simulate_hmm(300, initial, transition, emission, random.Random(3))
x_sim, path_sim = simulate_hmm(
    300, initial, sticky_transition, emission, random.Random(6)
)

# How often does S follow S, compared with S following W?
after_S = []
after_W = []
for previous, current in zip(x_sim, x_sim[1:]):
    if previous == "S":
        after_S.append(current)
    else:
        after_W.append(current)
(
    round(x_sim.count("S") / len(x_sim), 3),
    round(after_S.count("S") / len(after_S), 3),
    round(after_W.count("S") / len(after_W), 3),
)
```

```{.python .execute}
#| label: fig-hidden-markov-model-simulated
#| echo: false
#| fig-width: 6
#| fig-height: 3
#| fig-cap: "Three hundred positions simulated from the B/I model (A) and from the sticky variant with the same emissions (B). Each black tick is an observed S; grey bars and shading mark the hidden island runs, which the simulation records but an observer would not see. S symbols crowd into islands without being confined to them, so a dense run of S is evidence for an island even though no single letter is."
#| fig-alt: "Two panels over positions 1 to 300, each with a row of vertical tick marks above a row of grey bars. In panel A the bars are many and narrow. In panel B about six wider bars sit under dense clusters of ticks, and ticks between them are sparse."
fig, axes = plt.subplots(2, 1, sharex=True)
panels = [
    ("A", "B/I model (mean island 2.5)", x_toy, path_toy),
    ("B", "Sticky variant (mean island 20)", x_sim, path_sim),
]
for ax, (letter, title, symbols, hidden) in zip(axes, panels):
    island = [i + 1 for i, state in enumerate(hidden) if state == "I"]
    # Light shading behind the ticks and a solid bar below them mark hidden islands.
    ax.bar(island, 1.35, width=1, align="center", color=cf.LIGHT, linewidth=0)
    ax.bar(island, 0.3, width=1, align="center", color=cf.RULE, linewidth=0)
    s_positions = [i + 1 for i, symbol in enumerate(symbols) if symbol == "S"]
    ax.vlines(s_positions, 0.45, 1.35, color=cf.INK, linewidth=0.6)
    ax.set(ylim=(0, 1.35))
    ax.set_yticks([0.15, 0.9], ["hidden I", "observed S"])
    ax.tick_params(axis="y", length=0)
    ax.spines["left"].set_visible(False)
    ax.set_title(f"{letter}   {title}", loc="left")
axes[1].set(xlim=(0.5, 300.5), xlabel="Position")
plt.show()
```

Look at panel B of @fig-hidden-markov-model-simulated. S ticks crowd inside the shaded islands, just as $e_I(S)=0.8$ predicts. Background still emits S with probability 0.3 and islands emit W with probability 0.2, so stray ticks show up between islands and gaps show up inside them. You spot a boundary from a shift in tick density.

Compare that with the many one- and two-position runs in panel A. The original transition table is handy for arithmetic but a poor description of regions hundreds of bases long.

Persistence also produces the dependence computed exactly above. In the sticky simulation, S makes up 45% of all symbols but 64% of the symbols that follow an S and only 30% of those that follow a W, although each symbol was drawn from its own state's emission row alone; neighboring positions usually share a hidden state.

Cover up the shading. Could you recover those intervals from the ticks alone? That's the *decoding* problem. Since we simulated the sequence, we can uncover the shading to check our answer.

## Joint probability of sequence and path

To compare the possible paths for `SSW`, let's work out the probability of getting *both* a particular string $x$ and a particular path $\pi$. For three positions we'd pick a starting state, print a letter, move, print, move and print. That's three emissions and only two transitions. In general we have $n$ emissions and $n-1$ transitions. We fixed the length $n$ ahead of time, so there's no extra probability for stopping. Multiplying the factors gives
$$
P(x,\pi)
=p_{\pi_1}e_{\pi_1}(x_1)
\prod_{i=2}^{n}
a_{\pi_{i-1}\pi_i}e_{\pi_i}(x_i).
$$ {#eq-hmm-joint}

::: {.proof}
Sketch. The machine first follows a path and then prints symbols along it, so
$$
P(x,\pi)=P(\pi)\,P(x\mid\pi).
$$
The Markov assumption makes each state depend only on the previous one, and the emission assumption makes each symbol depend only on its own state:
$$
P(\pi)=p_{\pi_1}\prod_{i=2}^{n}a_{\pi_{i-1}\pi_i},
\qquad
P(x\mid\pi)=\prod_{i=1}^{n}e_{\pi_i}(x_i).
$$
Multiplying the two products and grouping factors by position gives @eq-hmm-joint.
:::

::: {#exm-hmm-path-probability}
## Three candidate paths for SSW
For $x=\texttt{SSW}$ and $\pi=\texttt{IIB}$,
$$
P(x,\pi)=0.5(0.8)(0.6)(0.8)(0.4)(0.7)=0.05376.
$$
These factors are $p_I$, $e_I(S)$, $a_{II}$, $e_I(S)$, $a_{IB}$, and $e_B(W)$ in sequence order. The path starts in an island, stays there for the second symbol, then switches to background for W.
Two constant-state paths have probabilities
$$
P(\texttt{SSW},\texttt{BBB})
=0.5(0.3)(0.8)(0.3)(0.8)(0.7)=0.02016,
$$
$$
P(\texttt{SSW},\texttt{III})
=0.5(0.8)(0.6)(0.8)(0.6)(0.2)=0.02304.
$$
The mixed path wins among these three because it uses island emissions for the two $S$ symbols and a background emission for $W$, while paying for one switch.
:::

::: {.algorithm}
**Algorithm: score a specified HMM path.**

**Input:** HMM parameters $p$, $A$, $E$, observations $x_1,\ldots,x_n$, and a specified state path $\pi_1,\ldots,\pi_n$.

**Output:** the joint probability $P(x,\pi)$.

1. `If` $n=0$, `return` $1$ (the empty product).
2. $w\leftarrow p_{\pi_1}e_{\pi_1}(x_1)$. `// initial × first emission`{.algorithm-comment}
3. `For` $i=2,\ldots,n$, $w\leftarrow w\cdot a_{\pi_{i-1}\pi_i}\cdot e_{\pi_i}(x_i)$. `// transition × emission`{.algorithm-comment}
4. `Return` $w$. `// joint probability`{.algorithm-comment}
:::

```{.python .execute}
#| label: code-hidden-markov-model-joint
#| code-fold: true
#| code-summary: "joint_probability"
#| output: false
def joint_probability(
    observations: str,
    path: str,
    initial: dict[str, float],
    transition: dict[str, dict[str, float]],
    emission: dict[str, dict[str, float]],
) -> float:
    """Compute the joint probability of observations and a state path."""
    if len(observations) != len(path):
        raise ValueError("Observations and path must have equal length.")
    if not observations:
        return 1.0
    probability = initial[path[0]] * emission[path[0]][observations[0]]
    for i in range(1, len(observations)):
        probability *= transition[path[i - 1]][path[i]]
        probability *= emission[path[i]][observations[i]]
    return probability

# initial, transition, and emission hold the B/I parameters set above.
joint_probability("SSW", "IIB", initial, transition, emission)
```

## Summing over hidden paths

Scoring one supplied path takes only $\mathcal O(n)$ multiplications. The inference problem is that no path is supplied. With $K=|Q|$ states, every one of the $n$ positions has $K$ choices, giving $K^n$ candidate paths.

When we observe only $x$, every possible hidden path is an alternative way to produce it. These alternatives are mutually exclusive, so their joint probabilities add:
$$
P(x)=\sum_{\pi\in Q^n}P(x,\pi).
$$
For $x=\texttt{SSW}$, adding all eight joint probabilities gives $P(x)=0.1368$. The largest term comes from $\texttt{IIB}$. How much of the total does it account for? Just $0.05376/0.1368\approx39.3\%$. Even our best guess at the path is more likely to be wrong than right.

::: {.algorithm}
**Algorithm: sum over a tiny hidden-path space.**

**Input:** an HMM with an ordered state set $Q$ of size $K$, parameters $p$, $A$, $E$, and observations $x=x_1\ldots x_n$.

**Output:** $P(x)$, the joint probability of every candidate path, and one best path.

1. `For` each path $\pi\in Q^n$ (all $K^n$ choices of one state per position):
   a. $w_\pi\leftarrow P(x,\pi)$ using the algorithm for scoring a specified HMM path. `// store the joint weight`{.algorithm-comment}
2. $P(x)\leftarrow\sum_{\pi\in Q^n}w_\pi$. `// add all path weights`{.algorithm-comment}
3. $\hat\pi\leftarrow$ a path with largest $w_\pi$. Break ties by comparing paths at their first differing position and taking the one whose state comes earlier in the supplied order. `// best path`{.algorithm-comment}
4. `Return` $P(x)$, all $w_\pi$, and $\hat\pi$.
:::

```{.python .execute}
#| label: code-hidden-markov-model-enumerate
#| code-fold: true
#| code-summary: "Enumerate paths and sum their joint probabilities"
#| output: false
import itertools

# Use joint_probability and the B/I model parameters from the earlier examples.
def enumerate_paths(states: str, n: int) -> list[str]:
    """List all state paths of a specified length."""
    return ["".join(path) for path in itertools.product(states, repeat=n)]

paths = enumerate_paths("BI", 3)
probabilities = [
    joint_probability("SSW", path, initial, transition, emission)
    for path in paths
]
sum(probabilities), paths[probabilities.index(max(probabilities))]
```

The total converts path scores into probabilities after seeing SSW:
$$
P(\pi\mid\texttt{SSW})=\frac{P(\texttt{SSW},\pi)}{P(\texttt{SSW})}.
$$
The denominator is shared by every path, so the most probable joint path is also the most probable path conditional on the observations. But choosing it still discards the alternatives visible in @fig-hidden-markov-model-path-mass.

```{.python .execute}
#| label: fig-hidden-markov-model-path-mass
#| echo: false
#| fig-cap: "Probabilities of all eight hidden paths after observing SSW, sorted from largest to smallest. IIB is the best explanation, but the remaining paths together hold most of the probability."
#| fig-alt: "Eight bars labeled by length-three B/I paths; IIB is the tallest and is highlighted, with height about 0.393."
# Use paths and joint probabilities from the enumeration above.
ranked = sorted(zip(paths, probabilities), key=lambda item: item[1], reverse=True)
path_names = [path for path, probability in ranked]
path_mass = [probability / sum(probabilities) for path, probability in ranked]
fig, ax = plt.subplots()
bars = ax.bar(path_names, path_mass)
bars[0].set_color(cf.EMPHASIS)
ax.set_xlabel("Hidden path")
ax.set_ylabel("Probability given SSW")
for tick in ax.get_xticklabels():
    tick.set_fontfamily(cf.MONO)
plt.show()
```

At 20 positions the two-state model already has $2^{20}=1{,}048{,}576$ paths. At 100 positions it has about $1.27\times10^{30}$. Scoring each separately costs $\mathcal{O}(nK^n)$ operations. The obstacle is the number of explanations, rather than the cost of scoring one. Dynamic programming will let us combine paths sharing a state at the same position instead of enumerating their complete histories.

## Parameters and estimation

We chose $p$, $A$ and $E$ by hand. How would we estimate them from DNA? With labeled training sequences we can count starting states, transitions and symbols emitted in each state, then divide by the appropriate totals. Without labels, we don't know which counts to use because many paths could explain the same letters.

::: {#exm-hmm-supervised-counts}
## Estimating emissions from a labeled path
Suppose the assembled DNA fragment is `CGATC`, and an annotation marks its first two positions as island and the remaining three as background. Converting C/G to S and A/T to W gives the observations below; expanding the annotated interval into one label per base gives the path. This supplied annotation is training information, not a path inferred from these five bases:

$$
x=\texttt{SSWWS},\qquad \pi=\texttt{IIBBB}.
$$
State $I$ emits two $S$ symbols and no $W$ symbols; state $B$ emits one $S$ and two $W$ symbols. Without pseudocounts, the fitted emissions are
$$
\widehat e_I(S)=1,\quad \widehat e_I(W)=0,
\qquad
\widehat e_B(S)=1/3,\quad \widehat e_B(W)=2/3.
$$
The path contains transitions $II,IB,BB,BB$, giving $\widehat a_{II}=\widehat a_{IB}=1/2$ and $\widehat a_{BB}=1$.
:::

The exact zeros and ones reflect a tiny sample, not biological certainty, and pseudocounts keep such estimates from ruling out unobserved events. The annotation source also defines what the model learns to call an island: labels drawn by a sequence-composition rule teach that rule and by themselves say nothing about gene regulation.

The two-state S/W model represents GC enrichment and persistence. To retain the CpG transition signal as well, a state can include both the region label and the current DNA base. The eight states $B_A,B_C,B_G,B_T,I_A,I_C,I_G,I_T$ then distinguish, for example, a C-to-G transition inside an island from the same transition in background [@durbin1998]. The two-state simplification lets us study hidden paths without that additional bookkeeping.

## Exercises

::: {#exr-hmm-joint}
Compute $P(\texttt{SWS},\texttt{IBI})$ under the B/I model. Identify every initial, transition, and emission factor.
:::

::: {#exr-hmm-total}
Enumerate the four paths for observation $\texttt{SW}$, compute their joint probabilities, and verify that their sum is a valid probability.
:::

::: {#exr-hmm-duration}
Choose $a_{II}$ so that the mean island length is 200 bases. State the corresponding probability of leaving $I$ at each base.
:::

::: {#exr-hmm-normalization}
**Optional challenge.** Show that $\sum_x\sum_\pi P(x,\pi)=1$ at a fixed length $n$ by summing out the last observation and last hidden state, then repeating backward. Which row-normalization assumptions does each step use?
:::

::: {#exr-hmm-memory}
Describe an HMM state space that remembers both region ($B$ or $I$) and the previous DNA base. How many states does it have, and what dependence can it represent that the two-state model cannot?
:::

::: {#refs}
**References**
:::
