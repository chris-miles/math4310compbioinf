---
published: true
title: "Eulerian Paths, Repeats, and Assembly Errors"
subtitle: "Lesson 7 · 2027-02-08 · Week 5"
nocite: |
  @compeau2015, @pevzner2001
---

## Core question

Do a genome's short words determine its full sequence?

```{.python .execute}
#| label: setup
#| code-fold: true
import sys
sys.path.insert(0, "../style")
import matplotlib.pyplot as plt
import coursefigs as cf
cf.use_style()
```

## Eulerian paths

Suppose I give you the 3-mers from Lesson 6, `TAC` once, `ACG` twice, `CGA` once and `GAC` once. I've left out the order. Can you put them back together to get `TACGACG`? Could you get anything else?

Recall why we drew a de Bruijn graph. We don't know where the reads came from in the genome, but we do know which short words overlap. Each word gives us an edge, and we can follow one edge by another when the suffix of the first word matches the prefix of the second.

For now, suppose we have the ideal genomic multiset, one $k$-mer for each possible starting position. We have to use every edge once, including both copies of `ACG`.

This is an *Eulerian path* problem. In 1735 Euler answered a question about the seven bridges of Königsberg. Could you take a walk that crossed each bridge exactly once? He counted the bridges meeting at each landmass [@compeau2015]. We'll do much the same thing with directed edges, then use those counts to help us build a path in linear time.

Even if we find a path, a repeat might let us spell a different genome with the same words. If we guess wrong we may put genes in the wrong order. With real reads, errors and gaps in coverage can also add or remove edges. We'll see why assemblers often report shorter stretches, called *contigs*, and leave their order open.

For example, `ACGTCGACG` and `ACGACGTCG` contain exactly the same 3-mers with the same counts, so they have the same de Bruijn graph. @fig-euler-repeat-graph draws that graph twice, each time with a different loop from CG taken first, and spells the resulting genome beneath it. The two loops append TCG and ACG, and taking them in the other order swaps those letters in the genome. A route through this graph is a valid reconstruction, but the words alone cannot say which of the two genomes supplied them.

```{.python .execute}
#| label: fig-euler-repeat-graph
#| echo: false
#| fig-cap: "One graph, two genomes. Each panel highlights the loop from CG that a complete traversal takes first and, beneath it, the string the traversal spells, with the three letters appended by the highlighted loop in red. Swapping the order of the two loops swaps TCG and ACG in the spelled genome while using the same edges."
#| fig-alt: "Two copies of the same directed multigraph, each above a nine-letter string. The upper graph highlights CG to GT to TC to CG above ACGTCGACG, with letters 4 to 6 (TCG) on red; the lower highlights CG to GA to AC to CG above ACGACGTCG, with letters 4 to 6 (ACG) on red."
#| fig-width: 6
#| fig-height: 6
repeat_edges = [("AC", "CG"), ("AC", "CG"), ("CG", "GT"),
                ("GT", "TC"), ("TC", "CG"), ("CG", "GA"), ("GA", "AC")]
positions = {"AC": (0, 0), "CG": (1.6, 0), "GT": (3, .9),
             "TC": (4.2, .2), "GA": (2.5, -1.1)}
first_loops = [
    [("CG", "GT"), ("GT", "TC"), ("TC", "CG")],
    [("CG", "GA"), ("GA", "AC"), ("AC", "CG", 0)],
]
spellings = ["ACGTCGACG", "ACGACGTCG"]
titles = ["TCG loop first", "ACG loop first"]
fig, axes = plt.subplots(4, 1, gridspec_kw={"height_ratios": [3, 0.7, 3, 0.7]})
for panel in range(2):
    graph_ax, string_ax = axes[2 * panel], axes[2 * panel + 1]
    cf.digraph(graph_ax, repeat_edges, pos=positions,
               highlight_edges=first_loops[panel])
    graph_ax.set_title(titles[panel])
    # positions 4-6 of the genome (Python indices 3-5) come from the first loop
    cf.sequence_tracks(string_ax, {"spells": spellings[panel]},
                       highlighted_row="spells", highlighted_positions=[3, 4, 5],
                       show_positions=False)
plt.show()
```

Take `ACG`. Its first two letters give us the node `AC` and its last two give us `CG`. Going from `AC` to `CG` adds the G to our sequence. Since `ACG` occurs twice, we draw that edge twice.

In general $K=\operatorname{Comp}_k(x)$ lists all the length-$k$ words in $x$, counting repeats. Each word gives an edge in $D(K)$ from its first $k-1$ letters to its last $k-1$ letters. Each time we follow an edge we append one base.

::: {#def-eulerian-trail}
## Eulerian path and cycle
An *Eulerian path* uses every edge exactly once. An *Eulerian cycle* is an Eulerian path whose first and last nodes agree.
:::

Nodes may repeat; the restriction falls on edges, because they represent the $k$-mer occurrences that a reconstruction must consume.

In these terms, the previous lesson's conclusion reads: a string $x$ with $\operatorname{Comp}_k(x)=K$ determines an Eulerian path in $D(K)$, and every Eulerian path in $D(K)$ spells a string with composition $K$.

::: {.proof}
Sketch. List the genome's $k$-mers in order as $w^{(1)},\ldots,w^{(q)}$. Consecutive words overlap in $k-1$ letters,
$$
\operatorname{suffix}\bigl(w^{(j)}\bigr)=\operatorname{prefix}\bigl(w^{(j+1)}\bigr),
$$
so their edges meet head to tail and form a walk that uses each edge of $D(K)$ once. Conversely, the $j$th $k$-mer of a spelled string is the label of the $j$th edge traversed, so a walk that uses every edge once spells a string with
$$
\operatorname{Comp}_k(\text{spelled string})=\{\!\{\text{labels of all edges}\}\!\}=K.
$$
:::

This reduces exact string reconstruction to a graph traversal. We still need to know when such a traversal exists, how to find it, and whether a different traversal would spell a different string.

## Degree conditions

Suppose you're partway through the genome and you arrive at `AC`. You have to leave it on another edge. Each visit uses up one way in and one way out. Where could the counts differ? At the start we can leave without arriving first, and at the end we can arrive without leaving.

Write $d^+(v)$ for the number of edges leaving $v$ (out-degree) and $d^-(v)$ for the number entering it (in-degree). Count parallel edges separately.

::: {#thm-directed-euler-path}
## Eulerian path criterion
Take a finite directed multigraph. Ignore the arrows for a moment and leave out nodes with no edges. Suppose we can now get from any remaining node to any other. Restore the arrows. The original graph has an Eulerian path exactly when either every node is balanced, $d^+(v)=d^-(v)$, in which case every Eulerian path is a cycle; or there are two nodes $s\neq t$ with
$$
d^+(v)-d^-(v)=\begin{cases}
\phantom{-}1, & v=s \text{ (the start)},\\
-1, & v=t \text{ (the end)},\\
\phantom{-}0, & \text{every other node } v.
\end{cases}
$$
:::

::: {.proof}
Sketch. *Necessity.* Follow an Eulerian path $v_0\to v_1\to\cdots\to v_q$. Each pass through a node enters on one edge and leaves on another, and each edge is used once, so only the two ends keep an unpaired edge:
$$
d^+(v)-d^-(v)=\mathbf 1[v=v_0]-\mathbf 1[v=v_q].
$$
Here $\mathbf 1[v=v_0]$ is 1 if $v$ is the starting node and 0 otherwise. The second term does the same for the end.
If $v_0=v_q$ every node is balanced; otherwise $s=v_0$ and $t=v_q$.

*Sufficiency.* In the open-path case, add an edge $t\to s$ so that every node is balanced; cutting the finished cycle at that edge leaves a path from $s$ to $t$. Now let a walker start at a node $v$ and leave each node by any unused edge [@compeau2015]. Standing at a node $u\neq v$, the walker has entered $u$ once more than it has left, so
$$
\text{exits used at }u=\text{entries used at }u-1\le d^-(u)-1=d^+(u)-1,
$$
and an unused exit remains. The walker can get stuck only back at $v$, so it traces a closed walk $C_0$.

A closed walk uses as many entries as exits at each node, so the unused edges are balanced too. If any remain, some node $w$ of $C_0$ touches one: an undirected route from $C_0$ to an unused edge must leave the nodes of $C_0$ along an edge that $C_0$ did not use. Balance gives $w$ an unused exit. Restart the walker at $w$, send it once around $C_0$, and let it continue on unused edges until it is stuck at $w$ again. Each round yields a longer closed walk,
$$
|C_0|<|C_1|<|C_2|<\cdots\le|E|,
$$
so after finitely many rounds the closed walk uses every edge.
:::

Think about the balanced case. Every time we arrive at a new node there's an exit to go with that arrival. We can only get stuck back where we started. If we missed some edges, we can take a detour from a node we already visited and come back to it.

::: {#exm-euler-degrees}
## Degree check for `TACGACG`

| Node | $d^-$ | $d^+$ | difference |
|---|---:|---:|---:|
| `TA` | 0 | 1 | 1 |
| `AC` | 2 | 2 | 0 |
| `CG` | 2 | 1 | -1 |
| `GA` | 1 | 1 | 0 |

The path must start at `TA` and end at `CG`.
:::

### Interpreting degree differences

If the first and last $(k-1)$-mers differ, only the first has an extra exit and only the last has an extra entry. If they're the same, every node balances, just as in a circular genome.

Suppose two nodes each have an extra exit. We'd need two starts, so we can't spell a single linear genome with these edges. A missing $k$-mer, a sequencing error or a mixture of genomes could all cause trouble. The degrees alone won't tell us which.

Degrees also do not test connectivity. Two separate cycles, one on nodes $A,B$ and one on $C,D$, balance every node, yet a walk stays trapped in the cycle where it begins. The connectivity condition in @thm-directed-euler-path rules out this case.

## Constructing a path

Look back at the two loops in @fig-euler-repeat-graph. When we get back to `CG` after taking the first loop, we're at the end node but we still have a whole loop to take. Hierholzer's algorithm waits to record a node until we've used all its outgoing edges.

To keep track of where we can go back to, we use a *stack*. That's a list whose last entry is called its top. Pushing adds an entry at that end, and popping removes the top entry.

::: {.algorithm}
**Algorithm: construct an Eulerian path.**

**Input:** a directed multigraph with a nonempty list $E$ of edge occurrences.

**Output:** an Eulerian path of $|E|+1$ nodes, or a report that no such path exists.

1. `For` each node $v$, start an empty outgoing list $L(v)$ and initialize $d^+(v)\leftarrow 0$ and $d^-(v)\leftarrow 0$.
2. `For` each edge occurrence $u\to v$ in $E$:
   a. Append $v$ to $L(u)$. `// store the edge endpoint`{.algorithm-comment}
   b. $d^+(u)\leftarrow d^+(u)+1$. `// count an exit`{.algorithm-comment}
   c. $d^-(v)\leftarrow d^-(v)+1$. `// count an entry`{.algorithm-comment}
3. `If` the degree differences violate @thm-directed-euler-path, report failure and stop. `// check degree balance`{.algorithm-comment}
4. `If` one node has $d^+-d^-=1$, let that node be $v_0$. `Otherwise`, let $v_0$ be the source of the first edge in $E$. `// choose start by degree`{.algorithm-comment}
5. Start a stack containing just $v_0$ and an empty output list $P$. `// track the current walk`{.algorithm-comment}
6. `While` the stack is nonempty: `// extend or backtrack`{.algorithm-comment}
   a. $u\leftarrow$ the top node on the stack. `// read the current node`{.algorithm-comment}
   b. `If` $L(u)$ is nonempty, remove its last entry $v$ and push $v$ onto the stack. `// take one unused edge`{.algorithm-comment}
   c. `Otherwise`, pop $u$ from the stack and append it to $P$. `// backtrack from dead end`{.algorithm-comment}
7. `If` $|P|<|E|+1$, report failure and stop. `// check for unused edges`{.algorithm-comment}
8. Reverse $P$ and `return` it. `// restore traversal order`{.algorithm-comment}
:::

```{.python .execute}
#| label: code-euler-path
#| code-fold: true
#| code-summary: "Construct and spell an Eulerian path"
def eulerian_path(edges: list[tuple[str, str]]) -> list[str]:
    """Return an Eulerian node path, or raise ValueError."""
    if not edges:
        return []
    adjacency = {}
    indegree = {}
    outdegree = {}
    for source, target in edges:
        adjacency.setdefault(source, []).append(target)
        adjacency.setdefault(target, [])
        outdegree[source] = outdegree.get(source, 0) + 1
        outdegree.setdefault(target, 0)
        indegree[target] = indegree.get(target, 0) + 1
        indegree.setdefault(source, 0)

    starts = [v for v in adjacency if outdegree[v] - indegree[v] == 1]
    ends = [v for v in adjacency if indegree[v] - outdegree[v] == 1]
    bad = [v for v in adjacency if abs(outdegree[v] - indegree[v]) > 1]
    if bad or (len(starts), len(ends)) not in [(0, 0), (1, 1)]:
        raise ValueError("Degree conditions fail.")

    start = starts[0] if starts else edges[0][0]
    stack, reverse_path = [start], []
    while stack:
        node = stack[-1]
        if adjacency[node]:
            stack.append(adjacency[node].pop())
        else:
            reverse_path.append(stack.pop())
    path = reverse_path[::-1]
    if len(path) != len(edges) + 1:
        raise ValueError("Edges are disconnected.")
    return path

def spell_node_path(path: list[str]) -> str:
    """Spell a string from overlapping node labels."""
    return "" if not path else path[0] + "".join(v[-1] for v in path[1:])

edges = [("TA", "AC"), ("AC", "CG"), ("CG", "GA"),
         ("GA", "AC"), ("AC", "CG")]
path = eulerian_path(edges)
print("Eulerian path:", " → ".join(path))
print("Reconstructed sequence:", spell_node_path(path))
```

Once we have the node list, we spell the string by taking the first node's label and appending the last letter of each later label. To see why the adjacency lists give $\mathcal O(|V|+|E|)$ time and space, count the stack operations. Each edge traversal pushes one endpoint, and every entry on the stack gets popped once. We reverse the output because we finish with a node only after we've used up its outgoing edges.

### Stack order and path order

Take edges $A\to B$, $B\to A$, and $A\to C$. The degree conditions require starting at $A$ and ending at $C$. Suppose the algorithm first takes $A\to C$, reaching a dead end while two edges remain. A greedy walk that commits this order as its final answer would fail.

The stack algorithm instead postpones the final ordering:

| Action | Stack | Output so far, before reversal |
|---|---|---|
| start | A | empty |
| take $A\to C$ | A, C | empty |
| pop C | A | C |
| take $A\to B\to A$ | A, B, A | C |
| pop until empty | empty | C, A, B, A |

Reverse the output and we get $A,B,A,C$. So was it a mistake to try $A\to C$ first? We learned something useful right away. Since there's no way out of $C$, it has to come last. Popping $C$ saves that last spot while we work out how to use the other two edges.

## Repeats and ambiguity

We've found a way to use every edge. Does that tell us which genome we started with? Let's go back to `ACGTCGACG`. At $k=3$ the list of words is
$$K=\{\!\{\texttt{ACG},\texttt{ACG},\texttt{CGT},\texttt{GTC},\texttt{TCG},\texttt{CGA},\texttt{GAC}\}\!\}.$$
The node `CG` occurs three times in the genome. Between those visits lie two closed excursions: `CG → GT → TC → CG`, which appends `TCG`, and `CG → GA → AC → CG`, which appends `ACG`. The graph records both excursions but not their order. After the first edge `AC → CG`, taking the TCG excursion first spells `ACGTCGACG`, and taking the ACG excursion first spells `ACGACGTCG`, using the same edges (@fig-euler-repeat-graph).

::: {#exm-repeat-ambiguity}
## Two strings with one composition
Both `ACGTCGACG` and `ACGACGTCG` have composition $K$. Data consisting only of $K$ cannot favor either reconstruction.
:::

The swap works for any node that a complete walk visits three times. Write such a walk as
$$
P\;E_1\;E_2\;Q,
$$
Here $P$ gets us to the first visit to $v$. The two *excursions* $E_1$ and $E_2$ each start and end at $v$, and $Q$ is the rest of the walk. Either excursion brings us right back to $v$, so $P\,E_2\,E_1\,Q$ uses the same edges and still gives composition $K$. If the two orders append different letters, we have two reconstructions. In `ACGTCGACG`, the three visits to `CG` are at positions 2, 5 and 8.

Visiting a node just twice gives us only one excursion. But suppose two repeats *interleave*, so we visit $u$, then $w$, then $u$, then $w$. Write the walk as $P\,A\,B\,C\,Q$. Both $A$ and $C$ go from $u$ to $w$, and $B$ takes us back to $u$. We can swap the two trips from $u$ to $w$ to get $P\,C\,B\,A\,Q$.

Try it on `TACGACG`. We see `AC` at positions 2 and 5 and `CG` at 3 and 6. Both trips from `AC` to `CG` use a copy of `ACG`, so the swap gives us the very same string. With either kind of repeat, we need to check whether the swap actually changes what we spell.

### Existence and uniqueness

The degree theorem says whether at least one traversal exists; assembly also asks whether all traversals spell the same string. A branching node alone does not settle this, because one choice may get stuck before using every edge, or two choices may spell the same letters, as in `TACGACG`.

Once two strings produce the same $K$, every algorithm receiving only $K$ sees identical data, so no tie-breaking rule or cleverer traversal can recover which string generated it. Additional information must cross the repeat: longer k-mers, paired reads taken from the two ends of one DNA fragment with an approximately known length, which act like one long read with an unread middle, or a long read spanning both flanks [@compeau2015].

At $k=4$, the two strings in @exm-repeat-ambiguity no longer have the same composition: only the first contains `TCGA` and only the second `ACGA`, so one extra base of context separates the candidates. In general, once no $(k-1)$-mer occurs twice in an error-free genome, no nodes are glued, the de Bruijn graph is a single path, and the reconstruction is unique; a longer repeat needs a correspondingly larger $k$ [@compeau2015].

## Errors, tips, and bubbles

So far we assumed we knew exactly which words were in the genome. Suppose the sequencer reads just one base wrong, giving us `ACTTC` in place of `ACGTC`. How many of our 3-mers did we get wrong? All three! Each one includes the third base. The new edges can look just like a second version of this stretch of DNA.

::: {#def-tip-bubble}
## Tips and bubbles
A *tip* is a short dead-end path. A *bubble* consists of two distinct paths that diverge from one node and later rejoin, with no shared internal nodes.
:::

::: {#exm-euler-error-bubble}
## One substitution creates a bubble
Suppose some reads report `ACGTC` and one reports `ACTTC`. The third base differs. At $k=3$, their k-mer lists and node paths are

| Read | 3-mers | Node path |
|---|---|---|
| `ACGTC` | `ACG, CGT, GTC` | `AC → CG → GT → TC` |
| `ACTTC` | `ACT, CTT, TTC` | `AC → CT → TT → TC` |

All three words in the second read contain the changed base, so the two paths share only their ends, `AC` and `TC`: the unchanged two-base flanks are enough for them to rejoin.
:::

```{.python .execute}
#| label: fig-euler-error-bubble
#| echo: false
#| fig-cap: "The reads ACGTC and ACTTC give two paths from AC to TC at k = 3; the ACTTC route is highlighted. A bubble locates conflicting sequence evidence but does not identify its cause."
#| fig-alt: "Two directed paths from AC at the left to TC at the right. The upper path passes through CG and GT; the lower highlighted path passes through CT and TT."
#| fig-width: 6
#| fig-height: 3
first_edges = [("AC", "CG"), ("CG", "GT"), ("GT", "TC")]
alternative_edges = [("AC", "CT"), ("CT", "TT"), ("TT", "TC")]
bubble_positions = {
    "AC": (0, 0), "CG": (1, 0.65), "GT": (2, 0.65),
    "TC": (3, 0), "CT": (1, -0.65), "TT": (2, -0.65),
}
fig, ax = plt.subplots()
cf.digraph(
    ax, first_edges + alternative_edges,
    pos=bubble_positions, highlight_edges=alternative_edges,
)
plt.show()
```

Suppose twenty independently sampled reads across these flanks support `ACGTC` and only one supports `ACTTC`. If sequencing errors are rare and independent, that lopsided count favors keeping `ACGTC`. But what else could give us exactly the same bubble? The sample might contain two versions of the region, or similar repeat copies sampled at different depths.

Read counts alone can't tell those cases apart, and an assembler faces this decision at each of the many bubbles errors create. Pruning one side of a bubble formed by two slightly different repeat copies erases a real difference between them. Base quality and reads spanning more of the flanking sequence can help us decide [@compeau2015].

Bubble detection answers only the structural question of where paths disagree. Choosing a route requires assumptions about the sample and the measurement process, and when the evidence stays ambiguous, ending the contiguous sequences at the bubble avoids an unsupported join.

### What can we assemble without guessing?

We drew two edges for `ACG` when we knew it occurred twice in the genome. If we see `ACG` twice in the *reads*, we might just have sequenced the same stretch twice. So we draw one edge per distinct $k$-mer and keep the count on that edge. With uniform sampling, a word present twice in the genome should show up about twice as often [@compeau2015].

Follow a path as far as we can in both directions, requiring each internal node to have exactly one edge coming in and one going out. The sequence spelled by such a path is a *contig*, short for "contiguous." It's a stretch we can put together without guessing. If the genome continues through each internal node, there's no choice about how to join those words.

Return to the repeat graph of @fig-euler-repeat-graph. With one edge per distinct 3-mer, AC has one incoming and one outgoing edge, and only CG branches, with two edges in and two out. The non-branching paths therefore run from CG back to CG:
$$
\texttt{CG}\to\texttt{GT}\to\texttt{TC}\to\texttt{CG}\ \text{spells}\ \texttt{CGTCG},
\qquad
\texttt{CG}\to\texttt{GA}\to\texttt{AC}\to\texttt{CG}\ \text{spells}\ \texttt{CGACG}.
$$
Both candidate genomes contain both contigs, which overlap only in the repeated CG:

```text
ACGTCGACG        ACGACGTCG
 CGTCG            CGACG
    CGACG            CGTCG
```

An assembler reports these two contigs and leaves their order open, which is exactly what the 3-mers determine. In @fig-euler-error-bubble, the two outgoing neighbors of `AC` are genuinely different, so aggregating counts leaves the bubble intact, and contigs stop at its branch points. A contig ends where a route encounters branching, a coverage gap, or a chromosome end. If a separate piece of the graph is a single cycle, there's no branch to stop at, so pick any node and report a circular sequence [@compeau2015].

A contig is not necessarily a chromosome, and an assembly with fewer contigs is not automatically more accurate. Joining across an unresolved repeat can produce a longer but false sequence.

A simplified short-read workflow therefore has several distinct steps:

1. Count read-derived k-mers and remove counts poorly supported under an error model.
2. Build a de Bruijn graph with one edge per retained distinct k-mer and keep observation counts as edge attributes.
3. Simplify tips and bubbles when the evidence supports one path.
4. Emit unbranched contigs and use longer-range data to order or connect them.

The degree theorem and traversal algorithm solve the ideal composition problem exactly. The contig workflow answers a different biological question: which stretches can the measured reads support without choosing among unresolved joins?

## Exercises

::: {#exr-euler-check}
For $A\to B$, $B\to C$, $C\to A$, and $A\to C$, compute degrees and identify required endpoints.
:::

::: {#exr-euler-connectivity}
Give a balanced directed graph with no Eulerian cycle using all edges. Which theorem hypothesis fails?
:::

::: {#exr-euler-ambiguity}
Verify the two strings in @exm-repeat-ambiguity have the same 3-mer multiset. Compare their 4-mer multisets.
:::

::: {#exr-euler-error}
Change the last base of `ACGTC` to make `ACGTA`. Draw its 3-mer path together with that of `ACGTC`. Which edges survive, and why does this example produce two terminal alternatives rather than the rejoining bubble in @exm-euler-error-bubble?
:::

::: {#exr-euler-code}
Run `eulerian_path` on two disconnected cycles. Explain the final length check.
:::

::: {#refs}
**References**
:::
