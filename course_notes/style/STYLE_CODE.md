# MATH 4310 — Code Style

Lecture examples use Python and are **intended to be copied and adapted by students**. Assignments may be completed in R, Julia, MATLAB, or another language unless a problem has a specific restriction. Python packages and plotting helpers describe the notes' implementation, not student submission requirements. Write small, readable algorithms for undergraduates. Chris will rarely read submissions line by line; the assessed evidence is reasoning, validation, actual output, and interpretation.

## Stack
- Python ≥ 3.11.
- Core: `numpy`, `scipy`, `pandas`, `matplotlib`.
- Domain as needed: `scikit-learn`, `biopython`, `networkx`, `umap-learn`.
- Never use a library where a 20-line implementation reveals the algorithm. Use the library version only after the from-scratch version exists in the chapter.

## Style
- PEP 8, four-space indent, 88-char soft limit.
- `snake_case` functions and variables, `PascalCase` classes, `ALL_CAPS` module constants.
- Single-letter names only where they match the math ($i, j, k$ indices; $n, m$ lengths; $x, y$ sequences when consistent with chapter notation).
- Type hints on every function signature; none inside function bodies.
- One function per algorithmic idea. No clever one-liners.
- Favor explicit loops, small helper functions, and named intermediate variables over compact comprehensions or chained one-liners. Students should be able to step through copied code by hand and modify a single input without untangling a dense expression.

## Comments
Comments explain **why**, the **biological meaning**, or the **link to the math** — never restate the code. Aim for one comment per logical block, not per line. Every non-trivial function gets a one-line docstring; longer docstrings only when arguments are non-obvious.

## Pseudocode vs Python
For a procedure students should be able to trace or implement, give the inputs, output, and numbered steps in an `.algorithm` div. Use the lesson’s symbols and write assignments with a left arrow. For example, $d\leftarrow 0$ initializes a count and $d\leftarrow d+1$ increments it. Give each loop its range, indent its body, and write control words such as `For`, `If`, and `Return` in inline code so they appear in regular-weight monospace. Keep names or plain-English actions where they help students identify the data, a tie rule, or a standard operation such as drawing a sample.

Use a short inline comment when a formula is easier to trace with an action in words, such as `` `// save best endpoint`{.algorithm-comment} ``. Give even a basic update a label when it helps students connect a symbol to its meaning. For example, `// count a mismatch` tells them what the increment records. Prefer a few words without a final period. Skip steps that already say the action clearly. Include a reason only when the operation would otherwise be puzzling.

Place the executable implementation immediately below the procedure in a named disclosure. Hide illustration-only chunks with `echo: false`. When a figure also demonstrates an important calculation, expose that calculation and keep the drawing commands in a hidden chunk. Make sure the inputs used by a visible example can be found with it or in an earlier named disclosure. Calculations that apply an established method can follow the explanation in their own disclosure. Give figures, worked examples, and checks enough context to read them with the code closed. Keep a short Python expression visible when the lesson teaches that expression.

Give examples a runnable call. Include tiny inputs locally when practical and identify the earlier data or functions a longer example uses. Show a labeled result when the reader needs it. When a worked example, figure, or table already gives the same result, use `#| output: false` to suppress duplicate text output while still running the example.

## Figures from Code
Apply `figstyle.mplstyle` once at lesson top (see `STYLE_FIGURES.md`). **Never** set `figsize`, `dpi`, or other figure-size rcParams in chunk code — The site builder controls those via `site/config.json` and chunk options.

## Executable Markdown chunks
- Active lesson sources are `.md` files. Use a fenced block marked `{.python .execute}` for code the website runs, and a plain `python` fence for nonexecuting examples such as deliberate assignment bugs. The builder supports `#|` options. Earlier `.qmd` sources are available in Git history.
- Chunk labels: `code-{chapter}-{shortname}` for code, `fig-{chapter}-{shortname}` when the chunk produces a figure.
- Figure-producing chunks set `fig-cap`, `fig-alt`, and `label`.
- For optional Python set `code-fold: true` and a descriptive `code-summary` such as `Count fixed-position mismatches` or `hamming_distance(x, y)`. The renderer supplies the Python label. Omit the fold when the reader needs to inspect the expression itself.
- Keep plotting style and figure-only imports in the hidden lesson setup. Put imports used by the student examples in the first listing that needs them so the visible listings can run in order.

## Reproducibility
- Set `np.random.seed(0)` (or a chapter-specific seed) at the top of any chunk using randomness.
- Tiny illustrative inputs inline; larger inputs loaded from `data/`. Never download at render time.

## Snippets for Assignments
Mark starter chunks students will modify:
```python
# --- starter for Problem Set N, Problem M ---
def viterbi(...):
    raise NotImplementedError
```
Put incomplete starter functions and intentional bugs in nonexecuting code fences. Every executable block must run during a clean site build. Lesson code should read as a summary of the algorithm, not a test suite: gather a few checks in one chunk showing expected and actual values, and leave edge-case testing to problem sets.
