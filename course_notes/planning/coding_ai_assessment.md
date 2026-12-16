# Coding and AI Assessment Model

## Writing a problem set

Follow [Problem Set 1](../../assignments/ps01-scoring-kmers.md) for the opening, problem headings and source notes. Put lesson coverage in the subtitle. Keep time estimates in planning documents.

- Give submission instructions once at the top. For hand questions, ask for the answer and reasoning. For computing, students choose how to show and check their results. A graph, table or small output can be enough. Code is optional in an appendix.
- Use the pencil for hand calculations and conceptual questions, and the code symbol for tasks that need a computer. Keep the text key and accessible heading labels. Use the course’s existing code or supply a short starter in a disclosure.
- Start with familiar notation and a manageable example. Define the biological terms students need, state the inputs and ask a direct question. Avoid a second checklist under the problem. Give students the data or a candidate answer when finding it would overwhelm the main idea.
- Keep problem-specific attributions in the small source note just above References. Preserve the source and chapter when adapting a question. Cite only material actually used.
- Grade the reasoning, accuracy, interpretation and quality of the check where relevant. Give credit for diagnosing an incorrect result. Never require extra verification for a hand answer as a matter of routine.

## Computing

Students may adapt the course code or use another language. Give them file loading, plotting and other setup when the question is about interpreting the output. A useful problem often asks for one small change, a prediction or a comparison with a simple baseline.

For later sets, supply the SVD routine and ask students to reason about centering or projections. Keep a permutation calculation or multiple-testing table small enough to check by hand. For clustering, vary one distance choice and compare group membership. For dynamics, use a solver or supplied trajectories and ask what a steady state or fluctuation means.

## AI Use Policy for Assignments

Allowed:

- Asking AI to explain a bug.
- Asking AI to draft helper code.
- Asking AI to suggest tests.
- Asking AI to translate pseudocode into a first draft, if disclosed and verified.
- Using AI to improve comments or README clarity, if the technical claims remain yours.

Not acceptable:

- Submitting AI-generated code you cannot explain.
- Submitting AI-generated proofs or derivations as your own reasoning.
- Using an AI tool to bypass the core algorithmic task.
- Claiming code is correct because an AI tool said so.
- Omitting AI/tool use that materially affected the submission.

Boundary examples:

- Acceptable: "I used ChatGPT to help debug my traceback loop. I verified it on the hand example from the assignment and added a tie-case test."
- Not acceptable: "ChatGPT wrote my Viterbi implementation and I submitted it because it ran without errors."

## Quiz connection

Because AI use is allowed outside class, quizzes should check individual understanding without tools.

Quiz questions should ask students to:

- Fill a small DP table.
- Complete a recurrence.
- Find a bug in pseudocode.
- Interpret a tiny output table.
- Explain a boundary condition.
- Compute one step of Viterbi, forward, UPGMA, or Fitch within the scheduled quiz coverage. Later quizzes can use a projection, a permutation comparison or a small BH table.

This keeps the course honest: students can use modern tools on homework, but still need enough fluency to verify output independently.

