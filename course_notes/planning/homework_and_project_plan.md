# Homework and Project Plan

See the [calendar](lesson_calendar.md) for tentative dates and quiz coverage. Vary a homework input or assumption and ask for a prediction, small calculation or diagnosis on paper. Keep each quiz within 20–25 minutes.

## Evidence and workload

Aim for about one hour including setup. Assume a sophomore or junior who may be new to bioinformatics. Start with a definition or a small calculation. Use two or three hand problems and one or two computing problems, worth 100 points in all. Vary a familiar example for a quiz. A short true/false question with a reason or a supplied counterexample can test understanding without asking students to discover a proof from scratch.

See [the assignment guide](coding_ai_assessment.md) for the key, submission instructions and source credits.

## The ten sets

| Set | Lessons | Focus | Evidence |
|---:|---|---|---|
| 1 | 1–2 | Distances, scores, k-mers | Hand lower bound; likelihood-ratio check; repair a counting bug; interpret lost order; phiX174 9-mer counts against random genomes; seminar, video or reading question on the main point, choosing data and judging a claim |
| 2 | 3 | Global alignment | Tiny score table; traceback; independently rescore the printed alignment; phiX174/G4 gene D under several gap scores |
| 3 | 4–5 | Shared regions and sequence search | Local coordinates; gap-open/extension calculation; seed failure example; seed-and-extend search for phiX174 gene F in G4 |
| 4 | 6–7 | Assembly | Graph construction; edge-use check; two candidate genomes with identical input |
| 5 | 8–9 | Markov models and CpG windows | Row-normalized counts; held-out likelihood; prior/threshold interpretation |
| 6 | 10–12 | Hidden regions and uncertainty | Joint path probability; Viterbi versus forward; posterior labels and forbidden paths |
| 7 | 13–14 | Evolutionary trees | Small distance reconstruction; character calculation; clock assumption |
| 8 | 15–18 | PCA, comparing conditions, multiple testing | Centering/projection check; one-feature effect and permutation calculation; small BH table |
| 9 | 19–20 | Clustering and embeddings | Compare distance choices; perturb an input; separate a plot from a biological claim |
| 10 | 21–23 | Gene regulation and noisy observations | Check a steady state; interpret stability; short supplied-data noise comparison |

PS6 should not require students to implement Viterbi, forward, backward, and model training from scratch in one set. Supply working code for some components and assess a small change plus an independent check. Baum-Welch remains optional enrichment.

PS2 supplies a working traceback function. Required work combines a hand traceback, compact score-table implementation, and a check chosen by the student; implementing traceback from scratch and comparing scoring systems are enrichment. This keeps the assignment within Lesson 3's main teaching scope.

Keep PS5 and PS8 compact. PS8’s four lessons should produce one small connected analysis rather than four separate implementations.

Lesson 17 develops a single-feature comparison, biological replication, effect size, and a permutation null. Lesson 18 handles many comparisons, FDP/FDR, and BH. PS8 should reinforce that boundary without adding a full assay workflow.

For PS8, use library SVD rather than asking for an SVD implementation. Keep the multiple-testing part to a hand-checkable table or a short supplied simulation. Neither set should become several problem sets packed under one number.

## First-set deliverable

The student-facing first set is assignments/ps01-scoring-kmers.md. Its point allocation totals 100. Problem 1, on the January 13 seminar, is worth 10 points and graded on thoughtful effort. The seminar, or the video or reading in its place, uses the canceled class time and doesn’t count toward the one-hour budget. Most questions use inline toy strings; the one real-data part reads only the in-repo phiX174 FASTA, so setup stays within the one-hour budget.

The small public reference in data/phix174-NC_001422.1.fasta is available for later word-counting or assembly exercises. Use the provenance and circular-boundary conventions in data/README.md. Label reads sampled from that reference as synthetic; they are not experimental measurements.

## Optional project ideas

Students explain a paper’s method and check one claim independently. A worked example, counterexample or small reproduction can serve as evidence. Implementation is optional.

A feasible project uses one course method, a small public or synthetic dataset, an independent validation case, and a reproducible explanation of what the result does and does not establish.

A useful starter gives students the biological question, input format, baseline task, and an attainable validation check. Alignment, assembly, hidden-region models, evolutionary trees, and expression analysis are suitable tracks. Gene-regulation projects need more scaffolding because that material arrives late.

Release curated choices before the proposal deadline. See the calendar for milestones.

For computational projects, a submission should contain runnable code, appropriate data provenance, a small check with a known answer, actual results, and a README understandable to a peer. Keep restricted data, student records, instructor solutions, and private reference extracts out of the public course repository.

## Scope controls

Provide file parsing or plotting support when those steps are not the learning objective. Prefer tiny examples for correctness and a small real dataset for interpretation. Do not require full raw-read processing, large-genome assembly, deep-learning training, or building a web application.

Assessment weights and collaboration requirements belong in the course assessment policy. This document does not change those weights or impose a new group-work requirement.

PS10 core problems are released April 14 and due April 21. A brief Lesson 23 supplied-data interpretation can be added April 19; if the set already fills its workload budget, keep that exercise as ungraded class practice. Avoid a new stochastic simulator with a two-day deadline.
