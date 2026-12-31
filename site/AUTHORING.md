# Editing the course website

## Where to edit

| Content | Source |
|---|---|
| Homepage and course information | site/pages/*.md |
| Topics, week ranges, and problem-set links | site/schedule.json |
| Course links and default figure dimensions | site/config.json |
| Lecture content | course_notes/lessons/*.md |
| Assignment content | assignments/*.md |
| Layout and visual presentation | site/template.html, site/site.css |
| Browser interactions | site/site.js |
| Bibliography and citation format | course_notes/references.bib, site/citations.csl |

The prose, code, figure, and schematic style guides in course_notes/style/ govern the notes. Pandoc and Python build the website from Markdown. The builder supports the cross-reference labels and chunk options described below.

## Voice on course pages

Use [the project page](pages/project.md) as a model for student-facing guidance. Write as you’d speak to a student in office hours. Explain why the work is worth doing, say what you expect, and make clear where students have room to choose. A question you’d actually ask a student often makes a good grading criterion.

## Release a lecture or assignment

Each lecture and assignment has YAML front matter:

~~~yaml
---
title: "Uncertainty in HMMs: Forward-Backward"
subtitle: "Lesson 12 · 2027-03-01 · Week 8"
published: false
---
~~~

Change **published: false** to **published: true** to make the title clickable in the schedule and catalog. Released pages enter search and lecture navigation. Draft text is excluded from the generated website: old URLs show a short availability notice. **The repository is public, so draft sources are still public.** Keep instructor-only material outside tracked files.

Only set this flag after reviewing the page. Each source file's `published` field controls its release status; the generated lecture and assignment catalogs show what is available.

The schedule has broad modules and one row per meeting. The schedule links problem sets on their due dates. The assignment catalog groups them by release week. Edit `site/schedule.json`: `modules` groups lesson numbers by subject, and each week's `meetings` assigns one lesson or event to each actual class date. The week's `lessons` list must agree with those meetings. A week may cross a module boundary. For a special event that replaces class, give the meeting `label`, `event`, `speaker`, `speaker_link`, `affiliation`, `status`, `details`, `link` and `link_text`; the January 13 seminar is the example. Use `assessment` on a meeting for a quiz or project deadline. Use the form `Quiz 1 (PS 1–2)` for consecutive sets or `Quiz 3 (PS 5)` for one set. The schedule derives the lesson range from each assignment’s `coverage`. The homepage and syllabus share these dates. Put finals-period presentations in `finals`.

Set `assignment` to null for a week without a release. An assignment entry has an ID, label, and due date; Canvas controls submission details. The ID matches its filename without `.md`; entries without a released source remain unlinked. The homepage, lecture index, and assignment catalog share this schedule.

## Markdown and mathematics

Use ordinary headings, links, lists, tables, and dollar-delimited LaTeX. Citations remain [@needleman1970], with entries in course_notes/references.bib.

For general source credit, put actually consulted sources in front-matter `nocite` (for example `nocite: "@durbin1998, @compeau2015"`) and finish the page with a `#refs` div containing **References**. The bibliography appears in small type below the exercises without a further-reading section. Keep citations beside historical or empirical claims that need attribution.

### How citations and references appear

The source syntax does not change: `[@key]`, `[@key, sec. 7.2]`, `[@a; @b]`, `@key` in running text, and `nocite`. The builder formats them with `site/citations.csl` and links them both ways:

- A citation is a small grey superscript numeral. Sources are numbered per page in order of first citation, and a repeated source reuses its number. `[@a; @b]` gives ascending numerals such as ²˒⁵. The numeral attaches to the word before it, and a period or comma written right after the citation moves in front of it, so `claim [@key].` reads "claim.³". A semicolon or colon stays after the numeral. A locator follows the numeral in parentheses: `[@holmeshuber2019, sec. 7.2]` shows ¹⁽ˢᵉᶜ· ⁷·²⁾.
- `@key` in running text keeps the author names before the numeral ("Compeau and Pevzner²"). Reserve it for names the sentence needs: eponyms such as Benjamini and Hochberg, or a textbook named as a source. Otherwise write the claim without the authors and use `[@key]`. A sentence such as "as shown in [@key]" reads badly with a numeral.
- Hovering a numeral, focusing it from the keyboard, or tapping it on a phone shows the full reference in a small card. The card also shows the cited section or pages, the DOI link, and a **Show in references** link. A click, Enter, or a second tap goes to the entry. Escape or a tap elsewhere closes the card. Screen readers hear "Reference 3: Avsec et al. 2021". Without JavaScript the numeral is an ordinary link.
- The reference list is a closed disclosure labeled REFERENCES with a source count, styled like a proof. A numeral opens it at the entry, and print shows it in full. Cited works come first, numbered to match the text. When a page also has `nocite`-only works, the cited works sit under **Cited in the text** and the `nocite`-only works follow, unnumbered and alphabetical, under **Also drawn on**. Each cited entry ends with ↑ links back to its citations, numbered when there are several; hovering a ↑ names the section.
- Each entry shows one link: **doi** when the entry has a `doi` field, otherwise the host name of its `url` (for example huber.embl.de), or **arXiv**. Print shows the full address instead. An entry with neither field has no link.
- The list uses initials and shows three authors before "et al." when there are five or more. Article and web-page titles are in sentence case and book titles in title case. Pandoc lowercases title words, so brace proper nouns in titles, as in `{AlphaFold}`, `{Waddington's}`, or `{DNA}`. For a surname particle that belongs in citations ("van der Maaten"), add `options = {useprefix=true}` to the entry.

In `course_notes/references.bib`, give a `doi` (without the `https://doi.org/` prefix) for every article that has one. Otherwise give a `url` to a stable official page. Keep author names in one form across entries: "Avsec, Žiga" and "Avsec, Ž." become the same initials, but different spellings of a surname would not.

Numbered blocks and references retain the existing syntax:

~~~md
::: {#def-example}
## A named definition
The definition goes here.
:::

See @def-example.
~~~

Definitions, theorems, examples, exercises, figures, and labeled equations are numbered per lecture. Keep IDs unique across the course. Unresolved references fail the build. Standard Markdown footnotes, raw HTML, fenced divs, and collapsible callouts also work.

### How blocks appear

The source syntax does not change; the builder and site.css set each block's appearance. Every block opens with a small uppercase type label (DEFINITION 3.2, KEY IDEA, ALGORITHM) followed by its title, so the type never depends on color alone. Each family has one hue, used for a soft tint and a colored rule:

| Block | Appearance |
|---|---|
| `def-` | Teal-tinted outlined card with an open-book icon and underlined defined terms |
| `thm-`, `.proof` | Red-tinted outlined card; the proof attaches below it |
| `exm-` | Green rule along the whole example, no box |
| `exr-` | Thin grey rule; the label runs into the task ("Exercise 7.1. Run ...") |
| `.algorithm` | Lavender outlined card with a violet accent rule and a steps icon; the bold `**Algorithm: name.**` line becomes its label and title |
| Key idea callout | Gold outlined card with a lightbulb icon |
| `callout-warning`, `callout-important` | Orange tint and rule, with a warning icon on CAUTION, labeled CAUTION or IMPORTANT unless the title starts with a short "Label:" |
| Other `callout-note`, `callout-tip` | Grey tint and rule; a title such as "Check: x" shows a checkmark, CHECK as the label and x as the title |
| `collapse="true"` callout | Grey outlined panel that opens in place. "Going deeper: x" shows a stacked-layers icon, the GOING DEEPER label and the title x |
| `eq-` | Number at the right margin, as (3.1); references still read "Equation 3.1" |
| Figure | Caption begins "Figure 3.1." below the image |

In a definition or an algorithm, paragraphs that begin `**Input:**` or `**Output:**` hang those labels in a column; on phones the label runs into its line. In an algorithm, give each as its own paragraph after the `**Algorithm: name.**` line, then the numbered steps. A step with sub-steps lists them as `a.`, `b.`, indented three spaces under it; a displayed equation inside a step is indented the same way. Printed output follows its code as an attached panel labeled Output.

A `.proof` is a native disclosure that starts closed and shows **Proof**, or **Proof sketch** when the proof's first word is "Sketch." (the builder drops that word). It attaches to a theorem directly above it; otherwise it stands alone with a light red rule. Proofs and collapsed callouts open by keyboard and without JavaScript. A link to an anchor inside one opens it. They print fully expanded. Folded code (`code-fold`) stays folded in print.

## Python examples and figures

A code block marked with {.python .execute} runs during the build. A plain python code fence is displayed without execution. Chunks on a page share a namespace, run in order with that page's directory as the working directory, and display their final expression and printed output. Use the existing lecture files as examples.

Keep using coursefigs.use_style(), figstyle.mplstyle, and the existing #| options: label, fig-cap, fig-alt, fig-width, fig-height, code-fold, code-summary, echo, output, and eval. Figure captions and alt text are required. Default dimensions are 6 × 4 inches at 150 dpi. For a lesson implementation, set `#| code-fold: true` and give `#| code-summary` a descriptive title. The disclosure has a blue code icon and opens in place with a Copy button. Directly beneath an algorithm it forms a white footer with the same violet left rule. Set `#| echo: false` on illustration-only code. When a figure also needs a calculation that students may want to copy, keep that calculation in a named disclosure and hide the drawing commands. A figure or text result appears outside the fold. Use `#| output: false` when the prose, table, or figure already shows the result. The example still runs and produces its figures. Diagnostics go to the build log. Generated figures are SVGs and are not committed. The builder executes trusted course code; never build unreviewed code with access to credentials.

## HTML and interactive content

Raw HTML can be embedded directly in Markdown. For a reusable interactive activity, add a JavaScript file under site/assets/, then reference it from the page with a relative URL. The builder copies this public asset directory into _site/assets/. Use semantic controls, keyboard support, descriptive labels, and a useful static explanation. No framework is required.

For example, a native disclosure works without JavaScript:

~~~html
<details>
<summary>Reveal the answer</summary>
<p>The Hamming distance is 1.</p>
</details>
~~~

## Data

Place only public-safe data in data/ and add it to Git. The build copies tracked files only; local files are not published by accident. CSV, TSV, FASTA, JSON, and text files appear automatically on the data page. Link a dataset from a lecture with ../data/filename.csv.

## Build and publish

From the repository root:

~~~sh
python -m pip install -r site_tools/requirements.txt
python site_tools/build_site.py
python site_tools/check_site.py
python -m http.server 8000 --directory _site
~~~

Install Pandoc separately. The build replaces only the ignored _site/ output directory. The checker validates internal links and fragments, draft exclusion, figure alt text, and the publication boundary. GitHub Actions uses the same build and checker before deploying to GitHub Pages.

Commit only intended public changes and push to main to deploy. The shared HTML template uses relative URLs, including when the site is hosted under the repository's GitHub Pages path. Existing lecture .html URLs remain valid.

Renamed lesson URLs are maintained in `site/lesson_redirects.json`, which maps each old `.html` filename to its current lesson filename. When renaming or consolidating a lesson, update internal links and add or revise that mapping. Keep redirect targets current; the builder generates redirects and the checker verifies them.

## Source files and generated output

Edit the Markdown sources listed above. Earlier Quarto sources and configuration are available in Git history. The current build does not use `.qmd` files, assignment mirrors, or Quarto output.

`_site/` is generated and ignored. Older local checkouts may also contain ignored `course_notes/_book*/`, `course_notes/_freeze/`, `course_notes/.quarto/`, and `course_notes/assignments/` directories from Quarto builds. These are not active sources. Keep local backups and reference materials in ignored locations; do not add generated output to Git.

## Schedule updates and archives

When a date changes, update the schedule and planning calendar. Set `"changed": true` on the affected meeting or finals entry to highlight its date. Prepend a dated string with the old and new dates to `updates` in schedule.json. Announce quiz and deadline changes in Canvas and adjust submission dates there. The homepage hides the updates section while the list is empty.

After building and checking, run `python site_tools/package_site.py` once to prepare the semester folders under _site. Rebuild before packaging again. The root follows the active offering. Use its permanent syllabus link for CIS.

At rollover, tag the final source revision with the offering slug. Attach a ZIP of the checked semester folder’s contents (index.html at the ZIP root) as `site.zip` to that GitHub release. Add the slug to `archives` in site/config.json, then change `offering` and refresh term settings, dates and calendar checks. The packager restores those snapshots on every deployment.
