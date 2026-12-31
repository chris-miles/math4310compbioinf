"""Build the public course site from Markdown, Python examples, and HTML templates.

Only the explicit content directories below are published. Planning and reference
materials never enter the output. Run from any directory: python site_tools/build_site.py
"""
from __future__ import annotations

import ast
from collections import defaultdict
from datetime import date
from contextlib import redirect_stdout
import filecmp
import html
import io
import json
import os
from pathlib import Path
import re
import shutil
import stat
import subprocess
import sys
import tempfile
from unittest.mock import patch
from urllib.parse import urlsplit

import yaml
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
SITE = ROOT / "_site"
OUT = SITE  # main() points this at a temporary folder during a build
CONFIG = json.loads((ROOT / "site/config.json").read_text(encoding="utf-8"))
KINDS = {"def": "Definition", "thm": "Theorem", "lem": "Lemma",
         "cor": "Corollary", "prp": "Proposition", "exm": "Example",
         "exr": "Exercise", "fig": "Figure", "eq": "Equation", "tbl": "Table"}
REFERENCES = {}
CONTENT = {}


def pandoc(text: str, *args: str) -> str:
    result = subprocess.run(["pandoc", *args], input=text, text=True,
                            encoding="utf-8", capture_output=True, cwd=ROOT)
    if result.returncode or "[WARNING]" in result.stderr:
        raise RuntimeError(result.stderr)
    return result.stdout


def raw(text: str) -> dict:
    return {"t": "RawBlock", "c": ["html", text]}


def inlines(text: str) -> list:
    return [{"t": "Str", "c": text}]


def span(cls: str, content: list) -> dict:
    return {"t": "Span", "c": [["", [cls], []], content]}


# Decorative line icons echo the visible label. The disclosure arrow stays separate.
LABEL_ICONS = {
    "Python": "M7 7l-5 5 5 5m10-10 5 5-5 5m-3-14-4 18",
    "Definition": "M12 6c-3-2-6-3-10-2v14c4-1 7 0 10 2 3-2 6-3 10-2V4c-4-1-7 0-10 2z M12 6v14",
    "Algorithm": "M3 5h2v2H3z M3 11h2v2H3z M3 17h2v2H3z M9 6h12 M9 12h12 M9 18h12",
    "Key idea": "M9 17v-1c0-2-4-3-4-8a7 7 0 0 1 14 0c0 5-4 6-4 8v1z M9 20h6 M11 23h2",
    "Going deeper": "M12 3L2 8l10 5 10-5z M2 12l10 5 10-5 M2 16l10 5 10-5",
    "Caution": "M12 3l10 18H2z M12 9v5 M12 17v.5",
    "Check": "M3 12l6 6L21 5",
}


def label_icon(label: str) -> str:
    path = LABEL_ICONS.get("Definition" if label.startswith("Definition ") else label)
    if not path:
        return ""
    return (f'<svg class="label-icon" viewBox="0 0 24 24" aria-hidden="true" '
            f'focusable="false" fill="none" stroke="currentColor" stroke-width="1.8" '
            f'stroke-linejoin="round" stroke-linecap="round"><path d="{path}"/></svg>')


def block_heading(label: str, title: list | None = None) -> dict:
    """A block's heading line: a type label ("Definition 3.2") and an optional title."""
    icon = label_icon(label)
    label_text = inlines(label)
    if icon:
        label_text.insert(0, {"t": "RawInline", "c": ["html", icon]})
    content = [span("block-label", label_text)]
    if title:
        content += [{"t": "Space"}, span("block-title", title)]
    return {"t": "Para", "c": [{"t": "Strong", "c": content}]}


def heading_html(label: str, title: str = "") -> str:
    text = f'<span class="block-label">{label_icon(label)}{html.escape(label)}</span>'
    return text + (f' <span class="block-title">{html.escape(title)}</span>' if title else "")


CALLOUT_LABELS = {"callout-note": "Note", "callout-tip": "Tip", "callout-warning": "Caution", "callout-important": "Important"}


def callout_heading(title: str, kind: str) -> tuple[str, str]:
    """Split "Going deeper: x" or "Check: x" into a label and a title; otherwise label by callout type."""
    if title.lower() == "key idea":
        return "Key idea", ""
    prefix, colon, rest = title.partition(":")
    if prefix.strip().casefold() == "going deeper":
        return "Going deeper", rest.strip()
    if colon and rest.strip() and len(prefix.split()) <= 2:
        return prefix.strip(), rest.strip()
    return CALLOUT_LABELS.get(kind, "Note"), title


def walk(value, fn):
    if isinstance(value, list):
        return [walk(item, fn) for item in value]
    if isinstance(value, dict):
        value = {key: walk(item, fn) for key, item in value.items()}
        return fn(value)
    return value


def read_source(path: Path) -> tuple[dict, str]:
    text = path.read_text(encoding="utf-8")
    match = re.match(r"\A---\s*\n(.*?)\n---\s*\n", text, re.S)
    return (yaml.safe_load(match[1]) or {}, text[match.end():]) if match else ({}, text)


def execute_chunks(body: str, path: Path, route: str) -> str:
    namespace = {"__name__": "__main__"}
    count = 0
    previous = Path.cwd()
    sys_path = sys.path[:]
    os.chdir(path.parent)
    plt.close("all")
    defaults = plt.rcParams.copy()

    def chunk(match):
        nonlocal count
        count += 1
        lines = match[1].splitlines()
        options = yaml.safe_load("\n".join(line[2:].strip() for line in lines if line.startswith("#|"))) or {}
        code = "\n".join(line for line in lines if not line.startswith("#|")).strip()
        label = options.get("label", f"chunk-{count}")
        if not re.fullmatch(r"[a-zA-Z0-9_-]+", label):
            raise ValueError(f"Invalid chunk label: {label}")
        plt.rcParams["figure.figsize"] = [options.get("fig-width", CONFIG["figure"]["width"]), options.get("fig-height", CONFIG["figure"]["height"])]
        plt.rcParams["figure.dpi"] = CONFIG["figure"]["dpi"]
        output = io.StringIO()
        if options.get("eval", True):
            tree = ast.parse(code, filename=str(path))
            final = tree.body.pop() if tree.body and isinstance(tree.body[-1], ast.Expr) else None
            # The builder saves open figures below; interactive display has no target.
            with (
                redirect_stdout(output),
                patch.object(plt, "show", new=lambda *args, **kwargs: None),
            ):
                exec(compile(tree, str(path), "exec"), namespace)
                if final:
                    value = eval(compile(ast.Expression(final.value), str(path), "eval"), namespace)
                    if value is not None:
                        print(repr(value))
        parts = []
        # Keep imports and figure styling out of the rendered lesson opening.
        if options.get("echo", label != "setup"):
            block = "\n".join(["~~~python", code, "~~~"])
            if options.get("code-fold"):
                summary = heading_html("Python", options.get("code-summary", "Source code"))
                block = f"<details class='code-fold'><summary>{summary}</summary>\n\n{block}\n\n</details>"
            parts.append(block)
        if options.get("output", True) and output.getvalue().strip():
            parts.append("~~~{.output}\n" + output.getvalue().strip() + "\n~~~")
        for i, number in enumerate(plt.get_fignums()):
            figure = plt.figure(number)
            filename = f"{Path(route).stem}-{label}-{i}.svg"
            # A fixed salt and no date give an unchanged figure an identical file.
            with plt.rc_context({"svg.hashsalt": filename}):
                figure.savefig(OUT / "assets/figures" / filename, format="svg", metadata={"Date": None})
            plt.close(figure)
            alt = options.get("fig-alt")
            caption = options.get("fig-cap")
            if not alt or not caption:
                raise ValueError(f"Figure needs fig-alt and fig-cap: {path}: {label}")
            prefix = "../" * len(Path(route).parent.parts)
            alt = html.escape(str(alt), quote=True)
            image = f'<img src="{prefix}assets/figures/{filename}" alt="{alt}" loading="lazy">'
            parts.append(f"::: {{#{label} .course-figure}}\n\n{image}\n\n{caption}\n\n:::")
        return "\n\n".join(parts) + "\n"

    try:
        body = re.sub(r"^\x60{3}\{\.python \.execute\}\s*\n(.*?)^\x60{3}\s*$", chunk, body, flags=re.M | re.S)
    except Exception as error:
        raise RuntimeError(f"Python example failed in {path.relative_to(ROOT)}: {error}") from error
    finally:
        os.chdir(previous)
        sys.path[:] = sys_path
        plt.rcParams.update(defaults)
        plt.close("all")
    # Give labeled equations a real HTML anchor before Pandoc parses them.
    return re.sub(r"(\$\$[ \t]*\n(?:(?!\$\$).)*?\n\$\$)[ \t]*\{#(eq-[\w-]+)\}",
                  r"\n\n::: {#\2 .equation}\n\n\1\n\n:::\n", body, flags=re.S)


def prepare(path: Path, route: str, number: str = "") -> dict:
    meta, body = read_source(path)
    if path.parent.name in ("lessons", "assignments"):
        meta.setdefault("published", False)
    body = body.replace("{{contact_email}}", (
        '<small class="contact-email"><a class="email-address" '
        'href="mailto:{{email}}?subject=%5BMATH%204310%5D%20">{{email}}</a> '
        '<span class="contact-note">Use <span class="subject-tag">[MATH 4310]</span> '
        'in the subject line.</span></small>'
    ))
    body = body.replace("{{room_link}}", (
        '<a class="room-link" href="{{room_map}}" aria-label="{{room}}, {{building}} on Google Maps">'
        '{{room}}<span class="room-name">{{building}}</span></a>'
    ))
    for key in ("room", "building", "room_map", "canvas", "email", "instructor", "term", "institution", "section", "class_number", "credits", "meeting_days", "meeting_time", "format"):
        body = body.replace("{{" + key + "}}", html.escape(CONFIG[key]))
    if meta.get("published") is False:
        body = "These notes are not available yet. Return to the [weekly schedule](" + ("../" * len(Path(route).parent.parts)) + "index.html#course-schedule)."
    for marker, value in CONTENT.items():
        body = body.replace("<!-- " + marker + " -->", value)
    body = body.replace("course-info.html#", "syllabus/index.html#")
    body = execute_chunks(body, path, route)
    citation_header = ""
    if meta.get("nocite"):
        citation_header = "---\n" + yaml.safe_dump({"nocite": meta["nocite"]}) + "---\n"
    doc = json.loads(pandoc(citation_header + body, "-f", "markdown", "-t", "json"))
    counters = defaultdict(int)

    def labels(node):
        if node.get("t") in ("Plain", "Para") and node["c"]:
            last = node["c"][-1]
            if last["t"] == "Code" and "algorithm-comment" in last["c"][0][1]:
                instruction = span("step-text", node["c"][:-1])
                node["c"] = [span("annotated-step", [instruction, last])]
        if node.get("t") == "Table":
            caption = node["c"][1]
            match = re.search(r"\{#(tbl-[\w-]+)\}", plain(caption))
            if match:
                ident = match[1]
                counters["tbl"] += 1
                label = f'Table {number + "." if number else ""}{counters["tbl"]}'
                if ident in REFERENCES:
                    raise ValueError(f"Duplicate reference: {ident}")
                REFERENCES[ident] = (route, label)
                node["c"][0][0] = ident
                def clean_caption(value):
                    if value.get("t") == "Str":
                        value["c"] = value["c"].replace("{#" + ident + "}", "")
                    return value
                node["c"][1] = walk(caption, clean_caption)
                if node["c"][1][1]:
                    node["c"][1][1][0]["c"] = inlines(label + ". ") + node["c"][1][1][0]["c"]
        if node.get("t") == "Div":
            attr, blocks = node["c"]
            ident, classes, pairs = attr
            kind = ident.split("-")[0]
            if kind in KINDS:
                counters[kind] += 1
                label = f'{KINDS[kind]} {number + "." if number else ""}{counters[kind]}'
                if ident in REFERENCES:
                    raise ValueError(f"Duplicate reference: {ident}")
                REFERENCES[ident] = (route, label)
                classes.append("numbered-block")
                classes.append(kind)
                title = blocks.pop(0)["c"][2] if blocks and blocks[0]["t"] == "Header" else None
                if kind == "fig" and len(blocks) > 1 and blocks[-1]["t"] == "Para" and not title:
                    # Lead the caption with its label, as in a printed book.
                    blocks[-1]["c"][:0] = [{"t": "Strong", "c": [span("block-label", inlines(label + "."))]}, {"t": "Space"}]
                elif kind == "eq":
                    # Equation numbers sit at the right margin; references still read "Equation 3.1".
                    number_text = [span("sr-only", inlines("Equation ")), {"t": "Str", "c": "(" + label.split(" ", 1)[1] + ")"}]
                    blocks.insert(0, {"t": "Para", "c": [span("equation-number", number_text)]})
                elif kind == "exr" and not title and blocks and blocks[0]["t"] == "Para":
                    # Exercises are one task each, so the label runs into the task.
                    blocks[0]["c"][:0] = [{"t": "Strong", "c": [span("block-label", inlines(label + "."))]}, {"t": "Space"}]
                else:
                    blocks.insert(0, block_heading(label, title))
                if kind == "def":
                    hang_io(blocks)
            options = dict(pairs)
            if "proof" in classes:
                summary = "Proof"
                first = blocks[0]["c"] if blocks and blocks[0]["t"] == "Para" else []
                if first[:1] == [{"t": "Str", "c": "Sketch."}]:
                    summary = "Proof sketch"
                    del first[:2 if len(first) > 1 and first[1]["t"] in ("Space", "SoftBreak") else 1]
                # A native disclosure: keyboard and no-script friendly; site.js opens it for links and print.
                blocks[:0] = [raw(f'<details class="proof-fold"><summary>{heading_html(summary)}</summary><div class="proof-body">')]
                blocks.append(raw("</div></details>"))
            callout = next((c for c in classes if c.startswith("callout-")), None)
            if callout:
                title = options.get("title", "Note")
                # The title becomes the visible heading, not a hover tooltip on the whole box.
                attr[2] = [pair for pair in pairs if pair[0] != "title"]
                label, rest = callout_heading(title, callout)
                if label == "Key idea":
                    classes.append("key-idea")
                if options.get("collapse") == "true":
                    classes.append("callout-collapsible")
                    blocks.insert(0, raw(f'<details class="callout-fold"><summary>{heading_html(label, rest)}</summary><div class="callout-body">'))
                    blocks.append(raw("</div></details>"))
                else:
                    blocks.insert(0, block_heading(label, inlines(rest) if rest else None))
            if "algorithm" in classes and blocks and blocks[0]["t"] == "Para":
                lead = blocks[0]["c"]
                if lead and lead[0]["t"] == "Strong" and lead[0]["c"][:1] == [{"t": "Str", "c": "Algorithm:"}]:
                    name = lead[0]["c"][1:]
                    while name and name[0]["t"] in ("Space", "SoftBreak"):
                        name = name[1:]
                    rest = lead[1:]
                    while rest and rest[0]["t"] in ("Space", "SoftBreak"):
                        rest = rest[1:]
                    # Only the name is the title: capitalized, without its full stop.
                    # Names such as "t-SNE" and "k-means" keep their lowercase first letter.
                    word = name[0]["c"] if name and name[0]["t"] == "Str" else ""
                    if word[:1].islower() and word[1:2] != "-":
                        name[0] = {"t": "Str", "c": word[0].upper() + word[1:]}
                    if name and name[-1]["t"] == "Str" and name[-1]["c"].endswith("."):
                        name[-1] = {"t": "Str", "c": name[-1]["c"][:-1]}
                    blocks[0] = block_heading("Algorithm", name)
                    # Text that follows the name on the same line is body, not title.
                    if rest:
                        blocks.insert(1, {"t": "Para", "c": rest})
                hang_io(blocks)
        if node.get("t") == "Header":
            ident = node["c"][1][0]
            if ident.startswith("sec-"):
                REFERENCES[ident] = (route, "Section " + plain(node["c"][2]))
        return node
    doc = walk(doc, labels)
    title = meta.get("title")
    if not title and doc["blocks"] and doc["blocks"][0]["t"] == "Header":
        title = plain(doc["blocks"].pop(0)["c"][2])
    return {"path": path, "route": route, "meta": meta, "doc": doc,
            "title": title or path.stem, "number": number, "body": body}


def hang_io(blocks) -> None:
    """Hang the Input and Output labels of a problem statement or algorithm."""
    for i, block in enumerate(blocks):
        if block["t"] == "Para" and block["c"] and block["c"][0]["t"] == "Strong" and plain(block["c"][0]) in ("Input:", "Output:"):
            blocks[i] = {"t": "Div", "c": [["", ["problem-io"], []], [block]]}


def plain(value) -> str:
    if isinstance(value, list):
        return "".join(plain(v) for v in value)
    if isinstance(value, dict):
        if value.get("t") in ("Str", "Code", "Math"):
            c = value["c"]
            return c if isinstance(c, str) else c[-1]
        if value.get("t") in ("Space", "SoftBreak", "LineBreak"):
            return " "
        return plain(value.get("c", []))
    return ""


def relative(target: str, route: str) -> str:
    return os.path.relpath(target, str(Path(route).parent)).replace(os.sep, "/")


def link_label(url: str) -> str:
    """A short visible label for a reference's DOI or URL: "doi", "arXiv", or the site's host name."""
    host = (urlsplit(url).hostname or url).removeprefix("www.")
    return {"doi.org": "doi", "dx.doi.org": "doi", "arxiv.org": "arXiv"}.get(host, host)


def attach_citations(value):
    """Attach each parenthetical citation numeral to the word before it, after a following period or comma.

    Sources write "claim [@key]." The numeral should read "claim.³": drop the space before the
    citation and move a period or comma that directly follows it in front of it. Semicolons and
    colons stay after the numeral. Narrative citations ("Compeau and Pevzner³") are left alone.
    """
    if isinstance(value, dict):
        return {key: attach_citations(item) for key, item in value.items()}
    if not isinstance(value, list):
        return value
    items = [attach_citations(item) for item in value]
    i = 0
    while i < len(items):
        item = items[i]
        if isinstance(item, dict) and item.get("t") == "Cite" and item["c"][0][0]["citationMode"]["t"] != "AuthorInText":
            if i and isinstance(items[i - 1], dict) and items[i - 1].get("t") in ("Space", "SoftBreak"):
                del items[i - 1]
                i -= 1
            after = items[i + 1] if i + 1 < len(items) else None
            if isinstance(after, dict) and after.get("t") == "Str" and after["c"] in (".", ","):
                items[i], items[i + 1] = after, item
                i += 1
        i += 1
    return items


def cite(doc: dict) -> dict:
    """Format citations as superscript numerals, link them both ways, and fold the numbered reference list.

    site/citations.csl renders each source author-date; that text becomes the numeral's accessible
    name and the list entry. Sources are numbered per page in order of first citation, and a repeated
    source reuses its number. A narrative citation (@key in running text) keeps the author name before
    its numeral. A locator ("sec. 7.2") follows the numeral in parentheses. Each numeral gets an id
    (cite-KEY-N); each entry links back to its citations and shows a short "doi" or host-name link.
    Entries credited only through front-matter nocite follow, unnumbered. site.js adds previews.
    """
    doc["meta"]["link-citations"] = {"t": "MetaBool", "c": True}
    doc = json.loads(pandoc(json.dumps(doc), "-f", "json", "-t", "json", "--citeproc",
                            "--bibliography", str(ROOT / "course_notes/references.bib"),
                            "--csl", str(ROOT / "site/citations.csl")))
    uses = defaultdict(list)
    numbers = {}
    section = ""

    def numeral(node):
        nonlocal section
        if node.get("t") == "Header" and node["c"][0] == 2:
            section = plain(node["c"][2])
        if node.get("t") != "Cite":
            return node
        citations, content = node["c"]
        links = [x for x in content if x.get("t") == "Link" and x["c"][2][0].startswith("#ref-")]
        if len(links) != len(citations):
            raise ValueError(f"Unexpected citation output: {plain(content)}")
        author = []
        if citations[0]["citationMode"]["t"] == "AuthorInText":
            # Citeproc writes "Compeau and Pevzner (2015)"; keep the names and drop the year in parentheses.
            author = content[:content.index(links[0])]
            if author and author[-1].get("t") == "Str" and author[-1]["c"].endswith("("):
                author[-1] = {"t": "Str", "c": author[-1]["c"][:-1]}
            while author and (author[-1].get("t") in ("Space", "SoftBreak") or author[-1] == {"t": "Str", "c": ""}):
                author.pop()
        marks = []
        for citation, link in zip(citations, links):
            key = link["c"][2][0][len("#ref-"):]
            number = numbers.setdefault(key, len(numbers) + 1)
            ident = f"cite-{key}-{len(uses[key]) + 1}"
            uses[key].append((ident, section))
            locator = plain(citation["citationSuffix"]).strip().removeprefix(",").strip()
            name = (plain(author) + " " if author else "") + plain(link["c"][1])
            attrs = [["aria-label", f"Reference {number}: {name}"]] + ([["locator", locator]] if locator else [])
            text = inlines(str(number)) + ([span("cite-locator", inlines(f"({locator})"))] if locator else [])
            marks.append((number, {"t": "Link", "c": [[ident, [], attrs], text, ["#ref-" + key, ""]]}))
        # Grouped numerals ascend ("4,5"), whatever order the source lists them in.
        sup = [x for _, link in sorted(marks, key=lambda m: m[0]) for x in ({"t": "Str", "c": ","}, link)][1:]
        node["c"][1] = author + [span("cite-sup", sup)]
        return node
    # The body only: front-matter nocite also holds Cite nodes, which citeproc leaves unrendered.
    doc["blocks"] = attach_citations(walk(doc["blocks"], numeral))

    def entry(block):
        key = block["c"][0][0][len("ref-"):]

        def shorten(node):
            if node.get("t") == "Link":
                url = node["c"][2][0]
                node["c"][0][1].append("ref-link")
                # The short label shows on screen; print shows the full address instead.
                node["c"][1] = [span("ref-short", inlines(link_label(url))), span("ref-url", inlines(url))]
            return node
        block = walk(block, shorten)
        if uses[key]:
            many = len(uses[key]) > 1
            marks = []
            for i, (ident, where) in enumerate(uses[key], 1):
                label = "Back to citation" + (f" {i}" if many else "") + (f" in “{where}”" if where else "")
                marks.append({"t": "Link", "c": [["", [], [["aria-label", label], ["title", label]]],
                                                 inlines(str(i) if many else "↑"), ["#" + ident, ""]]})
                marks.append({"t": "Space"})
            lead = [span("ref-back-arrow", inlines("↑")), {"t": "Space"}] if many else []
            # No space before the arrows, so they never wrap away from the link before them; site.css spaces them.
            text = block["c"][1][-1]["c"]
            while text and text[-1]["t"] in ("Space", "SoftBreak"):
                text.pop()
            text.append(span("ref-backlinks", lead + marks[:-1]))
        return block

    for i, block in enumerate(doc["blocks"]):
        if block["t"] != "Div" or block["c"][0][0] != "refs":
            continue
        entries = [entry(b) for b in block["c"][1] if b["t"] == "Div" and "csl-entry" in b["c"][0][1]]
        heading = plain([b for b in block["c"][1] if not (b["t"] == "Div" and "csl-entry" in b["c"][0][1])]).strip()
        number = {e["c"][0][0]: numbers.get(e["c"][0][0][len("ref-"):]) for e in entries}
        # Cited sources in numeral order, each led by its number; nocite-only sources follow unnumbered.
        cited = sorted((e for e in entries if number[e["c"][0][0]]), key=lambda e: number[e["c"][0][0]])
        for e in cited:
            e["c"][1][0]["c"][:0] = [span("ref-num", inlines(f'{number[e["c"][0][0]]}.'))]
        drawn_on = [e for e in entries if not number[e["c"][0][0]]]
        groups = [(title, group) for title, group in [("Cited in the text", cited), ("Also drawn on", drawn_on)] if group]
        if len(groups) == 1:
            groups = [("", groups[0][1])]
        summary = heading_html(heading or "References") + f' <span class="refs-count">{len(entries)} source{"s" if len(entries) != 1 else ""}</span>'
        # A native disclosure like the proofs: closed by default, opened by links to an entry and by print.
        body = [raw(f'<details class="refs-fold"><summary>{summary}</summary><div class="refs-body">')]
        for title, group in groups:
            if title:
                body.append(raw(f'<p class="refs-group">{title}</p>'))
            body.append({"t": "Div", "c": [["", ["csl-bib-body"] + (["numbered"] if group is cited else []), []], group]})
        body.append(raw("</div></details>"))
        # No "references" class: Pandoc would give the wrapper a list role that belongs to the groups.
        doc["blocks"][i] = {"t": "Div", "c": [["refs", [], []], body if entries else []]}
    doc["blocks"] = [b for b in doc["blocks"] if not (b["t"] == "Div" and b["c"][0][0] == "refs" and not b["c"][1])]
    for key in ("bibliography", "csl", "link-citations"):
        doc["meta"].pop(key, None)
    return doc


def render(page: dict, lectures: list[dict]) -> None:
    route = page["route"]
    prefix = "../" * len(Path(route).parent.parts)

    def links(node):
        if node.get("t") == "Cite":
            citations = node["c"][0]
            if any(c["citationId"] in REFERENCES for c in citations):
                if len(citations) != 1:
                    raise ValueError("Use separate links for grouped cross-references")
                ident = citations[0]["citationId"]
                target, label = REFERENCES[ident]
                return {"t": "Link", "c": [["", [], []], inlines(label), [relative(target, route) + "#" + ident, ""]]}
            for citation in citations:
                if citation["citationId"].split("-")[0] in KINDS:
                    raise ValueError(f'Unresolved reference {citation["citationId"]} in {route}')
        if node.get("t") == "Link":
            url = node["c"][2][0]
            if not re.match(r"[a-z]+:", url):
                node["c"][2][0] = re.sub(r"\.(?:qmd|md)(?=#|$)", ".html", url)
        return node
    doc = walk(page["doc"], links)
    if page["meta"].get("nocite") or '"t": "Cite"' in json.dumps(doc):
        doc = cite(doc)
    nav = [("Schedule", "index.html"),
           ("Syllabus", "syllabus/index.html"),
           ("Project", "project.html"),
           ("Reference", "appendices/computing-math-reference.html"),
           ("Search", "search.html")]
    section = "index.html" if route.startswith(("lessons/", "assignments/")) else route
    if route.startswith("appendices/"):
        section = "appendices/computing-math-reference.html"
    navhtml = "".join(f'<a href="{prefix}{url}"' + (' aria-current="page"' if section == url else '') + f'>{label}</a>' for label, url in nav)
    navhtml += f'<a class="canvas-link" href="{html.escape(CONFIG["canvas"])}">Canvas ↗</a>'
    breadcrumb = ""
    pagination = ""
    if page["number"] and page["meta"].get("published", True):
        breadcrumb = f'<a href="{prefix}index.html#course-schedule">Schedule</a> / Lesson {page["number"]}'
        i = lectures.index(page)
        for neighbor, label in [(i - 1, "← Previous"), (i + 1, "Next →")]:
            if 0 <= neighbor < len(lectures):
                other = lectures[neighbor]
                pagination += f'<a href="{relative(other["route"], route)}"><span>{label}</span>{html.escape(other["title"])}</a>'
    meta = {"title": page["title"], "subtitle": page["meta"].get("subtitle", ""),
            "root": prefix, "repository": CONFIG["repository"], "nav": navhtml,
            "draft-banner-icon": label_icon("Caution"),
            "pageclass": "home" if route == "index.html" else "reading",
            "eyebrow": "University of Utah · Spring 2027" if route == "index.html" else "MATH 4310 · Computational Bioinformatics",
            "breadcrumb": breadcrumb, "pagination": pagination,
            "source": CONFIG["repository"] + "/blob/main/" + page["path"].relative_to(ROOT).as_posix()}
    doc["meta"].update({key: {"t": "MetaString", "c": str(value)} for key, value in meta.items()})
    for key in ("nav", "breadcrumb", "pagination", "draft-banner-icon"):
        doc["meta"][key] = {"t": "MetaBlocks", "c": [raw(meta[key])]}
    args = ["-f", "json", "-t", "html5", "--standalone", "--template", str(ROOT / "site/template.html"),
            "--mathjax=https://cdn.jsdelivr.net/npm/mathjax@3.2.2/es5/tex-mml-chtml.js", "--highlight-style=tango"]
    if page["meta"].get("toc", True):
        args += ["--toc", "--toc-depth=2"]
    target = OUT / route
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text(pandoc(json.dumps(doc), *args), encoding="utf-8")


def catalogs() -> dict[str, str]:
    lessons = {}
    assignments = {}
    for path in sorted((ROOT / "course_notes/lessons").glob("*.md")):
        meta, _ = read_source(path)
        lessons[int(re.search(r"lesson(\d+)", path.stem)[1])] = (path, meta)
    for path in sorted((ROOT / "assignments").glob("*.md")):
        assignments[path.stem] = (path, read_source(path)[0])

    def unavailable(label):
        return '<span class="unreleased">' + html.escape(label) + '<span class="sr-only"> (not yet available)</span></span>'

    def entry(item, directory, label=None):
        path, meta = item
        label = label or meta["title"]
        if meta.get("published") is True:
            return f'<a href="{directory}/{path.stem}.html">{html.escape(label)}</a>'
        return unavailable(label)

    def lesson_label(coverage):
        coverage = html.escape(coverage)
        noun = "Lessons" if "–" in coverage else "Lesson"
        return (f' <small class="ps-coverage" title="{noun} {coverage}">'
                  f'<span aria-hidden="true">L{coverage}</span>'
                  f'<span class="sr-only">{noun} {coverage}</span></small>')

    def problem_set(group, show_date=True):
        assignment = group["assignment"]
        if not assignment:
            return ""
        item = assignments.get(assignment["id"])
        label = entry(item, "assignments", assignment["label"]) if item else unavailable(assignment["label"])
        label += lesson_label(assignment["coverage"])
        if not show_date:
            return label
        due = date.fromisoformat(assignment["due"])
        return label + f'<span class="assignment-due">Due {due:%b} {due.day}</span>'

    schedule_data = json.loads((ROOT / "site/schedule.json").read_text(encoding="utf-8"))
    dates = []
    updates = schedule_data["updates"]
    CONTENT["SCHEDULE_UPDATES"] = ("### Schedule changes\n\n" + "\n".join("- " + html.escape(item) for item in updates)) if updates else ""
    rows = []
    groups = []
    assignment_items = []
    due = {w["assignment"]["due"]: w for w in schedule_data["weeks"] if w["assignment"]}
    coverage_by_set = {int(w["assignment"]["label"].split()[-1]): w["assignment"]["coverage"]
                       for w in due.values()}

    def quiz_coverage(item):
        first, *last = item.split("(PS ")[1].removesuffix(")").split("–")
        start = coverage_by_set[int(first)].split("–")[0]
        end = coverage_by_set[int(last[0] if last else first)].split("–")[-1]
        return start if start == end else f"{start}–{end}"

    modules = {n: m for m in schedule_data["modules"] for n in m["lessons"]}
    current_module = None

    def date_cell(iso, changed=False):
        day = date.fromisoformat(iso)
        text = f"{day:%a %b} {day.day}"
        if changed:
            text = f'<mark><span class="sr-only">Updated: </span>{text}</mark>'
        return f'<th scope="row"><time datetime="{iso}">{text}</time></th>'

    for week in schedule_data["weeks"]:
        anchor = f' id="week-{week["week"]}"'
        if not week["meetings"]:
            rows.append(f'<tr{anchor} class="break-row"><th scope="row">{week["date_range"]}</th>'
                        f'<td colspan="2">{html.escape(week["topic"])}</td></tr>')
        if week.get("note"):
            holiday, reason = week["note"].split(": ", 1)
            rows.append(f'<tr class="break-row"><th scope="row">{html.escape(holiday)}</th>'
                        f'<td colspan="2">{html.escape(reason)}</td></tr>')
        for meeting in week["meetings"]:
            iso = meeting["date"]
            n = meeting.get("lesson")
            if n and modules[n] != current_module:
                current_module = modules[n]
                rows.append(f'<tr class="module-heading" id="module-{current_module["id"]}">'
                            f'<th colspan="3">{html.escape(current_module["title"])}</th></tr>')
            if "label" in meeting:  # a special event that replaces class
                text = {key: html.escape(meeting[key]) for key in ("label", "event", "speaker", "speaker_link", "affiliation", "status", "details", "link", "link_text")}
                rows.append(f'<tr{anchor} class="event-row">{date_cell(iso, meeting.get("changed"))}'
                            '<td><div class="class-topic"><span></span><div>'
                            f'<span class="event-label">{text["label"]}</span> <span class="event-name">{text["event"]}: '
                            f'<a href="{text["speaker_link"]}">{text["speaker"]}</a> <span class="event-affiliation">{text["affiliation"]}</span></span>'
                            f'<span class="event-meta"><strong>{text["status"]}</strong> {text["details"]}</span></div></div></td>'
                            f'<td><a class="event-more" href="{text["link"]}">{text["link_text"]}&nbsp;<span aria-hidden="true">→</span></a></td></tr>')
                anchor = ""
                continue
            topic = entry(lessons[n], "lessons") if n else html.escape(meeting["event"])
            number = f"{n:02}" if n else ""
            work = []
            if iso in due:
                work.append(problem_set(due[iso], show_date=False))
            if "assessment" in meeting:
                day = date.fromisoformat(iso)
                if "project" in meeting:
                    CONTENT["PROJECT_" + meeting["project"]] = f"{day:%B} {day.day}"
                label = html.escape(meeting["assessment"])
                dates.append(f"- {day:%a %b} {day.day} · {label}")
                for item in label.split(" · "):
                    if item.startswith("Quiz "):
                        quiz = f'<strong title="{item}">{item.split(" (")[0]}</strong>'
                        work.append(f'<span class="quiz">{quiz}{lesson_label(quiz_coverage(item))}</span>')
                    else:
                        text = item.removesuffix(" due").replace("Preliminary project proposal", "Project proposal")
                        if "project" in meeting:
                            text = text.replace("Final project", '<a href="project.html">Final project</a>') if meeting["project"] == "REPORT" else f'<a href="project.html">{text}</a>'
                        work.append(text)
            stamp = date_cell(iso, meeting.get("changed"))
            rows.append(f'<tr{anchor}>{stamp}<td><div class="class-topic">'
                        f'<span>{number}</span><div>{topic}</div></div></td>'
                        f'<td>{"<br>".join(work)}</td></tr>')
            anchor = ""
        if week["assignment"]:
            assignment_items.append('<li><h2>Week ' + str(week["week"]) + ' · ' + html.escape(week["topic"]) + '</h2>' + problem_set(week) + '</li>')
    final = schedule_data["finals"]
    day = date.fromisoformat(final["date"])
    CONTENT["PROJECT_FINALS"] = f"{day:%A, %B} {day.day}, " + html.escape(final["detail"].split(" · ")[0])
    detail = html.escape(final["detail"])
    dates.append(f'- {day:%a %b} {day.day}, {detail}')
    rows.append(f'<tr id="finals">{date_cell(final["date"], final.get("changed"))}<td colspan="2">'
                f'<div class="class-topic"><span></span><div>{detail}</div></div></td></tr>')
    for module in schedule_data["modules"]:
        groups.append("## " + module["title"] + "\n\n" + "\n".join(f'<div class="catalog-item"><span class="lesson-number">{n:02}</span>{entry(lessons[n], "lessons")}</div>' for n in module["lessons"]))
    schedule = '<div class="table-scroll"><table class="calendar"><thead><tr><th scope="col">Date</th><th scope="col">Class</th><th scope="col">Due &amp; quizzes</th></tr></thead><tbody>' + "".join(rows) + '</tbody></table></div>'
    assignment_list = '<ul class="resource-list">' + "".join(assignment_items) + '</ul>'
    files = subprocess.check_output(["git", "ls-files", "-z", "data"], cwd=ROOT).decode().split("\0")
    datasets = [f for f in files if f and Path(f).suffix.lower() in (".csv", ".tsv", ".fasta", ".fa", ".json", ".txt")]
    data_list = '<ul>' + "".join(f'<li><a href="{html.escape(f)}">{html.escape(Path(f).name)}</a></li>' for f in datasets) + '</ul>' if datasets else ''
    return {"ASSESSMENT_DATES": "\n".join(dates), "WEEKLY_SCHEDULE": schedule, "LECTURE_CATALOG": "\n\n".join(groups), "ASSIGNMENT_CATALOG": assignment_list, "DATA_CATALOG": data_list, "DATA_STATUS": "Download the datasets below. Small examples are also included directly in the lecture code." if datasets else "There are no downloadable datasets yet. Small examples are included directly in the lecture code."}


def update_site(built: Path, site: Path) -> None:
    """Make `site` match `built`, touching only the files that changed.

    Deleting and recreating the whole folder confuses Google Drive and other
    sync tools, which then save the new files as "name (1).html".
    """
    wanted = {p.relative_to(built) for p in built.rglob("*") if p.is_file()}
    for name in sorted(wanted):
        target = site / name
        target.parent.mkdir(parents=True, exist_ok=True)
        if not target.exists() or not filecmp.cmp(built / name, target, shallow=False):
            shutil.copyfile(built / name, target)
    for path in sorted(site.rglob("*"), reverse=True):  # contents before folders
        if path.is_dir():
            if not any(path.iterdir()):
                path.rmdir()
        elif path.relative_to(site) not in wanted:
            path.chmod(stat.S_IWRITE)  # Windows won't remove a read-only file
            path.unlink()


def main() -> None:
    global OUT
    with tempfile.TemporaryDirectory() as folder:
        OUT = Path(folder)
        count = build()
        update_site(OUT, SITE)
    print(f"Built {count} pages in {SITE}")


def build() -> int:
    """Write the whole site to OUT and return the number of pages."""
    (OUT / "assets/figures").mkdir(parents=True)
    for filename in ("site.css", "site.js"):
        shutil.copy2(ROOT / "site" / filename, OUT / "assets" / filename)
    shutil.copy2(ROOT / "course_notes/img/UU Logo-CTR_RGB.svg", OUT / "assets/utah.svg")
    if (ROOT / "site/assets").exists():
        shutil.copytree(ROOT / "site/assets", OUT / "assets", dirs_exist_ok=True)
    # Only public data already tracked by Git is copied; local files stay local.
    data_files = subprocess.check_output(["git", "ls-files", "-z", "data"], cwd=ROOT).decode().split("\0")
    for filename in filter(None, data_files):
        source = ROOT / filename
        if source.is_symlink():
            raise ValueError(f"Data symlinks are not published: {filename}")
        target = OUT / filename
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(source, target)
    CONTENT.update(catalogs())
    lectures = [prepare(p, "lessons/" + p.stem + ".html", str(i)) for i, p in enumerate(sorted((ROOT / "course_notes/lessons").glob("*.md")), 1)]
    pages = list(lectures)
    for directory, output in [("course_notes/appendices", "appendices/"), ("assignments", "assignments/")]:
        pages += [prepare(p, output + p.stem + ".html") for p in sorted((ROOT / directory).glob("*.md")) if p.name != "README.md"]
    pages.append(prepare(ROOT / "course_notes/using-notes.md", "using-notes.html"))
    for p in sorted((ROOT / "site/pages").glob("*.md")):
        pages.append(prepare(p, "syllabus/index.html" if p.stem == "course-info" else p.stem + ".html"))
    for page in pages:
        render(page, [p for p in lectures if p["meta"].get("published", True)])
        print("Built", page["route"], flush=True)
    # Preserve links to lessons renumbered by the curriculum revision.
    redirects = json.loads((ROOT / "site/lesson_redirects.json").read_text(encoding="utf-8"))
    for old, new in redirects.items():
        if Path(old).name != old or Path(new).name != new:
            raise ValueError("Lesson redirects must use filenames within lessons/")
        destination = OUT / "lessons" / old
        if destination.exists():
            raise ValueError(f"Lesson redirect would overwrite a current page: {old}")
        target = OUT / "lessons" / new
        if not target.is_file():
            raise ValueError(f"Missing lesson redirect target: {new}")
        url = html.escape(new, quote=True)
        redirect = (
            '<!doctype html><html lang="en"><head><meta charset="utf-8">'
            f'<script>location.replace({json.dumps(new)} + location.search + location.hash);</script>'
            f'<noscript><meta http-equiv="refresh" content="0; url={url}"></noscript>'
            '<title>Lesson moved</title></head><body><h1>Lesson moved</h1>'
            f'<p><a href="{url}">Continue to the lesson</a>.</p></body></html>'
        )
        destination.write_text(redirect, encoding="utf-8")
    search = [{"title": p["title"], "url": p["route"], "text": re.sub(r"\s+", " ", plain(p["doc"]["blocks"]))} for p in pages if p["meta"].get("published", True) and p["meta"].get("search", True)]
    (OUT / "search-index.json").write_text(json.dumps(search, ensure_ascii=False), encoding="utf-8")
    (OUT / ".nojekyll").touch()
    return len(pages)


if __name__ == "__main__":
    main()
