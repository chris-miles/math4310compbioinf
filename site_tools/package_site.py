"""Wrap the checked build in a permanent term directory for GitHub Pages."""
import html
import json
import os
from pathlib import Path
import re
from tempfile import TemporaryDirectory
from urllib.request import urlretrieve
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parents[1]


def redirect(path, target):
    path.parent.mkdir(parents=True, exist_ok=True)
    relative = os.path.relpath(target, path.parent).replace(os.sep, "/")
    url = html.escape(relative)
    path.write_text(
        '<!doctype html><meta charset="utf-8"><title>Course moved</title>'
        f'<script>location.replace({json.dumps(relative)}+location.search+location.hash)</script>'
        f'<meta http-equiv="refresh" content="0;url={url}"><a href="{url}">Continue</a>',
        encoding="utf-8",
    )


def package(out, config):
    term = config["offering"]
    offerings = [term, *config["archives"]]
    if len(set(offerings)) != len(offerings) or any(
        not re.fullmatch(r"(spring|summer|fall)-[0-9]{4}", name) for name in offerings
    ):
        raise ValueError("Expected unique semester slugs")
    active = out / term
    if not (out / "syllabus/index.html").is_file() or active.exists():
        raise ValueError("Build and check a fresh site before packaging")
    files = list(out.iterdir())
    active.mkdir()
    for path in files:
        if path.name != ".nojekyll":
            path.rename(active / path.name)
    for page in active.rglob("*.html"):
        redirect(out / page.relative_to(active), page)
    for base in (out, active):
        redirect(base / "course-info.html", active / "syllabus/index.html")

    repo = config["repository"]
    for slug in config["archives"]:
        archive = out / slug
        with TemporaryDirectory() as tmp:
            bundle = Path(tmp) / "site.zip"
            urlretrieve(f"{repo}/releases/download/{slug}/site.zip", bundle)
            with ZipFile(bundle) as snapshot:
                snapshot.getinfo("index.html")
                snapshot.getinfo("syllabus/index.html")
                snapshot.extractall(archive)
        for page in archive.rglob("*.html"):
            source = page.read_text(encoding="utf-8")
            for kind in ("blob", "tree"):
                source = source.replace(f"{repo}/{kind}/main/", f"{repo}/{kind}/{slug}/")
            page.write_text(source, encoding="utf-8")

    index = out / "archive/index.html"
    index.parent.mkdir()
    links = "".join(f'<li><a href="../{slug}/">{slug.replace("-", " ").title()}</a></li>'
                    for slug in offerings)
    index.write_text('<!doctype html><meta charset="utf-8"><title>MATH 4310</title>'
                     f'<nav aria-label="Main navigation"><a href="../{term}/">Schedule</a> · '
                     f'<a href="../{term}/syllabus/">Syllabus</a> · '
                     f'<a href="../{term}/project.html">Project</a></nav>'
                     f'<h1>MATH 4310 offerings</h1><ul>{links}</ul>', encoding="utf-8")
    if config["archives"]:
        home = active / "index.html"
        home.write_text(home.read_text(encoding="utf-8").replace(
            "</nav>", '<a href="../archive/">Past offerings</a></nav>', 1), encoding="utf-8")
    print("Packaged", ", ".join(offerings))


if __name__ == "__main__":
    package(ROOT / "_site", json.loads((ROOT / "site/config.json").read_text(encoding="utf-8")))
