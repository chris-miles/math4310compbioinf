"""Check the generated public site before deployment (standard library only)."""
from html.parser import HTMLParser
from datetime import date, timedelta
import json
from pathlib import Path
import re
from urllib.parse import unquote, urlsplit

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "_site"


class Page(HTMLParser):
    def __init__(self, path):
        super().__init__(convert_charrefs=True)
        self.path = path
        self.ids = set()
        self.links = []
        self.errors = []
        self.h1 = 0
        self.draft_banners = 0
        self.feed(path.read_text(encoding="utf-8"))

    def handle_starttag(self, tag, attrs):
        attrs = dict(attrs)
        if "id" in attrs:
            if attrs["id"] in self.ids:
                self.errors.append(f'Duplicate id: {attrs["id"]}')
            self.ids.add(attrs["id"])
        if tag == "h1":
            self.h1 += 1
        if "course-draft-banner" in (attrs.get("class") or "").split():
            self.draft_banners += 1
        if tag == "img" and not attrs.get("alt"):
            self.errors.append("Image has no alternative text")
        for key in ("href", "src"):
            if key in attrs:
                self.links.append(attrs[key])


def main():
    pages = {p.resolve(): Page(p) for p in OUT.rglob("*.html")}
    errors = []
    assert pages, "Build the site first"
    redirects = json.loads((ROOT / "site/lesson_redirects.json").read_text(encoding="utf-8"))
    redirect_paths = {Path("lessons") / filename for filename in redirects}
    for path, page in pages.items():
        name = path.relative_to(OUT)
        errors.extend(f"{name}: {error}" for error in page.errors)
        if page.h1 != 1:
            errors.append(f"{name}: expected one main heading, found {page.h1}")
        if name not in redirect_paths and page.draft_banners != 1:
            errors.append(f"{name}: expected one work-in-progress banner, found {page.draft_banners}")
        text = path.read_text(encoding="utf-8")
        if name not in redirect_paths:
            nav = re.search(r'<nav aria-label="Main navigation">(.*?)</nav>', text, re.S)
            target = "../" * len(name.parent.parts) + "project.html"
            if not nav or not re.search(r'<a href="' + re.escape(target) + r'"[^>]*>Project</a>', nav[1]):
                errors.append(f"{name}: missing Project in main navigation")
        if re.search(r"@(def|thm|lem|cor|prp|exm|exr|fig|eq|tbl)-[\w-]+", text):
            errors.append(f"{name}: unresolved cross-reference")
        if re.search(r"\{#(?:eq|fig|tbl|def|thm|lem|cor|prp|exm|exr)-", text):
            errors.append(f"{name}: unprocessed label")
        if re.search(r"<p>\s*:{3,}", text):
            errors.append(f"{name}: unprocessed fenced-div markup")
        for link in page.links:
            url = urlsplit(link)
            if url.scheme or url.netloc:
                continue
            if url.path.startswith("/"):
                errors.append(f"{name}: root-relative link breaks repository hosting: {link}")
                continue
            target = (path.parent / unquote(url.path)).resolve() if url.path else path
            if not target.is_relative_to(OUT):
                errors.append(f"{name}: link escapes public output: {link}")
            elif not target.exists():
                errors.append(f"{name}: missing target: {link}")
            elif url.fragment and target in pages and unquote(url.fragment) not in pages[target].ids:
                errors.append(f"{name}: missing fragment: {link}")
    index = json.loads((OUT / "search-index.json").read_text(encoding="utf-8"))
    indexed = {page["url"] for page in index}
    home = (OUT / "index.html").read_text(encoding="utf-8")
    for directory in (ROOT / "course_notes/lessons", ROOT / "assignments"):
        for source in directory.glob("*.md"):
            body = source.read_text(encoding="utf-8")
            route = directory.name + "/" + source.stem + ".html"
            if re.search(r"^published:\s*false\s*$", body, re.M):
                if route in indexed or f'href="{route}"' in home:
                    errors.append(f"Draft is linked or searchable: {route}")
                if "These notes are not available yet" not in (OUT / route).read_text(encoding="utf-8"):
                    errors.append(f"Draft does not show availability notice: {route}")
    for path in OUT.rglob("*"):
        if any(part in ("planning", "reference_docs", "source_digests", "syllabus_revised", ".git", ".tools") for part in path.relative_to(OUT).parts):
            errors.append(f"Private or non-site path in output: {path}")
    schedule = json.loads((ROOT / "site/schedule.json").read_text(encoding="utf-8"))
    weeks = schedule["weeks"]
    if home.count('class="module-heading"') != len(schedule["modules"]):
        errors.append("Expected one heading per broad module")
    if len(re.findall(r'<tr class="module-heading"[^>]*>\s*<th colspan="3">', home)) != len(schedule["modules"]):
        errors.append("Expected every module heading to span the full schedule width")
    lesson_numbers = [n for week in weeks for n in week["lessons"]]
    if sorted(lesson_numbers) != list(range(1, 25)):
        errors.append("Expected each lecture in exactly one weekly row")
    sources = list((ROOT / "course_notes/lessons").glob("lesson*.md"))
    source_numbers = [int(re.match(r"lesson(\d+)", p.name)[1]) for p in sources]
    if sorted(source_numbers) != list(range(1, 25)):
        errors.append("Expected one source file for each of the 24 lessons")
    scheduled = {m["lesson"]: (m["date"], w["week"])
                 for w in weeks for m in w["meetings"] if "lesson" in m}
    for source, number in zip(sources, source_numbers):
        if number not in scheduled:
            continue
        day, week_number = scheduled[number]
        expected = f"Lesson {number} · {day} · Week {week_number}"
        body = source.read_text(encoding="utf-8")
        if not re.search(r'^subtitle:\s*"' + re.escape(expected) + r'"\s*$', body, re.M):
            errors.append(f"Lesson subtitle disagrees with calendar: {source.name}")
    module_lessons = [n for module in schedule["modules"] for n in module["lessons"]]
    if sorted(module_lessons) != list(range(1, 25)):
        errors.append("Expected each lecture in exactly one module")
    for module in schedule["modules"]:
        if home.count(f'id="module-{module["id"]}"') != 1:
            errors.append("Expected one schedule heading for module " + module["id"])
    for week in weeks:
        if f'id="week-{week["week"]}"' not in home:
            errors.append("Missing schedule week " + str(week["week"]))
    if len(weeks) != 16 or [week["week"] for week in weeks] != list(range(1, 17)):
        errors.append("Expected 16 dated calendar weeks through April 27")
    if weeks[0]["date_start"] != "2027-01-11" or weeks[-1]["date_end"] != "2027-04-27":
        errors.append("Schedule dates do not cover the official teaching term")
    if weeks[8]["date_start"] != "2027-03-06" or weeks[8]["date_end"] != "2027-03-14":
        errors.append("Spring break dates do not match the official calendar")
    if home.count('Problem set') != 10:
        errors.append("Expected 10 problem sets at topic boundaries")
    for path in pages:
        text = path.read_text(encoding="utf-8")
        if any(label in text for label in ("View Markdown source", "Print this page", '<footer')):
            errors.append(f"Redundant page controls remain: {path.name}")
    for token in ("{{room}}", "{{meeting_days}}", "{{meeting_time}}"):
        if token in home:
            errors.append("Unexpanded course setting: " + token)
    calendar = schedule["calendar"]
    current = date.fromisoformat(calendar["term_start"])
    end = date.fromisoformat(calendar["classes_end"])
    expected_dates = []
    while current <= end:
        day = current.isoformat()
        in_break = calendar["spring_break_start"] <= day <= calendar["spring_break_end"]
        if current.weekday() in (0, 2) and day not in calendar["holidays"] and not in_break:
            expected_dates.append(day)
        current += timedelta(days=1)
    meetings = [meeting for week in weeks for meeting in week["meetings"]]
    if sorted(m["date"] for m in meetings) != expected_dates:
        errors.append("Every available class date must have exactly one meeting")
    for week in weeks:
        if week["lessons"] != [m["lesson"] for m in week["meetings"] if "lesson" in m]:
            errors.append("Lesson list disagrees with meetings in week " + str(week["week"]))
        if any(not week["date_start"] <= m["date"] <= week["date_end"] for m in week["meetings"]):
            errors.append("Meeting lies outside its calendar week")
    syllabus = (OUT / "syllabus/index.html").read_text(encoding="utf-8")
    room_map = json.loads((ROOT / "site/config.json").read_text(encoding="utf-8"))["room_map"]
    for page in (home, syllabus):
        if f'href="{room_map}"' not in page:
            errors.append("Missing classroom map link")
    labels = [m["assessment"] for m in meetings if "assessment" in m]
    if [label.split()[1] for label in labels if label.startswith("Quiz ")] != list("123456"):
        errors.append("Expected six quizzes in order")
    project = (OUT / "project.html").read_text(encoding="utf-8")
    if 'href="project.html"' not in home or "PROJECT_" in project:
        errors.append("Check the project link and milestone dates")
    final = schedule["finals"]
    rows = dict(re.findall(r'<time datetime="([^"]+)".*?</time>\s*</th>(.*?)</tr>', home, re.S))
    if list(rows) != expected_dates + [final["date"]]:
        errors.append("Expected one row per class date followed by the finals slot")
    for w in weeks:
        task = w["assignment"]
        if task and any(token not in rows.get(task["due"], "") for token in
                        (task["label"], "L" + task["coverage"])):
            errors.append("Missing problem set on its due date")
    for meeting in meetings + [final]:
        label = meeting.get("assessment", meeting.get("detail", ""))
        markup = " ".join(rows.get(meeting["date"], "").split())
        row = re.sub(r"<[^>]*>", "", markup)
        if label.startswith("Quiz "):
            quiz = label.split(" · ")[0]
            if f'title="{quiz}"' not in markup or not re.search(r'</strong>\s*<small class="ps-coverage".*?>L[0-9–]+</span>', markup):
                errors.append("Incorrect quiz coverage: " + label)
        if label not in " ".join(syllabus.split()) or any(
            part.split(" (PS ")[0].removeprefix("Preliminary ").removesuffix(" due").lower() not in row.lower()
            for part in label.split(" · ")
        ):
            errors.append("Missing assessment: " + label)
    if 'href="index.html" aria-current="page">Schedule</a>' not in home:
        errors.append("The main Schedule link must open the top of the homepage")
    if 'href="appendices/computing-math-reference.html">Reference</a>' not in home:
        errors.append("Missing reference page in main navigation")
    if errors:
        raise SystemExit("\n".join(errors))
    print(f"Checked {len(pages)} HTML pages, {len(index)} searchable pages, all local links and fragments, module groupings and assignment placement, and draft exclusion.")


if __name__ == "__main__":
    main()
