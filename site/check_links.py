"""Check every link on the site's pages: files, anchors, and links to files in this repo on GitHub.

    python3 site/check_links.py
"""
import re
from pathlib import Path
from urllib.parse import unquote

ROOT = Path(__file__).resolve().parent.parent
GITHUB = re.compile(r"https://github\.com/InquilineKea/small-experiments/(?:blob|tree)/main/([^#?]+)")
pages = [p for p in ROOT.rglob("*.html") if "site/pages" not in p.as_posix() and "/dist/" not in p.as_posix()]
bad = total = 0
linked = set()
for page in pages:
    text = re.sub(r"(?s)<script.*?</script>", "", page.read_text())
    for link in re.findall(r'(?:href|src)="([^"]+)"', text):
        gh = GITHUB.match(link)
        if re.match(r"(https?:)?//|data:|mailto:|javascript:", link) and not gh:
            continue
        total += 1
        path, _, anchor = link.partition("#")
        path = path.partition("?")[0]
        target = ROOT / unquote(gh.group(1)) if gh else (page.parent / unquote(path)).resolve() if path else page
        ok = target.exists() and (gh or target.is_file())
        if ok and anchor and target.suffix == ".html" and f'id="{anchor}"' not in target.read_text():
            ok = False
        if ok and target.suffix == ".html":
            linked.add(target)
        if not ok:
            bad += 1
            print("BROKEN", page.relative_to(ROOT), link)
for page in pages:
    if page.resolve() not in {p.resolve() for p in linked}:
        print("No page links to", page.relative_to(ROOT))
print(f"{len(pages)} pages, {total} links, {bad} broken")
