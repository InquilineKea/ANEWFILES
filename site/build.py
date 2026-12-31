"""Build the project pages of the site.

    python3 site/build.py        (needs numpy, and `pip install markdown`)

The text of each page is in site/pages/. The charts are drawn here from the projects' own
result files, so a number on a page always matches its table. Three pages are made straight
from Markdown reports, so rebuild after editing those:
    twisted-kagome-simulators/analysis/README.md, twisted-kagome-simulators/agsci_tasks/RESULTS.md
    and github-repository-list/repository-catalog.json
"""
import csv
import hashlib
import html
import importlib.util
import json
import re
import statistics as st
from collections import Counter
from pathlib import Path

import markdown
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
REPO = "https://github.com/InquilineKea/small-experiments"

# Most work first, as on the landing page: name, address, folder
PROJECTS = [
    ("Twisted kagome simulators", "twisted-kagome-simulators/", "twisted-kagome-simulators"),
    ("Mouse brain cell atlas", "mouse-brain-cell-atlas/", "mouse-brain-cell-atlas"),
    ("Boston 311 complaints and pollution", "boston-311-complaints-and-pollution/", "boston-311-complaints-and-pollution"),
    ("Brain age games", "brain-age-games/about.html", "brain-age-games"),
    ("Biological age control simulator", "biological-age-control-simulator/about.html", "biological-age-control-simulator"),
    ("ChatGPT on elegance and aging: a review", "chatgpt-elegance-and-aging-review/", "chatgpt-elegance-and-aging-review"),
    ("Science agent team simulator", "science-agent-team-simulator/", "science-agent-team-simulator"),
    ("Materials that compute: a review", "materials-that-compute-review/", "materials-that-compute-review"),
    ("Human endothelial cell downloader", "human-endothelial-cell-downloader/", "human-endothelial-cell-downloader"),
    ("FOXO3 variant gene expression lookup", "foxo3-variant-gene-expression-lookup/", "foxo3-variant-gene-expression-lookup"),
    ("CR Society forum thread", "cr-society-forum-thread/", "cr-society-forum-thread"),
    ("List of public GitHub repositories", "github-repository-list/", "github-repository-list"),
]

# page address -> source file in site/pages/
PAGES = {
    "twisted-kagome-simulators/index.html": "kagome",
    "twisted-kagome-simulators/analysis/index.html": "kagome-checks",
    "twisted-kagome-simulators/agsci_tasks/index.html": "kagome-ai-scientist",
    "mouse-brain-cell-atlas/index.html": "atlas",
    "mouse-brain-cell-atlas/cell-types-by-region/index.html": "atlas-regions",
    "mouse-brain-cell-atlas/changes-with-age/index.html": "atlas-age",
    "mouse-brain-cell-atlas/cell-mixing-entropy/index.html": "atlas-entropy",
    "mouse-brain-cell-atlas/hippocampus-innervation/index.html": "atlas-innervation",
    "boston-311-complaints-and-pollution/index.html": "boston",
    "brain-age-games/about.html": "games",
    "biological-age-control-simulator/about.html": "control",
    "chatgpt-elegance-and-aging-review/index.html": "elegance",
    "science-agent-team-simulator/index.html": "agents",
    "materials-that-compute-review/index.html": "materials",
    "human-endothelial-cell-downloader/index.html": "endothelial",
    "foxo3-variant-gene-expression-lookup/index.html": "foxo3",
    "cr-society-forum-thread/index.html": "forum",
    "github-repository-list/index.html": "repositories",
}

SHELL = """<!doctype html>
<html lang="en">
<head>
<!-- Made by site/build.py from site/pages/{source}.html. Edit that file, not this one. -->
<meta charset="utf-8">
<title>{title} | Small experiments</title>
<meta name="viewport" content="width=device-width,initial-scale=1">
<meta name="description" content="{description}">
<link rel="icon" href="data:image/svg+xml,%3Csvg xmlns='http://www.w3.org/2000/svg' viewBox='0 0 32 32'%3E%3Crect width='32' height='32' rx='6' fill='%23c93a1e'/%3E%3Cpath d='M16 6 27 25H5z' fill='none' stroke='%23fff' stroke-width='2.5'/%3E%3C/svg%3E">
<link rel="preconnect" href="https://fonts.googleapis.com">
<link rel="preconnect" href="https://fonts.gstatic.com" crossorigin>
<link href="https://fonts.googleapis.com/css2?family=Schibsted+Grotesk:wght@400;500;700;800&display=swap" rel="stylesheet">
<link rel="stylesheet" href="{r}site/style.css?{version}">
</head>
<body>
<nav class="bar band" aria-label="Site"><div class="in"><a class="home" href="{r}index.html">Small experiments</a>{crumb}<a href="{r}index.html#projects">All projects</a><a href="{r}index.html#ties">How they connect</a></div></nav>
<main>
{body}
</main>
<footer class="band pad"><div class="in">
<h2>All the small experiments</h2>
<ul>
{projects}
</ul>
<p><a href="{code}">This project's files on GitHub</a><a href="{r}index.html">Front page</a><a href="https://thealexkchen.github.io/">More projects</a></p>
</div></footer>
</body>
</html>
"""


# ---------------------------------------------------------------- small helpers
def rows(path):
    return list(csv.DictReader(open(ROOT / path)))


def module(path, name):
    spec = importlib.util.spec_from_file_location(name, ROOT / path)
    m = importlib.util.module_from_spec(spec)
    import sys
    sys.modules[name] = m
    spec.loader.exec_module(m)
    return m


def bars(items, top=None, unit="", hot=()):
    """items: (label, value, text). Bars share one scale."""
    top = top or max(v for _, v, _ in items)
    out = []
    for i, (label, v, text) in enumerate(items):
        c = " hot" if i in hot else ""
        out.append(f'<span class="l{c}">{label}</span><span class="b{c}"><i style="width:calc({v / top:.4f} * (100% - 5.2em))"></i>{text}{unit}</span>')
    return '<div class="bars">' + "\n".join(out) + "</div>"


# ---------------------------------------------------------------- charts
def endothelial_by_division():
    names = {"MY": "Medulla", "P": "Pons", "MB": "Midbrain", "Isocortex": "Outer cortex", "TH": "Thalamus",
             "HPF": "Hippocampus", "OLF": "Olfactory areas", "HY": "Hypothalamus", "STR": "Striatum", "CB": "Cerebellum"}
    data = [(names[r["parcellation_division"]], float(r["pct"])) for r in
            rows("mouse-brain-cell-atlas/cell-types-by-region/results_endothelial_by_division.csv")
            if r["parcellation_division"] in names]
    return bars([(n, v, f"{v:.1f}%") for n, v in data], hot=(0, 1))


def two_denominators():
    data = rows("mouse-brain-cell-atlas/changes-with-age/results_aging_confound.csv")
    order = ["Smooth muscle", "Pericyte", "Astrocyte (NT)", "OPC", "Astrocyte (TE)", "Microglia", "Endothelial", "Border macrophage"]
    plain = {"Astrocyte (NT)": "Astrocytes, lower brain", "Astrocyte (TE)": "Astrocytes, upper brain", "OPC": "Oligodendrocyte precursors",
             "Pericyte": "Pericytes", "Endothelial": "Vessel lining cells", "Border macrophage": "Border macrophages"}
    by = {r["label_whole"]: r for r in data}
    pos = lambda v: (v + .75) / 1.35 * 100
    out = []
    for name in order:
        a, b = float(by[name]["clr_whole"]), float(by[name]["clr_nn"])
        hot = " hot" if float(by[name]["q_nn"]) < .05 else ""
        lo, hi = sorted((pos(a), pos(b)))
        out.append(f'<span class="l{hot}">{plain.get(name, name)}</span><span class="track"><s style="left:{pos(0):.1f}%"></s>'
                   f'<i style="left:{lo:.1f}%;width:{hi - lo:.1f}%"></i><b class="was" style="left:{pos(a):.1f}%"></b><b style="left:{pos(b):.1f}%"></b></span>')
    return ('<div class="key"><span class="ring">Share of all cells: misleading</span><span>Share of non-neurons: corrected</span></div>'
            '<div class="bars">' + "\n".join(out) + '<span></span><span class="ends"><span>Falls with age</span><span>Rises with age</span></span></div>')


def entropy_by_subfield():
    data = [("Dentate gyrus", .886), ("CA3", .975), ("CA2", 1.122), ("CA1", 1.205), ("Lateral entorhinal cortex", 1.554)]
    return bars([(n, v, f"{v:.2f}") for n, v in data], hot=(0,))


def entropy_dots(scope):
    data = [r for r in rows("mouse-brain-cell-atlas/cell-mixing-entropy/results_entropy_aging.csv") if r["scope"] == scope]
    out, y = [], lambda v: (v - 1.1) / 2 * 100
    for age, x, cls in (("adult", 27, "young"), ("aged", 73, "old")):
        vals = [float(r["entropy"]) for r in data if r["age"] == age]
        for i, v in enumerate(vals):
            out.append(f'<b class="{cls}" style="left:{x + (i * 37 % 29 - 14) * .85:.1f}%;bottom:{y(v):.1f}%"></b>')
        out.append(f'<hr style="left:{x - 17}%;width:34%;bottom:{y(st.median(vals)):.1f}%">')
    return f'<div class="plot">{"".join(out)}</div><div class="ends" style="justify-content:space-around"><span>Young adult</span><span>Old</span></div>'


def excitation():
    names = {"DG": "Dentate gyrus", "CA3": "CA3", "CA2": "CA2", "CA1": "CA1", "SUB": "Subiculum",
             "ENTm": "Entorhinal, medial", "ENTl": "Entorhinal, lateral"}
    by = {r["FTU"]: float(r["EI_ratio"]) for r in rows("mouse-brain-cell-atlas/hippocampus-innervation/results_ftu_intrinsic.csv")}
    return bars([(n, by[k], f"{by[k]:.1f}") for k, n in names.items()], hot=(0,))


def distances():
    names = {"DG": "Dentate gyrus", "CA3": "CA3", "CA2": "CA2", "CA1": "CA1", "SUB": "Subiculum",
             "ENTm": "Entorhinal, medial", "ENTl": "Entorhinal, lateral"}
    mods = [("Chol", "Acetyl&shy;choline"), ("Dopa", "Dopa&shy;mine"), ("Sero", "Sero&shy;tonin"), ("Nora", "Noradren&shy;aline"), ("Hist", "Hista&shy;mine")]
    by = {r["FTU"]: r for r in rows("mouse-brain-cell-atlas/hippocampus-innervation/results_ftu_extrinsic.csv")}
    out = ["<table class='heat'><thead><tr><th></th>" + "".join(f"<th>{n}</th>" for _, n in mods) + "</tr></thead><tbody>"]
    for k, n in names.items():
        cells = ""
        for m, _ in mods:
            v = float(by[k][f"d_{m}_median_mm"])
            cells += f'<td style="background:color-mix(in srgb,var(--mark) {v / 4 * 62:.0f}%,var(--bg))">{v:.1f}</td>'
        out.append(f"<tr><th>{n}</th>{cells}</tr>")
    return "".join(out) + "</tbody></table>"


def boston_kinds():
    plain = {"Residential Trash out Illegally": "Trash put out illegally", "Dead Animal Pickup": "Dead animals", "Needle Cleanup": "Needles",
             "Rodent Activity": "Rodents", "Illegal Dumping": "Illegal dumping", "Graffiti Removal": "Graffiti"}
    n = Counter(r["service_name"] for r in rows("boston-311-complaints-and-pollution/311_environmental.csv"))
    return bars([(plain[k], v, str(v)) for k, v in n.most_common()], hot=(0,))


def boston_links():
    B = "boston-311-complaints-and-pollution/"
    num = lambda f, k: np.array([float(r[k]) for r in rows(B + f)])
    r = lambda f, a, b: float(np.corrcoef(num(f, a), num(f, b))[0, 1])
    data = [("Racial diversity", r("diversity_zip_table.csv", "shannon", "complaint_count")),
            ("Traffic", r("massgis_aqs_table.csv", "aadt", "count_311")),
            ("Poverty", r("income_zip_table.csv", "poverty_pct", "complaint_count")),
            ("Racial diversity, per resident", r("diversity_zip_table.csv", "shannon", "complaints_per_1k")),
            ("Income", r("income_zip_table.csv", "median_income", "complaint_count"))]
    pos = lambda v: (v + .5) * 100
    out = []
    for name, v in data:
        a, b = sorted((pos(0), pos(v)))
        out.append(f'<span class="l">{name}</span><span class="track"><s class="edge" style="left:{pos(-.404):.1f}%"></s>'
                   f'<s class="edge" style="left:{pos(.404):.1f}%"></s><s style="left:50%"></s>'
                   f'<i style="left:{a:.1f}%;width:{b - a:.1f}%"></i><b style="left:{pos(v):.1f}%"></b></span>'
                   f'<span class="v">{"−" if v < 0 else "+"}{abs(v):.2f}</span>')
    return ('<div class="bars links">' + "\n".join(out) +
            '<span></span><span class="ends"><span>Fewer complaints</span><span>More complaints</span></span><span></span></div>')


def boston_scatter():
    data = rows("boston-311-complaints-and-pollution/income_zip_table.csv")
    out = []
    for r in data:
        x, y = (float(r["income_k"]) - 25) / 155 * 100, float(r["complaint_count"]) / 54 * 100
        out.append(f'<b style="left:{x:.1f}%;bottom:{y:.1f}%" title="{r["zip"]}: {float(r["complaint_count"]):.0f} complaint{"" if float(r["complaint_count"]) == 1 else "s"}, median income ${float(r["median_income"]):,.0f}"></b>')
        if r["zip"] in ("02118", "02114"):
            out.append(f'<em style="left:{x:.1f}%;bottom:{y:.1f}%">{r["zip"]}</em>')
    return f'<div class="plot">{"".join(out)}</div><div class="ends"><span>$25,000</span><span>Median household income</span><span>$180,000</span></div>'


def turns():
    m = module("science-agent-team-simulator/prototype.py", "prototype")
    ts = m.tasks()
    names = [("fixed", "Always the same one"), ("random", "Pick at random"), ("round_robin", "Take turns in order"),
             ("context", "Whoever is needed most"), ("adaptive", "Needed most, with some chance")]
    out = []
    for mode, label in names:
        res = m.Ecosystem(mode=mode)
        cov = res.run(ts)["coverage"]
        k = {"causal": 0, "spectral": 1, "experimental": 2, "structural": 3}
        cells = "".join(f'<u class="k{k[h["active"]]}"></u>' for h in res.history)
        out.append(f'<div class="turn"><p><b>{label}</b><span>{cov * 100:.0f}%</span></p><div class="strip">{cells}</div></div>')
    return "".join(out)


def team_data():
    rng = np.random.default_rng(9)
    x = rng.uniform(-2, 2, 240)
    noise = rng.normal(0, .07, 240)
    return json.dumps({"x": [round(float(v), 5) for v in x], "e": [round(float(v), 5) for v in noise]}, separators=(",", ":"))


def age_table():
    m = module("human-endothelial-cell-downloader/hsapdv_age.py", "hsapdv_age")
    kinds = {"exact_year": "Exact", "range_midpoint": "Middle of a range", "decade_midpoint": "Middle of a decade", "pcw": "Exact week",
             "carnegie_APPROX": "Approximate", "coarse_adult_VERY_IMPRECISE": "Too vague to use as a point"}
    out = ["<table><thead><tr><th>What the study wrote</th><th class='n'>Age in years</th><th>How exact</th></tr></thead><tbody>"]
    for label in ("Carnegie stage 13", "20 post-conception week human stage", "third decade human stage", "45-year-old human stage",
                  "45-49 year-old stage", "human adult stage"):
        a = m.parse_development_stage(label)
        years = f"{a.years:.2f}".rstrip("0").rstrip(".").replace("-", "−")
        out.append(f'<tr><td>{label}</td><td class="n">{years}</td><td>{kinds[a.precision]}</td></tr>')
    return "".join(out) + "</tbody></table>"


def chrom(position):
    """Place on the FOXO3 map, in percent, from 104.6 to 109.8 million."""
    return round((position / 1e6 - 104.6) / 5.2 * 100, 2)


def forum_months():
    t = (ROOT / "cr-society-forum-thread/crsociety_forum_thread.txt").read_text()
    n = Counter(re.findall(r"^--- Post #.*\[(\d{4}-\d\d)", t, re.M))
    months = [f"{y}-{m:02d}" for y in (2024, 2025, 2026) for m in range(1, 13)]
    months = months[5:20]
    names = "Jan Feb Mar Apr May Jun Jul Aug Sep Oct Nov Dec".split()
    return "".join(f'<span title="{names[int(k[5:]) - 1]} {k[:4]}: {n[k]} posts"><i style="height:{n[k] / 33 * 100:.0f}%"></i><small>{names[int(k[5:]) - 1]}</small></span>' for k in months)


def repositories():
    data = json.load(open(ROOT / "github-repository-list/repository-catalog.json"))["repositories"]
    out, cats = [], []
    for r in data:
        if r["category"] not in cats:
            cats.append(r["category"])
    for c in cats:
        items = [r for r in data if r["category"] == c]
        out.append(f'<h2>{html.escape("Not sorted yet" if c == "Needs subject review" else c)}</h2><ul class="kinds">')
        for r in items:
            text = r.get("summary") or r.get("description") or ""
            if re.search(r"needs? (a |an )?(project|scope|subject|purpose)|purpose needs|replace generic|review|confirm deployment", text, re.I):
                text = r.get("description") or ""
            text = re.sub(r":[a-z_]+:\s*", "", text).strip()
            text = text[0].upper() + text[1:] if len(text) > 1 else ""
            if text and text[-1] not in ".!?":
                text += "."
            fork = " A fork of another project." if r.get("fork") else ""
            out.append(f'<li><h3><a href="https://github.com/InquilineKea/{r["name"]}">{html.escape(r["name"])}</a></h3><p>{(html.escape(text) + fork).strip()}</p></li>')
        out.append("</ul>")
    return "\n".join(out)


# ---------------------------------------------------------------- Markdown reports
def github_slug(text, sep="-"):
    text = re.sub(r"<[^>]+>", "", html.unescape(text)).strip().lower()
    return re.sub(r"[^\w\- ]", "", text).replace(" ", "-")


def report(path, links=None, skip_title=True):
    """Turn a Markdown report into page HTML, with links pointed at pages of this site."""
    text = (ROOT / path).read_text()
    if skip_title:
        text = re.sub(r"\A# .*\n", "", text)
    md = markdown.Markdown(extensions=["tables", "fenced_code", "toc", "sane_lists"], extension_configs={"toc": {"slugify": github_slug}})
    # GitHub starts a table or list without an empty line above it; python-markdown needs one.
    text = re.sub(r"(?m)^([^|\n\-*].*)\n(\|)", r"\1\n\n\2", text)
    text = re.sub(r"(?m)^([^\s\-|#>*\d].*)\n(- |\* |1\. )", r"\1\n\n\2", text)
    body = md.convert(text)
    body = body.replace("<table>", '<div class="scroll"><table>').replace("</table>", "</table></div>")
    base = Path(path).parent

    def fix(m):
        href = m.group(1)
        if re.match(r"https?:|#", href):
            return m.group(0)
        target = (base / href.split("#")[0]).as_posix()
        target = Path(*[p for p in _norm(target)]).as_posix()
        return f'href="{REPO}/blob/main/{target}{"#" + href.split("#")[1] if "#" in href else ""}"'

    body = re.sub(r'href="([^"]+)"', fix, body)
    toc = "".join(f'<li><a href="#{t["id"]}">{t["name"]}</a></li>' for t in _flat(md.toc_tokens) if t["level"] == 2)
    return body, toc


def _flat(tokens):
    for t in tokens:
        yield t
        yield from _flat(t["children"])


def _norm(p):
    out = []
    for part in p.split("/"):
        if part == "..":
            out.pop()
        elif part != ".":
            out.append(part)
    return out


# ---------------------------------------------------------------- pages
def build():
    # A new address for each version of the styles, so browsers never mix an old one with a new page.
    version = hashlib.sha1((ROOT / "site/style.css").read_bytes()).hexdigest()[:8]
    for address, source in PAGES.items():
        depth = address.count("/")
        r = "../" * depth
        text = (ROOT / "site/pages" / f"{source}.html").read_text()
        head, body = text.split("\n---\n", 1)
        meta = dict(line.split(": ", 1) for line in head.strip().splitlines())
        scope = dict(globals(), r=r, blob=f"{REPO}/blob/main/", tree=f"{REPO}/tree/main/")
        body = re.sub(r"\{\{(.+?)\}\}", lambda m: str(eval(m.group(1), scope)), body, flags=re.S)
        folder = address.split("/")[0]
        projects = []
        for name, url, f in PROJECTS:
            here = ' aria-current="page"' if f == folder else ""
            projects.append(f'<li><a href="{r}{url}{"index.html" if url.endswith("/") else ""}"{here}>{name}</a></li>')
        crumb = f'<a href="{meta["parent"].split(" | ")[1]}">{meta["parent"].split(" | ")[0]}</a>' if "parent" in meta else ""
        page = SHELL.format(source=source, title=meta["title"], description=html.escape(meta["description"]), r=r, version=version, body=body.strip(),
                            crumb=crumb, projects="\n".join(projects), code=f"{REPO}/tree/main/{folder}")
        (ROOT / address).write_text(page)
        print(f"{address:70s} {len(page) // 1000:4d} kB")


if __name__ == "__main__":
    build()
