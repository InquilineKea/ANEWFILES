"""Write dist/<page>/index.html for publishing: each page with gl3d.js inlined, so it is one self-contained file."""
from pathlib import Path

ROOT = Path(__file__).parent
TAG = '<script src="gl3d.js"></script>'
lib = (ROOT / "gl3d.js").read_text()
for page in ("twisted-kagome-weyl-hyperlattice", "twisted-kagome-moire-bands"):
    html = (ROOT / f"{page}.html").read_text()
    assert html.count(TAG) == 1 and "</script" not in lib
    out = ROOT / "dist" / page / "index.html"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(html.replace(TAG, "<script>\n" + lib + "</script>"))
    print(out, out.stat().st_size // 1024, "KB")
