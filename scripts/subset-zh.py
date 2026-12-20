# /// script
# requires-python = ">=3.11"
# dependencies = ["fonttools", "brotli"]
# ///
"""Bake the Simplified Chinese web font: LXGW WenKai Medium, cut down to the
characters the site actually sets in lang="zh-Hans" / "zh-CN" spans.

    uv run scripts/subset-zh.py

Re-run after adding Chinese text to a page. The full font (~25 MB) is
downloaded once to ~/.cache/runeblaze-fonts; only the subset is committed.
The OFL's additional permission allows WOFF2 subsets for web delivery.
"""
import re
import urllib.request
from pathlib import Path

from fontTools import subset

VERSION = "v1.530"
URL = f"https://github.com/lxgw/LxgwWenKai/releases/download/{VERSION}/LXGWWenKai-Medium.ttf"
ROOT = Path(__file__).resolve().parent.parent
CACHE = Path.home() / ".cache" / "runeblaze-fonts" / f"LXGWWenKai-Medium-{VERSION}.ttf"
OUT = ROOT / "public" / "fonts" / "lxgw-wenkai-zh.woff2"

# common full-width punctuation, so a new sentence does not fall back for a comma
PUNCT = "，。、：；！？“”‘’（）《》「」『』—…·"

def site_chars() -> str:
    spans = re.compile(r'lang="zh-(?:Hans|CN)"[^>]*>([^<]*)')
    chars = set(PUNCT)
    for f in (ROOT / "src").rglob("*"):
        if f.suffix in {".mdx", ".md", ".astro"}:
            for text in spans.findall(f.read_text(encoding="utf-8")):
                # Latin and digits stay in Iosevka; keep only CJK and full-width forms
                chars |= {c for c in text if ord(c) >= 0x2E80}
    return "".join(sorted(chars))

def main() -> None:
    if not CACHE.exists():
        CACHE.parent.mkdir(parents=True, exist_ok=True)
        print(f"downloading {URL}")
        urllib.request.urlretrieve(URL, CACHE)
    text = site_chars()
    opts = subset.Options()
    opts.flavor = "woff2"
    opts.layout_features = ["*"]
    font = subset.load_font(str(CACHE), opts)
    sub = subset.Subsetter(opts)
    sub.populate(text=text)
    sub.subset(font)
    missing = [c for c in text if ord(c) not in font.getBestCmap()]
    subset.save_font(font, str(OUT), opts)
    print(f"{len(text)} chars -> {OUT.relative_to(ROOT)} ({OUT.stat().st_size / 1024:.1f} KB)")
    if missing:
        print("not in the font:", "".join(missing))

if __name__ == "__main__":
    main()
