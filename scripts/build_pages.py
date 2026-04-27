#!/usr/bin/env python3
from pathlib import Path
import shutil


ROOT = Path(__file__).resolve().parent.parent
DIST = ROOT / "dist"
PPT = ROOT / "ppt.html"


def main():
    if not PPT.exists():
        raise SystemExit("Missing ppt.html in repository root.")

    if DIST.exists():
        shutil.rmtree(DIST)
    DIST.mkdir(parents=True)

    ppt_content = PPT.read_text(encoding="utf-8")
    (DIST / "index.html").write_text(ppt_content, encoding="utf-8")
    (DIST / "ppt.html").write_text(ppt_content, encoding="utf-8")
    (DIST / ".nojekyll").write_text("", encoding="utf-8")


if __name__ == "__main__":
    main()
