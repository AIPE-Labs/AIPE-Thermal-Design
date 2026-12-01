"""Print the CHANGELOG.md section of one version; exit 1 when there is none.

Usage: python .github/scripts/changelog_section.py 0.3.0 [CHANGELOG.md]

A section starts at a level-2 heading whose first word is the version (``## 0.3.0`` or
``## 0.3.0 -- 2026-12-01 ...``) and ends before the next level-2 heading.
"""

from __future__ import annotations

import sys
from pathlib import Path


def section(text: str, version: str) -> str | None:
    lines = text.splitlines()
    start = None
    for index, line in enumerate(lines):
        if line.startswith("## "):
            if start is not None:
                return "\n".join(lines[start:index]).strip()
            words = line[3:].split()
            if words and words[0].lstrip("v") == version:
                start = index + 1
    return "\n".join(lines[start:]).strip() if start is not None else None


def main(argv: list[str]) -> int:
    if len(argv) < 2:
        print(__doc__, file=sys.stderr)
        return 2
    body = section(Path(argv[2] if len(argv) > 2 else "CHANGELOG.md").read_text(encoding="utf-8"), argv[1])
    if not body:
        return 1
    print(body)
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
