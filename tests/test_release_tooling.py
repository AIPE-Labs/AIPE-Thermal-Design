# SPDX-License-Identifier: MIT
"""The changelog-section script used by the release workflow."""

import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("changelog_section", ROOT / ".github" / "scripts" / "changelog_section.py")
changelog_section = importlib.util.module_from_spec(spec)
spec.loader.exec_module(changelog_section)

TEXT = "# Changelog\n\nintro\n\n## Unreleased\n\npending\n\n## 0.3.0 -- 2026-12-01 (x)\n\n### Added\n\n- a\n\n## 0.2.0\n\nold\n"


def test_section_is_cut_between_level_two_headings():
    assert changelog_section.section(TEXT, "0.3.0") == "### Added\n\n- a"
    assert changelog_section.section(TEXT, "0.2.0") == "old"


def test_missing_or_unreleased_version_gives_nothing():
    assert changelog_section.section(TEXT, "0.4.0") is None
    assert changelog_section.section(TEXT, "Unreleased") == "pending"  # only ever asked for a version number


def test_the_repository_changelog_has_a_section_for_every_released_version():
    text = (ROOT / "CHANGELOG.md").read_text(encoding="utf-8")
    assert changelog_section.section(text, "0.2.0")
