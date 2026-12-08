# SPDX-License-Identifier: MIT
"""The capability manifest (aipe.yaml) and the README agree with the package metadata, and the evidence files exist."""

from pathlib import Path

import pytest
import yaml

import aipe_thermal

ROOT = Path(__file__).resolve().parents[1]
REQUIRED_KEYS = ["schema_version", "id", "name", "type", "domains", "description", "status", "maturity", "repository", "license",
                 "capabilities", "inputs", "outputs", "dependencies", "compatibility", "tools", "connectors", "validation", "documentation"]


@pytest.fixture(scope="module")
def manifest() -> dict:
    return yaml.safe_load((ROOT / "aipe.yaml").read_text(encoding="utf-8"))


def test_identity_and_required_keys(manifest):
    assert all(key in manifest for key in REQUIRED_KEYS)
    assert manifest["schema_version"] == "0.1.0" and manifest["id"] == "aipe.thermal-design" and manifest["type"] == "tool"
    assert manifest["repository"] == "https://github.com/AIPE-Labs/AIPE-Thermal-Design"
    assert manifest["license"] == "MIT"
    ext = manifest["extensions"]["aipe.thermal-design"]
    assert ext["package"] == f"aipe-thermal {aipe_thermal.__version__}" and ext["python_package"] == "aipe_thermal"
    assert ext["heatsink_model_version"] == aipe_thermal.heatsink.__version__
    assert manifest["compatibility"] == {"core": "0.2.x", "engineering_state": "0.2.x", "integration": "mapped"}


def test_capabilities_cover_the_required_areas(manifest):
    caps = set(manifest["capabilities"])
    assert {"thermal-system-evaluation", "junction-temperature-ripple", "operating-set-thermal-evaluation",
            "thermal-network-steady-state", "thermal-network-transient-foster-cauer", "electrothermal-iteration",
            "cooling-concept-comparison", "heatsink-correlation-model", "heatsink-pareto-optimisation",
            "heatsink-stage-a-screening", "thermal-design-constraints"} <= caps
    for tool in manifest["tools"]:
        assert set(tool["capabilities"]) <= caps
        assert tool["licence_class"] == "open_source" and not tool["optional"]


def test_evidence_and_documentation_paths_exist(manifest):
    assert manifest["validation"]["status"] == "tested"
    for ref in manifest["validation"]["evidence"] + manifest["documentation"]:
        assert (ROOT / ref).is_file(), ref
    assert any("No CFD, FEM or measured" in limit for limit in manifest["validation"]["limitations"])


def test_readme_states_the_package_version_and_the_licence():
    readme = (ROOT / "README.md").read_text(encoding="utf-8")
    assert f"Version: {aipe_thermal.__version__}" in readme
    assert "License: MIT" in readme and "LICENSES.md" not in readme
    assert (ROOT / "LICENSE").read_text(encoding="utf-8").startswith("MIT License")
    assert "Developer: Fulong Li" in readme and "Status: Prototype" in readme


def test_readme_and_agents_snippets_run_as_written():
    import json
    import re

    from aipe_thermal import system as sy

    readme = (ROOT / "README.md").read_text(encoding="utf-8")
    exec(re.search(r"```python\n(.*?)```", readme, re.S).group(1), {})
    agents = (ROOT / "AGENTS.md").read_text(encoding="utf-8")
    spec = json.loads(re.search(r"```json\n(.*?)```", agents, re.S).group(1))
    assert sy.evaluate_from_dict(spec)["summary"]["tj_max_peak_C"] > sy.evaluate_from_dict(spec)["summary"]["tj_max_mean_C"]
    import os

    cwd = os.getcwd()
    os.chdir(ROOT)  # the AGENTS.md Python example uses a path relative to the repository root
    try:
        exec(re.search(r"```python\n(.*?)```", agents, re.S).group(1), {})
    finally:
        os.chdir(cwd)
    for command in re.findall(r"^aipe-thermal (\S+)", readme, re.M):
        assert f"`{command}" in agents or f"aipe-thermal {command}" in agents, command


def test_quickstart_and_tasks_name_real_commands_and_capabilities(manifest):
    from aipe_thermal import cli

    quick = manifest["quickstart"]
    assert f"AIPE-Thermal-Design@v{aipe_thermal.__version__}" in quick["install"] and "\n" not in quick["install"]
    parser = cli.build_parser()
    for key in ("self_test", "first_command"):
        words = quick[key].split()
        assert words[0] == "aipe-thermal" and parser.parse_args(words[1:]).command == words[1]  # the subcommand exists
    assert all(entry["url"].startswith("https://") for entry in quick["entry_points"])
    capabilities = set(manifest["capabilities"])
    for task in manifest["tasks"]:
        assert task["capability"] in capabilities and 8 <= len(task["task"]) <= 160 and "|" not in task["task"]
        assert manifest["id"] not in task.get("next", [])
    assert len({task["task"] for task in manifest["tasks"]}) == len(manifest["tasks"])
