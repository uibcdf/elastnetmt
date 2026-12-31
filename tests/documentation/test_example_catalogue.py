"""Check the paths from user-facing recipes to their source examples."""

import json
import re
from pathlib import Path

ROOT = Path(__file__).parents[2]
COOKBOOK = ROOT / "docs/contents/user/cookbook"
CATALOGUE = ROOT / "devguide/examples.md"


def test_cookbook_sources_are_executable_and_listed():
    index = (COOKBOOK / "index.md").read_text()
    catalogue = CATALOGUE.read_text()
    for path in COOKBOOK.glob("*.ipynb"):
        assert path.stem in index.splitlines()
        assert f"]({path.name})" in index
        assert str(path.relative_to(ROOT)) in catalogue
        cells = json.loads(path.read_text())["cells"]
        assert cells[0]["cell_type"] == "markdown"
        code = [cell for cell in cells if cell["cell_type"] == "code"]
        assert code and all(
            cell["execution_count"] is None and cell["outputs"] == [] for cell in code
        )
        for cell in code:
            compile("".join(cell["source"]), str(path), "exec")


def test_source_examples_and_catalogue_links_resolve():
    catalogue = CATALOGUE.read_text()
    links = re.findall(r"\]\(([^ )]+)\)", catalogue)
    local = {x.split("#")[0] for x in links if "://" not in x}
    for path in (ROOT / "examples").iterdir():
        if path.suffix in {".py", ".ipynb"}:
            assert f"../examples/{path.name}" in local
    for path in local:
        assert (CATALOGUE.parent / path).is_file(), path
