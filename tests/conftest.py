import sys

import pytest


@pytest.fixture
def fake_phyml(tmp_path):
    executable = tmp_path / "fake_phyml"
    executable.write_text(
        f"""#!{sys.executable}
import pathlib
import sys

input_path = pathlib.Path(sys.argv[sys.argv.index("-i") + 1])
lines = input_path.read_text().splitlines()
count = int(lines[0].split()[0])
identifiers = [line[:10].strip() for line in lines[1 : count + 1]]
tree = "(" + ",".join(f"{{name}}:0.01" for name in identifiers) + ");"
(input_path.parent / (input_path.name + "_phyml_tree.txt")).write_text(tree)
""",
        encoding="utf-8",
    )
    executable.chmod(0o755)
    return executable
