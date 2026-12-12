"""Import the package and the required native extension in a clean interpreter."""

import subprocess
import sys


def test_elastnetmt_import():
    result = subprocess.run(
        [
            sys.executable,
            "-c",
            "import elastnetmt; from elastnetmt import _rust; assert _rust.NUM_THREADS == 1",
        ],
        capture_output=True,
        text=True,
        timeout=120,
    )
    assert result.returncode == 0, result.stdout + result.stderr
