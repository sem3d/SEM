"""Console-script wrappers for legacy modules without a ``main`` function."""

from __future__ import annotations

import runpy


def compute_pml_length() -> None:
    """Run the PML-length calculator with the command-line arguments provided."""
    runpy.run_module("pysem.compute_pml_length", run_name="__main__")
