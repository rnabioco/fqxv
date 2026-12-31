"""Shared by the binding tests."""

import os
import pathlib
import shutil

import pytest

REPO_ROOT = pathlib.Path(__file__).resolve().parents[3]


@pytest.fixture(scope="session")
def fqxv_cli():
    """The fqxv CLI binary: FQXV_BIN, then PATH, then a built target/. Skips the
    test if there is none."""
    env = os.environ.get("FQXV_BIN")
    if env:
        return env
    found = shutil.which("fqxv")
    if found:
        return found
    for profile in ("release", "debug"):
        cand = REPO_ROOT / "target" / profile / "fqxv"
        if cand.exists():
            return str(cand)
    pytest.skip("fqxv CLI not found (set FQXV_BIN or build the workspace)")
