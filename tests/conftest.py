"""Test set-up for the basic tools: a temporary data folder, no GitHub, and MISTER PLIS loading these tools from this
folder (``tool_folders``), as a server loads them from its copy of this repository."""

import os
import sys
import tempfile
from pathlib import Path

os.environ.setdefault("MISTER_PLIS_DATA_DIR", tempfile.mkdtemp(prefix="mister_plis_basic_test_"))
# set up already (as if "Skip for now" was pressed on the setup page): a new server's pages lead to /setup instead
_lab = Path(os.environ["MISTER_PLIS_DATA_DIR"]) / "lab.json"
if not _lab.exists():
    _lab.write_text('{"format": 1, "state": "skipped"}', encoding="utf-8")
os.environ.setdefault("MISTER_PLIS_MODULE_INVENTORY_REPO", "")
os.environ.setdefault("MISTER_PLIS_MODULE_NOTEBOOK_REPO", "")
os.environ.setdefault("MISTER_PLIS_FETCH_TOOL_SOURCES", "0")
os.environ.setdefault("MISTER_PLIS_SERVER_NAMES", "testserver")  # the name FastAPI's TestClient uses
HERE = Path(__file__).resolve().parents[1]  # this repository
os.environ.setdefault("MISTER_PLIS_TOOL_FOLDERS", str(HERE))
sys.path.insert(0, str(Path(__file__).resolve().parent))  # so test files can `from conftest import …`

import pytest  # noqa: E402

# what the tests' registry.load() takes: these tools, under a package name of their own (they import each other
# relatively, so any name works)
FOLDER = {"name": "basic", "package": "basic_tools", "path": HERE, "url": "", "commit": ""}


@pytest.fixture(scope="session", autouse=True)
def open_server():
    """A server without an account sends every page to /login (MISTER PLIS 0.35.0+, access.first_account_needed): the
    tests use it without accounts, as MISTER PLIS's own conftest.py does."""
    from mister_plis import access

    import mister_plis.app  # noqa: F401  (sets access.needs_accounts, which this replaces)

    access.needs_accounts = lambda: False
    yield


@pytest.fixture(scope="session")
def client():
    """MISTER PLIS with these tools, as people use it (pages, API, translations)."""
    from fastapi.testclient import TestClient

    from mister_plis.app import app

    with TestClient(app) as c:
        c.cookies.set("lang", "en")
        yield c


@pytest.fixture
def polish(client):
    client.cookies.set("lang", "pl")
    yield client
    client.cookies.set("lang", "en")
