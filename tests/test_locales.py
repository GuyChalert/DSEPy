"""Every locale has en's GUI keys with the same placeholders (U1, dev/SPEC.md §5)."""
import json
import re
from pathlib import Path

import pytest

LOCALES = Path(__file__).resolve().parent.parent / "locales"
# Upstream DSEPy gap (present at 54b7abc, only en + es have them); not fixed by s43, see U107.
KNOWN_UPSTREAM_GAPS = {"dialog.active_cloud_changed", "log.active_cloud_changed"}
_PH = re.compile(r"\{[^{}]*\}|%[sd]")


def _messages(path):
    return json.loads(path.read_text(encoding="utf-8"))["messages"]


EN = _messages(LOCALES / "en.json")
FILES = sorted(p for p in LOCALES.glob("*.json") if p.name != "en.json")


@pytest.mark.parametrize("path", FILES, ids=lambda p: p.stem)
def test_locale_has_en_keys_and_placeholders(path):
    msgs = _messages(path)
    missing = set(EN) - set(msgs) - KNOWN_UPSTREAM_GAPS
    assert not missing, f"{path.name} missing {sorted(missing)}"
    bad = [k for k in EN if k in msgs and sorted(_PH.findall(EN[k])) != sorted(_PH.findall(msgs[k]))]
    assert not bad, f"{path.name} placeholder mismatch {bad}"
