"""Every locale has en's GUI keys with the same placeholders (U1, U107/U108 answered: no allowlist, dev/SPEC.md §5).
Uses en as reference, so a key only in another locale (as es had, U108) is not flagged; en got those keys in s61."""
import json
import re
from pathlib import Path

import pytest

LOCALES = Path(__file__).resolve().parent.parent / "locales"
_PH = re.compile(r"\{[^{}]*\}|%[sd]")


def _messages(path):
    return json.loads(path.read_text(encoding="utf-8"))["messages"]


EN = _messages(LOCALES / "en.json")
FILES = sorted(p for p in LOCALES.glob("*.json") if p.name != "en.json")


@pytest.mark.parametrize("path", FILES, ids=lambda p: p.stem)
def test_locale_has_en_keys_and_placeholders(path):
    msgs = _messages(path)
    missing = set(EN) - set(msgs)
    assert not missing, f"{path.name} missing {sorted(missing)}"
    bad = [k for k in EN if k in msgs and sorted(_PH.findall(EN[k])) != sorted(_PH.findall(msgs[k]))]
    assert not bad, f"{path.name} placeholder mismatch {bad}"
