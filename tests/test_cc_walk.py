"""cc_walk.CCWalk must kill the CloudCompare it started (its own PID) when its window never shows."""
import sys
from pathlib import Path

import pytest

pytest.importorskip("pywinauto")
sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parent / "walks"))
import cc_walk  # noqa: E402


def test_walk_kills_own_pid_when_window_never_shows(monkeypatch, tmp_path):
    proc, killed = object(), []
    monkeypatch.setattr(cc_walk, "BENCH_DIR", tmp_path)
    monkeypatch.setattr(cc_walk.subprocess, "run", lambda *a, **k: type("R", (), {"stdout": ""})())
    monkeypatch.setattr(cc_walk, "start_cc", lambda args, **k: proc)
    monkeypatch.setattr(cc_walk, "stop_cc", killed.append)

    def no_window(*a, **k):
        raise TimeoutError("no window")
    monkeypatch.setattr(cc_walk, "wait_window", no_window)
    with pytest.raises(TimeoutError):
        cc_walk.CCWalk("t", tmp_path / "c.ply")
    assert killed == [proc]
