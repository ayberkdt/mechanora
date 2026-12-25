"""The policy of ``_anchors.path_dependent``: enforced in the reference environment, a reported xfail elsewhere."""
from __future__ import annotations

import _anchors
import pytest


@pytest.mark.parametrize("reference", [True, False])
def test_checks_that_hold_pass_everywhere(monkeypatch: pytest.MonkeyPatch, reference: bool) -> None:
    monkeypatch.setattr(_anchors, "is_reference", lambda: reference)
    _anchors.path_dependent({"a": True, "b": True}, "why")


def test_a_miss_fails_in_the_reference_environment(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(_anchors, "is_reference", lambda: True)
    with pytest.raises(AssertionError, match="b"):
        _anchors.path_dependent({"a": True, "b": False}, "why")


def test_a_miss_is_an_xfail_elsewhere(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(_anchors, "is_reference", lambda: False)
    with pytest.raises(pytest.xfail.Exception, match="b missed outside the reference environment: why"):
        _anchors.path_dependent({"a": True, "b": False}, "why")
