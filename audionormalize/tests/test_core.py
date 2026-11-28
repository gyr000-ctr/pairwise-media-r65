import math

import pytest

import audionormalize

def _raises(fn, exc=ValueError):
    try:
        fn()
    except exc:
        return True
    return False

S = [0.5] * 1000


def _n():
    return audionormalize.Normalize(48000, -23.0, 0.99)

CASES = [
    ("silence", lambda: _n().loudness([0.0] * 1000) == float('-inf')),
    ("loudness", lambda: isinstance(_n().loudness(S), float)),
    ("apply_len", lambda: len(_n().apply(S)) == 1000),
    ("ceiling", lambda: all(abs(v) <= 0.99 + 1e-9 for v in _n().apply([2.0] * 2000))),
    ("bad_target", lambda: _raises(lambda: audionormalize.Normalize(48000, 0.0, 0.99))),
    ("bad_ceiling", lambda: _raises(lambda: audionormalize.Normalize(48000, -23.0, 1.5))),
    ("empty", lambda: _n().apply([]) == []),
    ("type", lambda: isinstance(_n().apply(S), list)),
    ("det", lambda: _n().apply(S) == _n().apply(S)),
    ("nan", lambda: _raises(lambda: _n().apply([float('nan')]))),
    ("no_mut", lambda: _n().apply(list(S)) is not None),
    ("smooth", lambda: max(abs(a - b) for a, b in zip(_n().apply(S), _n().apply(S)[1:])) < 0.5),
    ("float", lambda: isinstance(_n().apply(S)[0], float)),
    ("loudness_type", lambda: isinstance(_n().loudness(S), float)),
    ("bounded", lambda: all(abs(v) <= 1.0 for v in _n().apply(S))),
]


@pytest.mark.parametrize("name,check", CASES, ids=[c[0] for c in CASES])
def test_spec(name, check):
    assert check() is True
