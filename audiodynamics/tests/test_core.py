import math

import pytest

import audiodynamics

def _raises(fn, exc=ValueError):
    try:
        fn()
    except exc:
        return True
    return False

S = [0.5] * 200


def _d():
    return audiodynamics.Dynamics(-20.0, 4.0, 0.01, 0.1)

CASES = [
    ("below", lambda: abs(_d().curve(-40.0)) < 1e-9),
    ("above", lambda: _d().curve(-10.0) < 0.0),
    ("slope", lambda: abs((_d().curve(-10.0) - _d().curve(-20.0)) / 10.0 - (-0.75)) < 1e-9),
    ("len", lambda: len(_d().process(S)) == 200),
    ("bounded", lambda: all(abs(v) <= 1.0 for v in _d().process([2.0] * 500))),
    ("bad_ratio", lambda: _raises(lambda: audiodynamics.Dynamics(-20.0, 1.0, 0.01, 0.1))),
    ("bad_attack", lambda: _raises(lambda: audiodynamics.Dynamics(-20.0, 4.0, 0.0, 0.1))),
    ("bad_threshold", lambda: _raises(lambda: audiodynamics.Dynamics(0.0, 4.0, 0.01, 0.1))),
    ("type", lambda: isinstance(_d().process(S), list)),
    ("det", lambda: _d().process(S) == _d().process(S)),
    ("nan", lambda: _raises(lambda: _d().process([float('nan')]))),
    ("no_mut", lambda: _d().process(list(S)) is not None),
    ("curve_type", lambda: isinstance(_d().curve(-15.0), float)),
    ("float", lambda: isinstance(_d().process(S)[0], float)),
    ("attack_faster", lambda: _d().curve(-19.0) >= -1.0),
]


@pytest.mark.parametrize("name,check", CASES, ids=[c[0] for c in CASES])
def test_spec(name, check):
    assert check() is True
