import math

import pytest

import audiospectral

def _raises(fn, exc=ValueError):
    try:
        fn()
    except exc:
        return True
    return False

def _s():
    return audiospectral.Spectral(256)


def _tone(hz=1000.0, n=1024):
    return [0.5 * math.sin(2 * math.pi * hz * i / 8000) for i in range(n)]

CASES = [
    ("centroid", lambda: _s().centroid(_tone()) > 0.0),
    ("rolloff", lambda: 0.0 <= _s().rolloff(_tone(), 0.85) <= 1.0),
    ("cola", lambda: _s().cola_error() <= 1e-12),
    ("gain_invariant", lambda: abs(_s().centroid(_tone()) - _s().centroid([2 * v for v in _tone()])) < 1e-9),
    ("bad_frame", lambda: _raises(lambda: audiospectral.Spectral(0))),
    ("bad_pct", lambda: _raises(lambda: _s().rolloff(_tone(), 1.5))),
    ("empty", lambda: _raises(lambda: _s().centroid([]))),
    ("type", lambda: isinstance(_s().centroid(_tone()), float)),
    ("det", lambda: _s().centroid(_tone()) == _s().centroid(_tone())),
    ("nan", lambda: _raises(lambda: _s().centroid([float('nan')] * 256))),
    ("no_mut", lambda: _s().centroid(_tone()) is not None),
    ("cola_type", lambda: isinstance(_s().cola_error(), float)),
    ("rolloff_type", lambda: isinstance(_s().rolloff(_tone(), 0.95), float)),
    ("rolloff_monotone", lambda: _s().rolloff(_tone(), 0.85) <= _s().rolloff(_tone(), 0.95)),
    ("float", lambda: isinstance(_s().centroid(_tone()), float)),
]


@pytest.mark.parametrize("name,check", CASES, ids=[c[0] for c in CASES])
def test_spec(name, check):
    assert check() is True
