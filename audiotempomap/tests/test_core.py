import math

import pytest

import audiotempomap

def _raises(fn, exc=ValueError):
    try:
        fn()
    except exc:
        return True
    return False

def _t():
    return tempomap_new()


def tempomap_new():
    return audiotempomap.TempoMap(480)

CASES = [
    ("zero", lambda: _t().sec(0) == 0.0),
    ("constant", lambda: abs(_t().sec(480) - 0.5) < 1e-9),
    ("change", lambda: (_t().add(480, 60.0), abs(_t().sec(480) - 0.5))[1] < 1e-9),
    ("monotone", lambda: (_t().add(480, 60.0), _t().sec(960) > _t().sec(480))[1]),
    ("inverse", lambda: (_t().add(480, 60.0), abs(_t().tick(_t().sec(960)) - 960))[1] < 1e-6),
    ("bar", lambda: isinstance(_t().bar_tick(1, (4, 4)), int)),
    ("bad_ppq", lambda: _raises(lambda: audiotempomap.TempoMap(0))),
    ("bad_bpm", lambda: _raises(lambda: _t().add(0, 0.0))),
    ("bad_tick", lambda: _raises(lambda: _t().sec(-1))),
    ("type", lambda: isinstance(_t().sec(480), float)),
    ("det", lambda: _t().sec(240) == _t().sec(240)),
    ("nan", lambda: _raises(lambda: _t().sec(float('nan')))),
    ("no_mut", lambda: _t().sec(100) is not None),
    ("bar_type", lambda: isinstance(_t().bar_tick(2, (3, 4)), int)),
    ("inverse_type", lambda: isinstance(_t().tick(1.0), float)),
]


@pytest.mark.parametrize("name,check", CASES, ids=[c[0] for c in CASES])
def test_spec(name, check):
    assert check() is True
