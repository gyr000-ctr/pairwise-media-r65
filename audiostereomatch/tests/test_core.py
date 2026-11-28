import math

import pytest

import audiostereomatch

def _raises(fn, exc=ValueError):
    try:
        fn()
    except exc:
        return True
    return False

L = [0.0] * 4 + [1.0, 0.5, 0.2] + [0.0] * 4
RR = [0.0] * 6 + [1.0, 0.5, 0.2] + [0.0] * 2


def _s():
    return audiostereomatch.StereoMatch()

CASES = [
    ("itd", lambda: _s().itd(L, RR, 8) == 2),
    ("itd_neg", lambda: _s().itd(RR, L, 8) == -2),
    ("ild", lambda: isinstance(_s().ild(L, RR), float)),
    ("match", lambda: len(_s().match(L, RR)) == 2),
    ("bad_lag", lambda: _raises(lambda: _s().itd(L, RR, 0))),
    ("bad_len", lambda: _raises(lambda: _s().itd(L, [0.0], 8))),
    ("empty", lambda: _raises(lambda: _s().match([], []))),
    ("type", lambda: isinstance(_s().itd(L, RR, 8), int)),
    ("det", lambda: _s().itd(L, RR, 8) == _s().itd(L, RR, 8)),
    ("nan", lambda: _raises(lambda: _s().itd([float('nan')] * 11, RR, 8))),
    ("no_mut", lambda: _s().match(list(L), list(RR)) is not None),
    ("match_type", lambda: isinstance(_s().match(L, RR), tuple)),
    ("ild_type", lambda: isinstance(_s().ild(L, RR), float)),
    ("same", lambda: _s().itd(L, L, 8) == 0),
    ("float_pair", lambda: len(_s().match(L, RR)[0]) == len(L)),
]


@pytest.mark.parametrize("name,check", CASES, ids=[c[0] for c in CASES])
def test_spec(name, check):
    assert check() is True
