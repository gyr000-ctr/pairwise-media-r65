"""audiostereomatch 核心 API（仅标准库）。

双耳时间差（ITD）与电平差（ILD）的估计与匹配：

- ``itd``：由互相关峰值给出时延（单位：采样），右声道滞后为正。
- ``ild``：由 RMS 比给出电平差（单位：dB），``20*log10(rms(left)/rms(right))``。
- ``match``：平移并对齐时延、施加增益补偿电平，返回匹配后的
  ``(left, right)`` 元组；增益矩阵可逆（增益恒为非零有限值）。
"""

import math
from itertools import islice
from operator import mul

__all__ = ["StereoMatch"]

# 精确全量互相关的最大工作量（乘加次数）。超过则改用
# “块平均粗搜 + 全分辨率细化”的两阶段策略以控制耗时。
_EXACT_BUDGET = 40_000_000

# match 默认的最大搜索时延（采样）。
_MATCH_MAX_LAG = 256


def _validate_pair(left, right):
    """校验两路信号：等长、非空、数值有限。"""
    n = len(left)
    if n != len(right):
        raise ValueError(
            "left and right must have the same length "
            f"(got {n} != {len(right)})"
        )
    if n == 0:
        raise ValueError("signals must be non-empty")
    # NaN/Inf 会传播到求和结果中；有限输入的求和溢出视为非法。
    if not math.isfinite(sum(left)) or not math.isfinite(sum(right)):
        raise ValueError("signals must contain only finite numbers")
    return n


def _validate_max_lag(max_lag, n):
    """校验最大延迟，非法时给出可区分的报错。"""
    if isinstance(max_lag, bool) or not isinstance(max_lag, int):
        raise TypeError(f"max_lag must be an int, got {type(max_lag).__name__}")
    if max_lag <= 0:
        raise ValueError(f"max_lag must be positive, got {max_lag}")
    if max_lag >= n:
        raise ValueError(
            f"max_lag must be smaller than the signal length ({n}), "
            f"got {max_lag}"
        )
    return max_lag


def _corr_at(a, b, lag):
    """单延迟互相关：sum_t a[t] * b[t+lag]。"""
    if lag >= 0:
        return sum(map(mul, a, islice(b, lag, None)))
    return sum(map(mul, islice(a, -lag, None), b))


def _best_lag_exact(a, b, max_lag):
    """在 [-max_lag, max_lag] 上全量搜索互相关峰值。"""
    best_lag = 0
    best_val = None
    for lag in range(-max_lag, max_lag + 1):
        val = _corr_at(a, b, lag)
        if best_val is None or val > best_val:
            best_val = val
            best_lag = lag
    return best_lag


def _decimate(x, stride):
    """块平均降采样（低通 + 抽取，减轻混叠）。"""
    n = len(x)
    end = n - (n % stride)
    return [sum(x[i:i + stride]) for i in range(0, end, stride)]


def _best_lag(a, b, max_lag):
    """互相关峰值搜索：工作量小则全量精确，否则块平均降采样
    递归粗搜，再在当前分辨率上细化 ±stride 的窗口。"""
    n = len(a)
    if (2 * max_lag + 1) * n <= _EXACT_BUDGET or max_lag <= 1:
        return _best_lag_exact(a, b, max_lag)
    stride = min(8, max_lag)
    a2 = _decimate(a, stride)
    b2 = _decimate(b, stride)
    coarse_max = min(-(-max_lag // stride), len(a2) - 1)
    coarse_lag = _best_lag(a2, b2, coarse_max)
    center = coarse_lag * stride
    lo = max(-max_lag, center - stride)
    hi = min(max_lag, center + stride)
    best_lag = lo
    best_val = None
    for lag in range(lo, hi + 1):
        val = _corr_at(a, b, lag)
        if best_val is None or val > best_val:
            best_val = val
            best_lag = lag
    return best_lag


def _sum_sq(x):
    return sum(map(mul, x, x))


class StereoMatch:
    """双耳时间差 / 电平差的估计与匹配。"""

    def itd(self, left, right, max_lag):
        """时间差：互相关峰值对应的时延（采样），右声道滞后为正。"""
        n = _validate_pair(left, right)
        max_lag = _validate_max_lag(max_lag, n)
        return int(_best_lag(left, right, max_lag))

    def ild(self, left, right):
        """电平差：RMS 比的分贝值，20*log10(rms(left)/rms(right))。"""
        _validate_pair(left, right)
        ss_l = _sum_sq(left)
        ss_r = _sum_sq(right)
        if ss_l == 0.0:
            return 0.0 if ss_r == 0.0 else -math.inf
        if ss_r == 0.0:
            return math.inf
        # 10*log10(ss_l/ss_r) 与 20*log10(rms_l/rms_r) 解析等价。
        return 10.0 * math.log10(ss_l / ss_r)

    def match(self, left, right):
        """匹配：对齐时延并补偿电平，返回 (left, right) 元组。

        匹配后两路信号的 ITD 与 ILD 均趋近 0；所施加的增益矩阵
        为 diag(1, g)，g 为非零有限值，矩阵可逆。
        """
        n = _validate_pair(left, right)
        max_lag = min(_MATCH_MAX_LAG, n - 1)
        lag = self.itd(left, right, max_lag)
        # 平移较早的声道使其与滞后声道对齐（滞后声道保持不变）。
        if lag > 0:
            # 右声道滞后 lag 个采样：将右声道提前。
            out_l = list(left)
            out_r = list(islice(right, lag, None)) + [0.0] * lag
        elif lag < 0:
            # 左声道滞后 -lag 个采样：将左声道提前。
            out_l = list(islice(left, -lag, None)) + [0.0] * (-lag)
            out_r = list(right)
        else:
            out_l = list(left)
            out_r = list(right)
        # 电平匹配：仅对右声道施加增益 g = rms_l / rms_r。
        ss_l = _sum_sq(out_l)
        ss_r = _sum_sq(out_r)
        if ss_l > 0.0 and ss_r > 0.0:
            g = math.sqrt(ss_l / ss_r)
            if g != 1.0:
                out_r = [x * g for x in out_r]
        return (out_l, out_r)
