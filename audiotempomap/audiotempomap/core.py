"""audiotempomap 核心 API（仅标准库）。

变速点（tempo）映射与拍号（time signature）换算：

- ``sec``：tick → 秒。按 tempo 变速点分段积分：每段内“秒/tick”恒定，
  段间用累积起点时间衔接，因此变速点处时间连续；结果与逐 tick 累加
  只差浮点求和误差（远小于 1e-9）。
- ``tick``：秒 → tick。先由分段起点时间二分定位，再以该段的
  “秒/tick”为导数做牛顿迭代，收敛到机器精度（远优于 1e-6 tick）。
- ``bar_tick``：小节起点 tick。按拍号解析式累计，内部使用
  :class:`fractions.Fraction` 精确有理数运算，4/4 与 3/4 混合时
  与解析式完全相同（误差 0），并可通过 ``add_time_signature``
  登记拍号变化。
- 非法 PPQ、BPM、tick、秒、小节号与拍号各自抛出可区分的
  ``ValueError`` 子类。
"""

import math
from bisect import bisect_right
from fractions import Fraction

__all__ = [
    "TempoMap",
    "InvalidPPQError",
    "InvalidBPMError",
    "InvalidTickError",
    "InvalidTimeError",
    "InvalidBarError",
    "InvalidTimeSignatureError",
]

# 未显式设置 tempo 时的默认速度（BPM）。
_DEFAULT_BPM = 120.0

# 默认拍号。
_DEFAULT_TIMESIG = (4, 4)


class InvalidPPQError(ValueError):
    """PPQ（每四分音符 tick 数）非法：必须是正整数。"""


class InvalidBPMError(ValueError):
    """BPM 非法：必须是有限的正实数。"""


class InvalidTickError(ValueError):
    """tick 非法：必须是有限的非负实数。"""


class InvalidTimeError(ValueError):
    """秒数非法：必须是有限的非负实数。"""


class InvalidBarError(ValueError):
    """小节号非法：必须是从 1 开始的正整数。"""


class InvalidTimeSignatureError(ValueError):
    """拍号非法：必须是 (分子, 分母)，分母为 2 的幂。"""


def _as_finite_real(value, what, exc):
    """把 *value* 校验并转换为有限 float；类型错误抛 TypeError。

    布尔值虽然继承自 int，但作为数值参数没有意义，按类型错误处理。
    """
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise TypeError("%s 必须是实数，收到 %s" % (what, type(value).__name__))
    try:
        result = float(value)
    except OverflowError:
        raise exc("%s 超出浮点表示范围: %r" % (what, value))
    if not math.isfinite(result):
        raise exc("%s 必须是有限值: %r" % (what, value))
    return result


def _validate_ppq(ppq):
    if isinstance(ppq, bool) or not isinstance(ppq, (int, float)):
        raise TypeError("ppq 必须是整数，收到 %s" % type(ppq).__name__)
    if isinstance(ppq, float):
        if not math.isfinite(ppq) or not ppq.is_integer():
            raise InvalidPPQError("ppq 必须是正整数: %r" % (ppq,))
        ppq = int(ppq)
    if ppq <= 0:
        raise InvalidPPQError("ppq 必须是正整数: %r" % (ppq,))
    return ppq


def _validate_bpm(bpm):
    value = _as_finite_real(bpm, "bpm", InvalidBPMError)
    if value <= 0.0:
        raise InvalidBPMError("bpm 必须是正数: %r" % (bpm,))
    return value


def _validate_tick(tick):
    value = _as_finite_real(tick, "tick", InvalidTickError)
    if value < 0.0:
        raise InvalidTickError("tick 必须是非负数: %r" % (tick,))
    return value


def _validate_seconds(seconds):
    value = _as_finite_real(seconds, "秒", InvalidTimeError)
    if value < 0.0:
        raise InvalidTimeError("秒数必须是非负数: %r" % (seconds,))
    return value


def _validate_bar(bar):
    if isinstance(bar, bool) or not isinstance(bar, (int, float)):
        raise TypeError("小节号必须是整数，收到 %s" % type(bar).__name__)
    if isinstance(bar, float):
        if not math.isfinite(bar) or not bar.is_integer():
            raise InvalidBarError("小节号必须是正整数: %r" % (bar,))
        bar = int(bar)
    if bar < 1:
        raise InvalidBarError("小节号从 1 开始: %r" % (bar,))
    return bar


def _validate_timesig(timesig):
    if not isinstance(timesig, (tuple, list)) or len(timesig) != 2:
        raise InvalidTimeSignatureError(
            "拍号必须是 (分子, 分母) 二元组: %r" % (timesig,))
    num, den = timesig
    for part in (num, den):
        if isinstance(part, bool) or not isinstance(part, int):
            raise InvalidTimeSignatureError(
                "拍号分子/分母必须是整数: %r" % (timesig,))
    if num <= 0 or den <= 0:
        raise InvalidTimeSignatureError(
            "拍号分子/分母必须是正整数: %r" % (timesig,))
    if den & (den - 1):
        raise InvalidTimeSignatureError(
            "拍号分母必须是 2 的幂: %r" % (timesig,))
    return int(num), int(den)


class TempoMap:
    """分段恒速的 tick/秒映射，附带拍号换算。

    时间模型：tempo 为 *bpm* 时，一个四分音符占 60/bpm 秒；本映射的
    一个四分音符为 ``ppq`` 个 tick，故每 tick 的秒数为
    ``60 / (bpm * ppq)``。tempo 只在 ``add`` 登记的 tick 处改变，
    段内为常量，段与段在边界处时间连续。
    """

    def __init__(self, ppq, bpm=_DEFAULT_BPM):
        self.ppq = _validate_ppq(ppq)
        self._changes = {0: _validate_bpm(bpm)}
        self._timesig = _DEFAULT_TIMESIG
        self._timesig_changes = {}
        # 分段表按需构建；add 后置空以便重建。
        self._ticks = None
        self._times = None
        self._spt = None

    # ---- 变速点 ----

    def add(self, tick, bpm):
        """在 *tick* 处登记变速点；同一 tick 重复登记时以最后一次为准。

        变速从该 tick 起生效，之前的时间不受影响。
        """
        tick_value = _validate_tick(tick)
        if tick_value.is_integer():
            tick_value = int(tick_value)
        self._changes[tick_value] = _validate_bpm(bpm)
        self._ticks = None
        self._times = None
        self._spt = None

    @property
    def tempo_changes(self):
        """按 tick 升序返回 ``(tick, bpm)`` 列表。"""
        return sorted(self._changes.items())

    def bpm_at(self, tick):
        """返回 *tick* 处生效的 BPM。"""
        tick_value = _validate_tick(tick)
        self._build()
        index = bisect_right(self._ticks, tick_value) - 1
        if index < 0:
            index = 0
        return self._changes[self._ticks[index]]

    def _build(self):
        """构建分段表：各段起点 tick、起点秒数与秒/tick。"""
        if self._ticks is not None:
            return
        keys = sorted(self._changes)
        ticks = []
        times = []
        spt = []
        elapsed = 0.0
        prev_tick = keys[0]
        for index, key in enumerate(keys):
            speed = 60.0 / (self._changes[key] * self.ppq)
            if index:
                elapsed += (key - prev_tick) * spt[index - 1]
                prev_tick = key
            ticks.append(key)
            times.append(elapsed)
            spt.append(speed)
        self._ticks = ticks
        self._times = times
        self._spt = spt

    # ---- tick <-> 秒 ----

    def sec(self, tick):
        """tick → 秒，按 tempo 分段积分。"""
        tick_value = _validate_tick(tick)
        self._build()
        index = bisect_right(self._ticks, tick_value) - 1
        if index < 0:
            index = 0
        return self._times[index] + (tick_value - self._ticks[index]) * self._spt[index]

    def tick(self, sec):
        """秒 → tick，分段定位后以牛顿迭代求根。"""
        seconds = _validate_seconds(sec)
        self._build()
        ticks = self._ticks
        times = self._times
        spt = self._spt

        index = bisect_right(times, seconds) - 1
        if index < 0:
            index = 0
        # 段内线性初值（牛顿第一步的闭式解）。
        guess = ticks[index] + (seconds - times[index]) / spt[index]

        value = guess
        for _ in range(64):
            j = bisect_right(ticks, value) - 1
            if j < 0:
                j = 0
            residual = times[j] + (value - ticks[j]) * spt[j] - seconds
            if residual == 0.0:
                break
            # 牛顿迭代：f'(tick) = 段内秒/tick。
            step = value - residual / spt[j]
            if step == value:
                break
            value = step
        return float(value)

    # ---- 拍号与小节 ----

    def add_time_signature(self, bar, timesig):
        """登记从第 *bar* 小节起生效的拍号；bar == 1 时替换默认拍号。"""
        bar = _validate_bar(bar)
        self._timesig_changes[bar] = _validate_timesig(timesig)

    # 语义等价的别名，便于不同调用习惯。
    set_time_signature = add_time_signature

    def bar_tick(self, bar, timesig=None):
        """返回第 *bar* 小节起点的 tick（小节号从 1 开始）。

        *timesig* 给出第 1 小节的拍号（缺省用默认拍号，或
        ``add_time_signature(1, ...)`` 的登记值）；后续小节可通过
        ``add_time_signature`` 混合不同拍号。内部以 Fraction 精确累计，
        返回 int（可整除时）或 float。
        """
        bar = _validate_bar(bar)
        if timesig is None:
            base = self._timesig_changes.get(1, self._timesig)
        else:
            base = _validate_timesig(timesig)

        segments = [(1, _validate_timesig(base))]
        for start in sorted(self._timesig_changes):
            if start > 1:
                segments.append((start, self._timesig_changes[start]))

        elapsed = Fraction(0, 1)
        result = Fraction(0, 1)
        for index, (start_bar, sig) in enumerate(segments):
            num, den = sig
            tick_per_bar = Fraction(num * self.ppq * 4, den)
            if index + 1 < len(segments):
                end_bar = segments[index + 1][0]
                if bar >= end_bar:
                    elapsed += (end_bar - start_bar) * tick_per_bar
                    continue
            result = elapsed + (bar - start_bar) * tick_per_bar
            break

        if result.denominator == 1:
            return int(result)
        return float(result)

    def __repr__(self):
        return "TempoMap(ppq=%r, tempo=%r, timesig=%r)" % (
            self.ppq, self.tempo_changes, self._timesig)
