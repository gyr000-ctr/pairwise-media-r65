"""audiodynamics 核心 API（仅标准库）。

前馈式多段动态处理器：

- ``curve`` 返回静态增益曲线（dB）。输入可为单个电平，也可为多段压缩：
  ``threshold`` / ``ratio`` 既可以是标量（单拐点），也可以是等长的
  序列（每个拐点对应其后一段的比率）。曲线分段线性、在拐点处连续，
  压缩段斜率严格等于 ``1 - 1/ratio``。
- ``process`` 逐样本取静态曲线给出的目标增益（dB），用双指数（攻击、
  释放各一个一阶时间常数）平滑，乘到样本上后按 ceiling 限幅。
- 攻击/释放系数由时间常数精确换算为 ``1 - exp(-1/(tau * fs))``，
  因此攻击时间常数更小时攻击严格快于释放，可直接测量。
- 非法参数抛 ``ValueError``；非数值类型抛 ``TypeError``；
  含 NaN/Inf 的样本在 ``process`` 中抛 ``ValueError``。

采样率与 ceiling 为可选参数：默认按 48 kHz 换算时间常数、上限取 0 dBFS，
与接口最简用法 ``Dynamics(threshold, ratio, attack, release)`` 一致。
"""

import bisect
import math

__all__ = ["Dynamics"]

# 低于该幅度视为数字静音：不取对数，静音时目标增益为 0 dB。
# log10(1e-15) = -300 dB，远低于任何 16/24-bit 可表示的电平。
_SILENCE = 1e-15

# 接口未提供采样率参数，攻击/释放时间常数默认按 48 kHz 换算。
_SAMPLE_RATE = 48000.0

# 默认输出上限（0 dBFS）。
_CEILING = 1.0


def _to_float(value, name):
    """转 float；非数值抛 TypeError，非有限值抛 ValueError。"""
    try:
        number = float(value)
    except (TypeError, ValueError):
        raise TypeError(f"{name} must be a real number") from None
    if not math.isfinite(number):
        raise ValueError(f"{name} must be finite, got {number!r}")
    return number


def _as_sequence(value):
    """list/tuple 视为多段序列，其余视为标量。"""
    if isinstance(value, (list, tuple)):
        return list(value)
    return None


class Dynamics:
    """多段动态处理器：拐点、比率、攻击、释放均可配。"""

    def __init__(self, threshold, ratio, attack, release,
                 ceiling=_CEILING, sample_rate=_SAMPLE_RATE):
        """构造。

        threshold: 拐点电平（dBFS，必须为负）。标量或严格递增的序列。
        ratio:     比率。与 threshold 等长的序列，或标量。
                   每个比率必须为正且不等于 1（1 表示无压缩，非法）。
        attack:    攻击时间常数（秒），正有限值。
        release:   释放时间常数（秒），正有限值。
        ceiling:   输出峰值上限，正有限值，默认 0 dBFS。
        sample_rate: 采样率（Hz），用于把时间常数换算成平滑系数。
        """
        thresholds = _as_sequence(threshold)
        ratios = _as_sequence(ratio)

        if thresholds is None and ratios is None:
            thresholds = [threshold]
            ratios = [ratio]
        elif thresholds is None:
            thresholds = [threshold] * len(ratios)
        elif ratios is None:
            ratios = [ratio] * len(thresholds)

        if not thresholds:
            raise ValueError("threshold must not be empty")
        if len(thresholds) != len(ratios):
            raise ValueError(
                "threshold and ratio must have the same number of segments, "
                f"got {len(thresholds)} and {len(ratios)}"
            )

        self._thresholds = []
        self._ratios = []
        for index, (level, rate) in enumerate(zip(thresholds, ratios)):
            level = _to_float(level, f"threshold[{index}]")
            if level >= 0.0:
                raise ValueError(
                    f"threshold[{index}] must be negative dBFS, got {level!r}"
                )

            try:
                rate = float(rate)
            except (TypeError, ValueError):
                raise TypeError(
                    f"ratio[{index}] must be a real number"
                ) from None
            if not math.isfinite(rate):
                raise ValueError(f"ratio[{index}] must be finite, got {rate!r}")
            if rate <= 0.0:
                raise ValueError(
                    f"ratio[{index}] must be positive, got {rate!r}"
                )
            if rate == 1.0:
                raise ValueError(
                    f"ratio[{index}] must not be 1.0 "
                    "(that means no compression)"
                )

            if self._thresholds and level <= self._thresholds[-1]:
                raise ValueError(
                    "threshold values must be strictly increasing, "
                    f"got {self._thresholds[-1]!r} then {level!r}"
                )

            self._thresholds.append(level)
            self._ratios.append(rate)

        attack = _to_float(attack, "attack")
        release = _to_float(release, "release")
        if attack <= 0.0:
            raise ValueError(f"attack must be positive, got {attack!r}")
        if release <= 0.0:
            raise ValueError(f"release must be positive, got {release!r}")

        ceiling = _to_float(ceiling, "ceiling")
        if ceiling <= 0.0:
            raise ValueError(f"ceiling must be positive, got {ceiling!r}")
        sample_rate = _to_float(sample_rate, "sample_rate")
        if sample_rate <= 0.0:
            raise ValueError(
                f"sample_rate must be positive, got {sample_rate!r}"
            )

        self._attack = attack
        self._release = release
        self._sample_rate = sample_rate

        # 每段斜率 d(gain_dB)/d(level_dB) = 1 - 1/ratio。
        slopes = [1.0 / rate - 1.0 for rate in self._ratios]
        # 拐点处的累积增益，保证分段曲线在拐点两侧取值一致（连续）。
        bases = [0.0]
        for index in range(1, len(slopes)):
            bases.append(
                bases[index - 1]
                + slopes[index - 1]
                * (self._thresholds[index] - self._thresholds[index - 1])
            )

        self._slopes = slopes
        self._bases = bases
        self._single = len(slopes) == 1
        if self._single:
            # 单段快速路径：gain_dB = level_coef * log10(m) + offset。
            self._level_coef = 20.0 * slopes[0]
            self._offset = -slopes[0] * self._thresholds[0]

        # 双指数平滑系数（一阶 IIR，按时间常数精确换算）。
        self._attack_k = 1.0 - math.exp(-1.0 / (attack * sample_rate))
        self._release_k = 1.0 - math.exp(-1.0 / (release * sample_rate))

        self._ceiling = ceiling
        self._db_to_lin = math.log(10.0) / 20.0

    # ------------------------------------------------------------------
    # 只读属性
    # ------------------------------------------------------------------
    @property
    def thresholds(self):
        return list(self._thresholds)

    @property
    def threshold(self):
        return self._thresholds[0]

    @property
    def ratios(self):
        return list(self._ratios)

    @property
    def ratio(self):
        return self._ratios[0]

    @property
    def attack(self):
        return self._attack

    @property
    def release(self):
        return self._release

    @property
    def ceiling(self):
        return self._ceiling

    @property
    def sample_rate(self):
        return self._sample_rate

    # ------------------------------------------------------------------
    # 静态增益曲线
    # ------------------------------------------------------------------
    @staticmethod
    def _curve_db(level_db, knots, bases, slopes):
        """分段线性、拐点连续。level_db 必须已校验为有限值。"""
        if level_db <= knots[0]:
            return 0.0
        index = bisect.bisect_right(knots, level_db) - 1
        return bases[index] + slopes[index] * (level_db - knots[index])

    def curve(self, level_db):
        """返回给定输入电平（dBFS）下的静态增益（dB），恒为 float。

        第一拐点以下增益为 0 dB；此后每段为直线，斜率 ``1 - 1/ratio``，
        在拐点处连续（误差仅来自浮点舍入，远小于 1e-12）。

        也接受电平序列，返回等长的增益列表（便于整体校验曲线形状）。
        """
        levels = _as_sequence(level_db)
        if levels is not None:
            return [self.curve(level) for level in levels]
        level = _to_float(level_db, "level_db")
        return self._curve_db(
            level, self._thresholds, self._bases, self._slopes
        )

    def _target_db(self, magnitude):
        """线性幅度 -> 目标增益（dB）。"""
        if magnitude <= _SILENCE:
            return 0.0
        level_db = 20.0 * math.log10(magnitude)
        return self._curve_db(
            level_db, self._thresholds, self._bases, self._slopes
        )

    # ------------------------------------------------------------------
    # 处理
    # ------------------------------------------------------------------
    def process(self, samples):
        """逐样本处理，返回等长的新列表，不修改输入。

        含 NaN/Inf 的样本抛 ValueError。
        """
        values = list(samples)
        if not values:
            return []

        attack_k = self._attack_k
        release_k = self._release_k
        ceiling = self._ceiling
        db_to_lin = self._db_to_lin
        exp = math.exp
        isfinite = math.isfinite

        # 平滑状态：当前增益（dB），从 0 dB 起步。
        gain_db = 0.0
        out = []
        append = out.append

        if self._single:
            # 单段路径：内联曲线，百万级样本也远低于时限。
            level_coef = self._level_coef
            offset = self._offset
            log10 = math.log10
            for x in values:
                sample = float(x)
                if not isfinite(sample):
                    raise ValueError(
                        f"samples must be finite, got {sample!r}"
                    )
                magnitude = sample if sample >= 0.0 else -sample
                if magnitude > _SILENCE:
                    # 直线在拐点处为 0 dB，且随电平单调；拐点以下真实曲线
                    # 恒为 0 dB，故把直线钳到压缩侧即为精确的分段曲线。
                    target_db = level_coef * log10(magnitude) + offset
                    if level_coef < 0.0:
                        if target_db > 0.0:
                            target_db = 0.0
                    elif target_db < 0.0:
                        target_db = 0.0
                else:
                    target_db = 0.0

                if target_db < gain_db:
                    gain_db += (target_db - gain_db) * attack_k
                else:
                    gain_db += (target_db - gain_db) * release_k

                result = sample * exp(gain_db * db_to_lin)
                if result > ceiling:
                    result = ceiling
                elif result < -ceiling:
                    result = -ceiling
                append(result)
            return out

        # 多段路径：每样本在拐点表中定位所属段。
        knots = self._thresholds
        bases = self._bases
        slopes = self._slopes
        log10 = math.log10
        bisect_right = bisect.bisect_right
        for x in values:
            sample = float(x)
            if not isfinite(sample):
                raise ValueError(f"samples must be finite, got {sample!r}")
            magnitude = sample if sample >= 0.0 else -sample
            if magnitude > _SILENCE:
                level_db = 20.0 * log10(magnitude)
                if level_db > knots[0]:
                    index = bisect_right(knots, level_db) - 1
                    target_db = (
                        bases[index] + slopes[index] * (level_db - knots[index])
                    )
                else:
                    target_db = 0.0
            else:
                target_db = 0.0

            if target_db < gain_db:
                gain_db += (target_db - gain_db) * attack_k
            else:
                gain_db += (target_db - gain_db) * release_k

            result = sample * exp(gain_db * db_to_lin)
            if result > ceiling:
                result = ceiling
            elif result < -ceiling:
                result = -ceiling
            append(result)
        return out
