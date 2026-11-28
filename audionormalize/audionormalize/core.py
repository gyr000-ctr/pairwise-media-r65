"""audionormalize 核心 API（仅标准库）。

BS.1770 风格的响度归一：
- K 加权（高架 + RLB 高通两级滤波，DeMan 双线性系数，级联为四阶 IIR）；
- 400 ms 块、75% 重叠，绝对门限 -70 LUFS + 相对门限 -10 LU 的双门限积分响度；
- 静音（无过门限块）返回 -inf，而不是 NaN；
- 归一增益按时间常数做一阶指数平滑，相邻样本增益差有界；
- 输出峰值不超过 ceiling；
- 用增益包络对各块能量建模并做残余修正（trim），使归一后响度与目标差 ≤0.1 LU。
"""

import math
from itertools import accumulate, repeat
from operator import mul

__all__ = [
    "Normalize",
    "InvalidTargetLoudnessError",
    "InvalidCeilingError",
    "InvalidAudioError",
]

_ABS_GATE_LUFS = -70.0   # 绝对门限
_REL_GATE_LU = -10.0     # 相对门限
_OFFSET = -0.691         # BS.1770 响度偏移
_BLOCK_SEC = 0.400       # 积分块长
_HOP_SEC = 0.100         # 块步长（75% 重叠）
_TAU_SEC = 0.1           # 增益平滑时间常数


class InvalidTargetLoudnessError(ValueError):
    """目标响度非法：必须是有限的负 LUFS 值。"""


class InvalidCeilingError(ValueError):
    """峰值上限非法：必须在 (0, 1] 范围内。"""


class InvalidAudioError(ValueError):
    """输入采样包含 NaN 或无穷大。"""


def _k_weight_coeffs(fs):
    """K 加权两级滤波器，级联合并为一个四阶 IIR。

    第一级高架用 DeMan 参数做双线性变换；第二级 RLB 高通分子为
    (1 - z^-1)^2，按奈奎斯特频点增益与 48 kHz 标准系数对齐
    （fs=48000 时精确等于 ITU-R BS.1770 公布系数）。
    """

    def shelf(G, Q, fc):
        K = math.tan(math.pi * fc / fs)
        Vh = 10.0 ** (G / 20.0)
        Vb = Vh ** 0.4996667741546916
        a0 = 1.0 + K / Q + K * K
        b0 = (Vh + Vb * K / Q + K * K) / a0
        b1 = 2.0 * (K * K - Vh) / a0
        b2 = (Vh - Vb * K / Q + K * K) / a0
        a1 = 2.0 * (K * K - 1.0) / a0
        a2 = (1.0 - K / Q + K * K) / a0
        return (b0, b1, b2), (a1, a2)

    (c0, c1, c2), (d1, d2) = shelf(3.99984385397, 0.7071752369554193,
                                   1681.9744509555319)
    # RLB 高通：分母来自双线性变换，分子 (1 - z^-1)^2 按奈奎斯特增益归一
    Q2, fc2 = 0.5003270373253953, 38.13547087613982
    K2 = math.tan(math.pi * fc2 / fs)
    a02 = 1.0 + K2 / Q2 + K2 * K2
    f1 = 2.0 * (K2 * K2 - 1.0) / a02
    f2 = (1.0 - K2 / Q2 + K2 * K2) / a02
    # 48 kHz 标准滤波器在奈奎斯特处的增益为 4/3.9801197051998；
    # 按此增益归一分子，fs=48000 时 g 恰好为 1，分子即 [1, -2, 1]
    g2 = (1.0 - f1 + f2) / 3.9801197051998
    e0, e1, e2 = g2, -2.0 * g2, g2
    b = (
        c0 * e0,
        c0 * e1 + c1 * e0,
        c0 * e2 + c1 * e1 + c2 * e0,
        c1 * e2 + c2 * e1,
        c2 * e2,
    )
    a = (
        d1 + f1,
        d2 + d1 * f1 + f2,
        d1 * f2 + d2 * f1,
        d2 * f2,
    )
    return b, a


def _k_filter(samples, b, a):
    """四阶直接 II 型转置 IIR，单趟完成两级 K 加权。"""
    b0, b1, b2, b3, b4 = b
    a1, a2, a3, a4 = a
    s1 = s2 = s3 = s4 = 0.0
    out = []
    ap = out.append
    for x in samples:
        y = b0 * x + s1
        s1 = b1 * x - a1 * y + s2
        s2 = b2 * x - a2 * y + s3
        s3 = b3 * x - a3 * y + s4
        s4 = b4 * x - a4 * y
        ap(y)
    return out


def _integrated(zs):
    """双门限积分响度；无过门限块时返回 -inf。"""
    offset = _OFFSET
    log10 = math.log10
    kept = [z for z in zs
            if z > 0.0 and offset + 10.0 * log10(z) > _ABS_GATE_LUFS]
    if not kept:
        return float("-inf")
    rel = offset + 10.0 * log10(sum(kept) / len(kept)) + _REL_GATE_LU
    kept = [z for z in kept if offset + 10.0 * log10(z) > rel]
    if not kept:
        return float("-inf")
    return offset + 10.0 * log10(sum(kept) / len(kept))


class Normalize:
    """响度归一器：测量 K 加权积分响度并按目标响度平滑增益。"""

    def __init__(self, rate, target_lufs, ceiling):
        if (isinstance(rate, bool) or not isinstance(rate, (int, float))
                or not math.isfinite(rate) or rate <= 0):
            raise ValueError("采样率必须是正数: %r" % (rate,))
        if (isinstance(target_lufs, bool)
                or not isinstance(target_lufs, (int, float))
                or not math.isfinite(target_lufs) or target_lufs >= 0.0):
            raise InvalidTargetLoudnessError(
                "目标响度必须是有限的负 LUFS 值: %r" % (target_lufs,))
        if (isinstance(ceiling, bool)
                or not isinstance(ceiling, (int, float))
                or not math.isfinite(ceiling)
                or ceiling <= 0.0 or ceiling > 1.0):
            raise InvalidCeilingError(
                "峰值上限必须在 (0, 1] 内: %r" % (ceiling,))
        self.rate = rate
        self.target_lufs = float(target_lufs)
        self.ceiling = float(ceiling)
        self._b, self._a = _k_weight_coeffs(float(rate))
        self._block = max(1, int(round(_BLOCK_SEC * rate)))
        self._hop = max(1, int(round(_HOP_SEC * rate)))
        self._r = math.exp(-1.0 / (_TAU_SEC * rate))

    # ---- 内部分析 ----

    def _analyze(self, samples):
        """滤波并返回 (各块均方能量, 累计平方和)。"""
        y = _k_filter(samples, self._b, self._a)
        cs = [0.0]
        cs.extend(accumulate(map(mul, y, y)))
        if not math.isfinite(cs[-1]):
            # 任何 NaN/inf 输入都会污染滤波器状态并反映到总能量上
            raise InvalidAudioError("输入采样包含 NaN 或无穷大")
        n = len(samples)
        block, hop = self._block, self._hop
        if n <= block:
            ranges = [(0, n)]
        else:
            ranges = []
            s = 0
            while s + block <= n:
                ranges.append((s, s + block))
                s += hop
        zs = [(cs[b_] - cs[a_]) / (b_ - a_) for a_, b_ in ranges]
        return zs, ranges

    # ---- 公共 API ----

    def loudness(self, samples):
        """K 加权双门限积分响度（LUFS）；静音返回 -inf。"""
        samples = list(samples)
        if not samples:
            return float("-inf")
        zs, _ = self._analyze(samples)
        return _integrated(zs)

    def apply(self, samples):
        """归一到目标响度：增益按时间常数平滑，峰值不超过 ceiling。"""
        samples = list(samples)
        n = len(samples)
        if n == 0:
            return []
        zs, ranges = self._analyze(samples)
        loud = _integrated(zs)
        peak = max(map(abs, samples))
        ceiling = self.ceiling

        if loud == float("-inf"):
            # 静音/低于门限：不做响度增益，但仍保证峰值上限
            scale = min(1.0, ceiling / peak) if peak > 0.0 else 1.0
            return [v * scale for v in samples]

        # 目标线性增益，受峰值上限约束
        g_t = 10.0 ** ((self.target_lufs - loud) / 20.0)
        if peak > 0.0:
            g_t = min(g_t, ceiling / peak)
        g0 = min(1.0, g_t)          # 包络起点（削减时直接到位，避免过冲）
        d = g_t - g0
        r = self._r

        # 残余修正：用增益包络的块内均方增益估计归一后的响度，
        # 再乘一个恒定 trim，使结果与目标差最小（受峰值上限约束）。
        ms = []
        omr = 1.0 - r
        omr2 = omr * (1.0 + r)
        gt2 = g_t * g_t
        gd2 = 2.0 * g_t * d
        dd = d * d
        for a_, b_ in ranges:
            m = b_ - a_
            if d:
                sr = (r ** a_ - r ** b_) / omr        # sum_{i=a}^{b-1} r^i
                sr2 = (r ** (2 * a_) - r ** (2 * b_)) / omr2
                ms.append((gt2 * m - gd2 * sr + dd * sr2) / m)
            else:
                ms.append(gt2)
        loud2 = _integrated([z * m for z, m in zip(zs, ms)])
        if loud2 > float("-inf"):
            trim = 10.0 ** ((self.target_lufs - loud2) / 20.0)
        else:
            trim = 1.0
        if peak > 0.0 and g_t > 0.0:
            trim = min(trim, ceiling / (peak * g_t))

        gt = g_t * trim
        if not d:
            return [v * gt for v in samples]
        dt = d * trim
        env = accumulate(repeat(r, n), mul)           # r^1, r^2, ...
        return [v * (gt - dt * f) for v, f in zip(samples, env)]
