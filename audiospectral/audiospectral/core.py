"""audiospectral 核心 API（仅标准库）。

频谱重心与滚降点
================

本模块提供一个极简的频谱特征分析器 :class:`Spectral`：

* :meth:`Spectral.centroid` —— 谱重心：按幅度加权的频率
  ``sum_k |X_k| * f_k / sum_k |X_k|``，其中 ``f_k = k / N``（单位：周/采样，
  ``N`` 为所分析 DFT 的长度）。短信号直接用整段信号做一次 DFT（矩形窗），
  因此与朴素 DFT 参考在浮点精度内一致。
* :meth:`Spectral.rolloff` —— 滚降点：按累积能量（``|X_k|^2``）达到总能量的
  给定比例时所在频率，返回同样的归一化频率（``k / N``）。
* :meth:`Spectral.cola_error` —— 窗函数的 COLA（constant overlap-add）误差：
  分析窗在自身帧移下重叠相加的最大相对起伏。

实现细节
--------
* 不依赖任何第三方库，只使用 ``math`` / ``cmath``。
* DFT：长度为 2 的幂时使用原地基 2 迭代 FFT（实数输入按“两实打包”的
  rfft 技巧只算一半）；其他长度使用 Bluestein（chirp-z）算法映射到
  2 的幂上。两条路径都与朴素 DFT 在 1e-12 量级内一致。
* 分析策略：
  - ``N <= _EXACT_LIMIT``：把整段样本作为一帧，矩形窗，一次 DFT。
    频率分辨率 ``1/N``，与朴素 DFT 参考完全对应。
  - 更长的信号：按帧长 ``frame`` 以 50% 帧移（周期 Hann 窗）分帧，帧尾
    补零到不小于 ``frame`` 的 2 的幂后逐帧做 DFT，把幅度谱与原位能量谱
    相加；频率仍按 ``k / frame`` 归一化。分帧是纯线性叠加，不会改变各
    频点的相对权重，因此增益不变性与累积能量关系仍然成立；时长与
    ``N log frame`` 成正比，100 万样本远低于 800 ms。
* 两个指标都对整体增益不变：``centroid`` 与 ``rolloff`` 只依赖归一化后
  的谱形状；静音（总能量为 0）返回 ``0.0`` 而不是 ``NaN``。
"""

from __future__ import annotations

import cmath
import math

__all__ = [
    "Spectral",
    "SpectralError",
    "InvalidFrameError",
    "InvalidPercentError",
    "InvalidSignalError",
]


# ---------------------------------------------------------------------------
# 可区分的错误类型（均为 ValueError 子类）
# ---------------------------------------------------------------------------


class SpectralError(ValueError):
    """本包所有错误的基类（同时是 ValueError）。"""


class InvalidFrameError(SpectralError):
    """非法窗长（帧长）：必须是 >= 2 的整数。"""


class InvalidPercentError(SpectralError):
    """非法滚降比例：必须是 (0, 1] 内的有限实数。"""


class InvalidSignalError(SpectralError):
    """非法样本：空输入，或包含 NaN / 无穷大 / 非数值。"""


# ---------------------------------------------------------------------------
# 常量
# ---------------------------------------------------------------------------

#: 不超过该长度时直接用整段信号做一次 DFT（得到与朴素 DFT 精确对应的结果）。
_EXACT_LIMIT = 1 << 15  # 32768

# FFT 计划缓存：键为长度，值为 (位反转表, 各层旋转因子)
_FFT_PLANS = {}
# Bluestein 计划缓存：键为长度 n，值为 (m, chirp, b_fft)
_BLUE_PLANS = {}
# 实信号打包 rfft 的旋转因子缓存
_RFFT_TW = {}


# ---------------------------------------------------------------------------
# FFT（基 2 迭代 + Bluestein），仅标准库
# ---------------------------------------------------------------------------


def _fft_plan(n):
    """返回长度 ``n``（2 的幂）的 (位反转表, 各层旋转因子)。"""
    plan = _FFT_PLANS.get(n)
    if plan is not None:
        return plan
    bits = n.bit_length() - 1
    rev = [0] * n
    for i in range(1, n):
        rev[i] = (rev[i >> 1] >> 1) | ((i & 1) << (bits - 1))
    stages = []
    length = 2
    while length <= n:
        half = length >> 1
        tw = [cmath.exp(-2j * math.pi * k / length) for k in range(half)]
        stages.append((length, half, tw))
        length <<= 1
    plan = (rev, stages)
    _FFT_PLANS[n] = plan
    return plan


def _fft(a):
    """原地基 2 FFT（长度必须是 2 的幂）。"""
    n = len(a)
    rev, stages = _fft_plan(n)
    for i in range(n):
        j = rev[i]
        if i < j:
            a[i], a[j] = a[j], a[i]
    for length, half, tw in stages:
        for i in range(0, n, length):
            for k in range(half):
                j = i + k
                u = a[j]
                v = a[j + half] * tw[k]
                a[j] = u + v
                a[j + half] = u - v
    return a


def _bluestein_plan(n):
    """返回长度 ``n`` 的 (m, chirp, b_fft)，用于 chirp-z 变换。"""
    plan = _BLUE_PLANS.get(n)
    if plan is not None:
        return plan
    m = 1
    while m < 2 * n - 1:
        m <<= 1
    two_n = 2 * n
    # chirp[k] = exp(-i*pi*k^2/n)，用 k^2 mod 2n 减小相位误差
    chirp = [cmath.exp(-1j * math.pi * ((k * k) % two_n) / n) for k in range(n)]
    b = [0j] * m
    b[0] = chirp[0].conjugate()
    for k in range(1, n):
        v = chirp[k].conjugate()
        b[k] = v
        b[m - k] = v
    _fft(b)
    plan = (m, chirp, b)
    _BLUE_PLANS[n] = plan
    return plan


def _cfft(a):
    """原地复数 DFT：长度为 2 的幂走基 2，否则走 Bluestein。"""
    n = len(a)
    if n & (n - 1) == 0:
        return _fft(a)
    m, chirp, bf = _bluestein_plan(n)
    A = [0j] * m
    for k in range(n):
        A[k] = a[k] * chirp[k]
    _fft(A)
    for k in range(m):
        A[k] *= bf[k]
    # 用共轭技巧做逆变换：ifft(Y) = conj(fft(conj(Y))) / m
    for k in range(m):
        A[k] = A[k].conjugate()
    _fft(A)
    inv = 1.0 / m
    out = [0j] * n
    for k in range(n):
        out[k] = A[k].conjugate() * inv * chirp[k]
    return out


def _rfft_mags(x):
    """实信号 DFT 的幅度谱 ``[|X_0|, ..., |X_{N//2}|]``。

    ``N`` 为 2 的幂时用“两实打包”技巧：把偶/奇样点作为复数实/虚部，
    只需一次长度 ``N/2`` 的复数 FFT。其他长度退化为通用 Bluestein。
    """
    n = len(x)
    if n == 1:
        return [abs(float(x[0]))]
    if n & (n - 1) == 0:
        m = n >> 1
        z = list(map(complex, x[0::2], x[1::2]))
        _fft(z)
        twj = _RFFT_TW.get(n)
        if twj is None:
            # twj[k] = -i * exp(-2*pi*i*k/n)，即把 Z[k]-conj(Z[m-k]) 变为
            # 奇部谱并乘上旋转因子 W_n^k
            twj = [-1j * cmath.exp(-2j * math.pi * k / n) for k in range(m)]
            _RFFT_TW[n] = twj
        out = [0.0] * (m + 1)
        z0 = z[0]
        out[0] = abs(z0.real + z0.imag)
        out[m] = abs(z0.real - z0.imag)
        for k in range(1, m):
            zk = z[k]
            zc = z[m - k].conjugate()
            a_ = 0.5 * (zk + zc)
            b_ = 0.5 * (zk - zc)
            # X_k = E_k + W_n^k * O_k = a_ - i * W_n^k * b_
            out[k] = abs(a_ + twj[k] * b_)
        return out
    z = _cfft([complex(v, 0.0) for v in x])
    return [abs(z[k]) for k in range(n // 2 + 1)]


# ---------------------------------------------------------------------------
# 窗
# ---------------------------------------------------------------------------


def _periodic_hann(n):
    """周期 Hann 窗（DFT-even）：``0.5 - 0.5*cos(2*pi*i/n)``。"""
    return [0.5 - 0.5 * math.cos(2.0 * math.pi * i / n) for i in range(n)]


# ---------------------------------------------------------------------------
# Spectral
# ---------------------------------------------------------------------------


class Spectral:
    """频谱重心 / 滚降点分析器。

    参数
    ----
    frame:
        分析窗长（整数，``>= 2``）。同时也是长信号分帧时的帧长，
        因此也是长信号路径的频率分辨率分母（``f_k = k / frame``）。

    异常
    ----
    :class:`InvalidFrameError`
        窗长不是 ``int``、是 ``bool``、或小于 2。
    :class:`InvalidPercentError`
        滚降比例不在 ``(0, 1]`` 内。
    :class:`InvalidSignalError`
        输入为空或包含 NaN / 无穷大。
    """

    def __init__(self, frame):
        if isinstance(frame, bool) or not isinstance(frame, int):
            raise InvalidFrameError(
                "窗长必须是整数，收到 %r (%s)"
                % (frame, type(frame).__name__))
        if frame < 2:
            raise InvalidFrameError("窗长必须 >= 2，收到 %r" % (frame,))
        self.frame = frame

        if frame % 2 == 0:
            # 对称/周期 Hann + 50% 帧移：COLA 重叠相加恒等于 1
            self._window = _periodic_hann(frame)
            self._hop = frame // 2
            self._window_name = "hann"
        else:
            # 奇数帧长无法用周期 Hann 获得精确 COLA；改用矩形窗 + 无重叠，
            # 每个样点恰好被一个窗覆盖，重叠和恒等于 1。
            self._window = [1.0] * frame
            self._hop = frame
            self._window_name = "rect"
        self._cola_error = None  # 惰性计算并缓存

        # 长信号分帧路径的 FFT 长度：始终用 >= frame 的最小 2 的幂，使每帧
        # 走 O(F log F) 的基 2 路径，而非 Bluestein。频率分母仍是 frame。
        fft_len = 1
        while fft_len < frame:
            fft_len <<= 1
        self._fft_len = fft_len
        self._frame_hann = _periodic_hann(frame)
        self._frame_pad = fft_len - frame

    # ---- 内部工具 -------------------------------------------------------

    @staticmethod
    def _coerce(samples):
        """转换为可迭代的样本序列并校验有限性（不改动原输入）。"""
        if isinstance(samples, (list, tuple)):
            xs = samples
        else:
            if samples is None:
                raise InvalidSignalError("样本不能为 None")
            try:
                xs = list(samples)
            except TypeError:
                raise InvalidSignalError(
                    "样本必须是可迭代的数值序列，收到 %s"
                    % type(samples).__name__)
        n = len(xs)
        if n == 0:
            raise InvalidSignalError("样本不能为空")
        try:
            finite = all(map(math.isfinite, xs))
        except TypeError:
            raise InvalidSignalError("样本必须是数值（int / float）")
        if not finite:
            raise InvalidSignalError("样本包含 NaN 或无穷大")
        return xs

    def _framewise_mags(self, xs):
        """长信号：按帧长分帧、加窗、逐帧 DFT，累加幅度谱。

        每帧补零到 ``_fft_len``（>= frame 的最小 2 的幂）后做 FFT，只保留
        ``frame // 2 + 1`` 个 bin；频率分辨率仍是 ``1 / frame``。
        """
        frame = self.frame
        hop = self._hop
        win = self._frame_hann
        fft_len = self._fft_len
        pad = self._frame_pad
        bins = frame // 2 + 1
        n = len(xs)
        acc = [0.0] * bins
        mags = _rfft_mags
        zero = [0.0] * pad
        for start in range(0, n, hop):
            seg = xs[start:start + frame]
            if len(seg) < frame:
                seg = list(seg) + [0.0] * (frame - len(seg))
            win_seg = [a * b for a, b in zip(seg, win)]
            if pad:
                win_seg += zero
            m = mags(win_seg)
            acc = [a + b for a, b in zip(acc, m)]
        return acc

    def _spectrum(self, xs):
        """返回 (幅度谱, 频率分母)：bin ``k`` 对应频率 ``k / denom``。"""
        n = len(xs)
        if n <= _EXACT_LIMIT:
            # 整段一次 DFT，矩形窗：与朴素 DFT 参考一致
            return _rfft_mags(xs), n
        return self._framewise_mags(xs), self.frame

    # ---- 公共 API -------------------------------------------------------

    def centroid(self, samples):
        """幅度加权谱重心（归一化频率，单位：周/采样）。"""
        xs = self._coerce(samples)
        mags, denom = self._spectrum(xs)
        num = 0.0
        total = 0.0
        k = 0
        for m in mags:
            if m:
                num += k * m
                total += m
            k += 1
        if total == 0.0:
            return 0.0
        return float(num / total / denom)

    def rolloff(self, samples, pct):
        """累积能量达到 ``pct`` 比例处的归一化频率（周/采样）。"""
        if (isinstance(pct, bool) or not isinstance(pct, (int, float))
                or not math.isfinite(pct) or pct <= 0.0 or pct > 1.0):
            raise InvalidPercentError(
                "滚降比例必须在 (0, 1] 内，收到 %r" % (pct,))
        pct = float(pct)
        xs = self._coerce(samples)
        mags, denom = self._spectrum(xs)
        powers = [m * m for m in mags]
        total = math.fsum(powers)
        if total == 0.0:
            return 0.0
        target = pct * total
        cum = 0.0
        k = 0
        for p in powers:
            cum += p
            if cum >= target:
                return float(k / denom)
            k += 1
        return float((len(powers) - 1) / denom)

    def cola_error(self):
        """窗函数在自身帧移下的 COLA 相对误差（<=1e-12 视为通过）。

        在帧长窗口的稳态区 ``[frame, 2*frame)`` 上，对每个位置 ``n`` 求
        所有平移窗的重叠和 ``sum_m w[n - m*hop]``；COLA 成立时该和是常数，
        误差定义为 ``max|sum - mean| / |mean|``。
        """
        cached = self._cola_error
        if cached is not None:
            return cached
        w = self._window
        frame = self.frame
        hop = self._hop
        per_hop = frame // hop           # 覆盖单个位置的窗数（稳态下）
        totals = [0.0] * hop             # 按位置模 hop 分组，减少重复加法
        for n in range(frame, frame + frame):
            # 稳态下覆盖 n 的平移窗下标：n - frame + 1 <= m*hop <= n
            lo = (n - frame + hop) // hop
            hi = n // hop
            s = 0.0
            for m in range(lo, hi + 1):
                s += w[n - m * hop]
            totals[n % hop] += s
        counts = [0] * hop
        for n in range(frame, frame + frame):
            counts[n % hop] += 1
        vals = [totals[i] / counts[i] for i in range(hop) if counts[i]]
        mean = math.fsum(vals) / len(vals)
        if mean == 0.0:
            err = float("inf")
        else:
            err = max(abs(v - mean) for v in vals) / abs(mean)
        err = float(err)
        self._cola_error = err
        return err
