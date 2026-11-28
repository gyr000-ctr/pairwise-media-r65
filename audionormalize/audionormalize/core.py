"""audionormalize 核心 API（初始未实现，仅标准库）。"""


class Normalize:
    def __init__(self, rate, target_lufs, ceiling):
        """构造"""
        raise NotImplementedError

    def loudness(self, samples):
        """响度"""
        raise NotImplementedError

    def apply(self, samples):
        """归一"""
        raise NotImplementedError
