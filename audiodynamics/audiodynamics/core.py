"""audiodynamics 核心 API（初始未实现，仅标准库）。"""


class Dynamics:
    def __init__(self, threshold, ratio, attack, release):
        """构造"""
        raise NotImplementedError

    def curve(self, level_db):
        """增益曲线"""
        raise NotImplementedError

    def process(self, samples):
        """处理"""
        raise NotImplementedError
