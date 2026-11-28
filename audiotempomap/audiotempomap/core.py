"""audiotempomap 核心 API（初始未实现，仅标准库）。"""


class TempoMap:
    def __init__(self, ppq):
        """构造"""
        raise NotImplementedError

    def add(self, tick, bpm):
        """变速点"""
        raise NotImplementedError

    def sec(self, tick):
        """tick 到秒"""
        raise NotImplementedError

    def tick(self, sec):
        """秒到 tick"""
        raise NotImplementedError
