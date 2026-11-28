"""audiospectral 核心 API（初始未实现，仅标准库）。"""


class Spectral:
    def __init__(self, frame):
        """构造"""
        raise NotImplementedError

    def centroid(self, samples):
        """谱重心"""
        raise NotImplementedError

    def rolloff(self, samples, pct):
        """滚降点"""
        raise NotImplementedError
