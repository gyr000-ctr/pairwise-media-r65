"""audiostereomatch 核心 API（初始未实现，仅标准库）。"""


class StereoMatch:
    def itd(self, left, right, max_lag):
        """时间差"""
        raise NotImplementedError

    def ild(self, left, right):
        """电平差"""
        raise NotImplementedError

    def match(self, left, right):
        """匹配"""
        raise NotImplementedError
