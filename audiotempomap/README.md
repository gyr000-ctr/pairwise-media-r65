# audiotempomap

## 题面（可直接粘贴）

变速点映射与拍号换算。约束：tick 到秒必须按 tempo 分段积分且与逐 tick 累加差 ≤1e-9；变速点处时间连续；拍号（4/4 与 3/4 混合）下小节起点的 tick 与解析式 ≤1e-12；反向映射（秒到 tick）用牛顿迭代 ≤1e-6；10 万次换算不超过 300 ms；非法 BPM 可区分报错。 工作目录为仓库内的 audiotempomap/。 验收：cd audiotempomap && python -m pytest tests -q。 实现只允许使用 Python 标准库。

## 运行方式

```bash
cd audiotempomap && python -m pytest tests -q
```

初始 15 failed（实现前）。仅使用 Python 标准库。

## 字段

- 所属领域：游戏、图形与多媒体
- 子方向：音视频处理
- 任务类型：Bugfix
- 语言/框架：Python 3, pytest
- 环境可复现等级：无外部依赖
