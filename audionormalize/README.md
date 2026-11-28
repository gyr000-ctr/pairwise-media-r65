# audionormalize

## 题面（可直接粘贴）

响度归一（双通道门限 + 增益平滑）。约束：按 K 加权后做绝对与相对双门限的积分响度，静音返回负无穷而非 NaN（可测）；归一后响度与目标的差 ≤0.1 LU；增益按时间常数平滑且相邻样本增益差有上界；峰值不得超过上限（≤1e-12）；100 万样本不超过 800 ms；非法目标响度可区分报错。 工作目录为仓库内的 audionormalize/。 验收：cd audionormalize && python -m pytest tests -q。 实现只允许使用 Python 标准库。

## 运行方式

```bash
cd audionormalize && python -m pytest tests -q
```

初始 15 failed（实现前）。仅使用 Python 标准库。

## 字段

- 所属领域：游戏、图形与多媒体
- 子方向：音视频处理
- 任务类型：Bugfix
- 语言/框架：Python 3, pytest
- 环境可复现等级：无外部依赖
