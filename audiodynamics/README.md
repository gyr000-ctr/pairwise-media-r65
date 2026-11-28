# audiodynamics

## 题面（可直接粘贴）

多段动态处理（压缩/扩展/限幅）。约束：每段的拐点与比率可配，增益曲线分段线性且连续（≤1e-12）；压缩段斜率等于 1-1/ratio（与解析式 ≤1e-9）；增益平滑用双指数且攻击快于释放（可测）；输出峰值不超过上限（≤1e-12）；100 万样本不超过 700 ms；非法比率可区分报错。 工作目录为仓库内的 audiodynamics/。 验收：cd audiodynamics && python -m pytest tests -q。 实现只允许使用 Python 标准库。

## 运行方式

```bash
cd audiodynamics && python -m pytest tests -q
```

初始 15 failed（实现前）。仅使用 Python 标准库。

## 字段

- 所属领域：游戏、图形与多媒体
- 子方向：音视频处理
- 任务类型：Bugfix
- 语言/框架：Python 3, pytest
- 环境可复现等级：无外部依赖
