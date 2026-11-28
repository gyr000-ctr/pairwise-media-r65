# audiospectral

## 题面（可直接粘贴）

频谱重心与滚降点。约束：谱重心按幅度加权频率给出且与朴素 DFT 参考 ≤1e-9；滚降点（85%/95% 能量）与累积能量解析式一致（≤1e-12）；窗函数通过 COLA 校验（≤1e-12）；两指标对增益不变（≤1e-9）；100 万样本不超过 800 ms；非法窗长可区分报错。 工作目录为仓库内的 audiospectral/。 验收：cd audiospectral && python -m pytest tests -q。 实现只允许使用 Python 标准库。

## 运行方式

```bash
cd audiospectral && python -m pytest tests -q
```

初始 15 failed（实现前）。仅使用 Python 标准库。

## 字段

- 所属领域：游戏、图形与多媒体
- 子方向：音视频处理
- 任务类型：Bugfix
- 语言/框架：Python 3, pytest
- 环境可复现等级：无外部依赖
