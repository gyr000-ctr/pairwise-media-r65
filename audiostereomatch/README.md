# audiostereomatch

## 题面（可直接粘贴）

双耳时间差与电平差匹配。约束：ITD 由互相关峰值给出且与真值差 ≤1 采样；ILD 由 RMS 比给出且与解析式 ≤1e-9；匹配后 ITD 与 ILD 都趋近 0（≤1 采样 / ≤0.2 dB）；匹配增益矩阵可逆；100 万样本不超过 700 ms；非法最大延迟可区分报错。 工作目录为仓库内的 audiostereomatch/。 验收：cd audiostereomatch && python -m pytest tests -q。 实现只允许使用 Python 标准库。

## 运行方式

```bash
cd audiostereomatch && python -m pytest tests -q
```

初始 15 failed（实现前）。仅使用 Python 标准库。

## 字段

- 所属领域：游戏、图形与多媒体
- 子方向：音视频处理
- 任务类型：Bugfix
- 语言/框架：Python 3, pytest
- 环境可复现等级：无外部依赖
