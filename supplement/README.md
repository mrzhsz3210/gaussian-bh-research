# 补充推导和交叉检查

本目录收入整合材料中可以对应到正文、程序和本轮复算的部分。较早的区间先后被新论证扩大，各文仍保留自己直接支持的范围。项目归属及 AI 参与见[贡献说明](../CONTRIBUTORS.md)。

| 研究问题 | 正文 | 复算与适用范围 |
|---|---|---|
| 五维 5% 的两类相关结构 | [弱相关和近完全相关](five_extension.md) | [检查](check_five.py) · [记录](logs/check_five.txt)。精确有理数验证局部不等式，不覆盖全部矩阵。 |
| 八维信号逐点降低自身 p 值 | [受限模型](eight_extension.md) | [检查](check_eight.py) · [记录](logs/check_eight.txt)。枚举 289 个矩形。 |
| 七维固定参数与移动参数 | [合并与区间延伸](seven_synthesis.md) | [早期端点估计](check_endpoint.py) · [记录](logs/check_endpoint.txt)。浮点积分仅作对照。 |
| 截断与正则化 | [逐点约束](seven_monotone.md) · [光滑化](smooth_seven.md) | [分箱核对](logs/check_seven_monotone.txt) · [组合常数](logs/check_combined.txt)。另见[更大区间](../advances/seven-extension.md)。 |
| 上确界、连续性及复制 | [进一步推论](generalizations.md) | 对固定维度、固定水平等不同量词分开讨论。 |

## 复核边界

- [六维独立积分](six_crosscheck.py)和[七维独立积分](seven_crosscheck.py)的输出分别在[六维日志](logs/six_crosscheck.txt)和[七维日志](logs/seven_crosscheck.txt)。它们使用浮点求积，不替代严格误差证明。
- [四维中段输入重建](rebuild_middle.py)通过另一条数值路线核对 121 个目标和整个输入文件的摘要。[复跑记录](logs/rebuild_middle.txt)中一项接近取整边界的值经高精度重算后调整，最后与标准输入完全相同。误差证明仍见[原始 Arb 路线](../research/next/audit/audit.md)。
- 旧版仿射上界的修正已并入 [two.py](../research/next/seven/two.py)。[新回归程序](../advances/check_affine.py)直接对照原始分点，无须改写代码后再运行。见[更正范围](../advances/README.md)。
- 复算命令见[总说明](../REPRODUCING.md)。以上材料未经外部同行评审。
