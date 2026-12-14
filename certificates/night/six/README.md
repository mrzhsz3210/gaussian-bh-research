# 六维首项的同簇检验

本目录研究六维时四个真零和两个有效备择同处一个极值簇的情形。归一化及与 BH 问题的对应见[首项模型](../../next/seven/README.md)。证明对象是 $q\downarrow0$ 时沿参数收敛子列的首项 $\mathbb E I/6$。这里的距离是极值缩放后的欧氏距离，不是原相关系数。所有旧格号和区间见[原始扫描](../../advance/critical/scan.md)。

**结论。** 在上述同簇条件下，结合[原始扫描](../../advance/critical/scan.md)和[近对核验](../paths/proof.md)等后续结果，首项严格小于 1。四个真零的极值距离可以为零，不要求两反向备择共线于真零，也不要求相关矩阵可逆。证明分成连续几何上界和有限个有理不等式。这里没有计算可以取到的正水平阈值，也没有证明任意高维情形。

## 复核顺序

在本目录用 Python 3.11 运行下列脚本。需小端环境、NumPy、python-flint 和可从命令行运行的 g++。程序自动把项目原有的依赖目录及前期证明目录加入搜索路径。浮点线性规划只用来发现候选系数，复核时用存档整数及有理路径检验，不依赖优化器。

| 顺序 | 核算脚本 | 证明文稿 | 直接结论或剩余格数 |
|---|---|---|---|
| 1 | [verify.py](verify.py) | [投影引理及基本表](proof.md) | 间距至少 2.5 |
| 2 | [repeats.py](repeats.py) | [双、三副本](repeats.md) | 2852 类中剩 [2351](remaining.csv) |
| 3 | [independent.py](independent.py) | [有向零期望及逐边价格](independent.md) | 剩 [1190](uncleared.csv) |
| 4 | [spectrum.py](spectrum.py) | [四点联合上界](spectrum.md) | 剩 [1023](residual.csv) |
| 5 | [excess.py](excess.py) | [远备择的超额界](excess.md) | 121 个距离下端 |
| 6 | [leaves.py](leaves.py) | [三个单项](leaves.md) | 剩 [883](after_leaves.csv) |
| 7 | [radial.py](radial.py) | [最近半径约束](radial.md) | 间距至少 2.2，剩 [846](after_radial.csv) |
| 8 | [相邻目录复算](../paths/single.md) | [近对及非对称上界](../paths/proof.md) | 剩 [551](../paths/after_single.csv) |
| 9 | [两对核算](../paths/paired_check.py) | [两对真零](../paths/pairs.md) | 剩 [448](../paths/after_pairs.csv) |
| 10 | [共同费用核算](../paths/xcheck.py) | [四点与第三秩](../paths/charged.md) | 剩 [318](../paths/after_x.csv) |
| 11 | [state.py](state.py) | [第三秩分档与单项加权](state.md) | 剩 [3](after_state.csv) |
| 12 | [四点核验](../paths/final3.py) 或 [第二张三项表](second.py) | [最后三类的补充证明](state.md) | 剩 0 |

~~~powershell
py -3.11 -B -u verify.py
py -3.11 -B -u repeats.py
py -3.11 -B -u independent.py
py -3.11 -B -u spectrum.py
py -3.11 -B -u excess.py
py -3.11 -B -u leaves.py
py -3.11 -B -u radial.py
~~~

第 8 至 10 步请按[单对](../paths/proof.md)、[不对称近对](../paths/single.md)、[两对](../paths/pairs.md)及[四单项](../paths/charged.md)列出的命令在相邻目录复算，包含每一步的格号筛选。再回到本目录运行以下命令。第一行一次完成第 11 步和第 12 步的补充三项表证明。第二行独立检查三组路径定价，含四点核验最后三类的价格。

~~~powershell
py -3.11 -B -u second.py
py -3.11 -B -u crossbridge.py
~~~

也可在本目录只运行 `py -3.11 -B -u state.py` 完成第 11 步，再到相邻目录执行 `py -3.11 -B -u final3.py` 完成第 12 步。两条路线在最后三类之前使用相同的证书。

另外，[双副本中心法](hub.md)直接从第 8 步的 551 类出发，独立排除 195 类，剩 [356](after_hub.csv)。复算命令为 `py -3.11 -B -u hub.py`。这条旁支只为提供可比较的独立估计，未计入主证明的排除数。

## 验证范围

证书由有理数动态规划、Arb 球算术、离散整数几何搜索和相应的数学论证共同构成。源码显式覆盖截断区间外的无界参数。各旧格的全部参数都被相应上界覆盖时才排除。前一步未通过的格由后续估计处理，不以抽样中的成功率作判据。

此处没有完成 Lean 形式化。数值重算仍依赖证明中的解析不等式、代码、编译器及算术库。格数不对应参数空间体积、概率或解决比例。
