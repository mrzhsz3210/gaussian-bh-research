# 任意维数下的 Simes 首项、自由备择推论及前例核查

## 1　允许任意备择时的统一余项

在 $K=n+s$ 个检验中有 $n\ge1$ 个真零，$s\ge0$ 个备择。真零为任意相关标准高斯向量的预先指定单侧或双侧检验，允许奇异和侧别混合。令 $W_{n,s}(q)$ 为所有这些相关矩阵与所有备择 $p$ 值取法下的 BH 最坏 FDR。备择可以依赖全部真零。设

$$
a=\frac{nq}{n+s},\qquad L=\min\{s+1,1/a\},\qquad 0<q<1.
$$

**推论。** 有绝对常数 $C$，可取 $C=101$，使对一切 $n,s,q$ 同时成立

$$
 a\log L-a\ \le\ W_{n,s}(q)\ \le\ a\log L+Ca.
\tag{A}
$$

因此对任何 $L\to\infty$ 的序列，$W_{n,s}(q)\sim a\log L$。若 $s$ 有界，(A) 本身只给出 $O(a)$ 上界。$n=0$ 时 FDR 恒为零，无须定义 $L$。

**上界。** 记 $S_0$ 为只用 $n$ 个真零的 Simes 值，$F(t)=\Pr(S_0\le t)$。若总拒绝数 $R$ 中有 $V>0$ 个真零，则

$$
 S_0\le\frac{nP^0_{(V)}}{V}\le\frac{aR}{V},\qquad
 \frac VR\ge \frac1{1+s}.
$$

这是 [Su 的 FDR-linking](https://arxiv.org/abs/1812.08965) 加上有限备择数的限制。置 $b=aL$。逐点有 $\mathrm{FDP}\le\min(1,a/S_0)\mathbf1_{\{S_0\le b\}}$。对右侧作层集积分得到

$$
 \mathrm{FDR}\le \frac{a}{b}F(b)+a\int_a^b F(t)\frac{dt}{t^2}.
\tag{B}
$$

第一项由 [Wei 推论 2.2](https://arxiv.org/abs/2611.40273v1) 至多为 $2ea$。对混合检验，将所有单侧值改为相应双侧值，每个值至多加倍即可。由[一致速率证明](../records2/proof.md)式 (1)，在绝对常数 $t_0>0$ 以下有

$$
 F(t)\le t+C_0 t^{4/3}\log^{2/3}(1/t).
$$

因此 $\int_0^1 (F(t)-t)_+\,dt/t^2$ 有统一有限上界。小水平部分由 $\int_0^{t_0} t^{-2/3}\log^{2/3}(1/t)\,dt<\infty$ 控制，余下部分用 $F(t)\le1$。代入 (B) 得 (A) 的上界。仅有 $F(t)\le(1+o(1))t$ 时通常只能从这一步推出对数主项，**可积余项**是获得绝对 $O(a)$ 的关键。

具体可取 $t_0=e^{-18}$，由[速率版式 (11)](../records2/proof.md)取 $C_0=250$。对 $u\ge18$ 用 $u^{2/3}\le7\exp((u-18)/27)$，并用 $e^6>400$，得
$$
 250\int_{18}^\infty e^{-u/3}u^{2/3}\,du
 \le \frac{250\cdot 7\cdot27}{400\cdot8}<15 .
$$
从 $t_0$ 到 1 改用 $F(t)\le2et$，故 $2e+15+18(2e-1)<101$。此处常数只为明确可用，未做最优化。

**下界。** 此构造及误差估计已见 [Wei §S2.3，式 (S2.2)–(S2.3)](https://arxiv.org/html/2611.40273v1)。取独立真零，令 $U$ 为最小真零值，$m=\lfloor L\rfloor$。若

$$
 U\in I_r=((r-1)a/n,ra/n],\qquad 1\le r\le m ,
$$

令 $r-1$ 个备择取 0，其他备择取 1。在这些区间之外全部备择取 1。此时第 $r$ 秩可拒，额外拒绝的必为真零，故 FDP 至少 $1/r$。在 $I_r$ 上最小值的密度 $n(1-u)^{n-1}\ge n(1-ra)$，于是

$$
 W_{n,s}(q)\ge\sum_{r=1}^m\frac{\Pr(U\in I_r)}{r}
 \ge aH_m-a^2m\ge a\log L-a ,
$$

其中 $H_m=\sum_{r=1}^m 1/r$。此下界的备择可读取全部真零，不能直接作为原始单侧高斯单调备择模型的下界。上界对该模型仍然有效。

当 $n=1$ 时最小值即唯一的真零值，密度为 1。此时 $m=s+1$，上述策略在 $I_r$ 上恰得 $1/r$，而任一策略若拒绝该真零都至少拒绝 $r$ 项，所以 $W_{1,s}(q)=aH_{s+1}$。

## 2　独立随机复制给出所有备择数的一致首项

**定理。** 对上述所有侧别、真零数和备择数，令 $m=\lfloor L\rfloor$。当 $a\downarrow0$ 时一致有
$$
 \boxed{\displaystyle W_{n,s}(q)=aH_m
 \left(1+O\left(\frac{1}{\log(1/a)}\right)\right).}
\tag{C}
$$
特别地，由于 $a\le q$，在 $q\downarrow0$ 时可对所有 $n,s$ 一起取相对误差的上确界，并以 $O(1/\log(1/q))$ 控制。这里的 $W$ 是备择任意依赖真零时的上确界。

**随机复制引理。** 独立于全部检验数据，给每个真零独立抽一个整数 $X_i\in\{1,\ldots,s+1\}$，尾概率为
$$
 \Pr(X_i\ge j)=1/j,\qquad 1\le j\le s+1.
$$
于是 $\mathbb E X_i=H_{s+1}$。记 $N=\sum_{i=1}^n X_i$，以第 $i$ 个真零值的 $X_i$ 份相同副本组成 $N$ 维全零向量，令 $S_X$ 为该向量的 Simes 值。对每一个固定数据集，均有
$$
 \mathrm{FDP}\ \le\ \Pr_X\left\{S_X\le \frac{Nq}{K}\right\}.
\tag{D}
$$
这个逐点比较本身不要求高斯性。随机总维数 $N$ 和随机水平 $Nq/K$ 同时出现，是为了保持原检验的每一秩阈值。若 $Nq/K\ge1$，右边按事件本身取值 1。

设 BH 拒绝了 $k\ge1$ 个真零和 $b\le s$ 个备择。每个被拒真零的值都至多 $(k+b)q/K$。只要其中某一个真零被复制了至少 $b+1$ 份，其余被拒真零各至少一份，重复全零向量就有至少 $k+b$ 个值落入同一阈值，因而 $S_X\le Nq/K$。这一充分事件的条件概率为
$$
 1-\left(\frac b{b+1}\right)^k\ \ge\ \frac{k}{k+b}.
$$
当 $b=0$ 时为等号。当 $b>0$ 时由 $(1+1/b)^k\ge1+k/b$ 即得。$k=0$ 时 (D) 显然成立。对 $k=1$ 各 $b$ 的上述概率恰为 $1/(1+b)$，说明为何选择这组尾概率。

**应用全零上界。** 固定 $X$ 后，副本仍为允许奇异矩阵的高斯全零模型。故对 (D) 先取原数据期望，再取复制数期望，可以应用[一致全零定理](../general/uniform.md)及其[速率](../records2/proof.md)。为得到明确余项，分两段。

* 若 $s+1\le a^{-1/2}$，有 $m=s+1$ 且 $\alpha_X=Nq/K\le\sqrt a$。对充分小的 $a$，函数 $t\mapsto(t\log^2(1/t))^{1/3}$ 在 $0<t\le\sqrt a$ 上递增。因为 $\mathbb E_X\alpha_X=aH_{s+1}$，所以
$$
 W_{n,s}(q)\le aH_{s+1}\big(1+O(a^{1/6}\log^{2/3}(1/a))\big).
$$
第 1 节下界是 $aH_m-a^2m$，在此段相对误差至多 $\sqrt a$。
* 若 $s+1>a^{-1/2}$，则 $L\ge a^{-1/2}$，而 $0\le H_m-\log L\le1$。式 (A) 给出 $|W_{n,s}(q)-aH_m|\le (C+1)a$，再以 $H_m\ge\frac12\log(1/a)$ 除之即可。

两段合并得 (C)。如果只需 $1+o(1)$ 的首项，直接在 $s$ 有界的子列用 (D) 和[一致全零首项](../general/uniform.md)，在 $s\to\infty$ 的子列用 (B) 和一致全零首项，即可不依赖速率证明。原四维单调备择问题中，取 $n=3,s=1$，(C) 只给出放宽模型已有的 $9q/8$ 首项。由于 (D) 改变了总体检验数和水平，不能将它解释成固定四维同一水平下的最不利性比较。

## 3　前例与贡献边界

| 来源 | 已有结论及相关边界 |
| --- | --- |
| [Wei，2611.40273v1](https://arxiv.org/abs/2611.40273v1)，定理 2.1、推论 2.2、定理 3.1 | 对数积分平滑的高斯计数具有维数一致的尾界。对双侧全零给出 $eq$，对单侧给出 $2eq$。按阈值排序后在首次越界处换测度是已用方法。其原文借助对称凸集上的概率比较。 |
| 同文定理 S2.1、S2.2，式 (S2.2)–(S2.4)，定理 S4.1 | 有限备择数的截断、按最小值选取备择、独立真零时 (A) 且上界常数可取 1 均已给出。一般相关时 S2.1 给出一致量级，S2.2 在 $\log^2(K+1)=o(\log(1/q))$ 下给出 $aH_{s+1}$ 首项。S4.1 在相关按指标距离衰减时对所有维数给出 $aH_{\lfloor L\rfloor}$ 首项。 |
| [Lyu、Wang，2611.19589v1](https://arxiv.org/abs/2611.19589v1)，命题 2.2、引理 5.1 | 单侧固定维数时所有相关矩阵上的首项，以及已知真零向量时对有限备择个数的逐点上界。 |
| [Zhang，2611.02513v1](https://arxiv.org/abs/2611.02513v1)，定理 2.1 | 固定维数的双侧全零在充分小水平下有精确有效性。全维首项不推出任一给定正水平的精确有效性。 |
| [Shang、Guo，2611.32898v1](https://arxiv.org/abs/2611.32898v1) | 允许维数任意而要求相关按指标距离衰减。 |
| [Roux 的学位论文](https://theses.hal.science/tel-01971574)，§4.5、§5.3.1 | 印刷页 96 的猜想 4.2 为双侧全零有限水平 Simes 不等式。印刷页 111–113 的单侧渐近讨论固定检验数、样本数趋于无穷，定理 5.2 要求极限的 PRDS。 |
| [Borell](https://doi.org/10.1007/BF01425510)、[Sudakov–Tsirelson](https://doi.org/10.1007/BF01086099) | 高斯等周不等式是经典输入，适用于任意可测集合的扩张。 |

**关于复制法。** 逐项核对了 [Lyu、Wang 原始 PDF](https://arxiv.org/pdf/2611.19589v1) 第 11 页定理 5.3 和第 21–22 页附录 A.3。定理 5.3 对两个真零用 $(c,K-c)$ 的重数，在 $c=1,\ldots,K-1$ 上平均，维数和水平保持固定。定理 A.5 以确定的整数重数实现有理权重。[Wei 的 PDF](https://arxiv.org/pdf/2611.40273v1) 第 21–23 页给出上表中关于备择数的结果，并说明 S2.2 的证明以 $1/P_i$ 分摊贡献、比较条件比值。第 45 页 S7.2 的独立复制拼接独立的整组样本，两组中同一坐标通常不同。第 45–46 页 S8.1 的先验权重改变阈值且每项拒绝只记一次。上述方法与 (D) 都有复制或权重思想的交叠。在所核对内容中未见 (D) 的逐坐标独立整数尾概率 $1/j$、随机总维数与同步调整水平的组合。

本轮拟议的新结果是[全维全零首项](../general/uniform.md)及其[统一速率](../records2/proof.md)、由该速率和 Wei 的既有方法得到的 (A)，以及随机复制引理 (D) 和它给出的全相关一致首项 (C)。拟议证明中，按高度积分、沿同一残差路径比较首达高度区间、利用方向内积和等周排除正相关总量不足的锚点，以及由对数导数控制残差的反向损失，是本次重点核对的步骤。已有的粗界和独立下界均应归于上述文献。

## 4　独立核查要点

1. [有限网格版](../general/records.md)的首达事件按单个样本定义。条件样本之间可以不同，但对每个固定的过去阈值，顺向计数在后来的条件样本上只会增加。反向尾的条件均值非正、方差不超过 1。对双侧的两个方向至多一个是反向，故每个反向期望贡献至多为 1。其余计数形成不重叠的纪录增量，按高度积分成立。
2. [无维数限制证明](../general/uniform.md)中，硬计数只用于提供粗界和捕获原拒绝事件。中央区间 $[\eta,1/\eta]$ 只用来截取参与换测度的贡献。各首达判断仍用全体分数，故去掉坏集合限制后的换测度等式没有漏掉非中央项。
3. 弱正相关集合的任意子集都满足同一有向向量和范数上界。受位移损失最大的子集可依赖该位移。一次性对所有尺度的坏集合取邻域，邻域均落在同一个大硬计数事件中，因此没有额外的网格点数因子。该步骤在标准高斯表示空间中使用等周，原协方差奇异不产生障碍。
4. 双侧条件符号在整条路径上固定。正向贡献在锚点增加时保持原符号。对任何当前下降的项，若 $y$ 为所用方向的当前投影，则 $y+|\rho|x\le|\xi|$，退化边也满足。用标准化残差的绝对值作上界合法。截断之后，Jensen 产生的 $d\log(R/d)$ 只需在 $d\le H$ 内控制。粗界只给 $R$ 的弱一阶尾界，直接假设其均值有统一常数会出错。
5. 对相邻两个有效下标，在后一个条件样本上重新评估前一个阈值。其分数严格低于后一个样本的首达高度。截断到同一高度区间后，望远镜求和只累计反向下降量，且总对数长度由第一个有效锚点约束。此处不要求有效下标连续，也不要求选取的高度集彼此不交。

## 5　检索范围与限制

核查采用 OpenAlex 至 2026 年 12 月 12 日的记录和 DataCite 出版年份 2026 的记录。下表各行是单独的精确词组组合检索，没有按论文去重。

| OpenAlex 组合 | 返回条数 |
| --- | ---: |
| 2026 年起，“Gaussian” “Simes” “dimension-free” | 7 |
| 2026 年起，“Gaussian” “Simes” “uniform” “small levels” | 5 |
| 2026 年起，“Gaussian” “Simes” “global-null” “coefficient” | 20 |
| 2026 年起，“Gaussian” “Simes” “maximal inequality” | 3 |
| 2026 年起，“Gaussian” “Simes” “growing dimension” | 2 |
| 不限起始年，“Simes” “uniform in dimension” | 17 |
| 不限起始年，“Gaussian” “exceedance counts” “Simes” | 3 |
| 不限起始年，“Gaussian isoperimetry” “Simes” | 0 |
| 不限起始年，“Gaussian isoperimetric inequality” “Simes” | 0 |
| 不限起始年，“Gaussian isoperimetric” “Benjamini-Hochberg” | 1 |
| 不限起始年，“Simes inequality” “isoperimetric” | 1 |
| 不限起始年，“Simes” “random multiplicities” | 0 |
| 不限起始年，“Simes” “random duplication” | 7 |
| 不限起始年，“Simes” “random replication” | 14 |
| 不限起始年，“Simes” “random weights” “harmonic” | 7 |
| 不限起始年，“Simes” “FDR” “multiplicities” “harmonic” | 12 |
| 不限起始年，“Simes” “clones” “global null” | 4 |
| 不限起始年，“Simes” “Benjamini” “weighted clone” | 1 |
| 不限起始年，“harmonic” “Simes” “number of alternatives” | 9 |
| [Wei 的直接引用](https://api.openalex.org/works?filter=cites:W7241981284,to_publication_date:2026-12-12) | 0 |

DataCite 以 “Gaussian” AND “Simes” 分别附加 “uniform”、“dimension”、“asymptotic” 均只返回 Wei。Roux 的论文命中等周组合，但正文仅在参考文献标题中出现相应词干，相关结论见上表。另一条 [Adaptive Threshold Estimation by FDR](https://arxiv.org/abs/1312.7840) 的摘要研究高斯序列中的自适应阈值估计。检索仅对最接近的文献核查相关正文，其他按题录或摘要筛查。未发现同一全维首项证明或一般相关下同一加性余项，不能据此保证优先权。所有数学核查均为内部复核，仍需同行独立评议。
