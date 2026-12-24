# 两个备择都随半径变得更易通过时的统一余量

本章独立说明如何使用公开版的同簇证书。仍用[上一章](prices.md)的径向权重、距离、$R_0=10^{80}$ 和 $\delta=\exp(-4R_0^2)$。现在两个备择都按 $t>c_{jl}W_j$ 通过第 $l$ 秩，$c_{jl}$ 随 $l$ 非增，允许零及无穷。四个真零，六个方向全在有限欧氏空间内。假设不能将四个真零分成两个组内距离均至多 $0.6$、四条跨组边均至少 $2R_0$ 的对。则
$$
 \mathbb E I\le6-\delta .
 \tag{1}
$$

这里要从[公开版的四真零同簇证明](https://github.com/mrzhsz3210/gaussian-bh-research/blob/v1.4.0/certificates/night/small6.md)提取固定余量。只引用“每个有限点处严格小于 6”不足以推出 (1)。以下区分其中只在无穷远消失的余量和其余有限表。若有完全重合的向量或某些切点等于零或无穷，这些积分不等式仍可使用。对于固定权重和固定的有限秩数，改变切点时只需避开有限个径向端点，积分由 $6\sum_iW_i$ 控制。因而允许先取有限正切点再取极限。两项备择在整个论证中都对各个真零使用同一套切点。

## 1　两条短边配对时的余量

若能选两条不相交的边，长度都不超过 $0.6$，称其为内边，余下四条为外边。按[两个近对证明](https://github.com/mrzhsz3210/gaussian-bh-research/blob/v1.4.0/certificates/advance/critical/paired4.md)分两种情形。

* 最短外边长度不超过 3 时，该证明式 (1) 的常数为 $22/3$，成对部分之和[小于 $-1.344$](https://github.com/mrzhsz3210/gaussian-bh-research/blob/v1.4.0/certificates/advance/critical/paired4.txt)。余量大于 $0.01$。
* 最短外边长度大于 3 时，其中至少一条边短于 $2R_0$。沿用同一证明式 (2)，各内边费用至多 $-5/3$，抵消常数 $10/3$。各外边费用采用 $\mathrm{remote}$。由[上一章式 (2)、(3)](prices.md)和 $g_{\mathrm{remote}}(3)<-0.004$，所有外边费用非正，至少一条小于 $-10\delta$。

在第二种情形中，余下的四个双副本积分均乘 $1/2$。分别沿两条不相交的外边求和，每对积分期望之和至多为 6，由[共同切点的双副本证明](https://github.com/mrzhsz3210/gaussian-bh-research/blob/v1.4.0/certificates/next/seven/equal.md)第 2 至 4 节给出。故两种情形均有 (1)。这里不能在第二种情形直接把全部外边费用替换为无穷端点的零。

## 2　其余距离格为什么有固定余量

下面不再有两条内边都短于或等于 $0.6$ 的配对。使用[公开版覆盖程序](https://github.com/mrzhsz3210/gaussian-bh-research/blob/v1.4.0/certificates/night/audit/grid.py)的同一套分区，六个真零距离分别在
$$
 0,\ 0.3,\ 0.6,\ 1,\ 1.5,\ 2.2,\ 2.75,\ 3.5,\ 4.5,\ +\infty
$$
形成的九段中取值。三角不等式、Ptolemy 不等式和重标号将 $531441$ 个初始格归为 4675 类。[覆盖记录](https://github.com/mrzhsz3210/gaussian-bh-research/blob/v1.4.0/certificates/night/audit/grid.txt)核对依次保留的清单。此处只需要剩余各项比 6 至少小 $10^{-12}$。以下逐组列出余量的来源，不将几何上不可能的格算作具有严格数值余量的格。

**第一轮。** [初筛程序](https://github.com/mrzhsz3210/gaussian-bh-research/blob/v1.4.0/certificates/advance/critical/scan.py)保留 2852 类。分支名称沿用其源文件。

* $\mathrm{diameter}$ 的两个方向分别给出 $22/3-6(0.225)$、$4+1.976044$ 的上界，第一个数按[端点值](https://github.com/mrzhsz3210/gaussian-bh-research/blob/v1.4.0/certificates/advance/critical/diameter.txt)取。其余不通过一般整数比较而直接排除的分支，除第 1 节的近对情形外，还有[一个近对与两个单项](https://github.com/mrzhsz3210/gaussian-bh-research/blob/v1.4.0/certificates/advance/critical/mixed.txt)和[三个近方向](https://github.com/mrzhsz3210/gaussian-bh-research/blob/v1.4.0/certificates/advance/critical/triple.md)。前者的增益至多为 $1.963440$，后者短外边时上界为 $22/3-1.434$，长外边时增益至多 $1.956862$。
* 初筛的其余数值判定使用严格负的整数作为 $\mathbb E I-6$ 乘正整数后的上界。各倍率为 $3\cdot10^6$、$3b\cdot10^6$ 或 $6b\cdot10^6$，其中 $b$ 是[统一权重](https://github.com/mrzhsz3210/gaussian-bh-research/blob/v1.4.0/certificates/advance/critical/scan.py)或[复制权重](https://github.com/mrzhsz3210/gaussian-bh-research/blob/v1.4.0/certificates/advance/critical/mixed.py)的分母，最大为 10。故余量至少为 $1/(60\cdot10^6)$。这些是做出排除时的整数判据。清单最后一栏对余下候选另有取整，不用于这一推论。

**后续各轮。** 以下给出每轮对前轮保留类的处理。表中“倍率”表示对 $M(\mathbb E I-6)$ 已有一个严格负的整数上界。使用倍率 $M$ 时，余量至少为 $1/M$。各行继承相应公开版证书中的解析归约和有限核验。

|经过的比较|剩余类数|控制 $\mathbb E I-6$ 所用的界|
|---|---:|---|
|[投影](https://github.com/mrzhsz3210/gaussian-bh-research/blob/v1.4.0/certificates/night/six/proof.md)、[副本](https://github.com/mrzhsz3210/gaussian-bh-research/blob/v1.4.0/certificates/night/six/repeats.md)|2351|投影余量大于 $0.00088$，副本倍率 $6\cdot10^6$|
|[六条边分别计价](https://github.com/mrzhsz3210/gaussian-bh-research/blob/v1.4.0/certificates/night/six/independent.md)|1190|倍率 $24\cdot10^6$|
|[四个位置联合](https://github.com/mrzhsz3210/gaussian-bh-research/blob/v1.4.0/certificates/night/six/spectrum.md)|1023|倍率 $75\cdot10^6$|
|[三项和](https://github.com/mrzhsz3210/gaussian-bh-research/blob/v1.4.0/certificates/night/six/leaves.md)|883|倍率 $12\cdot10^6$|
|[最近距离](https://github.com/mrzhsz3210/gaussian-bh-research/blob/v1.4.0/certificates/night/six/radial.txt)|846|倍率 $300\cdot10^6$|
|[近对](https://github.com/mrzhsz3210/gaussian-bh-research/blob/v1.4.0/certificates/night/paths/proof.md)、[非对称表](https://github.com/mrzhsz3210/gaussian-bh-research/blob/v1.4.0/certificates/night/paths/single.md)|551|上界分别为 $-0.001,-0.0001$|
|[两对联合](https://github.com/mrzhsz3210/gaussian-bh-research/blob/v1.4.0/certificates/night/paths/pairs.md)|448|上界 $-0.0001$|
|[共同第三秩](https://github.com/mrzhsz3210/gaussian-bh-research/blob/v1.4.0/certificates/night/paths/charged.md)|318|上界 $-0.0001$|
|[按长度分档](https://github.com/mrzhsz3210/gaussian-bh-research/blob/v1.4.0/certificates/night/six/state.md)|3|倍率 $24\cdot10^6$|
|[三加一](https://github.com/mrzhsz3210/gaussian-bh-research/blob/v1.4.0/certificates/night/paths/final3.md)|0|上界 $-0.0001$|

由此可知在第 1 节以外的每个可行格内，采用 $10^{-12}$ 的余量已足够。该估计对所有在格内的实际距离同时成立，包括末格中没有统一上界的有限距离。与第 1 节合用即得 (1)。

## 3　少于四个真零时

两项备择都按同一套径向切点计算，若局部真零数为 $k<4$，在新方向补入 $4-k$ 个真零，令它们的向量长度趋于无穷。按[上一章第 4 节](prices.md)的论证，补入后一定无法组成所排除的两个近对，且每个新增单项的积分期望趋于 1。扣除新增项，得到 $\mathbb E I\le k+2-\delta$。
