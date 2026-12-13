# 快速增长维数下的全零上界与混合模型的精确首项

## 1　全零的有限样本不等式

设 $K$ 个真零的潜变量联合中心高斯、边际方差为 1，允许奇异及任意相关。每项可预先选择单侧或双侧，单侧的方向也可各自指定。记 $S=\min_{1\le k\le K}KP_{(k)}/k$。对于 $0<q<1/2$ 和 $\delta>0$，有

$$
 \boxed{\quad\frac{\Pr(S\le q)}q\le e^{2\delta}
 \left(1+\frac{q(\lceil(\log K)/\delta\rceil+1)}
 {e^{-\delta}-e^{-2\delta}}\right).\quad} \tag{1}
$$

因此对 $q\log(eK)\to0$ 的**任意联合序列**，在所有相关矩阵上取最坏值有
$$
 \sup_\Sigma\Pr(S\le q)=q\{1+O((q\log(eK))^{1/3})\}.
 \tag{2}
$$
这里包括例如 $K=\lfloor\exp(q^{-0.99})\rfloor$。独立检验给出下界 $q$。若单侧复合零假设的均值向零假设内部偏移，可逐项比较到边界情形，故上界仍成立。

**方法来源。** [Wei，2026，定理 2.1](https://arxiv.org/abs/2611.40273v1) 对平滑计数使用按尺度排序的首次越界与换测度，靠对称凸性控制期望。他的推论 2.2 允许全部维数，其定理 S2.2 在 $\log^2(K+1)=o(\log(1/q))$ 时给出全零的系数 1。我们直接使用经验计数，耦合各次换测度的样本，把反向变化造成的误差按越界高度积分。下文给出全部步骤。

## 2　首次越界的高度区间

统一令单侧 $P_i=\bar\Phi(X_i)$，双侧 $P_i=2\bar\Phi(|X_i|)$。令
$$
 D(t)=\frac{\#\{i:P_i\le t\}}{Kt},\qquad
 t_j=q e^{-j\delta},\quad 0\le j\le J=\lceil(\log K)/\delta\rceil .
$$
若 $S\le q$，则在某 $t=kq/K$ 有 $D(t)\ge1/q$。取大于等于 $t$ 的最小网格点 $t_j$，则 $t_j\le e^\delta t$，故 $\max_j D(t_j)\ge e^{-\delta}/q$。

设 $a=e^{-2\delta}/q,\ b=e^{-\delta}/q$。对任意 $a\le u\le b$，记 $E_j(u)$ 为按 $j$ 从小到大第一次有 $D(t_j)\ge u$ 恰在 $j$ 的事件。首达事件不交，且其并覆盖 $\{S\le q\}$。因此
$$
 a\Pr(S\le q)
 \le \sum_j\mathbb E[D(t_j)\mathbf1_{E_j(u)}]
 =\frac1K\sum_i\sum_j\Pr(E_j(u)\mid P_i\le t_j). \tag{3}
$$

固定 $i$。下面把所有条件概率放在同一概率空间。抽 $U$ 均匀于 $(0,1)$，单侧令 $\sigma=1$，双侧令 $\sigma$ 为独立对称符号。记 $c_i=1$ 或 2 分别对应单、双侧。第 $j$ 个样本用
$$
 X_i^{(j)}=\sigma z_j,\qquad z_j=\bar\Phi^{-1}(t_jU/c_i)>0,\qquad
 X_k^{(j)}=\rho_{ik}\sigma z_j+\epsilon_k .
$$
所有 $j$ 共用一组与 $(U,\sigma)$ 独立的高斯回归残差，$\epsilon_i=0$。各样本的分布精确等于条件于 $P_i\le t_j$ 的原模型，且 $z_j$ 递增。

将每个真零在阈值 $t_l$ 的通过指示写成单个或两个不交尾部之和，每个尾部的形式为
$$
 \mathbf1\{\tau X_k^{(j)}\ge\bar\Phi^{-1}(t_l/c_k)\}.
$$
单侧只取 $\tau=1$，双侧取 $\tau=\pm1$。按 $\tau\rho_{ik}\sigma\ge0$ 或 $<0$ 拆成顺向与反向，对应的计数均除以 $Kt_l$，记为 $D_l^+(j),D_l^-(j)$。这两个符号只描述相对于所选坐标 $i$ 的单调方向。固定 $l$，$D_l^+(j)$ 对 $j$ 非减。各反向尾部的条件均值非正、方差至多 1，且阈值为正，因此给定 $(U,\sigma)$ 时反向尾部通过概率至多 $t_l/c_k$，退化情形同样成立。每项至多有一个反向尾部，故
$$
 \mathbb E D_j^-(j)\le 1 . \tag{4}
$$

设 $A_{-1}=0$，$A_j=\max_{0\le l\le j}D_l^+(l)$。若第 $j$ 套样本属于 $E_j(u)$，那么对所有 $l<j$ 都有
$$
 D_l^+(l)\le D_l^+(j)\le D_l^+(j)+D_l^-(j)<u,
 \qquad
 u\le D_j^+(j)+D_j^-(j)\le A_j+D_j^-(j).
$$
故该事件的高度必落在 $(A_{j-1},A_j+D_j^-(j)]$。对每条样本路径，各 $(A_{j-1},A_j]$ 不交，额外的部分即使完全重叠也只需按其长度相加。于是
$$
 \sum_{j=0}^J\int_a^b\mathbf1\{\text{第 }j\text{ 套样本属于 }E_j(u)\}\,du
 \le b-a+\sum_{j=0}^J D_j^-(j). \tag{5}
$$
这里只要求同一 $i$ 下耦合，各 $i$ 无需共用样本。将 (3) 对 $u$ 积分，再代入 (4)–(5)，得到 $a(b-a)\Pr(S\le q)\le b-a+J+1$，即 (1)。取 $\delta=(q\log(eK))^{1/3}$ 即得 (2)。

## 3　限制维数增长时，允许任意真零相关的精确系数

令 $L=\log(1/q)$。若 $K=K(q)$ 满足
$$
 \log\log(eK)=o(L),
$$
则任意高斯真零和任意备择都满足
$$
 \mathrm{FDR}\le(1+o(1))q L. \tag{6}
$$
事实上，真零数 $N>0$ 时令 $S_0$ 为按 $N$ 个真零计算的 Simes 值。由 [Su 的 FDR-linking 比较](https://arxiv.org/abs/1812.08965)，$\mathrm{FDP}\le\min(1,q/S_0)$。因此
$$
 \mathrm{FDR}\le q+q\int_q^1 \Pr(S_0\le s)\frac{ds}{s^2}.
$$
令 $b_0=1/(\log(eK)L)$。则 $\log(1/b_0)=o(L)$ 且 $b_0\log(eN)\le1/L$。从 $q$ 到 $b_0$ 用 (2)，误差一致趋于零。从 $b_0$ 到 1 用 Wei 推论 2.2 的维数一致界 $2es$，其对单双侧混合也适用，因为全部换成双侧后每一项至多变成原来的两倍。这段贡献至多 $2eq\log(1/b_0)=o(qL)$。若 $N=0$ 则结论平凡。

结合[多块构造](highdim.md)及[联合序列下界](../audit/superposition.md)式 (4)，对原单侧高斯单调备择模型，当
$$
 \liminf\frac{\log K}{\log(1/q)}\ge2,\qquad
 \log\log(eK)=o(\log(1/q)),
$$
有
$$
 \boxed{\ f_K(q)\sim q\log(1/q),\qquad s_K(q)\sim q.\ } \tag{7}
$$
该范围包括每个固定 $c\ge2$ 下的 $K=\lfloor q^{-c}\rfloor$。这里的上界容许所有符号的相关，所构造的下界只用真零间的非负相关。(1) 本身仍随 $K$ 增长，进一步的[等周论证](uniform.md)去除了维数限制。

