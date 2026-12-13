# 从第八维起的严格分离及高维对数增长

采用 [Lyu、Wang 单侧模型](https://arxiv.org/abs/2611.19589v1)。以下 $h=q/K$。原文命题 6.1 给出八维构造，推论 6.2 给出八维对所有充分小 $q$ 的严格分离。以下区分固定维度、先取小水平极限、允许维度随水平增长三种结论。

## 1　所有相关符号均适用的有限上界

令 $0<q<1/2$，$t_l=-\Phi^{-1}(lh)$，$B(t)=\max_{\beta\ge0}\beta e^{-t^2(\beta+\beta^2)}$。则
$$
 \frac{s_K(q)}q\le 1+(K-1)h\sum_{l=2}^K l\log l\, B(t_l). \tag{1}
$$
右侧随 $q$ 非减。可用
$$
 \beta_*=\frac{2}{t^2(1+\sqrt{1+8/t^2})},\qquad
 B(t)=\beta_* e^{-t^2(\beta_*+\beta_*^2)}\le 1/(et^2).
$$

**证明。** 在全零模型，对第 $i$ 项强制置零后的拒绝数记为 $R_i$。将其恢复的留一恒等式及望远镜求和给出
$$
 \mathbb E\frac{\mathbf1_{\{i\ {\rm rejected}\}}}{R\vee1}
 =h+h\sum_{k=2}^K [\Pr(R_i\ge k\mid P_i\le kh)
                         -\Pr(R_i\ge k\mid P_i\le(k-1)h)] .
$$
比较 $P_i=khU$ 与 $P_i=(k-1)hU$，$U$ 均匀，共用高斯回归残差。若前一拒绝数至少 $k$ 而后一小于 $k$，则某一 $l\ge k$ 的通过状态必改变。至少一个负相关邻项 $j$ 在较大 $P_i$ 的样本通过 $lh$，在较小的样本未通过。正相关邻项不会作此改变。对固定 $j,l$，记 $D_{jl}(x)=\Pr(P_j\le lh\mid P_i=x)$。上述穿越事件的概率差按 $k=2,\ldots,l$ 求和正好是
$$
 \mathbb E[D_{jl}(lhU)-D_{jl}(hU)] .
$$
这一求和使用了**全部** $l\ge k$，只用 $l=k$ 会漏掉高秩交叉。

若 $\rho_{ij}=-1$，穿越概率为 0。否则对 $\rho_{ij}<0$ 写 $\beta=|\rho_{ij}|/\sqrt{1-\rho_{ij}^2}$、$v=-\Phi^{-1}(x)\ge t_l$。则
$$
 D_{jl}(x)=\bar\Phi(t_l\sqrt{1+\beta^2}+\beta v),\qquad
 \frac{dD_{jl}}{d\log x}=
 \beta\phi(t_l\sqrt{1+\beta^2}+\beta v)\frac{\bar\Phi(v)}{\phi(v)}
 \le lh\,B(t_l).
$$
最后一步由正态 Mills 比递减和 $(\sqrt{1+\beta^2}+\beta)^2-1\ge2(\beta+\beta^2)$。积分长度为 $\log l$。按所有 $i$ 和至多 $K-1$ 个负相关邻项相加得到 (1)。此界为定量比较服务，更精确的固定维数渐近常数见[二阶定理](global.md)。

## 2　八到十五维，一段明确的水平区间

令 $n=\lfloor K/2\rfloor-1$，$d=K-2n-2\in\{0,1\}$。取 $n$ 个 $U$、$n$ 个 $1-U$ 作真零，$U=\Phi(Z)$，另加 $d$ 个独立均匀真零。第一个备择在 $U>nh$ 时为 $(n+2)h$，否则为 1，第二个对 $1-U$ 作同样的变换。可分别用 $-Z,Z$ 作它们的潜变量。记 $B_n=2n+4n/(n+2)$。则
$$
 \frac{\mathrm{FDR}}q =\frac{B_n(1-dh)+d}{K}. \tag{2}
$$

偶数维时，每侧先有 $nh$ 的 FDP 1，再有 $2h$ 的 FDP $n/(n+2)$。这是原文八维构造及附录 E 的双块方法。奇数维多出的独立真零贡献精确为 $h$，因为其与自身被置零后的拒绝数独立。计算一侧重复块自身的 FDR 贡献，在 $0<U\le nh$ 上，独立真零不超过 $(n+2)h$ 时恰有 $n+2$ 项被拒，否则为 $n$。期望贡献为 $nh(1-2h)$。在 $nh<U\le(n+2)h$ 上，独立真零不超过 $(n+3)h$ 时总秩为 $n+3$，否则为 $n+2$，期望贡献为 $2h\, n(1-h)/(n+2)$。在 $(n+2)h<U\le(n+3)h$ 上仅前一种情况可交叉，期望贡献为 $nh^2$。两侧合计再加独立项即为 (2)。

式 (1) 的右侧随 $q$ 增大，式 (2) 的右侧不增。[Arb 验证程序](highdim.py)和[结果](highdim.txt)逐一核实下表右端点处 (2) 严格大于 (1)。首行两个保守读数分别为 1.05 和小于 1.047763。

| 固定维度 | 已证 $f_K(q)>s_K(q)$ 的区间 |
|---|---|
| 8 | $0<q\le3/200$ |
| 9、10 | $0<q\le1/100$ |
| 11 至 15 | $0<q\le1/200$ |

上述数字是充分条件。它们不声称反例在超过这些水平后消失。

## 3　任意多个块的单调构造

选择 $r,n,m\ge1$，先取 $K=r(n+m)$。用独立的 $Z_1,\ldots,Z_r$ 生成 $U_i=\Phi(Z_i)$。第 $i$ 个块包含 $n$ 个真零副本 $U_i$ 和 $m$ 个备择。对 $1\le j\le m$ 令
$$
 A_{ij}=
 \begin{cases}
 (n+jr)h,&U_i>(n+(j-1)r)h,\\
 1,&\text{否则}.
 \end{cases} \tag{3}
$$
每个备择只依赖本块的 $-Z_i$，对该潜变量非降，是合法的单侧模型。真零间相关只有 0 与 1。

仅有第 $i$ 块满足 $U_i\le q$ 时，其他各块的全部备择取各自较小值。若 $U_i\le nh$，令 $j=0$。若 $(n+(j-1)r)h<U_i\le(n+jr)h$，则恰有前 $j$ 层备择全部到齐，可以拒绝 $n+jr$ 项。任一较高层 $s>j$ 只可能有 $n+jr+(s-j)(r-1)=n+sr-(s-j)$ 项通过其阈值，各层之间也不可能有更高交叉。若 $U_i>(n+mr)h$，则没有真零能被拒。故
$$
 \boxed{\displaystyle
 (1-q)^{r-1}D_{r,n,m}\le\frac{\mathrm{FDR}}q
 \le(1-q)^{r-1}D_{r,n,m}+\binom r2q,\quad
 D_{r,n,m}=\frac n{n+m}\left(1+\sum_{j=1}^m\frac r{n+jr}\right).} \tag{4}
$$
右端误差来自至少两个块同时有 $U_i\le q$。所有块均不在尾部时 FDP 为零。构造中的关键不在于同一个备择跨块观察，而在于 BH 的最后交叉把每层缺少一项与全部到齐区分开。

若补上 $d$ 个与全部原变量独立的均匀真零，$K=r(n+m)+d$，阈值仍为 $h=q/K$。独立项各自精确贡献 $h$，在它们全部大于 $q$ 且只有一个块在尾部的事件上，原块贡献照算，因而
$$
 \frac{f_K(q)}q\ \ge\ \frac dK+\frac{r(n+m)}K (1-q)^{r-1+d}D_{r,n,m}. \tag{5}
$$

## 4　从十六维开始的统一显式保证

对任意 $K\ge16$，取 $r=\lfloor K/3\rfloor\ge5$、$d=K-3r$、$n=2,m=1$。若 $0<q\le K^{-2}$，则 $D_{r,2,1}\ge8/7$，$3r/K\ge15/17$，且 $(r-1+d)q\le(K/3+1)/K^2<1/32$。故式 (5) 的右侧至少为
$$
 1+\frac{15}{17}\left(\frac87\frac{31}{32}-1\right)
 =1+\frac{45}{476}>1+\frac1{4e}.
$$
另一方面 $t_K^2\ge2\log K$。令 $u=\sqrt{2\log K}$，Mills 下界给 $\bar\Phi(u)>u/((1+u^2)\sqrt{2\pi}K)\ge1/K^2$。后一不等式在 $K=16$ 直接成立，$K/(u+1/u)$ 此后递增。代入 (1)，用 $\sum_{l=2}^K l\log l\le K(K+1)\log K/2$，得到 $s_K(q)/q<1+1/(4e)$。

**综上每个固定 $K\ge8$ 都有显式的正水平段使全零严格失去最不利性。** 此结论不预设失败性质随维数单调。

## 5　维数增长的两个不同极限

**先令 $q\downarrow0$。** 在 $K$ 增大时，取 $r=n=\lfloor\sqrt{K/(1+1/\log K)}\rfloor$、$m=\lfloor n/\log K\rfloor$，把余下的 $d$ 项补为独立真零。则 $d=o(K)$，$D_{r,n,m}=\frac n{n+m}H_{m+1}$。由 (5) 及一般 Benjamini–Yekutieli 调和上界，
$$
 \frac12\ \le\ \liminf_{K\to\infty}\frac1{\log K}
 \left(\liminf_{q\downarrow0} f_K(q)/q\right)
 \le \limsup_{K\to\infty}\frac1{\log K}
 \left(\limsup_{q\downarrow0} f_K(q)/q\right)\le1 .
$$
因此小水平放大倍数在维度方向的阶是 $\log K$。本文没有证明该迭代极限的精确常数为 $1/2$。

**允许维度随水平改变。** 记 $F_+(q)$ 为所有维数、真零之间两两非负相关时的 FDR 上确界，真零与备择之间的相关不受限制。令 $L=\log(1/q)$，取 $r=n=\lfloor1/(qL)\rfloor$、$m=\lfloor n/\log n\rfloor$。则 $(1-q)^{r-1}\to1$，$\log m\sim L$。由 (4) 得
$$
 \liminf_{q\downarrow0}\frac{F_+(q)}{q\log(1/q)}\ge1.
$$
反向界是 Su 的 FDR linking 原理的直接形式。记 $N$ 为真零数，$S_0=\min_{1\le v\le N} NP_{(v)}^{\rm true}/v$。若拒绝了 $V>0$ 个真零，则 $S_0\le NRh/V$，故 $\mathrm{FDP}\le \min(1,q/S_0)$。真零子矩阵非负相关保证 $\Pr(S_0\le x)\le x$，可用[留一证明](../../reconstruction.md)直接得到。积分上界为 $q(1+\log(1/q))$，故
$$
 \boxed{\displaystyle F_+(q)\sim q\log(1/q).}
$$
[Wei 2026，推论 2.2 与定理 3.1](https://arxiv.org/abs/2611.40273v1)给出任意真零高斯相关时的维度一致上界 $s_K(q)\le2eq$ 和 $\mathrm{FDR}\le2eq(1+\log(1/(2eq)))$（$2eq<1$）。因此不限制真零相关时也有 $\sup_K f_K(q)=\Theta(q\log(1/q))$，上式构造在所选维度使混合与全零最坏值之比发散。这两个界尚不足以确定全类的最优首项系数，后续[维数一致定理](uniform.md)确定了它等于 1。

**范围与归属。** (3) 继承原论文附录 E 双尾成对触发的思路，扩展到多个独立块与每层多项共同触发。它使用非连续的任意单调备择，不能当作标准高斯均值平移模型的反例。有关 Wei 等的先例与区别见[专门对照](../audit/superposition.md)。[独立排序检查](highdim.py)还对 1000 个小参数设计、21 个奇数维公式做了精确有理数回归测试。

## 6　统一的严格分离区间

利用随后得到的[维数一致首项](uniform.md)，可把充分小的水平取得与维数完全无关。令 $K=8r+d$，$0\le d\le7$，$r\ge1$。将原论文八维配置的每项各复制 $r$ 份，补 $d$ 个独立均匀真零，八维模型用水平 $q'=8rq/K$。在补项全部大于 $q$ 时，复制块的最后交叉精确对应原八维末次交叉，故其对 FDR 的贡献至少为 $(1-q)^d(21/20)q'$。补项每项独立于自身强制置零后的拒绝数，各自贡献 $q/K$。所以
$$
 \frac{f_K(q)}q\ \ge\ \frac dK+\frac{8r}K(1-q)^d\frac{21}{20}
 \ \ge\ 1+\frac8{15}\left((1-q)^7\frac{21}{20}-1\right)
$$
最后一步在括号非负时使用。由此
$$
 \liminf_{q\downarrow0}\inf_{K\ge8}\frac{f_K(q)-s_K(q)}q\ge \frac2{75}.
$$
特别地，存在同一个 $q_0>0$，使得所有 $0<q<q_0$ 和所有 $K\ge8$ 都有 $f_K(q)>s_K(q)$。这里未直接计算该统一 $q_0$ 的数值。后续的[统一显式区间](separate.md)给出了 $q_0=1/2500$。第 2、4 节的区间仍提供可直接代入的充分条件。第 5 节末的 $2e$ 上界也由[维数一致定理](uniform.md)进一步收紧为首项精确系数 1。

