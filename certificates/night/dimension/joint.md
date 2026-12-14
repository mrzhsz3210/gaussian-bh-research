# 维数增长与水平下降同时发生时，高斯 BH 的最大放大倍数

## 1　结论

设 $K$ 为假设总数，$q\in(0,1)$ 为 BH 水平，$h=q/K$。采用 [Lyu 与 Wang 的单侧高斯模型](https://arxiv.org/abs/2611.19589v1)。真零为标准高斯坐标经 $\Phi$ 的变换，每个备择是它自身标准高斯坐标的非降 Borel 函数。相关矩阵和函数可以随 $K,q$ 改变。令 $f_K(q)$ 为所有配置的 FDR 上确界。另以 $g_K(q)$ 表示[较小模型](../../advance/smooth/proof.md)中混合配置的上确界，要求潜变量相关矩阵正定，真零间两两严格正相关，所有备择函数严格递增、实解析且处处满足 $0<a_i(x)<\Phi(x)$。允许真零与备择负相关。所有对数都是自然对数。

**定理。** 沿任意 $K\to\infty,\ q\downarrow0$ 的联合序列，
$$
 \boxed{\qquad g_K(q)\ \sim\ f_K(q)\ \sim\
 q\,\min\{\log K,\log(1/q)\}.\qquad} \tag{1}
$$
分子分母之比趋于 1，不要求先取其中一个极限。这也是[维数一致的全零比较](../../../research/next/records2/proof.md)下混合最坏值与全零最坏值之比的一阶公式，后者之比等价于 $\min\{\log K,\log(1/q)\}$。它不适用于 $K$ 固定时直接代入，也没有把备择限制到仅有正态均值平移的子模型。

由此特别得到
$$
 \lim_{K\to\infty}\frac{\liminf_{q\downarrow0}g_K(q)/q}{\log K}
 =\lim_{K\to\infty}\frac{\limsup_{q\downarrow0}f_K(q)/q}{\log K}=1 .
$$
[先前分层构造](../../../research/next/general/highdim.md)在这个迭代问题给出的下界系数为 $1/2$。以下给出一个不用积分表或线性规划的新下界证明。对于上界，全模型引用本项目此前的维数一致全零定理。若只关心真零间非负相关，则由通常的 Simes 不等式就能得到同一上界。

[Lean 4 的部分核验](../audit/Phase.md)覆盖常数填充、拒绝数上下界的若干代数归约和复制。本文其余证明使用实数不等式，没有通过整数取整来近似真实高斯分布。

**文献边界。** 相同形式的联合首项已见[全向量弱负依赖下的研究](https://doi.org/10.5281/zenodo.24793467)。本篇关心它在高斯潜变量和逐坐标单调备择下的可达性，详见[检索与来源](../../audit.md)。

## 2　上界及下界的思路

每个真零处于第 $r$ 个宽度 $h$ 的箱内且被拒时，拒绝总数至少为 $r$。求和给 $f_K(q)\le qH_K=q(\log K+O(1))$。另一方面，若 $n>0$ 项为真零，令 $S_0=\min_{1\le j\le n}nP^{\rm true}_{(j)}/j$。有拒绝真零时 $S_0\le nRh/V$，故 Su 的比较给
$$
 \mathrm{FDP}\le\min(1,q/S_0),\qquad
 \mathrm{FDR}\le q+q\int_q^1 \frac{\Pr(S_0\le x)}{x^2}\,dx
 \le q\{\log(1/q)+O(1)\}.
$$
最后一步使用[一致上界](../../../research/next/records2/proof.md) $\Pr(S_0\le x)\le x[1+O((x\log^2(1/x))^{1/3})]$，误差除以 $x$ 后可积。真零非负相关时直接用 $\Pr(S_0\le x)\le x$。无真零时 FDR 为零。这就证明了 (1) 的上界。

对下界，先固定任意 $\epsilon>0$，在整个
$$
 0<q\le K^{-1-\epsilon}\tag{2}
$$
上证明 $g_K(q)\ge(1-o(1))q\log K$。关键是让一个值为 $th$ 的真零被拒时，总拒绝数既不小于 $t$，又几乎不超过 $t$。这样它对平均值的贡献接近 $h\,dt/t$。每个真零都需要做到这一点。若每项单独用一套备择，检验名额就会不足。

下面给每个真零一个由 $d$ 个字母组成的不同编号。各个字位的同一字母共用一组高斯坐标和备择。给定某个真零很小，它所用的 $d$ 个字母通常能从其他字母里区分出来，且对应的 $d$ 个分数的**算术平均恰为该真零的分数**。把这些分数和等距门槛比较，未通过数的总和就能反映 $t$。最后还要防止其他真零或更高的秩破坏这个安排。

## 3　共享坐标和条件分布

令 $L=\log K,\ b=-\Phi^{-1}(q),\ B=\sqrt{1+\epsilon/2},\ \eta=B\sqrt{2L}/b$。由 Mills 界，沿 (2) 有 $0<\eta<1$ 对所有充分大的 $K$ 一致成立。定义
$$
 z_t=-\Phi^{-1}(th),\qquad T(t)=b(b-z_t),\qquad 1\le t\le K.
$$
这里 $T(K)=0$。由 $z_1^2-b^2\le2L$（对正态风险率用下界 $x$ 积分），以及
$$
 \frac{dT}{d\log t}=b\frac{\bar\Phi(z_t)}{\phi(z_t)},\qquad
 \frac{z_t}{1+z_t^2}<\frac{\bar\Phi(z_t)}{\phi(z_t)}<\frac1{z_t},
$$
在整个区间上一致有
$$
 1/3\le dT/d\log t\le1,\quad -L\le T(t)\le0,\quad b\le z_t\le2b . \tag{3}
$$

取 $0<\delta<1/4$，固定整数 $d>16/\delta$。取 $N=\lceil K^{1/d}\rceil$，从 $\{1,\ldots,N\}^d$ 任选 $n=K-\lfloor K/L\rfloor$ 个不同编号 $\sigma$。取相互独立的标准正态 $Z,G_{ai}$，$1\le a\le d,1\le i\le N$。令
$$
 X_\sigma=\sqrt{1-\eta^2}Z+\frac{\eta}{\sqrt d}\sum_{a=1}^d G_{a,\sigma_a},
 \qquad
 P_{ai}=\sqrt{1-\eta^2}Z+\eta\sqrt d\,G_{ai}.
$$
$X_\sigma$ 是标准正态，真零值 $U_\sigma=\Phi(X_\sigma)$，各对真零相关至少 $1-\eta^2>0$。$P_{ai}$ 是实值辅助分数，方差 $\tau^2=1+(d-1)\eta^2$。下文每个与它相连的备择只使用标准正态坐标 $-P_{ai}/\tau$。写
$$
 A_{ai}=b(P_{ai}+b),\qquad
 \frac1d\sum_{a=1}^d A_{a,\sigma_a}=b(X_\sigma+b).\tag{4}
$$

**条件估计。** 记 $u=\log t/L\ge\delta$。给定 $X_\sigma=-z_t$，下列事件以 $1-o(1)$ 的条件概率同时发生。误差对 $\sigma,t$ 以及 (2) 中的 $q$ 一致。这里 $c>0$ 仅依赖 $\epsilon$。

1. 对全部匹配字母 $i=\sigma_a$，$A_{ai}=T(t)+o(L)$，且它们的平均精确等于 $T(t)$。
2. 对全部其余字母，$A_{ai}\ge T(t)+cL$。此外所有字母均有 $P_{ai}<\tau b$。
3. 对预先指定的有限多个 $v\in[u,1]$，其余真零中满足 $U_{\sigma'}\le K^v h$ 的项数至多 $K^{v-\delta/2}$。这里可先定一个与 $K$ 无关的有限集合，再只用其中大于等于 $u$ 的值。

证明如下。在给定条件后，匹配字母的 $G_{a,\sigma_a}$ 条件均值为 $-\eta z_t/\sqrt d$，标准差至多 1。取所有这些量与各自均值相差至多 $L^{1/4}$，其条件概率趋于 1。此时由 $P_{ai}-X_\sigma$ 消去共同的 $Z$，匹配分数的误差为 $O_{\epsilon,d}(L^{3/4})=o(L)$。平均恒等式由 (4) 给出。

所有未匹配字母仍相互独立且独立于已给定的变量。取常数 $1<B_0<B$。由并集界，这些字母均有 $|G_{ai}|\le B_0\sqrt{2L/d}$ 的条件概率趋于 1，因为 $dN=O_d(K^{1/d})$。此时
$$
 A_{ai}-T(t)\ge b\eta(\eta z_t-B_0\sqrt{2L}-\sqrt d\, L^{1/4})
 \ge 2B(B-B_0)L-o(L).
$$
取 $c=B(B-B_0)$ 即可。又
$$
 P_{ai}\le -(1-\eta^2)z_t+\eta B_0\sqrt{2L}+O_d(\eta L^{1/4})
 < b\le\tau b
$$
对所有未匹配字母成立，因 $\eta\le1$ 且 $b\ge B\sqrt{2L}$。匹配字母有 $P_{a,\sigma_a}=-z_t+o(L)/b<0$。

为证第 3 条，固定满足上述误差限制的匹配变量与 $Z$，此时不预先限制未匹配变量。设 $\sigma'$ 有 $k=xd\ge1$ 个不同字母。按差异位置作差，$X_{\sigma'}\le-z_{K^v}$ 要求
$$
 \frac{1}{\sqrt d}\sum_{a:\sigma'_a\ne\sigma_a}G_{a,\sigma'_a}
 \le -x\eta z_t+\frac{z_t-z_{K^v}}{\eta}+O_d(L^{1/4})
 \le -\sqrt{2L}\left(x-\frac{v-u}{2}-o(1)\right).
$$
最后一步用 $\eta z_t\ge B\sqrt{2L}$ 和 (3)。左边服从 $N(0,x)$。这样的编号至多 $\binom dkN^k=O_d(K^x)$ 个。用正态尾界和
$$
 x-\frac{(x-a)_+^2}{x}\le2a\quad(x>0,\ a\ge0)
$$
得所计真零数的条件期望至多 $K^{v-u+o(1)}$。$d$ 固定，故对 $k=1,\dots,d$ 一致。Markov 不等式与 $u\ge\delta$ 给出第 3 条。这里不要求不同竞争编号相互独立，也不要求没有其他真零通过。

## 4　用实际备择实现秩门槛

把 $[\delta,1]$ 等分为 $J$ 个长度 $w$ 的小段，固定 $J$ 足够大使 $w<\min(\delta/10,c/10)$。再取 $0<\gamma<w/4$。在每段 $[\alpha,\beta]$ 中只计入
$$
 u=\log t/L\in[\alpha+\gamma,\beta-\gamma]. \tag{5}
$$
各段的实际备择都要放到**同一个模型**中，以下各量由 $K,q$ 及预选参数确定，不依赖观测到的 $\sigma,t$。

记 $\Delta=1/L$。第 $j$ 段的激活秩 $r_j=\lceil K^\alpha\rceil$，复制数 $M_j=\lceil K^{\alpha-\delta/4}\rceil$。取从
$$
 B_j=T(K^\beta)+\gamma L/10
$$
开始向下、间距为 $\Delta$ 的等距格点，一直到首次小于或等于 $T(K^\alpha)-\gamma L/10$ 为止，含两端。每个字位、每个字母、每个格点 $l$ 配 $M_j$ 个相同备择
$$
 \begin{cases}
 1, & A_{ai}\le l,\\
 r_j h, & A_{ai}>l .
 \end{cases} \tag{6}
$$
这是其自身潜变量 $-P_{ai}/\tau$ 的非降函数。低于 $r_j$ 时该组尚不能通过，到达 $r_j$ 后只要输出较小值就能通过。整组所需名额
$$
 m_j=O_d(K^{1/d} L^2 M_j)=o(K^\alpha)
$$
且 $\sum_jm_j=o(K/L)$。每组由 $O(L^2)$ 个格点构成，$J,d$ 都不随 $K$ 增长。

下面用另外一批常数备择控制每个秩所需的失败数。对 $r_1\le r\le K$，令 $j$ 为满足 $r_j\le r$ 的最大下标，令 $m(r)=\sum_{i\le j}m_i$。定义整数
$$
 F_r=\left\lfloor M_jd\left[\frac{B_j-T(r)}{\Delta}+4\right]\right\rfloor,\qquad
 C_r=r-1-m(r)+F_r . \tag{7}
$$
$F_r$ 非负且为 $O_d(M_jL^2)$。有 $m(r)=o(K^\alpha)$，因此 $C_r\ge0$。同一段内 $F_r$ 每步至多降 1，因为
$$
 M_j d\,\frac{T(r+1)-T(r)}{\Delta}\le M_jdL/r=o(1).
$$
所以 $C_r$ 段内非降。在段间不作此假设。

令 $R_0=\lfloor K/L^2\rfloor$。对 $r_1\le r\le R_0$，令 $C'_r=\min_{r\le s\le K}C_s$。更小的秩用零，更大的秩保持为 $C'_{R_0}$。故 $C'_r$ 非降且在所有 $r\ge r_1$ 上不超过 $C_r$。只需在各秩 $r$ 增加 $C'_r-C'_{r-1}$ 个恒等于 $rh$ 的备择，便实现了这个通过数。它们总计至多 $R_0+o(K/L)$，与 (6) 合用仍少于 $\lfloor K/L\rfloor$ 个。剩余名额先填常数 1。

若满足 (5)，则 $r=\lceil t\rceil$ 在本段，$r<R_0$ 且
$$
 C'_r=C_r. \tag{8}
$$
事实上本段内已经非降，后续各段中 $s\ge K^\beta$ 而 $C_s\ge s(1-o(1))$，本段的 $C_r\le r+o(K^\alpha)=o(K^\beta)$。若已是末段，不涉及后续各段。这样既控制了跳到后续段的可能性，也不牺牲当前需要的通过数。

## 5　检查最后一次交叉

继续给定 $X_\sigma=-z_t$，取 (5) 和第 3 节的高概率事件。第 3 条用所有分段右端点 $\beta$。记 $D(r)$ 为已激活的 (6) 中输出 1 的数量，$N(r)$ 为其他真零中不超过 $rh$ 的数量。当 $r\ge t$，有一项已知真零通过，故第 $r$ 秩可行必有
$$
 D(r)\le F_r+N(r). \tag{9}
$$
因为通过者共 $1+N(r)+m(r)-D(r)+C'_r$ 个。若 $C'_r=C_r$，则 (9) 也是充分条件。

设 $t$ 在第 $j$ 段内部。按 (3) 和 (5)，所有更早段的格点最高不超过 $T(t)-\gamma L/3+\gamma L/10$。这些段的备择全部通过。本段的未匹配字母也全部通过，因为 $B_j-T(t)\le(w+\gamma/10)L<cL$。匹配字母的分数均在本段网格内部。对于每个匹配字母，失败格点数在 $(B_j-A_{a,\sigma_a})/\Delta$ 与这个值加 1 之间，含端点。由 (4)，只要 $r$ 在本段且 $r\ge t$，
$$
 M_jd\,\frac{B_j-T(t)}{\Delta}
 \le D(r)\le
 M_jd\left[\frac{B_j-T(t)}{\Delta}+1\right]. \tag{10}
$$

在 $r=\lceil t\rceil$，有 $0\le[T(r)-T(t)]/\Delta\le L/t=o(1)$。结合 (7)、(8)、(10)，$D(r)\le F_r$，因此该秩可行。最末交叉一定拒绝真零 $\sigma$。

为排除跳得过远，注意对任意包含候选秩 $r\ge t$ 的段 $[\alpha',\beta']$，其复制数 $M'$ 满足
$$
 N(r)\le K^{\beta'-\delta/2}=o(M')
$$
因为 $\beta'-\alpha'<\delta/10$。若仍在本段，由 (7)、(9)、(10) 得
$$
 T(r)-T(t)\le(4+o(1))\Delta,\qquad
 r\le t\exp(15/L)
$$
对充分大的 $K$ 成立。若进入后续段，则每个匹配分数均低于后续段的最低格点，因为至少相隔 $\gamma L/3-o(L)$，而下端只外扩 $\gamma L/10+\Delta$。仅该段的 $d$ 个匹配字母就会在所有格点失败。其失败数至少为
$$
 M'd\,[B_{\rm new}-T(K^{\alpha'})+\gamma L/10]/\Delta .
$$
这比该段的 $F_r$ 大至少 $M'd[\gamma L/(10\Delta)-4]$，超过 $N(r)$，与 (9) 矛盾。此论证对 $r>R_0$ 仍适用，因为 (9) 在整个末段均为必要条件。

于是给定真零 $U_\sigma=th$，以 $1-o(1)$ 概率它被拒且 $R\le t\exp(15/L)$。把 FDP 写成每个真零对 $1/(R\vee1)$ 的贡献之和，各项可分别计算，事件无须互斥。由边缘均匀性得到
$$
 \mathrm{FDR}\ge (1-o(1))n h e^{-15/L}
    \sum_{j=1}^J\int_{K^{\alpha_j+\gamma}}^{K^{\beta_j-\gamma}}\frac{dt}{t}
 =(1-o(1))qL(1-\delta-2J\gamma). \tag{11}
$$
这里先固定 $\epsilon,\delta,d,J,\gamma$ 再令 $K\to\infty$。随后依次让 $\gamma,\delta$ 任意小，即得 (2) 范围所需首项。

## 6　严格占优、光滑性与全部联合路径

先将 (6) 与各自的 $\Phi(-P_{ai}/\tau)$ 取较小值。第 3 节保证在用于下界的事件上 $\Phi(-P_{ai}/\tau)>q$，所以所有秩上的通过状态不变。全部常数备择可共用另一个独立均匀值 $W=\Phi(Z')$，也把常数与 $W$ 取小。只计 $W>q$，多出因子 $1-q$，不影响首项。现有变换均非降、分段线性且不超过自身的均匀输入。由[占优解析逼近](../../advance/smooth/proof.md)第 2 节的 Bernstein 多项式和独立高斯扰动，对每个固定模型都能任意逼近其 FDR，同时保持正定、真零间严格正相关及逐点严格占优。因求的是上确界，(11) 同样给出 $g_K$ 的下界。

给定任意联合路径，固定 $\epsilon>0$，置
$$
 D=\min\{K,q^{-1/(1+\epsilon)}\},\qquad
 k=\lfloor D/\log^2 D\rfloor,\qquad
 a=\lfloor K/k\rfloor,\quad q'=qak/K .
$$
有 $\log k=\log D-2\log\log D+o(1)$，$k\to\infty,\ ak/K\to1$ 且 $q'\le k^{-1-\epsilon}$。在 $k$ 维用上面的模型和水平 $q'$。每个值重复 $a$ 份，余下 $K-ak$ 项用独立于原模型的同一个均匀备择。它大于 $q$ 时，BH 每次可行的秩都能向上取到一个 $a$ 的倍数，且在 $ar$ 处的门槛恰等于 $rq'/k$，故此时 FDP 不变。概率因子 $1-q$ 可忽略。先使用未光滑的占优模型，再整体逼近即可。因此
$$
 \liminf\frac{g_K(q)}{q\min\{\log K,\log(1/q)\}}\ \ge\ \frac1{1+\epsilon}.
$$
令 $\epsilon\downarrow0$，结合上界即证 (1)。

**核查重点。** 式 (4) 用相同的 $d$ 个高斯成分来抵消误差，式 (7) 通过未来秩的最小值保证实际常数备择存在，式 (9) 约束每个更高秩。三者缺一都会削弱下界。这里只得到一阶等价，没有求次阶项，也没有给出少量检验时的数值保证。
