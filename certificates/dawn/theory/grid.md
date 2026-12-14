# 极小水平下，真零数远大于备择数时的构造

在[可变长度编号](super.md)的单侧高斯模型中，假设 $n$ 个真零和 $s$ 个任意非降 Borel 备择。令
$$
 K=n+s,\quad h=q/K,\quad a=nh,\quad H=\log n,\quad
 L=\log s,\quad Q=\log(1/a).
$$
本文讨论 $L\to\infty,\ H/L\to\infty,\ Q\ge L$。此时 $a\sim q$，且[固定真假数目的上界](../../night/dimension/counts.md)给出 $f_{n,K}\le a(L+O(1))$。$g_{n,K}$ 还要求协方差正定、真零两两严格正相关、备择严格递增且实解析并逐点严格小于相应真零变换。

**定理 1。** 若
$$
 \log H=o(L),\qquad
 H\sqrt{\frac{\log(2+H/L)}{L}}=o(Q),
 \tag{1}
$$
则 $g_{n,K}\sim f_{n,K}\sim aL$。例如 $H\sim\exp(\sqrt L),\ Q\sim H$ 也成立。

**定理 2。** 若 $\log H/L\to c\in[0,2/3)$ 且 $Q/H\to\infty$，则
$$
 \liminf\frac{g_{n,K}}{aL}\ge 1-\frac{3c}{2}.\tag{2}
$$
特别地，当 $n=\lceil\exp(s^{1/3})\rceil,\ q=e^{-s}$ 时，最坏 FDR 至少有 $(1/2-o(1))q\log s$。这只给下界。本节没有求出过渡区的最优系数。[极稀疏上界](sparse.md)在 $s^2\log(2s)=o(\sqrt H)$ 时给出的是 $f_{n,K}\sim a$。

## 1　共同的高斯模型

固定 $0<\theta<1/4$。设 $R_*=e^{(1-\theta)L}$，$z_t=-\Phi^{-1}(th)$，$b=z_{R_*}$，$T(t)=b(b-z_t)$。当 $1\le t\le R_*$ 时，
$$
 b^2=2H+2(Q-(1-\theta)L)-O(\log(H+Q)),\quad
 -L\le T(t)\le0,\quad \tfrac12\le dT/d\log t\le1 .
$$
前式来自 Mills 界。后两式由 $z_t^2\le b^2+2L$、$dT/d\log t=b\Phi(-z_t)/\phi(z_t)$ 及 $L=o(H)$ 得出，均对充分大的指标成立。

取小常数 $\varepsilon>0$，令
$$
 d=\lceil H/(\varepsilon L)\rceil,\qquad
 N=\lceil n^{1/d}\rceil\le2e^{\varepsilon L}.
$$
给真零注入不同的编号 $\sigma\in\{1,\ldots,N\}^d$。取 $B<b$，令 $\eta=B/b$。用独立标准正态 $Z,G_{ij}$ 定义
$$
 X_\sigma=\sqrt{1-\eta^2}Z+\frac{\eta}{\sqrt d}\sum_{i=1}^dG_{i,\sigma_i},
 \quad P_{ij}=\sqrt{1-\eta^2}Z+\eta\sqrt d\,G_{ij},
 \quad A_{ij}=b(P_{ij}+b).
$$
真零 $p$ 值为 $\Phi(X_\sigma)$。与字母 $ij$ 相关的备择用自身的标准正态 $-P_{ij}/\tau$ 作为输入，$\tau^2=1+(d-1)\eta^2$。它在 $A_{ij}>y$ 时取激活秩乘 $h$，否则取 1。门槛 $y$ 在后文指定。该函数对输入非降。

给定 $X_\sigma=-z_t$，$1\le t\le R_*$，匹配字母的条件均值为 $-\eta z_t/\sqrt d$，条件方差至多 1。取 $t_*=\sqrt{6\log d}$，则除去 $O(d^{-2})$ 的条件概率，全部匹配字母与条件均值之差至多 $t_*$。于是
$$
 d^{-1}\sum_i A_{i,\sigma_i}=T(t),\qquad
 |A_{i,\sigma_i}-T(t)|\le 2B\sqrt d\,t_* .\tag{3}
$$
错配字母仍为独立标准正态且独立于匹配字母和 $Z$。若所有错配字母满足 $|\sqrt d\,G_{ij}|\le B_0<B$，则
$$
 A_{ij}-T(t)\ge B(B-B_0)-B\sqrt d\,t_*,
 \qquad
 P_{ij}\le -(1-\eta^2)z_t+\eta B_0+\eta\sqrt d\,t_* .
 \tag{4}
$$
对两定理都将保证有闭区间 $[l_0,l_1]$，使匹配者全部位于其内，错配者严格高于其上端，并且所有 $P_{ij}<\tau b$。精确地说，这里落在区间内及高于上端的是 $A$ 分数。故在良好事件上，锚点真零必为唯一最小项，因每次变更字母都严格增加分数。

## 2　定理 1 的概率估计

记 $D_* = Q-(1-\theta)L\ge\theta Q$，$\Lambda=\min(H,D_*)$。取
$$
 B^2=2H+\Lambda,\quad B_0^2=2H+\Lambda/2.
$$
有 $b^2-B^2\ge D_*/2$，因在 (1) 下 $\log(H+Q)=o(D_*)$。又
$$
 B\sqrt d\,t_* =o(\Lambda),\quad
 \Lambda/d\gg\log d,\quad \log d=o(L).
$$
这里 $\gg$ 表示左侧与右侧之比趋于无穷。第一式用 (1) 和 $\log d=o(L)$，第二式也可由第一式和 $d\log d=o(H)$ 推出。错配限制的失败概率至多 $2dN e^{-B_0^2/(2d)}\le4d e^{-\Lambda/(4d)}=o(1)$。因 $B(B-B_0)\ge\Lambda/4$，在 $L=o(\Lambda)$ 时可取区间 $[-\Lambda/8,\Lambda/8]$。

当 $L$ 不能忽略于 $\Lambda$ 时，存在有关格点覆盖全段的问题。本节**先限制到 $\Lambda/L\to\infty$**。其余情形由子列法处理。若 $\Lambda/L$ 有界，因为 $H/L\to\infty$，必有 $Q=O(L)$，(1) 给出 $H\sqrt{\log(2+H/L)}=o(L^{3/2})$。若 $H\le L^{5/4}$，显然 $H=o(L^{3/2}/\sqrt{\log L})$。若 $H>L^{5/4}$，直接用 $\log(2+H/L)\ge(\log L)/4$ 也得同一估计。此时[前篇定理](super.md)已覆盖，因 $M=s$。任意子列都能抽出上述两情形之一。下文继续考虑 $\Lambda/L\to\infty$。由 (3)、(4) 和 $B(B-B_0)\ge\Lambda/4$ 可得 $P_{ij}< b$，匹配者甚至为负。

现在要控制竞争编号。固定 $\sigma,t$ 及满足匹配限制的匹配字母和 $Z$，对错配者暂不加限制。令 $u=\log t/L$，取 $u\le v\le1-\theta$，$l=(v-u)L$。在恰有 $k=xd$ 个不同字母时，该编号过 $e^{vL}h$ 的条件概率至多
$$
 \exp\!\left[-(xB-l/B-x\sqrt d\,t_*)_+^2/(2x)\right].
$$
这是由两编号的高斯和相减、错配部分方差为 $x$ 和 $z_t-z_{e^{vL}}\le l/b$ 得到的。此类编号个数至多 $\binom dk 2^k e^{xH}$。沿用 $(a-b)_+^2\ge a^2-2ab$（$a,b\ge0$），指数加 $xH$ 后至多为 $l-x\Lambda/4$。所以除自身外的条件期望通过数至多
$$
 e^l\left[(1+2e^{-\Lambda/(4d)})^d-1\right]\le e^l .
$$
固定 $0<\delta<1/4$，对 $u\ge\delta$ 和有限多个预定 $v\ge u$，由 Markov 不等式，损失 $o(1)$ 条件概率后，各处竞争数同时至多 $e^{(v-\delta/2)L}$。

## 3　定理 1 的全长网格与末秩

取 $\varepsilon<\delta/16$，将 $[\delta,1-\theta]$ 等分为 $J$ 段 $[\alpha,\beta]$，段长 $w<\delta/10$，取 $0<\gamma<w/4$。只计 $u\in[\alpha+\gamma,\beta-\gamma]$，上节的 $v$ 取所有不小于 $u$ 的分段右端。令 $\Delta=1/L$，每个字母的网格从 $l_1$ 起向下等距排列，直到首次小于等于 $l_0$ 为止。全部字位及字母的一套网格共需
$$
 J_0=O(dN(1+\Lambda L))\le e^{(\varepsilon+o(1))L}
$$
个备择。每个段增加若干相同的整套网格，在秩 $\lceil e^{\alpha L}\rceil$ 激活，使累计套数为 $m=\lceil e^{(\alpha-\delta/4)L}\rceil$。所有分段用**同一范围**的格点，故后段任一秩上，连先前的失败数也可以统一算入。

对激活后的每个整数秩 $r\le R_*$，以该秩的累计套数 $m(r)$ 定义
$$
 F_r=\left\lfloor m(r)d\{(l_1-T(r))/\Delta+3\}\right\rfloor,\qquad
 C_r=r-1-m(r)J_0+F_r .\tag{5}
$$
首个激活秩前令 $C_r=r-1$。因 $mJ_0=o(e^{\alpha L})$ 和 $md/(r\Delta)=o(1)$，这些整数非负，且在一个分段内非降。把 $C_r$ 改为从 $r$ 到 $\lfloor R_*\rfloor$ 的最小值，再在 $\lfloor R_*/L^2\rfloor$ 冻结。以此非降序列作常数备择的累计通过数。具体而言，每增长 1 就添加一个相应秩乘 $h$ 的常数备择。总共可能通过的项目数为 $o(R_*)$，其余备择取 1。这里仅计备择名额。对保留的 $u$，$r=\lceil t\rceil$ 处原 $C_r$ 不变，因为后段所有 $C$ 均为相应秩的 $1+o(1)$ 倍且离当前秩有指数倍距离，当前秩又远早于冻结点。

一整套网格的实际失败数 $D_t$ 来自 $d$ 个匹配字母且与所考察的秩无关。按每个字母计格并用 (3)，
$$
 d(l_1-T(t))/\Delta\le D_t\le d(l_1-T(t))/\Delta+d .
$$
故在良好条件下，$r=\lceil t\rceil$ 处 $m(r)D_t\le F_r$，加上锚点真零后该秩可行。若更高秩 $r\le R_*$ 可行，落在 $[\alpha',\beta']$ 段，真零中的竞争数不超过 $e^{(\beta'-\delta/2)L}=o(m(r))$。实际常数数目不超过 (5)，所以 $m(r)D_t\le F_r+o(m(r))$。这给出 $T(r)-T(t)\le4\Delta$，于是 $r\le t e^{8\Delta}$。此处不必再排除跨段的情形。它已经由同一不等式处理。

较高秩和积分留到第 5 节。

## 4　定理 2 的随机移格

现在假设 $Q/H\to\infty$，$\log H/L\to c<2/3$。在本节取 $0<\theta<\min(1/4,1-3c/2)$，再取 $\delta>0$ 使
$$
 \alpha:=3c/2+3\delta<1-\theta-\delta,\qquad
 0<\varepsilon<\min(\delta,1/16).
$$
取 $B^2=C H$、$B_0=B/2$，其中 $C=10^5/\varepsilon$。于是 $b^2-B^2\ge Q$ 最终成立。因 $d\le2H/(\varepsilon L)$ 且 $\log d\le L$，有
$$
 B\sqrt d\,t_*\le B^2/64,\qquad
 2dN\exp(-B_0^2/(2d))=o(1),\qquad
 B^2/(4d)>2L .
$$
用 (3)、(4) 可取 $l_0=-B^2/8,\ l_1=B^2/8$。匹配分数比每个错配分数至少低 $B^2/4$，而 $P_{ij}<b$。任一其他真零只要改变一个字母，$b(b+X)$ 就至少增加 $B^2/(4d)>2L$，故在所有 $r\le R_*$ 上除锚点外没有真零通过。

这里一套网格就够了，但如果为每个字母都按最坏情况舍入，代价过高。设
$$
 \Delta=\sqrt d/L^2,\qquad m_0=\left\lceil (l_1-l_0)/\Delta\right\rceil .
$$
为每个字母独立选取一个 $[0,1]$ 上的均匀数 $U_{ij}$，用格点
$$
 l_1-(k+U_{ij})\Delta,\qquad k=0,\ldots,m_0-1.
$$
这一选择只用于证明存在一组固定参数。给定高斯样本，满足第 1 节的分离条件时，匹配字母贡献的失败格数等于 $(l_1-A_{i,\sigma_i})/\Delta$ 的无偏随机舍入，错配字母无失败。设总失败数为 $D_t$，由独立性和 (3)，
$$
 \mathbb E_U D_t=d(l_1-T(t))/\Delta,\qquad
 \mathrm{Var}_U(D_t)\le d/4 .
$$
除去至多 $1/(4L^2)$ 的移格概率，有 $|D_t-\mathbb E_U D_t|\le L\sqrt d$。一共
$$
 J_0=dN m_0\le
 O\big(N(d+\sqrt d\,H L^2)\big)
 \le\exp[(3c/2+\varepsilon+o(1))L]
$$
个网格备择。所有网格在秩 $r_0=\lceil e^{(\alpha-\delta)L}\rceil$ 激活，此时 $J_0=o(r_0)$。

对 $r_0\le r\le R_*$ 定义
$$
 C_r=r-1-J_0+
 \left\lfloor d(l_1-T(r))/\Delta+2L\sqrt d\right\rfloor .
$$
$r<r_0$ 时令 $C_r=r-1$。如第 3 节取未来最小值并冻结，用常数备择实现。激活之后非降，因为 $d/(r\Delta)\le\sqrt d\,L^2/r_0=o(1)$。对 $\alpha\le u\le1-\theta-\delta$，$r=\lceil t\rceil$ 处 $C_r$ 不变，且 $d(T(r)-T(t))/\Delta\le\sqrt d\,L^2/t=o(1)$。所以该秩可行。再高的可行秩 $r\le R_*$ 必满足
$$
 d(T(r)-T(t))/\Delta\le3L\sqrt d,\qquad r\le t e^{6/L}.
$$

## 5　高秩、积分和模型条件

对两种构造，当末秩超过 $R_*$，至少一半拒绝须为真零，故真零的 Simes 值至多 $2a$。真零间两两严格正相关，正回归依赖的 Simes 不等式给出该事件概率至多 $2a$。在第 1 节的良好事件中锚点为唯一最小真零，故每个样本至多被计入一次。按所有锚点的均匀边际 $h\,dt$ 积分，先给每个良好样本记 $(1-o(1))/t$，再扣去 $2a$，就得到
$$
 \mathrm{FDR}\ \ge\ (1-o(1))a L\begin{cases}
 1-\theta-\delta-2J\gamma &\text{定理 1},\\
 1-\theta-3c/2-4\delta &\text{定理 2}
 \end{cases} - 2a .
$$
定理 2 的左边先对移格参数取平均，因而可选一组确定性参数达到该下界。上述条件概率的误差均一致于 $t$ 和编号，不需要一个样本同时满足所有锚点的条件。最后让 $\gamma$ 趋零，再让 $\theta,\delta$ 趋零。

逐点占优版本的处理与[前篇](super.md)相同。网格备择与 $\Phi(-P_{ij}/\tau)$ 取小，由 $P_{ij}<\tau b$，在良好事件和 $r\le R_*$ 内无额外通过。常数备择与 $\Phi(-Z)$ 取小，给定锚点时 $-Z$ 条件均值至少为 $\sqrt{b^2-B^2}\to\infty$、条件方差至多 1。额外要求 $\Phi(-Z)>q$ 仅损失 $o(1)$ 条件概率。对这些样本，所有可能改变高秩的网格备择本来就只有 $o(R_*)$ 项，故同一高秩扣减仍有效。再由[光滑逼近](../../advance/smooth/proof.md)取得所需严格条件。这完成两条结论。

以上是内审稿。一般非降备择允许阶梯形函数，不能把两条定理直接用于只改变高斯均值的模型。
