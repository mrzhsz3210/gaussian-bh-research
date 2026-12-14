# 一个单调备择与一个高斯均值平移具有相同的精确超额首项

本篇使用[变分公式](order.md)第 1 至 5 节，给出适用于全部单调备择的证明。它也提供了[均值平移首项](sharp.md)的另一种证明，毋须引用该篇的结论。

## 1　定理

在 $n$ 个真零与一个备择的单侧高斯模型中，记 $B_n$ 为固定 $n$ 先令 $q\downarrow0$ 时，最坏 FDR 与 $q$ 的比值极限。$A_n$ 为只允许一个高斯均值平移时的相应极限。详见[模型和极限定义](order.md)。有
$$
 \boxed{\displaystyle
 \lim_{n\to\infty}\sqrt{4\pi\log n}\,(B_n-1)=
 \lim_{n\to\infty}\sqrt{4\pi\log n}\,(A_n-1)=\log 2 .}\tag{1}
$$
即两个模型的首个超额项都是 $\log(2)/\sqrt{4\pi\log n}$。由于每个固定维数的全零上确界与 $q$ 之比趋于 1，把超额的基准换成全零最坏值仍得 (1)。该式没有给出水平和维数同时变化时的二阶结论。均值平移的下界可在完整相关阵正定、真零两两严格正相关的条件下取得相同首项。

前篇已证明极限存在及所需的下界。以下证明一般单调模型的上界。关键是当某个高斯样本使超过全零基准成为可能时，大部分质量必须落在几乎相等的若干权重上。若这些权重的个数在相关尺度上保持不变，就只需为一条门槛付出代价。

## 2　正超额与质量分配

写 $\ell=\log n$。沿用前篇的记号，$d\le n$，$W_i=\exp(H_i-v_i/2)$，$v_i=\operatorname{Var}(H_i)$，$S=\sum_i W_i$。将 $W_i$ 降序排列为 $w_j$。给定 $C_2\ge\ldots\ge C_{d+1}$，允许 0 与正无穷。第 $k$ 秩真零通过条件是 $t\le k W_i$，备择通过条件是 $t\ge C_k$。$I$ 是对 $dt$ 的 FDP 积分。根据变分公式，只须对任意满足 $\mathbb E(I-S)\ge0$ 且 $d>0$ 的参数序列证明
$$
 \limsup \frac{\sqrt{4\pi\ell}}n\,\mathbb E G\le\log 2,\qquad G=(I-S)_+ .\tag{2}
$$

记
$$
 A=\max_j jw_j,\qquad B=\max\big(\{(j+1)w_j:C_{j+1}\le(j+1)w_j\}\cup\{0\}\big).
$$
若 $B\le A$，则 $I\le A$。若 $B>A$，取实现 $B$ 的最小下标 $m$，写 $b_m=C_{m+1}/(m+1)$。前篇第 3 节的积分估计只需 $B>A$，给出
$$
 I\le mw_m+b_m+\frac{\sum_{j>m}w_j}{m+1}
 \le S-\tfrac12(S-A)+b_m,\qquad b_m\le w_m.
$$
前篇第 4 节将 $b_m$ 平分给前 $m$ 项的估计仍适用，$m>\ell$ 时直接用 $b_m\le S/m$。因此
$$
 \mathbb E(S-A)=O(n\log\ell/\sqrt\ell).\tag{3}
$$
在 $G>0$ 时必有 $B>S$，因此
$$
 0<G\le b_m\le w_m,\qquad S<(m+1)w_m,\qquad w_1<2w_m.\tag{4}
$$
最后一项由 $S\ge w_1+(m-1)w_m$ 得到。

将 $G$ 平分给前 $m$ 个指标，并列按预设顺序处理。记 $g_i=G/(mW_i)$ 若分给 $i$，否则为 0。故 $\sum W_i g_i=G$。可以忽略 $m>\ell$ 时的分配，其期望至多 $n/\ell$。再固定 $0<\varepsilon<1/2$，由前篇第 4 节，可以忽略 $v_i<2(1-\varepsilon)\ell$ 的分配，其期望为 $o(n/\sqrt\ell)$。以下默认 $g_i$ 在这两种情况取零，且只讨论大方差指标。对每个这样的指标，写 $s=\log W_i$，给定其余正交残差后总有
$$
 g_i(s)\le\sum_{\substack{j\le\min(d,\ell)\\0<b_j<\infty}}
 \frac{b_j}{j e^s}\mathbf1_{\{e^s\ge b_j\}},\qquad
 \int_{\mathbb R}g_i(s)\,ds\le H_{\lfloor\ell\rfloor}=O(\log\ell), \tag{5}
$$
这里 $b_j=C_{j+1}/(j+1)$，$H_r$ 为调和数。该粗界用来处理例外集。

## 3　按权重抽取的两个指标

使用有限测度
$$
 d\nu(i,H)=W_i\,d\Pr(H)/n,\qquad
 d\nu_2(i,j,H)=\frac{W_i W_j}{nS}\,d\Pr(H).
$$
两者的总质量都是 $d/n\le1$，后者的两个边际都是 $\nu$。给定样本后，选取 $j$ 的概率是 $p_j=W_j/S$。对任意 $0<u<1$，
$$
 \nu_2\{|\log(W_j/W_i)|>u\}=O\left(\frac{\log\ell}{u\sqrt\ell}\right).\tag{6}
$$
取 $k$ 达到 $A$。前 $k$ 个以外的质量至多 $S-A$，前 $k$ 个中大于 $e^u w_k$ 的质量至多 $(S-A)/(1-e^{-u})$。两个抽样指标均在其余集合时，它们的对数比绝对值至多 $u$。结合 (3) 即得。

写 $H_i=\langle a_i,X\rangle$，$X$ 是欧氏空间标准高斯向量。在 $\nu$ 下给定 $i$，$X$ 服从均值 $a_i$、协方差为单位阵的正态。写
$$
 x=\frac{s-v_i/2}{\sqrt{v_i}},\qquad s=\log W_i .
$$
则 $x$ 是标准正态，独立于 $X$ 在 $a_i$ 正交补上的残差。固定指标及残差，定义
$$
 L_j(x)=\log(W_j/W_i),\qquad \beta_j=L'_j(x),\qquad
 D(x)=\sum_j e^{L_j(x)},\quad p_j(x)=e^{L_j(x)}/D(x).
$$
各 $L_j$ 均仿射，$D$ 凸，$L_i=0$。残差和指标的测度为对 $\nu$ 积去 $x$，即每项的残差概率乘 $1/n$。

## 4　沿着凸函数的下降方向比较

取
$$
 T=\tfrac1{10}\sqrt{\log\ell},\qquad
 \eta=\ell^{-1/16},\qquad \delta=\ell^{-1/8},\qquad
 \tau=\ell^{-1/64}.
$$
下文只取 $n$ 足够大。我们先证明
$$
 \nu_2\{v_i\ge2(1-\varepsilon)\ell,\ |x|\le T+2,\ |\beta_j|>\eta\}=O(\ell^{-1/16}).\tag{7}
$$

给定指标 $i$ 和正交残差，取 $D$ 在 $[-T-2,T+2]$ 上的一个最小点 $x_0$。去掉 $|x-x_0|\le3\delta/\eta$ 的区间，所有 $j$ 的总损失至多 $O(\delta/\eta)$，因 $\sum p_j(x)=1$。另由 (6) 去掉 $|L_j(x)|>\delta$ 的部分。剩下每个 $|\beta_j|>\eta$ 的点，向 $x_0$ 方向平移 $3\delta/|\beta_j|$ 到 $x'$。于是
$$
 |L_j(x')|\ge2\delta,\qquad D(x')\le D(x),\qquad p_j(x')\ge e^{-3\delta}p_j(x).
$$
平移前后标准正态密度比受绝对常数控制，因为 $(T+2)\delta/\eta\to0$。对每个 $j$，在最小点两侧分别是一个固定平移，像集重数至多 2。积分再求和，剩余质量至多是 (6) 在 $u=\delta$ 时上界的常数倍。因此总质量为
$O(\delta/\eta+\log\ell/(\delta\sqrt\ell))=O(\ell^{-1/16})$，即 (7)。这里使用的是按 $p_j(x)$ 加权后的总质量，故无须为指标数 $d$ 再乘系数。

## 5　同一批近等权重在整个典型区间内保持稳定

好项的标准是 $|\beta_j|\le\eta$ 且 $|L_j|\le\eta$。由 (6)、(7)，在 $|x|\le T+2$ 内坏项的加权积分为 $O(\ell^{-1/16})$。左右两个区间 $[-T-2,-T-1]$ 和 $[T+1,T+2]$ 的标准正态质量各至少为 $\ell^{-1/100}$，对充分大的 $n$ 成立。因此，除去指标和残差总质量
$$
 O(\ell^{-1/16+1/100+1/64})=o(1/\log\ell),
$$
可在左右各选一点 $x_-,x_+$，使各自的好项质量至少为 $1-\tau$。这是对坏项积分使用 Markov 不等式。

固定这样一组指标和残差。记左端好项集合为 $J$，大小为 $k$。其中包括 $i$。在 $[x_-,x_+]$ 上有
$$
 e^{-u}\le e^{L_j(x)}\le e^u\quad(j\in J),\qquad u=(2T+5)\eta=o(1).
$$
特别地 $D(x_-)\le k e^u/(1-\tau)$。用右端好项反向比较两个端点，每个右端好项在左端的质量分子至少是其右端的 $e^{-2u}$ 倍，故 $D(x_+)\le e^{2u}D(x_-)/(1-\tau)$。由凸性及 $J$ 的下界，对整个 $|x|\le T$ 有
$$
 D(x)=(1+o(1))k,\qquad \sum_{j\notin J} e^{L_j(x)}=o(k).\tag{8}
$$
误差只取决于 $n$。这里的 $k$ 与 $J$ 均不随 $x$ 改变。

## 6　常数来自同一条门槛

在典型区间中若 $g_i>0$，则由 (4)，$w_m>W_i/2$，且 $D(x)=S/W_i<m+1$。结合 (8)，
$$
 (1-o(1))k-1\le m\le (1+o(1))k.\tag{9}
$$
右侧是因为前 $m$ 项中在 $J$ 之外的每一项都大于 $W_i/2$，而其总和是 $o(kW_i)$。

固定一个大整数 $M$。若 $k>M$，式 (5) 只需在 (9) 允许的整数上求和。由于每个 $j$ 的积分至多为 $1/j$，在 $|x|\le T$ 的总积分为 $O(1/M)+o(1)$，这里积分变量仍为 $s$。

若 $k\le M$，每个能分得正质量的 $s$ 都必有 $m=k$。确实，由 (8)，$J$ 外全部权重合计 $o(W_i)$，较大的 $k$ 项就是 $J$，故 $m\le k$。若 $m<k$，由于 $C_{k+1}\le C_{m+1}$ 且 $(k+1)w_k>(m+1)w_m$，前者也能构成可行混合区间，并给出更大的右端，矛盾。

这时在 $t>S$ 不可能有多于 $m$ 个真零被拒。若有 $j>m$ 个，则
$$
 t\le(j+1)w_j\le(m+2)\sum_{l>m}w_l=o(W_i).
$$
纯真零拒绝也不可能。因此 $t>S$ 时正 FDP 至多为 $m/(m+1)$，且要求 $t\ge C_{m+1}$，因为不超过 $m$ 个真零与一个备择同时被拒。又 $t\le B$。于是
$$
 G\le\frac m{m+1}(B-C_{m+1})_+=m(w_m-b_m)_+ .
$$
合用 (4) 和 $w_m\le W_i$，对固定 $m=k$，典型区间中的 $g_i$ 始终至多为
$$
 e^{-s}\min\{b_m/m,(e^s-b_m)_+\}.
$$
若该 $b_m$ 为 0 或无穷，没有正分配。否则对 $s$ 的积分至多
$$
 \int_0^\infty\min\{b_m/m,(w-b_m)_+\}\,\frac{dw}{w^2}
 =\log(1+1/m)\le\log 2 .\tag{10}
$$
这里分点为 $b_m$ 和 $(1+1/m)b_m$。同一 $i$ 和残差下只使用一条门槛，避免了对所有可能门槛累加调和数。

## 7　求和

在 $\nu$ 下给定 $i$ 和残差，$s$ 的密度为 $\phi(x)/\sqrt{v_i}$。大方差项的密度上界是 $1/\sqrt{4\pi(1-\varepsilon)\ell}$。在 $|x|>T$ 还可乘 $e^{-T^2/2}$。由 (5)，尾部代价在提取共同密度上界后只有 $O(e^{-T^2/2}\log\ell)=o(1)$。第 5 节被删的残差和指标也只损失 $o(1/\log\ell)\cdot O(\log\ell)=o(1)$。其余由第 6 节得
$$
 \mathbb E G\le o(n/\sqrt\ell)+
 \frac n{\sqrt{4\pi(1-\varepsilon)\ell}}\big(\log 2+O(1/M)+o(1)\big).
$$
先取 $n\to\infty$，再取 $M\to\infty,\ \varepsilon\downarrow0$，即得 (2) 和 (1)。全证不使用数值最优化或高斯区间积分。解析证明也可能有错误，目前尚无端到端形式化验证。
