# 高斯单信号的精确超额常数

本篇接续[变分公式与阶估计](order.md)，把均值平移的上下界合并为精确等价式。证明为解析推导，未作独立外审。记 $\ell=\log n$。在该文的模型和极限次序下，
$$
 \boxed{\displaystyle\lim_{n\to\infty}\sqrt{4\pi\log n}
 \left(\lim_{q\downarrow0}\frac{U_n(q)}q-1\right)=\log 2 .} \tag{1}
$$
先固定真零数 $n$ 并令水平趋于零，再令 $n$ 趋于无穷。信号的正均值和相关矩阵可依赖于前面两个参数。下界可在全矩阵正定、真零两两严格正相关的子类中达到相同首项。这里没有给出任意联合路径的二阶结论。

## 1　接近最优时，按质量抽出的两项几乎等大

沿用前篇的 $d\le n$、$W_i=\exp(H_i-v_i/2)$、$S=\sum W_i$、降序权重 $w_j$、$I$ 和 $C_k=c/k$。取 $G=(I-S)_+$。只需要证明，在 $\mathbb E(I-S)\ge0$ 的任意序列上
$$
 \limsup \frac{\sqrt{4\pi\ell}}n\mathbb E G\le\log 2 .\tag{2}
$$
不妨 $d\ge1$ 且 $0<c<\infty$，其余情形由前篇确定性界可知 $G=0$。置 $A=\max_j j w_j$。若所有可行混合秩的右端最大值 $B\le A$，或根本没有混合秩，则 $I\le A$。否则令 $m$ 为达到 $B$ 的下标。前篇式 (4) 的证明只要 $B>A$ 就有效，所以
$$
 I\le mw_m+b_m+\frac{\sum_{j>m}w_j}{m+1}
 \le S-\tfrac12(S-A)+b_m,\qquad
 b_m=\frac{c}{(m+1)^2}\le w_m.
$$
在 $B\le A$ 或无混合秩时末项取 0。将 $b_m$ 平分给前 $m$ 个权重，与前篇第 4 节完全相同的求和给 $\mathbb E[b_m\mathbf1_{\{B>A\}}]=O(n/\sqrt\ell)$。其中 $m>\ell$ 时用 $b_m\le S/m$。因此
$$
 \mathbb E(S-A)=O(n/\sqrt\ell).\tag{3}
$$

在指标与样本的乘积空间上使用质量不超过 1 的测度
$$
 d\nu(i,H)=\frac{W_i}n\,d\Pr(H).
$$
给定样本，另抽 $j$，概率 $p_j=W_j/S$，得到对称测度 $d\nu_2(i,j,H)=W_iW_j\,d\Pr/(nS)$。下文说某事件可忽略，指在相应的测度下其质量趋于零。**对每个固定 $u>0$，有**
$$
 \nu_2\{|\log W_i-\log W_j|>u\}=o(1).\tag{4}
$$
确实，取 $k$ 达到 $A$。在前 $k$ 个权重中各截取 $w_k$，这些质量总和为 $A$。余下质量为 $S-A$。不在前 $k$ 名的权重总和至多 $S-A$，前 $k$ 名中大于 $e^u w_k$ 者的总和至多 $(S-A)/(1-e^{-u})$。由 (3) 分别控制两个边际即可。

## 2　条件尺度方向上的斜率

写 $H_i=\langle a_i,X\rangle$，$X$ 为有限维标准高斯，$\|a_i\|^2=v_i$。固定 $0<\varepsilon<1/2$，只考察
$$
 v_i\ge 2(1-\varepsilon)\ell .
$$
在测度 $\nu$ 下，给定指标 $i$，$Y_i=\log W_i$ 服从均值 $v_i/2$、方差 $v_i$ 的正态分布。将 $X$ 沿 $a_i$ 分解，正交残差独立于 $Y_i$。固定该残差，以 $s=Y_i$ 为变量。记
$$
 L_j(s)=\log(W_j/W_i),\qquad
 \lambda_j=L'_j(s)=\langle a_i,a_j\rangle/v_i-1,\qquad
 D(s)=\sum_j e^{L_j(s)}=S/W_i.
$$
每个 $L_j$ 是仿射函数。以下极限仅在上述指标范围上使用。

**斜率引理。** 对任意固定 $\eta>0$，
$$
 \nu_2\{v_i\ge2(1-\varepsilon)\ell,\ |\lambda_j|>\eta\}=o(1).\tag{5}
$$
首先，在 $\nu_2$ 下两个边际都满足 $|\log W_k-v_k/2|\le M\sqrt{v_k}$，例外质量至多 $4\bar\Phi(M)$，包括 $v_k=0$ 的情形。在 (4) 的好事件上，将两式相减并除以 $\sqrt{v_i}+\sqrt{v_j}$，得到 $|\sqrt{v_i}-\sqrt{v_j}|\le 2M+o(1)$。先令 $n$ 大再令 $M$ 大，知 $v_j/v_i\to1$ 依测度成立。于是 $|\lambda_j|>3$ 的质量可忽略。

在给定 $i$ 和残差后，令 $p_j(s)=e^{L_j(s)}/D(s)$。在 $s$ 和 $s+1$ 处，按 $p_j$ 抽取时 $|\lambda_j|>3$ 或 $|L_j|>\eta/3$ 的平均质量均为 $o(1)$。对 $s$ 已证，对 $s+1$ 则利用方差 $v_i$ 的正态分布平移 1 后全变差为 $O(1/\sqrt{v_i})$。除去可忽略的 $(i,H)$ 集合，$s+1$ 处至少一半质量满足 $|\lambda_j|\le3$，故
$$
 D(s+1)\le2e^3D(s).
$$
于是当 $|\lambda_j|\le3$ 时，$p_j(s+1)\ge e^{-6}p_j(s)/2$。若再有 $|\lambda_j|>\eta$ 和 $|L_j(s)|\le\eta/3$，则 $|L_j(s+1)|>\eta/3$。比较这两处的质量即得 (5)。

## 3　任意固定长度的典型区间中，相对权重的有效部分近乎不变

对给定 $i$，设 $J_i$ 为确定区间，长度至多固定 $H_0$，且整个区间到 $v_i/2$ 的距离至多 $T\sqrt{v_i}$，其中 $T$ 固定。空区间可忽略。固定 $D_0<\infty$、$0<\eta<1$。称 $s\in J_i$ 有效若 $D(s)\le D_0$。我们证明，对除去总质量 $o(1)$ 的指标和正交残差之外的每一组，所有有效 $s$ 均满足
$$
 e^{L_j(s)}\ge\eta\quad\Longrightarrow\quad|\lambda_j|\le\eta .\tag{6}
$$
这里指标和残差使用 $\nu$ 在二者上的边际，不再随机抽 $s$。

取左右区间
$$
 [v_i/2-(T+2)\sqrt{v_i},\,v_i/2-(T+1)\sqrt{v_i}],
 \quad
 [v_i/2+(T+1)\sqrt{v_i},\,v_i/2+(T+2)\sqrt{v_i}].
$$
按条件正态测度，每段质量是与 $i,n$ 无关的正常数。由 (5) 和 Markov 不等式，对除去可忽略部分的指标及残差，左右各能选取一点，使得该点至少一半后验质量满足 $|\lambda_j|\le\eta/2$。任取有效 $s$，对 $\lambda_j>\eta$ 用右点 $s'$，对 $\lambda_j<-\eta$ 用左点，记 $l=|s'-s|\ge\sqrt{v_i}$。有
$$
 e^{L_j(s)}e^{\eta l}\le D(s')\le2e^{\eta l/2}D(s)\le2e^{\eta l/2}D_0.
$$
故该项在 $s$ 的相对权重小于 $\eta$，得到 (6)。两点可同时用于整个区间。

## 4　两次命中的必要窗口

固定一组正权重。对任意 $y>0$ 写 $N(y)=\#\{i:W_i\ge y\}$。分别在末秩为 $r$ 的区间换元 $t=ry$，每次命中的积分密度恰为 $N(y)$。若 $N(y)=k>0$，可命中的秩只有 $k$ 或 $k+1$。两者同时命中要求
$$
 \frac{C_{k+1}}{k+1}\le y<\frac{C_{k+1}}k .\tag{7}
$$
因为 $t=(k+1)y$ 必有备择通过，而在 $t=ky$ 若备择过第 $k+1$ 道门槛，秩 $k+1$ 也可行，产生矛盾。以 $E(y)$ 表示 $N(y)>0$ 且满足 (7)。因此
$$
 (I-S)_+\le\int_0^\infty N(y)\mathbf1_{E(y)}\,dy .\tag{8}
$$
关键是 $k$ 固定时，(7) 在 $\log y$ 轴上的长度为 $\log(1+1/k)\le\log 2$。为防止随尺度任意切换 $k$，还需下述截断。

## 5　截断到一个固定长度区间

只在 $I>S$ 上取第 1 节选定的 $m$。固定整数 $M\ge2$ 和实数 $R>1$。除去 $m>M$ 和 $w_1>Rc$，损失的 $\mathbb E G$ 至多
$$
 O\left(\frac n{\sqrt\ell}\left(\frac1M+\frac1R\right)\right)+o(n/\sqrt\ell).\tag{9}
$$
对 $m>M$，前篇上界中只取 $j>M$ 的包络，其积分不超过
$1/(M+1)+\sum_{j>M+1}(2j+1)/(j(j+1)^2)=O(1/M)$。$m>\ell$ 及小方差项仍按前篇处理。

对任何固定 $r>0$，还有
$$
 c\Pr(w_1\ge rc)\le \frac1r\left[\frac n{\sqrt{4\pi(1-\varepsilon)\ell}}+o(n/\sqrt\ell)\right].\tag{10}
$$
对大方差项用前篇式 (5) 和并集界，对小方差项用其最大值的期望至多 $n^{1-\varepsilon/2}+n e^{-\varepsilon^2\ell/16}$。取 $r=R$ 并用 $G\le b_m\le c$ 即得 (9) 另一部分。

保留事件记作 $\mathcal A$。其上 $w_1\ge c/(M+1)^2$ 且 $S<B\le (M+1)Rc=:D_*c$。固定 $\delta>0$，置 $a_0=\exp(-(D_*+2)/\delta)$。能选 $a\in[a_0c,c]$ 使 $a(N(a)+1)\le\delta c$。否则对 $da/a$ 积分即与 $\int_0^c(N(a)+1)\,da\le S+c$ 矛盾。

仅保留 $p=N(a)$ 个最大真零及同一个备择，保留原门槛序号，记相应量为 $I_p,S_p$。如果完整和缩短程序的 FDP 不同，完整程序必有一个被删真零通过末秩。此时若拒绝 $j>p$ 个真零，必有
$$
 t\le(j+1)w_j\le (p+1)a+(S-S_p).
$$
所以 $I\le I_p+(p+1)a+S-S_p$。将 (8) 用于缩短程序，在 $y<a$ 至多损失 $pa$，在 $y\ge a$ 的计数等于原计数。得到
$$
 G\le 2\delta c+\int_{a_0c}^\infty N(y)\mathbf1_{E(y)}\,dy\quad\text{在 }\mathcal A\text{ 上}.\tag{11}
$$
首项乘 $\Pr(\mathcal A)$ 后由 (10) 控制为 $O_M(\delta n/\sqrt\ell)$。

## 6　合并

将 (11) 的积分按 $i$ 拆开并令 $y=uW_i$。参与者满足 $a_0 c\le W_i\le D_*c$ 及 $S/W_i\le D_*/a_0=:D_0$。在 $\mathcal A$ 上参与者至多 $D_0$ 个，所以小方差者贡献至多 $D_0 n^{1-\varepsilon/2}+n e^{-\varepsilon^2\ell/16}=o(n/\sqrt\ell)$。大方差者的贡献至多
$$
 \sum_i\mathbb E\left[W_i\mathbf1_{\{Y_i\in J,\ D(Y_i)\le D_0\}}
 \int_0^1\mathbf1_{E(uW_i)}\,du\right],
 \qquad J=[\log(a_0 c),\log(D_*c)] .
$$
此处及下文求和限于大方差项，解释为 $D(Y_i)=S/W_i$。将 $J$ 与 $[v_i/2-T\sqrt{v_i},v_i/2+T\sqrt{v_i}]$ 相交得到 $J_i$。利用倾斜正态密度，损失至多 $|J|e^{-T^2/2} n/\sqrt{4\pi(1-\varepsilon)\ell}$。其余部分去掉密度后，付出系数 $1/\sqrt{4\pi(1-\varepsilon)\ell}$。第 3 节去掉的残差和指标所对应的未加密度积分至多 $o(n)|J|$。

最后固定一组好的指标和残差。在有效点 $s$ 上，$N(ue^s)$ 正是满足 $e^{L_j(s)}\ge u$ 的项数。若无有效点则无需处理。否则选一个有效点 $s_*$。当 $u\ge\eta$ 时，每个能在有效点越过 $u$ 的相对权重由 (6) 知斜率绝对值至多 $\eta$。故除了长度之和至多
$$
 \eta+(e^{\eta |J|}-e^{-\eta |J|})\sum_j e^{L_j(s_*)}
 \le\eta+2D_0\sinh(\eta |J|)
$$
的 $u$ 集合之外，计数在所有有效点都相同。具体例外集可取 $[0,\eta]$ 与各 $e^{L_j(s_*)}[e^{-\eta|J|},e^{\eta|J|}]$ 的并。对其余 $u$，式 (7) 在 $s$ 上至多覆盖长度 $\log 2$。所以此组指标和残差的二重积分至多
$$
 \log 2+|J|(\eta+2D_0\sinh(\eta |J|)).
$$
先令 $n\to\infty$，再令 $\eta\downarrow0,\ T\to\infty$，此时 $M,R,\delta$ 固定。随后令 $\delta\downarrow0$，再令 $M,R\to\infty$ 和 $\varepsilon\downarrow0$。由 (9)–(11) 得 (2)。与[独立残差下界](order.md)合用，完成 (1) 的证明。

这里的一步实质限制是平移模型的 $b_j=c/(j+1)^2$。该式既使大 $m$ 的贡献可求和，又使保留的尺度都落在相对于 $c$ 的固定长度对数区间内。任意单调备择不能直接引用 (1)。
