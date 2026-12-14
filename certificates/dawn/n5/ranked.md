# 条件高斯阈值的秩计数与六维上界

沿用[备择投影证明](projected.md)的单侧高斯模型和记号，$K$ 为检验总数，$n$ 为真零数，$1\le n<K$。$w<1$ 是给定上限，要求任一真零与任一非零的非负备择线性组合的相关系数都至少为 $-w$。本篇用一个同时限制所有同伴的次序统计量估计，改进逐对上界。备择函数只需非降 Borel 可测，相关矩阵允许奇异。

## 1　六维结论

每一行给出 $0<q\le Q$ 的充分条件。若相关下限满足对应的列，则 **$\mathrm{FDR}<q\le s_6(q)$**。真零之间的相关结构不受限制。

|$Q$|五真一假的 $w$|四真两假的 $w$|
|---:|---:|---:|
|0.010|0.600|0.745|
|0.020|0.550|0.710|
|0.050|0.450|0.640|
|0.100|0.316|0.550|
|0.130|0.235|0.505|
|0.150|0.178|0.475|
|0.170|0.110|—|
|0.180|0.064|—|
|0.190|0.010|—|
|0.193|0.001|—|
|0.200|—|0.395|
|0.250|—|0.310|
|0.287|—|0.230|
|0.320|—|0.140|
|0.335|—|0.080|

横线表示未单独计算，仍可使用更高水平行的结论。五真一假的限制直接施加在五条真零与备择的相关系数上。例如 $q\le0.05$ 时这些系数只要都不小于 $-0.45$ 就够了。四真两假时，若备择间的相关为 $a>-1$，只要八条真零与备择的相关都至少为 $-w\sqrt{(1+a)/2}$ 就满足条件，见[备择投影证明第 1 节](projected.md)。例如 $q\le0.05$、备择间非负时，逐对都至少为 $-0.452$ 即可。

## 2　固定真零及其投影

先假定相关矩阵正定。将第 $i$ 个真零作为锚点，令 $X_j=\langle v_j,G\rangle$，$v_j$ 为单位向量，$G$ 为标准高斯向量。真零的 $P_j=\Phi(X_j)$，各备择是自己潜变量的非降函数。使用[条件秩恒等式](cone.md)，令 $h=q/K$，$x_k(u)=\Phi^{-1}(khu)$，$z_l=-\Phi^{-1}(lh)$，$0<q<1/2$。设 $R_i$ 为强制第 $i$ 个 $P$ 值为零后的 BH 最大通过秩。写 $E_k=\{R_i\ge k\}$，$F_k(x)=\Pr(E_k\mid X_i=x)$，则该真零对 FDR 的贡献除以 $h$ 等于
$$
 1+\sum_{k=2}^K\int_0^1 [F_k(x_k(u))-F_k(x_{k-1}(u))]\,du. \tag{1}
$$
取[投影证明第 2 节](projected.md)给出的 $u_i\perp v_i$，使得
$$
 \|u_i\|\le R=\frac{w}{\sqrt{1-w^2}},\qquad
 \langle v_i+u_i,v_j\rangle\ge0\quad(j\ \mathrm{备择}).
$$
对其余真零记 $r_j=\langle v_i,v_j\rangle,\ s_j=\sqrt{1-r_j^2}$，令
$$
 \beta_j=(-r_j-\langle u_i,v_j\rangle)_+\le
 \frac{(w^2-r_j)_+}{1-w^2}.
$$
定义 $J=\{j:\beta_j>0\}$，$D=\{j\in J:\langle u_i,v_j\rangle\le0\}$，$d=|D|$，$b=K-d$。当 $j\in J\setminus D$，有 $r_j<0$ 且 $\beta_j\le-r_j$。

给定 $X_i=x$ 时写 $G=xv_i+Z$，$Z$ 是 $v_i^\perp$ 上的标准高斯向量。以 $\xi_j=\langle Z,v_j\rangle/s_j$ 表示标准化残差。对任意 $l\ge k$ 和 $x_{k-1}(u)\le x\le x_k(u)$，写 $s=-x\ge z_l$。同伴 $j$ 通过第 $l$ 秩等价于
$$
 \xi_j\le a_j,\qquad a_j=-A_j,\qquad A_j=\frac{z_l-r_js}{s_j}.
$$
记 $P_{jl}(x)$ 为给定 $\xi_j=a_j$ 时，在 $J\setminus\{j\}$ 中至少有 $l-K+|J|-1$ 项通过第 $l$ 秩的概率。所需数非正时概率取 1。

## 3　微小平移的两项费用

有上界
$$
 F_k'(x)\le
 \mathbb E[(-\langle u_i,Z\rangle)_+\,\mathbf1_{E_k}\mid X_i=x]
 +\sum_{l=k}^K\sum_{j\in J}\beta_j
 \frac{\phi(A_j)}{s_j}P_{jl}(x). \tag{2}
$$
这里条件期望把 $G$ 取作 $xv_i+Z$。证明如下。固定所有 BH 门槛后，每个备择潜变量的通过状态由有限个半直线确定，空集和全空间也允许。正定性使其余潜变量在锚点条件下有非退化的高斯密度，均值为 $x$ 的线性函数，故积分给出的 $F_k$ 连续可微。

比较 $x$ 和 $x+\delta$，先把右端残差变为 $Z+\delta u_i$。原右端概率减去改变后概率，除以 $\delta$，在 $\delta\downarrow0$ 时得到 $\mathbb E[-\langle u_i,Z\rangle\mathbf1_{E_k}\mid X_i=x]$。这是因为平移密度比为 $\exp(\delta\langle u_i,Z\rangle-\delta^2\|u_i\|^2/2)$，差商由高斯可积函数控制，且指标仅在零概率的门槛边界可能不连续。取正部得到 (2) 第一项。

若改变后的右端通过某一秩 $l\ge k$ 而左端未达到 $k$，则至少一个 $j\in J$ 新通过了第 $l$ 秩。其左端潜变量在 $(-z_l,-z_l+\delta\beta_j]$，且改变后的右端在 $J\setminus\{j\}$ 内需有至少 $l-K+|J|-1$ 个同伴通过，因为 $J$ 外至多有 $K-|J|$ 项。对 $j,l$ 用并集界。对每项先在上述窄区间内给定左端潜变量，再对其密度积分。正定性保证其余真零条件分布连续，故除以 $\delta$ 取极限得到第二项。将 (2) 在相应区间积分即可用于 (1)。

## 4　平移费用随秩收紧

记
$$
 D_l=\int_0^1(x_l(u)-x_1(u))\,du,\quad
 A_l=\phi(0)D_l,\quad
 M_l=\frac{\phi(z_l)}{lh},\qquad D_l=M_1-M_l.
$$
本节的 $D_l$ 是数，区别于同伴集合 $D$。对 $k\le b$，(2) 第一项至多 $\|u_i\|\phi(0)$。若 $k>b$，则事件 $E_k$ 要求某个 $l\ge k$ 有至少 $l-b$ 个 $D$ 中的同伴通过。定义
$$
 c_l=\frac1{l-b}-\frac{\mathbf1_{\{l<K\}}}{l+1-b}.
$$
因此 $\mathbf1_{E_k}\le\sum_{j\in D}\sum_{l=k}^K c_l\mathbf1_{\{\xi_j\le a_j\}}$。每个通过第 $l$ 秩的同伴也通过所有更高秩，权重之和至少 $1/(l-b)$。

若 $u_i=0$ 则第一项为零。否则 $T=\langle u_i,Z\rangle/\|u_i\|$ 与 $\xi_j$ 在 $j\in D$ 时相关非正。给定 $T$，$\Pr(\xi_j\le a_j\mid T)$ 关于 $T$ 非降，而 $(-T)_+$ 非增。由反向的单调函数协方差不等式得
$$
 \mathbb E[(-T)_+\mathbf1_{\{\xi_j\le a_j\}}]\le\phi(0)\Phi(a_j).
$$
由于 $s\ge z_l$ 且 $r_j<w^2$，有
$$
 \Phi(a_j)\le \Phi\left(\frac{w^2[-x_{k-1}(u)]-z_l}{\sqrt{1-w^4}}\right).
$$
右侧随 $u$ 非增，积分区间的长度 $x_k(u)-x_{k-1}(u)$ 随 $u$ 非降，故积的积分至多为积分的积。由正态分布函数的 Lipschitz 界，右侧在 $u$ 上积分至多
$$
 B_{kl}=\Phi\left(\frac{w^2 z_{k-1}-z_l}{\sqrt{1-w^4}}\right)
 +\frac{\phi(0)w^2(M_{k-1}-z_{k-1})}{\sqrt{1-w^4}} .
$$
所以第一项对 (1) 中额外部分的总贡献至多
$$
 V_d=R\left[A_b+\sum_{k=b+1}^K(A_k-A_{k-1})
 \min\left(1,d\sum_{l=k}^K c_l B_{kl}\right)\right]. \tag{3}
$$
对于整段 $0<q\le Q$，可将 (3) 在 $Q$ 处计算。确实各相邻分位差随 $q$ 非降，而 $\Phi$ 的积分上界在应用 Lipschitz 一步之前就逐点随 $q$ 非降。后一结论由 $m(z)=\Phi(-z)/\phi(z)$ 递减及 $d z_l/d\log q=-m(z_l)$ 得到。

## 5　同时限制多个同伴的条件概率

**秩引理。** 固定 $l,x$，令 $c=K-l+1$，则
$$
 \sum_{j\in J}\Phi(A_j)P_{jl}(x)\le c . \tag{4}
$$

写 $\eta_{jk}=\mathrm{corr}(\xi_j,\xi_k)$。对每个 $j$，把给定 $\xi_j=a_j$ 后的条件事件表示为
$$
 B_j=\left\{\#\{k\in J\setminus\{j\}:\ 
 \xi_k-\eta_{jk}\xi_j\le a_k-\eta_{jk}a_j\}\ge |J|-c\right\}.
$$
该事件与 $\xi_j$ 独立，概率为 $P_{jl}(x)$。在 $B_j\cap\{\xi_j\ge a_j\}$ 上，计入的每个 $k$ 满足
$$
 \xi_k-a_k\le\eta_{jk}(\xi_j-a_j)\le\xi_j-a_j.
$$
正定性保证所有 $\xi_k-a_k$ 几乎处处互不相等。因此 $\xi_j-a_j$ 必在 $|J|$ 个数的最大 $c$ 项内。每个样本至多有 $c$ 个这样的 $j$，取期望便得 (4)。

记 $s=-x$，$z=z_l$，对 $-1<r\le w^2$ 定义
$$
 A(r)=\frac{z-rs}{\sqrt{1-r^2}},\qquad
 C(r)=\frac{w^2-r}{1-w^2},\qquad C_0(r)=(-r)_+.
$$
对 $C$ 定义
$$
 L=\sup_r\frac{C(r)\phi(A(r)_+)}{\sqrt{1-r^2}},\qquad
 U=\sup_r\frac{C(r)\phi(A(r))}{\sqrt{1-r^2}\Phi(A(r))},
$$
用 $C_0$ 替换 $C$ 得 $L_0,U_0$。显然 $U\ge U_0$。在 (2) 第二项内对每个固定 $l$，各 $j$ 的合计至多
$$
 H_{dl}(s,z)=
 \min\{dL+(n-1-d)L_0,\ \min(c,d)U+(c-d)_+U_0\}. \tag{5}
$$
第一项直接用 $P_{jl}\le1$，第二项用 (4)。事实上每个同伴的权重 $\Phi(A_j)P_{jl}$ 至多为 1，且合计至多 $c$，故取系数 $U$ 的那部分权重至多为 $\min(c,d)$，其余取系数 $U_0$。

## 6　单积分及连续参数的严格计算

固定 $l$ 时，在 (1) 中把 $k=2,\dots,l$ 的积分区间拼起来得到 $[x_1(u),x_l(u)]$。令 $t=\Phi(x)/h$，$s(t)=-\Phi^{-1}(th)$。交换积分后，$u$ 的区间是 $[t/l,\min(1,t)]$，而 $dx=m(s(t))\,dt/t$。所以 (2) 第二项合计至多
$$
 W_d=\sum_{l=2}^K\int_0^l
 [\min(1,t)-t/l]\frac{m(s(t))}{t}H_{dl}(s(t),z_l)\,dt. \tag{6}
$$
在 $0<q\le Q$ 上可在 $Q$ 处计算。因为 $s(t)\ge z_l$，$m(s(t))$ 随 $q$ 非降，$A(r)$ 随 $q$ 非增。$\phi(A_+)$ 和 $\phi(A)/\Phi(A)$ 都随 $A$ 非增，后者由 $\Phi(A)/\phi(A)=\int_0^\infty e^{Ay-y^2/2}\,dy$ 可知。

[核验程序](ranked.py)使用 96 位 Arb 球算术，对每个 $l$ 在 $[0,1]$ 取结点 $(j/40)^2$，在 $[1,l]$ 等分 40 段。令 $J(t)=\phi(s(t))/h-t s(t)$，$J(0)=0$。由于 $J'(t)=m(s(t))$，每一格 $[t_0,t_1]$ 内 (6) 在 $H_{dl}$ 之前的因子积分恰为
$$
 \begin{cases}
 (1-1/l)(J(t_1)-J(t_0)),&t_1\le1,\\
 s(t_0)-s(t_1)-(J(t_1)-J(t_0))/l,&t_0\ge1.
 \end{cases}
$$
程序逐格核验正性及各格总质量与 $D_l$ 的相容性。

计算 (5) 时，分别将相关区间 $[-1,0]$ 与 $[0,w^2]$ 等分 512 格和 256 格。在每个相关格 $[\alpha,\gamma]$ 中，$C$ 和 $C_0$ 取左端点，其余密度部分均取右端点。具体理由如下。

* 对负半轴用 $s(t_1)$，对正半轴用 $s(t_0)$，使 $A(r)$ 尽量小。若 $t_0=0$，正半轴的 $L$ 直接用 $\phi(0)w^2/[(1-w^2)\sqrt{1-w^4}]$，该格只用 (5) 第一项。
* $A(r)$ 关于 $r$ 的导数为 $(rz-s)/(1-r^2)^{3/2}\le0$。正半轴上的 $1/\sqrt{1-r^2}$ 也非降。负半轴上，$z_K(Q)>\sqrt2-1$ 已逐行核验，故由[投影证明第 3 节](projected.md)，$\phi(A(r))/\sqrt{1-r^2}$ 非降。再乘上非降的 $1/\Phi(A(r))$ 仍非降。这也控制了贴近 $-1$ 的开端点。

由 (1) 至 (6)，共有的上界为
$$
 \boxed{\displaystyle\frac{\mathrm{FDR}}{q}
 \le \frac nK\left[1+\max_{0\le d<n}(V_d+W_d)\right].}
$$
对奇异相关矩阵，将每个方向改成 $\sqrt{1-\varepsilon}\,v_j+\sqrt\varepsilon\,e_j$，其中 $e_j$ 是与原有空间正交的一组标准正交方向。所得相关矩阵正定。真零与备择组合的协方差乘 $1-\varepsilon$，组合标准差至少为原来的 $\sqrt{1-\varepsilon}$ 倍，故同一 $w$ 仍然有效。原来为零向量的组合与真零的协方差仍为零。每个原潜变量在有限个门槛边界上概率为零，故令 $\varepsilon\downarrow0$，由有界收敛得到相同上界。

## 7　复算与形式化范围

从本目录运行 py -3.11 -B ranked.py，需要 python-flint 和断言。[记录](ranked.txt)的前三列依次为 $1000Q,n,1000w$，接着按 $d=0,\dots,n-1$ 给出 $V_d+W_d$ 的上界，末列是 $K-n-n\max_d(V_d+W_d)$ 的严格正余量。共核验 21 行。

[Occupancy.lean](Occupancy.lean) 只导入 Init。将 $\xi_j-a_j$ 的大小次序编码成自然数，把同时满足 $B_j$ 和 $\xi_j\ge a_j$ 的指标标为真，式 (4) 取期望前的有限计数即为 occupancy 定理。prices 验证给定计数上界后的非负整数加权式，可按清分母用于有理数。[Lean 4.36.0 日志](occupancy.txt)中四条定理只依赖 propext 和 Quot.sound。条件高斯表示、导数和区间积分仍由数学证明与计算机辅助核验给出。本篇未覆盖所有六维相关矩阵和全部水平，尚未经外部同行评议。
