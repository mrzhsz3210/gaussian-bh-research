# 组间非正相关时，维数增加到哪里会饱和

**未发布研究稿，待独立数学审查。** 在全零模型中，允许任意分组，组内完全相同，组间相关任取非正值，矩阵可奇异。记在此限制下的最大拒绝概率为 $s_K^-(q)$。每一固定维数仅有有限个分拆，每个分拆下由紧性和连续性取得最大值。这个模型允许组内有正相关 1。若要求全部原始坐标之间都非正相关，就只能取单点分组。

## 1　任意增长速度下的公式

置 $T=[Q^{-1}(q)]^2$，$B=\log K$。在[半正定修正](scale.md)的定义 (2) 中另加约束 $X_{ij}\ge0$，包含对角，所得上确界记为 $\mathcal A_+(\tau)$。下标加号指矩阵 $X$ 的符号，它对应非正的组间相关。令 $\mathcal L(y)=0$ 对 $0<y\le1$，对 $y\ge1$ 令 $m=\lfloor y\rfloor$，置
$$
 \mathcal L(y)=\frac{(m+1-y)m\log m+(y-m)(m+1)\log(m+1)}y.
$$
当 $q\downarrow0,\ K\to\infty$ 时，**不限制二者的相对速度**，有
$$
 \boxed{\quad
 \frac{4eT}{q^2}\{s_K^-(q)-q\}
 =B+1-\log2+\mathcal A_+(2T/K)
          -\mathcal L\!\left(\frac K{2T^2}\right)+o(1).\quad}
 \tag{1}
$$
两种修正发生在不同量级上。

* 当 $K$ 与 $T$ 同阶时，大约一半的坐标聚成一个大块，另一半怎样分组由 $\mathcal A_+$ 控制。该函数在 $[0,\infty]$ 上连续，$\mathcal A_+(0)=0$，$\mathcal A_+(+\infty)=2\log2$。它与 $\mathcal A$ 有相同的单点方案转折点 $\tau_*$。两者在趋近 0 时的速度见[后文](positive-cost.md)。
* 当 $T\ll K\le2T^2$ 时，(1) 右侧为 $B+1-\log2+o(1)$。若 $K/(2T^2)$ 趋于大于 1 的常数，开始出现因组大小须为整数产生的损失。若 $K/T^2\to\infty$，(1) 右侧简化为 $2\log T+1+o(1)$。即使 $K$ 比水平倒数的任意固定次幂增长得更快，结论也一样。
* [允许任意相关的构造](power.md)在 $\liminf B/T>0$ 时能获得至少常数倍 $q^2$ 的超额，此处只有 $O(q^2\log T/T)$。所以在这一增长区间，若要求组间非正相关，就会错过更大的全零概率。

在 (1) 的精度下，$\mathcal A_+$ 的连续性和转折点只要沿用[半正定修正第 2、5、6 节](scale.md)即可。取主子阵、同乘正比例和重新赋权均保留非负性。上界来自 $\mathcal A_+\le\mathcal A$，单点下界满足非负限制，第 5 节两类型改进方案的 $X_{11}\to\tau>0$，其余元素也非负。

## 2　统一化为有限求和

写 $w_i=n_i/K$，$n_i$ 为组大小，$Y_i=-\log w_i$，$x_{ii}=0,\ x_{ij}=-T\rho_{ij}$ 对 $i\ne j$。令
$$
 g(x)=x e^{1-x},\quad c=4\log2,\quad
 f(d)=e^{-d}(1+e^d)^2 H(1/(1+e^d))
$$
其中 $H$ 是二元熵。$f$ 为偶函数，$1\le f(d)-|d|\le c$，$f(d)-|d|\to1$ 当 $|d|\to\infty$。用 $\mathcal R$ 表示交叉事件。以下等式对所有允许的阵和分组一致成立
$$
 \frac{eT}{q^2}\{\Pr(\mathcal R)-q\}
 = S+o(1),\qquad
 S=\sum_{i<j}w_iw_j f(Y_i-Y_j)g(x_{ij}).
 \tag{2}
$$
代表阵半正定给出 $TI-x\succeq0$。又 $x$ 逐项非负，把任一向量换成分量绝对值即得 $\|x\|_{\rm op}\le T$，特别是
$$
 \sum_j x_{ij}^2\le T^2. \tag{3}
$$

由[一致的双块展开](weighted.md)，只需将 $G_{ij}$ 归一化并相加。先看 $Y_i\le Y_j$ 且 $Y_j>10\log T$ 的对。记 $a_i=qw_i,\ z_i=Q^{-1}(a_i),\ r=-\rho_{ij}$。由[条件积分式 (4)](power.md)中 $D$ 非降，$G_{ij}\ge0$。又由矩形界及二元正态对相关系数的导数公式，
$$
 G_{ij}\le a_i a_j-C_{-r}(a_i,a_j)
 \le r\phi(z_i)\phi(z_j)\le C r a_i a_j (T+Y_j).
$$
在 $z_i,z_j\ge1$ 时，负相关联合密度不超过独立密度。最后一步用 $z_j^2\le T+2Y_j$ 和正态尾比。由 (3) 和 $g(x)\le ex$，无论归一化的 $G$ 还是 $S$，这一段的总贡献都至多为
$$
 CT\left(\sum_{Y_j>10\log T} w_j^2(T+Y_j)^2\right)^{1/2}
 =O(T^{-3}).
$$
确实 $e^{-y}(T+y)^2$ 在所用区间递减。

对剩余各对，[联合极限第 3、4 节](moving.md)展开中所有分位数均在 $[t,t+10\log(T)/t]$ 内，$t=\sqrt T$。用 $10\log T$ 代替该处的 $B$。对 $0\le x_{ij}\le4\log T$，归一为 $eT G_{ij}/(q^2 w_iw_j f)$ 后与 $g(x_{ij})$ 之差为 $O(\log(T)/T)$。更大时，$G_{ij}$ 的非负性和峰后单调性给出同一绝对误差。因 $f\le10\log T+c$，总误差为 $O((\log T)^2/T)$。这就证明了 (2)。

## 3　下界和较慢增长时的上界

先取 $K\le T^2$，此时 $\mathcal L$ 项消失。用 (2)，按[半正定修正第 4 节](scale.md)对 $S$ 的上界论证逐行进行。现在 $x$ 为非负阵，在小块内部保留的主子阵也非负，因此该处式 (5) 可直接改为 $\mathcal A_+$。其余只用 $g\le1$。所需的粗下界 $S\ge B/4-O(1)$ 来自以下构造。

若 $2T/K\to0$，取 $\lfloor K/2\rfloor$ 个独立单点和其余项组成的大块。各单点与大块的相关都是 $-1/T$，因单点数至多 $T^2$，所得阵半正定，直接计算 (2) 得所需下界。若 $2T/K\to\tau_0>0$，允许 $\tau_0=+\infty$，取 $0<\tau'<\tau_0$ 和 $\mathcal A_+(\tau')$ 中任一固定可行方案 $(p_i,n_i,X)$。安排 $N_i=\lfloor Kp_i/(2n_i)\rfloor$ 个大小 $n_i$ 的块，其余合为大块。大块对每个小块的相关取 $-1/T$，不同小块之间取 $-X_{ij}/T$。

消去大块对应的行列后，各类型内部和为零的方向有特征值 $1+X_{ii}/T$。类型内为常数的方向只需检查
$$
 \operatorname{diag}((T+X_{ii})/N_i)-X-\mathbf1\mathbf1^{\mathsf T}/T\succeq0 .
$$
这由 $\operatorname{diag}(\tau' n_i/p_i)-X\succeq0$ 及固定的正对角余量保证。代入 (2)，与[半正定修正第 3 节](scale.md)同样求和，最后取上确界并令 $\tau'\uparrow\tau_0$。

再取 $K\ge T^2$，这时 $\mathcal A_+(2T/K)=o(1)$。令 $R=\lfloor K/2\rfloor$，$N=\min(R,\lfloor T^2\rfloor)$。把 $R$ 项分成 $N$ 个大小尽量相同的块，彼此独立，各自对其余 $K-R$ 项组成的大块取相关 $-1/T$。以组大小加权的小块对数大小均值恰为 $\mathcal L(R/N)$。大块与每个小块的大小比都至少为常数乘 $T^2$，故均可用 $f(d)=|d|+1+o(1)$。因此
$$
 S=\tfrac14\{B+1-\log2-\mathcal L(K/(2T^2))\}+o(1).
 \tag{4}
$$
为核对取整误差，设 $H_m=m(m+1)\log(1+1/m)$。在 $(m,m+1)$ 内有 $y\mathcal L'(y)=H_m/y\le2$，故按对数尺度相对改变 $o(1)$ 只影响 $o(1)$。$R/N$ 与 $\max(1,K/(2T^2))$ 的比趋于 1，且 $\mathcal L(y)-\log y\to0$ 当 $y\to\infty$。式 (4) 的大括号为 $2\log T+O(1)$，权重取整产生的误差也趋零。

## 4　超过 $T^2$ 后的大块和小块

以下证明 $K\ge T^2$ 时匹配 (4) 的上界。设 $A=2\log T$，选最大化 $\Pr(\mathcal R)$ 的阵，由 (2)、(4) 知 $S\ge A/4-O(1)$。对任一行 $i$ 和任一总权 $d$ 的下标集 $J$，由 (3)
$$
 \sum_{j\in J}w_jg(x_{ij})(Y_j-A)_+
 \le e T \left(\sum_{j\in J}w_j^2(Y_j-A)_+^2\right)^{1/2}
 \le 2\sqrt d . \tag{5}
$$
最后一步用 $\max_{u\ge0}u^2 e^{-u}=4/e^2$。因此把 $Y_i$ 截到 $A$，再用 $g\le1$ 和 $f(d)\le |d|+c$，得到
$$
 S\le\int_0^A p(v)(1-p(v))\,dv+O(1),\qquad p(v)=\sum_{Y_i>v}w_i.
$$
从而 $\int_0^A(p(v)-1/2)^2\,dv=O(1)$，单调性给出 $|p(v)-1/2|\le C/\sqrt{\min(v,A-v)}$。

取 $\gamma=2/3$。将 $Y_i\le\gamma A$ 的组称为大块，质量 $b=1/2+\Delta$，$\Delta=O(A^{-1/2})$，其余小块质量 $a=1-b$。小块内部在 $Y_i,Y_j\le10\log T$ 的部分至多为
$$
 C(\log T)\sum_{i,j\ {\rm 小}}w_i w_j x_{ij}
 \le C(\log T) T\sum_{i\ {\rm 小}}w_i^2
 \le C(\log T) T^{1-2\gamma}=o(1).
$$
更小权重已由第 2 节控制，故 $S_{ss}=o(1)$。

大块置 $z_i=\log(b/w_i),\ D(v)=\sum_{i\ {\rm 大},\,z_i>v}w_i$，令 $V=\sum_{\rm 大}w_i z_i=\int_0^{\gamma A}D(v)\,dv$。取 $M=A^{1/4}$，由 $p$ 的估计有 $D(M)=o(1)$。照[半正定修正第 4 节式 (7)](scale.md)的熵不等式，得到
$$
 S_{bb}\le bV-\int_M^{\gamma A}D(v)^2\,dv+o(1). \tag{6}
$$
该不等式只要求 $z_i$ 落在给定积分区间以及超过 $M$ 的总权趋零。

## 5　每个大块至多容纳多少个小块

在大小块配对的总和中可将 $f(Y_j-Y_i)$ 换成 $Y_j-Y_i+1$，误差 $o(1)$。事实上由 $p$ 的估计，除总权 $o(1)$ 外，大块都满足 $Y_i\le A/4$，小块都满足 $Y_j>3A/4$，且 $\lvert f(d)-|d|-1\rvert$ 有界。

记 $y=aK/T^2$，$D_0=B-\mathcal L(y)=A+O(1)$。对每个大块 $i$ 一致有
$$
 \sum_{j\ {\rm 小}} w_jg(x_{ij})(Y_j-Y_i+1)
 \le a(D_0-Y_i+1)+o(1). \tag{7}
$$
当 $y\le1$ 直接用 $Y_j\le B$。当 $y>1$，置 $\eta=A^{-1/3}$，将小块按 $x_{ij}\ge1-\eta$ 与否分为两类，第二类总权记为 $d$。由 (3) 第一类至多有 $T^2/(1-\eta)^2$ 个。

令 $m=\lfloor y\rfloor$。通过相邻两点 $(m,m\log m)$ 与 $(m+1,(m+1)\log(m+1))$ 的直线在每个正整数 $n$ 上都不高于 $n\log n$，即
$$
 n\log n\ge(\mathcal L(y)+H_m/y)n-H_m.
$$
在第一类用 $g\le1,\ Y_j=B-\log n_j$，代入该式及个数上界，得
$$
 (a-d)(D_0-Y_i+1-H_m/y)+\frac{aH_m}{y(1-\eta)^2}.
$$
对第二类，$g(x_{ij})\le1-c_0\eta^2$，其中 $c_0>0$ 为常数。由 (5) 得这部分至多为
$$
 d(1-c_0\eta^2)(A-Y_i+1)+2\sqrt d .
$$
因 $A-Y_i\ge A/3$，两式之和减去 (7) 右侧主项至多为
$$
 C\eta+Cd-c_0\eta^2 Ad/3+2\sqrt d
 \le O(\eta+1/(\eta^2 A))=o(1).
$$
这就证明了 (7)。尤其，即使把极小权重散布到远多于 $T^2$ 个组上，也不能抵消偏离最佳相关的损失。

乘大块权重并求和，得到
$$
 S_{bs}\le ab(D_0+1+\log b)-aV+o(1).
$$
合并各部分，并用 $\mathcal L$ 关于 $\log y$ 的斜率有界，把 $D_0$ 中的 $a$ 改为 $1/2$。除 (4) 的主项外，上界余下
$$
 -\Delta^2 A+2\Delta V-\int_M^{\gamma A}D(v)^2\,dv+o(1).
$$
$[0,M]$ 对线性项的贡献为 $o(1)$，其余用 $2\Delta D-D^2\le\Delta^2$ 即证 (1)。该公式给出的是趋近零水平时的加性精度，无法据此判断某个固定维数在 5% 水平的严格分离。
