# 高斯全零 Simes 概率的小水平首项，维数任意

这是对[有限网格记录论证](../general/records.md)的一种改进。关键是按越界时的局部正相关强度选择用于换测度的坐标。正相关过于分散时，越界对高斯样本的欧氏扰动很稳定，可以用高斯等周不等式排除。其余情形下，锚点上升所造成的正向增长会限制所有有效记录的时间跨度。只需对整个残差向量作一次 Simes 最大值估计，无须按相关系数强弱分组。

## 1. 结论与输入

令 $G$ 为有限维标准高斯向量，对每个 $i=1,\ldots,K$ 指定单位向量 $a_i$，$X_i=\langle a_i,G\rangle$。单侧 $P_i=\bar\Phi(X_i)$，双侧 $P_i=2\bar\Phi(|X_i|)$，每个坐标可独立指定单双侧类型及单侧方向。该表示包括任意奇异相关矩阵。令
$$
S=\min_{1\le k\le K} K P_{(k)}/k .
$$
对 $q\downarrow0$，有绝对常数隐含的上界
$$
\boxed{\quad \Pr(S\le q)\le q\left[1+O\left((q\log^2(1/q))^{1/3}\right)\right],\qquad K\text{ 任意}.\quad}\tag{1}
$$
独立全零给出下界 $q$。特别地，对所有维数和相关矩阵的上确界，其小水平首项系数为 1。本文不主张有限正水平上精确的 Simes 不等式。

用两个已有结果。

1. [Wei 2026，推论 2.2](https://arxiv.org/abs/2611.40273v1) 对任意联合标准高斯向量的双侧 Simes 值给出 $\Pr(S\le u)\le eu$。所需只是一个与维数无关的有限常数。
2. 高斯等周不等式的内缩形式。对标准高斯测度 $\gamma$，若每个 $x\in B$ 的半径 $r$ 开球均包含于 $E$，则 $\gamma(B)\le\Phi(\Phi^{-1}(\gamma(E))-r)$。这由 $B$ 的 $r$ 邻域包含于 $E$ 直接得到。

## 2. 未饱和平滑计数

置 $L=\log(1/q)$，$\delta=(qL^2)^{1/3}$，$\kappa=1/\delta$。以下只讨论充分小的 $q$，使 $\delta\le1/8$。对实数 $s$ 定义
$$
f(s)=\begin{cases}e^{\delta s},&s\ge0,\\ e^{\kappa s},&s<0,\end{cases}
\quad
f_0(s)=\begin{cases}e^{s/2},&s\ge0,\\ e^{2s},&s<0.\end{cases}
$$
有 $f_0\ge f$，$\log f_0$ 斜率处处至少 $1/2$（拐点按两侧），而
$$
c_f=\int_0^\infty f(-\log v)\,dv=\frac1{1-\delta}+\frac1{\kappa-1}=1+O(\delta),
\qquad c_{f_0}=3.
$$

把每个双侧检验展开成两个方向。用 $r$ 标记所有方向，单位向量 $v_r$ 为相应的 $a_i$ 或 $-a_i$，单侧 $c_r=1$，双侧两个方向均取 $c_r=2$。写 $x_r=\langle v_r,G\rangle$，$p_r=c_r\bar\Phi(x_r)$。双侧的一个方向可有 $p_r>1$，仍按这个值计算。设
$$
D(t)=\frac1{Kt}\sum_r f(\log(t/p_r)),\qquad
R=\sup_{t>0}\frac{\#\{r:p_r\le t\}}{Kt}.
$$
若 $t<1/2$，每项至多贡献一个方向，且任一通过方向的普通双侧值不超过 $2t$。若 $t\ge1/2$，比值至多为 4。因此由 Wei 的界，$\Pr(R>u)\le C/u$。以下 $C$ 表示可变的绝对常数。

对任意非负递增函数 $g$，只要 $c_g=\int_0^\infty g(-\log v)dv<\infty$，按水平集积分有
$$
\sup_{t>0}\frac1{Kt}\sum_r g(\log(t/p_r))\le c_g R.\tag{2}
$$
同一确定性不等式适用于后面的残差序列。

取 $t_j=q e^{-j\delta}$，$0\le j\le J=\lceil(\log K)/\delta\rceil$，$z_j=\bar\Phi^{-1}(t_j)$，$a=e^{-2\delta}/q$，$b=e^{-\delta}/q$。若 $S\le q$，在某个网格点 $D(t_j)\ge b$，因为任何硬计数越界的阈值可向上移至比值至多 $e^\delta$ 的网格点，且 $f(s)\ge1$ 对 $s\ge0$。对 $u\in[a,b]$，令 $E_j(u)$ 为从 $j=0$ 开始首次 $D(t_j)\ge u$ 恰在 $j$。

## 3. 有效方向的权重几乎等于整个越界高度

先固定一个网格点，略去下标，写 $t=t_j$，$z=z_j$，$A=Kta$，$s_r=\log(t/p_r)$，$w_r=f(s_r)$。称 $-z^2/4\le s_r\le z^2$ 的方向属于中段集合 $I$。对其中每一项有
$$
z/2\le x_r\le 2z.\tag{3}
$$
确实，$\lambda(x)=\phi(x)/\bar\Phi(x)$ 满足 $\lambda(x)\ge x$，故 $\bar\Phi(z/2)/\bar\Phi(z)\ge e^{3z^2/8}$，$\bar\Phi(2z)/\bar\Phi(z)\le e^{-3z^2/2}$。另有 $1\le c_r\le2$。这些估计对所有 $z\ge z_0$ 一致。由正态 Mills 界，充分小的 $q$ 下 $z_0^2\ge(3/2)L$。

**两端截断。** 所有低端 $s_r<-z^2/4$ 的总权重不超过 $2K e^{-\kappa z^2/4}\le\delta A$。最后一步可用 $1/\bar\Phi(z)\le C(z+1)e^{z^2/2}$ 和 $z\ge z_0$。对高端 $s_r>z^2$，有
$$
w_r\le e^{-(3/4-\delta)z_0^2} e^{3s_r/4}.
$$
在 (2) 中用 $g(s)=e^{3s/4}\mathbf1_{s\ge0}$，其积分为 4，故任一网格点高端总权重超过 $\delta A$ 的概率至多为
$$
C e^{-(3/4-\delta)z_0^2}/(\delta a)
\le C q^{1+15/16}/\delta=O(q\delta).
$$
该估计直接使用单个 $R$，不对网格点作并集估计。

**正关联门槛。** 对 $r\in I$ 定义
$$
H_r=\sum_{k\in I}\langle v_r,v_k\rangle_+ w_k.
$$
若 $H_r\ge qA/z^2$，称方向 $r$ 有效，否则称为弱方向。设某个网格点的弱方向总权重 $B\ge\delta A$。对其任意子集 $T$，有
$$
\left\|\sum_{r\in T}w_r v_r\right\|^2
\le\sum_{r\in T}w_r H_r\le qAB/z^2.\tag{4}
$$
对任意扰动 $y$ 满足 $\|y\|<r_*=\sqrt{\delta/q}/4$，令 $T$ 是其中投影下降超过 $1/z$ 的弱方向。由 (4)
$$
\sum_{r\in T}w_r\le z\|y\|\left\|\sum_{r\in T}w_r v_r\right\|\le B/4.
$$
其余弱方向的投影原先在 $[z/2,2z]$，下降至多 $1/z$。由于 $\lambda$ 递增且 $\lambda(2z)\le2z+1/(2z)$，这些方向的 $p_r$ 增加至多 $e^3$ 倍。在扰动后的点把阈值放宽成 $e^3t$，各自的分数至少为原来的 $w_r$。由 (2)，该点必有 $R\ge 3\delta a/(4 e^3 c_f)$。

因此，存在任一网格点弱权重过大的事件整体落在 $\{R\ge 3\delta a/(4e^3c_f)\}$ 的半径 $r_*$ 内缩中。后一个集合的概率至多 $Cq/\delta<1/2$，由高斯等周不等式，前者概率至多 $\Phi(-r_*)\le e^{-\delta/(32q)}=O(q\delta)$。

综上，存在单个概率为 $O(q\delta)$ 的例外事件 $\mathcal B$，在其外部每个 $E_j(u)$ 满足
$$
\sum_{r\text{ 在 }j\text{ 有效}} w_r\ge (1-3\delta)Kt_j a.\tag{5}
$$
这一步在换测度前进行，故不需要在各条件分布中重复控制例外概率。

## 4. 条件耦合和首达高度的总长度

固定 $u\in[a,b]$，由 (5) 可得
$$
(1-3\delta)a\{\Pr(S\le q)-\Pr(\mathcal B)\}
\le\frac1K\sum_r\sum_j\mathbb E
\left[\frac{f(\log(t_j/p_r))}{t_j}\mathbf1_{E_j(u)}
\mathbf1_{r\text{ 在 }j\text{ 有效}}\right].\tag{6}
$$
对每个锚点方向 $r$ 单独耦合。因 $p_r$ 在 $(0,c_r)$ 的密度为 $1/c_r$，变元替换 $p_r=t_j v$，故右侧每个期望等于
$$
\frac1{c_r}\int_0^\infty f(-\log v)
\Pr\big(E_j(u),\ r\text{ 有效}\mid x_r=\xi_j\big)\,dv,
\quad \xi_j=\bar\Phi^{-1}(t_jv/c_r).
$$
当 $t_jv\ge c_r$ 时被积概率记作 0。对于每个固定 $r,v$，以一组共用的高斯回归残差生成所有条件样本
$$
x_k(\xi)=\rho_k\xi+\epsilon_k,\qquad \rho_k=\langle v_k,v_r\rangle .
$$
残差向量独立于锚点，允许退化。$D_l(\xi)$ 表示这套样本在阈值 $t_l$ 的分数。分成 $D_l^+$ 与 $D_l^-$，分别取 $\rho_k\ge0$ 和 $\rho_k<0$ 的方向。前者对 $\xi$ 非减，后者非增。

固定残差后，令 $I_j$ 为 $[a,b]$ 内在第 $j$ 套样本上满足 $E_j(u)$ 且 $r$ 有效的高度。若锚点未定义或无效，令 $I_j$ 为空。只保留长度为正者，依次为 $j_1<\dots<j_m$。记 $T(x)=\min(b,\max(a,x))$。若 $l,j$ 是相邻保留指标，$|I_j|\le T(D_j(\xi_j))-T(D_l(\xi_j))$，首项长度至多 $T(D_{j_1}(\xi_{j_1}))-a$。求和望远镜，并用 $D_l^+$ 非减可得
$$
\sum_j |I_j|\le b-a+\sum_{l\to j}
\left[\min(b,D_l^-(\xi_l))-\min(b,D_l^-(\xi_j))\right].\tag{7}
$$
这里用了对 $0\le P\le Q$、$x\ge y\ge0$ 有 $T(P+x)-T(Q+y)\le\min(b,x)-\min(b,y)$。当 $m=0,1$ 直接使用 $b-a$ 即可。

## 5. 正向增长给出有界的对数跨度

若 $m\ge2$，取 $l=j_1$，$j=j_m$。由 $r$ 在 $l$ 有效，$\xi_l\ge z_l/2$。在第 $l$ 套样本的中段，所有 $\rho_k>0$ 的方向均有 $x_k(\xi_l)\ge z_l/2$，其分数及 $\lambda(x_k(\xi))$ 往后都非减。由 $\log f$ 斜率至少 $\delta$，
$$
\frac{d}{d\xi}D_l^+(\xi)\ge
\frac{\delta z_l}{2Kt_l}H_r\ge\frac{\delta q a}{2z_l},
\qquad \xi\ge\xi_l
$$
几乎处处成立。因为第 $j$ 个高度区间非空，其首达条件要求 $D_l(\xi_j)<b$。故
$$
\frac{\xi_{j_m}}{\xi_{j_1}}\le 1+\frac{4b}{\delta q a},
\qquad
\sum_{l\to j}\log(\xi_j/\xi_l)=O(L).\tag{8}
$$

## 6. 一次残差最大值估计控制所有反向漂移

每个原坐标至多有一个反向尾部。对它对应的残差取 $Y_k=\epsilon_k/\sqrt{1-\rho_k^2}$，若为退化或无反向方向则补入任意标准正态，保持联合高斯。令 $p_k^*=\bar\Phi(|Y_k|)$ 和
$$
M=\sup_{t>0}\frac{\#\{k:p_k^*\le t\}}{Kt}.
$$
Wei 的界给出 $\Pr(M>u)\le 2e/u$。对所有 $l$ 及 $\xi>0$，写 $x=x_k(\xi)=-d\xi+\epsilon_k$、$d=-\rho_k>0$。因 $|Y_k|\ge x+d\xi$，$\lambda$ 递增，
$$
s^*=\log(t_l/p_k^*)\ge s+d\xi\lambda(x),\qquad
s=\log(t_l/(c_k\bar\Phi(x))).
$$
故 $f_0(s^*)\ge f(s)\exp(d\xi\lambda(x)/2)$。记 $D=D_l^-(\xi)$，由 (2) 及 $c_{f_0}=3$，用权重 $f(s)/(Kt_lD)$ 作 Jensen 估计，得到
$$
-D'\le\frac{\kappa}{Kt_l}\sum_{k:\rho_k<0} f(s)d\lambda(x)
\le\frac{2\kappa D}{\xi}\log(3M/D).\tag{9}
$$
没有反向方向时右侧按 0 处理。各和由有限个局部绝对连续函数组成。$D\le3M$，而 $\min(b,D)$ 的导数只在 $D\le b$ 时需要估计。令
$$
J(y)=\min(y,b)+b\log_+(y/b).
$$
对 $0<D\le\min(b,y)$ 有 $D\log(y/D)\le J(y)$。由尾积分 $\mathbb E J(3M)=O(1+\log b)$。将 (9) 在 (7) 的各相邻区间上积分，再用 (8)，可得
$$
\mathbb E\sum_j |I_j|\le b-a+C\kappa L^2.\tag{10}
$$
此处从始至终使用同一个残差向量的 $M$。上界与锚点方向、$v$、维数及相关矩阵无关。

## 7. 合并

将 (6) 对 $u\in[a,b]$ 积分，代入 (10)。由 $\sum_r1/c_r=K$，得到
$$
\Pr(S\le q)\le O(q\delta)+
\frac{c_f}{(1-3\delta)a}\left(1+\frac{C\kappa L^2}{b-a}\right).
$$
因为 $1/a=q e^{2\delta}$、$b-a\asymp\delta/q$、$\kappa=1/\delta$，括号内的误差为 $O(qL^2/\delta^2)=O(\delta)$，即得 (1)。

这一论证以 Wei 的维数一致粗界和高斯等周不等式为外部输入，并以[原有记录耦合](../general/records.md)为起点。结论是小水平渐近上界，尚未经外部同行评议。

## 8. 一组可直接代入的常数

对 $0<q\le1/2$、任意 $K$、任意相关矩阵和侧别，式 (1) 中可以取
$$
\boxed{\quad \Pr(S\le q)\le q\{1+250(q\log^2(1/q))^{1/3}\}.\quad}\tag{11}
$$
这组常数以易核查为主。以下不用数值优化。记 $L=\log(1/q)$，$\delta=(qL^2)^{1/3}$，先取 $L\ge12$。可用 $2.7<e<2.72$，由此 $8e^{5/4}<28$。

**中央区间。** 有 $\delta\le1/8$ 和 $z_0^2\ge3L/2$。前者由 $L^2e^{-L}$ 递减和 $144e^{-12}<1/512$。对后者，令 $x=\sqrt{3L/2}$，用
$$
\bar\Phi(x)\ge e^{-x^2/2}/[\sqrt{2\pi}(x+1/x)].
$$
在 $L=12$ 有 $e^{L/4}>\sqrt{2\pi}(x+1/x)$，且右侧的对数导数至多 $1/(2L)<1/4$。所以 $\bar\Phi(x)\ge q$。于是所有 $z\ge z_0$ 均大于 4。低端总权重除以 $Kt$ 至多为
$$
2\sqrt{2\pi}(z+1/z)e^{-(\kappa/4-1/2)z^2}<1<\delta a.
$$
高端使用 $\Pr(R\ge u)\le2e/u$，这对 $u\le2e$ 平凡，对 $u>2e$ 由第 2 节的两倍比较和 Wei 的界得到。因此高端例外概率至多为
$$
\frac{8e\,e^{2\delta} q^{1+15/16}}{\delta}\le
q\delta\cdot\frac{28 e^{-13L/48}}{L^{4/3}}\le q\delta.
$$

**弱方向。** 由于 $c_f=(1+\delta)/(1-\delta)\le9/7$，等周比较所用的外部事件概率至多为
$$
\frac{8e^4 c_f e^{2\delta}}3\frac q\delta
\le\frac{8e^4}3\frac97\frac43e^{-8}<\frac12 .
$$
又 $\delta/(32q)\ge e^{2L/3}/32\ge4L/3$，后一个不等式在 $L=12$ 成立且此后左边增长更快。因此弱方向例外概率至多 $e^{-4L/3}\le q\delta$。合计 $\Pr(\mathcal B)\le2q\delta$。

**对数跨度与残差。** 因 $\delta\ge q^{1/3}$ 和 $b/a=e^\delta$，(8) 右侧的对数至多 $\log 6+4L/3\le2L$。由 $\Pr(3M>y)\le6e/y$ 和 $b>6e$ 得
$$
\mathbb E J(3M)\le6e\{2+\log(b/(6e))\}\le6eL .
$$
因此 (10) 的附加项至多 $2\kappa\cdot2L\cdot6eL=24e\kappa L^2$。除以 $b-a\ge e^{-1/4}\delta/q$ 后，至多为 $24e^{5/4}\delta<84\delta$。

**合并。** 函数 $(1+\delta)e^{2\delta}/[(1-\delta)(1-3\delta)]$ 在 $[0,1/8]$ 上凸，可由非负幂级数看出。两端的值分别为 1 和至多 $(9/7)(4/3)(8/5)=96/35<1+14/8$，所以全段上界为 $1+14\delta$。式 (6) 积分后给出
$$
\frac{\Pr(S\le q)}q
\le2\delta+(1+14\delta)(1+84\delta)
\le1+247\delta.
$$
最后若 $\log 2\le L\le12$，函数 $L^2e^{-L}$ 在两端之一取最小值，故 $\delta>1/20$。此时对原始混合侧别使用 Wei 的 $2e$ 比较即可得到 (11)。

例如，直接将 (11) 与[八维复制构造](../general/highdim.md)第 6 节比较，$0<q\le10^{-15}$ 时 $250\delta<0.0266$，而 $(8/15)((1-q)^7\cdot21/20-1)>0.0266$，故全部 $K\ge8$ 同时有 $f_K(q)>s_K(q)$。这里 $q\log^2(1/q)$ 在所用区间递增，代入右端只需 $\log 10<2.31$。这仅为通用速率界的直接推论。
