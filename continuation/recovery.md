# 秩恢复与任意相关下的有限维误差

**未发布研究稿，待独立数学核查。** 本章把一个高斯坐标固定在它刚刚入选的位置，估计继续移动后，其他入选项中有多少能在稍低的秩上重新通过。允许任意相关、任意正权，单侧和双侧可以混用。下面的误差依赖权重的熵，并非对全部维数给出同一个数。

## 1　上界

设 $X_i$ 联合高斯，每项边缘为标准正态。用 $Q=1-\Phi$。单侧的方向可事先取反。对每项固定选 $P_i=Q(X_i)$ 或 $P_i=2Q(|X_i|)$，相应地取 $c_i=1$ 或 2。正权 $w_i$ 之和为 1，$w(S)=\sum_{i\in S}w_i$。拒绝事件 $\mathcal R$ 指某个非空 $S$ 满足 $P_j\le q w(S)$ 对所有 $j\in S$ 成立。

令 $0<q\le1/20$，$\phi$ 为标准正态密度，$\lambda=\phi/Q$，并置
$$
 z_i=Q^{-1}(qw_i/c_i),\quad
 \Lambda_i=z_i\lambda(z_i),\quad B_i=\log(1/w_i),\qquad
 H=\sum_i w_i B_i,\quad L=\log(1/q).
$$
定义二元熵 $h_2(d)=-d\log d-(1-d)\log(1-d)$，端点用连续值。取 $d=2e^2q<1$。则
$$
 \boxed{\quad
 \frac{\Pr(\mathcal R)}q\le 1+\sum_i w_i
       \min\{B_i,\ dB_i+\Lambda_i h_2(d)\}
 \le 1+dH+(2L+2H+1)h_2(d).\quad} \tag{1}
$$
第二个不等号用 $\lambda(z)\le z+1/z$ 和 $2Q(z)\le e^{-z^2/2}$。后者由 $\lambda(z)\ge z$ 积分得到。若全是双侧，$d$ 可减为 $e^2q$。

对等权的 $K$ 个检验，$H=\log K$。特别地，在 $K\le q^{-C}$、$C$ 为任意固定正常数时，**任意相关矩阵**下都有
$$
 \Pr(\mathcal R)\le q+O_C(q^2 L^2). \tag{2}
$$
对单侧取上确界，独立时可达到 $q$，所以 (2) 同时给出 $s_K(q)-q$ 的上界。对 $K$ 比幂函数更大时也可直接代入 (1)。本章不要求最大化矩阵有精确重复结构。若知道有重复，可以把完全相同的检验合成一个权重，再用较小的熵。

[Meng 的定理 1](https://hexagonmath.org/pdf/2612.02723v1#page=1)给出不依赖维数或权重的 $q+O(q^{3/2}\sqrt L)$。当 $H=o(1/\sqrt{qL})$ 时，(1) 的余项为 $o(q^{3/2}\sqrt L)$。两个界适用的增长范围不同。若要求精确到 $q^2$ 的系数，见[较慢增长](moving.md)、[小幂次](power.md)和[代表间非正相关](saturation.md)。在固定的 5% 上，(1) 的常数较大，不能据此把[有限维分离](through70/incidence.md)自动推广到所有维数。

## 2　一个坐标的条件积分

最大可行集合由所有可行集合的并给出，记其质量为 $R$，空集时为 0。并集可行是因为门槛随质量增加。在非空时它含有全部 $P_i\le qR$ 的下标。因此
$$
 \mathbf1_{\mathcal R}=\sum_i w_i\,\frac{\mathbf1_{\{P_i\le qR\}}}{R},
$$
其中 $0/0$ 读为 0。取固定 $i$，双侧时先固定它的符号。以选定方向写该坐标为 $X$，条件于其正交补上的所有高斯回归残差。此时 $P_i=c_i Q(X)$ 仍均匀于 $[0,1]$。单侧时 $X$ 为标准正态，双侧时 $X$ 为半正态。对 $P_i=qu$，用 $R(u)$ 表示其余各项随这一次回归取值后重新算出的最大质量。记
$$
 F_i=\int_0^1 \frac{\mathbf1_{\{u\le R(u)\}}}{R(u)}\,du,
 \qquad \Pr(\mathcal R)=q\sum_i w_i\,\mathbb EF_i .
$$
每当指标为 1，总有 $R(u)\ge\max(u,w_i)$，故 $F_i\le1+B_i$。

令 $v$ 为可以使 $i$ 入选的**最大** $u$。由单项集合可知 $v\ge w_i$。在 $[w_i,1]$ 上，各候选集合的条件均为闭条件，最大值存在。令 $S$ 为此时的最大集合，$s=w(S)\ge v$，$x_0=Q^{-1}(qv/c_i)\le z_i$。对每个 $j\in S$ 取一个通过的方向，双侧则取此时的符号。记定向后的坐标为 $X_j'=\rho_j X+\epsilon_j$，门槛为
$$
 t_j=Q^{-1}(qs/c_j)>1 .
$$
称 $\rho_j<1/(z_i\lambda(t_j))$ 的成员为弱项，其总质量除以 $s$ 记为 $D$。锚点 $i$ 的斜率为 1，必不弱，所以 $0\le D<1$。

## 3　再往前移动多远能恢复

置 $\ell=-\log(1-D)$，$\Delta=z_i\ell$。对任一非弱项，$X$ 增加 $\Delta$ 至少使该成员升高 $\ell/\lambda(t_j)$。由 $\lambda$ 递增，
$$
 Q^{-1}(q s(1-D)/c_j)-t_j\le\ell/\lambda(t_j).
$$
因此在 $X\ge x_0+\Delta$ 时，非弱项组成可行集合，含有 $i$ 且质量为 $(1-D)s$。即使中间曾经失去大部分入选项，这个结论仍成立。

若 $x_0+\Delta\le z_i$，记 $a=Q(x_0+\Delta)/Q(x_0)$。有
$$
 \ell\le \log(1/a)=\int_{x_0}^{x_0+\Delta}\lambda(t)\,dt\le\Lambda_i\ell .
$$
左侧用 $z_i\lambda(x_0)\ge1$。在 $0<u\le av$ 上用恢复后的质量，在 $av<u\le v$ 上用 $R(u)\ge u$ 或该项为零，得到
$$
 F_i\le \frac{av}{(1-D)s}+\log(1/a)\le 1+\Lambda_i\ell .
$$
若 $x_0+\Delta>z_i$，直接有 $F_i\le 1+\log(v/w_i)\le1+\Lambda_i\ell$。合并两种情况，
$$
 F_i-1\le \min\{B_i,-\Lambda_i\log(1-D)\}. \tag{3}
$$

## 4　用同一份残差控制所有候选集合

对每个 $j\ne i$ 把**未随样本选方向**的残差标准化为 $Y_j$。若其方差为零，可另补一个独立标准正态。方差为零的弱项斜率只能是 $-1$，在 $x_0>0$ 时无法通过。也给 $Y_i$ 补一项。给定锚点符号，这些 $Y_j$ 联合高斯，边缘均为标准正态。

若 $j$ 属于上述弱项，则 $\rho_j x_0\le1/\lambda(t_j)$，残差在所选方向至少为 $t_j-1/\lambda(t_j)>0$。除以不大于 1 的标准差只会提高这个下界。仍按原来的单双侧定义 $P_j^*$，把输入从 $X_j$ 换成 $Y_j$。由于 $\lambda$ 递增，
$$
 P_j^*\le c_j Q(t_j-1/\lambda(t_j))\le e q s.
$$
这样就不必固定 $s$ 或枚举不稳定的秩。令
$$
 M=\sup_{0<a\le1}\frac1a\sum_j w_j\mathbf1_{\{P_j^*\le a\}} .
$$
逐样本有 $D\le e q M$。若 $eqs>1$，可直接用 $M\ge1$，这里实际不需这种情形。

由 [Wei 的高斯 Simes 上界](https://arxiv.org/pdf/2611.40273v1#page=4)，全双侧时 $\Pr(M\ge u)\le e/u$，允许混合单双侧时可用 $2e/u$。有理权由重复坐标实现，实权从有理权取极限即可。具体而言，$M$ 只需在各个 $P_j^*$ 处取最大，对权重连续，先对 $M>u$ 取极限再让门槛从下方趋于 $u$。单侧转双侧的因子 2 来自 $2Q(|Y|)\le 2Q(Y)$。所以 $\Pr(D>t)\le\min(1,d/t)$，并未对选中了哪个集合做条件化。

从 (3) 得
$$
 \mathbb E F_i-1\le \int_0^{B_i}\min\left(1,\frac{d}{1-e^{-x/\Lambda_i}}\right)dx
 \le dB_i+\Lambda_i h_2(d).
$$
最后一步从被积函数中减去 $d$，把余项积分上限延到无穷，在 $x=-\Lambda_i\log(1-d)$ 处分段计算。证毕。上述推理可直接用于奇异矩阵，所使用的每个非退化一维边缘都连续。

还可以把第一节引用的无维数限制上界用在残差本身。它给出 $\Pr(M>u)\le u^{-1}+O(u^{-3/2}\sqrt{\log(eu)})$，适用于所有单双侧选择。代入最后一步，令 $y=1-e^{-x/\Lambda_i}$，对 $y\lesssim q$ 用 1，对 $y$ 从常数倍 $q$ 到 $1/2$ 积分时，误差为 $O(\Lambda_i q)$。对更大的 $y$ 可用 $B_i\le\Lambda_i$。因而当 $q\downarrow0$ 时进一步有
$$
 \Pr(\mathcal R)\le q+q^2(eL+O(1))\sum_i w_i\Lambda_i.
$$
这里 $e$ 来自弱项的残差门槛，未证明它是最优常数。[下一章](recovery-mixed.md)将秩恢复用于带任意备择的上界。
