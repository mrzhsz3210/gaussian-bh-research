# 任意维数的紧密聚类充分条件

**定理。** 设 $K\ge3$，有 $1\le n<K$ 个真零。真零 $p$ 值 $U_i$ 边缘均匀，每一对具有潜在相关系数 $\rho_{ij}$ 的高斯 copula。允许奇异相关，备择可以任意依赖真零。设 $0<q_0\le1/2$，$\Phi,\phi$ 为标准正态分布函数和密度。令
$$
 L(q_0)=\frac{q_0}{\phi(\Phi^{-1}(q_0))},\qquad
 \Theta=\max_{i<j}\arccos\rho_{ij}
$$
（不足两项时取 $\Theta=0$）。本节角度直接用弧度，$\log$ 为自然对数。若
$$
 \Theta\le \frac{L(q_0)}{K\sqrt{(\log K)/2}}, \tag{1}
$$
则对于每个 $q_0\le q<1$，BH 的 $\operatorname{FDR}<q\le s_K(q)$。最后一步用全零 $p$ 值全部相同的构造即可。条件 (1) 只限制真零之间的相关性。

下文先证明一条保留各对实际相关系数的准则。由它推出 (1) 的证明完全用解析不等式。末节另用数值给出低维更宽的范围。任意一类真零数都可套用，不要求所有混合配置的参数相同。

## 一、让高秩和低秩分别支付

记 $h=q/K$。对真零 $p$ 值 $u$，令 $r(u)$ 为使 $u\le rh$ 的最小正秩，若不存在取 $K+1$。定义
$$
 g(u)=\mathbf1_{\{u\le q\}}\min(1,n/r(u)),\qquad
 \alpha(u)=\mathbf1_{\{r(u)<n\}}/r(u),
$$
$$
 B=\frac1n\sum_i g(U_i),\qquad A=\sum_i \alpha(U_i).
$$
有逐点比较
$$
 \operatorname{FDP}\le B+(1-B)A
   =B+\frac1n\sum_{i\ne j}\alpha(U_i)(1-g(U_j)). \tag{2}
$$
若最终秩 $R\ge n$，每个被拒真零都给 $B$ 至少贡献 $1/R$。若 $1\le R<n$，每个被拒真零给 $A$ 至少贡献 $1/R$，而 $B+(1-B)A\ge\min(1,A)$。$R=0$ 时左边是零。等式中对角项消失，因为 $\alpha(u)>0$ 蕴含 $g(u)=1$。

令
$$
 d_r=\begin{cases}
 1/[r(r+1)] & 1\le r<n-1,\\
 1/(n-1) & r=n-1,
 \end{cases}
 \qquad
 w_\ell=\begin{cases}
 n/[\ell(\ell+1)]& n\le\ell<K,\\
 n/K&\ell=K .
 \end{cases}
$$
当 $n=1$ 时 $d$ 为空表。相邻差分给出
$$
 \alpha(u)=\sum_{r=1}^{n-1}d_r\mathbf1_{\{u\le rh\}},\qquad
 1-g(u)=\sum_{\ell=n}^K w_\ell\mathbf1_{\{u>\ell h\}}.
$$
记 $D_{r\ell}(q,\rho)=\Pr(U\le rq/K,\ V>\ell q/K)$，其中 $U,V$ 为一对潜在相关 $\rho$ 的真零。由 (2) 和边缘均匀性，
$$
 \frac{\operatorname{FDR}}q
 \le b_{n,K}
 +\frac1n\sum_{i\ne j}\sum_{r<n,\ \ell\ge n}
          d_r w_\ell\,\frac{D_{r\ell}(q,\rho_{ij})}q,\qquad
 b_{n,K}=\frac nK\left(1+\sum_{\ell=n+1}^K\frac1\ell\right). \tag{3}
$$
右边只有二元量。第一项留下的余量满足
$$
 1-b_{n,K}=\frac1K\sum_{\ell=n+1}^K\frac{\ell-n}{\ell}
 \ge\frac1{K(n+1)}. \tag{4}
$$
此处已经处理 $n=1$。以下令 $n\ge2$。

## 二、同一次核验覆盖更高水平

对于固定 $r<\ell$，$D_{r\ell}(q,\rho)/q$ 关于 $q$ 非增。令 $s\in(0,1)$，记 $x=\Phi^{-1}(srq/K)$、$y=\Phi^{-1}(\ell q/K)$。当 $|\rho|<1$ 时，换元 $U=srq/K$ 得
$$
 \frac{D_{r\ell}(q,\rho)}q=\frac rK\int_0^1
 \left[1-\Phi\left(\frac{y-\rho x}{\sqrt{1-\rho^2}}\right)\right]\,ds.
$$
$y-\rho x$ 对 $\log q$ 的导数为 $m(y)-\rho m(x)>0$，因为 $x<y$ 且
$$
 m(t)=\Phi(t)/\phi(t)=\int_0^\infty e^{tu-u^2/2}\,du
$$
严格递增且为正。对每个 $s$ 比较即可，不需要积分号下求导。奇异端点由连续性得到。因此只需在 $q=q_0$ 验证 (3) 右边小于 1。由二元 Plackett 公式，$D_{r\ell}$ 又随 $\rho$ 非增。

## 三、二元尾差的角度界

以下固定 $q=q_0$。令 $\theta=\arccos\rho$，$x=\Phi^{-1}(rq_0/K),y=\Phi^{-1}(\ell q_0/K)$，$d=y-x>0$。从相关为 1 时的零差开始，按角度积分二元 Plackett 公式：
$$
 D_{r\ell}=\frac1{2\pi}\int_0^\theta
 \exp\left(-\frac{(x+y)^2}{4(1+\cos t)}
           -\frac{d^2}{4(1-\cos t)}\right)dt .
$$
因 $1+\cos t\le2$ 且 $1-\cos t\le t^2/2$，有
$$
 D_{r\ell}\le\frac{e^{-(x+y)^2/8}}{2\pi} I(d,\theta),\qquad
 I(d,\theta)=\int_0^\theta e^{-d^2/(2t^2)}dt. \tag{5}
$$
当 $\theta=0$ 时该项为零。对于正角度，有闭式和上界
$$
 I(d,\theta)=
 \theta e^{-d^2/(2\theta^2)}
 -d\sqrt{\frac\pi2}\operatorname{erfc}\left(\frac d{\sqrt2\theta}\right)
 \le\frac{\theta e^{-d^2/(2\theta^2)}}{1+d^2/\theta^2}. \tag{6}
$$
闭式由直接求导核对。上界来自对 $t e^{-d^2/(2t^2)}$ 求导，其导数为 $(1+d^2/t^2)e^{-d^2/(2t^2)}$。

## 四、推出统一维数公式

由 $x<y\le z=\Phi^{-1}(q_0)\le0$，在所需区间上 $\phi(t)\le\phi(z)$。故
$$
 e^{-(x+y)^2/8}\le\sqrt{2\pi}\,\phi(z),\qquad
 d\ge(\ell-r)L(q_0)/K .
$$
写 $u=\sqrt{(\log K)/2}$，$J(v)=e^{-v^2/2}/(1+v^2)$。由 (1)、(5)、(6) 及 $J$ 在非负半轴非增，
$$
 \frac{D_{r\ell}(q_0,\rho_{ij})}{q_0}\le
 \frac{J((\ell-r)u)}{K\sqrt{2\pi}\,u}. \tag{7}
$$
两列权重 $d_r,w_\ell$ 都非负且总和各为 1。考虑 $(n-1)(n+1)d_rw_\ell$ 的总量。角点 $(n-1,n)$ 的权重是 1。角点同行同列的其余位置权重之和是 $n+(n-2)=2(n-1)$，这些位置 $\ell-r\ge2$。剩下的位置总重 $n(n-2)$，且 $\ell-r\ge3$。所以 (3) 第二项乘以 $K(n+1)$ 后，至多为
$$
 \frac{J(u)+2K J(2u)+K^2 J(3u)}{\sqrt{2\pi}\,u}
 =
 \frac{1}{\sqrt{\pi\log K}}
 \left(\frac{K^{-1/4}}{1+(\log K)/2}
 +\frac2{1+2\log K}
 +\frac{K^{-1/4}}{1+9(\log K)/2}\right).
$$
因为 $K\ge3$，$\log K>1$，最后一项整体严格小于
$(2/3+2/3+2/11)/\sqrt{\pi}<1$。结合 (4) 即得所述结论。

## 五、固定维数的数值改进

[核验程序](verify.py)直接把 (6) 的闭式代入 (5)，再代入 (3)。若所有真零对的相关下界为 $\rho_*$，就把每对都换成 $\rho_*$。程序使用 112 位 Arb 球算术，只在严格上界小于 1 时接受。相关下界按万分之一网格选择，网格仅用来寻找方便陈述的充分条件。没有声称这些界最优。脚本同时对六维排序真零箱号和所有可能的秩直接复核 (2)。

在本目录执行以下命令即可复算。

~~~powershell
$env:PYTHONPATH = "../../../.deps"
py -3.11 -B verify.py
~~~

[计算记录](verify.txt)给出 $q_0=1/20$ 时以下统一的真零对相关下限，每一个数均同时适用于对应维数的全部混合配置。

|维数 $K$|4|5|6|7|8|9|10|
|---|---:|---:|---:|---:|---:|---:|---:|
|相关下限|0.9469|0.9741|0.9850|0.9904|0.9934|0.9953|0.9965|

六维时还可以随起始水平选择相关下限。

|$q_0$|0.001|0.01|0.05|0.1|0.2|0.5|
|---|---:|---:|---:|---:|---:|---:|
|相关下限|0.9941|0.9907|0.9850|0.9799|0.9701|0.9270|

例如，六维任何混合配置只要真零相关都至少为 $197/200$，就在整个 $1/20le q<1$ 上有 $operatorname{FDR}<0.999917q$。这一上界只使用真零对的分布，允许备择依赖真零的全部观测值。
