# 六项全零的一个可核验下界

单侧高斯模型中，取六个标准正态变量两两等相关 $r=-68207/500000$。在 $q=1/20$，这一项全零配置满足
$$
 0.05014534687119 < \mathrm{FDR} < 0.05014534687121 .
$$
它因此给出六项全零上确界 $s_6(1/20)>0.05014534687119$。这里没有主张等相关结构在所有矩阵中最优。数值选择经搜索得到，严格不等式的依据仅是固定有理参数时的区间积分和解析尾界。

## 一维化

令 $d=2,3,6$，各代表元复制 $6/d$ 次。只有全部副本组的末秩需要考虑，因为这些重复值中只要有一个满足对应 BH 门槛，它所在组的末秩也满足。因此六项拒绝至少一项的概率等于 $d$ 项 BH 的相应概率。对 $-1/(d-1)<r\le0$，相关阵为 $(1-r)I+r\mathbf 1\mathbf 1^T$，最小特征值 $1+(d-1)r>0$。

记 $\sigma=\sqrt{1-r},\ \beta=\sqrt{-r},\ c=1-d\beta^2/\sigma^2>0$。对每个实数 $t$ 定义复值密度
$$
 g_t(x)=(\sqrt{2\pi}\,\sigma)^{-1}\exp\left(-\frac{(x-i\beta t)^2}{2\sigma^2}\right).
$$
它在 $(-\infty,z]$ 上的积分为 $\Phi((z-i\beta t)/\sigma)$，其中 $\Phi$ 用整函数 $\operatorname{erf}$ 延拓。沿水平直线的原函数在左无穷趋于零，这由垂直线段上的高斯衰减直接得到。全线积分为 1。

对实 $x=(x_1,\dots,x_d)$，
$$
 \int_{\mathbb R}\phi(t)\prod_j g_t(x_j)\,dt =
 \frac{\exp\{-\|x\|^2/(2\sigma^2)-\beta^2(\sum_j x_j)^2/(2c\sigma^4)\}}
 {(2\pi)^{d/2}\sigma^d\sqrt c}.
$$
这是对 $\exp(-ct^2/2+i\beta t\sum_j x_j/\sigma^2)$ 使用高斯 Fourier 公式。右端正是所需的多元高斯密度，可沿 $\mathbf1$ 和其正交补检查。绝对值先对全部 $x$ 积分所得
$$
 \phi(t)\int_{\mathbb R^d}\left|\prod_jg_t(x_j)\right|\,dx
 =(2\pi)^{-1/2}\exp(-ct^2/2),
$$
因此可换序，且无论拒绝区域怎样，截到 $|t|\le L$ 的绝对误差不超过
$\operatorname{erfc}(L\sqrt{c/2})/\sqrt c$。

## 拒绝事件的复测度

记 $F_j(t)=\Phi((\Phi^{-1}(jq/d)-i\beta t)/\sigma)$。设 $A_l$ 为 $d-l$ 个变量在偏移 $l$ 的门槛下均未过线的乘积复测度，即第 $j$ 小值的 $p$ 值都大于 $(l+j)q/d$，$A_d=1$。按最后过线秩 $k$ 分割事件。有且仅有 $k-l$ 个变量的 $p$ 值不超过 $kq/d$，其余变量不得在偏移 $k$ 的门槛上过线。于是
$$
 A_l=1-\sum_{k=l+1}^d\binom{d-l}{k-l}F_k(t)^{k-l} A_k .
$$
该分割只用到了积测度及有限可加性。拒绝概率为
$$
 \sqrt{2/\pi}\operatorname{Re}\int_0^L (1-A_0(t))e^{-t^2/2}\,dt
 + \varepsilon,\qquad
 |\varepsilon|\le\operatorname{erfc}(L\sqrt{c/2})/\sqrt c ,
$$
其中使用了相反 $t$ 的共轭对称性。

## 复算范围

[程序](null_arb.py)以 128 位精度用 python-flint 0.9.0 的 Acb 计算有限积分。回调对积分变量为整函数，所有实根选择都在进入回调前完成。将积分球实部按上式缩放后，加上以解析尾界上端点为半径的误差球。直接运行程序时还会核对三双副本 $r=-0.167$ 与六维 $r=-0.1364$ 的区间。

[基准表生成器](benchmarks.py)在 46 个指定水平调用浮点程序 [equi.py](equi.py) 选择 $d,r$，随后只用有理化参数进入区间核验。表里 $r=0$ 时独立，$r=-1$ 时用 $d=2$ 的反向代表元 $U,1-U$。后者在 $1/2\le q\le2/3$ 的事件是 $[0,q/2]\cup[1-q,q]\cup[1-q/2,1]$，故概率为 $3q-1$。实际输出以 [benchmarks.json](benchmarks.json) 的 floor14 除以 $10^{14}$ 为准，表中所有这些数都不超过 $s_6(q)$。列表中搜索结果可能随浮点实现轻微变化，固定参数在 [recheck_null.py](recheck_null.py) 中从表读取并直接验证。这里没有给出这些离散水平之间的插值或全球最优性证明。

~~~powershell
$env:PYTHONPATH = "../../.deps"
$env:OPENBLAS_NUM_THREADS = "1"
py -3.11 -B null_arb.py
py -3.11 -B recheck_null.py
~~~

以上是内部计算核验，未做全面文献优先权审查或 Lean 形式化。
