# 七维反例的区间与正则性

> Gaussian BH Research · v1.1.0 · 2026-12-14。项目共同参与者为 Zhehan Tan、Di Wu、Xizhi Yang、Jialuo Zhang。生成式 AI 参与了实质推导、编程与审查，仍待独立评阅。见[贡献说明](../CONTRIBUTORS.md)。

**本次审查中的推导，供独立审阅。** 第一部分改用一组新参数，把整合稿的充分上端 $1.10\times10^{-7}$ 扩到 $2.5\times10^{-7}$。第二部分在充分小水平下给出对光滑性和相关矩阵的进一步限制。两个证明互相独立。

另见[续证](seven-extension.md)。本篇的 $2.5\times10^{-7}$ 是统一差距的覆盖上端。续证将严格分离延伸到 $3\times10^{-7}$，使用较小的差距下界。

## 1　一个更大的充分区间

记 $q_0=1/(4\,000\,000)$（即 $2.5\times10^{-7}$），$h=q/7$。目标是对每个 $0<q\le q_0$ 严格超过全零最大值 $s_7(q)$。取

$$ a=2/5,\qquad b=1/8,\qquad T=7/10. $$

令 $Y,H,Z$ 独立标准正态，$X=aY+bH+\sqrt{1-a^2-b^2}Z$，并记 $U=\Phi(X),V=\Phi(Y),W=\Phi(H)$。五个真零为 $U,U,V,V,W$。两个信号分别依赖于自身潜坐标 $-X,-Y$。先令

$$
A(u)=\begin{cases}1&u\le 2h,\\4h&2h<u\le T,\\2h&u>T,\end{cases}
\qquad B(v)=\begin{cases}1&v\le2h,\\4h&v>2h.\end{cases}
$$

实际使用 $\min(A(U),1-U)$ 和 $\min(B(V),1-V)$。它们对各自潜坐标非降，且逐点不超过无信号值。和原七维秩二例子不同，这里 $V,W$ 独立，所有真零间相关都非负。

### 1.1　把比较化为二元概率

记 $C_\rho(u,v)$ 为潜在相关为 $\rho$ 的两个正态坐标经 $\Phi$ 变换后分别不超过 $u,v$ 的概率，$C_{ij}=C_a(ih,jh)$。令

$$
D=\frac{C_b(h,T)-C_b(2h,T)/2}{q},\qquad
L=\frac{2h-C_a(2h,T)}{3q}.
$$

先不截断信号。将 $W$ 置为 1 后的 FDP 记为 $G$，单独第五个真零的得分记作

$$J=\mathbf1_{\{U\le T,W\le h\}}+\tfrac12\mathbf1_{\{U>T,W\le2h\}}.$$

由直接分箱，$\mathbb E J=h+qD$，且

$$
\mathbb E G=6h-qL+C_{22}/15-2C_{52}/5-C_{62}/3-C_{64}+2C_{66}/3 .
$$

只在 $W\le q$ 且 $U,V$ 至少一项不超过 $q$ 时需要给 $G+J$ 扣损失，每次最多扣 2。两项截断改变 FDP 还要求 $U$ 或 $V$ 在 $[1-q,1]$、另一组真零进入 $[0,q]$，四种配对各自概率至多 $q^2$。理由是真零相关非负，另一组进左尾的条件概率随这一组的值递减。用全零上界 $q+21q^2$，得到

$$
\frac{\mathrm{FDR}-s_7(q)}q\ge
D-L+\frac{C_{22}/15-2C_{52}/5-C_{62}/3-C_{64}+2C_{66}/3-2C_b(q,q)}q-27q.
\tag{1}
$$

原分解见[技术稿式 (1)–(4)](../review/paper/notes.md)和[截断证明](../supplement/seven_monotone.md)。配套脚本重新按本节参数从 BH 定义核对分箱。

### 1.2　保留原稿舍弃的两项收益

因为 $a>0$，给定 $U=u$ 时 $V\le2h$ 的概率随 $u$ 递减，故 $C_{22}\ge(2/5)C_{52}$。再用一对具有共同因子系数 $\sqrt a$、其余噪声相互独立的正态变量表示该二元边缘。对给定公共因子后的两个通过概率用 Cauchy–Schwarz，得 $C_{64}^2\le C_{66}C_{44}$。

写 $x_p=-\Phi^{-1}(p)$，$\lambda(x)=\phi(x)/\bar\Phi(x)$。下文所用小尾分位数均大于 5。对角概率的对数斜率满足

$$
\frac{d\log C_a(v,v)}{d\log v}\ge \frac{2x_v}{(1+a)\lambda(x_v)}
>\frac{2(25/26)}{1+a}>\frac43 .
$$

第一步把二元上尾积分平移到正象限后求导，所得条件期望中的两坐标各至少为 $x_v$。余下使用 $x<\lambda(x)<x+1/x$。从 $4h$ 积到 $6h$，得

$$
\frac{C_{66}}{C_{64}}\ge\sqrt{\frac{C_{66}}{C_{44}}}>(3/2)^{2/3}>1.31 .
$$

于是 $-C_{64}+2C_{66}/3\ge-0.13C_{64}$。代回式 (1)，有 $(\mathrm{FDR}-s_7(q))/q\ge D-E$，其中

$$
E=L+\frac{28C_{52}/75+C_{62}/3+13C_{64}/100+2C_b(q,q)}q+27q .
$$

### 1.3　从端点推广到整段

在 $q=q_0$ 处，[复算程序](verify_received.py)调用原项目的单调积分上下和及 Arb 区间算术，严格给出

$$10^6D(q_0)>416,\qquad 10^6E(q_0)<392.$$

作为交叉检查，另用 [Plackett 积分](../review/extension/direct_seven.py)计算同一组二元概率，得到 $10^6D\approx416.74458,\ 10^6E\approx391.77703$。以上数值描述下界中的两项。

令 $c=\Phi^{-1}(T)\in(0,0.6)$，$g(p)=\bar\Phi((c+bx_p)/\sqrt{1-b^2})$。由 $J$ 的定义交换积分，

$$
D=\frac h{14}\int_0^2\min(t,2-t)g'(ht)\,dt,\qquad
L=\frac1{21}\int_0^2\bar\Phi\!\left(\frac{c+ax_{ht}}{\sqrt{1-a^2}}\right)\,dt .
$$

对 $0<t\le2$ 写 $x=x_{ht}$。用 $dx/d\log h=-1/\lambda(x)$，得

$$
\frac{d\log(hg'(ht))}{d\log h}
=1-\frac{62}{63}\frac{x}{\lambda(x)}+\frac{8c}{63\lambda(x)}
<1-\frac{62}{63}\frac{25}{26}+\frac8{63}\frac{0.6}{5}<0.07.
$$

$L$ 的积分核对数斜率至少为 $a^2x/((1-a^2)\lambda(x))>(4/21)(25/26)>1/6$。

对其余二元项，令 $u=x_{ih}$、$v=x_{jh}$。两个分位数的比和倒数均不超过 $1+\log(3)/25<1.05$。设 $(S,T')$ 是相关为 $\rho$ 的标准正态对。平移积分求导给出

$$
\frac{d\log C_\rho(ih,jh)}{d\log q}
=\frac{1}{1-\rho^2}\mathbb E\!\left[
\frac{S-\rho T'}{\lambda(u)}+\frac{T'-\rho S}{\lambda(v)}
\ \middle|\ S\ge u,T'\ge v\right].
$$

由于 $\lambda(u)\le1.04u,\lambda(v)\le1.04v$，当 $\rho=a,b$ 时两随机坐标的系数均为正，代入下端点得到下界 $2(1-1.05\rho)/(1.04(1-\rho^2))>7/6$。除以 $q$ 后的斜率仍大于 $1/6$。

先逐项积分斜率界，再叠加非负权重。对 $r=q/q_0\le1$，得到

$$
10^6\frac{\mathrm{FDR}-s_7(q)}q>416r^{0.07}-392r^{1/6}>0 .
$$

当 $7\bar\Phi(10)\le q\le q_0$，由正态尾界得 $r>10^{-17}$。右端作为 $r^{0.07}$ 的函数为凹函数，区间两端均大于 20。更小的 $q$ 改用[截断附录第 4 节](../supplement/seven_monotone.md)的移动参数构造，可得整个区间内都有

$$ f_7(q)-s_7(q)>0.00002q . $$

对每个固定 $q$，再用[光滑化附录](../supplement/smooth_seven.md)先把信号输出移到 BH 各格内部，再同时平滑并扰动相关矩阵。由于差距严格，仍能保留上述不等式，并要求矩阵正定、真零严格正相关、信号函数光滑严格递增且逐点低于 $\Phi$。

## 2　充分小水平下还可以限制斜率

本节只研究 $q\downarrow0$，不使用第 1 节的端点。令 $h=\bar\Phi(z)=q/7$。沿用[七维英文短证](../review/paper/seven-short.md)，设 $X,Z$ 独立标准正态，

$$
a=1-32/z^2,\quad b=1-60/z^2,\quad T=\Phi(-bz),\quad
Y=aX+\sqrt{1-a^2}Z,\quad H=bX-\sqrt{1-b^2}Z .
$$

用相同的五个真零及未截断阶梯。短证的极限相对收益大于 $0.00282$，相对成本至多 $0.00018$。下文以 $o(q)$ 级别的平滑误差和小于 $10^{-6}q$ 的正定扰动代价保留严格差距。

### 2.1　允许多大的正定扰动

设 $G=(X,X,Y,Y,H,-X,-Y)$，$\Sigma$ 为其相关矩阵。令 $\delta=e^{-160}$，用独立七维标准正态 $Z'$ 构造

$$
G'=\sqrt{1-\delta/z^2}\,G+\frac{\sqrt\delta}z Z',\qquad
\Sigma'=(1-\delta/z^2)\Sigma+(\delta/z^2)I .
$$

最小特征值恰为 $\delta/z^2$。五个真零两两相关最终在 $(0,1)$ 内。单坐标扰动前后的夹角为 $\theta=\arcsin(\sqrt\delta/z)\le2\sqrt\delta/z$。五个真零各有七个阈值，两个信号共有三个跳点，每个切点 $t$ 均满足 $|t|\ge z-60/z$。由[二元角度积分](../research/next/seven/repeated.md)及 Mills 下界，越过单个切点的概率至多

$$
\frac1\pi\int_0^\theta e^{-t^2/(1+\cos u)}\,du
\le \frac{\theta}{\pi} e^{-z^2/2+60}
\le q e^{60}\sqrt\delta=q e^{-20}.
$$

合计小于 $10^{-6}q$。由于 $z^2\sim2\log(1/q)$，所构造的最小特征值为 $1/\log(1/q)$ 量级。反过来，对固定维数，$1-|\rho_{ij}|\ge\lambda_{\min}$。若 $\lambda_{\min}\log(1/q)\to\infty$，[基础论文定理 3.1](https://arxiv.org/abs/2611.19589v1)保证混合 FDR 与 $q$ 的比趋于 $n/K<1$（固定真零数 $n<K$）。常数 $\delta$ 很小，这里只判断量级。

### 2.2　让信号函数光滑且导数一致趋于零

对任一信号的自身潜坐标 $x$，将首次通过秩为 $j$ 的值换成 $(j-1/2)h$，从不通过的值换成 $7.5h$，保留全部 BH 比较。用支撑在 $[-z^{-2},z^{-2}]$ 的非负光滑概率密度卷积，得到非降函数 $B_z$。取同一个固定光滑核作缩放，则 $0<B_z\le7.5h$，导数上界为 $O(qz^2)=o(1)$。每个跳点均为 $z+O(1/z)$，落入过渡带的总概率为 $O(\phi(z)/z^2)=o(q)$。

进一步取

$$
F_z(x)=\Phi(x/z-4z),\qquad
a_z(x)=\Phi(x)\big[F_z(x)+(1-F_z(x))B_z(x)\big].
$$

此函数光滑严格递增，值域为 $(0,1)$，且对有限 $x$ 有 $0<a_z(x)<\Phi(x)$。当 $x\le2z$ 时 $F_z(x)\le\Phi(2-4z)=o(q)$。当 $x>2z$ 时 $\phi(x)\le\phi(2z)$。再用 $\sup F_z'\le1/(z\sqrt{2\pi})$，对乘积求导可得 $\sup_x |a_z'(x)|\to0$。

每个真零潜坐标与每个信号潜坐标的相关均趋于 $-1$。给定任一真零 $p$ 值不超过 $q$，由条件正态公式，信号潜坐标低于 $z/2$ 的条件概率趋于零。高于 $2z$ 的无条件概率也是 $o(q)$。故除去总概率 $o(q)$ 的事件，只要有真零可能被拒，两个信号潜坐标都在 $[z/2,2z]$ 且处于过渡带之外。此时 $a_z-B_z=o(q)$ 一致成立，箱中心距门槛至少 $h/2$，所有比较保持不变。

总损失至多 $10^{-6}q+o(q)$，所以这些限制同时成立时，仍有

$$
\liminf_{q\downarrow0}\frac{\mathrm{FDR}-s_7(q)}{q}>0.0026 .
$$

斜率指对原始高斯坐标 $x$ 求导。函数随 $q$ 改变。这个论证没有把七维构造化为正态均值平移。
