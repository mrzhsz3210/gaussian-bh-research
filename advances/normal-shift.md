# 只允许正态均值平移时，一个信号也能超过全零上界

> Gaussian BH Research · v1.1.0 · 2026-12-14。项目共同参与者为 Zhehan Tan、Di Wu、Xizhi Yang、Jialuo Zhang。生成式 AI 参与了实质推导、编程与审查，仍待独立评阅。见[贡献说明](../CONTRIBUTORS.md)。

**本次审查中的新推导，供独立审阅。** 原有七维反例使用阶梯函数。下面另构造一个高维反例，信号只改变一个标准正态变量的均值。文中不主张维数最小或文献首创。

## 1　结论

设 $\Phi,\phi$ 分别为标准正态分布函数和密度，$\bar\Phi=1-\Phi$，$x_p=-\Phi^{-1}(p)$。用 $K$ 个检验做普通 BH，门槛为 $jh$，$h=q/K$。记 $s_K(q)$ 为所有全零高斯相关矩阵的最大拒绝概率。

对每个整数 $K\ge45$，记 $L=\sqrt{\log K/\log45}$。当

$$
0<q\le K\bar\Phi(10L)
$$

时，有一个含 $K-1$ 个真零和一个信号的单侧高斯配置，满足

$$
\mathrm{FDR}>s_K(q)+0.019\,q/K .
$$

完整的相关矩阵正定，真零之间严格正相关。信号与真零负相关。$K=45$ 时充分上端约为 $3.429\times10^{-22}$。给定 $K,q$ 后，均值和矩阵在看数据前就已选定。改变 $q$ 时允许重新选取。这个充分范围离 5% 很远。

## 2　全零上界

这里列出[技术稿第 1 节](../review/paper/notes.md)的论证，便于独立核对。

对真零 $i$，把与它负相关的所有项置为 1，保留原来的 $K$ 个门槛。再将它自身置零，所得拒绝数记为 $r_i\ge1$。恢复自身后，该项对 FDP 的贡献为

$$
D_i=\mathbf1_{\{P_i\le hr_i\}}/r_i.
$$

这是因为降低已拒绝项不改变更高秩能否通过，恢复到 $hr_i$ 以内也保留这个秩。给定其余保留坐标对该真零的联合回归残差，$u=P_i$ 仍均匀，其他保留项随 $u$ 非降。因此 $r_i(u)$ 非增，$u\le hr_i(u)$ 是初始区间。区间上的最小秩若为 $r_*$，长度至多 $hr_*$，故 $\mathbb ED_i\le h$。

若没有负相关对同时落到 $[0,q]$，每个原被拒项在自己的删减程序中仍保留全部原拒绝，故 $\mathbf1_{\{R>0\}}\le\sum_i D_i$。负相关时，条件概率 $\Pr(P_j\le q\mid P_i=u)$ 随 $u$ 非降，故其在 $[0,q]$ 上的平均不超过整体平均 $q$。每对例外事件的概率至多 $q^2$，所以

$$
s_K(q)\le q+\binom K2 q^2. \tag{1}
$$

## 3　构造与一个真零的收益

令 $n=K-1,\ z=x_h,\ d=7L,\ \sigma=d/z,\ a=\sqrt{1-\sigma^2}$。取 $Z,E_1,\ldots,E_n$ 相互独立且服从标准正态，令

$$
X_i=-aZ+\sigma E_i,\quad P_i=\Phi(X_i),\qquad
A=\Phi(Z-\mu),\quad \mu=az+x_{2h}.
$$

真零相关为 $a^2$，信号的潜坐标与各真零相关为 $-a$。因 $\sigma>0$，由 $(Z,X_1,\ldots,X_n)$ 可恢复所有独立变量，故相关矩阵正定。按通常右尾检验的记号，统计量依次为 $-X_i$ 和 $\mu-Z$，最后一项的均值为 $\mu>0$、方差为 1。这里无需重复坐标、跳跃函数或观察真零后再选择信号。

先保留 $P_i,A$，其他真零暂时置 1，门槛仍为 $jh$。记这一情形的 FDP 为 $F_i$。若 $A\le 2h$，有 $F_i=\tfrac12\mathbf1_{\{P_i\le2h\}}$。否则 $F_i=\mathbf1_{\{P_i\le h\}}$。又 $A\le2h$ 当且仅当 $Z\le az$。由 $Z\mid X_i=-x_{ht}\sim N(a x_{ht},\sigma^2)$，

$$
g(t)=\Pr(A\le2h\mid P_i=ht)
=\Phi\!\left(\frac{az}{d}(z-x_{ht})\right).
$$

因为 $P_i$ 均匀，直接积分得到

$$
\frac{\mathbb E F_i}{h}=1+G,\qquad
G=\tfrac12\int_0^1 [g(t+1)-g(t)]\,dt
=\tfrac12\int_0^2 \min(t,2-t)g'(t)\,dt . \tag{2}
$$

最后一步把 $g(t+1)-g(t)$ 写成导数积分，再交换非负积分次序。信号在第二格比第一格更易通过，因而每个真零都有正收益。

## 4　收益下界

记 $\lambda(x)=\phi(x)/\bar\Phi(x)$。对 $x>0$，正态尾界给出 $x<\lambda(x)<x+1/x$，且 $d x_{ht}/d\log t=-1/\lambda(x_{ht})$。在 $1/16\le t\le2$ 上有

$$
z^2-2\log2\le x_{ht}^2\le z^2+2\log16 .
$$

这由对 $\lambda(x)>x$ 积分得到。因 $z\ge10L\ge10$，所以 $x_{ht}>0.99z$ 且 $\lambda(x_{ht})<1.04z$。沿 $\log t$ 从 0 积分，又有

$$
\left|\frac{az}{d}(z-x_{ht})\right|
\le\frac{\log16}{0.99d}<0.41.
$$

利用 $a\ge\sqrt{0.51}$，

$$
t g'(t)=\frac{az}{d\,\lambda(x_{ht})}
\phi\!\left(\frac{az}{d}(z-x_{ht})\right)
\ge\frac{\sqrt{0.51}\,\phi(0.41)}{1.04d}>\frac1{4d}.
$$

在式 (2) 的最后一个积分里只保留 $[1/16,2]$，得到

$$
G>\frac{2\log2-1/16}{8d}>\frac{0.165}{d}.
$$

$(K-1)/\sqrt{\log K}$ 在 $K\ge45$ 上递增，故 $nG>44(0.165)/7>1.037$。

## 5　同时进尾的代价

至多一个真零 $p$ 值不超过 $q$ 时，实际 FDP 恰为 $\sum_i F_i$。否则，每个非零 $F_i$ 必有 $P_i\le2h$，且有某个 $j\ne i$ 满足 $P_j\le q$。用每个这样的有序对支付 1 足够，故逐点有

$$
\mathrm{FDP}\ge\sum_i F_i-\sum_{i\ne j}\mathbf1_{\{P_i\le2h,P_j\le q\}}. \tag{3}
$$

令 $C(u,v)=\Pr(P_1\le u,P_2\le v)$。给定 $Z$ 后，各真零条件独立同分布，故 Cauchy–Schwarz 给出 $C(u,v)^2\le C(u,u)C(v,v)$。令 $\rho=a^2$。将两个取反的真零潜坐标按较小者分开，利用条件正态分布，

$$
C(p,p)=2\int_{x_p}^\infty\phi(x)\bar\Phi\!\left(x\sqrt{\frac{1-\rho}{1+\rho}}\right)dx .
$$

因 $x_q^2\ge z^2-2\log K\ge z^2-d^2/2$，在 $p\le q$ 时，

$$
x_p\sqrt{\frac{1-\rho}{1+\rho}}
\ge\frac{x_q d}{\sqrt{2z^2-d^2}}\ge d/\sqrt2.
$$

于是 $C(2h,q)\le\sqrt{2hq}\,B$，其中由 Mills 上界

$$
B=2\bar\Phi(d/\sqrt2)
<\frac{2e^{-d^2/4}}{d\sqrt{\pi}}
<8\times10^{-7}\,(45/K)^3 .
$$

最后一步用 $49/(4\log45)>3$ 和 $2e^{-49/4}/(7\sqrt\pi)<8\times10^{-7}$。式 (3) 中总损失除以 $h$ 至多

$$
n(n-1)\sqrt{2K}\,B<45^2\sqrt{90}\,(8\times10^{-7})<0.016 .
$$

因此 $\mathrm{FDR}/h>K-1+1.037-0.016>K+0.02$。另一方面，$q=K\bar\Phi(z)\le K e^{-50L^2}$，由式 (1) 有

$$
s_K(q)/h\le K+K^3q/2\le K+45^4e^{-50}/2<K+0.001 .
$$

两式相减即得结论。常数比较可由[配套脚本](verify_received.py)的 shifts 函数复核。

**单点复核。** 取 $K=45,\ z=10,\ a=\sqrt{0.51},\ \mu\approx17.07255$，用精确公式设定均值。令 $p=\Phi(az)$，$C_r$ 表示潜相关为 $r$ 的二元高斯均匀边缘分布函数。由式 (2) 有 $hG=C_{-a}(2h,p)/2-C_{-a}(h,p)$。在式 (3) 中直接代入二元积分，脚本给出

$$
\frac{\mathrm{FDR}}q
\ge\frac{44(1+G)-44\cdot43\, C_{0.51}(2h,q)/h}{45}
>1.00473>1+990q\ge\frac{s_{45}(q)}q .
$$

这是一个具体混合配置的下界，没有求出 45 维最优值。

## 6　变维时，相关矩阵还可以整体趋近独立

另取 $q\downarrow0$，$K=\lceil\log^2(1/q)\rceil$，保持 $n,h,z$ 的定义。这次取 $a=10z/K$，$\sigma=\sqrt{1-a^2}$，仍用 $X_i=-aZ+\sigma E_i,\ \mu=az+x_{2h}$。因 $z^2\sim2\log(1/q)$，最终 $0<a<1$。整个潜变量相关矩阵 $\Sigma$ 满足

$$
\|\Sigma-I\|_{\rm op}\le (n-1)a^2+\sqrt n\,a=o(1).
$$

这里第一项来自真零间所有非对角元 $a^2$，第二项来自信号与真零的交叉块。于是所有特征值都趋于 1。

式 (2) 仍成立，只需将 $az/d$ 换成 $a/\sigma$。在 $1/2\le t\le2$ 上，$x_{ht}=z+O(1/z)$ 且 $\lambda(x_{ht})/z\to1$ 一致成立，故 $Kt g'(t)\to10\phi(0)$ 一致成立。保留这段积分得到

$$
\liminf nG\ge 5\phi(0)(2\log2-1/2)>1.7.
$$

任一真零对同时不超过 $q$，要求两个取反的潜坐标之和至少是 $2x_q$。故用 $\lambda(x)\ge x$ 积分，

$$
\frac{C(q,q)}q\le
\frac{\bar\Phi(x_q\sqrt{2/(1+a^2)})}{\bar\Phi(x_q)}
\le \exp\!\left[-\frac{x_q^2(1-a^2)}{2(1+a^2)}\right]
=q^{1+o(1)}.
$$

式 (3) 的重叠代价除以 $h$ 至多 $K^3q^{1+o(1)}=o(1)$，式 (1) 的超额除以 $h$ 也趋于零。故对所有充分小的 $q$，仍有 $\mathrm{FDR}-s_K(q)>0.6q/K$。

对固定 $t>0$ 有 $g(t)\to1/2$，故由有界收敛得 $G\to0$。实际 FDP 至多为 $\sum_i F_i$ 加上至少两个真零不超过 $q$ 的指示，后者期望是 $o(h)$。于是这个例子的 $\mathrm{FDR}/q\to1$，相对差距趋于零。

## 7　若给均值统一上界，结论会变

固定有限 $K,n$，所有信号为 $A_j=\Phi(Y_j-\mu_j)$，并且 $\mu_j\le M$，$M$ 与 $q$ 无关。允许相关矩阵随 $q$ 任意变动。对每个真零 $i$，仍按第 2 节只保留与它非负相关的邻项，包括符合条件的信号。删减后的贡献期望至多 $h$。原贡献可能比删减后的大，只会出现在某个被拒真零与一个被删邻项同时不超过 $q$ 的事件中。

负相关邻项为真零时，该事件对每对的概率至多 $q^2$。为信号时，用同一个条件单调性，该概率至多 $q\Phi(M-x_q)$。由于总 FDP 至多为 1，并集界给出

$$
\frac{\mathrm{FDR}}q\le\frac nK+\binom n2q+n(K-n)\Phi(M-x_q).
$$

独立模型恰得 $nq/K$，故固定真零数时，最坏 FDR 与 $q$ 的比趋于 $n/K$。若 $n<K$，充分小水平下严格低于 $q$。前面构造中的 $\mu$ 在 $q\downarrow0$ 时趋于无穷，这正是两种结论能够同时成立的原因。

---

所用方法来自[项目七维短证](../review/paper/seven-short.md)中的负相关删减、分组收益和尾部交叠控制。这里重新计算了单个均值平移的条件概率及其效应。原论文所用模型见[基础论文第 2 节](https://arxiv.org/abs/2611.19589v1)。本附录没有使用全维一致渐近定理或外部数值搜索。
