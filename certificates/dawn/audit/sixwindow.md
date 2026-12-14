# 六维临界特征值的精细估计与组间相关定位

沿用[六维谱下界定理](sixnoise.md)记号，$q\downarrow0$，$h=q/6$，$a_j=\Phi^{-1}(jh)$，$z=-a_1$，$w=-a_6$，$\sigma=\sqrt\lambda$，$b=\sigma z$。记
$$
 d=\frac{M(q,0)-q}{q}>0,\qquad
 \rho_q=\arg\max_\rho E_q(\rho).
$$
由[无约束一参数分析](../../night/optimal.md)，$z\sim w$，
$d\asymp w^{-3}\exp[-(p_*-1/2)w^2]$，其中 $p_*=1.49420739\ldots$。

## 1　结果

本篇给出在
$$
 0<b,\qquad b z^3\longrightarrow0 \tag{1}
$$
下的统一估计。该范围含[前文临界值](sixnoise.md)两侧任意固定倍数，且允许比临界值大任意固定对数幂倍的噪声。

令 $X,X',Z$ 为三个等相关 $1-\sigma^2$ 的标准正态。定义
$$
 \begin{aligned}
 Q_0(t)&=3h+\tfrac12\Phi(t)
 -\Pr(X,X'\le a_2,\ Z\le t)
 -\tfrac12\Pr(X,X'\le a_4),\\
 t_0&=\arg\min_{t\in\mathbb R} Q_0(t),\qquad Q_0=Q_0(t_0).
 \end{aligned}
$$
三元和二元概率均可条件于共同的一个标准正态而用一维积分计算。

**定理。** 在 (1) 下，
$$
 \boxed{\displaystyle M(q,\lambda)=M(q,0)-2Q_0+O(q b z^2 d).} \tag{2}
$$
对任一最优配置，按前文的两组三元组重新标号。组内任一相关系数 $r$、该组的反号备择切点 $t_i=\Phi^{-1}(\Pr(A_i>4h))$ 以及任意两个跨组坐标的相关系数 $\rho$ 满足
$$
 0\le1-\lambda-r=O(\lambda z^2 d),\qquad
 t_i=t_0+O(\sigma z\sqrt d),\qquad
 \rho=\rho_q+O(\sqrt b/z).
 \tag{3}
$$
这里仍以反号后的备择潜变量计相关。

令 $D_*=\mathbb E|\max(G_1,G_2)-G_3-m_*|$，用[前文](sixnoise.md)定义的独立标准正态及中位数。置
$$
 \mathcal T(q)=
 \frac{\phi(a_2)+\phi(a_4)}{\sqrt\pi}+\phi(a_2)D_* .
$$
则标称水平的唯一交点有下列更精确的表示，
$$
 \boxed{\displaystyle
 \lambda_*(q)=
 \left(\frac{M(q,0)-q}{\mathcal T(q)}\right)^2
 [1+O(z^2 d)].} \tag{4}
$$
相比只取首项，这里保留了 $\phi(a_2),\phi(a_4)$ 及无约束一参数最大值对 $q$ 的依赖。因 $z^2 d$ 比 $1/\log(1/q)$ 的任意正幂都小，(4) 给出相应精度的近似。此处的 $O$ 常数未数值化，不构成固定水平的区间证书。

## 2　单组锐下界

记 $I_i,I'_i,J_i,J'_i,D_i$ 为[前文第 2 节](sixnoise.md)的五个指示量。该文的准确损失可以展开为
$$
 Q_i=\frac{I_i+I'_i+J_i+J'_i}{4}
       +D_i/2-I_i I'_i D_i-J_iJ'_i/2 . \tag{5}
$$
因 $\operatorname{Corr}\succeq\sigma^2 I$，每个非对角相关最多为 $1-\sigma^2$。将本组三元边际沿线段插值到该等相关阵，(5) 的期望只会下降，因为两个矩形概率对相关的偏导非负，其他项不变。故 $\mathbb E Q_i\ge Q_0(t_i)$。

设 $P(t)=\Pr(X,X'\le a_2\mid Z=t)$，则 $Q_0'(t)=\phi(t)(1/2-P(t))$，$P$ 从 1 严格下降到 0。给定 $Z=t$ 时，
$$
 (X,X')=(1-\sigma^2)t(1,1)+
 \sigma\big(G_1+\sqrt{1-\sigma^2}\,G_3,\,
             G_2+\sqrt{1-\sigma^2}\,G_3\big).
$$
在 $t=a_2+\sigma u$、$u$ 有界时，$P$ 关于 $u$ 的函数及其一阶导数一致等于 $\Pr(W\le -u)$ 及其导数加 $O(b)$，其中 $W=\max(G_1,G_2)-G_3$。这是因为条件于 $G_3$ 后只需比较 $\Phi$ 的平方及其导数，平移误差为 $O(b+\sigma^2|G_3|)$。故 $t_0$ 唯一且
$$
 t_0=a_2-\sigma m_*+O(\sigma b).
$$
由[前文定理](sixnoise.md)及分位数导数，每个最优配置满足 $t_i=a_2+O(\sigma)$，所有组三元边际的 $1-r$ 在 $\sigma^2$ 与 $C\sigma^2$ 之间。令
$$
 \mathcal D=\sum_{i=1}^2\left[
 \Big(\frac{t_i-t_0}{\sigma}\Big)^2+
 \sum_{r\ \mathrm{in\ group}\ i}\frac{1-\lambda-r}{\lambda}\right].
$$
有常数 $c>0$ 保证
$$
 \mathbb E(Q_1+Q_2)\ge 2Q_0+c h b\,\mathcal D. \tag{6}
$$
确实，$-P'(t)\ge c/\sigma$ 且 $\phi(t)\ge c h z$ 在上述有界 $u$ 区间内一致成立，积分给出切点项。对相关项，三元矩形概率的每个 Plackett 导数至少为 $chz/\sigma$。两个固定坐标的门槛都在 $a_2+O(\sigma)$，条件标准差在 $\sigma$ 与 $C\sigma$ 之间，二元密度至少为 $chz/\sigma$。余下一维的条件均值为 $a_2+O(\sigma)$，这是把两个回归系数改写成和与差后，由其和为 $1+O(\sigma^2)$、差有界得到的。条件方差的谱下界由 Schur 补保留，上界由用一个坐标直接预测另一坐标得到。故条件通过概率至少为 $c$。将导数沿前述线段积分即证 (6)。

同样可将等相关三元组表示为 $\sqrt{1-\sigma^2}\,G_0+\sigma G_j$，其中 $G_0$ 独立于三项。于是 $X,X'$ 在 $a_r$ 的判断不同时，其概率为
$$
 \sigma\phi(a_r)\mathbb E|G_1-G_2|+O(hb^2),\qquad r=2,4 .
$$
第 2 秩两项均通过的事件与 $\{Z\le t_0\}$ 的差异概率为 $\sigma\phi(a_2)D_*+O(hb^2)$。两式只需在给定三个 $G_j$ 后比较 $G_0$ 的两个门槛，将 $\Phi$ 在 $a_r$ 处展开一次。门槛改变量的绝对值至多 $C\sigma(1+\sum|G_j|)$，二阶余项由 $C h b^2(1+\sum|G_j|)^3 e^{C b\sum|G_j|}$ 控制。代回 $Q_i$ 的绝对值表达式可得
$$
 2Q_0=\sigma\mathcal T(q)+O(h b^2). \tag{7}
$$

## 3　两组同时入尾时的误差

设 $\rho$ 暂指两个主元相关，$p=1/(1+\rho)$。由[前文](sixnoise.md)，最优构型的 $z\arccos\rho\to\infty$。另考虑同文第 4 节的构造，将备择的切点改为 $t_0$。该构造的两主元相关为 $\rho_q$，且 $\mathcal D=0$。以下先同时处理这两类配置。

令
$$
 \rho'=\max(\rho,-1/2),\quad
 T=w\sqrt{\frac{1-\rho'}{1+\rho'}},\quad P=\bar\Phi(T).
$$
有 $T\to\infty$。对 $\rho\ge-1/2$，
$$
 \Pr(U_1\le q,U_2\le q)\asymp hP. \tag{8}
$$
确实，给定 $X_i=-w$ 时另一主元入尾的条件概率正好是 $P$，在 $X_i=-w+O(1/w)$ 时也在固定常数倍内，因为标准化门槛的变化为 $O(1/T)$。对整个半直线的上界可直接积分联合密度，见下节。$\rho<-1/2$ 时只有上界需要保留，由矩形概率随相关递增即可得到。此时 $P=o(d)$。

记 $F_i$ 为本组主元与副本在六道门槛中至少有一个判断不同，或 $I_i\ne D_i$。记 $H_j=\{U_j\le6h\}$，$A_j^0=\{A_j\le3h\}$，$p_{ij}=\Pr(I_i=1,A_j^0)/h$，$p_0=\max_{i\ne j}p_{ij}$。下面证明
$$
 \Pr(F_i,H_j\cup A_j^0)\le C h b z(P+p_{ij})+O(h b d^2),
 \qquad i\ne j . \tag{9}
$$
概率中的逗号均取交集。对 $F_i$ 中各阈值 $r$，按 $X_i=a_r+\sigma x$ 条件化。[前文第 3 节](sixnoise.md)证明了差异概率的被积函数含密度因子后至多为 $C h b \exp(-c x^2)$，其中 $c>0$。因此可把积分截到 $|x|\le K z$，取固定 $K$ 充分大，代价 $O(h b d^2)$。在此范围 $X_i=-w+O(1/w)$，利用了 (1)。于是 $H_j$ 的条件概率至多为 $CP$，这在 $\rho<-1/2$ 时也成立，因为对给定负值 $X_i$，负相关时的条件通过概率随相关递增。

再设 $\alpha=\operatorname{corr}(X_i,-Y_j)$。若 $\alpha\le0$，$A_j^0$ 在给定 $U_i$ 后的条件概率非增，且上述范围有 $U_i\ge h/2$，故其条件概率至多 $2p_{ij}$。若 $\alpha>0$，则 $\rho\ge-1/2$，且
$$
 z\sqrt{1-\alpha^2}\asymp T .
$$
这是因为组内夹角 $O(\sigma)$，主元夹角与 $1/z$ 之比趋于无穷。将条件位置从积分点移到 $U_i\in[h,2h]$，$A_j^0$ 的标准化上尾门槛变化为 $O(1/T)$。原门槛若不小于 $T$，其概率至多为 $P$。否则移动后的上尾概率至少是原来的固定倍数，由高斯风险率在 $(-\infty,T+1]$ 上至多为 $C T$ 可知。因此原概率至多 $C p_{ij}$。沿长度 $2Kz$ 的 $x$ 区间积分，密度因子至多 $C h b$，得到 (9)。

在[前文第 2 节](sixnoise.md)的排除项中，固定间隔逆序在此有概率 $O(hb d^2)$。证法是对较小的阈值条件化，另一坐标的条件均值与较大阈值间距至少为 $c/z$，条件标准差为 $O(\sigma)$，故代价至多 $C h e^{-c/b^2}$，用 (1) 即可。其余排除项均由 (9) 控制。所以该文余项 $B$ 有
$$
 \mathbb E B_-\le C h b z(P+p_0)+O(hb d^2).
$$
另一方面，在 $I_i=1,A_j^0$、$H_j$ 不发生且没有两组差异时，$B\ge1/3$，因为至少通过第 3 秩且至多可拒绝两个真零。用 (8)、(9) 控制例外，即得
$$
 \mathbb E B_+\ge (h/3)
 [p_0-CP-C b z(P+p_0)-C b d^2]_+ .
$$
对后一式，组 $j$ 的差异与 $H_i$ 取交时直接使用 (9)。如果 $p_0\le C'(P+b d^2)$，第一式足够，若超过该值且 $C'$ 足够大，则第二式吸收第一式中的 $p_0$ 项。故
$$
 -\mathbb E B\le C h b z P+O(h b d^2). \tag{10}
$$
在上述构造中 $p_0=0$，所有非排除项均有 $B=0$，故 (10) 对 $|\mathbb E B|$ 也成立。

## 4　锁定组间相关

记 $p_q=1/(1+\rho_q)$。对 $\rho\ge-1/2$ 有 $1/2\le p\le2$。在 $X_i=-w-u_i/w$、$u_i\ge0$ 处，联合概率元素等于
$$
 \frac{e^{-p w^2}}{2\pi w^2\sqrt{1-\rho^2}}\,
 \exp\left[-p(u_1+u_2)-
 \frac{u_1^2-2\rho u_1u_2+u_2^2}{2w^2(1-\rho^2)}\right]du_1du_2 .
$$
因 $w^2(1-\rho^2)\to\infty$，后面的积分为 $1/p^2+o(1)$，由 Mills 比即得 (8)。对于 $0<s,t\le1$ 的固定阈值 $sq,tq$，将 $u_i$ 的下限换为 $-\log s+O(w^{-2})$ 和 $-\log t+O(w^{-2})$。因此相应矩形概率与 $(q,q)$ 矩形概率之比为 $(st)^p+o(1)$。在 $\rho$ 还远离 1 时，误差为 $O(w^{-2})$，因 $1-e^{-x}\le x$ 适用于非负二次项。由[一参数恒等式](../../night/optimal.md)第 2、4 节，
$$
 \frac{E_q(\rho)}{\Pr(H_1,H_2)}=J(p)+o(1),
 \qquad J(p)=\tfrac23-\tfrac13(1/3)^p-(2/3)^p
       +\tfrac1{15}(1/3)^{2p}-\tfrac25(5/18)^p.
$$
在 $[1/2,2]$ 上 $J$ 严格递增，唯一零点为 $p_*$。

令 $P_q$ 为 $\rho=\rho_q$ 时的 $P$。由 $p_q=p_*+O(z^{-2})$ 和 Mills 比有 $P_q\asymp z^2 d$。比较任一最大化配置与第 3 节的构造，用 (6)、(10) 及 $M(q,0)=q+E_q(\rho_q)$，得
$$
 E_q(\rho_q)-E_q(\rho)+c h b\,\mathcal D
       \le C h b z(P+P_q)+O(h b d^2). \tag{11}
$$
由 (1)，右侧中 $h b z P_q=o(hd)$。若 $\rho<-1/2$，总右侧为 $o(hd)$，而 $E_q(\rho)=O(hP)=o(hd)$，矛盾。若 $p$ 的子列极限低于 $p_*$，$E_q(\rho)\le-c hP$，由 $bz=o(1)$ 矛盾。若高于 $p_*$，则 $P=o(d)$，同样矛盾。故 $p\to p_*$。

进一步有 $z^2(p-p_q)=O(1)$。若该量趋于负无穷，则上述 $O(w^{-2})$ 误差和 $J'(p_*)>0$ 给出 $E_q(\rho)\le -c hP(p_q-p)$，而 $bz=o(z^{-2})$，矛盾。若趋于正无穷，则 $P=o(P_q)$，由 (11) 必有 $E_q(\rho_q)-E_q(\rho)=o(hd)$。但在 $|p-p_q|\le z^{-2}$ 上，[一参数导数公式与展开](../../night/optimal.md)给出
$$
 \left| \frac{d}{dp} E_q(1/p-1)\right|
 \ge c e^{-p_q w^2}|p-p_q| .
$$
确实，该文式 (5) 的 $G_w$ 在根附近导数一致趋于 $J'(p_*)>0$。由最大点两侧的单调性，积分得对全部 $p\ge1$ 有
$$
 E_q(\rho_q)-E_q(\rho)\ge c h d\,
           \min(1,z^4(p-p_q)^2), \tag{12}
$$
从而排除了趋于正无穷。于是 $P\asymp P_q$，(11)、(12) 给出
$$
 \mathcal D=O(z^3d),\qquad z^2|p-p_q|=O(\sqrt{b z^3}).
$$

## 5　消除一次额外的 $z$

在最优配置和构造中，$\rho$ 现在都在 $(-1,0)$ 的固定紧区间内，且 $\mathcal D=O(z^3 d)$。于是 (9) 右侧可改为
$$
 C h b(P+p_{ij})+O(hb d^2). \tag{13}
$$
为证，仍先截到 $|x|\le K z$，给定 $X_i=a_r+\sigma x$，再给定另一组的 $X_j$ 或 $-Y_j$，分别处理 $H_j$ 或 $A_j^0$。后一标量的绝对值超过 $K'z$ 的条件概率可令为 $O(d^3)$，只需取常数 $K'$ 充分大。对其余值，组 $i$ 的标准化差向量
$$
 ((X'_i-X_i)/\sigma,(-Y_i-X_i)/\sigma)
$$
在给定这两个标量后的条件均值一致有界，协方差也有界。事实上，对 $X_i$ 的协方差为 $O(\sigma)$，对另一组任一坐标的协方差为 $O(\sqrt{\mathcal D})$，后一界直接用表示 $PG+\sigma E$ 中两行之差的范数除以 $\sigma$ 得到。两标量相关远离奇异，故均值至多为 $C z(\sigma+\sqrt{\mathcal D})=o(1)$。因此相应阈值差异的条件概率至多 $C e^{-c x^2}$。将该界乘上 $H_j$ 或 $A_j^0$ 在仅给定 $X_i$ 时的概率上界再积分，便得到 (13)，因为此时高斯权重在 $x$ 轴上可积。

代回 (10)、(11) 并去掉右侧 $P,P_q$ 前多余的 $z$，得
$$
 E_q(\rho_q)-E_q(\rho)+c h b\,\mathcal D=O(h b z^2 d).
$$
连同 (12) 得到 (3) 对两主元的结论。任意跨组两坐标的相关与两主元的相关相差至多 $C\sigma$，而 $\sigma=b/z\le\sqrt b/z$，故其余跨组相关也满足 (3)。比较上下界即得 (2)。临界值处 $b\asymp d$，因而 (2)、(7) 给出
$$
 \sigma\mathcal T(q)=q d[1+O(z^2 d)].
$$
平方即为 (4)。本稿为解析推导，尚未形式化或外审。
