# 两个重合真零对的固定备择，最优相关随水平的转折

令 $0<q<1$。沿用[两簇一参数模型](../../night/optimal.md)的构造。标准正态 $X,Y$ 的相关为 $\rho$，记 $U=\Phi(X),V=\Phi(Y)$，真零取 $U,U,V,V$，两项备择取 $a(U),a(V)$，其中
$$
 a(u)=\begin{cases}1&u\le q/3,\\2q/3&u>q/3.\end{cases}
$$
这些是 $-X,-Y$ 的非降 Borel 函数。令 $E_q(\rho)=\mathrm{FDR}-q$，$z(t)=-\Phi^{-1}(t)$。这里仅在这个固定备择的一参数族内优化。允许改变备择函数或相关结构时，极值可以不同。

**定理。** 方程 $z(2q_c/3)+3z(q_c)=0$ 有唯一根 $q_c\in(1/2,3/5)$，约为 $0.54611796065817248609$。

1. 对 $0<q<q_c$，最优相关系数唯一，位于 $(-1,0)$。
2. 对 $q_c\le q<1$，最优相关系数唯一，等于 $-1$。此时
$$
 \max_\rho E_q(\rho)=
 \begin{cases}
 2(2q-1)/3 & q_c\le q\le3/5,\\
 (1-q)/3 & 3/5\le q\le3/4,\\
 (6-7q)/9 & 3/4\le q\le6/7,\\
 (48-56q)/45 & 6/7\le q<1.
 \end{cases} \tag{1}
$$
3. 在 $q\uparrow q_c$ 时，最优相关 $\rho_q$ 到端点的距离与 $q_c-q$ 同阶。相对端点的 FDR 增益比任意正幂 $(q_c-q)^m$ 衰减得更快，具体等价式见第 4 节。

## 1　负相关时的导数

$0<q\le1/2$ 已由[原一参数定理](../../night/optimal.md)证明。以下设 $q>1/2$，写
$$
 a=z(q/3),\quad b=z(q)=-y,\quad c=z(2q/3),\quad d=z(5q/6),
 \qquad y>0 .
$$
$z$ 严格递减，$q=1/2$ 时 $c-3y>0$，$q=3/5$ 时 $c=y>0$，故转折点存在唯一。下文只需
$$
 z(1/6)<1,\quad 1/3<z(1/3)<9/20,\quad
 z(1/5)>4/5,\quad z(3/5)>-3/10,\quad \log(3/2)>2/5 .
$$
这些常数及根的十进制夹逼见 [Arb 核验器](transition.py) 和[核验记录](logs/transition.txt)，从本目录运行 `py -3.11 -B transition.py` 即可。

记 $C(s,t)=\Pr(U\le s,V\le t)$。从 BH 的逐点拒绝名单可得[五项公式](../../night/optimal.md)
$$
 E_q=\tfrac23 C(q,q)-\tfrac13 C(q/3,q)-C(2q/3,q)
 +\tfrac1{15} C(q/3,q/3)-\tfrac25 C(q/3,5q/6).
 \tag{2}
$$
对 $-1<\rho\le0$ 令 $p=1/(1+\rho)\ge1$，并记
$$
 A_{uv}=(u+v)^2/4-y^2,\qquad B_{uv}=(u-v)^2/4,\qquad
 f_{uv}=pA_{uv}+\frac{p}{2p-1}B_{uv},\qquad R_{uv}=e^{-f_{uv}}.
$$
用 Plackett 公式，将各项对 $\rho$ 的导数与 $C(q,q)$ 的导数相比，再用 $\rho=1/p-1$，得到
$$
 \frac{d}{dp}E_q(1/p-1)=
 -\frac{e^{-py^2}}{2\pi p\sqrt{2p-1}} G(p),\qquad
 G(p)=\tfrac23-R_{cb}-\tfrac13R_{ab}-\tfrac25R_{ad}+\tfrac1{15}R_{aa}.
 \tag{3}
$$
本式也适用于 $b<0$。由 $1/3<a<1,\ -1<d\le a$ 可知 $-3a<d\le a$，所以
$$
 \log(R_{aa}/R_{ad})
 =p\{(a+d)^2/4-a^2\}+\frac{p}{2p-1}(a-d)^2/4
 <1 .
$$
于是 $R_{aa}<6R_{ad}$，总有 $G(p)<2/3-R_{cb}$。

## 2　转折点及其右侧

$q_c\le q\le3/5$ 时 $c\le3y$，从而 $A_{cb}\le0$。又 $0<c<9/20,\ y<3/10$，故
$$
 f_{cb}\le B_{cb}=(c+y)^2/4<2/5 .
$$
$q\ge3/5$ 时 $1-q\le2q/3\le q$，所以 $|c|\le y$，
$$
 f_{cb}\le p(A_{cb}+B_{cb})=p(c^2-y^2)/2\le0.
$$
两种情形都给出 $R_{cb}>2/3$，故 $G<0$。由式 (3)，$E_q$ 在 $[-1,0]$ 上随 $\rho$ 严格递减。端点取联合高斯的连续极限，$\rho=-1$ 时 $C(s,t)=(s+t-1)_+$。代回式 (2) 即为式 (1)。

还需排除 $\rho\ge0$。由[同相关全零比较](../../night/optimal.md)有 $E_q(\rho)\le0$，所以 $q<6/7$ 时已够用。对 $q\ge6/7$，利用 $st\le C(s,t)\le\min(s,t)$，式 (2) 给出
$$
 E_q(\rho)\le(31q-40q^2)/45<(48-56q)/45 .
$$
最后一步等价于 $40q^2-87q+48>0$，其判别式为 $-111$。因此在整个右侧，最优点唯一且为 $-1$。

## 3　转折点左邻的唯一内点

设 $1/2<q<q_c$。此时
$$
 0<3y<c<9/20,\quad 4/5<a<1,\quad 0<d<a.
$$
四个非常数项的 $A_{uv}$ 均为正，故 $G(\infty)=2/3$。又 $f_{cb}(1)=(c^2-y^2)/2<2/5$，所以 $G(1)<0$。

设 $G(p)\ge0$。由第 1 节，$f_{cb}>\log(3/2)>2/5$。注意 $B_{cb}<9/100$ 且 $A_{cb}< (9/20)^2/4$，由此
$$
 p A_{cb}>31/100,\qquad p>6 .
$$
因 $f'_{uv}=A_{uv}-B_{uv}/(2p-1)^2$，且 $p/(2p-1)^2\le1$，有 $pf'_{cb}>31/100-9/100>0$。由 $y<3/20$ 和 $4/5<a<1$ 还得
$$
 f'_{ab}>
 \frac{(4/5-3/20)^2}4-\left(\frac3{20}\right)^2
 -\frac{(1+3/20)^2}{4\cdot121}>0.
$$
最后
$$
 f'_{ad}\ge\frac{a^2}4\left(1-\frac1{121}\right)-y^2
 >\frac{a^2}6\ge f'_{aa}/6 .
$$
这里 $y/a<3/16$。又 $f_{ad}\le p(A_{ad}+B_{ad})\le p(a^2-y^2)=f_{aa}$，故 $R_{ad}\ge R_{aa}$，得到
$$
 G'(p)=R_{cb}f'_{cb}+\tfrac13R_{ab}f'_{ab}
       +\tfrac25R_{ad}f'_{ad}-\tfrac1{15}R_{aa}f'_{aa}>0
 \quad\text{当 }G(p)\ge0.
$$
所以 $G$ 恰好有一个零点，记为 $p_q$。式 (3) 先正后负，唯一内点最大值严格高于 $E_q(-1)=2(2q-1)/3>0$。非负相关仍由 $E_q\le0$ 排除。

## 4　最优点和最优值如何接近端点

记 $y_c=-z(q_c)>0$、$L=\log(3/2)-2y_c^2>0$。当 $q\uparrow q_c$ 时，
$$
 1+\rho_q\sim \frac{A_{cb}}{L}
 =\frac{(c-3y)(c+y)}{4L},\qquad
 E_q(\rho_q)-E_q(-1)\sim
 \frac{L}{3\sqrt2\,\pi y_c^4}\,p_q^{-5/2}e^{-p_q y^2}.
 \tag{4}
$$
第一式右侧与 $q_c-q$ 成正比到一阶，因为 $c-3y$ 在 $q_c$ 处导数有限且严格为负，$c+y\to4y_c$。

为证式 (4)，先由 $p_q A_{cb}>31/100$ 和 $A_{cb}\to0$ 得 $p_q\to\infty$。在该极限下，$A_{ab},A_{ad},A_{aa}$ 一致远离零，故相应的 $R$ 及其 $p$ 导数在 $p\ge p_q$ 上均指数衰减。由 $G(p_q)=0$ 可知 $R_{cb}(p_q)\to2/3$。由于 $p_q B_{cb}/(2p_q-1)$ 趋于 $B_{cb}(q_c)/2=2y_c^2$，得到 $p_q A_{cb}\to L$。这证明第一式。

固定 $s\ge0$，则 $R_{cb}(p_q+s)\to 2/3$ 且 $p_q f'_{cb}(p_q+s)\to L$，故
$$
 p_q G'(p_q+s)\to 2L/3,\qquad
 p_q G(p_q+s)\to (2L/3)s .
$$
第一式的左侧在 $s\ge0$ 上一致有界，因为 $p_q A_{cb}$ 有界、$B_{cb}$ 有界且其余各项指数衰减。第二式由积分得到，并且左侧绝对值至多为常数乘 $s$。将式 (3) 从 $p_q$ 积到无穷，再写成
$$
 p_q^{5/2} e^{p_q y^2}\{E_q(\rho_q)-E_q(-1)\}
 =\int_0^\infty \frac{e^{-s y^2}}{2\pi}
 \frac{p_q^{3/2}}{(p_q+s)\sqrt{2(p_q+s)-1}}p_q G(p_q+s)\,ds.
$$
右侧被常数乘 $s e^{-s y_c^2/2}$ 控制。由支配收敛和 $\int_0^\infty s e^{-s y_c^2}\,ds=y_c^{-4}$ 得式 (4) 的第二式。

**附注。** 在 $1/2<q\le3/5$，取 $\rho=-1$，同相关的全零三个 $U$、三个 $V$ 配置的超额为 $2q-1$。式 (2) 在这个端点给出 $2(2q-1)/3$。所以[原比较](../../night/optimal.md)中相对于同相关三加三构造的系数 $2/3$ 可以取到。六维全零最坏值可能更大，此处不主张相对全零上确界也能取到该系数。
