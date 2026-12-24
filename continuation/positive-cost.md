# 不允许组间正相关时，小参数的代价

**未发布研究稿，待独立数学审查。** 本章比较[任意组间相关](scale.md)的 $\mathcal A(\tau)$ 和[组间非正](saturation.md)的 $\mathcal A_+(\tau)$。只讨论修正函数本身。两种概率公式中的 $o(1)$ 仍可能遮住修正函数趋于零的部分。

## 1　结论和两类型公式

令 $L=\log(1/\tau)$，$c=4\log2$，$g(x)=x e^{1-x}$，$f$ 为前章的熵函数。对 $0<p<1$，$0<x\le1$，置
$$
 a=1-p,\qquad D=2L+\log(ap x^2),\qquad
 F_L(p,x)=ap\{1-(1-g(x))(D+1)\}+p^2(c/2-D).
$$
当 $\tau\downarrow0$，有
$$
 \boxed{\quad
 \mathcal A_+(\tau)=
 \max_{\substack{1/(10L)\le p\le 1/L\\ 1/2\le x\le1}}
 F_L(p,x)+O(e^{-L/6}).\quad} \tag{1}
$$
从而
$$
 \mathcal A_+(\tau)=
 \frac1{8L}+\frac{\log(4L)-1+c/2}{16L^2}
            +O\!\left(\frac{(\log L)^2}{L^3}\right).
 \tag{2}
$$
对照[三种块大小的结果](adjacent.md)，有 $\mathcal A_+(\tau)/\mathcal A(\tau)\to1/2$。达到 (1) 的精度只需要两种块大小。单点之外的块大小约为 $1/(4\tau^2 L)$，按坐标计的总质量约为 $1/(4L)$。这里并未断言两种类型能在有限参数处精确达到上确界。

**下界。** 取大小 $1,n$ 的两种类型，质量 $a,p$，矩阵和整数选为
$$
 X=\begin{pmatrix}0&x\\x&1\end{pmatrix},\qquad
 n=\left\lceil\frac{p(ax^2+\tau)}{\tau^2}\right\rceil.
$$
则 $\operatorname{diag}(\tau/a,\tau n/p)-X$ 半正定。因 $\log n=D+O(\tau)$ 且 $f(\log n)\ge1+\log n$，代入定义即得下界。特别地，取 $p=1/(4L),x=1$ 即得 $1/(8L)+O(\log L/L^2)$。

## 2　只有单点与很大的类型能贡献主增益

沿用[原定义 (2)](scale.md)的 $p_i,n_i,X$，另要求 $X$ 逐项非负。令 $y_i=\log n_i,\ U=\operatorname{diag}(\sqrt{p_i/n_i})$，有 $\|UXU\|_{\rm op}\le\tau$。这是由于对称非负阵的谱半径等于最大特征值。将 $X_{ij}>1$ 的元素截成 1 只会提高目标，且范数约束仍成立。大小相同的类型可以合并。具体用原概率作条件平均来合并 $X$ 的行列，在 $UXU$ 上等于压缩到每一类内正比于 $(\sqrt{p_i})$ 的方向，故仍可行。$g$ 在 $[0,1]$ 上凹，目标不降。

每对的核记为
$$
 J_{ij}=f(y_i-y_j)g(X_{ij})-y_i-y_j\le c-2\min(y_i,y_j).
$$
目标为 $\tfrac12\sum p_i p_j J_{ij}$。取 $M=L/8$，$H=3L/2$。同时满足 $\min(y_i,y_j)\le M,\ \max(y_i,y_j)\le H$ 的正贡献至多是 $O(e^{-L/6})$，因为 $g(x)\le ex$，且
$$
 \sum_{i:\,y_i\le M}\sum_{j:\,y_j\le H}p_i p_j X_{ij}
 \le\tau\left(\sum_{y_i\le M}p_i n_i\sum_{y_j\le H}p_j n_j\right)^{1/2}
 \le e^{-3L/16}.
$$

两端都大于 $M$ 时 $J_{ij}<0$。若较小端不超过 $M$，较大端超过 $H$，但较小端不是单点，则
$$
 J_{ij}\le1-2\log2+O(L e^{-(H-M)})<0,
$$
由 $f(d)=d+1+O((1+d)e^{-d})$ 对 $d\ge0$ 成立。故只需保留单点类型 0 和满足 $y_j>H,\ J_{0j}>0$ 的类型 $j$。保留这些 $j$ 相互之间的**全部负贡献**，也包括自配对。其他负项可以略去。

记单点质量为 $a$，所留大类型总质量为 $p$，此时仅知 $a+p\le1$。其对单点的矩阵元素记作 $x_j=X_{0j}$。由 $J_{0j}>0$ 和 $1-g(x)\ge(1-x)^2/2$ 得 $1-x_j=O(L^{-1/2})$。先粗估原目标至多为
$$
 ap-(H-c/2)p^2+O(e^{-L/6}).
$$
只考虑不低于第 1 节具体下界的候选。令 $u=Lp$，则 $1/8-o(1)\le a u-(3/2-o(1))u^2$，故充分大的 $L$ 下必有
$$
 a\ge 3/4,\qquad 1/(10L)\le p\le1/L . \tag{3}
$$

## 3　把不同的 $x_j$ 归到一个数

在保留的大类型中按 $p_j/p$ 取期望。用 $x=x_j$ 表示随机变量，均值 $b=\mathbb E x$，记
$$
 R=\frac{\tau^2}{ap},\qquad Z=\frac{x_j^2}{n_j R},\qquad
 D(x)=-\log R+2\log x,\qquad w(x)=1-g(x).
$$
由 $UXU$ 单点行的平方和不超过 $\tau^2$，有 $\mathbb E Z\le1$。恒等式 $y_j=D(x)-\log Z$ 给出单点和大类型的贡献上界
$$
 ap\,\mathbb E\{1-w(x)(D(x)+1)+w(x)\log Z\}+O(e^{-L/6}). \tag{4}
$$

控制大类型内部时用到
$$
 f(d)\le c+2\log\cosh(d/2).
$$
令 $u=e^d\ge1$，由
$$
 f'(d)=\int_0^1\frac{(u-1/u)t}{(1+t/u)(1+tu)}\,dt
 \le\frac{u-1/u}{u+2+1/u}=\tanh(d/2)
$$
积分即可，分母比较来自 $(1-t)^2\ge0$。因而 $J_{jk}\le c+2\log((1/n_j+1/n_k)/2)$。用撇号表示独立同分布副本，则这一部分至多为
$$
 p^2\left\{c/2+\log R+
 \mathbb E\log\frac{Z/x^2+Z'/(x')^2}{2}\right\}. \tag{5}
$$
下面证明两个误差可以同时吸收。只在 (4)、(5) 的上界中把所有 $Z$ 同乘 $1/\mathbb E Z$。这两式的右边都随 $Z$ 增大而非减。以后用 $Z$ 表示换过的变量，故 $\mathbb E Z=1$。置 $V=\operatorname{Var}(x)$，
$$
 \Phi_0(t)=t-1-\log t,\qquad
 J=\mathbb E\Phi_0((Z+Z')/2).
$$
有
$$
 \begin{aligned}
 \mathbb E\log\frac{Z/x^2+Z'/(x')^2}{2}
 &\le -2\mathbb E\log x-\tfrac12 J+CV,\\
 \mathbb E[w(x)\log Z]&\le pJ/4+CV .
 \end{aligned}\tag{6}
$$
由凸性，$J\ge\mathbb E\Phi_0((Z+1)/2)$。

先证第一式。令 $r=(Z-Z')/(Z+Z')$，$d=\log(x'/x)$。左侧的对数分解为
$$
 \log((Z+Z')/2)-\log x-\log x'+\log(\cosh d+r\sinh d).
$$
最后一项关于 $d$ 的二阶导数至多 1，故不超过 $rd+d^2/2$。且有 $\mathbb E r^2\le C J$。确实只要 $Z,Z'$ 有一个落在 $[1/2,2]$ 以外，对应的 $\Phi_0((Z+1)/2)$ 或副本有统一的正下界。而两者都在该区间时，$r^2\le C((Z-1)^2+(Z'-1)^2)$，可由同一对 $\Phi_0$ 控制。用 $\mathbb E d^2\le C V$ 及柯西不等式即得第一式。

对第二式，令 $w_0=w(b)$。在 (3) 和 $1-x=O(L^{-1/2})$ 下，$0\le w(x),w_0\le C_1p$。对 $z>0$ 一致有
$$
 w(x)\log z\le w_0(z-1)+\frac p4\Phi_0((z+1)/2)
                      +\frac C p(w(x)-w_0)^2 .
$$
当 $z$ 超过只依赖 $C_1$ 的大常数时，$p\Phi_0/4$ 足以覆盖左侧。其余用 $\log z\le z-1$ 及 $(z-1)^2\le C\Phi_0((z+1)/2)$ 配方。因 $|w'|\le C/\sqrt L$ 在所用区间内成立，取期望即得第二式。

## 4　完成归约

对 $x$ 所在的区间，$w(x)(D(x)+1)$ 的二阶导数至少为 $L$。确实 $w''\ge1$，$D=2L+O(\log L)$，$D',D''$ 有界。于是把 $x$ 换成均值 $b$，(4) 中第一部分至少可扣除 $ap LV/2$。而 $-\mathbb E\log x\le-\log b+CV$。应用 (6)，$J$ 的总系数非正，$V$ 的正项被上述扣除覆盖，故原目标至多为
$$
 ap\{1-w(b)(D(b)+1)\}+p^2(c/2-D(b))+O(e^{-L/6}).
 \tag{7}
$$
该式至少要能达到第 1 节下界，故 $1-w(b)(D(b)+1)$ 有统一正下界。把 $a$ 增至 $1-p$ 时 $D(b)$ 至多增加常数，$w(b)=O(1/L)$，主式对 $a$ 的偏导
$$
 p\{1-w(b)(D(b)+1)\}-p w(b)-p^2/a
$$
始终为正。代 $a=1-p$ 即得 (1)。

最后，固定 $p$，用 $1-g(x)\ge(1-x)^2/2$ 及 $-\log x\le2(1-x)$，可知 $F_L(p,x)$ 比 $F_L(p,1)$ 至多高 $O(p^3/L)=O(L^{-4})$，且最优 $x=1-O(L^{-2})$。在 $x=1$ 时有
$$
 F_L(p,1)=p-2Lp^2+p^2(c/2-1-\log(p(1-p))).
$$
前两项在 $p_0=1/(4L)$ 最大，末项在 (1) 的范围内导数为 $O(\log L/L)$。配方知代入 $p_0$ 的损失为 $O((\log L)^2/L^3)$ 且最优 $p=p_0+O(\log L/L^2)$。代回即为 (2) 和所述的大小与质量。
