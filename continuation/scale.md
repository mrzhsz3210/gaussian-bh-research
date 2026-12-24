# 半正定约束何时改变全零超额的下一项

**未发布研究稿，待独立数学审查。** 延续[联合极限](moving.md)的全零模型。本章把对数主项之后的有界项写成一个与 $q,K$ 无关的优化问题，并求出一个简单分组方案保持最优的精确区间。文中的 1160 是改进这一方案时用到的块大小，与混合严格反例的最小维数无关。

## 1　结论

沿用 $t=Q^{-1}(q),T=t^2,B=\log K$，现要求 $q\downarrow0,\ K\to\infty,\ B^2=o(T)$。记
$$
 \tau=2T/K,\quad c=4\log2,\quad g(x)=x e^{1-x},\quad
 f(y)=e^{-y}(1+e^y)^2 H(1/(1+e^y))
$$
其中 $H$ 为二元熵。$f$ 为偶函数，$f(0)=c$，在非负轴递增，且 $1\le f(y)-|y|\le c$。有
$$
 \boxed{\quad \frac{4eT}{q^2}(s_K(q)-q)
      =B+1-\log2+\mathcal A(\tau)+o(1).\quad} \tag{1}
$$

**定义。** 取任意有限个类型 $i$，概率 $p_i>0$ 满足 $\sum p_i=1$，大小 $n_i$ 是正整数，允许不同类型大小相同。令 $y_i=\log n_i$，取实对称矩阵 $X$，连对角元也作为自由变量。定义
$$
 \begin{aligned}
 \mathcal A(\tau)=\sup \ &\frac12\sum_{i,j}p_i p_j f(y_i-y_j)g(X_{ij})-\sum_i p_i y_i,\\
 &\operatorname{diag}(\tau n_i/p_i)-X\succeq0 .
 \end{aligned}\tag{2}
$$
每个类型表示很多个同样大小的重复块，$X_{ii}$ 用于该类型里两个不同的块。把左边第一项和第二项合并时记
$$
 J_{ij}=f(y_i-y_j)g(X_{ij})-y_i-y_j\le c-2\min(y_i,y_j).
 \tag{3}
$$
故 $\mathcal A$ 至多为 $c/2$。以下证明它非降、连续，$\mathcal A(0)=0$。令 $\mathcal A(+\infty)=c/2$。

**两处变化。** 一个大块占一半左右的坐标，另一半全为单点，给出基准 $\mathcal A_0(\tau)=(c/2)g(\min(1,\tau))$。存在常数
$$
 0.2741983787540<\tau_*<0.2741983787541
$$
使
$$
 \mathcal A(\tau)=\mathcal A_0(\tau)\quad(\tau\ge\tau_*),\qquad
 \mathcal A(\tau)>\mathcal A_0(\tau)\quad(0<\tau<\tau_*).
 \tag{4}
$$
当 $\tau\ge1$，(1) 恢复了[先固定维数的两项结果](https://github.com/mrzhsz3210/gaussian-bh-research/blob/v1.4.0/research/next/audit/partition_limit.md)中的 $B+1+\log2$。当 $\tau_* \le\tau<1$，最优的单点间负相关要缩小。再往下，允许一些单点变成重复块就能改善有界项。当 $T/K\to0$，有界项趋于 $1-\log2$。本章未给出 $0<\tau<\tau_*$ 整段上的闭式取值。

## 2　优化问题的连续性

半正定约束随 $\tau$ 增大而放宽。只用 $n_1=p_1=1$，取 $X_{11}=\min(1,\tau)$ 即得基准下界，且 $\tau\ge1$ 时已达上界。因 $g(x)\le ex$、$g(x)\le1$、$0\le f(y)-c\le |y|$，有
$$
 J_{ij}\le ce X_{ij}-2\min(y_i,y_j).
$$
只需考虑目标非负的候选。置 $P(v)=\sum_{y_i>v}p_i$，由 (3) 得 $\int_0^\infty P(v)^2\,dv\le c/2$，故 $P(v)\le\sqrt{c/(2v)}$。只在 $y_i,y_j\le M$ 的主子阵上用上一个显示式，将半正定约束对向量 $(p_i)$ 求二次型，其余配对直接用 (3)，得
$$
 0\le\mathcal A(\tau)\le (ce/2)\tau e^M+c\sqrt{c/(2M)} .
$$
先令 $\tau\to0$ 再令 $M\to\infty$ 即得零点的值与连续性。

固定 $\tau>0$。从左侧连续是因为对每个有限方案，可把 $X$ 乘以新参数与原参数的比值。为从右侧证明，取 $\tau'\ge\tau$ 处的任一非负值方案，固定大数 $M>1$。可选 $M\le R\le M^2$ 使
$$
 R P(R)^2\le c/(2\log M).
$$
这由在该区间对 $P^2$ 积分得到。删去 $y_i>R$，余下质量 $m=1-P(R)$，概率改为 $p_i/m$，矩阵改为原主子阵乘 $\lambda=m\tau/\tau'$，即为 $\tau$ 处可行方案。删去的 $J$ 项连同 $1/2$ 的因子合计至多 $cP(R)$。由 $g(\lambda x)\ge\lambda g(x)$，保留部分在缩小矩阵时的损失至多为
$$
 (1-\lambda)\left(c/2+\sum_{y_i\le R}p_i y_i\right)
 \le (1-\lambda)(c/2+\sqrt{Rc/2}).
$$
最后一步用 $\int_0^R P$ 和柯西不等式。缩小后未重新归一的目标至多为 $m^2\mathcal A(\tau)$。对固定 $M$ 让 $\tau'\downarrow\tau$，上述损失上极限为 $O(1/\sqrt{\log M})$，然后令 $M\to\infty$。这既证明右连续，也避免了对方案个数或块大小给出先验限制。

## 3　给定方案怎样变成相关阵

沿任一 $\tau\to\tau_0\in[0,+\infty]$ 的路径证明 (1)。$\tau_0=0$ 时直接使用[上一章第 5 节](moving.md)的大块和单点，其有界项为 $1-\log 2$。其余情形取 $0<\tau'<\tau_0$，在 (2) 选一个固定的有限可行方案。对每个类型安排 $N_i=\lfloor Kp_i/(2n_i)\rfloor$ 个大小 $n_i$ 的块。其余坐标合成一个大块，大小 $K/2+O(1)$。

大块代表记为 $U$。其他各块的代表取
$$
 -U/T+\sqrt{1-T^{-2}}\,V_{ir}\quad (1\le r\le N_i),
$$
其中 $V$ 与 $U$ 独立，$V$ 的不同坐标间相关指定为 $-X_{ij}/T$，包括 $i=j$ 而 $r$ 不同的情形。此阵在每一类型内和为零的子空间上有特征值 $1+X_{ii}/T$。在各类型为常数的子空间上，经正的对角合同变换，其半正定条件为
$$
 \operatorname{diag}\big((T+X_{ii})/N_i\big)-X\succeq0.
$$
因为对角项最终严格大于 $\tau' n_i/p_i$，所以模型合法。引入 $U$ 后，小块之间的 $-T\rho_{ij}$ 为 $X_{ij}+o(1)$，大块和各小块的 $-T\rho$ 为 1。

前章式 (6) 的有界区间可由 $[-2,2]$ 换成任一固定紧区间，直接使用同一个展开。由该章式 (4) 的余项界，$eT(s_K-q)/q^2$ 的下界可按组对相加，误差 $o(1)$。跨大小块的项为
$$
 \frac14\left(B-\log2+1-\sum_i p_i y_i\right)+o(1)
$$
这里 $f(y)-|y|\to1$ 且 $B^2/T\to0$。小块之间给出 $\sum_{i,j}p_i p_j f(y_i-y_j)g(X_{ij})/8+o(1)$，相同的实际块没有自配对，其修正为 $O(1/K)$。合并后对方案取上确界，再让 $\tau'\uparrow\tau_0$。由连续性得到 (1) 的下界。

## 4　任意最优分拆给不出更高的有界项

现在从[上一章式 (9)](moving.md)出发，$a_i$ 为每个实际块的大小，$u_i=\log a_i,\ w_i=a_i/K$。用 $X$ 表示该章的矩阵，满足 $TI-X\succeq0,\ X_{ii}=0$。记
$$
 S=\sum_{i<j}w_iw_j f(u_i-u_j)g(X_{ij}).
$$
下界给出 $S\ge B/4-O(1)$。由 (3) 中使用的 $f$ 上界和分层积分，令 $p(v)=\sum_{u_i>v}w_i$，有
$$
 \int_0^B (p(v)-1/2)^2\,dv=O(1).
$$
$p$ 非增，所以 $|p(v)-1/2|\le C/\sqrt{\min(v,B-v)}$。沿用[分拆常数的积分方法](https://github.com/mrzhsz3210/gaussian-bh-research/blob/v1.4.0/research/next/audit/partition_limit.md)，将 $u_i\le B/2$ 的块称为小块，质量 $a$，其余为大块，质量 $b=1/2+\delta$，则 $\delta=O(B^{-1/2})$。记
$$
 \begin{aligned}
 A(v)&=\sum_{i\ {\rm 小},\,u_i>v}w_i,& U&=\int_0^{B/2} A(v)\,dv,\\
 z_i&=-\log(w_i/b)\quad(i\ {\rm 大}),&
 D(v)&=\sum_{i\ {\rm 大},\,z_i>v}w_i,\qquad V=\int_0^{B/2} D(v)\,dv.
 \end{aligned}
$$
$U=\sum_{\rm 小} w_i u_i,\ V=\sum_{\rm 大} w_i z_i$。取 $M=B^{1/4}$，有 $A(M),D(M)=o(1)$。第一条用 $p(M)-b$，第二条用 $b-p(B+\log b-M)$。

**小块内部。** 从内部总和中减去 $aU$，得到 (3) 的 $J$ 形式，使用权 $w_iw_j/2$，对角项也计入，因为 $g(0)=0$。保留 $u_i,u_j\le M$，其总质量参数为 $a_0=\sum_{u_i\le M}w_i\to1/2$。以每个保留下来的实际块作为一个类型，$p_i=w_i/a_0,\ n_i=a_i$。则
$$
 \frac{T}{K a_0}\frac{n_i}{p_i}=T.
$$
所以原主子阵满足 (2)。删去的配对中，(3) 的常数项合计 $o(1)$，负的最小值项至少可扣掉 $\int_M^{B/2}A(v)^2\,dv$。因此
$$
 S_{ss}\le aU+a_0^2\mathcal A(T/(K a_0))
                  -\int_M^{B/2}A(v)^2\,dv+o(1).
 \tag{5}
$$

**大小块之间。** 用 $g\le1$。除质量 $O(B^{-1/2})$ 的块外，小块 $u_i\le B/4$，大块 $u_i>3B/4$，由 $p$ 在两个四分位点的估计可知。故把 $f(y)-|y|$ 换成 1 的总误差是 $o(1)$。对 $|y|$ 部分不作截断，直接相加得
$$
 S_{sb}\le ab(B+1+\log b)-aV-bU+o(1). \tag{6}
$$

**大块内部。** 再用 $g\le1$。置 $\beta_i=w_i/b$，$F_i(x)=(\beta_i+x)\log(1+x/\beta_i)$。有
$$
 S_{bb}\le bV-b^2\sum_i\beta_i E_i,\qquad
 E_i=z_i-\sum_{j\ne i}F_i(\beta_j)\ge0.
$$
第一式由展开熵直接得到。第二式用 $F_i(0)=0$、凸性及 $F_i(1-\beta_i)=z_i$。另有 $F_i(\beta_j)\le\beta_j((z_i-z_j)_++3)$。若 $\beta_j\le\beta_i$，用 $\log(1+x)\le x$。否则令 $x=\beta_i/\beta_j\le1$，用 $(1+x)\log(1+x)-x\log x<3$。由此 $E_i\ge\sum_j\beta_j\min(z_i,z_j)-3$。只在 $z_i>M$ 时使用后者，扣去的常数误差至多 $3bD(M)=o(1)$，从而
$$
 S_{bb}\le bV-\int_M^{B/2}D(v)^2\,dv+o(1). \tag{7}
$$

合并 (5) 至 (7)。除 $B/4+ab(1+\log b)+a_0^2\mathcal A(T/(K a_0))$ 外，剩余上界为
$$
 -\delta^2 B-2\delta U+2\delta V-\int_M^{B/2}(A^2+D^2)\,dv+o(1).
$$
$[0,M]$ 上的两线性项合计为 $O(M|\delta|)=o(1)$，其余部分用 $\pm2\delta z-z^2\le\delta^2$。再用 $a_0,b\to1/2$ 和连续性即证 (1)。该论证保留了半正定约束，即使小块个数远超过 $T$ 也适用。

## 5　用一个标量检验基准是否最优

以下仅需分析 $0<\tau<1$。置
$$
 s=cg'(\tau),\qquad b(\tau)=c g(\tau)-s\tau/2
                   =c g(\tau)(1+\tau)/2 ,
$$
以及对 $n\ge2$ 定义
$$
 D_n(\tau)=\max_{0\le x\le1}
 \left\{ f(\log n)g(x)-\frac{s x^2}{2\tau n}\right\}
 -\log n-b(\tau). \tag{8}
$$
括号内的函数严格凹，唯一最大点 $x_n$ 在 $(0,1)$。注意本节的 $s,b,D_n$ 都是优化问题中的数值。

若 $D_n(\tau)>0$，两种小块类型就能提高基准。取大小 $1,n$，概率 $1-\epsilon,\epsilon$。令
$$
 X_{22}=1,\quad X_{12}=X_{21}=x_n,\quad
 X_{11}=\frac{\tau}{1-\epsilon}
       -\frac{x_n^2}{\tau n/\epsilon-1}.
$$
对充分小的正 $\epsilon$，(2) 的余矩阵半正定且行列式为零。目标在 $\epsilon=0$ 的右导数正好为 $D_n(\tau)$。因此这是一条严格改进方向。

对 $n\ge14,\ 0.27\le\tau\le1$，由最大点条件和连续延拓，
$$
 D_n'(\tau)=\frac{c e^{1-\tau}}2(1+\tau-\tau^2)
                \left(\frac{x_n^2}{n\tau^2}-1\right)<0. \tag{9}
$$
记 $\tau_*$ 为 $D_{1160}$ 在这一段的唯一零点。第 7 节验证了两侧符号和夹逼区间。由 (9)，当 $0.27\le\tau<\tau_*$ 就取 $n=1160$。对 $0<\tau<0.27$，令 $n\to\infty$，在 (8) 中取 $x=1$ 即知 $D_n$ 的下极限至少为 $1-b(\tau)>0$，因为 $b$ 递增且 $b(0.27)<1$。这证明 (4) 的严格部分。

## 6　排除多种类型联手提高基准

令 $\tau_*\le\tau<1$。给每个大小 $n$ 一个系数
$$
 l_n=\begin{cases}
 n^{-1/2},&1\le n\le13,\\
 x_n/(\tau n),&n\ge14.
 \end{cases}
$$
则 $0<l_n\le1$，且 $n\ge14$ 时 $l_n\le\tau$。令 $C_{mn}=f(\log(m/n))$ 并置
$$
 \begin{aligned}
 H_{mn}&=\max_{x\in\mathbb R}\{C_{mn}g(x)-s l_m l_n x\},\\
 E_{mn}&=H_{mn}+\frac{s\tau}2(m l_m^2+n l_n^2)
                    -\log(mn)-c g(\tau).
 \end{aligned}
$$
因为 $0\le s l_m l_n\le c e\le C_{mn}e$，最大点可取在 $[0,1]$。确实 $g'$ 在负轴不小于 $e$，而在 $x>1$ 为负。

若每个 $E_{mn}\le0$，就有 (4) 的上界。将 $C_{mn}g(X_{ij})\le H_{mn}+s l_m l_n X_{ij}$ 用于 $m=n_i,n=n_j$，再将 (2) 的半正定不等式作用于向量 $(p_i l_{n_i})_i$，即有
$$
 \sum_{i,j}p_i p_j l_{n_i}l_{n_j} X_{ij}
 \le\tau\sum_i p_i n_i l_{n_i}^2 .
$$
按 $p_i p_j/2$ 求和恰得基准。此处 $X$ 的各项可为任意实数，没有对不同类型的共同使用作限制。

$E_{11}=0$，由 $x=\tau$ 取到。对 $n\ge14$，由 $C_{n1}g'(x_n)=s x_n/(\tau n)$ 知 $E_{n1}=D_n(\tau)\le0$，用 (9) 及第 7 节。对 $1\le m\le n\le13$，第 7 节给出有限核验。最后若 $n\ge14,\ m\le n$，用 $C_{mn}\le C_{1n}$、$g\ge0$ 在 $[0,1]$ 成立及 $l_n\le\tau$ 得
$$
 H_{mn}\le H_{1n}+s l_n(1-l_m)
       \le H_{1n}+s\tau(1-l_m).
$$
在 $H_{m1}$ 中取 $x=\tau$，由 $C_{m1}\ge c$ 得 $H_{m1}\ge H_{11}+s\tau(1-l_m)$。相加即 $E_{mn}\le E_{1n}+E_{m1}\le0$。这一步使单独加入一种类型的导数检验足以控制全部有限方案。

## 7　怎样验证转折点的整数与区间

[程序](boundary.py)用 Arb 在 128 与 192 位精度下检验下列不等式。分别见[普通档](logs/boundary.txt)和[加密档](logs/boundary-fine.txt)。

* 在 $0.2741983787540$ 与 $0.2741983787541$ 处，$D_{1160}$ 分别严格为正与负。其余 $14\le n<16384$ 共 16369 个整数在左端全部严格为负，统一上界为 $-22927/10^{14}$。
* 对 $n\ge16384$，由 $\log(1+1/n)\le1/n$ 得 $f(\log n)-\log n\le1+(\log n+2+1/n)/n$。右侧递减，起点已小于左端处的 $b$。
* 对 $1\le m\le n\le13$ 且 $n>1$，$E_{mn}=H_{mn}-\log(mn)-c\tau g(\tau)$。在 $[0.27,1]$ 用宽 $1/100$ 或 $1/200$ 的格。$H_{mn}$ 随 $\tau$ 非减，扣项 $\tau g(\tau)$ 也非减，故分别用右端和左端。普通档共 6570 格，加密档 13140 格。
* 另用 381843 个带权箱号情形直接核对[前章](moving.md)的双块修正。此项只检验离散恒等式。

所有一维最大值形如 $F(x)=C g(x)-r x-bx^2/2$，$x\in[0,1]$，$b,r\ge0$。在任一点 $v$，$F''\le-(C+b)$ 给出
$$
 F(v)\le\max F\le F(v)+\frac{F'(v)^2}{2(C+b)} .
$$
浮点运算只负责挑一个二进有理数 $v$。即使选择有误，上式仍由区间算术验证。有限程序不代替联合极限、相关阵构造和优化归约的数学审查。
