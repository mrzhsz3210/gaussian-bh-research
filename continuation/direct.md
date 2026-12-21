# 首项的另一条证明，只用一个尺度的标签

**未发布研究稿，等待独立核查。** 本章直接给出沿任意路径的首项下界，不使用树形构造、多投影估计或对两个参数的分区。与[上一章](sparse.md)相比，本章误差较大，但可单独审阅。仍记 $M=\min(\log K,\log(1/q))$。当 $M\to\infty$ 时，

$$
 \boxed{\displaystyle
 \frac{g_K(q)}q\ \ge\
 M-O\big(M^{2/3}(\log M)^{1/3}\big).}\tag{1}
$$

这里 $g_K$ 要求正定、真零间严格正相关、每项备择为自身坐标的实解析严格递增函数且处处介于 0 和 $\Phi$ 之间。配合[维数上界](schedule.md)和[公开版第 6 节](https://github.com/mrzhsz3210/gaussian-bh-research/blob/v1.4.0/certificates/advance/smooth/proof.md)的水平上界，即可得到与上一章相同的比值极限。本章中 $M$ 既决定组数，也决定把条件高斯波动放到什么尺度。

## 1　共同量和独立的表格

令 $Q=1-\Phi$，$x=Q^{-1}(q)$。取

$$
 \begin{gathered}
 \delta=(10^{12}\log M/M)^{1/3},\quad \epsilon=\delta/10,\quad
 \alpha=1+2\delta,\quad\beta=1+\delta,\\
 r=\lfloor e^{(1-4\delta)M}\rfloor,\quad A=\log r,\quad
 P=r/M,\quad n=\lfloor K/(r+P)\rfloor,\quad\lambda=rn/K,\\
 h_*=10^6\delta^{-2}\log M,\quad d=\lfloor A/h_*\rfloor,\quad
 h=A/d,\quad m=\lceil e^{\beta h}\rceil .
 \end{gathered}
$$

以下只对充分大的 $M$ 使用，特别是 $\delta<0.01$。由 $q\le e^{-M}$ 与 Mills 界，$x^2\ge 2M-O(\log M)>2\alpha A$。另有 $n\ge e^{3\delta M}$、$\lambda=1-O(1/M)$ 和 $h_*\le h\le2h_*=2\cdot10^{-6}\delta M$。

取相互独立的正态量 $G\sim N(0,x^2-2\alpha A)$ 和 $V_{lt}\sim N(0,2\alpha h)$，其中 $1\le l\le d,\ 1\le t\le m$。每片叶子在每个位置独立均匀抽一个标签 $a_{il}$，与所有正态量独立。第 $i$ 片叶子配 $n$ 个完全相同的真零值

$$
 U_i=Q(X_i),\qquad X_i=\frac{G+\sum_{l=1}^d V_{l,a_{il}}}{x}.
$$

固定任何标签后，所有 $X_i$ 都是标准正态量且两两正相关。下面的期望包括标签分配，最后再固定它们。

给定 $qn/K\le U_i\le q$ 中的一个值，记 $X_i=y$。和[公共坐标证明](sparse.md)一样，$x\le y\le x+(A+1)/x<1.6x$。这是因为 $-\log(n/K)=A-\log\lambda\le A+1$，而正态上尾反函数对负对数概率的导数不超过 $1/x$。固定本片叶子的标签，暂不揭示各格的取值。给定这些标签与 $X_i=y$，选中小项的均值为 $2\alpha h y/x$，方差至多 $2\alpha h$，未选中的小项仍相互独立且保持原分布。记 $a=2\alpha-\epsilon$。除去 $O(M^{-10})$ 的条件概率，同时有

$$
 \begin{aligned}
 &|V_{l,a_{il}}-2\alpha h y/x|<\epsilon h,\quad
 ah<V_{l,a_{il}}<4h,\\
 &V_{lt}<ah\quad(t\ne a_{il}),\qquad
 -4A<G-x^2<0.
 \end{aligned}\tag{2}
$$

选中格的偏差尾指数至少 $\epsilon^2 h/(4\alpha)>100\log M$。未选格每个位置的并集界为 $2\exp\{(\beta-a^2/(4\alpha))h\}$，其中 $a^2/(4\alpha)\ge\alpha-\epsilon$。公共量的界由 $G-x^2=x(y-x)-\sum_l V_{l,a_{il}}$ 直接得到。

## 2　竞争叶子的数目随门槛增长得足够慢

给定 $U_i\le t\le q$，记 $z=Q^{-1}(t)$、$\Delta=\log(t/U_i)$，$N(t)$ 为其他叶子中真零值至多为 $t$ 的叶子数。此时再固定本叶所选各格的具体值，要求它们满足 (2) 首行。在给定这些值、标签和 $y$ 后，其他叶的标签分配仍服从原分布。以下尚未限制未选格。

另一片叶子和本叶在指定位置有相同标签，这些位置总大小为 $s$。恰好这一种重合方式的概率至多 $e^{-\beta s}$。写 $W=2\alpha(A-s)/x^2\in[0,1)$。给定重合方式，另一叶的上尾正态量有条件方差 $W$，条件均值至多

$$
 (1-W)y+\epsilon(A-s)/x.
$$

这由从 $xy$ 中减掉所有将被替换的小项，再用独立新格补上得到。若 $W>0$，乘以叶子数和重合概率，达到 $z$ 的期望数的对数至多

$$
 A-\beta s
 -\frac{[Wy-(y-z)]_+^2}{2W}
 +2\epsilon(A-s).
$$

最后一项放宽均值误差，因 $[Wy-(y-z)]_+\le Wy$ 且 $y/x<2$。这里有两个简单的比较，

$$
 \frac{[Wy-(y-z)]_+^2}{2W}\ge
 \frac{Wy^2}{2}-\frac{y^2-z^2}{2},
 \qquad \frac{y^2-z^2}{2}\le\Delta .
$$

第一式在正部非零时展开平方，否则由 $z\le(1-W)y$ 得出。第二式对 $\phi(u)/Q(u)\ge u$ 从 $z$ 积分到 $y$。再用 $y\ge x$，刚才的期望数对数至多

$$
 \Delta-(\beta-1)s-(\alpha-1-2\epsilon)(A-s)
 \le\Delta-\delta A.
$$

$W=0$ 时直接用 $A-\beta A$ 即可。所有重合方式至多 $2^d=e^{o(\delta A)}$ 种。因此对任意预定的 $O(M^2)$ 个门槛，在不小于 $U_i$ 的那部分上，用 Markov 不等式和并集界得到

$$
 N(t)\le\exp(\Delta-\delta A/2).\tag{3}
$$

额外损失的条件概率为 $O(M^{-10})$。此后将 (2)、(3) 的失败概率相加即可。

## 3　按预设秩配置备择

从 $k_0=n$ 起取 $k_{j+1}=k_j+\lceil k_j/M\rceil$，直至 $k_J$ 为不超过 $nP/(1+1/M)$ 的末项。置 $t_j=qk_j/K$，并取 $t_{J+1}=1$。相邻对数步长在 $[1/(2M),2/M]$ 内，共 $O(M^2)$ 段。对 (3) 使用的门槛为 $q$ 及所有 $\min(2t_j,q)$。

每个 $j=1,\ldots,J$ 的新备择要么取值 $t_j$，要么取值 $t_{j+1}$，后一种称为当前缺失。对一个变量 $v$ 和下上限 $(l,u)$，安排 $F(u)$ 批备择，其中

$$
 F(v)=\lfloor M^4[\min(v,u)-l]_+\rfloor,\qquad
 w_j=\lfloor k_j e^{-10h}\rfloor
$$

是缺失批数和每批的项数。第 $p$ 批在 $v\ge l+p/M^4$ 时缺失。对 $G-x^2$ 使用 $(-4A,0)$，对每个 $V_{lt}$ 使用 $(ah,4h)$。由 (2)，实际缺失批数 $D_*$ 有

$$
 M^4\{xX_i-x^2+(4-a)A\}-(d+1)
 \le D_*\le M^4\{xX_i-x^2+(4-a)A\}.\tag{4}
$$

记 $z_j^*=x\{Q^{-1}(t_je^{-3/M})-x\}$。到本步为止安排的备择总数取为 $k_j-n+O_j$，其中

$$
 O_j=w_j\left\lceil M^4\{z_j^*+(4-a)A\}\right\rceil .
$$

每一步只添加和上一步的差，放完上述批次后，用常值 $t_j$ 填足。$F(u)$ 和 $O_j/w_j$ 都是 $O(M^5)$，小项共至多 $2M e^{\beta h}$ 格，故计数项及补入数均为 $o(k_j/M^2)$。这比相邻秩差小，且 $w_j\ge k_j e^{-10h}/2$，因为 $k_j\ge n$。最后 $k_J+O_J\le nP\le K-rn$。多余的名额取常值 1。

所有备择再与各自标准化坐标的 $\Phi$ 变换取小，常值项分配给标准化的 $G$。给定 $X_i=y$，各标准化坐标均值非负且方差至多 1。取小使任一项提前通过的条件概率至多 $(1+dm)q=O(M^{-10})$，这里只按坐标数求并集界。仍然每个备择只用自己的一个高斯坐标。

## 4　目标秩、后续门槛和积分

若 $t_{j_0-1}<U_i\le t_{j_0}$，由 (4)，目标秩处缺失数至多 $O_{j_0}$。该叶的 $n$ 个真零通过，故目标秩可行。若 $\log(t_j/U_i)\ge5/M$，有 $xX_i-x^2-z_j^*\ge1/M$，这是因为 $xQ(z)/\phi(z)>1/2$ 在 $[x,x+(A+2)/x]$ 上成立。由 (4)，缺失数至少为 $O_j+w_j$。

取 $k_j\le R<k_{j+1}$ 的整数秩，末段暂取到 $2k_J$。通过的外叶真零至多 $nN(\min(2t_j,q))$ 个，因 $k_{j+1}\le2k_j$。对 $j\ge j_0$，(3) 及 $U_i\ge qn/K$ 给出

$$
 nN(\min(2t_j,q))\le2k_j e^{-\delta A/2}<w_j .
$$

其余通过项至多 $k_j+O_j-w_j D_*$ 个，因为此前缺失的项已补齐，以后的备择还不能通过。故从 $j_0+10$ 起，所有这些秩都不可行。若 $R>2k_J$，用 (3) 在 $q$ 处给出 $N(q)\le e^{A+1-\delta A/2}=o(P)$，再加上全部安排的备择和本叶的 $n$ 个真零，也不足 $R$。这也说明，若最后一段在前十段内，末秩至多为 $k_J+O_J+2k_J e^{-\delta A/2}$。

所以在保留事件上，实际末秩介于 $k_{j_0}$ 和 $(1+O(1/M))k_{j_0}$ 之间。对 $U_i$ 按各个区间积分，再对叶子求和，

$$
 \begin{aligned}
 \frac{\mathbb E_{\rm labels}\mathrm{FDR}}q
 &\ge(1-O(1/M))\lambda
   \sum_{j=1}^J\frac{k_j-k_{j-1}}{k_j}\\
 &\ge \log P-O(1)
 = (1-4\delta)M-\log M-O(1).
 \end{aligned}
$$

第二步用 $\log(k_J/n)=\log P+O(1/M)$ 和相邻对数步长的平方和为 $O(1)$。最后固定一套达到平均下界的标签，再用[正定与实解析逼近](blocks.md)，得到 (1)。
