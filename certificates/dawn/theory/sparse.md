# 备择很少时，最坏错误发现率的一阶项退回到全零量级

## 结论

沿用[联合增长研究稿](../../night/dimension/paper.md)的单侧高斯模型。为方便把所有高斯坐标取反，真零为 $\bar\Phi(X_i)$，备择为自身标准高斯坐标 $Y_j$ 的非增 Borel 函数。设 $K=n+s$，真零数 $n$，备择数 $s\ge1$，水平 $q$，$h=q/K,\ a=nh$。允许相关矩阵奇异或随参数改变。$f$ 表示在这些限制下取 FDR 上确界，$g$ 还要求正定、真零间严格正相关、严格单调解析备择逐点小于其真零变换。

**定理。** 若 $n\to\infty,\ q\to0$，且
$$
 s^2\log(2s)=o(\sqrt{\log n}),
$$
则
$$
 g_{n,K}(q)\sim f_{n,K}(q)\sim a\sim q .
$$
不对 $q$ 趋零的速度加限制。这个结论只给一阶项，不能据此判断 $f_K(q)=s_K(q)$，其中 $s_K$ 为全零上确界。

例如 $s\to\infty,\ n=\lceil\exp(s^5)\rceil,\ q=1/s$。这时 $M=\min(s,1/a)=s$，上述定理给 $f_{n,K}/(a\log M)\to0$。因此[规定真假数目的联合极限](../../night/dimension/counts.md)中的增长限制不能直接删去。该例对原高斯逐坐标模型本身成立，即使不要求备择严格占优也成立。

## 1　秩的分割

下界很直接。取独立的均匀真零及恒为 1 的备择，得到真零样本在水平 $a$ 的通常独立 Simes 拒绝概率 $a$。要求逐点占优时，把所有备择改成同一个独立均匀值，仅计它大于 $q$ 的情形，给 $(1-q)a$。将各备择乘以 $1-\varepsilon$，再把相关阵与一个正定等正相关阵按 $\varepsilon$ 混合，令 $\varepsilon\downarrow0$。极限中每个坐标命中某一固定门槛的概率为零，故 FDR 收敛。由此得到 $g$ 的下界。

令 $N=\log n$。取整数 $T\ge2$ 使
$$
 s=o(T),\qquad T^2\log(2T)=o(\sqrt N).
$$
例如可取 $T=\lceil s\,(\sqrt N/[s^2\log(2s)])^{1/4}\rceil$。设 $\alpha=a/(1-s/T)$，则 $\alpha\to0,\ \alpha\sim a,\ T<K$ 且 $\alpha\ge q$。充分大 $n$ 时 $z=\bar\Phi^{-1}(Th)$ 满足 $z^2\ge N$，这是因为 $Th\le T/n$，而 $\bar\Phi(\sqrt N)$ 至少为常数乘 $n^{-1/2}/\sqrt N$。

使用[全零记录证明](../../../research/next/records2/proof.md)第 2 至 6 节，以 $n,\alpha$ 替代该文的 $K,q$。这里真零都是单侧，故各方向权重系数均为 1。记
$$
 L=\log(1/\alpha),\quad \delta=(\alpha L^2)^{1/3},\quad \kappa=1/\delta,\quad
 A=e^{-2\delta}/\alpha,\quad B=e^{-\delta}/\alpha,\quad
 w(v)=\min(v^{-\delta},v^{-\kappa}).
$$
只保留满足 $t_j=\alpha e^{-j\delta}\ge Th$ 的网格点，从 $j=0$ 开始。定义
$$
 D_j=\frac1{nt_j}\sum_{i=1}^n w(P_i/t_j),\qquad
 \mathcal H_u=\{\max_jD_j\ge u\},\quad A\le u\le B.
$$
若实际 BH 的拒绝数 $R\ge T$，则至少 $R-s$ 个真零通过 $Rh$。取不小于 $Rh$ 且最接近它的网格点，有
$$
 D_j\ge\frac{R-s}{n e^\delta Rh}\ge B.
$$
所以每个 $u\in[A,B]$ 都有 $\mathcal H_u^c\subset\{R<T\}$。对下式的右端在 $[A,B]$ 上均匀取平均
$$
 \mathrm{FDR}\le \Pr(\mathcal H_u)+\mathbb E[\mathbf1_{\mathcal H_u^c}\mathrm{FDP}].\tag{1}
$$
下面把两项合在同一份概率预算内，避免分别估计带来系数 2。

## 2　大秩与小秩共用同一个条件样本

固定真零 $i$。把其他真零和所有备择潜变量写成对 $X_i$ 的回归，残差向量独立于 $X_i$，允许各残差相关和退化。给定 $v>0$，对全部 $j$ 用同一残差向量，令锚点 $X_i$ 等于 $\xi_j=\bar\Phi^{-1}(t_jv)$，忽略 $t_jv\ge1$ 的项。$D_j(\xi)$ 表示在锚点为 $\xi$ 的整组样本上计算的分数。

具体地，令 $z_j=\bar\Phi^{-1}(t_j)$。在网格点 $j$，称 $k$ 属于中段若
$-z_j^2/4\le\log(t_j/P_k)\le z_j^2$。
称 $i$ 有效，若它在中段且
$$
 \sum_{k\ {\rm 在中段}}(\operatorname{corr}(X_i,X_k))_+ w(P_k/t_j)
 \ge \alpha nt_j A/z_j^2 .
$$
令 $I_j$ 是 $[A,B]$ 中所有满足下述条件的高度 $u$ 所成的集合。样本取 $\xi_j$，$i$ 有效，且 $j$ 是按从 0 开始的顺序首个满足 $D_j\ge u$ 的下标。定义
$$
 H_i(v)=\frac{1}{B-A}\sum_j|I_j|.
$$
由[记录证明第 3 节](../../../research/next/records2/proof.md)，除去概率 $O(\alpha\delta)$ 的一个事件，凡 $D_j\ge A$，有效项的权重总和至少为 $(1-3\delta)nt_j A$。该事件界对网格的任一子集仍成立。在 (1) 的平均中按首达下标拆分第一项，用变量替换 $P_i=t_jv$，得到
$$
 \frac1{B-A}\int_A^B\Pr(\mathcal H_u)\,du
 \le O(\alpha\delta)+\frac1{(1-3\delta)A}
       \frac1n\sum_i\int_0^\infty w(v)\mathbb E H_i(v)\,dv.\tag{2}
$$
对 $0<v<1$，再用同一残差，给每个 $1\le r<T$ 配置 $\zeta_r=\bar\Phi^{-1}(rhv)$。令
$$
 C_i(v,u)=\#\{r<T:R(\zeta_r)=r,\ \max_jD_j(\zeta_r)<u\},\quad
 C_i(v)=\frac1{B-A}\int_A^B C_i(v,u)\,du ,
$$
秩从 1 开始。对 $v\ge1$ 置为 0。变量替换 $P_i=rhv$ 抵消 FDP 的分母 $r$，故第二项的平均恰为
$$
 \frac1{B-A}\int_A^B\mathbb E[\mathbf1_{\mathcal H_u^c}\mathrm{FDP}]\,du
 =\frac{a}{n}\sum_i\int_0^1\mathbb E C_i(v)\,dv.\tag{3}
$$
以下两节给 (2)、(3) 的联合上界。

## 3　首达高度和小秩的衔接

对 $0<v<1$ 写 $\mathcal R_i=\{r<T:R(\zeta_r)=r\}$，并令
$$
 U_i(v)=\frac1{B-A}\int_A^B\mathbf1_{\{C_i(v,u)>0\}}\,du.
$$
若 $\mathcal R_i$ 非空，取其中使 $\max_jD_j(\zeta_r)$ 最小的秩，记对应锚点为 $\zeta$。于是
$$
 (B-A)U_i(v)=B-\operatorname{clip}_{[A,B]}(\max_jD_j(\zeta)).
$$
若无秩，或 $v\ge1$，则 $U_i=0$。声称一致有
$$
 \mathbb E[H_i(v)+U_i(v)]\le1+O(\delta).\tag{4}
$$

为证此式，按顺序列出 $|I_j|>0$ 的下标。对相邻保留下标 $l\to j$，用第一个锚点的高度上限减去在下一个锚点复算的高度下限，这就是[记录证明式 (7)](../../../research/next/records2/proof.md)的望远镜求和。若 $U_i>0$，在末尾追加锚点 $\zeta$。它不小于所有 $\xi_j$，因为 $rh<Th\le t_j$。追加的高度长度由 $B-\operatorname{clip}(D_l(\zeta))$ 控制，其中 $l$ 是最后一条原记录。若原列表为空，(4) 直接成立。否则总长度满足
$$
 (B-A)(H_i+U_i)\le B-A+
 \sum_{l\to j}[\min(B,D_l^-(\xi_l))-\min(B,D_l^-(\xi_j))].\tag{5}
$$
最后一个 $\xi_j$ 可以是 $\zeta$。$D_l^-$ 只含与锚点负相关的真零。因为其余部分随锚点增加，裁切后总分的下降不超过右侧的负相关部分损失。追加的锚点无需有效。

检查跨度。若列表含至少两个锚点，第一个下标为 $l$，最后锚点为 $\xi'$，则 $D_l(\xi')<B$。最后若是追加锚点，由 $U_i>0$ 保证，否则由最后一条记录的首达性保证。第一个锚点有效，所以 $\xi_l\ge z_l/2$。如[记录证明第 5 节](../../../research/next/records2/proof.md)，对 $\xi\ge\xi_l$，正向部分的导数几乎处处至少为 $\delta\alpha A/(2z_l)$。故 $\log(\xi'/\xi_l)=O(L)$。对负向部分，第 6 节的同一组标准化回归残差给出一个共同随机变量 $M_*$，$\Pr(M_*>y)\le 2e/y$，且
$$
 -(\min(B,D_l^-(\xi)))'\le
 \frac{2\kappa}\xi\{\min(3M_*,B)+B\log_+(3M_*/B)\}
$$
几乎处处成立。花括号的期望为 $O(L)$，相邻区间内部不交。因此 (5) 右端额外部分期望为 $O(\kappa L^2)$。除以 $B-A\asymp\delta/\alpha$ 即得 (4)。选择 $\zeta$ 时允许看全部残差，因为此导数估计对所有端点同时成立。

## 4　同一真零能对应多少个小秩

先排除贴近某个反向备择的真零。若某个备择满足 $\operatorname{corr}(X_i,Y_j)=-d<0$ 且 $\sigma^2 z^2\le N/64$，其中 $\sigma^2=1-d^2$，则称 $i$ 为近项，并为它选定这样一个 $j$。令
$$
 b=z-N/(8z),\qquad \mathcal B=\{\exists j:-Y_j\ge b\}.
$$
由 Mills 界 $\bar\Phi(b)/\bar\Phi(z)\le 3e^{N/8}$，所以
$\Pr(\mathcal B)\le3sTh e^{N/8}=o(a)$。在 $X_i\ge z$ 条件下，给定 $X_i$ 的 $-Y_j$ 的均值至少 $dz\ge z-N/(64z)$，标准差至多 $\sqrt N/(8z)$。故 $-Y_j<b$ 的条件概率至多 $e^{-49N/128}$，退化时为 0。小秩有拒绝时，近项若被拒必有 $P_i\le Th$。在 $\mathcal B$ 上所有近项的 FDP 合计至多 1，在其外忽略 FDP 分母，故近项对 (3) 的总贡献至多
$$
 \Pr(\mathcal B)+nTh e^{-49N/128}=o(a).\tag{6}
$$

考察其余真零 $i$。按 $r=T-1,\ldots,1$ 的顺序，$\zeta_r$ 单调上升。锚点变化的总长度至多
$$
 \bar\Phi^{-1}(hv)-\bar\Phi^{-1}(Thv)\le \log T/z ,
$$
因为正态风险率至少为自变量。对每个坐标及每一道秩 $1,\dots,T-1$ 的门槛，记录是否通过。与锚点非负相关的坐标通过指标非减，负相关者的指标至多从 1 降至 0 一次。定义 $J_i$ 为下降的指标个数。这里按坐标和门槛编号计数。全部备择函数只需单调，常值也允许。

**秩计数。** 在 $\mathcal R_i$ 的两个相邻命中之间，总有至少一个指标下降。事实上先命中的较大秩可行，后命中时这个秩不可行，否则末秩不能更小。因此
$$
 C_i(v,u)\le\mathbf1_{\{C_i(v,u)>0\}}+J_i,\qquad C_i(v)\le U_i(v)+J_i.\tag{7}
$$
命中之间的区间可取左开右闭，避免重复计数。不需要假设未命中的样本满足任何大秩约束。

**备择下降。** 每个反向备择每道门槛是一个半直线或常值。条件残差标准差 $\sigma$ 满足 $\sigma z>\sqrt N/8$。由标准正态密度上界，单个指标下降概率至多 $8\log T/\sqrt{2\pi N}$，合计为 $O(sT\log T/\sqrt N)=o(1)$。

**真零下降。** 若另一真零的相关为 $-d<0$，$d<1$，它要通过秩小于 $T$ 的某门槛，标准化残差至少为 $(1+d)z/\sqrt{1-d^2}$。变化区间长度至多 $d\log T/(z\sqrt{1-d^2})$。注意
$$
 \frac{d}{\sqrt{1-d^2}}\phi\left(\frac{(1+d)z}{\sqrt{1-d^2}}\right)
 \le\phi(z)\frac{d}{1-d}\exp\left(-\frac{d z^2}{1-d}\right)
 \le\frac{\phi(z)}{e z^2}.
$$
若 $d=1$，此真零从未通过，亦无下降。由 $\phi(z)\le(z+1/z)Th$，全部真零的下降概率之和为 $O(aT^2\log T/N)=o(1)$。故对非近项 $\mathbb E J_i=o(1)$，一致于 $0<v<1$。

## 5　合并与限制

由 (6) 和 (7)，(3) 至多为 $o(a)+(a/n)\sum_i\int_0^1\mathbb E U_i(v)\,dv$。其中已将近项的非负 $U_i$ 加回。由于 $w(v)\ge1$ 于 $(0,1]$，且 $1/((1-3\delta)A)\ge a$，结合 (2) 和 (4)，
$$
 \mathrm{FDR}\le o(a)+\frac{1+O(\delta)}{(1-3\delta)A}
         \int_0^\infty w(v)\,dv
 =o(a)+\alpha(1+O(\delta))=a(1+o(1)).
$$
全部误差与相关矩阵及备择函数无关，故对上确界仍成立。

该结论表明，哪怕 $s$ 也趋于无穷，若真零数相对于备择足够庞大，逐坐标高斯单调备择在一阶上无法产生对数放大。本证明未确定过渡尺度。较粗的一步是逐个计入 $s(T-1)$ 道备择门槛的变化。依赖的外部数学输入与[全零证明](../../../research/next/records2/proof.md)一致，包括 Wei 的双侧界和高斯等周不等式。这里为研究稿，未作端到端形式化或外部审稿。
