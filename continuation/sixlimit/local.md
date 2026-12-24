# 以组内偏差为单位比较两对真零

沿用[两个近对](pairs.md)的记号，假设 $\mathrm{FDR}\ge q$，故 $\epsilon\le10^{-25}$。令 $F$ 为实际 FDP。用 $U_i$ 替换 $U'_i$，并把对应备择改为
$$
 A_i^*=
 \begin{cases}
 1,&U_i\le2h,\\
 4h,&U_i>2h ,
 \end{cases}
$$
所得 FDP 记为 $F^*$。保持 $U_1,U_2$ 之间的相关不动。本章证明
$$
 \boxed{\displaystyle \mathbb E F\le\mathbb E F^*-10^{-3}h\epsilon.}
 \tag{1}
$$
证明把[边界比较](https://github.com/mrzhsz3210/gaussian-bh-research/blob/v1.4.0/certificates/advance/critical/six_boundary.md)和[与精确重复模型的比较](https://github.com/mrzhsz3210/gaussian-bh-research/blob/v1.4.0/certificates/night/limit6.md)中的小量换成显式不等式。

## 1　跨越一个切点的概率及位置

记 $U=Q(X)$，$\widetilde U=Q(X\cos\theta+G\sin\theta)$，其中 $X,G$ 独立标准正态，$0\le z\theta\le\epsilon$。当方向重合时也可引入这个独立的 $G$。取 $l=1,\ldots,6$，$|a-l|\le\epsilon$，写
$$
 M=\{\mathbf1_{\{U\le lh\}}\ne\mathbf1_{\{\widetilde U\le ah\}}\}.
$$
有
$$
 \Pr(M)\le100h\epsilon,\qquad
 \Pr(M,\ |U/h-l|>10^4\epsilon)\le10^{-30}h\epsilon .
 \tag{2}
$$
为证此式，记 $x_t=Q^{-1}(th)$，$y=(x_a-G\sin\theta)/\cos\theta$。由 $|dx_t/dt|\le2/z$（$0.9\le t\le6.1$）及 $\theta\le\epsilon/z$，有
$$
 z|y-x_l|\le4\epsilon(1+|G|).
$$
给定 $G$，事件 $M$ 对应 $U/h$ 的两个端点是 $l,Q(y)/h$。因 $\phi(x_l)/h\le7z$ 且 $\phi(v)/\phi(x_l)\le e^{x_l|v-x_l|}$，其长度至多
$$
 28\epsilon(1+|G|)\exp\big(8\epsilon(1+|G|)\big).
$$
当 $|G|\le100$ 时它小于 $10^4\epsilon$，$\epsilon=0$ 时直接取零。取期望即得 (2)。例如在 $|G|>100$ 的部分，可用 $8\epsilon(1+|G|)\le G^2/4$，积分 $(1+|G|)e^{-G^2/4}$ 即可。

在 $l=a=2$ 时还有
$$
 \Pr(M)=\frac1\pi\int_0^\theta
 e^{-x_2^2/(1+\cos v)}\,dv\ge h z\theta .
 \tag{3}
$$
等式可由二维正态在半径给定下的角度积分或二元分布函数求导得到。下界用 $x_2\ge0.99z$、$\phi(x_2)\ge 2h x_2$ 和 $z\theta\le10^{-25}$。具体地，指数中相对于 $-x_2^2/2$ 的损失不超过 $z^2\theta^2$。

对组内副本在任意整数门槛或本组备择在第四秩，与主元作比较均可使用 (2)。对备择比较取 $l=2,\ a=c_i,\ \widetilde U=V_i$。若还要求另一主元 $U_j\le6h$，$j\ne i$，则
$$
 \Pr(M,\ U_j\le6h)\le10^{-25}h\epsilon .
 \tag{4}
$$
由 (2)，只需对 $|U_i/h-l|\le10^4\epsilon$ 积分。在这个区间内固定 $U_i=th$，若两主元相关 $\rho\le0$，另一坐标在 $x_6$ 以上的概率不超过 $6h$。若 $\rho>0$，其标准化门槛满足
$$
 \frac{x_6-\rho x_t}{\sqrt{1-\rho^2}}
 \ge\frac{z(1-\rho)-12/z}{\sqrt{1-\rho^2}}
 \ge R_0/3 .
$$
这是由 $z\sqrt{2(1-\rho)}\ge R_0$ 得到的。条件概率小于 $10^{-40}$，乘区间宽度即足够。这一步只要求另一主元的条件概率小，无需它与副本的条件残差独立。

## 2　基线和必须付出的损失

定义
$$
 \begin{aligned}
 g(u)&=(\mathbf1_{\{u\le2h\}}+\mathbf1_{\{u\le4h\}})/2,\\
 L_i&=(g(U_i)+g(U'_i))/2,\quad L=L_1+L_2,\quad
 L^*=g(U_1)+g(U_2),\\
 D_i&=|\mathbf1_{\{U_i\le2h\}}-\mathbf1_{\{U'_i\le2h\}}|
       +|\mathbf1_{\{U_i\le2h\}}-\mathbf1_{\{A_i>4h\}}|,\\
 C&=\{U_1\le6h,\ U_2\le6h\}.
 \end{aligned}
$$
两条基线的期望都是 $6h$。由 (2)、(3)，
$$
 \tfrac12 h\epsilon\le\sum_i\mathbb E D_i\le400 h\epsilon .
 \tag{5}
$$
具体看下界。备择那一项的期望既不小于 $h|c_i-2|$，也不小于 $hz\theta(X_i,Y_i)-h|c_i-2|$，两者较大者至少为 $hz\theta(X_i,Y_i)/2$。副本项直接用 (3)。

以下在 $C^c$ 上逐点考察。把 $U_i,U'_i,A_i,A_j$ 能通过的最小秩分别记为 $x,y,a,b$，均不通过记为 7。除去概率至多 $10^{-20}h\epsilon$ 的事件，以下各项可同时保证。

* 两个主元都大于 $6h$ 时，两个副本都大于 $4h$，因此没有真零会被拒。此时 $F=L=D_1=D_2=0$。
* 若 $U_i\le6h<U_j$，则 $U'_j>6h$，$A_j\le4h$，$D_j=L_j=0$，并且 $|x-y|\le1$，$x>3$ 时 $a\le4$。

第一条中，副本不超过 $4h$ 或 $D_i>0$ 都要求在离相应切点至少一个箱宽处错判。其余检验只有两个备择，至多再加两个副本，总数不到 5。第二条中 $U'_j\le6h$ 由 (4) 排除，$A_j>4h$ 用 (2) 的位置限制排除。若 $|x-y|\ge2$，则在两个箱号之间可选一个整数门槛，使主元离该门槛至少一个箱宽且与副本判定不同。$x>3,\ a>4$ 同样要求在远离 $2h$ 处错判。总计少于 100 个 (2)、(4) 中的小概率事件。

## 3　只在一个主元的尾部

在第二条的情形，剩下两个真零与两个备择，按箱号有以下有限比较。
$$
 \begin{aligned}
 D_i=0&\quad\Longrightarrow\quad
 L_i-F\ge\tfrac13\mathbf1_{\{x\le2,\ b\le3\}},\\
 L_i-F&\ge D_i/24\quad\text{除非 }2<x,y\le4,\ a>4,\ b\le3 .
 \end{aligned}\tag{6}
$$
例如两真零分居第 2 和第 3 箱时，基线为 $3/4$，实际 FDP 至多 $2/3$，而 $D_i\le2$。两真零都在第 3 或第 4 箱时，若 $a>4$ 而 $b>3$，两真零均不能被拒。全部比较可用[有理数枚举](check.py)复核。

先在 $D_1+D_2>0$ 或 $C$ 上用 $F-L\le1$，其余用 (6) 第一行。由于 $\mathbb E(F-L)\ge0$ 和 (5)，对 $i\ne j$ 得
$$
 \Pr(U_i\le2h,\ A_j\le3h)
 \le4\left(\Pr(C)+400h\epsilon+10^{-20}h\epsilon\right)<10^{-20}h.
 \tag{7}
$$
这里[两坐标尾界](radial.md)给出 $\Pr(C)\le6h e^{-R_0^2/10}$。若只用 (7)，尚不足以得到相对于 $h\epsilon$ 的误差。

考虑 $P(t)=\Pr(A_j\le3h\mid U_i=th)$。在 $[1,3/2]$ 上存在一点使 $P(t)\le2\cdot10^{-20}$。若 $Y_j$ 和 $X_i$ 的相关非正，$P(t)$ 非增，故这一界延伸到 $[3/2,5/2]$。若相关为正，由三角不等式 $d(X_i,Y_j)\ge R_0/2$，条件标准差至少为 $R_0/(3z)$。条件均值在 $[1,5/2]$ 内变化至多 $4/z$，故该区间内 $P(t)$ 的振幅至多 $12/R_0$。这也涵盖常值通过或常值失败的情形。因此
$$
 \sup_{3/2\le t\le5/2} P(t)<10^{-18}.
$$
式 (6) 的例外要求本组第四秩失败与主元在 $2h$ 的判定不同，且 $A_j\le3h$。由 (2) 和这个条件概率界，例外概率至多 $(10^{-30}+2\cdot10^4\cdot10^{-18})h\epsilon$，两个方向加起来小于 $10^{-12}h\epsilon$。再由 (4) 将 $C^c$ 上的 $D_i$ 期望换成无条件期望，得
$$
 \mathbb E[(F-L)\mathbf1_{C^c}]
 \le -\tfrac1{24}\sum_i\mathbb E D_i+10^{-10}h\epsilon.
 \tag{8}
$$
在 $C^c$ 上特殊配置逐点满足 $F^*=L^*$。

## 4　两个主元同时在尾部

在 $C$ 上要求每组副本在 $2h,4h,5h,6h$ 四个门槛处与主元判定相同，还要求本组备择的第四秩失败等价于主元不超过 $2h$。由 (4)，不满足任一要求的总概率至多为 $10^{-23}h\epsilon$。满足要求时，$L=L^*$。按两个主元从小到大记为 $u,v$，有

|条件|$F$ 的上界|特殊配置的末秩|$F^*$|
|---|---:|---:|---:|
|$v\le2h$|1|4|1|
|$u\le2h<v\le5h$|$4/5$|5|$4/5$|
|$u\le2h,\ 5h<v\le6h$|1|2|1|
|$2h<u\le v\le6h$|$2/3$|6|$2/3$|

第二行四个真零和至少一个备择通过第 5 秩。末行六个检验全通过第 6 秩。因此
$$
 \mathbb E[(F-L)\mathbf1_C]
 \le\mathbb E[(F^*-L^*)\mathbf1_C]+10^{-21}h\epsilon.
$$
与 (5)、(8) 合并，利用两基线的期望相同即得 (1)。当 $\epsilon=0$ 时所有误差都为零，结论同样成立。上述比较对任意小的 $\epsilon$ 都适用，未要求它相对 $q$ 有正下界。
