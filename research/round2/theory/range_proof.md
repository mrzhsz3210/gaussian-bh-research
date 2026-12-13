# 四维成对证书的连续水平扩展

设 $h=q/4$，$z=-\Phi^{-1}(h)$，尺度越大对应的 BH 水平越小。本节证明

$$
 2.24\le z\le10\quad\Longrightarrow\quad f_{3,4}(q)\le399q/400. \tag{5}
$$

证明使用 [固定水平的解析不等式与程序](pair_proof.md) 的全部结构。它们适用于任意 $0<q\le1/2$，只须按实际 $h$ 更新分位数、表格和 Plackett 积分中的系数 $1/(2h)$。下面说明如何以相邻水平的两张表严控中间整个连续区间。

## 1. 关于水平的二阶恒等式

令 $u=\log h$，$Z_i=\Phi^{-1}(ih)$，$x_i=-Z_i$，$\lambda(x)=\phi(x)/\bar\Phi(x)$，$R_i=1/\lambda(x_i)$，下标 $1\le i,j\le4$ 指箱号。将所考察的一对真零潜变量记为 $X_1,X_2$，固定其相关系数 $-1<\rho<1$，$\sigma=\sqrt{1-\rho^2}$。记

$$
 C(u)=\Pr(X_1\le Z_i,X_2\le Z_j)/h.
$$

由于 $dZ_i/du=R_i$，按二元正态积分上限求导得到

$$
 C'+C=i\Phi((Z_j-\rho Z_i)/\sigma)+j\Phi((Z_i-\rho Z_j)/\sigma).
$$

再求导并合并联合密度，得到

$$
 C''+C'=\frac{\phi_2(Z_i,Z_j;\rho)}{h}
 \left(2(1-\rho)R_i R_j-\rho(R_i-R_j)^2\right). \tag{6}
$$

以下在一段尺度 $z\in[a,b]$ 上取界。令 $X=(x_i+x_j)/2$、$L=\sqrt{\lambda(x_i)\lambda(x_j)}$、$\delta=|x_i-x_j|$。$X,L$ 在 $a$ 处最小，$\delta$ 在 $a$ 处最大。事实上 $\lambda$ 递增，而当 $i<j$ 时 $d(x_i-x_j)/du=R_j-R_i\ge0$。还用到 $0<\lambda'(x)<1$，它直接来自标准正态截断到 $(x,\infty)$ 后的均值 $\lambda(x)$ 大于 $x$，方差 $1+x\lambda(x)-\lambda(x)^2$ 为正。因此 $|R_i-R_j|\le\delta/L^2$。

置 $t=\sqrt{(1-\rho)/(1+\rho)}$。高斯密度可重写为

$$
 \frac{\phi_2(Z_i,Z_j;\rho)}h =
 \frac{\sqrt{ij} L}{\sqrt{2\pi}\,\sigma}
 \exp\left(-\frac{X^2t^2}2-\frac{\delta^2}{8t^2}\right).
$$

将它代入 (6)，第一项使用 $(1-\rho)/\sigma=t$ 和 $t\exp(-X^2t^2/2)\le1/(X\sqrt e)$。第二项使用 $|\rho|/\sigma\le\max(t,1/t)/2$，以及 $\delta>0$ 时 $t^{-1}\exp(-\delta^2/(8t^2))\le2/(\delta\sqrt e)$。$\delta=0$ 时第二项为零。于是整段水平和全部相关系数均满足

$$
 |C''+C'|\le M_{ij}:=\sqrt{\frac{ij}{2\pi e}}
 \left(\frac{2}{LX}+\frac{\max(2\delta,\delta^2/X)}{2L^3}\right), \tag{7}
$$

其中右侧 $L,X,\delta$ 只需代入尺度 $a$ 处的值。奇异相关 $\rho=\pm1$ 时 $C$ 在此水平范围为常数，或直接由连续性处理。

## 2. 在 $1/h$ 轴上插值

设区间的 $u$ 长为 $D$，并把左端平移到 0。用两端值对 $e^{-u}=1/h$ 作线性插值，得 $P(u)=A+B e^{-u}$，于是 $P''+P'=0$。令

$$
 G(v)=D\frac{1-e^{-v}}{1-e^{-D}}-v,\quad 0\le v\le D.
$$

它在两端为零且 $G''+G'=-1$。由一维极值原理，$|C-P|\le M_{ij}G$。例如令 $F=C-P-M_{ij}G$，则 $F''+F'\ge0$，$e^vF'$ 非降而两端函数值为零，故 $F\le0$。反向同理。

令 $w=D/2$、$R=D/(1-e^{-D})$，则

$$
 \max G=R-1-\log R=w\coth w-1+\log(\sinh w/w)\le D^2/8.
$$

最后一个不等式可对 $w$ 求导得到。右侧减左侧之差在零处极限为零，其导数乘 $w\sinh^2 w$ 后等于 $(\sinh w-w\cosh w)^2\ge0$。所以

$$
 |C-P|\le M_{ij}D^2/8. \tag{8}
$$

所有 $C_{ij}$ 使用同一个插值权重。这一点允许在两端各自先把每项 $C_{ij}$ 的区间两侧扩张 (8) 所给的误差，再做线性组合，最后对两个端点取较大值。这样保持了箱概率之间的抵消。表中 $f_{ij}=\max(q,C_{13})$ 可将 $q$ 统一替换成整段的上端水平。由于 $C_{i5}=i$ 不随水平改变，它不必扩张。$C_{55}$ 的系数在所需各式中为零。

## 3. 整段水平上的证书

单调备择切换的 $D_m$ 和条件密度界使用的 $Z_4-Z_3$ 都随 $h$ 非减。对后者按 $u$ 求导即 $R_4-R_3\ge0$。对前者用[固定水平证明](pair_proof.md)第 2 节的积分表示，对每个条件分位数差用同一单调性即可。因此在最小尺度 $a$ 处计算它们的上界，后续角度分枝可覆盖整段水平。

[连续区间程序](certify_range.py) 将 $[2.24,10]$ 分为闭区间，以千分之一为尺度单位。每个区间均以 Arb 计算 (7)、(8) 和两端的二元表，随后调用同一个三角度区间证书。程序检查各段连续衔接，任何无法覆盖的区间都会使校验失败。单独复跑时把它与 [certify_pair.py](certify_pair.py) 放在同一目录，在该目录执行 `python certify_range.py`。

[完整运行记录](range_result.txt) 显示，216 段均通过校验，合计 578669 个终止盒。其中 163497 个由几何条件排除，106213 个使用二元表的直接界，32061 个使用条件密度界，8113 个使用矩阵 $W,V$，745 个使用权重 $R_0$，268040 个使用完整耦合。程序另以区间算术核实 $4\Phi(-2.24)>0.05$，所以本段确实覆盖 $q=0.05$。
