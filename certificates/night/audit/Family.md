# 六维双副本族的有限表与比较

[Family.lean](Family.lean) 和 [Lean 4.36.0 的核验日志](Family.log)对应这一节。设 $0<q<1$，$h=q/6$。四个真零依次是 $U,U,V,V$。两个备择 $A,B$ 满足
$$
 A\le4h\ \Longleftrightarrow\ U>2h,\qquad
 B\le4h\ \Longleftrightarrow\ V>2h .
$$
这些关系只需几乎处处成立。这里不允许用近似副本替换相同值。有限表不要求备择与真零独立，也不对其他五个秩增加约束。

## 1　逐点极值

以 $x$ 表示 $U$ 错过的门槛数。第 0 箱表示 $U\le h$，第 $i$ 箱表示 $ih<U\le(i+1)h$（$1\le i\le5$），第 6 箱表示 $U>6h$。$V,A,B$ 的箱号分别为 $y,a,b$。能通过第 $r$ 秩的条件恰为箱号小于 $r$。$x,y$ 各计两份。

`maximal` 证明从第 6 秩向下查找确实得到最大的可行秩，若没有正秩则返回 0。`exactCount` 证明在此秩通过的个数等于秩本身，包括并列。`scaled` 证明程序使用的整数分数与 $60\,\mathrm{FDP}$ 相同。

构造取
$$
 A^*(U)=
 \begin{cases}
 1,&U\le2h,\\
 4h,&U>2h,
 \end{cases}
 \qquad B^*(V)=A^*(V).
$$
两个可能的备择箱号分别为 6 和 3。`choiceGate` 检查构造满足条件。`optimal` 对全部 $7^4=2401$ 个有序四元箱号验证条件蕴含式，其中 $26^2=676$ 个满足两道门槛。给定每对真零箱号，同一个构造在所有许可备择中同时达到最大 FDP。

设 $C=\{U\le6h,V\le6h\}$。`inside` 在 $C$ 内的 36 对真零箱号上验证下表的秩与构造值。上界由 `optimal` 同时给出。

| $C$ 内的条件 | 构造的最大通过秩 | 最大 FDP |
|---|---:|---:|
| $U,V$ 均不超过 $2h$ | 4 | 1 |
| $U,V$ 均超过 $2h$ | 6 | $2/3$ |
| 仅有一个不超过 $2h$，较大者不超过 $5h$ | 5 | $4/5$ |
| 仅有一个不超过 $2h$，较大者超过 $5h$ | 2 | 1 |

`outside` 对 $C$ 外的 13 对箱号证明构造值为 $g(U)+g(V)$，其中
$$
g(u)=\tfrac12(\mathbf1_{\{u\le2h\}}+\mathbf1_{\{u\le4h\}}).
$$

## 2　从逐点恒等式到五项公式

记 $I_{rs}(u,v)=\mathbf1_{\{u\le rh,v\le sh\}}$，并令
$$
P=40I_{66}-20I_{26}-60I_{46}+4I_{22}-24I_{25}.
$$
`fiveTerms` 验证全部 49 对箱号上的恒等式
$$
 120(\mathrm{FDP}^*(u,v)-g(u)-g(v))=P(u,v)+P(v,u).
$$
这个对称式不需要任何分布假设。随后取 $U,V$ 可交换且边缘均匀，写 $B_{s,t}=\Pr(U\le sq,V\le tq)$。$g(U)+g(V)$ 的期望为 $q$。通过交换两个坐标，得到最优构造的增量
$$
 \Delta=\mathrm{FDR}^*-q
 =\tfrac23B_{1,1}-\tfrac13 B_{1/3,1}-B_{2/3,1}
 +\tfrac1{15}B_{1/3,1/3}-\tfrac25B_{1/3,5/6}.
$$

Lean 中 `Law` 给每个四元箱号赋非负整数权重，`Allowed` 只在正权重处要求门槛成立。`project` 加总两个备择箱号，得到二元表 $w$。只要求 $w$ 对称，原四元表可以不对称。若总权重为 $N>0$，则 `actual` 是 $60N$ 倍的 FDR，`B w r s` 是 $N B_{r/6,s/6}$。用 $H=Nh$ 表示每个标准箱的权重。`family` 仅假设 $U$ 前两箱、前四箱的权重为 $2H,4H$，证明构造保留 $w$、符合门槛且使总分达到 $360H$ 加上上述修正项的 $60N$ 倍。`correction`、`bestTotal`、`upper` 分别处理交换性、基线和逐点比较的求和。

## 3　与两个全零下界比较

下文使用概率尺度。令
$$
 T=B_{1,1},\quad X=B_{1/3,1},\quad W=B_{1/2,1},\quad D=B_{2/3,1},
 \quad Y=B_{1/3,5/6},\quad Z=B_{1/3,1/3},\quad J=2Y/5-Z/15 .
$$

**非负相关。** 沿 $U$ 方向，固定 $V\le6h$ 后的联合累积概率在六段上增量非增。沿 $V$ 方向，固定 $U\le2h$ 亦如此。这两组有限不等式是 `ConcaveSections` 的假设。于是
$$
 3X\ge T,\quad 3D\ge2T,\quad Z\ge2(X-Y),\quad Y-Z\ge3(X-Y).
$$
进而 $45J-14X=[Z-2(X-Y)]+4[(Y-Z)-3(X-Y)]\ge0$。代回五项式可得
$$
 q-\mathrm{FDR}\ge -\Delta\ge\frac{29}{135}T .
$$
对应 `positiveGap` 与 `positiveComparison`。全零取六个相同的均匀值即可达到 $q$。

**非正相关。** `nullTable` 逐点验证全零向量 $(U,U,U,V,V,V)$ 的拒绝事件。`nullTotal` 还使用前 3 个箱的权重为 $3H$，得全零 FDR 为 $q+T-2W$。固定 $V\le6h$，沿 $U$ 方向的联合累积概率增量非减。这一组有限不等式是 `ConvexSection` 的假设，推出 $X+D\ge2W$ 和 $B_{5/6,1}\ge5X/2$。由集合包含和交换性，$Z\le Y$ 且
$$
 Y\ge X-T+B_{5/6,1}\ge7X/2-T .
$$
故 $J\ge Y/3$。与同相关的三加三全零模型相比，
$$
 q+T-2W-\mathrm{FDR}
 \ \ge\ T/3-2X/3+J
 \ \ge\ \max\{T/3-2X/3,\ X/2\}\ \ge\ T/7 .
$$
最后一步按 $X$ 与 $2T/7$ 的大小比较。对应 `negativeGap` 与 `negativeComparison`。当 $T=0$ 时该式只给出非严格比较。

## 4　范围与复现

在本目录运行

~~~powershell
lean -j1 Family.lean
~~~

仅使用 Lean 的 Init。`choiceGate`、`optimal`、`inside`、`outside`、`fiveTerms` 和 `nullTable` 的公理查询均为空。其余所列命题仅使用 Lean 的标准公理，详见[日志](Family.log)。未通过外部求解器或原生判定向内核传入未经证明的结果。

形式化止于有限表、整数权重和上述条件下的代数比较。把整数分数与实际 BH 检验相连时，需要按第 1 节对实数分箱。真实高斯概率一般没有共同整数分母。对实数概率，逐点不等式可直接取期望，第 2、3 节给出实数上的线性推导。高斯条件分布导致的增量单调性、真实边缘概率、可交换性和构造的高斯可实现性仍需外部数学论证。这些结果只覆盖指定门槛与精确双副本的族。
