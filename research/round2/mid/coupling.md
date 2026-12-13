# 用一个较高水平的真零分箱控制一段 BH 水平

本节给出四维单侧高斯模型的统一上界。对同一段检验水平，只需在右端点计算真零的二元、三元分箱概率。备择的触发事件始终采用实际检验水平。这样可以保留单调性带来的损失，又无需假设实际 FDP 或 FDR 随检验水平单调。

## 1　记号与结论

设 $X_1,X_2,X_3,Y$ 联合中心高斯，边缘方差均为 1，允许相关矩阵奇异。三个真零为 $P_i=\Phi(X_i)$，唯一备择为 $P_4=A(Y)$，其中 $A$ 为取值于 $[0,1]$ 的 Borel 非降函数。记实际 BH 水平 $q=4h$，拒绝数为最大越界秩，$\mathrm{FDP}_h$ 为拒绝中真零所占比例，无拒绝时为 0。

固定 $0<r<1/4$，允许 $2r/3\le h\le r$。定义右端点的箱号

$$
b_i=k\quad\Longleftrightarrow\quad(k-1)r<P_i\le kr,\qquad 1\le k\le4,
$$

且 $P_i>4r$ 时令 $b_i=5$。真零边缘连续，分点处的取值约定不影响积分。令 $b_{(1)}\le b_{(2)}\le b_{(3)}$，定义

$$
B=\{\exists j\in\{1,2,3\}:b_{(j)}\le j\},\qquad
s=\max(\{0\}\cup\{j\in\{1,2,3\}:b_{(j)}\le j+1\}),
$$

$$
H=\max\{\mathbf 1_B,s/(s+1)\}.
$$

这是 Lyu 与 Wang [原文](https://arxiv.org/abs/2611.19589v1) 引理 5.1 在网格宽度 $r$、单个备择下的逐点上界。若实际拒绝备择，实际被拒真零数 $j$ 满足 $j\le s$，故 $\mathrm{FDP}_h\le s/(s+1)$。若没有拒绝备择，发生真零拒绝即蕴含 $B$，故 $\mathrm{FDP}_h\le\mathbf1_B$。因此

$$
L=H-\mathrm{FDP}_h\ge0. \tag{1}
$$

以下从两个互不相交的区域中提取 $L$ 的下界。所有角度均用 $\pi$ 为单位。记

$$
\theta_{ij}=\frac{\arccos\operatorname{corr}(X_i,X_j)}{\pi},\qquad
\alpha_i=\frac{\arccos\operatorname{corr}(X_i,-Y)}{\pi}.
$$

重标号使 $a=\theta_{12}\le b=\theta_{23}\le c=\theta_{31}$。因此 $12$ 是真零之间夹角最小的一对，平局时任取符合该顺序的标号。下文证明

$$
\boxed{
\frac{\mathbb E[\mathrm{FDP}_h]}{r}\ \le\
\frac{\mathbb E H}{r}
-\frac12\sum_{i=1}^{3}[M_i-g_1(\alpha_i)]_+
-\frac23[M_{12}-g_2(\alpha_1)]_+
}\,,\qquad [x]_+=\max(x,0). \tag{2}
$$

$M_i,M_{12}$ 只由 $r$ 和三个真零的联合分布决定，$g_m$ 只用 $r$ 及一个角度。式 (2) 使用 $12$ 对中固定的第 1 个坐标作条件变量，未假设第 1 个坐标离 $-Y$ 最近。

## 2　用同一残差比较两段真零值

实际触发事件为

$$
A_m=\{P_4\le(m+1)h\},\qquad m=1,2.
$$

由备择单调性，$A_m$ 是 $Y$ 落在下半直线的事件，允许空集或全空间。端点取舍可忽略，因为 $Y$ 的无条件边缘连续，下面两种条件样本的分布也均对原分布绝对连续。

选定 $i$ 和 $m$，取 $V\sim\operatorname{Unif}(0,1)$，构造两套样本

$$
P_i^-=mrV,\qquad P_i^+=(m+V)r,\qquad X_i^\pm=\Phi^{-1}(P_i^\pm).
$$

对每个其他潜变量 $W\in\{X_j:j\ne i\}\cup\{Y\}$，设

$$
W^\pm=\operatorname{corr}(W,X_i)X_i^\pm+\epsilon_W.
$$

同一组残差 $\epsilon_W$ 取自联合高斯回归且独立于 $V$。残差之间可相关，亦可退化。两套样本分别具有原模型在 $P_i\le mr$ 与 $mr<P_i\le(m+1)r$ 条件下的分布。用上标 $-,+$ 表示两套样本中的事件。

设 $z_j=\Phi^{-1}(jr)$，记

$$
w_m=\frac{(1+1/m)\phi(z_m)-\phi(z_{m+1})}{r},\quad
g_m(\alpha)=
\begin{cases}
1,&\alpha=0,\\
2\Phi(w_m\cot(\pi\alpha)/2)-1,&0<\alpha<1/2,\\
0,&1/2\le\alpha\le1.
\end{cases}
$$

则 $g_m$ 非增，且

$$
\Pr\big((A_m^-)^c\cap A_m^+\big)\le g_m(\alpha_i). \tag{3}
$$

确实，$X_i^+\ge X_i^-$。若 $\alpha_i\ge1/2$，则 $\operatorname{corr}(Y,X_i)\ge0$，从 $-$ 到 $+$ 触发事件不可能由假变真。$\alpha_i=0$ 时直接用概率上界 1。其余情形，给定 $V$，由假变真要求标准化的 $Y$ 残差落在长度为 $\cot(\pi\alpha_i)(X_i^+-X_i^-)$ 的区间内。长度为 $u$ 的区间所能容纳的标准正态概率以居中时为最大，等于 $2\Phi(u/2)-1$，它在 $u\ge0$ 上凹。由 $\int_0^v\Phi^{-1}(p)\,dp=-\phi(\Phi^{-1}(v))$ 得 $\mathbb E(X_i^+-X_i^-)=w_m$，再用 Jensen 不等式即得 (3)。该界与备择切点的位置无关。

## 3　单个真零区域的扣减

对 $\{i,j,k\}=\{1,2,3\}$，令

$$
C_i=\{b_j>3,\ b_k>3,\ \max(b_j,b_k)>4\},
$$

$$
\mathcal D_i=C_i\cap\{b_i=1\},\qquad
\mathcal E_i=C_i\cap\{b_i=2\},\qquad
D_i=\Pr(\mathcal D_i)/r,\quad E_i=\Pr(\mathcal E_i)/r .
$$

这六个事件互斥，恰好分割 $s=1$ 的区域。

* 在 $\mathcal D_i\cap A_1$ 上，$H=1$。因 $P_i\le r\le2h$、$P_4\le2h$，第 2 秩通过。其余真零都大于 $3r$ 且至少一个大于 $4r$，更高秩均不通过。实际 FDP 为 $1/2$，故 $L=1/2$。
* 在 $\mathcal E_i\cap A_1^c$ 上，$H=1/2$。这里 $P_i>r\ge h$、$P_4>2h$，前两秩都不能使真零被拒，更高秩也不通过。故 $L=1/2$。

应用第 2 节的 $m=1$ 耦合，$D_i=\Pr(C_i^-)$、$E_i=\Pr(C_i^+)$。只要 $C_i^-,C_i^+$ 都成立，且 $A_1$ 没有由假变真，上面两项损失至少发生一项。由两段长度相同和 (3)，

$$
\frac{\mathbb E[L\mathbf1_{\mathcal D_i\cup\mathcal E_i}]}r
\ge \frac12\left[\Pr(C_i^-\cap C_i^+)-g_1(\alpha_i)\right]_+. \tag{4}
$$

为控制交集，定义归一化二元分布函数及有符号的差

$$
C^{ij}_{uv}=\frac{\Pr(P_i\le ur,P_j\le vr)}{r},\qquad
d^{ij}_v=2C^{ij}_{1v}-C^{ij}_{2v},\qquad v=3,4.
$$

后者是 $P_j\le vr$ 在 $-$ 样本中的概率减去在 $+$ 样本中的概率。令 $\rho_{ij}=\operatorname{corr}(X_i,X_j)$。若 $\rho_{ij}\ge0$，则 $P_j^+\ge P_j^-$，从而 $d^{ij}_v\ge0$ 且等于向上跨过 $vr$ 的概率。若 $\rho_{ij}<0$，则 $-d^{ij}_v\ge0$ 且等于向下跨过 $vr$ 的概率。故定义

$$
\Delta_i^+=\sum_{j\ne i}\sum_{v=3,4}[d^{ij}_v]_+,\qquad
\Delta_i^-=\sum_{j\ne i}\sum_{v=3,4}[-d^{ij}_v]_+ ,
$$

其中 $j$ 只遍历另两个真零。事件 $C_i$ 对这两个坐标的 $p$ 值逐项非降，只在 $3r,4r$ 两条阈值处改变。若 $C_i^-$ 成立而 $C_i^+$ 失败，必有一个负相关邻项向下穿过其中至少一条阈值，概率至多为 $\Delta_i^-$。反向变化的概率至多为 $\Delta_i^+$。因此

$$
\Pr(C_i^-\cap C_i^+)\ \ge\
M_i:=\max\{0,\ D_i-\Delta_i^-,\ E_i-\Delta_i^+\}. \tag{5}
$$

这一步对穿越事件仅用并集上界，允许同一坐标跨过两条阈值。代回 (4) 得到 (2) 的第一项扣减。

## 4　两个真零区域的扣减

只取有序方向 $(i,j,k)=(1,2,3)$，定义

$$
\begin{aligned}
\mathcal D_{12}&=\{b_1\le2,\ b_2\le2,\ b_3=5\},\\
\mathcal E_{12}&=\{b_1=3,\ b_2\in\{2,3\},\ b_3=5\},\\
D_{12}&=\Pr(\mathcal D_{12})/r,\qquad E_{12}=\Pr(\mathcal E_{12})/r,\\
M_{12}&=[D_{12}/2+E_{12}-1]_+ .
\end{aligned}
$$

两事件均在 $s=2$ 的区域，互相不交，亦与第 3 节的所有事件不交。

* 在 $\mathcal D_{12}\cap A_2$ 上，$H=1$。因 $P_1,P_2\le2r\le3h$、$P_4\le3h$ 且 $P_3>4r$，实际恰好拒绝三项。FDP 为 $2/3$，损失为 $1/3$。这里用到了水平段的条件 $2r/3\le h$。
* 在 $\mathcal E_{12}\cap A_2^c$ 上，$H=2/3$。因 $P_1>2r$、$P_2>r$、$P_4>3h$ 且 $P_3>4r$，实际没有真零被拒，损失为 $2/3$。

对第 1 坐标实施 $m=2$ 的耦合。令 $D^-=\{b_2^-\le2,b_3^-=5\}$、$E^+=\{b_2^+\in\{2,3\},b_3^+=5\}$。两条件段的长度为 $2r,r$，从而 $\Pr(D^-)=D_{12}/2$、$\Pr(E^+)=E_{12}$。两项损失乘各自段长后有同一系数 $2r/3$，所以

$$
\begin{aligned}
\frac{\mathbb E[L\mathbf1_{\mathcal D_{12}\cup\mathcal E_{12}}]}r
&\ge \frac23\big(\Pr(D^-\cap A_2^-)+\Pr(E^+\cap(A_2^+)^c)\big)\\
&\ge\frac23\left[\Pr(D^-\cap E^+)-g_2(\alpha_1)\right]_+\\
&\ge\frac23[M_{12}-g_2(\alpha_1)]_+ .
\end{aligned} \tag{6}
$$

第二行仍然排除由假变真的唯一不利切换，第三行使用交集概率的下界 $\Pr(D^-)+\Pr(E^+)-1$。不需要这些条件事件独立。若程序将 $g_2(\alpha_1)$ 换成 $g_2(\min(\alpha_1,\alpha_2))$，由于 $g_2$ 非增，只会减弱扣减，仍是有效上界。不能把交换 $1,2$ 后的两个扣减直接相加，因为其损失区域可能重叠。

由互斥性将 (4)–(6) 的各项相加，并用 (1)，即得 (2)。不同项各自使用条件耦合只是为了估计各自的期望，无需把多个耦合同时实现在同一概率空间中。

## 5　从备择的方向到有限角度段

球面距离的三角不等式给出 $c\le a+b$，取对跖点后还有 $a+b+c\le2$。令 $i$ 是离 $-Y$ 最近的真零。若 $\alpha_i\in[x,x+\varepsilon]$，则

$$
\alpha_i\ge x,\qquad
\alpha_j\ge\max(x,\theta_{ij}-x-\varepsilon)\quad(j\ne i).
$$

计算角度盒时可以将 $\theta_{ij}$ 换成其下界。代入非增函数 $g_m$ 得到上界，从而在 (2) 中得到有效的损失下界。遍取 $i=1,2,3$ 和覆盖 $[0,1/2]$ 的所有小段，对损失取最小值即可。若最近角也大于 $1/2$，三个 $g_m$ 值全为零，最后一小段的取值上界同样适用。这个步骤对一般四维相关矩阵有效，未要求备择潜变量落在真零张成的空间中。

## 6　与全局零的连续比较

若 $2r/3\le l\le h\le r$，(2) 的右边统一按 $r$ 计算。记对全部允许角度得到的右边上界为 $U(r)$。由于全局零的拒绝事件随水平扩张，只要

$$
 rU(r)\le s_4(4l),
$$

就有 $f_{3,4}(4h)\le s_4(4h)$。可用全局零的模型 $(U,U,V,V)$ 在左端点给出下界。设 $U,V$ 有相关系数为 $\rho$ 的二元高斯 copula，$B_\rho(x,y)=\Pr(U\le x,V\le y)$，则

$$
s_4(4l)\ge
\Pr\{\min(U,V)\le2l\ \text{或}\ \max(U,V)\le4l\}
=4l+B_\rho(4l,4l)-2B_\rho(2l,4l).
$$

这是因为两个相同项通过第 2 秩就会触发拒绝，第 3 秩若通过则四项均通过第 4 秩。取 $\rho=0$ 得 $4l$，取 $\rho=-1$ 且 $1/2\le4l\le2/3$ 得 $12l-1$。其他负相关也可直接用二元概率的严格下界。该比较允许不同 $h$ 采用不同的矩阵和不同的备择函数，因为 (2) 中唯一涉及实际备择的概率估计 (3) 与其切点位置无关。

结合原文定理 5.2 与 5.3，一旦上述区间比较完成，一真、二真和三真情形就都被全局零上确界控制。全零本身可行，因此该段有 $f_4(q)=s_4(q)$。端点的数值认证见[三元扫描](sweep_math.md)和[误差预算](verification.md)。
