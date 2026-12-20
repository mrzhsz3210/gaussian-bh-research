# 不限制维数的全零上界

**未发布研究稿，等待独立核查。** 本章只讨论单侧高斯全零模型，允许任意维数、奇异矩阵和预先指定的单侧方向。得到以下两个同时对所有维数成立的上界。

$$
 \boxed{\quad
 \begin{aligned}
 0<q\le 1/500 &\implies s_K(q)<4.654q,\\
 0<q\le 9/5000 &\implies s_K(q)<4.434q .
 \end{aligned}\quad}\tag{1}
$$

在中小维数上，[负边法](global.md)或[有限网格法](all-dimensions.md)更紧。这一章的用途是填补极高维的最后一段。和[分层下界](bridge.md)合用，对所有 $K\ge8$ 分别得到 0.2% 和附加逐点限制下 0.18% 的共同区间。

方法承接[公开版的高度积分和回归残差耦合](https://github.com/mrzhsz3210/gaussian-bh-research/blob/v1.4.0/research/next/records2/proof.md)。这里直接检查全部 $K$ 个门槛，使用带平段的分数、随分位数变化的相关强度，以及反向变化率的凸上界。外部输入是 [Wei 的定理 2.1](https://arxiv.org/pdf/2611.40273v1#page=3)和[高斯等周不等式](https://perso.math.univ-toulouse.fr/ledoux/files/2024/01/Gaussian-isoperimetry.pdf#page=2)。下面写出计算常数前的全部不等式。

## 1　对数分数的最大值

写 $X_i=\langle v_i,G\rangle$，其中 $v_i$ 为单位向量，$G$ 是有限维标准高斯。真零值 $P_i=Q(X_i)$，$Q=1-\Phi$，$\lambda=\phi/Q$。对任意一组联合标准高斯 $Y_i$，设 $P_i^*=2Q(|Y_i|)$，定义

$$
 Z=\max\left(1,\sup_{0<u\le1}\frac1{Ku}
       \sum_i\big(\log(u/P_i^*)\big)_+\right).
$$

由 Wei 的定理，$\Pr(Z>z)\le1/z$ 对 $z\ge1$ 成立。对 $u>1$，分数至多为 $(Z+\log u)/u\le Z$。若 $L$ 为非负非降凸函数，在负无穷趋零且 $J(L)=\int_{\mathbb R}L(s)e^{-s}ds<\infty$，则

$$
 \frac1{Kt}\sum_i L\big(\log(t/Q(|Y_i|))\big)
 \le 2J(L) Z\quad(t>0).\tag{2}
$$

确实，$L(s)=\int(s-b)_+\,L''(db)$，其中二阶导数按非负测度理解。这由从负无穷起积分两次得到。每个正部函数取 $u=2t e^{-b}$ 即可应用 $Z$，且 $J((s-b)_+)=e^{-b}$。所有积分均可用非负性换序。若左边改成 $Q(Y_i)$ 分母，左边只会变小。

## 2　通过门槛附近的分数

固定
$$
 \alpha=1/3,\quad b=2,\quad c=0.46,\quad
 v=(1-c)/b=0.27,\quad \beta=b/c .
$$
令 $s_i(t)=\log(t/P_i)$，分数和归一化总分为

$$
 g(s)=\begin{cases}
 c e^{\beta(s+v)},&s<-v,\\
 1+bs,&-v\le s<0,\\
 1,&0\le s\le1/\alpha,\\
 e^{\alpha s-1},&s>1/\alpha ,
 \end{cases}
 \qquad D_t=\frac1{Kt}\sum_i g(s_i(t)).
$$

$g$ 连续非降，$0\le(\log g)'\le\beta$ 几乎处处成立。其积分为
$$
 B=J(g)=\frac{ce^v}{\beta-1}+(c+b)e^v-(1+b)
       +1+\frac{\alpha}{1-\alpha}e^{-1/\alpha}.
$$

由于 $g(s)\ge1$ 对 $s\ge0$ 成立，BH 在水平 $q$ 拒绝至少一项时，某个 $t=kq/K$ 的 $D_t$ 至少为 $H=1/q$。另有两个性质。

**增长。** 所有实数 $s$ 和 $u\ge0$ 都满足
$$
 g(s+u)\ge\alpha u\,g(s).\tag{3}
$$
当 $s\ge1/\alpha$ 时用指数增长，当 $0\le s\le1/\alpha$ 时用 $g(x)\ge\alpha x$。当 $s<0$ 且 $s+u\le0$ 时，对数斜率至少为 $b$。剩下的情形令 $y=s+u\ge0$，则 $u g(s)\le(y+|s|)e^{-b|s|}\le\max(y,1/b)$，也足够。平段使得总积分较小，同时保留了这个增长下界。

**凸上界。** 令 $p_-=g(-1)$。取 $L_0(s)=g(s)$ 在 $s\le-1$ 的部分，其余部分取直线 $p_-+1+s$。在 $s\ge1/\alpha$ 再给直线加 $e^{\alpha s-1}-\alpha s$。所得函数非降凸，因为 $\beta p_-<1$ 且最后的附加项从零斜率起。在 $[-1,-v]$ 上用指数的端点弦，在 $[-v,0]$ 上用 $b>1$ 即知 $L_0\ge g$。所以
$$
 C_0=J(L_0)=e\left(1+\frac{\beta p_-}{\beta-1}\right)
      +\frac{\alpha^2}{1-\alpha}e^{-1/\alpha},\qquad
 \Pr\{\sup_{t>0}D_t>y\}\le 2C_0/y.
$$

## 3　剔除与其他高分坐标联系过弱的项

设 $w=0.59,\ \tau=0.104,\ d=1.55,\ f=0.61,\ R=4.7,\ z=2.2$。下文的 $R$ 表示欧氏半径。用
$$
 \begin{aligned}
 \Delta&=d-\log(1+\beta d)/\beta,\qquad h_0=d+1/\beta,\\
 \kappa&=\lambda(z)/z,\qquad
 \gamma=\frac{\tau}{\kappa}\left(\frac{f h_0}{R}\right)^2,\qquad
 A=\frac{2C_0 e^\Delta}{(1-f)\tau}.
 \end{aligned}
$$

固定门槛 $t$，写 $g_i=g(s_i(t))$，$\rho_{ij}=\langle v_i,v_j\rangle$。将 $X_i\ge z$ 的坐标中满足
$$
 X_i\sum_{j:X_j\ge z}(\rho_{ij})_+\,\lambda(X_j)g_j
 \ge\gamma KtH\tag{4}
$$
的项称为有效项。其余 $X_i\ge z$ 的项称为弱项。将不超过上端点 $p$ 的所有 $q$ 一并处理。对 $X_i<z$，由 $p e^v<Q(z)$，这些项的总分除以 $Kt$ 至多为 $\ell H$，其中
$$
 \ell=c(p e^v/Q(z))^\beta .
$$

令 $\mathcal B$ 为存在一个 BH 门槛使弱项的权重之和 $S>\tau KtH$。在这样的样本取该门槛及任意弱项子集 $I$。由 $\lambda(x)/x$ 在正半轴递减，舍去负内积并用 (4) 不成立得到
$$
 \left\|\sum_{i\in I}g_i\lambda(X_i)v_i\right\|^2
 \le\kappa\gamma KtH S .
$$

把 $G$ 改为 $G+y$，$\|y\|<R$。写 $D_i=\lambda(X_i)(-\langle v_i,y\rangle)_+$。取 $I$ 为下降的弱项，由柯西不等式，
$$
 \sum_{i\ {\rm 弱}} g_i D_i
 \le R\sqrt{\kappa\gamma KtH S}< f h_0 S .
$$
因为 $\lambda$ 递增，$\log P_i$ 的增量不超过 $D_i$。将门槛放至 $t e^\Delta$，每项保留的分数至少为
$$
 g_i\min(1,e^{\beta(\Delta-D_i)})\ge g_i(1-D_i/h_0).
$$
后一式在 $D_i\ge\Delta$ 由指数函数在 $d$ 的切线给出，其余处显然。因此整个半径 $R$ 开邻域上有 $\sup_t D_t>(1-f)e^{-\Delta}\tau H$。第 2 节界定其概率不超过 $Aq$。由高斯等周不等式和 $Ap<1$，
$$
 \Pr(\mathcal B)/q\le \Phi(\Phi^{-1}(Aq)-R)/q
 \le \Phi(\Phi^{-1}(Ap)-R)/p=:\varepsilon(p).\tag{5}
$$
最后的比例单调性可对 $\Phi(x-R)/\Phi(x)$ 求导，或用 $\phi(x-R)/\phi(x)$ 递增。于是，在 $\mathcal B$ 之外，任一首达高度 $u\in[(1-w)H,H]$ 的门槛，其有效项总分除以 $Kt$ 至少为 $u-(\tau+\ell)H$。

## 4　将全部首达判断放在同一条条件路径上

把 $K$ 个门槛按递减次序记为 $t_1,\ldots,t_K$。写 $E_l(u)$ 为 $D_{t_l}\ge u$ 首次成立。固定坐标 $i$，用密度 $g(-\log y)/B$ 在 $y>0$ 上取一个随机数。给定 $y$，在第 $l$ 个样本中取
$$
 \xi_l=Q^{-1}(t_l y),\qquad X_j(\xi_l)=\rho_{ij}\xi_l+\epsilon_j ,
$$
其中共用给定 $X_i$ 后的高斯回归残差，且 $\epsilon_i=0$。$t_l y\ge1$ 的样本直接忽略。令 $I_l$ 为在该样本中 $i$ 有效且首次于 $l$ 达到的高度集合，限制在 $[(1-w)H,H]$。首达判定在第 $l$ 个样本上重算所有更早的门槛。由于 $P_i$ 均匀，代换 $P_i=t_l y$ 后，第 3 节最后一项结论给出
$$
 \begin{aligned}
 &wH^2(1-w/2-\tau-\ell)
 \big(\Pr\{{\rm BH\ 拒绝}\}-\Pr(\mathcal B)\big)\\
 &\hspace{2em}\le \frac B K\sum_i\mathbb E\sum_l |I_l| .
 \end{aligned}\tag{6}
$$
这是将 $u-(\tau+\ell)H$ 在高度区间积分。右侧逐项保留有效与首达条件后，已去掉 $\mathcal B$ 的限制。

固定一次耦合。只保留 $|I_l|>0$ 的下标。它们的 $\xi_l\ge z$ 且递增。若 $l$ 为第一个保留项，用 (3) 和 $\lambda$ 递增，在 $\xi\ge\xi_l$ 有
$$
 D_{t_l}(\xi)\ge
 \frac{\alpha(\xi-\xi_l)}{Kt_l}
 \sum_{j:X_j(\xi_l)\ge z}(\rho_{ij})_+\lambda(X_j(\xi_l))g_j
 \ge \alpha\gamma H(\xi/\xi_l-1).
$$
任何更后的保留项都要求这个旧门槛的总分严格小于 $H$。所以全部保留下标在 $\log\xi$ 上的跨度至多为
$$
 T=\log(1+1/(\alpha\gamma)).
$$

用 $[x]$ 表示截入 $[(1-w)H,H]$，写 $Y_l=[D_{t_l}(\xi_l)]$。首次的长度不超过 $Y_l-(1-w)H$。相邻保留下标 $l<j$ 满足
$$
 |I_j|\le Y_j-[D_{t_l}(\xi_j)].
$$
若对所有旧门槛都有 $(-d[D_t]/d\log\xi)_+\le V$，相加并消去中间项，得到
$$
 \sum_l |I_l|\le wH+T V .\tag{7}
$$
空序列和只有一次命中的序列也满足。下面给所有门槛共用的随机上界 $V$。

## 5　反向变化的凸上界

只有 $\rho_{ij}<0$ 的坐标会让分数下降。把它们的残差除以自身标准差得到 $Y_j^*$，残差退化或未用的坐标补入独立标准正态。对这组残差用第 1 节的 $Z$。固定 $t,\xi>0$，写 $x=X_j(\xi)$，$s=\log(t/Q(x))$，$u=\log(t/Q(|Y_j^*|))$。由于 $|Y_j^*|\ge x+|\rho_{ij}|\xi$，有
$$
 u-s\ge|\rho_{ij}|\xi\lambda(x).
$$

任取费用系数 $L\ge0$。考虑 $g'(s)(u-s)-L g(s)$。它在下列非降凸函数 $F_L(u)$ 之下。先写 $y=u+v$，令
$$
 F_L^{(1)}(u)=
 \begin{cases}
 c\exp(\beta y-L-1),& y\le (L+1)/\beta,\\
 c(\beta y-L),& y>(L+1)/\beta.
 \end{cases}
$$
这是在 $s\le-v$ 对上式求最大。$-v<s<0$ 上的表达式对 $s$ 递减，故也不超过该界。平段可直接舍去。若 $s>1/\alpha$，令 $U=u-1/\alpha$。在 $U\le(L+1)/\alpha$ 时，最大值不超过 $\alpha U-L$，正值时由低段在 $s=0$ 的左导数给出的 $bu-L$ 控制。若 $U>(L+1)/\alpha$，最大值为 $e^{\alpha U-L-1}$，可将超过该直线的部分加回。故取
$$
 F_L(u)=F_L^{(1)}(u)+
 \mathbf1_{\{\alpha U>L+1\}}\big[e^{\alpha U-L-1}-(\alpha U-L)\big].
$$
新增项从零斜率起，保持凸性。分段积分得
$$
 \begin{aligned}
 J(F_L)&=\frac{c\beta^2}{\beta-1}e^{v-(L+1)/\beta}
    +\frac{\alpha^2}{1-\alpha} e^{-(L+2)/\alpha}\\
 &\le C e^{-L/\beta},\qquad C=J(F_0).
 \end{aligned}
$$

截断总分的导数非零时，未截断总分至多为 $H$。由 (2)，对各门槛同时成立的变化率上界是
$$
 V=\inf_{L\ge0}\big\{LH+2C Z e^{-L/\beta}\big\}.
$$
分数和截断在任意紧的正区间绝对连续，分段交点的导数无需单列。令 $z_0=\beta H/(2C)>1$。当 $Z\le z_0$ 时取 $L=0$，其余取 $\beta\log(Z/z_0)$，于是
$$
 V=2C\min(Z,z_0)+\beta H\log_+(Z/z_0),\qquad
 \mathbb E V\le 2C(2+\log z_0).
$$
这一步对同一组残差只付一次最大值的代价。没有乘上门槛总数。

## 6　常数与合并

将 (5) 至 (7) 合并。用 $q(2+\log(\beta/(2Cq)))$ 在所用区间内递增，有
$$
 \boxed{\displaystyle
 \frac{s_K(q)}q\le \varepsilon(p)+
 \frac{B}{1-w/2-\tau-\ell}
 \left[1+\frac{2CTp}{w}
 \left(2+\log\frac{\beta}{2Cp}\right)\right].}
$$

[常数核验](uniform.py)在 128、224 比特计算。两档另用分段原函数核查 $B,C_0,C$ 的积分。$B<1.427399,\ C_0<2.794524,\ C<2.703818,\ T<6.442285$。未提前舍入时得到下表，上界均向上取整。

|上端 $p$|低分部分 $\ell$|例外概率除以 $q$|$\mathbb E V$ 在端点的上界|全零上界除以 $q$|
|---:|---:|---:|---:|---:|
|0.002|0.000325|0.033585|43.242007|4.653939|
|0.0018|0.000206|0.012115|43.811758|4.433799|

见[普通记录](logs/uniform.txt)和[加密记录](logs/uniform-fine.txt)。两档验证的是常数代入及积分恒等式。上文的首达耦合、等周步骤和凸函数上界需要逐条数学审查。
