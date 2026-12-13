# 高斯 Simes 检验在所有维数上一致的首项

**定理 1。** 对任意 $K\ge1$，设 $X_1,\ldots,X_K$ 为联合中心高斯，方差均为 1，相关矩阵可奇异。每个坐标预先指定单侧 $P_i=\bar\Phi(X_i)$ 或双侧 $P_i=2\bar\Phi(|X_i|)$，其中 $\bar\Phi=1-\Phi$。单侧的相反方向可吸收到 $X_i$ 的符号中。令 $S=\min_{1\le k\le K} KP_{(k)}/k$。则

$$
 \boxed{\displaystyle
 \lim_{q\downarrow0}\ \sup_{K,\Sigma,\text{侧别}}
 \frac{\Pr(S\le q)}q=1.} \tag{1}
$$

所有维数及相关矩阵可随 $q$ 变化。这里只断言首项。单侧模型即使在二维也可能严格超过 $q$，双侧的有限水平精确不等式也不能从 (1) 推出。

**思路。** 在越来越严格的阈值上观察经验计数。固定一次高度，找第一次达到该高度的时刻。按当时每个坐标的贡献分摊其概率。对同一坐标，用同一组残差耦合所有时刻的条件样本。若其他项随该坐标一同变得显著，首达高度的各段互不重叠。反方向的项可能造成重叠。为控制这项损失，采用通过门槛后仍缓慢增加的分数。高斯等周不等式确保大部分贡献来自具有足够正相关的坐标。沿这种坐标增加条件值，旧的分数很快就足够高，因此只需在**有界的对数区间**上累计反向变化。最后用高斯尾比和残差的粗界控制这段总变化。

## 1　工具与约定

令
$$
 D(t)=\frac{\#\{i:P_i\le t\}}{Kt},\qquad M=\sup_{0<t\le1}D(t)=1/S .
$$
对 $t>1$ 仍按公式定义 $D(t)$，其值不超过 1。我们使用 [Wei，2026，定理 2.1、推论 2.2](https://arxiv.org/abs/2611.40273v1) 的粗界
$$
 \Pr(M\ge x)\le 2e/x. \tag{2}
$$
全部为双侧时常数是 $e$。将单侧也换为双侧，每个 $p$ 值至多变成原来的两倍，故 (2) 对混合侧别成立。另一工具为标准高斯等周不等式，若标准高斯测度 $\gamma(B)\le p$，且集合 $A$ 的半径 1 开邻域包含在 $B$ 内，则
$$
 \gamma(A)\le \Phi(\Phi^{-1}(p)-1).
$$
这是 [Borell 的高斯等周定理](https://doi.org/10.1007/BF01425510) 的直接形式。特别地，$p=O(q)$ 时右侧为 $o(q)$，常数与高斯向量的维数无关。全部事件可在 $X_i=a_i^\top G$ 的表示里处理，$G$ 是某个有限维标准高斯，$\|a_i\|=1$。

记 $H=1/q$，固定 $0<\epsilon<1/10$，$p=1/\epsilon$。常数除明确注明外可依赖 $\epsilon$，不依赖 $K,\Sigma,q$。令
$$
 f(w)=\min(w^{-\epsilon},w^{-p}),\quad
 B=\int_0^\infty f(w)\,dw=\frac1{1-\epsilon}+\frac1{p-1},\quad
 F_t=\frac1{Kt}\sum_i f(P_i/t).
$$
$f$ 递减，关于 $-\log w$ 的对数斜率在 $[\epsilon,p]$ 内。由层集积分，任意非负递减可积函数 $g$ 满足
$$
 \frac1{Kt}\sum_i g(P_i/t)\le M\int_0^\infty g(w)\,dw . \tag{3}
$$
因为对任意 $w>0$ 有 $\#\{i:P_i\le tw\}/(Kt)\le wM$。因此 $D(t)\le F_t\le BM$。

## 2　离散首达与中央区间

取 $t_j=q e^{-j\epsilon}$，$0\le j\le J=\lceil(\log K)/\epsilon\rceil$，$v_j=\bar\Phi^{-1}(t_j)$。如 $S\le q$，在某个 $t=kq/K$ 有 $D(t)\ge H$。取不小于 $t$ 的最小格点，则 $\max_j F_{t_j}\ge e^{-\epsilon}H$。记 $a=e^{-2\epsilon},\ b=e^{-\epsilon}$，取高度 $aH\le u\le bH$。记 $E_j(u)$ 为按下标递增顺序，首次有 $F_{t_j}\ge u$ 恰在 $j$。

先排除 $M>L H$，其中 $L=2e/\epsilon$。其概率至多 $\epsilon q$。选定充分小、只依赖 $\epsilon$ 的 $\eta\in(0,1)$，使
$$
 L\left(\frac{\eta^{1-\epsilon}}{1-\epsilon}
 +\eta^{p-1}\left(1+\frac1{p-1}\right)\right)\le\epsilon .
$$
对每个 $t=t_j$ 定义中央集 $A_t=\{i:\eta\le P_i/t\le1/\eta\}$。在 $M\le LH$ 上，非中央项对任一 $F_t$ 的总贡献至多 $\epsilon H$。确实，小端用 $w^{-\epsilon}\mathbf1_{w\le\eta}$，大端用 $\min(\eta^p,w^{-p})$ 作为递减上界套用 (3)。中央项的分数在 $[\eta^p,\eta^{-\epsilon}]$ 内。

以下取 $q$ 充分小。对中央项以 $d_i=\sigma_i a_i$ 为它的有向单位向量，单侧 $\sigma_i=1$，双侧 $\sigma_i=\operatorname{sign}(X_i)$。令 $c_i=1,2$ 分别对应单、双侧。则 $P_i=c_i\bar\Phi(d_i^\top G)$。对 $v=\bar\Phi^{-1}(t)$，存在常数 $D_0$ 使
$$
 v-D_0/v\le d_i^\top G\le v+D_0/v . \tag{4}
$$
这是由 $\bar\Phi(v+s/v)/\bar\Phi(v)\to e^{-s}$ 在两个固定的 $s=\pm D_0$ 处及单调性得到，对所有 $t\le q$ 一致成立。

## 3　排除正相关总量太小的贡献

称中央项 $i$ 为好项，如果
$$
 \sum_{k\in A_t}(d_i^\top d_k)_+\ \ge\ \frac{KtH}{v^2} . \tag{5}
$$
令 $B_t$ 为中央集内不满足 (5) 的项，$\alpha=\epsilon\eta^\epsilon$。证明
$$
 \Pr\{\exists j:\ |B_{t_j}|\ge \alpha K t_j H\}=o(q) . \tag{6}
$$
在这个事件的任一样本点取相应的 $t$，设 $m=|B_t|$。对任何子集 $I\subseteq B_t$，
$$
 \left\|\sum_{i\in I}d_i\right\|^2
 \le \sum_{i\in B_t}\sum_{k\in A_t}(d_i^\top d_k)_+
 \le m KtH/v^2\le m^2/(\alpha v^2).
$$
若 $\|g\|<1$，使 $d_i^\top g<-3/(\sqrt\alpha\,v)$ 的下标数至多 $m/2$，否则在这些下标上求和即与上式和 Cauchy–Schwarz 矛盾。故在 $G+g$ 上至少 $m/2$ 项的有向投影仍不小于 $v-(D_0+3/\sqrt\alpha)/v$。双侧项也可继续用原先的方向给出通过的充分条件。由同一尾比，存在固定 $C$ 使这些项的新 $p$ 值都不超过 $Ct$，因此
$$
 M(G+g)\ge \frac{m}{2KCt}\ge\frac{\alpha H}{2C}.
$$
由 (2)，后一事件概率为 $O_\epsilon(q)$。整个 (6) 左边事件的半径 1 邻域都落在这一共同事件内，故等周不等式给出 (6)。这里没有按网格点数求和。

将 $M>LH$ 和 (6) 的事件合并记为 $\mathcal B$。在其补集上，每个时刻的坏中央项对 $F_t$ 贡献至多 $\alpha H\eta^{-\epsilon}=\epsilon H$。于是对每个 $u\in[aH,bH]$，
$$
 (a-2\epsilon)H\Pr\{S\le q,\ \mathcal B^c\}
 \le \sum_{j=0}^J\frac1{Kt_j}\sum_i
 \mathbb E\big[f(P_i/t_j)\mathbf1_{\{i\text{ 为好项}\}}\mathbf1_{E_j(u)}\big]. \tag{7}
$$
右侧可去掉对 $\mathcal B^c$ 的要求，因为各项非负。

## 4　条件样本与首达时间的范围

固定 $i$。令 $W$ 在 $[\eta,1/\eta]$ 上具有密度 $f(w)/B_0$，其中 $B_0=\int_\eta^{1/\eta}f(w)\,dw\le B$。令 $\sigma=1$（单侧）或取独立对称符号（双侧）。共用同一组高斯回归残差 $\xi_k$，它们独立于 $W,\sigma$，$\xi_i=0$。定义路径
$$
 X_k(x)=\rho_{ik}\sigma x+\xi_k,\qquad
 x_j=\bar\Phi^{-1}(t_jW/c_i).
$$
于是 $x_j$ 严格递增，且 $v_j/2\le x_j\le2v_j$。第 $j$ 套样本取 $x=x_j$。由 $P_i$ 的均匀性和高斯回归，(7) 右侧正好等于
$$
 \frac{B_0}K\sum_i\sum_{j=0}^J
 \Pr\{\text{第 }j\text{ 套样本中 }i\text{ 为好项且 } E_j(u)\text{ 成立}\}. \tag{8}
$$
第 $j$ 套样本里的首达判断对**全部过去的阈值**都使用同一个 $X(x_j)$。写 $F_l(x)=F_{t_l}(X(x))$。

固定上述随机量的一次实现。若第 $l$ 套样本中 $i$ 是好项，则对 $x\ge x_l$，只保留当时中央集内与它有正内积的坐标。沿原有方向 $d_k$，它们的投影增长率为 $(d_i^\top d_k)_+$，且初值至少 $v_l/2$，故双侧时也保持原符号。正态逆 Mills 比 $\lambda(y)=\phi(y)/\bar\Phi(y)$ 满足 $\lambda(y)\ge y$，因此这些项的分数增长率至少为 $\epsilon\eta^p(v_l/2)(d_i^\top d_k)_+$。其他项总是非负，故由 (5) 得
$$
 F_l(x)\ge \frac{\epsilon\eta^p H}{2v_l}(x-x_l). \tag{9}
$$
特别地，一旦 $x\ge x_l+2 b v_l/(\epsilon\eta^p)$，此前的阈值 $t_l$ 已达到所有目标高度。

将所有使 (8) 中事件对某个 $u\in[aH,bH]$ 成立的下标升序列为 $j_1,\ldots,j_s$。由 (9)，当 $s\ge1$ 时，
$$
 \log(x_{j_s}/x_{j_1})\le \log(1+4 b/(\epsilon\eta^p))=:C_\epsilon . \tag{10}
$$
这是唯一需要正相关条件的时间限制。无须假设整个分数路径单调。

## 5　反向变化的积分

固定一个旧阈值 $t_l$。将 $F_l(x)$ 截到 $[aH,bH]$，记为 $T_l(x)$。在任何有限正区间内这些函数绝对连续。我们给出对所有 $l$ 通用的随机上界
$$
 \left(-\frac{d T_l(x)}{d\log x}\right)_+\le Z_i,\qquad
 \mathbb E Z_i=O_\epsilon(1+\log H). \tag{11}
$$
导数在几乎处处意义下使用。

若 $|\rho_{ik}|<1$，令 $R_k=|\xi_k|/\sqrt{1-\rho_{ik}^2}$，其余项用附加标准正态的绝对值作 $R_k$。以 $2\bar\Phi(R_k)$ 为一组双侧残差值，记其硬计数最大比为 $M_i$。取绝对值前的标准化残差与补充的独立标准正态联合高斯，故 $\Pr(M_i>y)\le e/y$。由 (3) 和二倍缩放，
$$
 \frac1{Kt_l}\sum_k f(\bar\Phi(R_k)/t_l)\le 2B M_i . \tag{12}
$$

只考察当前分数随 $x$ 下降的项。对单侧令 $y=X_k(x)$，对双侧令 $y=|X_k(x)|$。下降时 $y'=-|\rho_{ik}|$，因而 $R_k\ge y+|\rho_{ik}|x$，退化残差时右端为零。由 $\lambda$ 递增及 $f$ 的对数斜率下界，
$$
 \epsilon |\rho_{ik}| x\lambda(y)
 \le\epsilon\log\frac{c_k\bar\Phi(y)}{\bar\Phi(R_k)}
 \le\log\frac{f(\bar\Phi(R_k)/t_l)}{f(P_k(x)/t_l)} .
$$
设当前下降项的归一化分数之和为 $d$。每项对数下降率至多 $p|\rho_{ik}| x\lambda(y)$。以上式乘以各自的归一化分数求和，再以这些分数为权重对 $\log$ 用 Jensen 不等式和 (12)，得到总下降率至多
$$
 (p/\epsilon)d\log(2B M_i/d).
$$
$d=0$ 时记为零。对截断函数，只在 $F_l(x)\le bH$ 时需要考虑这个界，所以 $d\le H$。令 $R=2BM_i$，可取
$$
 Z_i=\frac p\epsilon
 \begin{cases}
 R,&R\le H,\\
 H(1+\log(R/H)),&R>H .
 \end{cases}
$$
这利用了 $z\log(1/z)\le1/e$。用 $\Pr(R>y)\le 2Be/y$ 积分即得 (11)。特别地，$R>H$ 时的对数部分期望至多 $H\int_1^\infty(2Be/(Hv))\,dv/v=2Be$。残差的最大比不要求有维数一致的一阶矩。

## 6　首达区间长度求和

仍在同一条条件路径上考虑 (8)。记 $Y_d=T_{j_d}(x_{j_d})$。第一次列中的高度集长度至多 $Y_1-aH$。相邻两个下标 $l=j_{d-1}<j=j_d$，若第 $j$ 套样本首次在 $j$ 达到高度 $u$，则
$$
 F_l(x_j)<u\le F_j(x_j).
$$
因此其高度集长度至多
$$
 Y_d-T_l(x_j)\le Y_d-Y_{d-1}+Z_i\log(x_j/x_l).
$$
各下标均有非空高度集，截断后右侧仍非负，单个端点的长度为零。求和并用 (10)，得到所有高度集的长度之和至多 $(b-a)H+C_\epsilon Z_i$，空列表时也成立。该估计对路径成立，完全容许各高度集相互重叠。

对 (7) 在 $[aH,bH]$ 上积分，由 (8)、(11) 得
$$
 (a-2\epsilon)H\Pr\{S\le q,\ \mathcal B^c\}
 \le B\left(1+O_\epsilon\left(\frac{1+\log H}{H}\right)\right).
$$
加入 $\Pr(\mathcal B)\le\epsilon q+o_\epsilon(q)$，对维数、相关矩阵和侧别取上确界，先令 $q\downarrow0$ 再令 $\epsilon\downarrow0$。因 $a\to1,\ B\to1$，得到 (1) 的上界。下界取 $K=1$ 即有。证毕。

## 7　混合模型推论

设 $f_K(q)$ 沿用 Lyu 与 Wang 的单侧模型，$s_K(q)$ 为其全零最坏值。由 (1) 和独立配置，$s_K(q)\sim q$ 对所有维数一致。记 $S_0$ 为只用真零得到的 Simes 值，由 [Su 的 FDR-linking 比较](https://arxiv.org/abs/1812.08965)，
$$
 \mathrm{FDR}\le q+q\int_q^1 \Pr(S_0\le s)\,\frac{ds}{s^2}.
$$
给定任意 $\delta>0$，由 (1) 在某个固定小水平以下可用 $(1+\delta)s$ 上界，其余部分贡献 $O_\delta(q)$。结合[分层单调构造](highdim.md)与[联合序列下界](../audit/superposition.md)式 (4)，得到
$$
 \boxed{\displaystyle \sup_K f_K(q)\sim q\log(1/q).}
$$
更强地，在任意 $\liminf\log K/\log(1/q)\ge2$ 的联合序列上，$f_K(q)\sim q\log(1/q)$。上界允许备择取决于全部真零，下界只用各自潜变量的单调阶梯函数。这一结论不直接适用于要求备择是高斯均值平移的更小模型。

## 8　来源与核查状态

本证明依赖 Wei 的高斯计数粗界，采用其按尺度排列和首达换测度的思路。[有限网格版](records.md)给出不用等周不等式时的显式系数。这里进一步使用固定半径的高斯等周、持续增长的分数、随条件样本变化的高度区间和残差对数导数。单侧固定维数的已知首项见 [Lyu 与 Wang](https://arxiv.org/abs/2611.19589v1) 命题 2.2，双侧固定维数的精确小水平结论见 [Zhang](https://arxiv.org/abs/2611.02513v1) 定理 2.1。以上为研究证明稿，尚需独立同行审查。

