# 全零 Simes 概率的有限维上界及单信号比较区间

令 $K$ 个高斯真零具有任意半正定相关阵，边际标准正态。每项预先指定单侧 $P_i=\bar\Phi(X_i)$ 或双侧 $P_i=2\bar\Phi(|X_i|)$。单侧方向可吸收到符号中。令
$$
 z(p)=\bar\Phi^{-1}(p),\quad h=q/K,\quad H_K=\sum_{r=1}^K\frac1r,
 \qquad S=\min_{1\le r\le K}\frac{K P_{(r)}}{r}.
$$

**定理。** 对 $0<q\le\bar\Phi(2)$，若全部为单侧，
$$
 \Pr(S\le q)\le q\{1+7q H_K z(h)^2\}. \tag{1}
$$
任意混合侧别有
$$
 \Pr(S\le q)\le q\{1+14q H_K z(h/2)^2\}. \tag{2}
$$
系数 7 和 14 可乘改进因子 $(K-1)/K$。特别地，$\log K=O(\log(1/q))$ 时上界为 $q+O(q^2\log^2(1/q))$。这里的误差界依赖维数。对于固定的 $K$，另一个[路径界](phase.md)第 2 节给出单侧的 $q+(K-1)q^2$。

## 1　条件路径上的弱相关计数

记 $c_i=1$ 或 2 为侧别，$Z=\max_i z(h/c_i)\ge2$。用 $R$ 表示 BH 最大可行秩。在 $R>0$ 时，恰好有 $R$ 项通过 $Rh$，每项分到的份额为 $1/R$。固定锚点 $i$，将其 $P$ 值设为 $th$，$0<t\le K$，对应有向正态分数为
$$
 x(t)=z(th/c_i).
$$
单侧取正方向，双侧先独立等概率选定符号 $\sigma_i$。固定该符号与对 $X_i$ 回归得到的一组残差，令所有其他分数随 $x(t)$ 线性改变。写 $R(t)$ 表示此时实际秩。锚点贡献为
$$
 h\mathbb E I_i,\qquad
 I_i=\int_0^K\frac{\mathbf 1\{i\text{ 被拒}\}}{\max(1,R(t))}\,dt ,
$$
因为 $P_i$ 均匀，与残差及符号独立，而 $P_i>q$ 时不会被拒。锚点被拒必有 $R(t)\ge t$，故 $I_i\le 1+\log K$。

各同伴 $j\ne i$ 的标准化残差记作 $E_j$，方差为零的残差可另补独立标准正态。全为单侧时令 $U_j=\bar\Phi(E_j)$，$C=7/2$。混合侧别时令 $U_j=2\bar\Phi(|E_j|)$，$C=7$。则各 $U_j$ 都均匀，彼此不要求独立。令
$$
 \delta=\max_{1\le r\le K}\frac{\#\{j\ne i:U_j\le C rh\}}r.
$$
最大值移至每一项计数内给出
$$
 \mathbb E\delta\le \sum_{j\ne i}\mathbb E\max_r
                 \frac{\mathbf1\{U_j\le C rh\}}{r}
 \le C(K-1)h H_K. \tag{3}
$$
最后一步按 $U_j$ 首次通过的秩划分，每一箱概率至多 $Ch$。

以下证明在任意 $1\le t\le K$、$R(t)=r>0$ 且锚点被拒的样本上，至少 $(1-\delta)r$ 项通过者与锚点有足够大的同向斜率。此时 $2\le x(t)\le Z$。记 $\lambda(v)=\phi(v)/\bar\Phi(v)$。用到对 $v\ge2$ 的两个基本界
$$
 \bar\Phi(2)e^{-2v^2/3}\le \bar\Phi(v),\qquad
 v<\lambda(v)<v+1/v.
$$
第二式为 Mills 界。第一式由 $\lambda(v)<4v/3$ 从 2 积分即得。

在该时刻，令 $y_j$ 为同伴 $j$ 的有向分数，单侧取 $X_j$，双侧取使分数非负的符号 $\sigma_j$。固定此时所选符号，记
$$
 y_j=\rho_j x(t)+\sigma_j\sqrt{1-\rho_j^2} E_j,\qquad
 \rho_j=\sigma_i\sigma_j\operatorname{corr}(X_i,X_j),\quad
 v_j=z(rh/c_j).
$$
称通过者 $y_j\ge v_j$ 中满足 $\rho_j\ge1/(v_jZ)$ 的为强相关通过者，锚点自身也计入。若未达这一斜率，则 $\sigma_j E_j\ge v_j-1/v_j>0$，退化的 $|\rho_j|=1$ 情形不可能是此类通过者。由 $\lambda$ 递增和 Mills 界，
$$
 \frac{\bar\Phi(v_j-1/v_j)}{\bar\Phi(v_j)}
 \le\exp(\lambda(v_j)/v_j)\le e^{5/4}<7/2 .
$$
因此 $U_j\le C rh$，这样的同伴至多有 $\delta r$ 个。这证明了所需的计数断言。

## 2　用末次通过控制此前的秩

下证逐路径
$$
 I_i\le 1+2\delta Z^2. \tag{4}
$$
若 $\delta\ge1/3$，由 $\log K=\log(q/h)\le\log(\bar\Phi(2)/\bar\Phi(Z))\le 2Z^2/3$ 和粗界即得。否则，取锚点被拒的最后时刻 $t_*$，记 $r=R(t_*)$，则 $1\le t_*\le r$。最后时刻存在，因为在 $t=1$ 锚点必被拒，而在紧区间 $[1,K]$ 上每个秩的可行性及锚点过该秩的条件均为闭条件。

记 $x_*=x(t_*)$，取
$$
 A=Z\log(1/(1-\delta)),\qquad
 t_0=\frac{c_i}h\bar\Phi(x_*+A).
$$
当 $t\le t_0$，沿末时刻原定的各个符号，每个强相关通过者的有向分数至少提高 $A/(v_j Z)$。另一方面，由 $-dz(p)/d\log p=1/\lambda(z(p))$ 得
$$
 z((1-\delta)rh/c_j)-v_j
 \le\frac{\log(1/(1-\delta))}{v_j}=\frac A{v_j Z}.
$$
故至少 $(1-\delta)r$ 项的 $P$ 值都不超过 $(1-\delta)rh$。取向上取整的秩可知 $R(t)\ge(1-\delta)r$。

在 $(0,t_*]$ 中，以 $t_0$ 为界，前段被积函数至多 $1/((1-\delta)r)$，后段至多 $1/t$。因 $\log(t_*/t_0)\ge x_* A\ge-\log(1-\delta)$，得
$$
 I_i\le\frac{t_0}{(1-\delta)r}+\log(t_*/t_0)\le 1+\log(t_*/t_0).
$$
利用 $2\le x_*\le Z$ 和 $\delta\le1/3$，
$$
 \log(t_*/t_0)=\int_0^A\lambda(x_*+u)\,du
 \le \frac54 ZA+\frac{A^2}2,\qquad
 A\le\frac54\delta Z .
$$
这里用了 $-\log(1-\delta)\le\delta+\delta^2/(2(1-\delta))$。汇总后 $\delta Z^2$ 的系数至多
$$
 \left(\frac54\right)^2\left(1+\frac16\right)<2.
$$
这就得到 (4)。代入 (3) 后对锚点求和，得 (1)、(2)。证明不依赖维数无关的 Simes 先验界。

## 3　单信号比较的更长区间

沿用[交点定理](phase.md)的全部模型和记号。对任意固定
$$
 0<c<\frac{\log2}{21\sqrt{6\pi}},
$$
例如 $c=1/150$，其定理 2 的唯一交点及两侧严格比较在更长的
$$
 0<q\le\frac{c}{\sqrt n(\log n)^{5/2}}
$$
上也成立，交点展开不变。

只需补上从原区间上端 $0.1n^{-3/2}(\log n)^{-1/2}$ 至新上端之间的比较。令 $K=n+1$，$z=z(h)$。在补充区间 $z^2$ 介于 $(3+o(1))\log n$ 与 $(5+o(1))\log n$ 之间。[交点定理](phase.md)的式 (9)、(10) 给出一致的
$$
 \frac{f_n(q)-q}h\ge(1+o(1))\frac{\log2}{\sqrt{2\pi}}\frac{\sqrt n}{z},
$$
因为 $1+nq=o(\sqrt n/z)$。由 (1)
$$
 \frac{s_{n+1}(q)-q}{h}\le7(n+1) q H_{n+1} z^2 .
$$
将两侧各除以 $\sqrt n/z$。因 $d\log(q z^3)/d\log q=1-3/(z\lambda(z))>0$，后一上界在归一化后至多为 $7\cdot3^{3/2}c+o(1)$，只需代入新区间右端点。这严格小于 $\log2/\sqrt{2\pi}$。故在整个补充区间 $f_n(q)>s_{n+1}(q)$，结论成立。

此处只加强单信号与全零的比较范围，单信号那一侧仍要求真零相互独立或两两非正相关。没有证明更大水平上无其他交点，也未作端到端形式化。
