# 预先指定真假项数时，允许真零数超过备择数的任意固定幂

本篇扩展[固定真假数目的联合极限](../../night/dimension/counts.md)。用单侧模型 $P_i=\Phi(X_i)$，备择是各自标准正态潜变量的非降函数。协方差可以依赖维数和水平。$f_{n,K}(q)$ 是恰好 $n$ 个真零时 BH 错误发现率的上确界。这里备择数记为 $s=K-n$。取
$$
 0<q<1,\quad h=q/K,\quad a=nh,\quad M=\min(s,1/a),\quad L=\log M .
$$

**定理。** 如果 $M\to\infty$ 且
$$
 \log_+(n/s)=o\left(\frac{L^{3/2}}{\sqrt{\log L}}\right), \tag{1}
$$
则 $f_{n,K}(q)\sim a L$。若再假设 $\log(1/(1-q))=o(L)$，即使要求正定相关阵、真零两两严格正相关、备择为严格递增实解析函数且逐点严格小于对应的真零变换，上确界也有相同首项。

例如 $s\to\infty,\ q=1/s,\ n=\lceil\exp((\log s)^{4/3})\rceil$ 满足条件。此时 $M=s$，$n/s$ 超过 $s$ 的每个固定幂。前一版增长条件不覆盖此例。另一方面，[极稀疏上界](sparse.md)表明不能完全取消对真假数目比例的限制。

## 1　用长度可变的编号表示真零

上界与[前稿](../../night/dimension/counts.md)第一节相同。证明下界时，先设 $s\le M^2$。写 $H=\log n$。由 (1) 有 $H=o(L^{3/2}/\sqrt{\log L})$。固定 $0<\theta,\delta<1/4$，设
$$
 R_*=M^{1-\theta},\quad z_t=-\Phi^{-1}(th),\quad b=z_{R_*},\quad
 B=\sqrt{2H+\theta L},\quad B_0=\sqrt{2H+\theta L/2},\quad \eta=B/b .
$$
由于 $R_*h\le M^{-\theta}/n$，在右端概率使用 Mills 界得到
$b^2\ge 2H+2\theta L-O_\theta(\log L)>B^2$。这里 $\log(H+L)=O(\log L)$ 足够，实际 $b$ 可以远大于此下界。仍用 $T(t)=b(b-z_t)$，在 $1\le t\le R_*$ 有
$$
 -L\le T(t)\le0,\qquad
 \kappa=\tfrac12\sqrt{\theta/(\theta+2)}
 \le\frac{dT}{d\log t}\le1.
$$
因为 $z_t^2-b^2\le2\log(R_*/t)\le2L$，由 Mills 比可直接代入。

取
$$
 d=\left\lceil\frac{32}{\delta}(1+H/L)\right\rceil,\qquad
 N=\lceil n^{1/d}\rceil,\qquad t_*=\sqrt{6\log L}.
$$
现在 $d$ 可以无界。重要的四条估计是
$$
 N\le2M^{\delta/32},\quad
 d=o(\sqrt{L/\log L}),\quad
 B\sqrt d\, t_*=o(L),\quad
 d\,M^{-\theta/(4d)}=o(1). \tag{2}
$$
第三条由 $B^2d t_*^2=O_{\theta,\delta}((H+L)^2\log L/L)=o(L^2)$ 得到。

从 $\{1,\ldots,N\}^d$ 注入编号 $n$ 个不同的 $\sigma$。取独立标准正态 $Z,G_{ij}$，定义
$$
 X_\sigma=\sqrt{1-\eta^2}Z+\frac{\eta}{\sqrt d}\sum_i G_{i,\sigma_i},
 \qquad P_{ij}=\sqrt{1-\eta^2}Z+\eta\sqrt d\,G_{ij},\qquad
 A_{ij}=b(P_{ij}+b).
$$
真零为 $\Phi(X_\sigma)$，辅助变量 $P_{ij}$ 是高斯分数，方差 $\tau^2=1+(d-1)\eta^2$。给定 $X_\sigma=-z_t$，$u=\log t/L\in[\delta,1-\theta]$。以下结论对 $\sigma,t$ 一致成立。

**匹配分数。** 匹配字母的 $G_{i,\sigma_i}$ 距条件均值 $-\eta z_t/\sqrt d$ 都不超过 $t_*$，例外概率至多 $2d L^{-3}=o(1)$。相减消去 $Z$ 可得
$$
 |A_{i,\sigma_i}-T(t)|\le 2B\sqrt d\,t_*=o(L),
 \qquad d^{-1}\sum_i A_{i,\sigma_i}=T(t).
$$

**错配分数。** 其余字母仍相互独立，且独立于 $Z$ 和匹配字母。所有 $|\sqrt d\,G_{ij}|\le B_0$ 的要求只对错配者施加，由并集界，失败概率至多
$$
 2dN\exp(-B_0^2/(2d))\le 4d M^{-\theta/(4d)}.
$$
对每个错配者于是有
$$
 A_{ij}-T(t)\ge B(B-B_0)-B\sqrt d\,t_*
 \ge (\theta/4-o(1)) L .
$$
因此每处替换一个字母都会严格增加相应项，$\sigma$ 对应的真零是唯一最小项。此外匹配者的 $P$ 都为负，而错配者满足
$$
 P_{ij}\le -(1-\eta^2)z_t+\eta B_0+\eta\sqrt d\,t_* < b\le \tau b .
$$
最后的严格不等式来自 $B(B-B_0)\ge\theta L/4$ 与 (2)。这一步不需要 $B-B_0$ 大到常数乘 $\sqrt L$。

**竞争编号数。** 固定满足匹配限制的字母和 $Z$，暂不限制错配者。取预定有限多个 $v\in[u,1-\theta]$。对其余任一编号，设不同字母有 $k=xd\ge1$ 个。该真零通过 $M^v h$ 需要一个方差为 $x$ 的中心正态量不超过
$$
 -xB+\frac{(v-u)L}{B}+x\sqrt d\,t_* .
$$
这由两编号分数作差，及 $z_t-z_{M^v}\le(v-u)L/b$ 得到。这样的编号数至多 $\binom dk N^k\le4^d e^{xH}$。令 $l=(v-u)L$，则
$$
 xH-\frac{(xB-l/B-x\sqrt d\,t_*)_+^2}{2x}
 \le xH-xB^2/2+l+xB\sqrt d\,t_*\le l+o(L).
$$
这里先用 $(c-e)_+^2\ge c^2-2ce$，所以对趋零的 $x$ 也一致。计入 $4^d$ 和 $k$ 求和仅再增 $O(d+\log d)=o(L)$ 的对数误差。故条件期望至多为 $M^{v-u+o(1)}$，由 Markov 不等式，除去 $o(1)$ 的概率，每个这样的 $v$ 处的竞争数至多 $M^{v-\delta/2}$。

## 2　备择与最终秩

使用[前稿第 3 节](../../night/dimension/counts.md)的有限分段。为明确增长的 $d$ 对论文的影响，以下重列构造与计数。令 $[\delta,1-\theta]$ 等分为 $J$ 段 $[\alpha,\beta]$，宽度 $w<\min(\delta/10,\theta/100)$。再取 $0<\gamma<w/4$。只计入 $u\in[\alpha+\gamma,\beta-\gamma]$。每段有激活秩 $r_0=\lceil M^\alpha\rceil$、复制数 $m=\lceil M^{\alpha-\delta/4}\rceil$。网格步长 $\Delta=1/L$，最高点 $H_0=T(M^\beta)+\kappa\gamma L/3$，向下直到首次小于或等于 $T(M^\alpha)-\kappa\gamma L/3$。每个字位、字母和网格点 $y$ 对应 $m$ 个备择。在 $A_{ij}\le y$ 时取 1，否则取 $r_0 h$，符合以 $-P_{ij}/\tau$ 为自身输入的非降性。

每段共需 $O(d N L^2m)=o(M^\alpha)$ 个名额，且 $mdL^2/M^\alpha=o(1)$，这两条均由 (2) 保证。写 $A(r)$ 为到第 $r$ 秩已激活的上述备择名额总数。对该秩所在的段定义
$$
 F_r=\lfloor md[(H_0-T(r))/\Delta+4]\rfloor,\qquad
 C_r=r-1-A(r)+F_r .
$$
第一段以前令 $C_r=r-1$，全部只定义至 $\lfloor R_*\rfloor$。将 $C_r$ 换成从当前到末端的最小值，再在 $\lfloor R_*/L^2\rfloor$ 冻结，以这些非降整数作常数备择的累计通过数。它们非负，同段 $C_r$ 非降，因为 $md L/r=o(1)$。离边界至少 $\gamma$ 的内部 $u$ 所对应的 $r=\lceil t\rceil$ 处，后续各段 $C$ 均大于当前值，且尚未冻结。所有可能通过的备择名额总数为 $o(R_*)<s$，余项取 1。

在上节的良好状态中，所有错配字母在当前段通过，前段全部通过。匹配误差小于任意固定正数乘 $L$，总平均精确等于 $T(t)$，所以当前段的失败数在 $md(H_0-T(t))/\Delta$ 与该量加 $md$ 之间。因此 $\lceil t\rceil$ 可行。对各候选秩所在段使用该段右端点 $\beta$ 的竞争数界，有 $M^{\beta-\delta/2}=o(m)$。同段更高的可行秩须满足 $T(r)-T(t)\le5\Delta$，从而 $r\le t\exp(5/(\kappa L))$。后面各段的匹配字母在全部格点失败，较允许数至少多 $md[\kappa\gamma L/(3\Delta)-4]$，所以至 $R_*$ 为止均不可行。未来最小值与冻结只会减少更高秩的常数通过数。

若有超过 $R_*$ 的可行秩，必有至少一半的通过项为真零。此时真零的 Simes 值至多 $2a$。由于真零正相关，这个事件的概率至多 $2a$。每个样本只可能因唯一最小项被计入一次，删去该事件的损失也至多 $2a$。对其余良好状态计入 $e^{-5/(\kappa L)}/t$，按各编号积分得到
$$
 \mathrm{FDR}\ge (1-o(1)) aL(1-\theta-\delta-2J\gamma)-2a .
$$
依次让 $L$ 趋无穷，再使 $\gamma,\delta,\theta$ 任意小。逐点占优版本也按前稿处理。具体地，网格备择和 $\Phi(-P_{ij}/\tau)$ 取小，上节的 $P_{ij}<\tau b$ 使其在 $R_*$ 以内不改变通过状态。常数备择与 $\Phi(-Z)$ 取小。给定锚点时 $-Z$ 条件均值至少为 $\sqrt{b^2-B^2}\ge\sqrt{\theta L-O(\log L)}$，方差至多 1。若 $\log(1/(1-q))=o(L)$，要求 $\Phi(-Z)>q$ 仅损失 $o(1)$ 条件概率。对满足此条件的样本，高秩剔除仍可使用同一 Simes 界。最后按[光滑逼近](../../advance/smooth/proof.md)处理。

## 3　很大的备择数

若 $s>M^2$，则 $M=1/a$ 且 $s/n\le M$。取
$$
 r=\lfloor s/M^2\rfloor,\quad n'=\lfloor n/r\rfloor,\quad
 s'=\lfloor s/r\rfloor,\quad K'=n'+s',\quad q'=qrK'/K.
$$
于是 $s'\in[M^2-1,2M^2]$、$n/r\ge M$、$a'=n'q'/K' \sim a$、$M'\sim M$。尤其
$$
 \log n'\le\log(2M^2)+\log_+(n/s)
 =o((\log M')^{3/2}/\sqrt{\log\log M'}).
$$
前两节只用到这个关于 $\log n'$ 的界，并未另外用到 $s'\le(M')^2$。故能对新参数应用该证明。再将每项复制 $r$ 次并补齐不足的项目，逐项使用[前稿第 4 节](../../night/dimension/counts.md)的复制证明。该段的余项界只有 $r/K\le M^{-2}$、$rn'/n\to1$ 和 $M'\sim M$，不再限制 $n'$ 相对 $M'$ 的幂。严格占优版本在复制前要求公共均匀输入超过原水平 $q$，仍合法。证毕。

以上为内部证明稿，未作端到端形式化。本篇没有确定 (1) 所允许的增长率是否最优。
