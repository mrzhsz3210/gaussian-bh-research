# 固定真假数目的高维推广

## 1　额外的限制与结论

[联合极限](joint.md)允许选择真假数目。现在预先规定 $n\ge1$ 项真零和 $s\ge1$ 项备择，总数 $K=n+s$。仍用单侧高斯潜变量和逐坐标非降备择。记
$$
 h=q/K,\quad a=nh,\quad M=\min(s,1/a).
$$

**定理。** 若 $M\to\infty$，且存在固定的有限常数 $C\ge0$ 使 $n/s\le M^C$ 最终成立，则
$$
 \boxed{\displaystyle f_{n,K}(q)\sim a\log M.} \tag{1}
$$
一般模型只要求 $0<q<1$ 及上述两个条件。若再有 $\log(1/(1-q))=o(\log M)$，即使要求正定、真零间严格正相关和[光滑逐点严格占优](../../advance/smooth/proof.md)，相应上确界仍满足同一等价式。这里容许真零数不变而备择数增长。若 $n/s$ 比 $M$ 的每个固定幂都大，本篇没有解决。

例如 $n/K\to\pi_0\in(0,1)$，且 $K\to\infty,\ q\downarrow0$，有
$$
 f_{n,K}(q)\sim \pi_0 q\,\min\{\log K,\log(1/q)\}.
$$
因此固定真零比例时，放大倍数还有一个真零比例系数。

**上界。** 利用[新英文稿](paper.md)式 (9)，取 $b=\min(1,a(s+1))$，则 $\mathrm{FDR}\le a\log(b/a)+O(a)$ 且 $M\le b/a\le M+1$，直接得到所需上界。即使容许备择看见所有真零，前稿[定理 2](../../../research/Gaussian-Simes.html)和[随机复制证明](../../../research/next/large/records_audit.md)也给出 $a H_{\lfloor\min(s+1,1/a)\rfloor}(1+o(1))$，故足够。下界需要在高斯模型内重新构造。

## 2　先处理 $n\le M^D$，其中 $D$ 固定

本节直接复用[联合极限的第 3 至 5 节](joint.md)并给出所需修改。固定 $0<\theta<1/4$，令
$$
 L=\log M,\quad R_*=M^{1-\theta},\quad z_t=-\Phi^{-1}(th),\quad
 b=z_{R_*},\quad B=\sqrt{2\log n+\theta L},\quad \eta=B/b .
$$
因 $R_* h\le M^{-\theta}/n$，Mills 界给出 $b^2\ge 2\log n+2\theta L-O_{D,\theta}(\log L)>B^2$。这里是在尾概率 $M^{-\theta}/n$ 处估计再用单调性，实际 $b$ 可任意大。令 $T(t)=b(b-z_t)$，在 $1\le t\le R_*$ 上有 $z_t^2\le b^2+2L$。因此
$$
 \kappa:=\tfrac12\sqrt{\theta/(\theta+2)}
 \le\frac{dT}{d\log t}\le1,\qquad -L\le T(t)\le0. \tag{2}
$$

取 $0<\delta<1/4$，固定整数 $d>16(D+1)/\delta$，字母数 $N=\lceil n^{1/d}\rceil$。给 $n$ 个真零不同的编号，按[联合证明](joint.md)中式 (4) 的构造使用 $X_\sigma,P_{ij},A_{ij}$。保留共同高斯项 $\sqrt{1-\eta^2}Z$。特别在 $q$ 极小时，若去掉此项，乘以 $b$ 后的近似误差可能过大。

给定 $X_\sigma=-z_t$，取 $u=\log t/L\in[\delta,1-\theta]$。以下各项同时成立的条件概率为 $1-o(1)$，对编号和 $t$ 一致。

1. 匹配的 $d$ 个 $G_{i,\sigma_i}$ 离条件均值 $-\eta z_t/\sqrt d$ 至多 $L^{1/4}$。故 $A_{i,\sigma_i}=T(t)+O_{D,d} (L^{3/4})$，且平均精确等于 $T(t)$。这是因为 $b\eta=B=O_D(\sqrt L)$。
2. 错配字母均满足 $|\sqrt d\,G_{ij}|\le B_0:=\sqrt{2\log n+\theta L/2}$。并集界至多 $4dM^{-\theta/(4d)}$。因此
$$
 A_{ij}-T(t)\ge B(B-B_0)-O_d(B L^{1/4})
 \ge(\theta/4-o(1))L.
$$
   所以任一错配字母在其字位上都严格大于匹配字母。**该真零必为全部真零中唯一最小的一项。** 所有辅助分数均满足 $P_{ij}<b\sqrt{1+(d-1)\eta^2}$，因为对错配者有 $P_{ij}\le-(1-\eta^2)z_t+\eta B_0+O_d(\eta L^{1/4})$，而 $b-B_0\ge B-B_0$ 至少为一个正常数乘 $\sqrt L$。对匹配者用第一条即可。
3. 只取预先确定的有限多个 $v\ge u$，$v\le1-\theta$。其余真零中不超过 $M^v h$ 的个数至多 $M^{v-\delta/2}$。事实上，固定满足第一条的匹配变量和 $Z$，仍用未加限制的独立错配变量。对 $k=xd$ 个字位不同的真零，越界要求一个 $N(0,x)$ 变量不大于
$$
 -xB+(v-u)L/B+O_d(L^{1/4}).
$$
   该类编号至多 $O_d(n^x)$。令 $l=(v-u)L$，在条件期望上界的对数里，主项满足
$$
 x\log n-\frac{(xB-l/B)_+^2}{2x}
 \le x\log n-\frac{xB^2}2+l\le l .
$$
   误差为 $o(L)$，有限求和及 Markov 不等式证明第三条。

## 3　区间内和区间外的末秩

把 $[\delta,1-\theta]$ 等分成 $J$ 段，宽度 $w<\min(\delta/10,\theta/100)$。固定 $0<\gamma<w/4$。对每段 $[\alpha,\beta]$，取激活秩 $\lceil M^\alpha\rceil$、复制数 $m=\lceil M^{\alpha-\delta/4}\rceil$。仍用步长 $\Delta=1/L$。格点从 $T(M^\beta)+\kappa\gamma L/3$ 向下直到首次小于或等于 $T(M^\alpha)-\kappa\gamma L/3$。按[联合证明](joint.md)式 (6) 的规则放置备择。每组共有 $O_d(N L^2m)=o(M^\alpha)$ 个名额。

遵照该证明式 (7) 定义允许的失败数和常数填充。具体地，若 $r$ 处于这组的有效区间，$H$ 为其网格上端，$A(r)$ 为包括前面各组在内已激活的名额数，则
$$
 F_r=\lfloor md[(H-T(r))/\Delta+4]\rfloor,\qquad
 C_r=r-1-A(r)+F_r .
$$
只把这些量定义到 $\lfloor R_*\rfloor$。取未来最小值至 $\lfloor R_*\rfloor$，再在 $\lfloor R_*/L^2\rfloor$ 冻结。常数填充量至多 $O(R_*/L^2)+o(R_*)$，网格门总数 $o(R_*)$，故所有可能通过的备择数合计 $o(R_*)<s$。其余取 1。

若 $u\in[\alpha+\gamma,\beta-\gamma]$，则在 $r=\lceil t\rceil$ 处，填充数仍为 $C_r$。同段内 $mdL/r=o(1)$，$C_r$ 非降，后续各段的 $C$ 全部大于它。由 (2)，各段边界与 $T(t)$ 至少相隔 $\kappa\gamma L$，大于网格外扩量和匹配误差之和。本段所有错配备择通过，前段所有备择通过，本段匹配失败数在 $md(H-T(t))/\Delta$ 与此值加 $md$ 之间。于是 $\lceil t\rceil$ 可行。由第三条，候选秩所在段其他真零数至多 $M^{\beta-\delta/2}=o(m)$，此处对各段分别使用其自身的 $\beta,m$。因此同段更高可行秩满足 $r\le t\exp(5/(\kappa L))$，后续段则匹配字母在全部格点失败，比允许数至少多 $md[\kappa\gamma L/(3\Delta)-4]$，不可能可行。以上只检查至 $\lfloor R_*\rfloor$。

**所有更高秩的总损失。** 若有 $r>R_*$ 可行，至少 $r/2$ 项真零通过 $rh$，因为所有可能通过的备择总数为 $o(R_*)$。故真零的 Simes 值不超过 $2nh=2a$。真零之间非负相关，这一事件的概率至多 $2a$。删除这个事件前，按每个编号的良好状态计入 $e^{-5/(\kappa L)}/t$。由上节的唯一最小性，每个样本至多被一个编号计入，且计入量至多 1。故删除后总损失至多 $2a$，无须在每个编号上各扣一次。于是
$$
 \mathrm{FDR}\ge (1-o(1))a L(1-\theta-\delta-2J\gamma)-2a .
$$
先让 $M\to\infty$，再让 $\gamma,\delta,\theta$ 依次任意小，即得 (1)。

若 $\log(1/(1-q))=o(\log M)$，格点备择可按其自身的均匀输入截短。由第 2 条，直至 $R_*$ 的秩判断不变，更高秩的活跃备择总量上界仍然成立。全部常数备择与公共输入 $W=\Phi(-Z)$ 取小。在给定 $X_\sigma=-z_t$ 时，$-Z$ 的条件方差为 $\eta^2\le1$，条件均值为
$$
 \sqrt{1-\eta^2}\,z_t\ge\sqrt{b^2-B^2}\ge\sqrt{\theta L-O_{D,\theta}(\log L)}.
$$
因为 $\max(0,\Phi^{-1}(q))=o(\sqrt L)$，故 $W>q$ 具有一致的 $1-o(1)$ 条件概率。将这一条件并入上述良好事件后，在实际计入的样本上，常数备择仍保持原状。高秩剔除仍只损失至多 $2a$。再用[光滑逼近](../../advance/smooth/proof.md)得到要求的子类结论。

## 4　允许 $n/s\le M^C$

当 $s\le M^2$，直接有 $n\le M^{C+2}$。当 $s>M^2$，令
$$
 r=\lfloor s/M^2\rfloor,\quad n'=\lfloor n/r\rfloor,\quad
 s'=\lfloor s/r\rfloor,\quad K'=n'+s',\quad q'=qrK'/K.
$$
由 $s/n\le M$（分别用 $n\ge1$ 及 $s/n\le1/a$）可见 $n/r\ge M$，而 $s/r$ 介于 $M^2$ 和 $2M^2$ 之间。故 $rn'/n\to1$，$n'\le2M^{C+2}$。因 $s>M^2$，必有 $M=1/a$。新水平对应 $a'=rn'q/K\sim a$，故 $M'=\min(s',1/a')\sim M$ 且 $n'$ 被 $M'$ 的某个固定幂控制。

对 $K'$ 维使用上节原始构造，各项复制 $r$ 份。余下 $n-rn'$ 个真零共用一个独立均匀值，余下 $s-rs'$ 个备择恒取 1。复制前只有 $o((M')^{1-\theta})$ 个备择可能通过。故复制后最大可能的拒绝门槛至多
$$
 q(n+r\cdot o((M')^{1-\theta}))/K=a+o(1)
$$
因为 $r/K\le M^{-2}$。要求补充真零的独立均匀值超过这个确定上界，概率为 $1-o(1)$。在此事件中原模型的秩恰好乘 $r$，FDP 不变。若希望严格占优且 $\log(1/(1-q))=o(\log M)$，先取上节未光滑的截短模型，再复制。额外备择也用同一公共输入 $W$。在基模型的条件估计中直接要求 $W>q$，由 $q'\le q$ 和 $\log M'\sim\log M$ 可知仍有一致的 $1-o(1)$ 条件概率。在这些样本上，上述确定上界继续适用。补充真零仍取独立均匀值。整体光滑化后取上确界。再用 $a'\sim a,\ \log M'\sim\log M$ 完成证明。


## 5　为何对严格占优版本另加条件

上述条件包括每个固定的 $q<1$。完全不限制 $q$ 时，结论可能失效。取 $n=1$，$s=K-1$，$q=1-K^{-4}$，于是 $M=K-1$。由逐点占优，每项超过 $q$ 的概率至多 $K^{-4}$，故至少以 $1-K^{-3}$ 的概率全部拒绝，FDP 为 $1/K$。严格占优子类的上确界因此至多 $1/K+K^{-3}=o(a\log M)$。没有声称本文的附加条件最优。
