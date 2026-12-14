# 六维混合构型超过标称水平所需的最小特征值尺度

采用[六维小水平定理](../../night/small6.md)的单侧高斯模型。$R$ 表示六个标准高斯潜变量的相关矩阵，允许每个备择取自身坐标的任意非降 Borel 函数。写
$$
 M(q,\lambda)=\max_{\substack{0\le n<6\\ R\succeq\lambda I}}\mathrm{FDR},
 \qquad h=q/6,\quad z=-\Phi^{-1}(h),\quad
 \sigma=\sqrt\lambda,\quad b=\sigma z.
$$
最大化包括相关阵、真零数和全部备择映射。约束相当于每个坐标均有标准差 $\sigma$ 的独立高斯噪声，其余部分仍任意相关。这里比较的对象是标称水平 $q$。[全零上确界](../../night/limit6.md)在充分小水平下已经严格大于 $M(q,0)$，故下述超过标称水平的构型均未推翻六维小水平的全零最不利性。

## 1　结论

设 $G_1,G_2,G_3$ 为三个独立标准正态，令
$$
 W=\max(G_1,G_2)-G_3,\qquad
 m_*=\operatorname{median}(W),\qquad
 C=\frac1{\sqrt\pi}+\frac13\mathbb E|W-m_*|.
$$
数值为 $m_*=0.55651992129875\ldots$，$C=0.90894856923624\ldots$。

**定理。** 在 $q\downarrow0,\ \lambda>0,\ b\to0$ 的任意联合极限下，
$$
 \boxed{M(q,\lambda)=M(q,0)-C q b+o(qb).} \tag{1}
$$
这允许 $\lambda$ 比 $q$ 的任意幂还小。充分靠后时所有最大点满足 $\lambda_{\min}(R)=\lambda$。经重新标号，四个真零分为两对，每对附带一个备择。对每组，把两个真零潜变量和反号后的备择潜变量列为三元组。每组三个非对角相关系数都是 $1-\lambda+o(\lambda)$，该组备择 $A$ 满足
$$
 \frac{\Pr(A>4h)}h=2-2m_* b+o(b). \tag{2}
$$
组间相关不由此式确定。

**推论。** 对每个充分小的 $q>0$，存在唯一 $\lambda_*(q)\in(0,1)$ 使
$$
 M(q,\lambda_*(q))=q.
$$
小于临界值时严格大于 $q$，大于临界值时严格小于 $q$。取[六维一参数分析](../../night/optimal.md)第 4 节的常数 $p_*=1.494207391358\ldots$ 和 $A_*=0.06029134807174959\ldots$，则
$$
 \boxed{\displaystyle
 \lambda_*(q)\sim
 \left(\frac{M(q,0)-q}{Cqz}\right)^2
 \sim\frac{A_*^2}{2C^2}
 q^{4p_*-2}[\log(1/q)]^{2p_*-5}.} \tag{3}
$$
系数 $A_*^2/(2C^2)=0.00219989206181167\ldots$，两个幂次约为 $3.97683$ 和 $-2.01159$。定理未给出充分小水平的显式截止值。

## 2　近等号下的准确逐点损失

先考虑任意 $\mathrm{FDR}\ge q-o(h)$ 的混合序列。[首项分类](../../night/small6.md)仍适用，因为其第 2 节只需子列极限至少为 1，其他情形的上界均严格小于 1。取子列并重新标号，两组真零、备择反号坐标记为
$$
 U_i=\Phi(X_i),\quad U'_i=\Phi(X'_i),\quad
 V_i=\Phi(-Y_i),\quad
 D_i=\mathbf1_{\{A_i>4h\}}=\mathbf1_{\{V_i\le c_i h\}},\qquad i=1,2 .
$$
以 $\theta$ 记潜变量夹角，则
$$
 z\theta(U_1,U_2)\to\infty,\qquad
 \eta=\max_i\{z\theta(U_i,U'_i),\,z\theta(U_i,V_i),\,|c_i-2|\}\to0 .
 \tag{4}
$$
这里和以下只考虑 $\eta>0$，由 $\lambda>0$ 自动满足。记
$$
 I_i=\mathbf1_{\{U_i\le2h\}},\quad J_i=\mathbf1_{\{U_i\le4h\}},
 \qquad L_i=(I_i+I'_i+J_i+J'_i)/4,\quad
 L_i^*=(I_i+J_i)/2
$$
其中加撇表示用 $U'_i$ 替换 $U_i$。无下标的 $L,L^*$ 均表示两组之和，两者期望为 $q$。令 $\mathrm{FDP}^*$ 为固定两个主元 $U_1,U_2$，两副本均精确等于主元，备择分别在 $I_i=1$ 和 $I_i=0$ 时取 $1$ 和 $4h$ 所得的 FDP。设
$$
 Q_i=\frac{|I_i-I'_i|+|J_i-J'_i|}{4}
       +\frac{|I_iI'_i-D_i|}{2},\qquad Q=Q_1+Q_2.
$$
我们将使用分解
$$
 \mathrm{FDP}=\mathrm{FDP}^*+L-L^*-Q-B,\qquad
 \mathbb E B_-=o(h\eta), \tag{5}
$$
其中 $B_-=\max(-B,0)$。定义 $B$ 为等式给出的逐点余项，它一致有界。进一步，在 $A_i$ 精确按 $D_i=1,0$ 分别取 $1,4h$ 时有 $\mathbb E|B|=o(h\eta)$，这一点只需 (4)。

**证明。** 调用[六维边界估计](../../advance/critical/six_boundary.md)第 2 节的窄带引理。它给出以下事实。

* 同组坐标在同一固定秩的阈值判断不同，概率为 $O(h\eta)$。在固定间隔的两个阈值发生逆序，概率为 $o(h\eta)$，例如 $U_i>3h$ 但 $D_i=1$。两种情形都允许把 $2h$ 的一侧改为 $c_i h$。
* 上述差异与另一组主元不超过 $6h$ 的交集概率为 $o(h\eta)$。另有 $\Pr(U_1\le6h,U_2\le6h)=o(h)$。
* 若 $i\ne j$，则 $\Pr(U_i\le2h,A_j\le3h)=o(h)$，且组 $i$ 的阈值差异与 $A_j\le3h$ 的交集概率为 $o(h\eta)$。这是该文第 3 节式 (5) 及其后的条件回归结论。原论证先把联合入尾和全部差异作为 $o(h)$ 误差，其余区域 $\mathrm{FDP}\le L$，且 $U_i\le2h,A_j\le3h$ 时损失至少 $1/3$。因此 $\mathrm{FDR}\ge q-o(h)$ 仍足够。若备择只取 $1,4h$，此类事件为空。

在两个主元同时不超过 $6h$ 时，除概率 $o(h\eta)$ 外，真零的所有箱与副本吻合，且 $D_i=I_i$。此时 $Q=0,\ L=L^*$ 且 $\mathrm{FDP}\le\mathrm{FDP}^*$，见[极值归约](../../night/limit6.md)第 3 节的四行表。两个主元都超过 $6h$ 时，除副本跨过固定间隔降至 $4h$ 以下外，都不能拒绝真零，式 (5) 的 $B=0$，这里也排除了 $D_i=1$ 的固定间隔例外。

若仅 $U_i\le6h$，另一组除小概率外有 $U'_j>6h,\ D_j=0$。这时 $\mathrm{FDP}^*=L^*$。以 $x,y,a,d$ 分别记 $U_i,U'_i,A_i,A_j$ 首次通过的秩，未通过记为 7。只需考虑
$$
 |x-y|\le1,\quad d\le4,\qquad
 a>4\ \Rightarrow\
 \big[\max(x,y)\le3,\quad d=4\ \text{或}\ \max(x,y)\le2\big].
$$
最后一项因 $D_i=1$ 且有本组真零超过 $2h$ 时存在阈值差异，故可排除 $d\le3$。逐点有 $L_i-\mathrm{FDP}\ge Q_i$，在 $a\in\{4,7\},\ d=4$ 时取等。具体而言，两个真零都通过第 2 秩时，$D_i=0$ 损失 $1/2$，$D_i=1$ 用 $\mathrm{FDP}\le1$。两者分居第 2、3 箱时，$D_i=0$ 损失 $1/4$，$D_i=1$ 损失 $3/4$。两者都在第 2 箱之后时，$D_i=1$ 强制同在第 3 箱且 $d=4$，损失 $1/2$。若 $D_i=0$，则仅在真零分居第 4、5 箱时损失 $1/4$。以上比较亦由[有理枚举](sixnoise.py)核对。所有排除项的概率合计为 $o(h\eta)$，证得 (5)。

还要记录一条支持集性质。上述排除项均属于有限个**同组阈值差异事件**的并，涉及固定秩或 $2h,c_i h$ 的比较。即使跨越固定间隔也可由同一阈值的差异覆盖，例如 $U_i>3h,D_i=1$ 蕴含 $I_i\ne D_i$。在所有差异都不发生时，$B_-=0$。此外 $B$ 的非零部分均要求至少一个真零不超过 $6h$ 或某个 $D_i=1$，因为其他点式 (5) 各项都为零。

## 3　阈值窄带的极限

若 (4) 中的 $\eta=O(b)$，在组内取
$$
 T=(X_i,X'_i,-Y_i),\qquad
 H_\sigma=((T_2-T_1)/\sigma,(T_3-T_1)/\sigma),
 \qquad d_i=(c_i-2)/b .
$$
取子列使 $H_\sigma$ 依分布趋于 $(H_2,H_3)$ 且 $d_i$ 趋于 $d$。各差的方差有界。记
$$
 \mathcal L_d(H_2,H_3)=
 \frac32|H_2|+
 \left|\max(0,H_2)-H_3+d/2\right|.
$$
则
$$
 \frac{\mathbb E Q_i}{hb}\longrightarrow
 \mathbb E\mathcal L_d(H_2,H_3). \tag{6}
$$

为后面求导，给出带权的论证。将反号后全部六个坐标表示为 $PG+\sigma E$，其中 $G,E$ 为独立的六维标准正态，$PP^\top=R-\lambda I$，$R$ 现表示反号后的相关矩阵。按需再取子列使 $\sigma^{-1}$ 倍的组内两行之差收敛。于是 $H_\sigma$ 的极限是
$$
 (E_2-E_1,E_3-E_1)+V ,
 \tag{7}
$$
其中按本组编号写 $E_1,E_2,E_3$，$V$ 为与 $E$ 独立的中心高斯向量。定义
$$
 S=\frac{\lambda}{2}(\|G\|^2-6)+
       \frac{1-\lambda}{2}(6-\|E\|^2),\qquad S_0=(6-\|E\|^2)/2 .
$$
式 (6) 把左右期望分别改为 $\mathbb E[S Q_i]$ 和 $\mathbb E[S_0\mathcal L_d]$ 后仍成立。任一第 2 节同组差异事件 $F$ 也满足 $\mathbb E[S^2\mathbf1_F]=O(hb)$。

具体地，令 $a_r=\Phi^{-1}(rh)$。对 $r=2,4$ 分别在 $T_1=a_r+\sigma x$ 条件化，$x\in\mathbb R$。有
$$
 \frac{\sigma\phi(a_r+\sigma x)}{hb}\to r,\quad
 \frac{a_{c_i}-a_2}{\sigma}\to d/2.
$$
前式由 $\phi(a_r)\sim rhz$，后式由分位数的导数得到。$H_\sigma$ 每项对 $T_1$ 的回归系数为 $O(\sigma)$，$E$ 对 $T_1$ 的系数也为 $O(\sigma)$，故固定 $x$ 时条件联合分布仍趋向 (7) 及其对应的 $E$。同时 $\sigma G$ 条件下趋于零。阈值指示在极限对几乎所有 $x$ 连续。对 $x$ 积分，秩 $r$ 处的副本差异贡献长度 $|H_2|$，秩 2 处的乘积与 $D_i$ 差异贡献长度 $|\max(0,H_2)-H_3+d/2|$。乘上各自的 $r$ 和第 2 节系数即为 (6)。

上述积分均可支配收敛。密度比至多为 $C_1 e^{C_1|x|}$。只要发生相应差异，就有 $|x|\le C_2+\|H_\sigma\|$，而 $H_\sigma$ 条件均值为 $O(b+\sigma^2|x|)$，条件方差一致有界。因此条件概率至多 $C_3e^{-c_3x^2}$，增大常数后对所有 $x$ 有效。$S$ 的条件四阶矩至多为 $C_4(1+|x|^8)$，由条件高斯公式直接得到。Cauchy 不等式即可同时控制带 $1,S,S^2$ 的各项。其余固定秩的差异作完全相同的估计。

## 4　凸性给出锐系数

取 $v=-H_2/2,\ u=H_2/2-H_3+d/2$。有
$$
 \mathcal L_d=3|v|+\big||v|+u\big|
       =\max(4|v|+u,\,2|v|-u).
$$
所以对 $(H_2,H_3)$ 联合凸。(7) 中舍去独立均值零的 $V$ 后，期望只会下降。若 $V$ 不恒为零，下降严格。确实，沿 $V$ 的支撑空间中任一非零方向，该函数在整条直线上均非仿射。方向的 $v$ 分量非零时，两端均趋于正无穷，因为函数至少为 $3|v|$。否则由 $u$ 分量非零得到同样结论。高斯在其支撑空间上有全支撑，故不可能在一个支撑仿射函数上几乎处处取等。

舍去 $V$ 后，期望为
$$
 \frac3{\sqrt\pi}+\mathbb E|W+d/2|\ge 3C,
$$
且仅当 $d=-2m_*$ 取等，因为 $W$ 具有严格正的连续密度。

**构造。** 取[六维一参数最优相关](../../night/optimal.md) $\rho_q$。令两个标准高斯公共因子的相关系数为 $\rho_q/(1-\lambda)$，合法性由 $\rho_q\to-0.33074886\ldots$ 保证。每组的三个反号约定下的坐标均为该组公共因子乘 $\sqrt{1-\lambda}$ 再分别加 $\sigma$ 倍的独立标准正态。令 $c_i=2-2m_* b$，按 $D_i=1,0$ 分别取 $A_i=1,4h$。这样 $R\succeq\lambda I$，两主元相关恰为 $\rho_q$。式 (4) 成立，$\eta=O(b)$，(7) 中 $V=0$。由 (5)、(6) 和[无谱约束的极值](../../night/limit6.md)，
$$
 \mathrm{FDR}=M(q,0)-6Chb+o(hb).
$$

**上界。** 取任一最大化配置序列。最大值可取性由[紧性论证](../../night/limit6.md)及谱约束闭性得到。构造保证 $\mathrm{FDR}\ge q-o(h)$，故有 (4)、(5)。还需要 $\eta=O(b)$。为此注意
$$
 |I_i-D_i|\le |I_i-I'_i|+|I_iI'_i-D_i|.
$$
若 $\eta/b$ 无界，取其趋于无穷的子列，再取子列使 (4) 各偏差除以 $\eta$ 后收敛。由[窄带引理](../../advance/critical/six_boundary.md)式 (2)，右侧相关差异中至少一项的期望除以 $h\eta$ 后极限严格为正。因此 $\mathbb E Q\ge c h\eta$。因 $\mathbb E\mathrm{FDP}^*\le M(q,0)$，(5) 即与构造矛盾。

现在应用 (6)、(7) 及凸性结论，$\liminf\mathbb E Q/(hb)\ge 6C$。构造与 (5) 迫使取等，于是得到 (1)、(2)。具体地，任何极限中都必须有 $V=0$，这等价于 $P$ 的组内三行两两之差均为 $o(\sigma)$，故三个相关系数均为 $1-\lambda+o(\lambda)$。同时
$$
 \mathbb E|B|=o(hb),\qquad
 \mathbb E\mathrm{FDP}^*=M(q,0)-o(hb).
 \tag{8}
$$

## 5　最小特征值约束取等，临界值唯一

仅有 (1) 还不能排除临界值附近的平台。我们在最大化配置处固定备择映射，将相关阵改为
$$
 R(t)=\frac{R-t\lambda I}{1-t\lambda},\qquad t\ge0
$$
并求 $t=0$ 处的右导数。对 $t$ 充分小，它仍为正定相关阵。在第 3 节的表示中，令 $G,E$ 的协方差分别变为 $I/(1-t\lambda)$ 和 $(1-t)I/(1-t\lambda)$ 即可。因此任意固定有界统计量 $F$ 的期望对 $t$ 的导数为 $\mathbb E[S F]$，其中 $S$ 由第 3 节给出。这是直接微分高斯密度的结果，固定 $q,\lambda$ 时可取 $t$ 在零的紧邻域，导函数由多项式乘一个可积高斯密度控制。以下对 (5) 求导。

* $\mathbb E(L-L^*)$ 恒为零。$\mathbb E\mathrm{FDP}^*$ 的导数是 $\lambda\rho E_q'(\rho)$，$\rho$ 为两主元相关，$E_q$ 是[一参数模型](../../night/optimal.md)的超额。此量为 $o(hb)$。事实上其五个矩形概率对 $\rho$ 的导数均为二元高斯密度。$\rho\ge0$ 时密度至多 $O(hz/\sqrt{1-\rho^2})$，且 $\sigma/\sqrt{1-\rho^2}\to0$ 由 (4) 得出。$\rho<0$ 时第二个条件密度带有因子 $\exp[-a_6^2/(2(1-\rho^2))]$，吸收分母后密度至多 $O(hz)$。
* $\mathbb E[S B]\le o(hb)$。对 $B_-$ 用第 2 节的差异支持集和第 3 节二阶矩界，再用 (8) 与 Cauchy 不等式得 $\mathbb E[|S|B_-]=o(hb)$。对 $B_+$ 只需上界 $S\le3+\lambda\|G\|^2/2$。由 (8)，常数项给 $o(hb)$。其余项至多为 $O(\lambda hz^2)=o(hb)$，因为 $B$ 只在某个标准坐标小于相应的 $a_6$ 或 $a_{c_i}$ 时才可能非零，给定该坐标等于 $x$ 时 $\mathbb E\|G\|^2\le6+x^2$。
* 对 $Q_i$ 使用带权的 (6)。此时 $V=0,\ d=-2m_*$，于是
$$
 \frac{\mathbb E[S Q_i]}{hb}\longrightarrow
 \mathbb E\left[S_0\left(\tfrac32|E_2-E_1|+|W-m_*|\right)\right]
 =-\tfrac32 C .
$$
这里 $W=\max(E_1,E_2)-E_3$ 取自该组。最后一个等号可将 $E$ 的方差变为 $1-t$ 后对 $t$ 微分。齐次的第一项导数为负一半期望。第二项导数为 $-\mathbb E[W\,\operatorname{sgn}(W-m_*)]/2$，由中位数性质同样为负一半期望。绝对值在零点的不可微性只涉及零测集，且差商由可积的 $|W|$ 的常数倍控制。

由此，在任意上述联合极限的最大化配置处，
$$
 \left.\frac{d}{dt}\mathrm{FDR}(R(t))\right|_{t=0+}
 \ge (C/2-o(1))qb>0 .
 \tag{9}
$$
如果 $\lambda_{\min}(R)>\lambda$，小的正 $t$ 仍可行，矛盾。这证明谱约束取等。若 $\lambda'<\lambda$，小的正 $t$ 对 $\lambda'$ 可行，因此 $M(q,\lambda')>M(q,\lambda)$。此严格性只需在被比较的较大水平 $\lambda$ 上有 (9)。

对每个固定 $q$，$M(q,\lambda)$ 关于 $\lambda$ 非增且连续，因为写成 $R=\lambda I+(1-\lambda)R_0$ 后，紧参数空间与 $\lambda$ 无关，目标联合连续。记 $r(q)=[(M(q,0)-q)/(Cqz)]^2$。由[无约束超额渐近式](../../night/small6.md)，$z\sqrt{r(q)}\to0$。固定 $0<\delta<1$，(1) 表明在 $(1-\delta)r(q)$ 与 $(1+\delta)r(q)$ 处，$M(q,\lambda)-q$ 分别严格为正与负。故有根，且所有根满足 $\lambda/r(q)\to1$。若任意小的 $q$ 存在两个不同根，沿这样的序列对较大根应用 (9) 即得矛盾，证明唯一性。代入 $M(q,0)-q\sim A_* q^{2p_*}[\log(1/q)]^{p_*-2}$ 和 $z^2\sim2\log(1/q)$ 得 (3)。

## 6　常数和数值复核

令 $\phi,\Phi$ 为标准正态密度和分布函数。由两个差 $G_1-G_3,G_2-G_3$ 的方差均为 2、相关为 $1/2$，
$$
 f_W(x)=\frac{e^{-x^2/4}}{\sqrt\pi}\Phi(x/\sqrt6),\qquad
 \Pr(W\le0)=1/3 .
$$
后式也可直接利用三个连续独立同分布变量的对称性。分部积分得
$$
 \mathbb E|W-m_*|=
 \frac{1+4e^{-m_*^2/4}\Phi(m_*/\sqrt6)-2\Phi(m_*\sqrt{2/3})}{\sqrt\pi}.
$$
在 $[0,1]$ 上将 $e^{-x^2/4}$ 与 $\Phi(x/\sqrt6)$ 中的指数各展开到第 32 阶，后者先展开 $e^{-x^2/12}$ 再积分。交错级数余项给出两者乘积积分的绝对误差至多 $4/(4^{33}33!)$。用该积分与 $\sqrt\pi/6$ 比较，进行 120 次严格二分。系数 $A_*$ 取自[先前的数值区间](../../night/audit/constant.txt)并向外放宽。

[验证程序](sixnoise.py)使用 192 位 Arb 及有理枚举，[记录](sixnoise.log)含 361 个单组和 484 个双组状态，均通过。在本目录运行

~~~powershell
$env:PYTHONPATH="../../.deps"
py -3.11 -B sixnoise.py
~~~

本结果依赖六维首项分类的计算机辅助证明。连续极限、最大化与方向导数没有在 Lean 中形式化，亦未完成专门的优先权检索或外部同行评审。
