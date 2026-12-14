# 六维两个双真零簇在首项等号附近的严格比较

## 1　定理

沿 [Lyu 与 Wang](https://arxiv.org/abs/2611.19589v1) 的单侧高斯模型，令 $K=6$，$h=q/6$，$z=-\Phi^{-1}(h)$。有四个真零 $U_i=\Phi(X_i),U'_i=\Phi(X'_i)$，$i=1,2$。两个备择为 $A_i=a_i(Y_i)$，$a_i$ 是 Borel 非降函数。记 $V_i=\Phi(-Y_i)$，则存在 $c_i\in[0,1/h]$ 使
$$
 \{A_i>4h\}=\{V_i\le c_i h\}
$$
在零测集外成立。下文 $\theta(P,Q)$ 表示生成两个均匀值的高斯坐标之间的夹角，即相关系数的反余弦。

**定理。** 沿任意 $q\downarrow0$ 的序列，若
$$
 z\theta(U_1,U_2)\to\infty,\qquad
 \epsilon=\max_{i=1,2}\{z\theta(U_i,U'_i),z\theta(U_i,V_i),|c_i-2|\}\to0, \tag{1}
$$
则序列最终满足 $\mathrm{FDR}<s_6(q)$。相关矩阵和备择函数都可随 $q$ 改变，允许秩亏。

结合[首项等号判定](../../next/seven/README.md)可知，在它覆盖的情形里，首项取等也无法沿趋于零的水平序列给出六维反例。这包括任一固定的六维高斯矩阵。该证明不处理首项定理未覆盖的多个方向同簇情形，也未给出六维全模型的统一有限水平界。

以下若结论不成立，取子列使 $\mathrm{FDR}\ge s_6(q)\ge q$。第二个不等式可取全部坐标相同。继续取子列使 $\rho=\operatorname{corr}(X_1,X_2)$ 收敛，且 $\epsilon$ 恒为零或恒为正。在后一情形，再令 (1) 中每个有符号偏差或角度量除以 $\epsilon$ 后收敛。下文 $o(h\epsilon)$ 在 $\epsilon=0$ 的分支中均表示严格为零。

## 2　近重合坐标的误差

设 $U=\Phi(X),W=\Phi(X\cos\theta+Z\sin\theta)$，其中 $Z$ 标准正态且与 $X$ 独立，$s=z\theta=O(\epsilon)$。若 $\epsilon>0$，$s/\epsilon\to b$，$\delta/\epsilon\to d$，固定 $r>0$，则
$$
 \frac{\Pr(\{U\le rh\}\triangle\{W\le(r+\delta)h\})}{h\epsilon}
 \ \longrightarrow\ \mathbb E|d-rbZ| . \tag{2}
$$
$\triangle$ 表示两个事件中恰有一个发生。角度为零时可添加无关的独立 $Z$。

证明时设 $F_z(u)=\Phi(-z+u/z)/h$，$u_z(r)=F_z^{-1}(r)$。正态 Mills 比给出
$$
 F_z(0)=1,\qquad F'_z(u)=\frac{\phi(z)}{zh}e^{u-u^2/(2z^2)} .
$$
故在固定紧区间上 $F_z,F'_z$ 均一致趋于 $e^u$，$u_z(r)\to\log r$，$u'_z(r)\to1/r$ 在正轴紧区间上一致成立。给定 $Z$，第二个事件相当于 $z(X+z)\le v$，其中
$$
 v=\frac{u_z(r+\delta)}{\cos\theta}-z^2(1/\cos\theta-1)-z\tan\theta\, Z.
$$
所以 $(v-u_z(r))/\epsilon\to d/r-bZ$，绝对值至多 $C(1+|Z|)$。给定 $Z$ 后两事件的差异概率为 $h|F_z(v)-r|$。由 $F'_z(u)\le2e^u$，除以 $h\epsilon$ 后可用 $C(1+|Z|)e^{C|Z|}$ 控制。支配收敛证明 (2)。

还有两个推论。

1. 固定 $0<r<l$ 时，$\Pr(U\le rh,W>lh)=o(h\epsilon)$，交换 $U,W$ 同理。事实上这是 (2) 中 $\delta=0$ 的差异事件的子集，对每个有界的 $Z$ 最终为空。
2. 设事件 $B$ 满足给定 $U=th$ 的概率在 $t$ 的正轴紧区间上一致趋于零。则 (2) 中差异事件与 $B$ 的交集概率为 $o(h\epsilon)$。先限制 $|Z|\le M$，这时差异必落在 $|U/h-r|\le C_M\epsilon$ 内，直接按 $U$ 积分即可。剩下部分用上面的可积控制函数令 $M\to\infty$。此论证无需 $Z$ 与 $B$ 独立。

对两个不同组的主元，$B=\{U_j\le6h\}$ 在给定 $U_i=th$ 时满足第 2 条。事实上在 $\rho>-1$ 时，条件高斯分布的标准化阈值为
$$
 \frac{-(1-\rho)z+O(1/z)}{\sqrt{1-\rho^2}}\to-\infty,
$$
因为 $z^2(1-\rho)\to\infty$，在 $\rho=-1$ 时直接成立。$U_j$ 换成 $U'_j$ 或 $V_j$ 时由夹角三角不等式仍成立。按 $0<t\le6$ 积分，记
$$
 C=\{U_1\le6h,U_2\le6h\},\qquad \Pr(C)=o(h). \tag{3}
$$

## 3　两组主元没有同时进入尾部时

以
$$
 g(u)=\frac{\mathbf1_{\{u\le2h\}}+\mathbf1_{\{u\le4h\}}}{2},
 \qquad L_i=\frac{g(U_i)+g(U'_i)}2,\qquad L=L_1+L_2
$$
为基线，$\mathbb E L=6h=q$。定义
$$
 D_i=\left|\mathbf1_{\{U_i\le2h\}}-\mathbf1_{\{U'_i\le2h\}}\right|
 +\left|\mathbf1_{\{U_i\le2h\}}-\mathbf1_{\{A_i>4h\}}\right|.
$$
由 (2)，$\sum_i\mathbb E D_i=O(h\epsilon)$。若 $\epsilon>0$，有
$$
 \sum_i\mathbb E D_i/(h\epsilon)\ \longrightarrow\ \kappa>0 , \tag{4}
$$
因为至少一个归一化偏差的绝对值趋于 1，而 $\mathbb E|d-2bZ|$ 只在 $d=b=0$ 时为零。由第 2 节两个推论，$D_i$ 在 $C$ 或 $\{U_i>6h\}$ 上的期望均为 $o(h\epsilon)$。

若两个主元均大于 $6h$，则除概率 $o(h\epsilon)$ 外，两个副本也均大于 $4h$，FDP 与 $L$ 都为零。以下设 $U_i\le6h,U_j>6h$，$j\ne i$。忽略总概率 $o(h\epsilon)$ 的事件后可同时假设以下各项。

- $U'_j>6h$。若不满足，组 $j$ 在 $6h$ 处有差异，且 $U_i\le6h$，可用第 2 节推论 2。
- $A_j\le4h$。否则 $V_j\le c_j h<3h$，与 $U_j>6h$ 构成固定间隔，适用推论 1。
- 对组 $i$ 内各值按阈值 $h,2h,\ldots,6h$ 分箱，超过 $6h$ 记第 7 箱，记 $U_i,U'_i,A_i,A_j$ 的箱号为 $x,y,a,b$。有 $|x-y|\le1$，且 $x>3$ 时 $a\le4$。否则出现固定间隔，后一个判断用到 $c_i<5/2$。

在这些条件下，若 $D_i=0$，则 $\mathrm{FDP}\le L_i$，而当 $x\le2,b\le3$ 时至少损失 $1/3$。具体地，$x,y\le2$ 时基线为 1，若 $b\le3$ 则第 3 秩可行。$x,y>2$ 时本组备择通过第 4 秩，若 $x,y\le4$ 得恰好 $1/2$，否则由相邻箱号条件不能拒绝真零。

先将 $D_1+D_2>0$ 以及 $C$ 的全部概率作误差，均为 $o(h)$。由 $\mathrm{FDR}\ge q$，上述损失必须为 $o(h)$，即
$$
 \Pr(U_i\le2h,A_j\le3h)=o(h),\qquad i\ne j . \tag{5}
$$
事件 $B=\{A_j\le3h\}$ 是 $V_j$ 的上尾事件。它也满足第 2 节推论 2 的条件。若 $U_i,V_j$ 的高斯相关系数非正，条件概率随 $U_i$ 非增，对 $t\ge l>0$ 用 (5) 除以 $\min(l,2)h$ 即可。若相关系数为正，记夹角为 $\eta$，则 $z\sin\eta\to\infty$。对固定正轴紧区间内的任意两个 $t$，条件正态的标准化阈值变化至多 $O(1/(z\sin\eta))=o(1)$。将紧区间扩大到包含 $[1,2]$，由 (5) 得到一致结论。

现在恢复 $D_i>0$ 的情形。除去
$$
 2<x,y\le4,\quad a>4,\quad b\le3 \tag{6}
$$
后，逐点有
$$
 L_i-\mathrm{FDP}\ \ge\ D_i/24 . \tag{7}
$$
(6) 要求第二个差异指标为 1 且 $A_j\le3h$，刚证明的条件和第 2 节推论 2 说明它的概率是 $o(h\epsilon)$。为验 (7)，两真零都在前两箱时，若有差异则两备择都通过第 4 秩，损失 $1/2$。两真零分居第 2、3 箱时，基线为 $3/4$，FDP 至多 $2/3$，损失至少 $1/12$。都在第 3、4 箱且有差异时 $a>4$，去掉 (6) 后两真零都不能被拒。其余箱号有 $D_i=0$。依据 (4)，
$$
 \mathbb E[(\mathrm{FDP}-L)\mathbf1_{C^c}]
 \le-\frac1{24}\sum_i\mathbb E D_i+o(h\epsilon). \tag{8}
$$

## 4　同时进入尾部及全零比较

在 $C$ 上直接用 $\mathrm{FDP}\le1$。若全部四个真零均大于 $4h$，任何含真零的拒绝至少在第 5 秩。最多只能有四个真零被拒，因此 FDP 至多为 $4/5$。
由第 2 节推论 2，在 $C$ 上用 $U_i$ 代替 $U'_i$ 判断 $2h,4h$ 阈值只产生 $o(h\epsilon)$ 的误差。故
$$
 \mathbb E[(\mathrm{FDP}-L)\mathbf1_C]
 \le \mathbb E\left[
 \left(1-g(U_1)-g(U_2)-\tfrac15\mathbf1_{\{\min(U_1,U_2)>4h\}}\right)\mathbf1_C
 \right]+o(h\epsilon). \tag{9}
$$

- 若 $\rho\ge0$，则给定 $U_1=u$ 后 $U_2\le6h$ 的概率随 $u$ 非增。由此 $\Pr(U_i\le th\mid C)\ge t/6$ 对 $0<t\le6$ 成立。所以条件基线 $g(U_1)+g(U_2)$ 的期望至少为 1，(9) 主项非正。
- 若 $\rho\to0$，则给定 $C$ 的 $(U_1/h,U_2/h)$ 弱收敛到 $(0,6)^2$ 上的均匀分布。证明时写 $b=-\Phi^{-1}(6h)$，在联合密度中代入 $X_i=-b-t_i/b$，$t_i\ge0$，略去归一化常数，密度为
$$
 \exp\left(-\frac{t_1+t_2}{1+\rho}-
 \frac{t_1^2-2\rho t_1t_2+t_2^2}{2b^2(1-\rho^2)}\right).
$$
该式被 $e^{-(t_1+t_2)/2}$ 控制，极限为独立标准指数密度。又 $\Phi(-b-t_i/b)/h\to6e^{-t_i}$，结论成立。故 (9) 主项除以 $\Pr(C)$ 后趋于 $-1/45$，严格为负。
- 若 $\lim\rho<0$，则将 $X_1,X_2$ 相加得 $\Pr(C)\le\bar\Phi(b\sqrt{2/(1+\rho)})=o(h^2/z^2)$，因为 $b/z\to1$ 且 $1/(1+\rho)$ 最终与 1 保持固定正间隔。$\rho=-1$ 时概率为零。

为比较最后一种情形，取两个各含三个相同坐标的全零块，两个代表元 $U,V$ 的高斯相关系数为 $-1/z^2$。BH 发生拒绝当且仅当 $U\le3h$ 或 $V\le3h$ 或二者均不超过 $6h$。记
$$
 p(u)=\Pr(V\le6h\mid U=u)
 =\Phi\left(\frac{-b+\Phi^{-1}(u)/z^2}{\sqrt{1-z^{-4}}}\right).
$$
则 $p$ 递增，容斥给出
$$
 s_6(q)-q\ \ge\ \int_0^{3h}\big[p(3h+u)-p(u)\big]\,du
 \ \ge\ h[p(4h)-p(2h)] .
$$
对 $2\le t\le4$，置 $z_t=-\Phi^{-1}(th)$。由第 2 节的分位数展开，
$$
 z^2p'(th)=
 \frac{\phi((b+z_t/z^2)/\sqrt{1-z^{-4}})}
 {\sqrt{1-z^{-4}}\phi(z_t)}
 \longrightarrow\frac6{et}
$$
一致成立。于是 $s_6(q)-q\ge c h^2/z^2$，其中 $c>0$ 为某个固定常数。

综上，若极限相关系数非负，(8)、(9) 给出 $\mathrm{FDR}\le q$，其中 $\epsilon>0$ 时由 (4) 吸收全部 $o(h\epsilon)$ 项。若极限相关系数为负，则 $\mathrm{FDR}\le q+o(h^2/z^2)$。两种情形均与假设相矛盾。

## 5　核算范围

[有限状态程序](six_boundary.py)以有理数复核第 3 节的两次逐点比较，覆盖 224 个初步状态和 350 个精细状态。[核算记录](six_boundary.txt)中的最小差异单位损失为 $1/24$。连续部分依赖正文给出的极限论证，未完整形式化。


[Lean 4.36 源文件](Critical.lean)用内核判定逐点不等式，七维为第 2 节式 (1)，六维为第 3 节两次比较。两条有限命题均报告无公理依赖。运行 `py -3.11 check_lean.py` 可在临时目录重编译，[结果](lean.txt)记录了所用版本和依赖。正态分布、积分及极限论证仍由正文给出。

## 6　与早期技术稿核对

早期公开技术稿 第 16–20 页的第 27–35 节已证明五、六维固定真零矩阵及其一类随水平变化的推广。该材料允许组间相关系数与 1 的差乘 $\log(1/q)$ 趋于无穷，但同组真零必须完全相同。这里第 1 节的条件 (1) 允许组内两个真零相关系数严格小于 1，只要求其与 1 的差乘 $\log(1/q)$ 趋于零。两份论证都将首项取等归结为两个双真零簇，并用负相关的两个三元全零块比较。本稿用第 2 节的阈值变化公式和第 3 节的有限秩损失吸收组内误差，第 4 节直接对同时入尾事件条件化。固定真零结论本身及两组三元全零比较的思路并非本稿独有。
