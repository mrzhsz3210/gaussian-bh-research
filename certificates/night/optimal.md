# 六维两个双真零簇的最优相关系数与尖锐渐近

## 1　模型和结论

令 $0<q<1$，$h=q/6$。设 $X_1,X_2$ 联合标准正态，相关系数为 $\rho\in[-1,1]$，记 $U_i=\Phi(X_i)$。取四个真零值 $U_1,U_1,U_2,U_2$ 和两个备择值
$$
 A_i=\begin{cases}1,&U_i\le 2h,\\4h,&U_i>2h.\end{cases}
$$
它们分别是 $-X_i$ 的 Borel 非降函数。令 $E_q(\rho)$ 为这一模型中 BH 的 FDR 减去 $q$，$s_6(q)$ 为六个真零时的 FDR 上确界。本篇只在这个一参数族内求最优值。

**定理。** 对所有 $0<q<1$，
$$
 \max_{\rho\in[-1,1]} E_q(\rho)
 \le \frac23(s_6(q)-q).
$$
对 $0<q\le1/2$，最大超额严格为正，最优相关系数 $\rho_q$ 唯一且在 $(-1,0)$。记 $b=-\Phi^{-1}(q)$，$p_q=1/(1+\rho_q)$。当 $q\downarrow0$ 时，
$$
 p_q=p_*+\frac{y_*}{b^2}+O(b^{-4}),\qquad
 E_q(\rho_q)=\lambda\,b^{-4}e^{-p_*b^2}\big(1+O(b^{-2})\big).
 \tag{1}
$$
这里 $p_*=1.494207391358\ldots$，$y_*=1.605525491700\ldots$，$\lambda=0.00549373216282\ldots$，常数的精确定义在第 4 节。

## 2　五项恒等式和同相关全零比较

固定 $q,\rho$，用
$$
 B(s,t)=\Pr(U_1\le sq,U_2\le tq),\qquad F(s)=B(s,1),\qquad 0\le s,t\le1.
$$
设 $C=\{U_1,U_2\le6h\}$，$g(u)=(\mathbf1_{\{u\le2h\}}+\mathbf1_{\{u\le4h\}})/2$。在 $C^c$ 上，若仅一个主元不超过 $6h$，它落在 $(0,2h]$、$(2h,4h]$、$(4h,6h]$ 时的 FDP 依次为 $1,1/2,0$。若两个主元都超过 $6h$，FDP 为零。因此在 $C^c$ 上 FDP 等于 $L=g(U_1)+g(U_2)$，且无条件期望 $\mathbb E L=q$。

在 $C$ 上将两个主元按从小到大写为 $u,v$。直接检查 BH 各秩可得

|条件|拒绝数|FDP|
|---|---:|---:|
|$v\le2h$|4|1|
|$u\le2h<v\le5h$|5|$4/5$|
|$u\le2h,\ 5h<v\le6h$|2|1|
|$2h<u\le v\le6h$|6|$2/3$|

以 $2/3$ 为起点，在 $u\le2h$ 时加 $1/3$，再在表中第二行减 $1/5$。利用交换性，
$$
 \begin{aligned}
 \mathbb E[\mathrm{FDP}\,\mathbf1_C]
 &=\tfrac23 F(1)+\tfrac13[2F(1/3)-B(1/3,1/3)]\\
 &\quad-\tfrac25[B(1/3,5/6)-B(1/3,1/3)],\\
 \mathbb E[L\mathbf1_C]&=F(1/3)+F(2/3).
 \end{aligned}
$$
相减得
$$
 E_q(\rho)=\tfrac23F(1)-\tfrac13F(1/3)-F(2/3)
             +\tfrac1{15}B(1/3,1/3)-\tfrac25 B(1/3,5/6).
 \tag{2}
$$

在全零模型中取四个 $U_1$ 和两个 $U_2$。发生拒绝当且仅当 $U_1\le 2q/3$、$U_2\le q/3$、$C$ 三件事至少发生一件。取三个 $U_1$ 和三个 $U_2$ 时，前两个阈值都换成 $q/2$。相应的全零 FDR 减去 $q$ 分别为
$$
 H_{42}=F(1)-F(2/3)-F(1/3),\qquad H_{33}=F(1)-2F(1/2).
$$
由 (2)，
$$
 E_q(\rho)-\tfrac23H_{42}
 =\tfrac13[F(1/3)-F(2/3)]
   +\tfrac1{15} B(1/3,1/3)-\tfrac25 B(1/3,5/6)\le0. \tag{3}
$$
至此只用了两个均匀主元的交换性。由 $H_{42}\le s_6(q)-q$ 得到全水平上界。

对 $-1<\rho<1$，
$$
 F'(s)=q\Phi\!\left(\frac{\Phi^{-1}(q)-\rho\Phi^{-1}(sq)}{\sqrt{1-\rho^2}}\right),\qquad 0<s<1.
$$
$\rho\ge0$ 时 $F$ 凹，$F(0)=0$，故 $H_{42}\le0$。$\rho\le0$ 时 $F$ 凸，故 $H_{42}\le H_{33}$。取 $X_2=\rho X_1+\sqrt{1-\rho^2}Z$，$Z$ 独立标准正态，由阈值边界零测得到各式对 $\rho$ 的连续性，包括两个奇异端点。综上
$$
 E_q(\rho)\le
 \begin{cases}
   0,&0\le\rho\le1,\\
   \tfrac23 H_{33},&-1\le\rho\le0 .
 \end{cases} \tag{4}
$$

## 3　$0<q\le1/2$ 时的唯一最优点

以下设 $q\le1/2$。用下表统一表示 (2) 的五个有符号项 $wB(s,t)$。

|$s$|$t$|$w$|
|---:|---:|---:|
|1|1|$2/3$|
|$1/3$|1|$-1/3$|
|$2/3$|1|$-1$|
|$1/3$|$1/3$|$1/15$|
|$1/3$|$5/6$|$-2/5$|

令 $p=1/(1+\rho)$，$\mathcal E_b(p)=E_q(1/p-1)$。在 $\rho\le0$ 的区域，$1\le p\le\infty$。由于 $\rho=-1$ 时 $C$ 为零测集，$\mathcal E_b(\infty)=0$。记 $z_s=-\Phi^{-1}(sq)$，$x=z_s-b$，$y=z_t-b$，均有 $x,y\ge0$。由二元正态的 Plackett 公式，$\partial_\rho B(s,t)$ 等于相关 $\rho$ 的二元正态密度在 $(z_s,z_t)$ 的值。此式也可由密度恒等式 $\partial_\rho\phi_\rho=\partial_{12}\phi_\rho$ 直接积分，在 $|\rho|<1$ 的紧区间上高斯衰减允许交换微分与积分。

把密度指数的正值写成
$$
 \frac{(z_s+z_t)^2}{4(1+\rho)}+\frac{(z_s-z_t)^2}{4(1-\rho)}
 =pb^2+f_p(x,y),\qquad
 f_p(x,y)=pb(x+y)+\tfrac p4(x+y)^2+\frac{p}{4(2p-1)}(x-y)^2 .
$$
于是
$$
 \mathcal E_b'(p)=-\frac{e^{-pb^2}}{2\pi p\sqrt{2p-1}}G_b(p),
 \qquad G_b(p)=\sum w e^{-f_p(x,y)}. \tag{5}
$$
这里用了 $\rho'(p)=-1/p^2$ 和 $p^2\sqrt{1-\rho^2}=p\sqrt{2p-1}$。

先记正态风险率 $m(a)=\phi(a)/\bar\Phi(a)$，其中 $\bar\Phi=1-\Phi$。由 $\phi(a)=\int_a^\infty u\phi(u)\,du>a\bar\Phi(a)$，有 $m'(a)=m(a)(m(a)-a)>0$。故 $s<1$ 时
$$
 e^{-f_1(x,0)}=\frac{\phi(z_s)}{\phi(b)}
 =s\,\frac{m(z_s)}{m(b)}>s .
$$
取 $s=2/3$，相应负项的绝对值就超过常数项。又对 $a=z_{1/3}-b>0$，$f_p(a,a)>f_p(a,0)$，故权重 $1/15$ 的项小于权重 $-1/3$ 项的绝对值。得到 $G_b(1)<0$。当 $p\to\infty$ 时所有非常数项趋于零，故 $G_b(\infty)=2/3$。

由 $-\log s=\int_b^{b+x}m(u)\,du$，固定 $s$ 时 $x$ 在 $b=0$ 最大。记 $c=z_{2/3}-b$，则
$$
 0<a<1,\qquad 0<c<9/20 .
$$
这里仅需 $\bar\Phi(1)<1/6$ 与 $\bar\Phi(9/20)<1/3$。在 $[0,1]$ 上积分下界 $e^{-u^2/2}\ge1-u^2/2+u^4/8-u^6/48$，并用 $\pi<22/7$，可逐项验证这两个有理端点。

写 $\dot f_p=\partial_p f_p$，有
$$
 \dot f_p(x,y)=b(x+y)+\tfrac14(x+y)^2-\frac{(x-y)^2}{4(2p-1)^2}
 \ge b(x+y)+xy .
$$
除常数项外，只需比较权重 $1/15$ 与 $-1/3$ 两项对 $G_b'$ 的贡献。若
$$
 5\dot f_p(a,0)\ge \dot f_p(a,a)=2ba+a^2,\tag{6}
$$
则由 $f_p(a,a)>f_p(a,0)$ 可得 $G_b'(p)>0$。

* 当 $b\ge1/3$ 时，$5\dot f_p(a,0)\ge5ba>2ba+a^2$。
* 当 $0\le b<1/3$ 且 $p\ge5/3$ 时，$5[1-(2p-1)^{-2}]/4\ge50/49>1$，故 (6) 仍成立。
* 当 $0\le b<1/3$ 且 $1\le p\le5/3$ 时，
$$
 f_p(c,0)<\tfrac53\cdot\tfrac13\cdot\tfrac9{20}
       +\tfrac14(\tfrac53+1)(\tfrac9{20})^2
       =\tfrac{77}{200}<\tfrac25<\log(3/2).
$$
最后一个不等式由 $\log t>2(t-1)/(t+1)$ 对 $t>1$ 成立得到。故此段 $G_b(p)<0$，仍由 $-e^{-f_p(c,0)}$ 控制常数项。

这证明 $G_b$ 在 $[1,\infty)$ 恰有一个零点 $p_q$，先负后正。式 (5) 表明 $\mathcal E_b$ 在此点取得唯一最大值，并严格大于其在无穷处的极限零。结合 (4)，这也是 $\rho\in[-1,1]$ 上的唯一最优点。

## 4　小水平展开

令 $r=-\log s,\ v=-\log t$，以下各和均取第 3 节表中的五项。定义
$$
 \begin{aligned}
 J(p)&=\sum w(st)^p
 =\tfrac23-\tfrac13(1/3)^p-(2/3)^p
  +\tfrac1{15}(1/3)^{2p}-\tfrac25(5/18)^p,\\
 M(p)&=\sum w(st)^p(r-v)^2.
 \end{aligned}
$$
$J(1)<0$，$J(\infty)=2/3$，且 $J'(p)>0$ 对 $p\ge1$ 成立，因为含 $\log3$ 的第二、四项合并后为 $(\log3)3^{-p}(1/3-2\cdot3^{-p}/15)>0$，其余两个非常数项的导数也为正。定义唯一根 $J(p_*)=0$，并令
$$
 D=J'(p_*),\qquad
 y_*=p_*-\frac{p_*(p_*-1)M(p_*)}{2(2p_*-1)D},
 \qquad \lambda=\frac{D e^{-y_*}}{2\pi p_*\sqrt{2p_*-1}} . \tag{7}
$$

对每个固定 $s$，$x=z_s-b$ 满足 $0\le bx\le r$。两次分部积分给出 $\bar\Phi(b)=\phi(b)b^{-1}(1-b^{-2}+O(b^{-4}))$。将此式用于 $\bar\Phi(b+x)/\bar\Phi(b)$ 并取负对数，
$$
 r=bx+x^2/2+\log(1+x/b)+O(b^{-4}),
 \qquad bx=r-(r+r^2/2)b^{-2}+O(b^{-4}).
$$
对 $y$ 同理。代入 (5)，在任意固定的 $1\le p\le P$ 上一致有
$$
 \begin{aligned}
 f_p(x,y)&=p(r+v)-b^{-2}\left[p(r+v)+
      \frac{p(p-1)}{2(2p-1)}(r-v)^2\right]+O(b^{-4}),\\
 G_b(p)&=J(p)+b^{-2}\left[-pJ'(p)+
      \frac{p(p-1)}{2(2p-1)}M(p)\right]+O(b^{-4}).
 \end{aligned} \tag{8}
$$
余项的一阶 $p$ 导数也为 $O(b^{-4})$，因为分位数与 $p$ 无关，$p$ 只通过有界的光滑系数和指数出现。固定 $P>p_*$，由 (8) 和唯一性先得 $p_q\to p_*$，再由 $J'(p_*)>0$ 得 $p_q-p_*=O(b^{-2})$。在 (8) 代入 $p_q$ 并展开一次，即得 (1) 中的 $p_q$ 公式。

最后置 $T_b(p)=G_b(p)/(p\sqrt{2p-1})$。在 $b\ge1,\ p\ge1$ 上，$T_b''$ 一致有界。这是因为 $bx,by$ 有界，$\dot f_p,\partial_p^2f_p$ 一致有界，$e^{-f_p}\le1$ 且 $1/(p\sqrt{2p-1})$ 连同前两阶导数都一致有界。又 $T_b(p_q)=0$，且 (8) 给出 $T_b'(p_q)=D/(p_*\sqrt{2p_*-1})+O(b^{-2})$。从最优点向无穷积分 (5)，换元 $p=p_q+t/b^2$，
$$
 \begin{aligned}
 \mathcal E_b(p_q)
 &=\frac{e^{-p_q b^2}}{2\pi b^2}
   \int_0^\infty e^{-t}T_b(p_q+t/b^2)\,dt\\
 &=\frac{e^{-p_q b^2}}{2\pi b^4}
   \left[\frac{D}{p_*\sqrt{2p_*-1}}+O(b^{-2})\right].
 \end{aligned}
$$
第二行用了 $\int_0^\infty te^{-t}\,dt=1$，二阶余项由 $t^2 e^{-t}$ 的可积性控制。代入 $p_q$ 即得 (1) 的超额公式。

因为 $e^{-b^2/2}\sim\sqrt{2\pi}\,bq$ 且 $b^2\sim2\log(1/q)$，等价写法为
$$
 E_q(\rho_q)\sim
 \lambda(2\pi)^{p_*}2^{p_*-2}\,q^{2p_*}\big[\log(1/q)\big]^{p_*-2}.
$$
系数约为 $0.06029134807175$。因此 $\rho_q\to 1/p_*-1=-0.330748860042\ldots$，对数幂 $\lim_{q\downarrow0}\log E_q(\rho_q)/\log q=2p_*=2.988414782716\ldots$。正文的全部符号结论依赖 (7) 的精确定义，十进制近似只用于说明数量级。
