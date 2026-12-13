# 统一尾部证书 · $z\ge10$

**结论。** 在 [Lyu 和 Wang 的单侧模型](https://arxiv.org/abs/2611.19589v1) 中，令 $h=q/4$，$z=-\Phi^{-1}(h)$。本证书对整个无限区间证明

$$
z\ge10\quad\Longrightarrow\quad
 f_{3,4}(q)\le\frac{399}{100}h=\frac{399}{400}q,\qquad f_4(q)=s_4(q).
$$

相应的 $q$ 范围为 $0<q\le4\bar\Phi(10)\approx3.048\times10^{-23}$。第二式利用原文定理 5.2、5.3 与独立全零下界。对于更大水平，$z=10$ 正好也是[相邻证书](../theory/certify_range.py)的端点。

证明采用[二元表证书](../theory/pair_proof.md)第 1–4 节的逐点不等式和耦合界。这里取 $x=z\theta$、$\delta=1/z^2$ 重新计算该证书的输入，避免在 $h$ 极小时直接计算正态尾概率或两个接近 1 的相关系数之差。全程无需三元高斯积分。另有[独立解析推导](proof.md)给出较小的尾部范围 $z\ge120$，下面的证明不依赖那份推导。

## 1. 量化正态尾比值

本节取正分位数 $z_i=-\Phi^{-1}(ih)>0$，$1\le i\le4$，与二元表手稿的负分位数相反。记

$$
\lambda(x)=\frac{\phi(x)}{\bar\Phi(x)},\qquad
u_i=z(z-z_i),\quad a_i=z_i/z=1-\delta u_i,\quad m_i=\lambda(z_i)/z .
$$

对 $x>0$ 有

$$
x+\frac{x}{x^2+2}\le\lambda(x)\le x+\frac1x . \tag{1}
$$

令 $M=1/\lambda$，满足 $M'-xM+1=0$。代入上、下比较函数 $f=(x^2+2)/(x^3+3x)$、$f=x/(x^2+1)$，$f'-xf+1$ 分别等于 $-6/(x^3+3x)^2$、$2/(x^2+1)^2$。乘 $e^{-x^2/2}$ 积到无穷即可比较 $f$ 与 $M$。另外 $\lambda'(x)=1-\operatorname{Var}(N\mid N>x)$，$N$ 是标准正态。由 $\lambda'=\lambda(\lambda-x)$ 及 (1) 可知 $0<\lambda'\le1$。

固定 $0\le d\le\delta\le D\le0.01$。由 $\log i=\int_{z_i}^z\lambda(y)\,dy\ge(z^2-z_i^2)/2$，得

$$
a_i\ge a_0=\sqrt{1-2D\log i}>R=0.985 .
$$

再用 $\lambda(z)\le z(1+D)$、$\lambda(z_i)\ge z a_0$，给出初值 $\ell=\log i/(1+D)\le u_i\le U=\log i/a_0$。由于 $z_i>9$，$y/(y^2+2)$ 在积分区间递减。由 (1)，对 $i>1$，

$$
\log i=u_i(1-\delta u_i/2+\delta c_i),\qquad
\frac1{1+2D}\le c_i\le\frac1{a_0}.
$$

程序确认初始 $U/2<1/(1+2D)$，故以下包围更新可重复四次。

$$
\ell\gets\frac{\log i}{1+D(1/a_0-\ell/2)},\qquad
U\gets\frac{\log i}{1+d(1/(1+2D)-U/2)} .
$$

$i=1$ 时 $u_1=0$，上述公式也返回 0。由 (1) 以及 $a_i=1-\delta u_i$，最后使用

$$
1-DU\le a_i\le1-d\ell,\quad
1-DU+\frac{d}{1+2D}\le m_i\le1-d\ell+\frac{D}{a_0}. \tag{2}
$$

## 2. 角度导数与二元表

真零二元潜变量的相关系数为 $\rho=\cos\theta$。写 $C_{ij}(x)$ 为两个真零 $p$ 值分别不超过 $ih$ 和 $jh$ 的联合概率除以 $h$，其中 $x=z\theta$。定义

$$
T(x,\delta)=\frac{\tan(x\sqrt\delta/2)}{\sqrt\delta/2},\qquad T(x,0)=x .
$$

对 $1\le i\le j\le4$，初值 $C_{ij}(0)=i$。由 [Plackett 公式](https://doi.org/10.1093/biomet/41.3-4.351) 和半角恒等式，

$$
-\partial_x C_{ij}(x)=\sqrt{\frac{ij m_i m_j}{2\pi}}\,
 \exp\!\left[-\frac{(a_i+a_j)^2 T^2}{32}
             -\frac{(u_j-u_i)^2}{2 T^2}\right]. \tag{3}
$$

具体地，先对 $\theta$ 求导，指数为 $-(z_i+z_j)^2/[4(1+\rho)]-(z_i-z_j)^2/[4(1-\rho)]$。从中提出 $-(z_i^2+z_j^2)/4$，结合 $\phi(z_i)=ih z m_i$ 和 $d\theta/dx=1/z$ 即得 (3)。

程序选 $N=8192$、$\Delta x=8/N$。对每个 $[d,D]$，在 $0\le x\le8$ 上，$T$ 随 $\delta$ 非减，因此各中点分别用 $T(x,d)$ 与 $T(x,D)$ 包围。按 (2) 控制前因子及指数，$u_j-u_i$ 在 $i=j$ 时精确取 0，$i<j$ 时程序核实其区间下端为正。对 (3) 上、下界分别求和。

对固定的 $\delta,i,j$，(3) 的右侧单峰，因为指数是 $-A T^2-B/T^2$，$A,B\ge0$。其高度小于 1.65，由前因子的球算术上界检验。步长 $\Delta x/2$ 的中点求积在任意网格前缀上的误差至多为 $1.65\Delta x/2$，即半步长乘总变差上界 $2\times1.65$。每个闭格由左端的上界和右端的下界控制，因为 $C_{ij}$ 非增。

**无限区间。** 最后一格 $[8-\Delta x,\infty)$ 取左端上界和下界 0，故较大角距全部包括在内。高斯矩阵退化端点同样适用。二元表的 $C_{i5}=i$，单元 $m_{55}$ 可能很大，公共函数先从权重矩阵 $W,V$ 分别减去常数 $W_{55},V_{55}$。因为 $W_{55}+2V_{55}=0$，该操作保持逐点和不变，$m_{55}$ 的系数变为 0。对二元表的 $f_{ij}$ 列，取 $C_{13}$ 上界与 $10^{-6}$ 的较大者，覆盖相关系数为负时所需的 $q$，因为 $4\bar\Phi(10)<4e^{-50}<10^{-6}$。

## 3. 备择角和行列式

二元表手稿 §2 的量满足

$$
z D_m=(m+1) z(\lambda(z_m)-\lambda(z_{m+1}))
 \le(m+1)\log((m+1)/m)/R ,
$$

其中用了 $\lambda'\le1$ 以及 $\lambda(y)\ge Rz$。对 $b=z\alpha>0$，因 $0<\alpha<\pi/2$ 时 $\cot\alpha\le1/\alpha$，有

$$
 g_m(\alpha)\le\operatorname{erf}\left(
 \frac{(m+1)\log((m+1)/m)}{\sqrt8 R b}\right).
$$

当 $\alpha\ge\pi/2$ 时 $g_m=0$，同一上界仍适用。$b=0$ 时取 1。类似地 $z(z_3-z_4)/\sqrt{2\pi}\le\log(4/3)/(R\sqrt{2\pi})$。

将三个真零间的缩放角按从大到小排序。公共程序枚举最小备择缩放角 $b$ 所在区间 $[X,X+s]$，其他两角的下界为 $\max(X,x_{ij}^{\rm lo}-X-s)$。只须枚举 $0\le b\le4$，最后一段还包括 $b>4$。确实，所有用于计算下界的 $x_{ij}^{\rm lo}\le8$，最后一个 $X\le4$ 且 $X+s\ge4$，故该段给出的每个下界至多为 4。

令 $\Delta$ 为三个真零的相关矩阵行列式，$s$ 为原角的半周长。若最大真零缩放角所在的盒触及最后的无界格，不使用条件密度改进。否则所有缩放角至多为 8，故 $zs\le12$，各相关正弦的自变量在 $[0,1.2]$，均处于递增区间。对 $0\le y\le12$ 有

$$
 z\sin(y/z)\ge10\sin(y/10),\qquad z\sin(y/z)\le y .
$$

用下界估计 $z^4\Delta=4[z\sin s]\prod_{i<j}[z\sin(s-\theta_{ij})]$，用上界估计 $z\sin\theta_{ij}$，即可在二元表手稿 §3 的 $\gamma_k$ 中约去缩放。即使较小的两边之一的区间上端尚未细分，排序也保证它不超过最大边的上端。若行列式下界为 0，直接放弃该改进。原来的角排序和三角不等式在统一缩放后不变。缩放模式不使用原来的固定周长上界。

## 4. 证书与复现

[验证程序](certify_scaled.py)调用[公共二元表验证器](../theory/certify_pair.py)的逐点枚举、线性组合和区间分枝函数。用 88 位 Arb 包围超越函数和累积积分，各表乘 $10^6$ 后向需要的方向取整，条件密度中行列式乘积和向下取整的平方根均使用 Python 整数。检查的十段为 $[j/1000,(j+1)/1000]$，$j=0,\ldots,9$，覆盖所有 $0<\delta\le0.01$。含 $\delta=0$ 的第一段只用连续延拓的表达式，不会出现除以零。

在项目目录可用以下命令复现。

~~~powershell
$env:PYTHONPATH = "$PWD\.deps"
py -3.11 -B round2/tail/certify_scaled.py
~~~

[运行记录](scaled_result.txt)共 44,530 个终止盒，其中 10,942 个由可行性条件排除，50 个由邻近重合界处理，442 个由加权二元界处理，3,619 个由直接界处理，3,633 个由条件密度改进处理，25,844 个由完整的单触发及双触发耦合界处理。全部通过 $399/100$ 的统一比较。若出现无法判定的最细盒，程序抛出异常。
