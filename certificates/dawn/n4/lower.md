# 为什么四真两备择的上界不能直接降至 5%

取[两个双真零簇](../../night/optimal.md)的构造，固定 $q=1/20,\ h=1/120$。令 $X,Y$ 为相关
$$
 \rho=-465724564989442865/10^{18}
$$
的标准正态，$U=\Phi(X), V=\Phi(Y)$。六个值为
$$
 (U,U,V,V,a(U),a(V)),\qquad
 a(u)=\begin{cases}1&u\le2h,\\4h&u>2h.\end{cases}
$$
最后两项是 $-X,-Y$ 的 Borel 非降函数。故这是[四真两备择单侧高斯模型](proof.md)中的合法配置。以下给出的严格下界不依赖这个一参数族的最优性。

[直接验证器](lower.py)用 $h,2h,\ldots,6h$ 把 $U,V$ 各分七箱，直接按 BH 排序规则枚举 $7^2$ 个 FDP 值 $d_{ij}$。每个都是分母整除 60 的有理数。令 $H_k$ 为概率论约定的 Hermite 多项式，$e_k=H_k/\sqrt{k!}$，$\phi$ 为标准正态密度。令 $f_i(x)$ 为 $\Phi(x)$ 落入第 $i$ 箱的指标，设
$$
 a_{ik}=\int f_i(x)e_k(x)\phi(x)\,dx.
$$
常数系数就是箱长，$k\ge1$ 时利用
$$
 \int_{-\infty}^u e_k(x)\phi(x)\,dx
 =-\phi(u)e_{k-1}(u)/\sqrt k
$$
在两个端点相减。程序用三项递推计算归一化多项式。

由高斯条件期望 $\mathbb E[e_k(Y)\mid X]=\rho^k e_k(X)$ 和 Hermite 正交展开，
$$
 \mathrm{FDR}=\sum_{i,j}d_{ij}\sum_{k\ge0}\rho^k a_{ik}a_{jk}.
$$
截到 $k=128$，每对箱的余项绝对值由 Cauchy 不等式和 Parseval 恒等式控制为 $|\rho|^{129}\sqrt{p_i p_j}$，其中 $p_i$ 是箱长。$0\le d_{ij}\le1$、$(\sum_i\sqrt{p_i})^2\le7$，故总误差不超过 $7|\rho|^{129}<1.09\times10^{-42}$。

用 256 位 Arb 计算截断和，[记录](logs/lower.txt)确认
$$
 0.05000674928594084519411997
 <\mathrm{FDR}<
 0.05000674928594084519411998 .
$$
复算时从本目录设置 Python 搜索路径包含项目根目录下的 .deps，运行 `py -3.11 -B lower.py`。这条路径直接使用箱号与正交展开，和[旧积分程序](../../night/finite6/duo/optimal.py)的五项分解、Plackett 积分独立。该例严格超过标称水平，仍低于六维全零上确界的已证下界。
