# 分拆常数随维数增长的两项展开

以下是对[全零二阶主项中整数分拆问题](../general/global.md)的补充。所有对数均为自然对数。这里只分析确定性的整数分拆目标。由此推出概率的结论时，先在每个固定维数令 $q\downarrow0$，再令维数增长。

**结论。** 定义 $H(x)=-x\log x-(1-x)\log(1-x)$，$W(a,b)=(a+b)^2H(a/(a+b))$，$L_K=\max_{\sum a_i=K}\sum_{i<j}W(a_i,a_j)$，其中 $a_i$ 均为正整数。则

$$
\boxed{\displaystyle \frac{L_K}{K^2}
       =\frac{\log K+1+\log 2}{4}+o(1).} \tag{1}
$$

一个大小为 $\lfloor K/2\rfloor$ 的块加其余全部单点可以达到 (1) 的精度。这里只断言渐近达到这两项。有限维最优分拆的核验见[单独程序](partitions.py)和[精确输出](partitions.txt)。

## 1　最优分拆的质量集中在两端

写 $L=\log K$，$w_i=a_i/K$，$x_i=\log a_i\in[0,L]$。记
$$
 f(u)=\frac{W(e^u,1)}{e^u},\qquad d(u)=f(u)-u\quad (u\ge0).
$$
由二次齐次性，归一化分数为
$$
 S=\frac1{K^2}\sum_{i<j}W(a_i,a_j)
   =\sum_{i<j}w_iw_j f(|x_i-x_j|).
$$
直接计算得 $f''(u)=e^u\log(1+e^{-u})+e^{-u}\log(1+e^u)-1>0$，其中严格性由 $\log(1+z)>z/(1+z)$ 得到。又 $f'(u)\to1$，$d(u)\to1$，故
$$
 1\le d(u)\le d(0)=4\log 2.
$$
取一个大小为 $m=\lfloor K/2\rfloor$ 的块和 $K-m$ 个单点。跨块分数为 $m(K-m)f(\log m)/K^2=(L-\log2+1)/4+o(1)$，单点之间的分数为 $4\log 2\binom{K-m}{2}/K^2=(\log2)/2+o(1)$。相加即得 (1) 的下界。

以下取任一最优分拆，记 $p(v)=\sum_{i:x_i>v}w_i$。对每一对 $x_i,x_j$ 计算位于两者之间的水平线长度，得到
$$
 S\le 2\log 2+\int_0^L p(v)(1-p(v))\,dv
   =2\log 2+L/4-\int_0^L(p(v)-1/2)^2\,dv.
$$
由下界得到最后一个积分为 $O(1)$。因 $p$ 非增，对任何 $0<v<L$ 均有
$$
 |p(v)-1/2|=O\big(\min(v,L-v)^{-1/2}\big). \tag{2}
$$
若 $p(v)\ge1/2$，以 $[0,v]$ 的积分下界证明。否则改用 $[v,L]$。

## 2　小块、跨组项和大块

按 $x_i\le L/2$ 或 $x_i>L/2$ 分为小块组与大块组，质量分别为 $a,b$。令 $b=1/2+\delta$，则 (2) 给出 $\delta=O(L^{-1/2})$。在小块组定义
$$
 A(v)=\sum_{i\text{ 小}:x_i>v}w_i,\qquad
 T=\sum_{i\text{ 小}}w_i x_i=\int_0^{L/2}A(v)\,dv.
$$
在大块组定义 $\beta_i=w_i/b$、$y_i=-\log\beta_i=L+\log b-x_i\in[0,L/2]$，以及
$$
 B(v)=\sum_{i\text{ 大}:y_i>v}w_i,\qquad
 U=\sum_{i\text{ 大}}w_i y_i=\int_0^{L/2}B(v)\,dv.
$$

**小块组。** 使用 $d(u)\le4\log 2$ 及与第 1 节相同的分层积分，
$$
 S_{ss}\le 2(\log2)a^2+aT-\int_0^{L/2}A(v)^2\,dv. \tag{3}
$$

**跨组项。** 除质量 $O(L^{-1/2})$ 的块外，小块满足 $x_i\le L/4$，大块满足 $x_j>3L/4$。这是 (2) 在两个四分位点的直接结果。因此跨组求和可把 $d(x_j-x_i)$ 换成 1，总误差 $o(1)$，得到
$$
 S_{sb}=ab(L+1+\log b)-aU-bT+o(1). \tag{4}
$$

**大块组。** 先给出一个熵不等式。对任意正概率向量 $\beta$ 定义
$$
 F_i(z)=(\beta_i+z)\log(1+z/\beta_i),\quad
 D_i=y_i-\sum_{j\ne i} F_i(\beta_j).
$$
因 $F_i$ 凸且 $F_i(0)=0$，它在非负轴上满足 $F_i(z_1)+F_i(z_2)\le F_i(z_1+z_2)$。从 $F_i(1-\beta_i)=y_i$ 得 $D_i\ge0$，并且
$$
 \sum_{i<j}W(\beta_i,\beta_j)
   =\sum_i\beta_i\sum_{j\ne i}F_i(\beta_j)
   =\sum_i\beta_i y_i-\sum_i\beta_i D_i. \tag{5}
$$
还需量化末项。对任意 $i,j$，
$$
 F_i(\beta_j)\le\beta_j\{(y_i-y_j)_++3\}.
$$
事实上若 $\beta_j\le\beta_i$，用 $\log(1+z)\le z$ 得到 $2\beta_j$ 的上界。否则令 $z=\beta_i/\beta_j\in(0,1)$，将 $F_i(\beta_j)/\beta_j$ 写成 $-\log z+(1+z)\log(1+z)-z\log z$，后两项之和小于 3。于是
$$
 D_i\ge\sum_j\beta_j\min(y_i,y_j)-3.
$$
取 $M=L^{1/4}$，由 $B(M)\le b-p(L+\log b-M)$ 及 (2) 得 $B(M)=o(1)$。利用 $D_i\ge0$ 仅保留 $y_i>M$ 的项，可得
$$
 b^2\sum_i\beta_iD_i
 \ge\sum_{i,j\text{ 大}}w_iw_j(\min(y_i,y_j)-M)_+-3bB(M)
 =\int_M^{L/2}B(v)^2\,dv-o(1).
$$
代入 (5)，并用 $W$ 的二次齐次性，
$$
 S_{bb}\le bU-\int_M^{L/2}B(v)^2\,dv+o(1). \tag{6}
$$

## 3　合并

由 (3)、(4)、(6) 得
$$
\begin{aligned}
 S&\le 2(\log2)a^2+ab(1+\log b)+L/4+R+o(1),\\
 R&=-\delta^2 L-2\delta T+2\delta U
    -\int_0^{L/2} A(v)^2\,dv-\int_M^{L/2}B(v)^2\,dv.
\end{aligned}
$$
由 $\pm2\delta z-z^2\le\delta^2$，小块积分和大块截断积分合计至多贡献 $\delta^2(L-M)$。截断丢下的线性项绝对值至多 $2|\delta|M=o(1)$。故 $R\le o(1)$。令 $a,b\to1/2$ 即得 (1) 的上界。

结合[固定维数全零展开](../general/global.md)，该结论也可写为
$$
 \lim_{K\to\infty}
 \left(4e\lim_{q\downarrow0}\frac{[\bar\Phi^{-1}(q)]^2}{q^2}
 (s_K(q)-q)-\log K\right)=1+\log 2.
$$
证明没有给出交换两个极限所需的一致误差控制。
