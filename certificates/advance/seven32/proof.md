# 五维、四个真零、最小真零夹角至少 $7\pi/32$

## 命题

令 $K=5,\ q=1/20,\ h=q/5=1/100$。四个真零的 $p$ 值是 $\Phi(X_i)$，一个备择的 $p$ 值是 $a(Y)$，其中 $a$ 为取值于 $[0,1]$ 的非降 Borel 函数。五个潜变量有标准正态边缘且联合高斯，允许相关矩阵奇异。若对所有 $i<j\le4$ 均有
$$
 \theta_{ij}=\pi^{-1}\arccos\operatorname{corr}(X_i,X_j)\ge 7/32,
$$
则
$$
 \operatorname{FDR}<\frac{300581}{6000000}<0.05010<s_5(0.05).
$$
最后一步只用[全零下界程序](../bridge/lower.py)及其[输出](../bridge/lower.txt)。该程序用两个分别重复两次、三次的全零高斯坐标给出下界。这里证明的是与全零上确界的比较，单凭这个上界不能推出 $\operatorname{FDR}\le0.05$。

## 逐点不等式与合并

记 $Z=-Y,\ D=\mathbf1_{\{a(Y)>2h\}}$。由单调性与标准正态分布的连续性，取 $c=\Pr(D=1)$，则 $D=\mathbf1_{\{\Phi(Z)\le c\}}$ 几乎处处成立，包括 $c=0,1$。把每个 $p$ 值放进箱号 $\min(\{j\in\{1,\dots,5\}:p\le jh\}\cup\{6\})$，记真零箱号为 $b_i$。取 $B=60000$。

按 $c$ 所属区间选取[三元表](prices.txt)与[二元表](gates.txt)的同一行。表头是行数，三元表每行按非降三元箱号的字典序给出 56 个整数，延拓成对称函数 $C$，末尾是 $0,g$。二元表每行是两个区间端点乘 $10^6$ 后的整数和 $S_1,\ldots,S_6,0,R,V$，其中 $R\ge0$。九个闭区间覆盖 $[0,1]$。按[既有合并方法](../one/proof.md)，直接核对
$$
 4B\,\operatorname{FDP}
 \ \le\ \sum_{i<j<k\le4} C(b_i,b_j,b_k)+D\sum_{i=1}^4 S_{b_i}.
$$
每行枚举四个真零的 126 种非降箱号和六个备择箱号，用五个箱号排序后满足第 $j$ 个值不超过 $j$ 的最大秩计算 BH 拒绝数。没有该秩时拒绝数为零，FDP 亦为零。备择箱号大于 2 恰好对应 $D=1$。[分数检验](join.txt)通过全部 $9\cdot126\cdot6=6804$ 个情形，排序只用到了对称性。

[三元检验](certificate.txt)逐行证明 $100\,\mathbb E C(b_i,b_j,b_k)<g$。[二元检验](gate.txt)逐行证明
$$
 100\,\mathbb E(S_{b_i}D)<V+R\mathbf1_{\{t_i<7/64\}},
 \qquad t_i=\pi^{-1}\arccos\operatorname{corr}(X_i,Z).
$$
单位方差相关矩阵可表示为单位向量的 Gram 矩阵。若两个 $t_i$ 严格小于 $7/64$，由球面三角不等式，这两个真零的夹角严格小于 $7\pi/32$。因此至多一项可增加 $R$。逐点不等式取期望即得
$$
 \operatorname{FDR}<\frac{4g+4V+R}{400B}.
$$
各行上界的最大值出现在第 4、5 行，两行均有 $g+V=300581$ 且 $R=0$。

## 连续验证及变动范围

[复核脚本](check.py)读取已有程序，分别替换数据路径、区域端点和最终比较值。三元验证沿用[条件高斯积分、Abel 求和与导数界](../price/proof.md)，仅将初始 32 等分时最小边格号从 8 调到 7。排序后的严格可行点满足三角不等式和三边和小于 2，格号 $i\le j\le k$ 满足 $i\ge7,\ k\le i+j+1,\ i+j+k<64$，故初始 1553 个闭盒及其子盒覆盖全部严格可行点。边界由闭包覆盖，期望对相关矩阵连续，因为每一条分箱边界都具有零概率。三元程序累计检查 900756 个盒，最深至 2048 等分。九行原始整数系数绝对值不超过 300000，三阶混合差分绝对值之和最大为 7661213，低于原整数范围论证中的 $10^7$。最紧的第 4 行仍有 $62833788/3221225472$ 个输入单位的通过余量，见[审计](audit.txt)。

二元验证沿用[带余项的 Gauss–Legendre 积分与偏导区间](../gate/proof.md)，将 $[0,1]$ 按角度初分成 64 个闭区间，仅前七个区间可使用 $R$。第八个闭区间含 $7/64$ 且未使用 $R$，因此接缝处也满足所需的严格判定。连续验证不依赖[候选搜索](search.py)的浮点结果。搜索脚本会覆盖两个输入表，仅宜在独立副本用于重新寻优。

## 复核指令

在本目录运行。需要 Python 3.11、numpy、python-flint 和支持 OpenMP 的 GCC。保留 Python 与 C++ 断言。若已有同一份三元输入表也可以直接复制，SHA-256 应为 d4b3cddae5fa3b60e88aa583a2ccf0a78ca5f328a382415c84cf1a4afcdd964b。

~~~powershell
$env:PYTHONPATH = "../../.deps"
$env:OMP_NUM_THREADS = "4"
py -3.11 -B ../price/tables.py
py -3.11 -B check.py triple
g++ -O3 -Wall -Wextra -std=c++17 -fopenmp verify.cpp -o verify.exe
.\verify.exe > certificate.txt
py -3.11 -B check.py audit
py -3.11 -B check.py gate
py -3.11 -B check.py join
~~~

[三元输入](prices.txt) SHA-256 为 5af73ccedb46d6b0f3c6d7a753209962f0fbccdac7e1852c957c8279e4a0af4e。[二元输入](gates.txt) SHA-256 为 7d18b2f64317c0f1d2bc692d485568d2ee3ebec40a00bb11b55b7e9c9a9f697e。

另外，以 GCC 的 -ftrapv 选项对有符号整数溢出启用陷阱后重算，[复算记录](trap.txt)与原记录逐字节相同。
