# 全维稿所用双侧 Simes 粗界的复核

以下重建的是[项目已归于 Wei 推论 2.2](../research/next/large/records_audit.md)的粗界，不作新定理主张。用它能直接检查全维稿两个使用点是否允许奇异矩阵。

设 $P_i=2\bar\Phi(|X_i|)$，共有 $n$ 项。对 $q\ge1/e$ 结论 $\Pr(S\le q)\le eq$ 显然。否则令 $k=n-j+1$，将 $t_j=ekq/n$ 按 $j=1,\ldots,n$ 递减排列，定义

$$ D(t)=\frac1{nt}\sum_i \big[\log(t/P_i)\big]_+ . $$

若 Simes 在第 $k$ 秩过线，则 $D(ekq/n)\ge1/(eq)$。令 $H_j$ 为前 $j$ 个分数均严格小于 $1/(eq)$ 的集合，$H_0$ 为全空间。由于 $-\log\bar\Phi(x)$ 在正半轴凸且递增，$H_j$ 在高斯坐标上是中心对称凸集。

对每个 $i,j$，用密度 $[\log(t_j/P_i)]_+/t_j$ 相对于原测度定义 $Q_{ij}$。这是概率测度，因为 $P_i$ 均匀。在它之下 $P_i$ 分布等同于 $t_j U V$，其中 $U,V$ 独立均匀。条件于 $X_i=x$，其余坐标可写成线性均值加独立高斯残差。对中心对称凸集 $H$，$\Pr(H\mid X_i=x)$ 是 $x$ 的偶对数凹函数，故随 $|x|$ 非增。这由 Prékopa 边缘定理得到，将残差写成独立标准高斯的线性像即可包含奇异矩阵。

随 $j$ 增大，$t_j$ 递减，故在这些测度下 $|X_i|$ 随机增大，$Q_{i,j+1}(H_j)\le Q_{ij}(H_j)$。按首次过线分解，

$$
\frac{\Pr(S\le q)}{eq}
\le\sum_j\mathbb E[D(t_j)\mathbf1_{H_{j-1}\setminus H_j}]
=\frac1n\sum_i\sum_j[Q_{ij}(H_{j-1})-Q_{ij}(H_j)]\le1 .
$$

这就是所需的双侧粗界。把单侧值替换成对应双侧值至多增大一倍，故任意事先指定的单双侧组合都有 $2eq$ 上界。它本身还不能给出首项系数 1，后者需要[全维稿的等周与耦合论证](../research/next/records2/proof.md)。
