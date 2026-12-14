# 五维全零下界，等相关系数为 $-1/7$

令 $s_5(q)$ 为五维全零高斯模型下 BH 至少拒绝一次的概率上确界。取一个固定的五维中心高斯向量，各方差为 1，各相关系数均为 $\rho=-1/7$。相关矩阵的特征值为 $1+4\rho=3/7$ 和四个 $1-\rho=8/7$，故可行。[严格计算](verify.txt)给出
$$
 \begin{aligned}
 s_5(0.049975)&>0.05012098,\\
 s_5(0.05)&>0.05014615,\\
 s_5(0.050007)&>0.05015320 .
 \end{aligned}
$$
全零时 FDR 等于至少拒绝一次的概率。固定矩阵下该事件随 $q$ 增大而扩张，故第一项下界也适用于整个 $[0.049975,0.050008]$。这里无须对混合配置的 FDR 假定单调性。

## 截至三元项的逐点下界

令 $p_i=\overline\Phi(X_i)$，与同时反号后用 $\Phi$ 的模型同分布。置 $h=q/5$，$b_i$ 为首个满足 $p_i\le jh$ 的箱号 $j\in\{1,\ldots,5\}$，没有则记 6。定义
$$
\begin{aligned}
L(i)&=\mathbf1_{\{b_i=1\}},\\
P(i,j)&=\mathbf1_{\{b_i,b_j\le2\}}(1-L(i)-L(j)),\\
T(I)&=\mathbf1_{\{\max_{i\in I} b_i\le3\}}
\left(1-\sum_{i\in I}L(i)-\sum_{\{i,j\}\subset I}P(i,j)\right),\quad |I|=3 .
\end{aligned}
$$
记 $G$ 为全部单项、二元项和三元项之和，$n$ 为落入前三箱的坐标数，$F$ 为 BH 至少拒绝一次的指示函数。则
$$
 F\ge G-3\binom n4 .
$$
当 $n\le3$ 时，$G$ 恰好表示前三个秩是否至少一个通过。若 $n=4,5$，必有 $F=1$。设第一、第二箱计数分别为 $u,v$，则二元和为 $\binom v2-\binom u2$。按每个坐标和每对坐标出现的次数收集三元和，得
$$
 G=\binom n3+\bigg(1-\binom{n-1}2\bigg)u+
 (3-n)\bigg(\binom v2-\binom u2\bigg).
$$
当 $n=4$ 时 $G\le4-2u+\binom u2\le4$，当 $n=5$ 时 $G\le10-5u+2\binom u2\le10$。这就证明了上式。[程序](verify.py)还枚举了全部 252 个非降箱型。[Lean 4](Strong.lean)直接检查了全部 $6^5=7776$ 个有序输入，逐点命题不依赖任何公理。

## 一维积分与四元余项

记 $z_j=\overline\Phi^{-1}(jh)$，$C(i_1,\ldots,i_m)=\Pr(X_k\ge z_{i_k},\ 1\le k\le m)$。由交换性，
$$
 \mathbb E G=q+10[C(2,2)-2C(1,2)]
 +10[C(3,3,3)-3C(1,3,3)-3C(2,2,3)+6C(1,2,3)].
$$
二元及三元矩形概率均从相关系数 0 的独立值 $h^m\prod i_k$ 出发，把所有相关系数同时变为 $t$，由 0 积分至 $\rho$。按 Plackett 公式，导数为所有无序对 $(i,j)$ 的二元边界密度之和，每项在三元情形还须乘以剩余坐标的条件尾概率。若对应阈值为 $a,b$，密度为
$$
 \frac{\exp[-(a^2+b^2-2tab)/(2(1-t^2))]}{2\pi\sqrt{1-t^2}}.
$$
给定这两个坐标等于 $a,b$ 时，第三坐标的条件均值和方差分别为 $t(a+b)/(1+t)$ 与 $(1-t)(1+2t)/(1+t)$，均由二元相关矩阵求逆得到。程序以 python-flint 的 acb.integral 执行带误差界的积分，平方根使用积分器传入的解析性检查。整个实线段上各分母均正。

最后 $\mathbb E[3\binom n4]=15C(3,3,3,3)$。令 $\Sigma$ 为四元子矩阵，$s=1+3\rho$，$z=z_3>0$。有 $\det\Sigma=s(1-\rho)^3$，$\Sigma^{-1}\mathbf1=\mathbf1/s$。在正交区域写 $x=z\mathbf1+y$，其中 $y_i\ge0$。由正定性
$$
 \tfrac12 x^\top\Sigma^{-1}x=\frac{2z^2}s+\frac zs\sum y_i+\tfrac12 y^\top\Sigma^{-1}y
 \ge \frac{2z^2}s+\frac zs\sum y_i .
$$
在高斯密度中代入后分坐标积分即得
$$
 s_5(q)\ge \mathbb E G-
 \frac{15(s/z)^4\exp(-2z^2/s)}{(2\pi)^2\sqrt{s(1-\rho)^3}} .
$$
[日志](verify.txt)中的球区间包围此式右端。所用版本为 python-flint 0.9.0，精度 112 比特。复算时在本目录运行并保留断言。

~~~powershell
$env:PYTHONPATH = "../../.deps"
py -3.11 -B verify.py
~~~
