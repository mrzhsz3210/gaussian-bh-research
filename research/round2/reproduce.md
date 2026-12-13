# 证明复算与独立检查

证明的全部分支都可从源文件生成，不需要下载数据集、求解线性规划或设置随机种子。建议从[主定理](README.md)开始阅读。完整材料根目录内的中文网页为离线合订本，公式字体已内嵌。首轮阅读、重建和搜索记录在根目录，低水平和中间水平的证明与验证器在 round2 子目录。原论文的 33 页 PDF 为[在线原文](https://arxiv.org/pdf/2611.19589v1)，其 SHA-256 为

~~~text
47740f506aff12e8e8dfcfad591c62e313e6a0ecf7bf26218180787940f1e78b
~~~

## 1　完整复算

本次环境为 Windows x64、Python 3.11、NumPy 2.4.2、SciPy 1.17.0、python-flint 0.9.0、MinGW-w64 g++ 8.1.0，采用 IEEE 754 binary64 舍入至最近。新环境需要支持 OpenMP 的 g++ 和[列出的 Python 包](../requirements.txt)。在解压后的材料根目录，若包尚未安装，可先运行

~~~powershell
py -3.11 -m pip install -r requirements.txt
~~~

在已有环境直接运行

~~~powershell
py -3.11 -B round2/verify_all.py
~~~

[总验证器](verify_all.py)先在临时目录生成 Arb 核函数表和水平参数，编译并运行[中间段验证器](sweep.cpp)，再复核固定 $q=0.05$、无限尾段、高水平段和有限小水平段。最后必须得到 [PASS all intervals](passed.txt)。默认不修改交付记录，增加 --logs 时才会覆盖对应子程序的日志。本工作区已单独放置 python-flint，如在该机器的原材料根目录复算，可先把环境变量 PYTHONPATH 设为 .deps 的绝对路径。

| 验证范围 | 源程序 | 本轮输出 |
|---|---|---|
| $q=0.05$ 的独立入口 | [二元表](theory/certify_pair.py) | [3,790 个终止盒](theory/pair_result.txt) |
| $z\ge10$ | [缩放尾部](tail/certify_scaled.py) | [10 段，44,530 个终止盒](tail/scaled_result.txt) |
| $2.24\le z\le10$ | [连续插值](theory/certify_range.py) | [216 段，578,669 个终止盒](theory/range_result.txt) |
| $0.05\le q\le4/7$ | [Arb 常数](make_inputs.py)及[连续角度扫描](sweep.cpp) | [121 段，43,923,622 个受检盒](sweep.txt) |
| $4/7\le q\le2/3$ | [高水平证书](../certify_high.py) | [32 段，逐段比较](high_result.txt) |
| $2/3\le q<1$ | [复制构造](../high.md) | 解析证明，拒绝概率为 1 |

$z=-\Phi^{-1}(q/4)$。小水平的终止盒计入几何排除的不可行盒。中间水平的受检盒计入后来又细分的父盒，两者的统计含义不同。原始数值搜索、排名候选和随机样本均不作为定理证据。

## 2　单独检查中间段

在材料根目录下，使用 PowerShell 可运行以下命令。中间计算会在 round2 中生成两个二进制输入与一个可执行文件。

~~~powershell
Set-Location round2
py -3.11 -B make_inputs.py
g++ -std=c++17 -O3 -fopenmp -ffp-contract=off sweep.cpp -o sweep.exe
$env:OMP_NUM_THREADS = "9"
.\sweep.exe
py -3.11 -B mid/audit.py
~~~

程序首两项可选参数为水平段的起止编号，均包含在内。例如单独验证第 33 段可运行

~~~powershell
.\sweep.exe 33 33
~~~

第三、第四参数为最大角度盒分辨率、三元积分基础分辨率，默认各 1024。完整结论只使用全部 121 段。程序按行给出分辨率、行数、受检盒数、未解决盒数和用时。粗层暂时未解决的盒必须在细分后全部验证，终止行 OK 依次记录段号、左右水平、全零下界除以 $r$ 的保守读数、累计盒数和最深分辨率。发生未解决盒会输出 FAILED 并返回非零退出码。

附加检查做了两件事。

1. 在相同源文件上采用 g++ 的 -O2、-D_GLIBCXX_ASSERTIONS、-fno-tree-vectorize，保留 -fopenmp 和 -ffp-contract=off，重新计算所有水平。剔除用时后，[第二份日志](audit_build.txt)与第一份逐行相同。两次运行使用同一编译器。
2. [交叉检查脚本](mid/audit.py)用不同积分路径核对样本。其[运行记录](mid/audit_result.txt)通过 4,000 个累计量和 256 个评分检查，容差 $10^{-8}$。这项检查不代替[完整区间和舍入论证](mid/verification.md)。

## 3　便于审稿的核对顺序

先检查耦合证明中的两个损失区域是否互斥、实际水平与右端网格是否分开使用。再检查小水平二元表中逐点费用和条件密度界的符号，特别是 $m_{55}$ 的系数消去、无限末格和水平插值方向。中间段优先看平面退化的两个象限、从基点到整个闭盒的连续外推，以及对不交积分段共享的误差预算。高水平只需检查一次 220 个分箱三元组的有理数不等式，再核对覆盖 32 个水平段的两个相关方向。

本轮是带显式数值误差界的计算机辅助证明。仍需信任所列算术库、编译器和硬件实现，并依赖人工可审读的解析约化。完整的独立同行评审和形式化认证均未完成。
