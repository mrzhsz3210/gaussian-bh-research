# 单侧高斯 BH 检验复核包

2026 年 12 月 13 日 · AI 辅助讨论稿 · 待独立数学审查

> 本目录为第二组材料。复核四维主证明可直接使用公开的 [research/round2](../research/round2/README.md)。下文只在逐字节核对早期原始送检包时才需对应的历史 ZIP，公开版未收录第三方论文 PDF。

打开 [通俗互动说明](paper/BH-guide.html) 可以试算四个项目的误报比例。[中文技术稿](paper/BH-proof.pdf) 有 20 页，含完整公式、四维复算范围和新增结论。[七维反例英文短证](paper/seven-short.md) 可以脱离程序单独阅读。

本包记录对一份中文四维计算机辅助证明稿的核查，以及在同一模型下继续推导的结果。英文基础文献为 Chenxin Lyu 与 Ruodu Wang 的 [arXiv:2611.19589v1](https://arxiv.org/abs/2611.19589v1)。请分别核实原论文、收到的四维稿和本次复核各自的贡献。此包不表示作者署名、同行评议、投稿、发表或首创性确认。未打包原始压缩包、原文 PDF、编译器、第三方依赖或可执行程序。

> v1.1.0 的[技术稿源文第 31 节](paper/notes.md)补足式 (8) 从 $4h$ 到 $6h$ 的推导。此处 20 页 PDF 保留原始版本，最新结论和勘误见[补充导读](../advances/README.zh-CN.md)及新版发布页的中文合订本。

## 先看哪一页

|要核实的问题|技术稿|复查入口|
|---|---|---|
|原问题、符号和结论的边界|第 1 页|原文第 2、5、6 节|
|独立阅读七维反例|第 2、3 页|固定相关的纯解析证明|
|把七维失败区间扩大到整个 $0<q\le10^{-7}$|第 4、5 页|verify_seven.py 和 direct_seven.py|
|四维原稿实际验过什么|第 6 页|audit 文件夹和原始材料|
|三真零复制与秩一结果|第 7 页|verify_rank.py|
|任意相关，高水平时的上界|第 8、9 页|verify_high.py 与 second_high.py|
|至多 5% 且真零之间正相关受限|第 10 至 14 页|verify_gates.py、verify_envelope.py 和 verify_low.py|
|七维变动参数构造及统一差距|第 15 页|verify_margin.py 和英文短证|
|五、六维固定真零相关矩阵时的小水平结论|第 16 至 20 页|verify_blocks.py 检查有限枚举，渐近推导须逐行审读|

比较的是两个分别优化得到的上确界。全零上确界记为 $s_K(q)$，混合配置的 FDR 只超过 $q$ 还不足以成为反例。备择允许按检验水平选取单调阶梯函数，不能直接套到固定正态均值平移模型。

五、六维的附录定理允许固定的真零相关矩阵随意退化，也允许备择随水平改变。它没有为所有矩阵给出同一个有效的小水平起点。第 8 页和第 10 页是两套明确的充分条件。五、六维一般情形以及七维在 5% 时的一般结论仍未由本包解决。

## 本次新增验证

默认入口只运行本包新增的程序，不会加载原始压缩包里的代码。程序不需要访问网络。推荐 64 位 Python 3.12。以下 PowerShell 命令在解压后的 BH-review 目录下执行。安装软件包时需要能取得相应的发行包。

~~~powershell
py -3.12 -B check_files.py
py -3.12 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe -B run_checks.py --seven
.\.venv\Scripts\python.exe -B run_checks.py
~~~

七维单独检查只需要 python-flint，默认的 11 个程序还需要 NumPy。SciPy 用于可选的数值搜索与四维原稿复算。建议保留断言，不加 Python 的优化开关。已有解释器也可直接运行。校验文件清单排除清单本身，校验文件一致性无法证明数学正确性或文件来源。

- 七维入口依次运行三个检查。先对 729 个分箱用有理数直接执行 BH，并用 8,192 段单调积分作保守包围。然后用另一套实现对 576 个完整分箱做平面概率积分。最后核对关键常数和另一组参数的一个示例。
- $q=10^{-7}$ 时，应见混合值除以 $q$ 约为 1.0001870150385367，所有全零配置的该比值不超过 1.0000021。$q=0.05$ 时，同一固定相关构造按规则重设阶梯后，FDR 约为 0.04601325110336。
- 第 15 页用另一组参数。英文短证还计算了水平趋零时的差距下极限。该极限下界大于 0.0026，不能把这个数用作整个已证区间的统一下界。整个区间的统一相对差距下界为 0.00002。
- 默认完整检查末行应出现 “PASS 11 programs”。运行时间取决于机器。日志在 [checks.txt](logs/checks.txt) 中。加密小水平参数网格可单独运行下列命令，记录见 [low80.txt](logs/low80.txt)。
- 六维平手行中，把另一组真零置为 1 后保留了原来的两个备择。按这一口径，在独立点的重叠校正除以 $q^2$ 等于 $-14/135$。若另用只看单组数值的基准函数，则为 $-29/135$。程序核对了两者的差及门槛 5、6 的所有替换比较。第 20 页使用前一种。
- 计算证书不覆盖人工推导的每一步。完整审查仍需核对模型、误差界、积分不等式和第 16 至 20 页的极限论证。运行通过也不构成形式化定理证明。

~~~powershell
.\.venv\Scripts\python.exe -B run_checks.py --dense
~~~

## 单独复核收到的四维稿

以下步骤需要另外持有同一份 BH4-proof.zip。把示例路径换成实际位置。前两个命令只读压缩包并比较摘要、日志。第三个命令会将接受的原始压缩包释放到临时目录，执行其中的 Python 与 C++ 源码，要求 g++ 在 PATH 中并支持 C++17、OpenMP 和指定的浮点选项。只有在已核实并信任该来源时才运行第三条。程序在临时副本上操作，收尾时释放副本。

~~~powershell
$original = '.\BH4-proof.zip'
.\.venv\Scripts\python.exe -B audit\check_original.py $original
.\.venv\Scripts\python.exe -B audit\compare_logs.py $original
.\.venv\Scripts\python.exe -B audit\reproduce_original.py $original
~~~

核查的 ZIP 的 SHA-256 为 4d53b4b45930a1da64c6a3d7255931e2d09f58fc070a64ea07cc74180bf2f8b9。54 项中包括 53 项被清单覆盖的文件和清单自身。包内英文 PDF 与从 arXiv 获得的 v1 文件的 SHA-256 同为 47740f506aff12e8e8dfcfad591c62e313e6a0ecf7bf26218180787940f1e78b。

本次使用 Windows x64、Python 3.12.10、NumPy 2.4.2、SciPy 1.17.0、python-flint 0.9.0。GCC 16.2.0 运行原总验证器，重建核表并复核所有区间。日志见 [original.txt](logs/original.txt) 和 [search-tests.txt](logs/search-tests.txt)。原始材料的阅读顺序是 round2/README.md、round2/reproduce.md，再按证明中的链接进入各段。

- 主链通过。另对中段使用 MSVC 19.44 重算，除耗时字段外，835 行一致。命令为在临时副本 round2 目录先生成输入，再于 x64 开发者命令环境使用下列选项编译。用 /FIstring 解决源文件未显式引入标准头文件的问题。核对结果见 [compare-logs.txt](logs/compare-logs.txt)。
- 压力测试增大了误差留量，临时源中 6e-5 改为 8e-5、1e-12 改为 2e-12、1e-7 改为 2e-7。改用 O2 并关闭乘加收缩与树向量化。中段仍全过。不同机器可能有耗时和细分差别。
- 原程序的比较结果可能受编译器、库、断言状态和舍入方式影响。不要启用快速数学选项。重点复核原稿 round2/mid/verification.md 的数值预算、退化平面的象限拆分、区间两端的覆盖及程序中各个误差留量的方向。

~~~powershell
python -B make_inputs.py
cl /nologo /std:c++17 /EHsc /O2 /fp:strict /openmp /FIstring sweep.cpp /Fe:sweepMS.exe
.\sweepMS.exe
~~~

## 探索性程序与排版源

extension 下的 8 个 hi-*.json 共含 38 个可核查区间的整数权重。两个验证器各自读取这些证书，无需求解器。extension/search/make_high.py 用浮点线性规划寻找候选权重，在其自己的 search 目录另写 JSON。运行搜索不会替换已验的权重。不同的求解环境可能返回另一组权重，新权重需要重新验证。

extension/search/explore56.py 使用条件抽样、扰动方向、带扰动的 Sobol 点和单调门槛拟合。以 5 或 6 为命令行参数可分别重做实验。固定种子，考察 $10^{-7},0.05,0.3,0.5$，合计 4,180 个候选，留出样本另算。可设 OPENBLAS_NUM_THREADS=1 复现本次环境。日志 search5.txt 和 search6.txt 只用于提出猜想，不参与证明。

paper/notes.md 是中文排版源。用 ---PAGE--- 分页，分页后第一行是栏目，第二行是页标题。paper/report.cjs 和 report.css 用于重排。可在另一个副本中进入 paper，在已安装 Node.js、中文字体与可用 Chromium 的环境安装 katex@0.16.22、markdown-it@14.1.0 和 playwright，运行 node report.cjs。必要时将 BROWSER_EXE 指向浏览器可执行文件。输出为 technical.pdf，脚本会检查页数与溢出。字体不同可能需要微调样式。本次运行时的 Playwright 版本为 1.62.1。阅读现有 PDF 和互动说明无需安装这些工具。
