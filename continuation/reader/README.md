# v1.5.0 研究续稿的维护入口

[续接位置和未决问题](../PROGRESS.zh-CN.md) · [中文导读](../README.zh-CN.md) · [交叉核验](../audit.md)

阅读现成的 index.html 或 PDF 不需要安装依赖。重建时在独立副本中进行，保留原有稿件和记录。

## 数学复算

在上级目录用 Python 3.12 安装 requirements.txt，运行 python -B reproduce.py --all --logs new-results。输出目录需为新路径。用 logs 下同名记录复核各段常数，注意每一列的缩放单位。终端汇总应显示 56 次通过。不要关闭 Python 断言。

可选找表另需 SciPy。本次使用 1.17.0。运行 python -B price_search.py another.json，提供一个未使用的文件名。程序先找候选，再做整数和连续角度核验。优化器可能找到不同但可行的表。该项主核验读取 aligned.json，不要求重现同一份优化器输出。另一个表 near.json 由 clusters.py 直接读取，逐项核对 7 × 8⁷ 条带标签不等式。compression.json 另给十种分组和两类方向的整数表，compression.py 再核验 10 × 8⁷ 条不等式。三张表和其余核验均不要求安装 SciPy。

[七维六真零](../sixtrue.md)的连续复算需另编译 C++20 内核，见[总复算说明](../../REPRODUCING.md)。默认的 56 次运行包含生成八份核验输入的步骤。通过 --exe 指定内核时，第 56 项改为从头复算并逐字节对照 852 行结果。

## 离线页面与 PDF

本次使用 Node.js 24、KaTeX、markdown-it 和 Playwright。在本目录运行 npm ci。可用环境变量 BH_BROWSER 指定本机 Chromium 系浏览器可执行文件，也可使用 Playwright 已安装的 Chromium。BH_WORK 可指定已存在的临时输出目录来保存截图及分页报告。

~~~sh
npm run build
npm test
npm run print
~~~

build.cjs 从上级目录读取 51 章 Markdown、核验源码、证书和各章记录，生成上级目录的 index.html。check.cjs 测桌面和窄屏，检查公式、导航、七维分组与增长率图。print.cjs 读取该页面，使用 print-front.html 和 print.css 排版并生成上级目录中的中文 PDF。字体和浏览器会影响分页。此次使用思源宋体系列和微软雅黑，成稿共 232 页。重建后还需核查中文、长公式、链接和表格。

## 七维相关矩阵筛查器

[打开筛查器](../index.html#matrixScreen)。只输入四至六个真零的潜在高斯相关子矩阵，一行对应一个真零，可以使用空格或逗号分列。逐项小数最多九位，舍入可能改变半正定性或端点判定。计算在本页完成，不保存输入。通过必要条件后仍需研究备择和 FDR。

[screen.js](screen.js) 将十进制数乘 $10^9$，用 BigInt 精确运算。正主元用主元乘 Schur 补递归，零主元要求相应行全为零。正相关部分取对角线为零的非负对称矩阵 $P$，通过 $cI-P$ 半正定检查谱范数至多为 $c$。另查开区间、等价类、组内最小值、平均值和每一种无序二分。只报告已证明的充分排除条件。

单独执行 node screen-check.cjs 可复查 16,137 个半正定判断与全部主子式法相符，并测试端点、奇异情形和无效输入。npm test 同时执行这些检查与两种视口的界面检查。若调整阈值，需同步复核正文、日志和端点测试。

六个真零时，相关系数最大值记为 $r$。若 $r>0$ 且 $a=2r^2-1>0$，由二倍角公式，$r\le\cos(3\pi/16)$ 等价于 $h=1-2a^2\ge0$ 且 $2h^2\ge1$。其余情形直接落在范围内。程序用整数逐项比较，并在 0.831469612 和 0.831469613 两侧设回归测试。
