# 高斯 Simes 检验与 BH 错误发现率研究

**项目共同参与者**  
Zhehan Tan · Di Wu · Xizhi Yang · Jialuo Zhang

[English](README.md) · [贡献与 AI 使用说明](CONTRIBUTORS.md) · [复算方法](REPRODUCING.md) · [时间戳核验](record/README.md)

**2026 年 12 月 24 日 · 高斯 BH 研究续稿 v1.5.0**

本项目公开研究稿、计算证书、验证代码与部分 Lean 引理，供他人核查。生成式 AI 深度参与了推导、反例构造、写作、编程和核验。各项结论仍待独立专业审查，论文署名另行确认。公开时间只记录本版内容何时可查，不能据此认定学术首创。

[新版中文合订本，232 页](https://github.com/mrzhsz3210/gaussian-bh-research/releases/download/v1.5.0/Gaussian-BH-Continuation-zh-CN-v1.5.0.pdf) · [离线阅读页](https://github.com/mrzhsz3210/gaussian-bh-research/releases/download/v1.5.0/Gaussian-BH-Reader-zh-CN-v1.5.0.html) · [上版中文技术稿](https://github.com/mrzhsz3210/gaussian-bh-research/releases/download/v1.4.0/Gaussian-BH-Technical-Note-zh-CN-v1.4.0.pdf) · [四维英文短文](certificates/dawn/tight/FourTests.pdf) · [上版英文合订本](https://github.com/mrzhsz3210/gaussian-bh-research/releases/download/v1.4.0/Gaussian-BH-Papers-v1.4.0.pdf) · [完整离线包](https://github.com/mrzhsz3210/gaussian-bh-research/releases/download/v1.5.0/Gaussian-BH-Research-v1.5.0.zip)

## 在 5% 处，首次严格分离的维数只剩 7 或 8

[本版进展与未决问题](continuation/PROGRESS.zh-CN.md) · [中文证明导读](continuation/README.zh-CN.md) · [复算方法](continuation/reader/README.md)

按本版证明稿，8 至 84 项检验在 $0<q\le5\%$ 均有严格分离。以 84 项、5% 为例，所有全零配置的 FDR 至多为 7.242228%，已有混合例子达到至少 7.258064%。附加正定、真零严格正相关及逐点受限的解析备择时，结论覆盖到 73 项。

七项检验在 5% 处仍未解决。若六个真零的两两相关都不超过 $\cos(3\pi/16)$，[任意单调备择方向的混合上界](continuation/sixtrue.md)低于 5.0139264%，已经小于[全零例子](continuation/audit.md)的 5.01439490% 下界。

## 六项检验的 5%

**混合情形可以超过 5%，全零情形还可以更高。** 设同时检验六个项目。每次选出一些项目，算出其中其实无效的比例。一个也没选中就记零。重复许多次，这个比例的平均值就是错误发现率，简称 FDR。

|名义水平设为 5%|本版能给出的数值|
|---|---|
|有些项目有效，取一种具体安排|[两对重复的例子](certificates/dawn/n4/lower.md)约 5.00067493%|
|给六个坐标分别加微量独立噪声，备择改成平滑函数|[正定例子](certificates/smooth.md)仍高于 5.000147%|
|有些项目有效，所有合法安排一起取最坏值|[不超过 5.005%](certificates/six.md)|
|所有项目都无效，只选一种相关关系|[超过 5.014534687%](certificates/dawn/audit/hermite.md)|

最后一行已经高过整个混合情形的上界。这就足以说明在这个水平，全局零假设最不利。两边的精确最坏值还没有求出。两边允许各自挑选最不利的相关关系。

## 四到七维的进展

这里的维数就是同时做几项检验。单侧模型允许任意半正定的高斯相关矩阵。每个备择只能使用自己那一项的高斯变量，输出函数可以是任意非降的 Borel 函数。

|检验数|目前证明稿覆盖的范围|
|---:|---|
|4|[全部水平](research/round2/README.md)。名义水平不超过 10% 时，混合最坏值恰为 $15q/16$，代入 5% 得 **4.6875%**。|
|5|[全部水平](certificates/night/five.md)。低于 $5/6$ 时全零严格更差，从 $5/6$ 起混合可以并列。|
|6|[4.9879% 至 5.0134%](certificates/wider.md)严格成立。[62.35% 起](certificates/dawn/high/proof.md)成立。另有[显式小水平区间](continuation/sixlimit/endpoint.md)，覆盖 $0<q\le\exp\{-\exp(10^{191})\}$。一般情形的全水平问题仍有空白。|
|7|[不超过 0.000127% 的正水平](continuation/seven-tiny.md)已有反例，[68% 起](certificates/night/finite6/top/proof.md)成立。5% 仍待解决。|
|8 及以上|在一般单调备择模型下，[共同反例区间](continuation/bridge.md)为 $0<q\le0.2\%$，附加上述限制时覆盖到 0.18%。|

如果名义水平可以自由选，按现有证明稿，出现反例的最小维数是 6 或 7。上一版的[六维两对完全同步情形](pairs/README.zh-CN.md)覆盖所有名义水平，适用范围限于特定结构。

## v1.4.0 的检查记录

- 四维原稿附带的 Lean 表格日志止于 304 行。[前次从头核对全部 664 行](certificates/logs/tables.txt)，对 415,000 个带编号状态进行有限验证。连续参数另有计算。前版的 [875 行证书](bounds/four-certificate.md)是另一条路线。
- 五维把各段证明连了起来。四个真零的中段覆盖 79 个区间，有单独的[插值误差说明](certificates/night/mid/theory.md)与[带编号复算](certificates/night/audit/middle.txt)。前次[另算了差距的上下界](certificates/five-gap.md)，在 5% 到 61.4% 的整个区间内，混合最坏值至少低 0.003 个百分点。[用滑块看五维并列](certificates/five-demo.html)。
- 六维沿用[原稿](certificates/dawn/n4/center.md)并[收紧六项计算目标](certificates/six.md)，把 5% 附近的统一比较区间由 4.9900% 至 5.0117% 扩大到 4.9879% 至 5.0134%。
- [双侧高斯均值平移](certificates/two-sided.md)另行讨论。三项检验到 10%、四项到 5% 有控制结果。203 项有超出 5% 的例子，首次出问题的维数仍在 5 到 203 之间。

## 阅读和复算

下载[本版离线包](https://github.com/mrzhsz3210/gaussian-bh-research/releases/download/v1.5.0/Gaussian-BH-Research-v1.5.0.zip)，完整解压后打开 **index.html**。先看[新版交互导读](continuation/index.html)，也可查看[前版导读](certificates/README.zh-CN.md)和[六维互动例子](certificates/six-demo.html)，再从[证明目录](certificates/library.html)搜索题目和文件名。离线阅读不需要安装数学软件。

[前版核验范围](certificates/dawn/audit/verification.md) · [运行记录](certificates/logs/replay.txt) · [旧版中文导读](bounds/README.zh-CN.md) · [勘误与扩展](advances/README.md) · [本版公开记录](https://github.com/mrzhsz3210/gaussian-bh-research/releases/tag/v1.5.0)

旧稿中的“尚未解决”保留当时的历史进度。核验程序通过不能代替外部同行评议，Lean 也只覆盖了指定命题。

## 首版七维两个例子为什么不同

[第一组](research/next/seven/repeated.md)把五项真零分为两对和一项，给出错误发现率为 $q-6q^2/49$ 的例子。[第二组](review/paper/notes.md)改变了相关关系和阶梯门槛。在 $q=10^{-7}$ 时，第二组具体例子的错误发现率除以 $q$ 约为 1.000187015，所用的全零上界除以 $q$ 为 1.0000021。将该规则代回 5%，得到约 4.60133%。这些例子适用的是允许阶梯备择的模型。

v1.1.0 七维续证采用另一组参数，端点数值和首版固定参数的数值须分开引用。现有材料未确定最小反例维数，未完成整篇概率定理的形式化验证。下载本版研究包，解压后打开 **index.html** 即可阅读公式、通俗演示和新增中英文证明。

基础问题来自 [Lyu 与 Wang 的预印本](https://arxiv.org/abs/2611.19589v1)，全维推导使用了 [Wei 的结果](https://arxiv.org/abs/2611.40273v1)。第三方论文只提供原文链接。
