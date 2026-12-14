# 本版复算与文件对应关系

原稿的总清单和较早一份清单均已逐项对过。[输入摘要](../../../record/dawn-input.json)保留原始压缩包与清单的哈希，原件未随公开版上传。[公开摘编清单](../../source-files.sha256)只覆盖从来稿选入的 1,094 个文件。[逐路径对照](../../origin.tsv)列出原始与公开哈希。根目录另有覆盖整个发布版本的[总清单](../../../SHA256SUMS.txt)。

在发行包根目录，保持 Python、C++ 的断言开启。下面的命令按任务分开，耗时差别很大。只有最后一组的形式化表核验和模块核验需要 Lean 4.36.0。

~~~sh
python -B verify_files.py
python -m pip install -r certificates/requirements.txt
python -B certificates/run.py quick fine
python -B certificates/run.py base records
python -B certificates/run.py four five-three five-four
python -B certificates/run.py six-three center sharpen control
python -B certificates/run.py high small extra
python -B certificates/run.py two shift
python -B certificates/run.py tables lean --lean lean
~~~

需要支持 C++17、OpenMP 和有符号溢出检查的 g++。本轮复算使用了 64 位 Windows。完整的依赖、组别和交付范围见[复算指南](../../audit.md)。历史文中的局部命令从 certificates 或对应子目录运行。

## 已检查的层次

四维表有 664 行。原稿随附的 Lean 批次日志到第 304 行。[本版日志](../../logs/tables.txt)从头复算至第 664 行，逐行命题由 Lean 内核检查。另有独立的 Python 带编号状态核验以及 C++ 连续包围检查。12 个模块的 88 条公理报告与表格的 664 行分开统计。

五维的带编号复核覆盖小水平的 2,449,440 个状态和中段的 60,054,048 项不等式。角度盒数包含细分前的父盒。六维四真零、五真零分别使用不同的分支与数值目标。[中心上界](../../six.md)和[扩大区间](../../wider.md)明确列出沿用的证明与新增核验。

[本版记录](../../logs/replay.txt)说明实际执行的计算。重跑同一份核验程序、另写程序和审查连续推导是三件不同的工作。概率模型、区间积分和整篇定理尚未获得端到端形式化证明，也未经过外部同行评审。
