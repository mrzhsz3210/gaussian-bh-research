# 四维单侧命题的二次原创性核查

**核查日期为 2026 年 12 月 13 日。** [首轮记录](../literature.md)截至 12 月 12 日。此次重查原文的版本、引用和方法相近的论文。所查公开记录中，未找到在 [Lyu、Wang 原模型](https://arxiv.org/abs/2611.19589v1) 下已证明或否证全部 $0<q<1$ 上 $f_4(q)=s_4(q)$ 的工作。这个结论仅反映检索所及，不能确立发表优先权。

## 直接后续工作

arXiv 摘要页仍指向 v1。[OpenAlex 引用查询](https://api.openalex.org/works?filter=cites:W7234751898,to_publication_date:2026-12-13&select=publication_date,doi,title) 仍返回两条。下列范围沿用首轮对相关正文的核对。

* [Shang、Guo，2611.32898](https://arxiv.org/abs/2611.32898v1) 在相关性按指标距离衰减时给出维度一致上界。该文 §3、§4.2 已使用 Plackett 公式。
* [Wei，2611.40273](https://arxiv.org/abs/2611.40273v1) 定理 S2.2 允许备择任意依赖真零。固定三真一假时相应上确界渐近于 $9q/8$。本题要求备择是自身潜变量的非降函数，不能套用宽模型的取等例。

[DataCite 原始 DOI 记录](https://api.datacite.org/dois/10.48550/arxiv.2611.19589) 当时显示 citationCount 为 0，[按关联 DOI 反查](https://api.datacite.org/dois?query=relatedIdentifiers.relatedIdentifier%3A%2210.48550%2FarXiv.2611.19589%22) 也返回 0。OpenAlex 中确有上述两条引用，足见只查 DOI 关系会漏检。

## 题词与方法核查

OpenAlex 检索期设为 2026-11-14 至 2026-12-13。以下各行使用引号组合，数量是检索返回条数。

| 检索词 | 条数 |
|---|---:|
| “Benjamini-Hochberg” “Gaussian dependence” | 10 |
| “least favorable” “Gaussian” “global null” | 3 |
| “mixed-null” “Gaussian” “Simes” | 2 |

另查 DataCite 2026 年出版记录。组合 “global null” AND “Gaussian” AND “Benjamini” 命中原文和 Wei。标题含 Benjamini 与 Gaussian 的查询返回 9 条，含版本重复及双侧主题。OpenAlex 还按 Plackett、Hüsler、certificate 与 Gaussian、Simes 等组合检索，宽查询只筛看相关性排序靠前的题录。

最接近的计算证明是 [Zhang，2611.02513](https://arxiv.org/abs/2611.02513v1)，其定理 3.1、推论 3.2 及附录 B 讨论三维**双侧全零** Simes 在 $1/20$ 附近的有效性，使用协方差分区、有限证书和水平延拓。高斯比较与极值尺度已有 [Plackett](https://doi.org/10.1093/biomet/41.3-4.351)、[Price 公式的一般形式](https://doi.org/10.1007/s10959-020-01017-w)、[Hüsler–Reiss](https://doi.org/10.1016/0167-7152%2889%2990106-5) 等基础。以上工具、区间算术和计算机辅助证明框架本身不宜宣称原创。

## 贡献边界

建议把待同行复核的贡献限定为四维单侧两种上确界在全水平上的比较，以及使各段界闭合的具体论证。包括[单触发及双触发的损失估计](theory/pair_proof.md)、[连续水平插值](theory/range_proof.md)、[无界尾段的缩放表](tail/scaled.md)、[中段水平耦合](mid/coupling.md)与[三元概率分箱外推](mid/sweep_math.md)、[高水平的离散证书](../high.md)。原文的单、双真零约化和逐点最优上界应明确归于原作者。此次未遍查付费数据库、未索引稿件和私人通信，也未对全部检索命中逐篇阅读全文。
