# 测试与验证结果

本文档汇总 `singleron-tgs-single-cell` 相关已执行测试的定量结果。状态均为 **`ANALYZED_EXPLORATORY`**——仅表示流水线可跑通及探索性比例，**不得**写成准确率、召回率或同分子验证率。

原始 JSON 见 `validation/` 目录。

---

## 测试一览

| 测试 ID | 样本 | 区域 / 输入 | 日期 | 摘要 JSON |
|---------|------|-------------|------|-----------|
| testis-200-adapter | C57 m1 testis | 前 200 条 TGS FASTQ | 2026-09-04 | `validation/testis_first200_adapter_2026-09-04.summary.json` |
| pilot-1mb | C57 m1 testis | chr1:3M–4M (1 Mb) | 2026-09-05 | `validation/pilot_chr1_1mb_2026-09-05.summary.json` |
| chr1-10mb | C57 m1 testis | chr1:3M–13M (10 Mb) | 2026-09-06 | `validation/chr1_10mb_2026-09-06.summary.json` |
| chr1-10mb-tier-umi | 同上（口径重整理） | tier2-1/2-2 + 全基因组合并 + UMI | 2026-09-07 | `validation/chr1_10mb_2026-09-06_tier_rescue_umi.summary.json` |
| layered-cb | 同上窗口 | 分层 CB high/unique/struct + struct 探索 | 2026-09-15 | `validation/layered_cb_2026-09-15.summary.json` |

化学：**GEXSCOPE-V1**；参考基因组：**mm39 / GRCm39**。

---

## 1. testis 200 — 端接头比例

详见 [ADAPTER_LINKER_QC.md](ADAPTER_LINKER_QC.md)。

| 口径 | 比例 |
|------|------|
| 双方向 5′ 窗口 identity ≥ 0.80 | **60.5%** (121/200) |
| 仅 raw 5′ identity ≥ 0.80 | 45.0% (90/200) |
| ISPCR 核心 23 bp，双方向 ≥ 0.80 | 68.0% (136/200) |

---

## 2. Pilot 1 Mb（chr1:3000001–4000000）

**TGS reads：68**（旧 tier2 救援路径，joint realign 之前）

### 2.1 抽取

| 项 | 值 |
|----|-----|
| NGS alignments | 2,059 |
| TGS reads | 68 |

### 2.2 Stage1 与结构

| 项 | 条数 | 比例 |
|----|------|------|
| structure_pass | 39 | 57.4% |
| 无 linker | 27 | 39.7% |
| Tier1 | 28 | — |
| Tier1 unique_best | 29 | — |
| Tier2 | 9 | — |

### 2.3 嵌合体 / 全长 QC（chimera_prefix_bp=50）

| 类别 | 条数 | 比例 |
|------|------|------|
| 嵌合体 | 27 | 39.7% |
| 全长 | 12 | 17.6% |
| 无 linker | 27 | 39.7% |

### 2.4 Barcode 与下游

| 项 | 值 |
|----|-----|
| CR/CY | 41 |
| CB（tier1 unique） | 28 |
| Tier2 救回 | **0** / 9 |
| Trim 后比对 | 39 reads → 41 alignments |
| UMI 有 CB 聚类 | 28 |
| tagged BAM 写 CB | 30 alignments |

**结论**：pilot 验证端到端可跑通；tier2 在该区域未救回。

---

## 3. chr1 10 Mb（chr1:3000001–13000000）— 权威主测试

**TGS reads：11,036**；tier2 realign + joint 救援 + UMI 诊断。

### 3.0 Tier 命名（2026-09-07 重整理）

| 名称 | 定义 |
|------|------|
| **tier1** | 3/3 段 barcode |
| **tier2** | **2/3** 段 barcode（总数 2,591） |
| **tier2-1** | tier2 被 **filtered** whitelist + 同 NGS record 联合门控救回 |
| **tier2-2** | tier2 被 **raw** whitelist + 同门控救回（历史脚本名 `tier3_raw_*`，**不是** 1/3） |
| **tier2-未拯救** | tier2 仍无 CB |
| **tier3** | stage1 **1/3** 段 barcode（本 run 未做专用救援） |

机器可读合并摘要：`validation/chr1_10mb_2026-09-06_tier_rescue_umi.summary.json`。

### 3.1 抽取（Step 0）

| 项 | 值 |
|----|-----|
| NGS alignments | 508,516 |
| TGS alignments | 11,036 |
| FASTQ 子集 | 11,036 / 11,036（0 missing） |
| 耗时 | 17.1 s |

### 3.2 Stage1（Step 1a）

| 项 | 条数 | 占全部 |
|----|------|--------|
| 总 reads | 11,036 | 100% |
| 无 linker pair | 3,617 | **32.8%** |
| structure_pass | 7,296 | **66.1%** |
| Tier1 (3/3) | 4,620 | 41.9% |
| Tier1 unique_best | 4,945 | 44.8% |
| **Tier2 (2/3)** | **2,591** | **23.5%** |
| **Tier3 (1/3)** | **83** | **0.8%** |
| polyT 失败 | 122 | 1.1% |
| 方向/结构歧义 | 1 | <0.1% |

filtered whitelist cells：18,173；stage1 耗时：~26 min。

### 3.3 嵌合体 / 全长 / 无 linker（Step 1b）

| 类别 | 条数 | 占全部 | 说明 |
|------|------|--------|------|
| 无 linker | 3,617 | **32.8%** | 与 stage1 `no_linker_pair` 一致 |
| 嵌合体 | 5,331 | **48.3%** | cassette_start > 50 bp |
| 全长 | 1,965 | **17.8%** | |
| linker 结构未通过 | 122 | 1.1% | |
| 方向歧义 | 1 | <0.1% | |

嵌合体占 structure_pass 比例：**73.1%** (5,331/7,296)。

### 3.4 Tier2 重比对（Step 2a）

| 项 | 值 |
|----|-----|
| tier2 reads | 2,591 |
| trim 成功 | 2,589 |
| minimap2 mapped | 2,548 (98.3%) |
| unmapped | 41 |
| span 中位数 | 3,888 bp |
| 耗时 | 133 s |

### 3.5 Tier2 救援汇总（含全基因组 NGS 补救）

联合门控（各路径相同）：containment>0.60，已知 CB 段 ED≤2，UMI ED≤3，margin>0.05。

#### 3.5.1 分路径计数

| 分层 | 窗口 NGS BAM（chr1 3–13 Mb 子集） | 全基因组 BAM 补救（A 类空 span） | **合并** |
|------|----------------------------------|----------------------------------|----------|
| **tier2-1**（filtered） | 152 | +40 | **192** |
| **tier2-2**（raw） | 204（203 raw-only + 1 filtered） | +33 raw-only | **237** |
| **已救回合计** | **356** (13.7%) | +73 | **429** (16.6%) |
| **tier2-未拯救** | 2,235 | −73 | **2,162** (83.4%) |

- 窗口路径：Step 2b `rescued_joint` + Step 2c `rescued_raw_joint`（历史名 tier3_raw）。
- 全基因组补救：A 类 1,021 条在子集 BAM 中 span 为空；用完整 CeleScope BAM 按 realign span 重查后，**71/73 条 primary 在其他染色体**，2 条在 chr1 但窗外。与窗口救回 **0 重叠**。
- **流水线正式写入** `barcode_tags.realign.tsv` 的仍是窗口合计 **356**（with_cb=4,965）；429 为整理后的探索性合并口径。

#### 3.5.2 窗口路径未救回原因（2,235）

| 类别 | n |
|------|--:|
| A_span_empty_no_ngs（子集 BAM 空；多为 off-chrom realign） | 1,021 |
| B_wrong_cells_only | 667 |
| has_candidate_ngs 仍 joint 失败 | 504 |
| no_valid_span | 43 |

合并全基因组补救后，A 类剩余 **948**（已扣掉 73 条 joint_pass）。

#### 3.5.3 A 类全基因组重查细目（n=1,021）

| 状态 | n | 占 A |
|------|--:|-----:|
| span 内任意 NGS | 1,018 | 99.7% |
| 已知 barcode 段匹配 | 561 | 54.9% |
| barcode + UMI≤3 | 124 | 12.1% |
| joint_pass filtered | 40 | 3.9% |
| joint_pass raw（含上） | 73 | 7.1% |
| barcode_ok_umi_fail | 437 | — |
| ngs_present_no_barcode_match | 457 | — |

权威：`..._tier3_A_empty_full_ngs.summary.json`（文件名历史遗留；对象是 **tier2** A 类）。

### 3.6 Tier3（1/3 段 barcode）

| 项 | 值 |
|----|-----|
| stage1 tier3 | **83** |
| 本 run 专用救援 | **0** |

不得把 Step 2c raw 救援计入 tier3。

### 3.7 合并 barcode（Step 2d，流水线正式表）

| 来源 | 报告分层 | 条数 |
|------|----------|------|
| tier1_unique | tier1 | 4,609 |
| rescued_joint | tier2-1 | 152 |
| rescued_raw_joint | tier2-2 | 204 |
| **with_cb 合计** | | **4,965** (45.0%) |
| with_cr_cy | | 7,419 |
| tier2 未写入 CB | tier2-未拯救（窗口口径） | 2,235 |
| tier1_ambiguous | | 11 |

若把全基因组 A 类 73 条并入探索口径：with_cb ≈ **5,038**（未写入正式 tags 表）。

### 3.8 Trim + minimap2（Step 3）

| 项 | 值 |
|----|-----|
| trim 输入 | 11,036 |
| 跳过非 structure_pass | 3,740 |
| trim 成功 | 7,290 |
| 过短 | 6 |

### 3.9 UMI 聚类（Step 4a）

| 项 | 值 |
|----|-----|
| 参与聚类 reads（有比对） | 7,419 |
| 有 CB | 4,965 |
| 有 UB | 7,419 |
| 原始 unique UMI | 7,398 |
| 校正后 unique UMI | 7,391 |
| singleton / 无 CB | 2,454 |

### 3.10 BAM 打标（Step 4b）

| 标签 | alignments 写入数 |
|------|-------------------|
| 总 alignments | 9,850 |
| CR / CY / UR / UY / UB | 9,850 |
| **CB** | **6,636** |

最终 BAM：`chr1_3000001_13000000_tgs.tagged.sorted.bam`

### 3.11 UMI 瓶颈与边界诊断（2026-09-06）

**问题**：A 类全基因组重查中，barcode 段常能匹配，但 UMI ED≤3 大量失败（`barcode_ok_umi_fail`=437）。是否因 CB3/spacer/UMI/polyT **固定切片偏移**？

**方法**（`diagnose_tgs_umi_boundary.py`）：对 437 条在 `b_end+9` 名义 UMI 及偏移 −5..+5、局部 ±8 窗口重切 12-mer；与 barcode 匹配 NGS 的 UR 集比较**未截断**编辑距离；另测 RC(UMI)。

| 指标 | 结果 |
|------|------|
| 有 barcode 匹配 UR | 426/437 |
| stage1 `umi` ≡ `b_end+9..+21` | **437/437** |
| 名义 UMI 平均 ED | **7.12**（主峰 6–9；≤3 仅 2） |
| 最佳偏移后 ≤3 | **36/426（8.5%）**，无单一优势偏移 |
| 局部 ±8 ≤3 | 37/426（8.7%） |
| RC(UMI) ≤3 | 2/426 |
| 未救回单 UR 样本（n=80）平均 Hamming | **9.1/12**，逐位一致率 **0.245**（≈随机） |

**结论（本子集）**：

1. **系统 UMI 窗口偏移不是主因**；不宜改全局切割表。
2. 切出的 12-mer 与 barcode 匹配 NGS 的 UR **本身不像同一分子**（更像弱 barcode 候选 / 同 cell 不同 UMI）。
3. 仅因多窗口选最优而 ED 降 ≥2 的现象不能支持默认放宽到 UMI≤4。
4. 先前 `lev(..., cutoff=3)` 返回 4 表示 **ED≥4（截断）**，不是“刚好 ED=4”。

权威：`..._tier3_A_umi_boundary.summary.json`。

---

## 4. 关键比例对照

| 指标 | Pilot 1 Mb | chr1 10 Mb |
|------|------------|------------|
| 无 linker | 39.7% | **32.8%** |
| 嵌合体 | 39.7% | **48.3%** |
| 全长 | 17.6% | **17.8%** |
| structure_pass | 57.4% | **66.1%** |
| 最终 with_cb（流水线正式） | 41% (28/68) | **45.0%** (4,965/11,036) |
| tier2 救回率（窗口） | 0% | **13.7%** (356/2,591) |
| tier2 救回率（窗口+全基因组 A 类合并） | — | **16.6%** (429/2,591) |

---

## 5. tier2 失败分析摘要（10 Mb）

窗口路径主因 **`no_passing_joint_record`**：

- A 类假“空 span”：trim+minimap2 后大量 primary **不在 chr1 3–13 Mb**；换全基因组 BAM 后空区间几乎消失，并可额外救回 73 条（已并入 §3.5 合并口径）。
- B 类：span 内有 NGS，但非候选 cell。
- 有候选 NGS 时，联合失败常卡在 **UMI**（见 §3.11），而非简单边界偏移。

详见 `validation/chr1_10mb_2026-09-06_tier_rescue_umi.summary.json`、项目 `agent.md`。

---

## 6. 如何复现

```bash
singleron-tgs-single-cell run \
  --config configs/example.mia_c57_testis.json \
  --output-dir /path/to/output \
  --chrom chr1 \
  --region chr1:3000001-13000000 \
  --threads 8
```

运行后对比：

- 逐步原始统计：`validation/chr1_10mb_2026-09-06.summary.json`
- **重整理后的 tier / UMI 合并口径**：`validation/chr1_10mb_2026-09-06_tier_rescue_umi.summary.json`

---

## 7. 变更记录

| 日期 | 变更 |
|------|------|
| 2026-09-05 | 初始四步流水线；pilot 1 Mb |
| 2026-09-06 | tier2 realign span；joint rescue；raw 救援；10 Mb 完整跑通 |
| 2026-09-06 | 打包为 singleron-tgs-single-cell；本文档与 validation JSON 入库 |
| 2026-09-07 | **重命名口径**：tier2-1 / tier2-2 / tier2-未拯救；真 tier3=1/3；合并全基因组 A 类救援；写入 UMI 边界诊断 |
| 2026-09-15 | 分层 CB（high/unique/struct）模块与文档；CB_struct 探索：拧 margin/cont 无效，`umi_prefer` ~48% 仍仅探索 |
