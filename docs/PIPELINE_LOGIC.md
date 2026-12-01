# 流水线逐步实现逻辑

本文档描述 `singleron-tgs-single-cell` 端到端流程每一步的**目的**、**输入/输出**、**核心算法**与**默认参数**。对应 Python 模块位于 `src/singleron_tgs_single_cell/`。

---

## 总览

```
Step 0  extract_chr_reads          区域 NGS/TGS BAM + TGS FASTQ
        （--tier1-only：跳过 extract，直接 symlink config tgs.fastq）
Step 1  tgs_barcode_stage1          linker + barcode 结构解析
        → 立刻流式写出 unique_best 表：
          {prefix}.unique_best.tsv
          列：read_id, barcode, ref_barcode, raw_UMI, edit_distance
Step 1  tgs_full_length_qc          全长 / 嵌合体（--tier1-only 跳过）
Step 2a tier2_realign_spans         （--tier1-only 跳过）
Step 2b tier2_confidence_rescue     （--tier1-only 跳过）
Step 2c tier3_raw_joint_rescue      （--tier1-only 跳过）
Step 2d merge_barcode_correction    CB = unique_best only（平局不写 CB）
Step 3  trim_tgs_for_align          structure_pass → 默认 polya_sense（5′cDNA→3′polyA）
Step 3  align (minimap2)            polya/sense cDNA 剪接比对
Step 4  tgs_umi_cluster             directional UMI 聚类
Step 4  annotate_bam_tags           写入 CB/CR/CY/UR/UB/UY
```

**`--tier1-only` 口径**：不做 tier2/3 救援；正式 CB 仅 `tier1` ∧ `unique_best`；stage1 期间 ASAP 输出 unique_best 统计表。

旧严格 joint-only 模块 `tier2_joint_rescue.py` 仍保留，但 **默认流水线 Step 2b 为 confidence 分层**（见下）。

CLI 入口：`singleron-tgs-single-cell run`（见 `pipeline.py`）。

---

## Step 0：区域抽取 (`extract_chr_reads.py`)

### 目的

从全基因组 NGS/TGS BAM 中抽取指定染色体或子区域 primary mapped reads，并导出 TGS FASTQ 子集。

### 输入

- `--ngs-bam`、`--tgs-bam`
- `--chrom`（默认 chr1）
- `--region`（可选，如 `chr1:3000001-13000000`）
- `--tgs-fastq-mode bam`（默认，从 TGS BAM 导出 FASTQ，避免全量 FASTQ 扫描）

### 逻辑

1. `samtools view -F 2308` 过滤 unmapped / secondary / supplementary
2. 按 `region` 或 `chrom` 截取，建立 BAM 索引
3. 导出 read ID 列表
4. TGS FASTQ：默认 `samtools fastq` 从区域 BAM 直接导出

### 输出

- `{label}_ngs.bam`、`{label}_tgs.bam`
- `{label}_tgs.fq.gz`
- `extract.summary.json`

---

## Step 1a：Stage1 条码解析 (`tgs_barcode_stage1.py`)

当前linker门槛：单linker编辑距离≤3、单linker indel数≤3、A+B总编辑距离≤6。该变化只放宽linker结构识别，不改变barcode单段ED≤2和支持段总ED≤5的规则。

### 目的

在 TGS read 上定位 cassette linker，提取 CB1/CB2/CB3/UMI/polyT，并与 **filtered cell whitelist** 分段匹配，划分 tier1/tier2/tier3。

### 输入

- TGS FASTQ
- filtered `barcodes.tsv.gz`
- sample JSON config（linker 序列、chemistry 布局）

### 核心算法

1. **双方向 linker 搜索**（`full_read` 模式）
   - 对原始序列与反向互补分别运行
   - 对 4 组 linker pair，用 Smith–Waterman 定位完整 linker A、B
   - 锚点提取 CB1/CB2/CB3/spacer/UMI/polyT（**非固定绝对坐标**）

2. **结构评分与方向选择**
   - 按 polyT 支持、linker 编辑距离、间距等排序
   - 处理方向 tie → ambiguous

3. **Whitelist 分段匹配**（`match_cells`）
   - 第 i 段 CB 只与 whitelist 第 i 段比较
   - 单段 ED ≤ `max_segment_ed`（默认 2）
   - 支持段总编辑距离 ≤ `max_total_ed`（默认 5）
   - 支持段数 → tier1(3/3)、tier2(2/3)、tier3(1/3)
   - 唯一最优 tier1 → `unique_best`

### 输出

- `{label}_stage1.tsv.gz`（逐 read 结构字段 + tier + reason）
- `{label}_stage1.summary.json`

### 不做的事

- **不扫描 NGS reads**（纯 TGS 侧 stage1）
- **不使用 raw whitelist**（仅 filtered）

---

## Step 1b：全长 / 嵌合体 QC (`tgs_full_length_qc.py`)

### 目的

基于 stage1 字段 + 两端引物检测对 reads 分层，导出全长 FASTQ，统计嵌合体与无 linker 比例。

### 逻辑

见 [ADAPTER_LINKER_QC.md](ADAPTER_LINKER_QC.md) 第 3 节。

**CURRENT 定义**：

- **全长**：**两端引物都在**（**不**要求 `structure_pass` / linker / polyT；无方向时双取向搜引物）
- **嵌合体**：已定位 linker、缺一端/两端引物，且引物→linker 间隙 > `--chimera-prefix-bp`（默认 50）
- **not_both_primers**：`structure_pass`、缺引物、且间隙 ≤ 阈值

间隙仍写入 `primer_to_linker_gap`（有 cassette 坐标时）。

### 输出

- `{label}.structure_qc.tsv`
- `{label}.full_length.fq.gz`（仅 `full_length` 类）
- `{label}.structure_qc.summary.json`

---

## Step 2a：Tier2 重比对 (`tier2_realign_spans.py`)

### 目的

tier2 reads 的 upstream TGS BAM 坐标往往过宽；本步对 tier2 单独 **trim polyT+cDNA → minimap2 splice → primary span**，供 joint rescue 使用。

### 逻辑

1. 筛选 stage1 `tier == tier2` reads
2. 与 `trim_tgs_for_align` 相同规则截取 polyT+cDNA
3. `minimap2 -ax splice` 比对参考基因组
4. 导出每条 read 的 primary mapped `chrom:start-end`

### 输出

- `{label}_tier2_realign.spans.tsv`
- `{label}_tier2_realign.sorted.bam`
- `{label}_tier2_realign.summary.json`

---

## Step 2b：Tier2-1 Joint Rescue (`tier2_joint_rescue.py` + `tier_joint_rescue_core.py`)

### 目的

对 tier2（2/3 barcode）reads，用 **filtered whitelist** + **同一条 NGS record** 上的联合证据救回完整 cell barcode（CB）。报告中记为 **tier2-1**。

### 协议

`docs/protocols/tier2_rescue_bam_tags_no_linker_v2.md`（项目内）；本步**不验证 linker**，使用 BAM 标签 `CR`/`UR`/`CB`。

### 前置索引（`tier2_shared.py`）

1. 对 tier2 read IDs 构建 whitelist 分段倒排索引（ed≤2 邻居）
2. **单次扫描** 区域 NGS BAM，按 TGS read 的基因组 span 分箱，索引 `(qname, R2, CB, CR, UR)`

### 逐 read 联合门控（`joint_rescue_rows`）

对每条 tier2 TGS read：

1. 用两段**已知** CB 段在索引中找候选 cells（第三段为失败段）
2. 在 TGS realign span 对应 NGS records 中筛选，**同一 NGS record** 须同时满足：
   - R2 与 TGS cDNA 的 11-mer **containment > 0.60**
   - TGS 两段已知 CB 与 NGS `CR` 对应段各 **ED ≤ 2**
   - TGS UMI 与 NGS `UR` **ED ≤ 3**
3. 按 cell 聚合最佳 record，取 containment 最高者
4. 唯一最佳 cell，且 **margin > 0.05**（与次佳 cell containment 差）→ `rescued_joint`
5. 否则 → `no_passing_joint_record` 或 `ambiguous_multi_cell`

### 默认参数

| 参数 | 默认 |
|------|------|
| `kmer_size` | 11 |
| `min_containment` | 0.60 |
| `max_segment_ed` | 2 |
| `max_umi_ed` | 3 |
| `min_cell_margin` | 0.05 |

### 输出

- `{label}_tier2_joint_realign.tsv`
- `{label}_tier2_joint_realign.summary.json`

---

## Step 2c：Tier2-2 Raw Joint Rescue (`tier3_raw_joint_rescue.py`)

### 目的

对 **tier2-1 未解决** 的 **2/3 barcode** reads，将候选 cell 扩展到 **raw whitelist**（~884k），使用与 tier2-1 相同的联合门控。raw命中默认只写入`raw_candidate_cell/raw_candidate_status`，不进入正式`CB`；仅显式`--promote-raw-rescue`用于旧行为兼容。

### 命名（2026-09-07 澄清）

| 报告名 | 含义 | 脚本/状态字段（历史名） |
|--------|------|-------------------------|
| **tier2** | stage1 2/3 段 barcode | `tier == tier2` |
| **tier2-1** | filtered whitelist joint 救回 | `rescued_joint` |
| **tier2-2** | raw whitelist joint 救回 | `rescued_raw_joint`（文件名仍含 `tier3_raw`） |
| **tier2-未拯救** | 仍未分配 CB | — |
| **tier3** | stage1 **1/3** 段 barcode | `tier == tier3`（本步**不处理**） |

历史脚本名 `tier3_raw_*` **不是** 1/3 段救援；汇报时一律用上表，避免与真 tier3 混淆。

### 与 tier2-1 的差异

- 候选 cell 来自 raw barcode 表
- 仅处理 tier2-1 未 `rescued_joint` 的 reads
- 救回的 raw-only cell（不在 filtered 中）须**单独报告**（`ANALYZED_EXPLORATORY`）

### 输出

- `{label}_tier3_raw_joint.tsv`（历史文件名；语义 = tier2-2）
- `{label}_tier3_raw_joint.summary.json`

CLI：`--no-tier3-raw` 可跳过（跳过的是 tier2-2 raw 路径）。

---

## Step 2d：合并条码表 (`merge_barcode_correction.py`)

### 目的

合并 stage1 与 rescue 结果，输出统一 barcode 校正表。

### 逻辑

| 来源 | 报告分层 | CB 赋值 |
|------|-----------|---------|
| tier1 `unique_best` | tier1 | stage1 `best_cell` |
| filtered joint `rescued_joint` | **tier2-1** | rescue `assigned_cell` |
| raw joint `rescued_raw_joint` | **tier2-2**（历史文件名 tier3_raw） | rescue `assigned_cell` |
| stage1 `tier3`（1/3） | **tier3** | 本流水线未救援 → CB 为空 |
| 其他 tier2 | **tier2-未拯救** | CB 为空 |

对所有有 cb1/cb2/cb3 的 reads：

- **CR** = `cb1_cb2_cb3`（原始 TGS 观测）
- **CY** = 三段 8 bp Phred（按 linker 锚点切片；RC 方向反转 quality）

### 输出

- `{label}_barcode_tags.realign.tsv`
- `{label}_barcode_tags.realign.summary.json`

---

## Step 3a：Trim (`trim_tgs_for_align.py`)

### 目的

为全量 minimap2 准备比对用 cDNA。默认 **`polya_sense`**：先截 polyT+cDNA，再 RC 成 **5′cDNA→3′polyA**（与 pychopper 一致）；`polyt_5prime` 保留旧 5′polyT 方向。

### 逻辑

- 仅 `structure_pass`
- 方向归一化后从 `b_end + CB3 + spacer(1) + UMI`（polyT 起点）截取
- 在工作链 3′ 搜索并切除 ISPCR（及引物后 junk）
- 按 `trim.cdna_orientation`（默认 `polya_sense`）决定是否 RC
- 最短 50 bp

### 输出

- `{label}_tgs.trimmed.fq.gz`
- `{label}_trim.tsv`、`{label}_trim.summary.json`

---

## Step 3b：Minimap2 (`align.py`)

### 目的

剪接 aware 基因组比对。

### 逻辑

```bash
minimap2 -ax splice -t {threads} {ref} {trimmed.fq} \
  | samtools view -h -F 2304 \   # primary only (drop secondary+supplementary)
  | samtools sort ...
samtools index
```

### 输出

- `{label}_tgs.trimmed.sorted.bam`
- `minimap2.log`、`*.flagstat.txt`

---

## Step 4a：UMI 聚类 (`tgs_umi_cluster.py`)

### 目的

按 **CB + GTF gene_id** 分组，对 UMI 做 directional 聚类（wf-single-cell 风格），输出 UB（校正后 UMI）。

### 逻辑

1. 合并 stage1 UMI、barcode_tags CB和TGS primary alignment
2. 计算每条TGS alignment与GTF外显子的重叠碱基数；唯一最高的gene_id作为基因归属
3. 无外显子重叠或多个基因并列的read不参与跨read UMI聚类，UB保留为UR
4. 仅对同时具有CB和唯一gene_id的reads按`CB+gene_id`分组
5. 同组UMI：ED ≤ 2且满足directional邻接（高频UMI吸收低频）；root按计数降序、UMI字典序稳定遍历，结果不依赖read输入顺序
6. 连通分量 → UB

### 默认参数

- `umi_threshold` = 2

### 输出

- `{label}_all_tags.tsv`（CR/CY/CB/UR/UY/UB及gene assignment审计字段）
- `{label}_umi_cluster.summary.json`

---

## Step 4b：BAM 打标 (`annotate_bam_tags.py`)

### 目的

将 all_tags 表写入 trimmed sorted BAM。

### 标签

| 标签 | 含义 |
|------|------|
| CB | 校正后 cell barcode |
| CR | 原始三段 barcode |
| CY | 三段质量 |
| UR | 原始 UMI |
| UY | UMI 质量 |
| UB | 聚类后 UMI |

### 输出

- `{label}_tgs.tagged.sorted.bam`
- `{label}_tagged.summary.json`

---

## 流水线汇总 (`pipeline.py`)

`run` 命令顺序执行上述步骤，最终写入 `pipeline.summary.json`，聚合各步 `*.summary.json`。

### 环境变量 / CLI

| 选项 | 说明 |
|------|------|
| `--config` | sample JSON |
| `--output-dir` | 运行目录 |
| `--region` | 可选子区域 |
| `--threads` | 默认 8 |
| `--no-tier3-raw` | 跳过 tier3 |
| `--min-containment` 等 | joint rescue 阈值 |

---

## 模块对照表

| 步骤 | 模块 | CLI step 名 |
|------|------|-------------|
| 0 | `extract_chr_reads.py` | `extract` |
| 1a | `tgs_barcode_stage1.py` | `stage1` |
| 1b | `tgs_full_length_qc.py` | `full-length-qc` |
| 2a | `tier2_realign_spans.py` | `tier2-realign` |
| 2b | `tier2_joint_rescue.py` | `tier2-joint` |
| 2c | `tier3_raw_joint_rescue.py` | `tier3-raw` |
| 2d | `merge_barcode_correction.py` | `merge-barcode` |
| 3a | `trim_tgs_for_align.py` | `trim` |
| 3b | `align.py`（内嵌） | — |
| 4a | `tgs_umi_cluster.py` | `umi-cluster` |
| 4b | `annotate_bam_tags.py` | `annotate-bam` |

共享库：`tier2_shared.py`、`tier_joint_rescue_core.py`

---

## 旁路：分层 CB（探索，不替代正式 merge）

模块：`layered_cb_assign.py`（`CB_high` → `CB_unique` → `CB_struct`）。  
正式 CB 仍只来自 tier1 unique + tier2-1 joint；raw 与 struct **默认不进正式 CB**。  
说明、假 tier1 校准与 CB_struct 探索方案见 [LAYERED_CB_ASSIGN.md](LAYERED_CB_ASSIGN.md)。
