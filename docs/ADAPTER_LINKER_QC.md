# 接头、Linker 与嵌合体 QC

本文档冻结本软件中**接头**、**linker pair**、**嵌合体**、**全长**的定义、判定逻辑及已测比例。所有比例为 `ANALYZED_EXPLORATORY`，不得写成准确率或生物学真值。

---

## 1. 两类“接头”概念（勿混淆）

### 1.1 建库端接头（ISPCR / ONT adapter）

- **搜索窗口**：read 5′ / 3′ 端各 ≤30 bp（窗口固定；接头真实长度未冻结）
- **发现方法**：同批 reads 在窗口内取最高频完整序列；5′ 与 3′ 应互为反向互补
- **testis 200 参考窗口**（端区观测，非冻结接头全长）：
  - 5′：`GCACCTAAGCAGTGGTATCAACGCAGAGTG`
  - 3′ RC：`CACTCTGCGTTGATACCACTGCTTAGGTGC`
- **ISPCR 核心候选**（23 bp）：`AAGCAGTGGTATCAACGCAGAGT`

#### testis 200 条 — 5′ 端接头存在比例

| 口径 | 命中 | 比例 |
|------|------|------|
| 仅 raw 5′ 窗口，identity ≥ 0.80 | 90/200 | **45.0%** |
| 仅 raw 5′ 窗口，identity ≥ 0.70 | 103/200 | 51.5% |
| 仅 raw 5′ 窗口，完全一致 | 28/200 | 14.0% |
| 双方向（raw 或 RC 的 5′），identity ≥ 0.80 | 121/200 | **60.5%** |
| ISPCR 核心 23 bp，raw 5′，identity ≥ 0.80 | 96/200 | 48.0% |
| ISPCR 核心 23 bp，双方向 5′，identity ≥ 0.80 | 136/200 | **68.0%** |

双方向 breakdown（identity ≥ 0.80）：仅 raw 73、仅 RC 31、两端均有 17。

原始 JSON：`validation/testis_first200_adapter_2026-09-04.summary.json`

**当前流水线边界**：端接头 motif **已接入** Step 1b 全长/嵌合体判定（见第 3 节）；stage1 cassette 解析与 minimap2 前 trim **仍不**显式剪 5′/3′ adapter（trim 仍从 polyT 起点截取）。

### 1.2 Cassette linker pair（barcode 结构 linker）

- 4 组固定 16 bp linker（config `linker_pairs`）
- Stage1 用 Smith–Waterman 在**整条 read**双方向定位完整 linker A 与 B
- 必须同一 pair、顺序 A→B，且间距合理
- linker 命中 ≠ 细胞鉴定；仅表示结构可解析

---

## 2. Stage1 结构判定（`tgs_barcode_stage1.py`）

### 2.1 Linker 搜索

| 参数 | 默认值 | 含义 |
|------|--------|------|
| `search_mode` | `full_read` | 整条 read 搜索（非固定 120 bp 窗口） |
| `linker_edits` | 3 | 单 linker SW 比对编辑上限 |
| `linker_total` | 6 | A+B 总编辑距离上限 |
| `linker_indels` | 3 | 单 linker indel 上限 |
| `middle_slop` | 3 | CB2 长度浮动 |
| `min_polyt` | 6 | polyT 窗口（18 bp）内最少 T 数 |

SW 计分：match +2、mismatch −2、gap −3；要求完整 query 覆盖。

### 2.2 方向与结构

- 正向与 RC 各取最优 linker 命中，按 polyT、linker 编辑、间距等 `key` 排序
- 两方向证据相当或同向多 tie → `orientation_or_structure_ambiguous`
- `structure_pass`：选中方向且 `polyt_t >= min_polyt`

### 2.3 Barcode 分段 tier（相对 filtered whitelist）

| Tier | 条件 | 含义 |
|------|------|------|
| tier1 | 3/3 段支持，总编辑距离 ≤ 5，单段 ≤ 2 | 高可信 filtered cell |
| tier2 | 2/3 段支持 | 待 NGS joint rescue |
| tier3 | 1/3 段支持 | stage1 低支持 |
| unique_best | tier1 且候选唯一 | 直接赋 CB |

默认：`--max-segment-ed 2 --max-total-ed 5`

---

## 3. 嵌合体与全长 QC（`tgs_full_length_qc.py`）

在 stage1 结果基础上分类（**不**重新搜 linker；**会**在定向前/后序列两端搜引物）。

**两个独立维度**（可重叠；不要拼成互斥饼图）：

| 标志 | 判定规则 |
|------|----------|
| `both_primers` / `full_length` | **两端引物都在**（**不**要求 `structure_pass` / linker / polyT） |
| `is_chimera` | `structure_pass` 且 **`cassette_start > chimera_prefix_bp`**（默认 **50**）；**不要求**缺引物 |

`category` 仅作导出标签：两端引物 → `full_length`（即使 `is_chimera=1`）；非全长且嵌合 → `chimera`；其余 `structure_pass` 残差 → `not_both_primers`（不是与前两者对等的生物学类别）。

| 残差/失败标签 | 判定规则 |
|------|----------|
| `no_linker` | 无有效 linker pair，且不是全长 |
| `orientation_ambiguous` | 方向歧义，且不是全长 |
| `linker_not_full_length` | 其他 structure 失败，且不是全长 |

**引物**（默认，testis 观测窗口；identity ≥ 0.80，端区搜索窗 40 bp）：

- 5′：`GCACCTAAGCAGTGGTATCAACGCAGAGTG`
- 3′：`CACTCTGCGTTGATACCACTGCTTAGGTGC`

**`primer_to_linker_gap`**：若命中 5′ 引物，则为 `cassette_start - primer5_end`（≥0）；若未命中 5′ 引物，回退为 `cassette_start`（从 read 5′ 到 cassette）。无 cassette 坐标时为空。嵌合体主判定用 **`cassette_start`**，不以引物为前提。

**全长含义（CURRENT）**：**只要两端建库引物都在**即可，与 linker / polyT / `structure_pass` 无关。无 stage1 方向时双取向搜索引物。

**嵌合体含义（CURRENT）**：`structure_pass` 且 cassette/linker 远离读段起点（默认 `cassette_start > 50`），与是否检出引物无关；可与全长同时为真。

**CORRECTION**：此前把全长/嵌合/近起点缺引物硬塞成互斥三分饼；**已废弃**。历史 validation JSON 仍为旧定义，不得与 CURRENT 混报。

### chr1 10 Mb 结构 QC（N=11,036）

| 类别 | 条数 | 占全部 reads |
|------|------|--------------|
| 无 linker | 3,617 | **32.8%** |
| 嵌合体 | 5,331 | **48.3%** |
| 全长 | 1,965 | **17.8%** |
| linker 结构未通过 | 122 | 1.1% |
| 方向歧义 | 1 | <0.1% |

派生比例：

- 嵌合体 / structure_pass = 5,331 / 7,296 = **73.1%**
- 全长 / 全部 = **17.8%**

### chr1 1 Mb pilot（N=68）

| 类别 | 条数 | 比例 |
|------|------|------|
| 无 linker | 27 | 39.7% |
| 嵌合体 | 27 | 39.7% |
| 全长 | 12 | 17.6% |

---

## 4. minimap2 前修剪（`trim_tgs_for_align.py`）

规则（与 2026-09-04 冻结口径一致的部分）：

1. 仅处理 `structure_pass` reads
2. 按 stage1 `orientation` 归一化序列
3. 从 **`b_end + len(CB3) + 1 + len(UMI)`（polyT 起点，含 spacer）** 截取至 read 末尾 → 得到 polyT+cDNA(+ISPCR)
4. 在片段 3′ 窗口搜索 **ISPCR**，从命中起点起切除引物及后续 junk
5. 默认 `cdna_orientation=polya_sense`：将该片段 RC → **5′cDNA→3′polyA**；`polyt_5prime` 则不翻
6. cassette、UMI、5′ 嵌合前缀随截取一并去掉（5′ Illumina 不单独搜剪）
7. 最短长度默认 50 bp

嵌合体 reads **不排除**出比对队列（凡 structure_pass 均 trim）。

### chr1 10 Mb trim

| 项 | 数值 |
|----|------|
| 输入 reads | 11,036 |
| 跳过（非 structure_pass） | 3,740 |
| 成功 trim | 7,290 |
| 过短 | 6 |

---

## 5. Tier2 专用重比对 span（`tier2_realign_spans.py`）

对 tier2 reads 单独 trim + minimap2，用于 joint rescue 的基因组区间：

| 项 | chr1 10 Mb |
|----|------------|
| tier2 reads | 2,591 |
| trim 成功 | 2,589 |
| minimap2 mapped | 2,548 |
| unmapped | 41 |
| mapped span 中位数 | 3,888 bp |
| mapped span 均值 | 12,720 bp |

使用 realign span 后 tier2 joint 救回 152 条（旧 upstream BAM span 为 148 条）。

---

## 6. 术语对照

| 名称 | 含义 |
|------|------|
| stage1 tier2 | 2/3 barcode 段匹配 filtered whitelist |
| rescue tier2 | NGS joint rescue（filtered whitelist） |
| rescue tier3 | NGS joint rescue（raw whitelist，仅 tier2 未解决） |
| structure_pass | 双 linker + polyT 合格 |
| `full_length` | 两端引物都在（不要求 structure_pass） |
| `is_chimera` | structure_pass 且 cassette_start > 50（不要求缺引物；可与全长重叠） |
| `not_both_primers` | structure_pass 残差：非全长且非嵌合（非对等饼图类别） |
