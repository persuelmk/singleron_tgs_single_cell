# singleron-tgs-single-cell (`stsc`)

面向 **新格元（Singleron GEXSCOPE / CeleScope）三代长读长（ONT）单细胞转录组** 的一体化命令行工具包：

- **内置新格元全部官方化学版本**（`GEXSCOPE-V1`、`GEXSCOPE-V2`、`GEXSCOPE-V3`、`flv_rna`、`flv_rna-V2`、`GEXSCOPE-MicroBead`、`flv`、`flv-V2`、`space-ffpe/V1.1`、`space-ff`、`bulk_rna-V1/V2/V3/V3-384`、`bulk_vdj` 等，兼容 `scopeV1` / `scopeV2.x` / `scopeV3.0.1` 历史别名）；
- **自动检测化学试剂与 5′/3′ 引物构型（`--chemistry auto`）**：基于抽样 TGS reads 双向 Linker 匹配 + 内置官方分段 barcode 字典 + 用户白名单交叉验证，自动识别 8 bp / 9 bp、16 bp 四对 Linker / 6 bp Linker、以及常规 25 bp R1 vs PCR 富集 13 bp 截短 R1；
- **默认纯 TGS 快速模式（`--mode tgs-fast`）**：`Stage1`（双向模糊 Linker 锚定 + 白名单分段纠错，默认 `--max-segment-ed 2 --max-total-ed 5` + `polya_sense` 截断）→ `minimap2 -ax splice`（自动复用 `.mmi`）→ `tgs_umi_fast` + `annotate_bam_fast`（写出带 **`CB / CR / CY / UR / UY / UB / GX / GN / XF`** 标签的排序索引 BAM）；
- **模式与所有阈值均可按需切换**：支持 `--mode ngs-rescue`（在纯 TGS 基础上衔接 Post-BAM NGS Tier2 联合救援）与 `--mode full`（完整经典流程），并完全兼容传统 `--config sample.json`。

---

## 安装

系统依赖：`minimap2`、`samtools`（需在 `PATH` 中）；Python ≥ 3.10。

```bash
git clone https://github.com/persuelmk/singleron_tgs_single_cell.git
cd singleron_tgs_single_cell

# 可选：用 conda 创建环境
# conda env create -f environment.yml && conda activate singleron-tgs

pip install -e ".[fast]"
# 或正式安装：pip install ".[fast]"
```

安装完成后全局可用短命令 **`stsc`**（与 `singleron-tgs-single-cell` 等价）。

---

## 快速上手

### 1. 查看内置化学版本 / 单独探测化学试剂

```bash
# 查看内置的所有新格元化学版本及别名
stsc list-chemistries

# 仅探测化学版本与引物类型（默认抽样 5,000 reads，几秒完成）
stsc detect-chemistry \
  --tgs-fastq sample_ont.fq.gz \
  --whitelist outs/filtered/barcodes.tsv.gz
```

### 2. 默认用法：纯 TGS 快速模式（`--mode tgs-fast`，无需手写 JSON）

```bash
stsc run \
  --tgs-fastq sample_ont.fq.gz \
  --whitelist outs/filtered/barcodes.tsv.gz \
  --ref-fasta Mus_musculus.GRCm38.dna.primary_assembly.fa \
  --gtf Mus_musculus.GRCm38.101.sorted.gtf.gz \
  --outdir ./out_sample \
  --threads 16 \
  --resume
```

- TGS 输入支持未压缩 FASTQ 和 gzip 压缩 FASTQ。
- 默认参数：`--mode tgs-fast`、`--chemistry auto`、`--umi-engine fast`、`--max-segment-ed 2`、`--max-total-ed 5`、`--umi-threshold 2`。
- 如果 `<ref-fasta>.mmi` 索引已存在，会自动复用；否则可用 `--ref-mmi` 指定。
- 运行前会自动写出 `out_sample/detected_chemistry.json` 与 `out_sample/resolved_config.json`，保证完全可复现。

### 3. 按需切换参数或模式

```bash
# 更严格 1 bp 白名单纠错 + 手动指定化学版本
stsc run \
  --mode tgs-fast \
  --chemistry GEXSCOPE-V2 \
  --max-segment-ed 1 --max-total-ed 3 \
  --tgs-fastq barcode15.fq.gz \
  --whitelist CropSeq4/outs/filtered/barcodes.tsv.gz \
  --ref-fasta GRCm38.fa \
  --gtf GRCm38.101.sorted.gtf.gz \
  --outdir ./out_crop4 \
  --threads 16 --resume

# 开启 NGS Tier2 联合救援模式（需提供同库二代 NGS BAM，可传多个 --ngs-bam）
stsc run \
  --mode ngs-rescue \
  --rescue-mode joint \
  --ngs-bam CropSeq4_Aligned.sortedByCoord.out.bam \
  --tgs-fastq sample_ont.fq.gz \
  --whitelist CropSeq4/outs/filtered/barcodes.tsv.gz \
  --ref-fasta GRCm38.fa \
  --gtf GRCm38.101.sorted.gtf.gz \
  --outdir ./out_rescued \
  --threads 16 --resume

# 兼容传统 JSON 配置（化学版本按 CLI、JSON、自动检测的顺序解析，显式传 auto 可强制探测）
stsc run --config configs/example.tier1_only.json --outdir ./out_cfg --threads 16 --resume
```

---

## 核心参数一览

| 参数 | 默认值 | 说明 |
|---|---|---|
| `--mode` | `tgs-fast` | 运行模式：`tgs-fast`（纯 TGS 快速模式）/ `ngs-rescue`（+ Post-BAM NGS Tier2 救援）/ `full`（完整经典模式） |
| `--chemistry` | `auto` | 自动检测或指定化学版本（如 `GEXSCOPE-V1`/`V2`/`V3`、`flv_rna`、`flv_rna-V2`、`scopeV2.2.1` 等） |
| `--max-segment-ed` | `2` | 每段 CB 相对白名单允许的最大编辑距离 |
| `--max-total-ed` | `5` | 三段 CB 合计允许的最大编辑距离 |
| `--umi-engine` | `fast` | `fast`（`tgs_umi_fast` + `annotate_bam_fast`，写入 `CB/UB/GX/GN/XF`）或 `legacy` |
| `--umi-threshold` | `2` | 同 `CB + gene_id` 下 directional UMI 聚类允许的编辑距离 |
| `--linker-edits` / `--linker-total-edits` / `--linker-indels` | 按化学预设 | 16 bp 4-Linker 默认 `3 / 5 / 2`；6 bp V3 Linker 默认 `1 / 2 / 1` |
| `--tmpdir` / `--keep-tmp` | `<outdir>/tmp_umi` / 自动清理 | UMI 分桶临时目录，默认跑完自动删除 |
| `--resume` | 关闭 | 启用断点续跑（校验输入与参数指纹） |

---

## 主要输出结构

```text
outdir/
├── detected_chemistry.json                     # 自动化学版本与引物检测报告
├── resolved_config.json                        # 本次运行的完整生效配置
├── 01_full_length/<sample>_primer_presence.summary.json
├── 02_barcode/
│   ├── <sample>_stage1.tsv.gz                  # 逐 read Linker/CB/UMI 解析明细
│   ├── <sample>_stage1.unique_best.tsv         # Tier1 唯一最优细胞表
│   └── <sample>_stage1.summary.json            # Stage1 统计摘要
├── 03_align/
│   ├── <sample>_tgs.trimmed.fq.gz              # 截断并翻为 5'cDNA->3'polyA 的读段
│   └── <sample>_tgs.trimmed.sorted.bam(.bai)   # minimap2 剪接比对（含早期 CB/CR/CY/UR/UY）
├── 04_umi_tags/
│   ├── <sample>_tgs.tagged.sorted.bam(.bai)    # 最终带 CB/CR/CY/UR/UY/UB/GX/GN/XF 标签的 BAM
│   ├── <sample>_tagged.summary.json
│   └── <sample>_tgs.tagged.tier2rescued.sorted.bam  # 仅 --mode ngs-rescue 输出
├── pipeline.summary.json                       # 汇总 JSON
└── pipeline.report.html                        # 可视化 HTML 报告
```
