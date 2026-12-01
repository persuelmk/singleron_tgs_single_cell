# 分层 CB 赋值（high / median / low）

> **CURRENT（2026-09-17）**：写入 BAM 的置信度名为 `high | median | low`（标签 `XC:Z:`）。  
> raw whitelist **默认关闭**，不参与赋值与校准。  
> 实现：`singleron_tgs_single_cell.layered_cb_assign.assign_confidence`；流水线入口 `tier2_confidence_rescue.py`。

---

## 0. CURRENT：high / median / low（first hit wins）

对每条 **Tier2（2/3 barcode）** TGS read：在 realign span 内取 NGS，留下 **filtered whitelist 上 barcode-compatible** 的 record（可见两段相对 CR 各 ED≤2），再按下面级联赋值。

| 层 | 规则 | 默认阈值 | 用途 |
|----|------|----------|------|
| **high** | **同一条** NGS record：barcode 已过门控，且 R2–TGS 11-mer **containment > τ**，且 **UMI ED ≤ u**；通过记录按 cell 聚合后，cell **唯一** 或 最佳−次佳 containment **margin > m** | `τ=0.50`，`u=3`，`m=0.05` | **高可信 / 主分析** |
| **median** | high 失败后：恰好 **1** 个 filtered cell 过 **containment > τ**；**不做** UMI 硬门槛 | 同上 τ | 增召回；需分层报告 |
| **low** | high/median 都失败，但仍有 ≥1 条 barcode-compatible NGS：在全部此类 NGS 上按 **CB 出现次数**计数，取 **出现频次最高** 的 CB；次数并列时按该 cell 最佳 record 的 containment → shared_kmers → 更低 UMI ED → cell ID 字典序打破 | 无 containment / UMI / margin 硬门槛 | 探索层；**不得**与 high 混称高可信 |
| **unassigned** | 没有任何 barcode-compatible NGS feature | — | 不赋 CB |

### low 定义（CURRENT，务必按此理解）

1. 进不了 high，也进不了 median。  
2. feature 池非空：至少一条 NGS 与 TGS 的两段已知 barcode 兼容（filtered cell）。  
3. 统计池内每个 CB 对应的 NGS **record 条数**，选 **count 最大** 的 CB。  
4. **不再**用「containment 最高的单条 record」作为 low 主规则（旧版已废弃）。

### 校准（masked tier1 → 模拟 tier2）

设计：1000 条真实 **tier1 unique（3/3）**；每条分别遮蔽 CB1/CB2/CB3 → **3000** 例模拟 tier2；真值 = 原 `best_cell`。

| 层 | 调用 | 正确 | 准确率 | 召回（/3000） | 权威结果目录 |
|----|-----:|-----:|-------:|-------------:|--------------|
| high | 775 | 771 | **99.48%** | 25.70% | 与 2026-09-16 相同（规则未改） |
| median | 388 | 289 | **74.48%** | 9.63% | 同上 |
| low（count 众数） | 432 | 237 | **54.86%** | 7.90% | `results/runs/2026-09-17_tier2_confidence_low_by_count/` |
| unassigned | 1405 | — | — | — | 无可用 feature |
| 三层合计 | 1595 | 1297 | **81.32%** | **43.23%** | 同上 |

旧 low（按 containment 排名最佳 cell）准确率约 **49.07%**，已废弃。

状态：`ANALYZED_EXPLORATORY`。  
历史命名 `CB_high / CB_unique / CB_struct` 见下文 §2；`assign_layered()` 仍保留该旧 API。

---

## 1. 问题与目标

Tier2（2/3 barcode）无法从序列本身「拼出」缺段；救援是用 **NGS 旁证** 推断最可能 cell。  
**CURRENT 默认** Tier2 救援为上文 **high / median / low**（filtered-only）。  
旧「仅 joint 全过才赋一个 CB」与 raw whitelist 救援默认关闭；见 `PIPELINE_LOGIC.md`。

---

## 2. 历史级联（CB_high / CB_unique / CB_struct）

对每条具有 ≥2 段可用 barcode 的 TGS read，在 span 内取 NGS，留下 barcode 段匹配记录后：

| 层 | 规则 | 默认阈值 | APA 建议 |
|----|------|----------|----------|
| **CB_high** | 同 record：`cont > τ` **且** `UMI ED ≤ u`；cell margin | `τ=0.50`，`u=3`，`margin>0.05` | **主分析**（≈ high） |
| **CB_unique** | high 失败后：恰好 **1** 个 `cont>τ` 的 cell（不强制 UMI） | 同上 τ | ≈ median |
| **CB_struct** | high/unique 失败后：≥2 个 cont cell，按 cont 选最高且 margin 够；UMI 仅软排序 | `margin>0.05` | **不同于 CURRENT low**（old struct 要求 cont+margin；CURRENT low 用 CB 频次众数且更宽松） |
| unassigned | 空池 / 无 cont / margin 不够 | — | 不赋 CB |

APA 列约定：

- `CB_APA_strict` = 仅 high  
- `CB_APA_strict_plus_unique` = high else unique  
- `CB_APA_exploratory` = high else unique else struct  

API：`assign_layered(features, ...)`；可选 `struct_mode="umi_prefer"`（见 §4）。  
**生产 BAM 置信度请用 `assign_confidence`（§0），不要把 CB_struct 当成 CURRENT low。**

---

## 3. 假 tier1 校准（masked 1/3，n=1000，seed=20260915）

设定与 attempt5 相同样本窗口（C57 testis chr1:3–13 Mb）；containment 默认 **0.50**。  
（下表为 **旧** `assign_layered` / CB_* 命名的校准，保留备查；CURRENT high/median/low 数字见 §0。）

| 层 | 调用 | 正确率 | 全体正确恢复 |
|----|-----:|-------:|-------------:|
| CB_high | 294 | **99.7%** | 29.3% |
| CB_unique（仅 high 失败子集） | 111 | **74.7%** | +8.3% |
| CB_struct（仅再失败者） | 49 | **40.8%** | +2.0% |
| 三层合计 | 454 | 87.2% | 39.6% |

注意：unique/struct 正确率是 **条件于 high 失败** 的难例，低于「全体唯一 cont 候选」上测得的 ~89%。

机器可读摘要：`docs/validation/layered_cb_2026-09-15.summary.json`。

---

## 4. CB_struct 探索方案（为何 ~41%、怎么改）

### 4.1 诊断结论

在 high 失败且 **≥2 个 cell 过 cont** 的集合（struct 领地，n=79）上：

| 观察 | 结果 |
|------|------|
| 一律选 cont 最高 | 正确率仅 **~32%** |
| 错例中真 cell **不在** cont 集合 | **20/54** |
| 真 cell 在但不第 1 | **34/54**（其中 27 条为第 2） |
| 错例 top 与真 cell 共享 **2 段** barcode | **33/54** |
| 真 cell 为第 2 时，top−truth 的 cont 差中位数 | **~0.057**（贴身赛） |

含义：**没有 UMI 时，多个「2/3 兼容 + cDNA 都像」的兄弟 cell 上，containment 没有稳定分辨力。**  
拧紧 margin / 抬高 top cont **几乎抬不起精度**（margin 0.05→0.15 约 41%→44%；top_cont>0.8 反而更差）。  
这也是 CURRENT **low 改用 NGS CB 出现频次众数** 的动机之一。

明细 TSV（results）：`.../cb_struct_exploration.tsv`。

### 4.2 探索策略对比（同一 struct 领地）

| 策略 | 调用数 | 正确率 | 建议 |
|------|-------:|-------:|------|
| 当前 `cont` + `margin>0.05` | 49 | 40.8% | 默认探索列；**勿进正式 CB** |
| 更严 margin（0.10 / 0.15） | 28 / 18 | ~39–44% | 不值得作为默认 |
| 抬高 top cont（0.8 / 0.9） | 30 / 13 | 33–46% | 不稳 |
| **`umi_prefer`**：在 cont 细胞中优先「存在 UMI ED≤3 记录」的 cell，再比 cont+margin | 50 | **~48%** | 探索增强版；仍远低于 high |

### 4.3 写入代码的策略

`assign_layered(..., struct_mode=...)`：

- `"cont_margin"`（默认）：现网 CB_struct  
- `"umi_prefer"`：若 cont 集合中存在「任意 NGS 记录 UMI≤3」的 cell，则 **只在这些 cell 里** 做 cont 排序 + margin；否则回退 `cont_margin`（或弃权——当前实现为回退）

复现脚本：`scripts/explore_cb_struct.py`。

### 4.4 决策（冻结建议）

1. **正式 APA / 正式 CB**：只用 `CB_high`（及流水线 tier2-1）。  
2. **试水**：可用 unique；报告中单独一列。  
3. **struct**：默认不合并；若需要水位，用 `umi_prefer` 并标明精度上限 ~50%。  
4. 要实质抬高 struct，需换证据（更深 NGS / gene·PAS 窗口等），不是继续拧 cont/margin。

---

## 5. 与正式流水线关系

| 正式步骤 | 与分层对应 |
|----------|------------|
| tier2-1 `joint_rescue`（filtered，cont+UMI） | ≈ CB_high |
| tier2-2 raw candidate | **不进** CB_high / unique / struct |
| tier1 `unique_best` | 直接 CB_high（无需 NGS 救援） |

分层模块 **不替代** merge/annotate；用于 tags 表旁路列与校准实验。

---

## 6. 相关路径

| 项 | 路径 |
|----|------|
| 模块 | `src/singleron_tgs_single_cell/layered_cb_assign.py` |
| 探索脚本 | `scripts/explore_cb_struct.py` |
| 窗口 runner（results） | `results/runs/2026-09-15_layered_cb_high_unique_struct/run_layered_cb.py` |
| 校准摘要 JSON | `docs/validation/layered_cb_2026-09-15.summary.json` |
