# CD3-VHH 三个结构文件序列梳理报告

**分析日期**：2026-12-25
**分析对象**：3 个 `generated.cif` 生成结构

| 代号 | 来源 | 文件路径 |
|---|---|---|
| **A** | ADI-98218 / P12 / seed44 / rep0 | `/data1/cyx/CD3-VHH/3_small_generate_eval_p6000/P12/ADI-98218_seed_10086/seed_44/inference_samples/CD3__ADI-98218_seed_10086__P12_rep0/CD3__ADI-98218_seed_10086__P12_rep0_generated.cif` |
| **B** | h-NbBCII10 / P123 / seed43 / rep0 | `/data1/cyx/CD3-VHH/3_small_generate_eval_p6000/P123/h-NbBCII10/seed_43/inference_samples/CD3__h-NbBCII10__P123_rep0/CD3__h-NbBCII10__P123_rep0_generated.cif` |
| **C** | h-NbBCII10 / P123 / seed45 / rep4 | `/data1/cyx/CD3-VHH/3_small_generate_eval_p6000/P123/h-NbBCII10/seed_45/inference_samples/CD3__h-NbBCII10__P123_rep4/CD3__h-NbBCII10__P123_rep4_generated.cif` |

> 序列取自各 CIF 的 `_entity_poly.pdbx_seq_one_letter_code_can`（由实际原子记录核对一致）。

---

## 一、总体结论

- 三个文件均包含 **3 条链：D、E、H**。
- **链 D、E 在三个文件中序列完全相同**（D 84 aa，E 104 aa），是共用的 CD3 抗原胞外区（按序列特征判断：D ≈ CD3δ/CD3D，E ≈ CD3ε/CD3E）。
- **全部序列差异都集中在链 H**（设计的纳米抗体 VHH）。A 与 B、C 母本骨架不同；B 与 C 母本相同，仅 CDR 设计不同。

---

## 二、三条链的序列

### 链 D（3 个文件完全一致，84 aa）— CD3δ（CD3D）胞外区

```
FKIPIEELEDRVFVNCNTSITWVEGTVGTLLSDITRLDLGKRILDPRGIYRCNGTDIYKDKESTVQVHYRMCQSCVELDPATVA
```

### 链 E（3 个文件完全一致，104 aa）— CD3ε（CD3E）胞外区

```
DGNEEMGGITQTPYKVSISGTTVILTCPQYPGSEILWQHNDKNIGGDEDDKNIGSDEDHLSLKEFSELEQSGYYVCYPRGSKPEDANFYLYLRARVCENCMEMD
```

### 链 H（纳米抗体，3 个文件各不相同）

| 文件 | 代号 | 长度 | 序列 |
|---|---|---|---|
| ADI-98218 / P12 / seed44 / rep0 | **A** | 118 | `EVQLLESGGGLVQPGGSLRLSCAASGSAVSDYVMGWYRQAPGKQREFVSAITSGGSTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNAVRVSPSPDVSWGQGTLVTVSS` |
| h-NbBCII10 / P123 / seed43 / rep0 | **B** | 123 | `QVQLVESGGGLVQPGGSLRLSCAASGNISSIIAMGWFRQAPGQGLEAVAAISDLGNTYYADSVKGRFTISRDNSKNTLYLQMNSLRAEDTAVYYCAATTRLDYKWYDPDSYDYWGQGTLVTVS` |
| h-NbBCII10 / P123 / seed45 / rep4 | **C** | 119 | `QVQLVESGGGLVQPGGSLRLSCAASGGTFTNYWMSWFRQAPGQGLEAVAGISGSGGTTNYADSVKGRFTISRDNSKNTLYLQMNSLRAEDTAVYYCARGYYSKPETADYWGQGTLVTVS` |

---

## 三、按 FR / CDR 分区

划分方式：FR1-CDR1-FR2-CDR2-FR3-CDR3-FR4（Kabat 风格，CDR 边界由保守锚点确定）。

| 区域 | A | B | C |
|---|---|---|---|
| FR1 (25) | `EVQLLESGGGLVQPGGSLRLSCAAS` | `QVQLVESGGGLVQPGGSLRLSCAAS` | `QVQLVESGGGLVQPGGSLRLSCAAS` |
| CDR1 (10) | `GSAVSDYVMG` | `GNISSIIAMG` | `GGTFTNYWMS` |
| FR2 (15) | `WYRQAPGKQREFVSA` | `WFRQAPGQGLEAVAA` | `WFRQAPGQGLEAVAG` |
| CDR2 | `ITSGGSTDY` (9) | `ISDLGNTYY` (9) | `ISGSGGTTNY` (10) |
| FR3 (36) | `GDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYC` | `ADSVKGRFTISRDNSKNTLYLQMNSLRAEDTAVYYC` | `ADSVKGRFTISRDNSKNTLYLQMNSLRAEDTAVYYC` |
| CDR3 | `NAVRVSPSPDVS` (12) | `AATTRLDYKWYDPDSYDY` (18) | `ARGYYSKPETADY` (13) |
| FR4 | `WGQGTLVTVSS` (11) | `WGQGTLVTVS` (10) | `WGQGTLVTVS` (10) |

---

## 四、主要差异

### 1. A 与 B、C：母本骨架不同（ADI-98218 vs h-NbBCII10）

A 的骨架区与 B/C 存在系统性差异：

- **FR1**：第 1 位 B=Q / A=E，第 5 位 B=V / A=L。
- **FR2**：共 6 处不同（B → A）：37 F→Y、43 Q→K、44 G→Q、45 L→R、47 A→F、49 A→S。
- **CDR1**：6 处不同（B → A）：27 N→S、28 I→A、29 S→V、31 I→D、32 I→Y、33 A→V。
- **CDR2**：5 处不同（B → A）：52 S→T、53 D→S、54 L→G、56 N→S、58 Y→D。
- **FR3**：3 处不同（B → A）：60 A→G、62 S→F、78 L→V。
- **FR4**：A 为 `WGQGTLVTVSS`（11 aa），B/C 为 `WGQGTLVTVS`（10 aa），A 的 C 端多 1 个 S。

### 2. B 与 C：同一母本、不同 seed/rep 的 CDR 设计

- **FR1、FR3、FR4 完全相同**。
- **FR2** 仅第 50 位不同：B=A、C=G（位于 FR2 末端、靠近 CDR2 起始）。
- 差异集中在三个 CDR：

| CDR | B | C | 差异 |
|---|---|---|---|
| CDR1 | `GNISSIIAMG` (10) | `GGTFTNYWMS` (10) | 8 处不同 |
| CDR2 | `ISDLGNTYY` (9) | `ISGSGGTTNY` (10) | 4 处不同 + C 多 1 个残基 |
| CDR3 | `AATTRLDYKWYDPDSYDY` (18) | `ARGYYSKPETADY` (13) | 内容不同，C 短 5 个残基 |

B → C 的具体位点（B 编号）：CDR1 处 27 N→G、28 I→T、29 S→F、30 S→T、31 I→N、32 I→Y、33 A→W、35 G→S；CDR2 处 53 D→S、54 L→G、56 N→T、58 Y→N。

### 3. 全局序列一致性（仅 H 链）

| 比较 | 对齐长度 | 相同残基数 | 一致性 |
|---|---|---|---|
| A vs B | 124 | 85 | **68.5%** |
| A vs C | 120 | 85 | **70.8%** |
| B vs C | 124 | 96 | **77.4%** |

B 与 C 相似度最高，符合它们来自同一骨架的预期。

---

## 五、一句话总结

三个结构的抗原部分（D、E 链）序列完全一样，差别只在 H 链的纳米抗体序列：**A** 是 ADI-98218 骨架、CDR3 偏短（12 aa）；**B** 和 **C** 是 h-NbBCII10 骨架，仅 CDR1/CDR2/CDR3 不同——其中 **B** 的 CDR3 最长（18 aa），**C** 的 CDR2 比 B 多 1 个残基、CDR3 比 B 短 5 个残基。

---

## 附：方法说明

- 使用 `gemmi 0.7.5` 读取 mmCIF 的 `_entity_poly` 表获取序列，并与 ATOM 记录核对。
- 序列比对使用 Biopython `PairwiseAligner`（global 模式，match=2、mismatch=-1、gap open=-10、gap extend=-0.5）。
- CDR/FR 边界以保守锚点（`SCAAS`、`W?RQ`、`DSVKG`、`YYC`、`WGQG`）确定；不同 CDR 定义体系（Kabat/IMGT/Chothia）下边界可能略有差异。

## 附：相关文件

- A：`/data1/cyx/CD3-VHH/3_small_generate_eval_p6000/P12/ADI-98218_seed_10086/seed_44/inference_samples/CD3__ADI-98218_seed_10086__P12_rep0/CD3__ADI-98218_seed_10086__P12_rep0_generated.cif`
- B：`/data1/cyx/CD3-VHH/3_small_generate_eval_p6000/P123/h-NbBCII10/seed_43/inference_samples/CD3__h-NbBCII10__P123_rep0/CD3__h-NbBCII10__P123_rep0_generated.cif`
- C：`/data1/cyx/CD3-VHH/3_small_generate_eval_p6000/P123/h-NbBCII10/seed_45/inference_samples/CD3__h-NbBCII10__P123_rep4/CD3__h-NbBCII10__P123_rep4_generated.cif`
