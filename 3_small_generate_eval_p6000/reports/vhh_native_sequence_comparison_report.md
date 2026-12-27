# CD3-VHH 生成 H 链与原生 VHH 序列对比报告

**分析日期**：2026-12-26
**对比对象**：3 个通过筛选的生成结构（H 链 / 纳米抗体） vs 各自 VHH 来源的原生结构

| 代号 | 生成结构 | 原生 VHH 来源 | 原生文件中 VHH 链 |
|---|---|---|---|
| **A** | ADI-98218 / P12 / seed44 / rep0 | ADI-98218_seed_10086 | `ADI-98218_sample_0.cif` 的 **B1 链**（118 aa，完整含 CDR） |
| **B** | h-NbBCII10 / P123 / seed43 / rep0 | h-NbBCII10 | `mzb1_7AAH__h-NbBCII10_cdr123.cif.zst` 的 **H 链**（86 aa，CDR 折叠为 X×3） |
| **C** | h-NbBCII10 / P123 / seed45 / rep4 | h-NbBCII10 | 同上 |

> 原生来源路径由生成任务的 `run_info.txt` / 输入 JSON 中的 `source` 字段确认。

---

## 一、总体结论

- **A**：原生 ADI-98218_seed_10086 有完整序列。生成 A 的 **FR1–FR4 与原生 100% 相同**，仅 **CDR1/CDR2/CDR3 被替换**，且三个 CDR 的长度保持不变（8/10/12）。
- **B、C**：项目里的原生 h-NbBCII10 是"CDR 折叠模板"——CDR1/2/3 各折叠为 1 个占位 `X`，因此**原生 CDR 序列不可从该文件获得**。可比对的是框架区：B、C 的 **FR1–FR4 与原生模板 100% 相同**，CDR 全部为重新设计，长度和序列都不同。
- 也就是说，三个生成结构都严格保留了各自母本的骨架区，只重设计了三个 CDR。

---

## 二、序列与分区对比

CDR 边界采用设计模板的锚点定义（与上一份报告的 Kabat 风格划分略有差异）。

### A vs 原生 ADI-98218_seed_10086

原生（118 aa）：
```
EVQLLESGGGLVQPGGSLRLSCAASGSISSTTVMGWYRQAPGKQREFVSGITRSGRINYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCAAWNYGSSAPSSWGQGTLVTVSS
```

生成 A（118 aa）：
```
EVQLLESGGGLVQPGGSLRLSCAASGSAVSDYVMGWYRQAPGKQREFVSAITSGGSTDYGDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYYCNAVRVSPSPDVSWGQGTLVTVSS
```

| 区域 | 原生 ADI-98218（B1） | 生成 A（H） | 是否相同 |
|---|---|---|---|
| FR1 (24) | `EVQLLESGGGLVQPGGSLRLSCAA` | `EVQLLESGGGLVQPGGSLRLSCAA` | ✅ 相同 |
| **CDR1 (8)** | `SGSISSTT` | `SGSAVSDY` | ❌ 重设计 |
| FR2 (17) | `VMGWYRQAPGKQREFVS` | `VMGWYRQAPGKQREFVS` | ✅ 相同 |
| **CDR2 (10)** | `GITRSGRINY` | `AITSGGSTDY` | ❌ 重设计 |
| FR3 (35) | `GDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYY` | `GDFVKGRFTISRDNSKNTVYLQMNSLRAEDTAVYY` | ✅ 相同 |
| **CDR3 (12)** | `CAAWNYGSSAPS` | `CNAVRVSPSPDV` | ❌ 重设计 |
| FR4 (12) | `SWGQGTLVTVSS` | `SWGQGTLVTVSS` | ✅ 相同 |

一致性：框架 **88/88 = 100%**；CDR1 4/8、CDR2 4/10、CDR3 3/12 相同；整体 **99/118 = 83.9%**。

### B、C vs 原生 h-NbBCII10

原生模板（86 aa，`X` 为折叠的 CDR 占位）：
```
QVQLVESGGGLVQPGGSLRLSCXWFRQAPGQGLEAVAXYADSVKGRFTISRDNSKNTLYLQMNSLRAEDTAVYYCXWGQGTLVTVS
```

生成 B（123 aa）：
```
QVQLVESGGGLVQPGGSLRLSCAASGNISSIIAMGWFRQAPGQGLEAVAAISDLGNTYYADSVKGRFTISRDNSKNTLYLQMNSLRAEDTAVYYCAATTRLDYKWYDPDSYDYWGQGTLVTVS
```

生成 C（119 aa）：
```
QVQLVESGGGLVQPGGSLRLSCAASGGTFTNYWMSWFRQAPGQGLEAVAGISGSGGTTNYADSVKGRFTISRDNSKNTLYLQMNSLRAEDTAVYYCARGYYSKPETADYWGQGTLVTVS
```

| 区域 | 原生 h-NbBCII10 | 生成 B | 生成 C |
|---|---|---|---|
| FR1 (22) | `QVQLVESGGGLVQPGGSLRLSC` | 相同 | 相同 |
| **CDR1 (13)** | `X`（折叠） | `AASGNISSIIAMG` | `AASGGTFTNYWMS` |
| FR2 (14) | `WFRQAPGQGLEAVA` | 相同 | 相同 |
| **CDR2** | `X`（折叠） | `AISDLGNTY` (9) | `GISGSGGTTN` (10) |
| FR3 (37) | `YADSVKGRFTISRDNSKNTLYLQMNSLRAEDTAVYYC` | 相同 | 相同 |
| **CDR3** | `X`（折叠） | `AATTRLDYKWYDPDSYDY` (18) | `ARGYYSKPETADY` (13) |
| FR4 (10) | `WGQGTLVTVS` | 相同 | 相同 |

一致性：框架 **83/83 = 100%**（B、C 均与原生模板一致）；原生 CDR 因折叠为 `X` 无法计算一致性。

---

## 三、主要差异

1. **A vs 原生 ADI-98218**：骨架区完全一致，差异只落在三个 CDR。CDR1 4/8、CDR2 4/10、CDR3 3/12 位点相同，其余位点均被重新设计；整体一致性 83.9%。
2. **B vs 原生 h-NbBCII10**：骨架区完全一致；CDR1 13 aa、CDR2 9 aa、CDR3 18 aa 均为新设计序列（原生 CDR 位点在模板中为 `X`）。
3. **C vs 原生 h-NbBCII10**：骨架区完全一致；CDR1 13 aa、CDR2 10 aa、CDR3 13 aa 均为新设计序列。
4. **B 与 C 的母本相同**：框架区完全相同，仅 CDR 设计与长度不同（CDR1 相同长度但序列不同、CDR2 C 多 1 aa、CDR3 C 短 5 aa）。

---

## 四、补充参考：公开完整 h-NbBCII10（PDB 3EAK）

项目模板中的 h-NbBCII10 CDR 被折叠为 `X`；若需与"完整原始 h-NbBCII10"比对，可参考公开结构 PDB 3EAK（h-NbBCII10 骨架，含完整 CDR）。其框架与项目模板一致，原生 CDR 为：

- CDR1 `AASGGSEYSYSTFSLG` (16)
- CDR2 `AIASMGGLTY` (10)
- CDR3 `AAVRGYFMRLPSSHNFRY` (18)

与生成 B/C 的 CDR 相比差异很大（B：CDR1/2/3 一致性约 38%/60%/17%；C：约 38%/40%/11%），符合"重新设计 CDR"的设计目的。

> 注：3EAK 为 NbBCII10-FGLA（h-NbBCII10 骨架）结构；此处仅作完整 CDR 的参考，不作为本项目输入来源。

---

## 五、总结

三个生成 H 链都**完整保留了各自原生 VHH 的骨架区（FR1–FR4 100% 一致）**，差异全部集中在重新设计的 CDR1/CDR2/CDR3：A 在原生 ADI-98218 骨架上替换了 3 个 CDR（长度保持 8/10/12）；B、C 在原生 h-NbBCII10 骨架上替换了 3 个 CDR（原生模板 CDR 折叠为 X，B 为 13/9/18，C 为 13/10/13）。

---

## 附：方法说明与文件路径

**方法**：用 `gemmi 0.7.5` 读取 mmCIF 序列；CDR/FR 以设计模板的锚点分段（原生 ADI-98218 取输入 JSON 记录的 CDR 序列切分；h-NbBCII10 以折叠模板的 `X` 位置切分）；一致性由 Biopython `PairwiseAligner`（global，match=2/mismatch=-1/gap open=-10/extend=-0.5）计算。

**文件路径**：
- 生成 A：`/data1/cyx/CD3-VHH/3_small_generate_eval_p6000/P12/ADI-98218_seed_10086/seed_44/inference_samples/CD3__ADI-98218_seed_10086__P12_rep0/CD3__ADI-98218_seed_10086__P12_rep0_generated.cif`
- 生成 B：`/data1/cyx/CD3-VHH/3_small_generate_eval_p6000/P123/h-NbBCII10/seed_43/inference_samples/CD3__h-NbBCII10__P123_rep0/CD3__h-NbBCII10__P123_rep0_generated.cif`
- 生成 C：`/data1/cyx/CD3-VHH/3_small_generate_eval_p6000/P123/h-NbBCII10/seed_45/inference_samples/CD3__h-NbBCII10__P123_rep4/CD3__h-NbBCII10__P123_rep4_generated.cif`
- 原生 ADI-98218_seed_10086：`/data1/cyx/CD3-VHH/VHH/ADI-98218_seed_10086/ADI-98218_sample_0.cif`（B1 链；sha256 `0024897e510a4e4aa71c0797962b5f16b8c45d85f838196a32ee1733388e0904`）
- 原生 h-NbBCII10：`/data1/cyx/CD3-VHH/VHH/h-NbBCII10/mzb1_7AAH__h-NbBCII10_cdr123.cif.zst`（H 链；CDR 折叠）
