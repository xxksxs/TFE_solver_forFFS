# 理论与参考资料

- [AWE、MGAWE、WCAWE 论文索引与公式对应](../optimization/awe-family/paper-reproduction.md)
- [ALPS 理论和实现](../optimization/alps-sweep/README.md)
- [通用 Krylov MOR 中文和英文理论](../optimization/krylov-mor-sweep/README.md)
- [解析端口理论](../optimization/analytic-port/README.md)与 [TFE 理论和设计](../optimization/transfinite-element/README.md)
- [早期项目推导](../history/README.md)

维护中的 TeX 源码和对应 PDF 随专题管理。修改推导时记录版本、编译方式和 PDF 同步状态。第三方参考通过专题页中的出处访问。

## 附件清单

下列 20 件随仓库保留。编号只用于核对文件。日期按报告署期或对应 Git 版本标注，不从 TeX 的 `\today` 反推写作日。2026-12-20 按 `7fb1e312` 工作树核对路径、字节与摘要，并只读检查压缩包和 PDF。除下列明确记录的差异外，各组 TeX 与 PDF 的逐式同步均待核，本轮未重新编译。

| 年代与来源 | 直接打开原件 | 版本和使用边界 |
|---|---|---|
| 2026-05，`13ae3b8`，[早期独立推导](../history/README.md) | [A06 ALPS PDF](../history/alps_fast_sweep_derivation.pdf) · [A07 ALPS TeX](../history/alps_fast_sweep_derivation.tex) · [A08 Krylov TeX](../history/krylov_mor_fast_sweep_principle.tex) | 2026-11 转入历史目录。Krylov 旧根目录 PDF 仅可追溯历史版本。下方中英评审稿另有来源 |
| 2026-05，`13ae3b8`，[ALPS 专题](../optimization/alps-sweep/README.md) | [A09 中文 PDF](../optimization/alps-sweep/theory-cn.pdf) · [A10 中文 TeX](../optimization/alps-sweep/theory-cn.tex) | Lanczos–Padé 评审稿。现行矩阵路径和两项自适应另查[算法说明](../algorithms/alps-adaptive.md) |
| 2026-05，`13ae3b8`，[Krylov MOR 专题](../optimization/krylov-mor-sweep/README.md) | [A15 中文 PDF](../optimization/krylov-mor-sweep/theory-cn.pdf) · [A16 中文 TeX](../optimization/krylov-mor-sweep/theory-cn.tex) · [A17 英文 PDF](../optimization/krylov-mor-sweep/theory.pdf) · [A18 英文 TeX](../optimization/krylov-mor-sweep/theory.tex) | 中英评审稿的章节数和标签序列相符。逐式翻译与各语言编译件仍待复核 |
| 2026-05，`13ae3b8`，[TFE 专题](../optimization/transfinite-element/README.md) | [A19 中文 PDF](../optimization/transfinite-element/tfe-theory-cn.pdf) · [A20 中文 TeX](../optimization/transfinite-element/tfe-theory-cn.tex) | 落地前的显式替换评审稿。区分端口外积与模态替换，按当前算法核对坐标 |
| 2026-05 至 07，[仿射装配](../primitives/fem.md) | [A13 PDF](../optimization/build_affine_system.pdf) · [A14 TeX](../optimization/build_affine_system.tex) | **已确认版本差异**。PDF 在 `7a3a359` 后未随 `c4468f9` 的 ALPS 修订更新，见下文 |
| 2026-07，`c4468f9`，[WCAWE 专题](../optimization/awe-family/wcawe-skill.md) | [A11 中文 PDF](../optimization/awe-family/wcawe-theory-cn.pdf) · [A12 中文 TeX](../optimization/awe-family/wcawe-theory-cn.tex) | 依据 Slone、Lee 与 Lee（2003）的推导。现行递推及保护见[实现核对入口](../optimization/awe-family/wcawe-implementation-skill.md#现行递推核对入口) |
| 2026-11-25，[两档 WCAWE 对照](../changes/2026-11-25-wcawe-project-summary.md) | [A01 LaTeX 源包](../changes/2026-11-25-wcawe-project-summary/WCAWE-project-summary-LaTeX.zip) · [A02 报告 PDF](../changes/2026-11-25-wcawe-project-summary/WCAWE-project-summary.pdf) · [A03 幅值图](../changes/2026-11-25-wcawe-project-summary/figures/s_parameter_magnitudes.pdf) · [A04 相对偏差图](../changes/2026-11-25-wcawe-project-summary/figures/s_parameter_relative_deviation.pdf) · [A05 报告 TeX](../changes/2026-11-25-wcawe-project-summary/report.tex) | A01 内的三份文件与 A03、A04、A05 分别逐字节相同。该批为 S11、S21 幅值对照，不能用来证明完整四端口结果 |

### 仿射装配附件的版本差异

A13 第 8–9 页描述质量矩阵主导的单边 Krylov 投影，第 9 页注明没有显式构造 Lanczos 三对角矩阵。A14 [第 613 行](../optimization/build_affine_system.tex#L613)已把这段列为早期记录，并在[后续小节](../optimization/build_affine_system.tex#L734-L755)加入双边 Lanczos–Padé 和端口一阶线性化。引用时注明具体版本。当前实现另查[旧版双边路径](../optimization/alps-sweep/README.md#旧版双边-padé-路径)和[固定 Block ALPS](../optimization/alps-sweep/README.md#固定-block-alps-的矩阵路径)。
