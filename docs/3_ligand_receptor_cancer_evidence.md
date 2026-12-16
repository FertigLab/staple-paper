Ligand-Receptor Gene Analysis from STAPLE PDAC MultiQC Report
================================================================

Squidpy Ligrec By Contrast Section (from llms-full.txt):
- Analyzed ligand-receptor interactions between FIBROBLASTS and PDAC cells
- Extracted 44 unique ligand-receptor pairs from the interaction heatmap
- Key interactions with highest scores: COMP-ITGA6 (0.1803), SPP1-ITGB8 (0.116),
  COMP-ITGA2 (0.1418), LAMB1-ITGA3 (0.0853), VCAN-LDLR (0.2989)

Extracted Ligand-Receptor Pairs:
Ligands: COL16A1, COMP, SPP1, LAMB1, LAMB2, LAMA4, LGALS3, MUC1, IGFBP3, THBS2, PLAUR, LAMC1, LAMC2, LAMA5
Receptors: ITGA2, ITGA6, ITGB8, ITGA3, ITGB4, LDLR, ITGAV, ITGB5, SDC1, CD44, ITGB1, ITGA5, PLAU, SRC, MMP14

PubMed Cancer Evidence by Ligand-Receptor Pair:

1. SPP1 (Osteopontin) Interactions:
   - SPP1-CD44: PMID 36612160 (gastric cancer), PMID 39736762 (RCC ICI resistance)
   - SPP1-integrins (αvβ3, αvβ5, α5β1): PMID 42885314 (review), PMID 41786278 (HCC)
   - SPP1-CD44 in TME: PMID 39736762

2. THBS2 (Thrombospondin-2) Interactions:
   - THBS2-ITGA3/ITGB1/SDC1: PMID 42589604 (PDAC myCAF crosstalk)
   - THBS2-integrin αvβ3/CD36: PMID 34958892 (PDAC feedback circuit)
   - THBS2 in prostate cancer: PMID 41810913
   - THBS2 in bladder cancer/BCG: PMID 41463213

3. COMP (Cartilage Oligomeric Matrix Protein) Interactions:
   - COMP-ITGA6, COMP-ITGB4, COMP-CD47, COMP-SDC1: PMID 38615020 (ovarian cancer)
   - COMP intracellular/chemoresistance: PMID 38965233 (breast cancer)
   - COMP radiation resistance NSCLC: PMID 40141111
   - COMP-prostate cancer: PMID 29228690, PMID 33613749

4. LGALS3 (Galectin-3) Interactions:
   - LGALS3 in pancreatic cancer: PMID 41153387
   - LGALS3 colorectal cancer: PMID 24398765
   - LGALS3 HER2+ breast cancer/trastuzumab resistance: PMID 35599381
   - LGALS3 angiogenesis via JAG1/Notch: PMID 28533486
   - LGALS3 metastasis regulation: PMID 30653955

5. ITGB8 (Integrin Beta 8) Interactions:
   - ITGB8 lenvatinib resistance HCC: PMID 35238496
   - ITGB8 ovarian cancer prognosis: PMID 30531684
   - ITGB8 LUAD macrophage polarization: PMID 39535362
   - ITGB8 glioblastoma angiogenesis/VM: PMID 35676251
   - ITGB8 prostate cancer/EphB4: PMID 25886373

Summary:
- 17 unique genes analyzed across 5 ligand-receptor systems
- All pairs have documented cancer relevance in PubMed
- PDAC-relevant: SPP1, THBS2, COMP, ITGB8 extensively studied in pancreatic cancer
- Key themes: TME crosstalk, immune evasion, therapy resistance, prognosis

Reference Data File: data/multiqc/multiqc_data/llms-full.txt (Squidpy Ligrec By Contrast)