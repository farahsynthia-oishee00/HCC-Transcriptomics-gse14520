# Transcriptomic Profiling of Hepatocellular Carcinoma (GSE14520)

## Overview
This project analyzes gene expression differences between Hepatocellular Carcinoma (HCC) and healthy adjacent liver tissue using the public NCBI GEO dataset **GSE14520** (`214` matched patients; `428` total samples). As a medical graduate interested in bioinformatics and clinical pharmacology, I built this R pipeline to find key genes driving tumor growth, see which normal liver functions are lost, check survival outcomes, and examine how HCC affects drug-metabolizing enzymes- covering 13,050 tested genes (322 DEGs at |log2FC| > 1.5 and FDR < 0.05), 169 enriched GO biological processes, unadjusted median-split overall survival (PTTG1), within-cohort ROC checks (PTTG1 vs. CYP1A2), and candidate cancer/drug-metabolism gene profiling (CYP3A4, CYP2B6, and ESR1).

---

## Methods Summary
1. **Data Matching:** Downloaded expression and clinical data from GSE14520 (`GPL3921` platform) and matched each patient's tumor sample with their own adjacent non-tumor liver tissue (`214` complete pairs).
2. **Differential Gene Expression (`limma`):** Used a paired design (`~ patient + group`) to control for differences between individual patients. Genes with `|log2FC| > 1.5` and adjusted `P-value (FDR) < 0.05` were marked as significant.
3. **Pathway Analysis (`clusterProfiler`):** Checked which Gene Ontology (GO) biological processes were affected using all mapped genes on the microarray as the background.
4. **Survival & Diagnostic Checks (`survival`, `pROC`):** Tested overall survival for `PTTG1` using a simple median split without cherry-picking cutoffs, and evaluated diagnostic accuracy using ROC curves.

---

## Results & Clinical Interpretation

### Figure 1: Differential Gene Expression (Volcano Plot)
![Volcano Plot](Figure1_Volcano_Plot.png)

* **Clinical & Biological Meaning:** This plot shows two clear patterns across the 214 paired samples. On the left, structural and immune-related genes (`ECM1`, `VIPR1`, `CXCL14`, `STAB2`, `FCN2`, `FCN3`) are strongly downregulated. Losing these genes weakens tissue structure and local immune defense, making it easier for cancer cells to invade and spread (**metastasis**). At the same time, key liver enzymes (`CYP1A2`, `LCAT`) drop sharply, which reduces the liver's ability to clear toxins and process fats, leading to poor liver function and a **worse prognosis**. On the right, genes involved in cell division and protein production (`PTTG1`, `KPNA2`, `RACGAP1`, `CCT3`) are highly upregulated, driving fast **tumor growth**.
* **Pharmacological Meaning:** Separating the genes that drive tumor growth from the metabolic genes that get turned off helps identify potential drug targets while warning us about reduced liver metabolism.

---

### Figure 2: Paired Expression Heatmap of Top 30 Genes
![Top 30 DEGs Heatmap](Figure2_Heatmap.png)

* **Clinical & Biological Meaning:** The columns are arranged by **paired patient ID**, meaning each patient's normal tissue is placed right next to their tumor tissue. The alternating red-and-blue vertical stripes show that almost every patient experiences the exact same shift from healthy liver to tumor, even though patients differ clinically. Normal liver genes (`ECM1`, `VIPR1`, `CXCL14`, `LCAT`) consistently drop in the tumor, while cell-division genes (`KPNA2`, `PTTG1`, `RRM2`, `TOP2A`) consistently rise.
* **Pharmacological Meaning:** Because these changes happen reliably across nearly all 214 patients rather than just a few extreme cases, drugs targeting these pathways—and dose adjustments for reduced liver metabolism—could apply broadly to HCC patients.

---

### Figure 3: Enriched GO Biological Processes
![GO Biological Process Enrichment](Figure3_GO_Enrichment.png)

* **Gene-to-Pathway Link & Clinical Meaning:** Looking at the affected biological pathways directly explains the clinical impact of the gene changes in Figures 1 and 2. Specifically, the drop in **`CYP1A2`**, **`CYP3A4`**, **`NAT2`**, **`LCAT`**, and **`ESR1`** leads to a major breakdown in **monocarboxylic acid metabolism**, **small molecule synthesis and breakdown**, **carboxylic acid synthesis**, and **xenobiotic response** (`p.adjust < 1e-10`). Clinically, this shows that cancer cells lose normal liver cell functions, which explains why advanced HCC patients develop liver failure, lipid imbalances, and hormone issues.
* **Pharmacological Meaning:** The heavy disruption in **response to xenobiotic stimulus** means the tumor and surrounding liver tissue have a much lower capacity to break down foreign chemicals and medications. In clinical practice, slower drug breakdown can cause medications to build up in the blood, increasing the risk of **drug toxicity**.

---

### Figure 4: Kaplan-Meier Overall Survival (`PTTG1`)
![Overall Survival by PTTG1 Expression](Figure4_Survival_Curve.png)

* **Clinical & Biological Meaning:** Tumor samples (`210` patients with complete follow-up; 4 were excluded due to missing or zero follow-up time) were split into `High PTTG1` (`n = 105`) and `Low PTTG1` (`n = 105`) groups using the exact **median expression value (~8.0)** without adjusting the cutoff afterward. Although the `High PTTG1` group shows slightly lower survival over 60 months (`17` vs. `23` patients still at risk), the difference is **not statistically significant (`p = 0.35`)**. From a clinical standpoint, this shows a common limitation of using a strict median cutoff: normal liver tissue has a `PTTG1` level around `~4.0`, and tumor-promoting effects may already start above `~6.5`. Using `~8.0` as the cutoff puts patients with moderately high levels (`~6.5–7.9`) into the "Low" group, which blurs the survival difference alongside other clinical factors like liver cirrhosis and tumor stage.
* **Pharmacological Meaning:** Keeping the original median cutoff avoids statistical bias (p-hacking) and gives an honest result. It shows that `PTTG1` with a simple median cutoff cannot predict patient survival on its own, and future studies should test clinically validated cutoffs or combine multiple genes.

---

### Figure 5: Within-Cohort ROC Curve (`PTTG1` vs. `CYP1A2`)
![Within-Cohort ROC Curve](Figure5_ROC_Curve.png)

* **Clinical & Biological Meaning:** The ROC curves show that both **`PTTG1` (`AUC = 0.984`)** and **`CYP1A2` (`AUC = 0.970`)** separate HCC tumor tissue from healthy liver tissue very accurately within this dataset. While Figure 4 showed that `PTTG1` does not predict long-term survival well, its high AUC proves it works very well as a **diagnostic marker** to tell tumor and normal tissue apart. Combining a gene that rises in cancer (`PTTG1`) with one that drops (`CYP1A2`) captures both sides of tumor development.
* **Pharmacological & Clinical Meaning:** Standard blood tests like AFP often miss early-stage liver cancer. Having strong accuracy inside this cohort suggests that testing this two-gene pair on biopsy samples could help confirm cancer in suspicious liver nodules, though it still needs testing in separate patient groups.

---

### Figure 6: Candidate Cancer and Drug-Metabolizing Genes
![Candidate Gene Expression](Figure6_Candidate_Gene_Expression.png)

* **Clinical & Biological Meaning:** This plot compares six cancer-related genes against six liver metabolism genes. On the right, cell-division and DNA-synthesis genes (**`ASPM`**, **`RRM2`**, **`PTTG1`**, **`CCNB1`**, **`PRC1`**, **`KPNA2`**) are strongly upregulated (`log2FC` around `+2.6` to `+3.5`), helping tumor cells divide rapidly. On the left, major liver enzymes and receptors (**`CYP1A2`** at `~ -4.7`, **`NAT2`** at `~ -3.8`, **`CYP2B6`** at `~ -2.6`, **`CYP3A4`** at `~ -2.3`, **`LCAT`**, and **`ESR1`**) are heavily downregulated.
* **Pharmacological Meaning:**
  * **Drug Resistance:** High levels of **`RRM2`** and **`CCNB1`** help cancer cells repair DNA and keep dividing, which can cause resistance to chemotherapy and makes them useful targets for combination treatments.
  * **Drug Clearance & Side Effects:** Sharp drops in **`CYP3A4`**, **`CYP1A2`**, **`CYP2B6`**, and **`NAT2`** mean the liver's drug-processing system is severely weakened. Since **`CYP3A4`** breaks down standard liver cancer drugs like **sorafenib** and **lenvatinib**, lower enzyme levels can slow drug clearance and raise the chance of **serious side effects**, while low **`CYP2B6`** may reduce how well certain prodrugs get activated.

---

## Clinical Context & Limitations
* **Missing Pre-Surgery Drug & Toxin History:** The samples in GSE14520 were collected during primary surgery rather than after chemotherapy. Using a **paired design** (comparing tumor and healthy liver from the same patient) helps control for general body-wide exposures. However, the public dataset does not include patient histories for **prior hepatotoxic medications, herbal remedies, alcohol use, or environmental toxins (like aflatoxins)**. Because these factors can independently change `CYP` and `NAT2` enzyme levels, they remain unmeasured confounders in this analysis.
* **Need for External Validation:** The ROC results reflect performance within this specific cohort (`214` patients) and need to be verified in independent patient cohorts before clinical use.

---

## Files in This Repository
* `Transcriptomic profiling of HCC.R`: Full R script that downloads GSE14520, runs the analysis, and creates all figures and tables.
* `Figure1_Volcano_Plot.png` to `Figure6_Candidate_Gene_Expression.png`: Output plots (`300 dpi`).
* Top_50_DEGs.csv, GO_Enrichment_Results.csv, Candidate_Gene_Results.csv: Result tables.
sessionInfo.txt: R version and package details for reproducibility.
* `Top_50_DEGs.csv`, `GO_Enrichment_Results.csv`, `Candidate_Gene_Results.csv`: Result tables.
*
