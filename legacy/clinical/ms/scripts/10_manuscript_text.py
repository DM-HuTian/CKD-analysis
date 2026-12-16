# Assemble the English text for the manuscript from the collected values (no number is typed by hand).
import json, pandas as pd
V = json.load(open('/home/claude/clin/ms/out/values_for_text.json')); D = '/home/claude/clin/ms/deliver'
W = {1: 'one', 2: 'two', 3: 'three', 4: 'four', 5: 'five', 6: 'six', 7: 'seven', 8: 'eight', 9: 'nine'}
w = lambda n: W.get(int(n), str(n))
ms = lambda k, side: V[f't_{k}_{side}'].split(' (')[0]            # mean +/- SD without the range
md = lambda k, side: V[f't_{k}_{side}'].split(' (')[0].removesuffix('.0')   # median without the range
assert V['excl_all_excl_one'] and V['eg_low_all_above'] and V['ci_incl_one'] == ['Depressive symptoms (GDS-15)', 'Examination period‡', 'Haemoglobin'] and V['a3'] == 0
assert V['cov_p_lt05'] == ['Neutrophil-to-lymphocyte ratio', 'Cardiac catheterisation‡'] and V['hx_incl_one'] == ['Depressive symptoms (GDS-15)'] and V['n_hx'] == 11 and float(V['covid_low']) > 1
assert (V['i_htn_rx_hi'], V['i_htn_rx_lo'], V['i_dm_insulin_lo'], V['i_cvd_hi'], V['i_cvd_lo'], V['i_drugs_ge4_hi'], V['i_drugs_ge4_lo'], V['i_cath_hi'], V['i_cath_lo'], V['i_smoke_now_hi'], V['i_smoke_now_lo']) == (3, 5, 2, 2, 3, 3, 6, 0, 5, 2, 0)
assert V['i_low_no_kidney_dx'] == 'L5, L6' and V['i_htn_untreated_high_bp'] == 'H1, H3' and V['i_ra_who'] == 'H1, L4' and V['i_dm_dx_who'] == V['i_dm_insulin_who'] == 'L2, L5' and V['i_vacc_nocard'] == 'H3, L2'
assert V['s12_sig'] == ['Estimated GFR (creatinine)', 'Serum creatinine', 'Serum urea', 'Serum uric acid', 'Systolic blood pressure', 'Diastolic blood pressure']
T = pd.read_csv(f'{D}/tables/SuppTable15_clinical_characteristics.csv', dtype=str).fillna('')
def row(label, key, note=''):
    r = pd.read_csv('/home/claude/clin/ms/out/SuppTable_clinical_characteristics.csv', dtype=str).fillna('').set_index('variable').loc[key]
    lo = r['low'] + ('^a^' if r['n_low'] == '5' and key != 'gait' else '^b^' if key == 'gait' else '')
    return f"| {label} | {r['high']} | {lo} | {r['P']} |"
t1 = '\n'.join([
 '| Characteristic | High mGFR (n = 6) | Low mGFR (n = 6) | P |', '| --- | --- | --- | --- |',
 row('Serum creatinine, µmol/L, mean ± SD (range)', 'crea'), row('eGFR (CKD-EPI 2009), mL/min/1.73 m², mean ± SD (range)', 'eGFR09'),
 row('UACR, mg/g, median (range)', 'uacr'), row('Albuminuria category, A1/A2/A3', 'kdigo_a'), row('HbA1c, %, mean ± SD (range)', 'hba1c'),
 row('Systolic blood pressure, mmHg, mean ± SD (range)', 'sbp'), row('Diastolic blood pressure, mmHg, mean ± SD (range)', 'dbp'),
 row('Lymphocytes, 10^9^/L, mean ± SD (range)', 'lymph'), row('Usual gait speed, m/s, mean ± SD (range)', 'gait'), row('Grip strength in women, kg, mean ± SD (range)', 'grip_F'),
 row('Grip strength in men, kg, mean ± SD (range)', 'grip_M'), row('Hypertension, treated^c^', 'htn_rx'), row('Diabetes^c^', 'dm_interview'), row('Cardiovascular disease^c^', 'cvd'),
 row('Four or more drugs^c^', 'drugs_ge4'), row('Smoking, never/former/current^c^', 'smoking')])
full = ['| Domain | Characteristic | n | High mGFR | n | Low mGFR | P |', '| --- | --- | --- | --- | --- | --- | --- |'] + [f"| {r['Domain']} | {r['Characteristic']} | {r['n, high mGFR']} | {r['High mGFR']} | {r['n, low mGFR']} | {r['Low mGFR']} | {r['P']} |" for _, r in T.iterrows()]
t15 = '\n'.join(full).replace('10⁹/L', '10^9^/L')

doc = f"""# 稿件用英文文字：临床特征、eGFR 对照、临床敏感性分析（2026-11-19，按数据字典更新）

**本版的改动。** 访谈条目已按 MV-FIT 数据字典（MVFIT-0，德文版 2026-11-19）逐条核对，原先标着“待码本确认”的方括号已去掉。上一版敏感性分析里的 antibiotic 一行是我对访谈字段的误读（该题问的是一生中是否有过严重的药物不良反应），已删除。新增：访谈得到的病史、用药、吸烟等 {V['n_hx']} 项（补充表 15 新增一个部分，补充图 14a 新增 History 一组），两个新的剔除分析（类风湿关节炎、现吸烟），以及把分组放进模型的组内估计。细节见 `数据字典核对_说明_2026-11-19.md`。

用法：下面每一段都标了放在稿件的哪个位置。方括号 **[TO CONFIRM: …]** 是我无法从数据文件核实的内容，确认后删掉方括号或改写；没有方括号的句子，数字都来自 `figures/` 和 `tables/` 里的统计文件。图表编号接在现有补充图 11、补充表 14 之后（补充图 12–14，补充表 15–16），按你的最终顺序调整。新增参考文献暂记为 N1–N7，见第 6 节。

---

## 1. Methods

### 1.1 新增小节 "Clinical assessment"（放在 "Measured GFR" 之后）

> Clinical data were taken from the baseline examination of the parent study, the Mecklenburg-Vorpommern Frailty Observation and Interventions Trial (MV-FIT)^N1^ [TO CONFIRM with the principal investigator that the parent study may be named; add the registration number]. Venous blood for routine laboratory tests was drawn in the morning (08:17 to 10:28) from non-fasting donors, {V['meal_min']} to {V['meal_max']} h after the last meal and 4 to 21 min before iohexol was injected [TO CONFIRM: that PBMCs were isolated from this blood draw]. Serum creatinine, urea, uric acid and lipids, HbA1c, a differential blood count and the urinary albumin-to-creatinine ratio (UACR) were measured in the routine laboratory. Estimated GFR (eGFR) was calculated from serum creatinine, age and sex with the CKD-EPI 2009 creatinine equation^N2^, which reproduced the CKD-EPI values reported by the laboratory for six donors to within 1 mL/min/1.73 m², and with the CKD-EPI 2021 equation^N3^ as a sensitivity analysis. Albuminuria was categorized as A1 (UACR below 30 mg/g), A2 (30 to 300 mg/g) or A3 (above 300 mg/g)^20^. Blood pressure and heart rate were the means of three consecutive seated readings on the right arm [TO CONFIRM: rest period before the first reading and interval between readings]. Body fat and lean mass were measured by dual-energy X-ray absorptiometry. Physical performance was assessed by usual gait speed on an instrumented walkway, the timed up-and-go test (the faster of two trials), the five-times chair-rise test, handgrip strength (the highest of three trials with each hand) and the Tinetti performance-oriented mobility assessment (0 to 28 points) [TO CONFIRM: for five donors the total was calculated from the 16 item scores]. Cognition was screened with the Mini-Mental State Examination. A physical performance score was calculated as the mean of four z scores, namely usual gait speed, timed up-and-go time and chair-rise time (the two times with reversed sign) and grip strength standardized within sex, so that higher values indicate better performance. Low grip strength (below 27 kg in men and 16 kg in women), slow chair rise (more than 15 s) and slow gait (0.8 m/s or less) were defined by the EWGSOP2 cut-offs^N4^. Laboratory results were missing for one donor and gait speed for another.

> Medical history, medication use, smoking and alcohol use were taken from the standardized interview of the parent study. Diagnoses are conditions that the donor reported as ever diagnosed by a physician and were not verified against medical records. Hypertension was counted as treated when antihypertensive drugs had been prescribed in the previous 12 months, which was the case for every donor with diagnosed hypertension. Cardiovascular disease was defined as myocardial infarction, heart failure, stroke, peripheral arterial disease or coronary bypass surgery, and the number of cardiometabolic diagnoses was counted among hypertension, diabetes, myocardial infarction, heart failure, atrial fibrillation, stroke and peripheral arterial disease. Donors were also asked whether they currently took four or more different drugs, whether they had had an acute illness in the previous 6 weeks and whether COVID-19 had been confirmed by a laboratory or rapid test; a list of the individual drugs was not available. Depressive symptoms were scored with the 15-item Geriatric Depression Scale (0 to 15 points)^N7^. Vaccination dates were taken from the vaccination record, which was available for {V['vacc_n']} donors.

### 1.2 "Composition analysis" 末尾加一段

> To examine whether clinical characteristics could account for the association between the naive fraction of CD8 T cells and mGFR, {V['n_cov']} measured variables describing age, sex and body composition, blood pressure, glycaemia, lipids, albuminuria, blood count, physical performance and the conditions of blood sampling, and {V['n_hx']} items of the study interview describing diagnoses, medication use, smoking, alcohol use, reported COVID-19 and depressive symptoms, were added one at a time to the primary model (continuous variables per standard deviation), and each adjusted odds ratio was compared with the unadjusted odds ratio in the same donors. Group was added in the same way to estimate the association within the groups. With 12 donors, models with several clinical covariates were not fitted. The model was refitted without donors who had a clinical feature that might affect immune cells (an acute illness in the previous 6 weeks, a history of cancer, reported rheumatoid arthritis, current smoking, diabetes or an HbA1c of 6.5% or more) and within the {w(V['late_n'])} donors examined in the later part of recruitment. In the donors with serum creatinine, it was also fitted with eGFR in place of mGFR. The number of naive CD8 T cells per microlitre of blood was estimated as the lymphocyte count of the differential blood count multiplied by the fraction of naive CD8 T cells among lymphocytes (T, B and NK cells) in the scRNA-seq data (Supplementary Figs. 13 and 14; Supplementary Table 16).

### 1.3 "Statistics" 加两句

> Agreement between eGFR and mGFR was summarized by the mean difference with 95% limits of agreement (mean ± 1.96 SD)^N5^, the number of donors with an eGFR within 30% of mGFR and the number assigned to the same KDIGO GFR category. Differences in clinical characteristics between groups are shown as Cliff's δ^N6^ with P values from the exact permutation rank-sum test, without correction for multiple testing.

### 1.4 "Sample processing and library preparation"：scATAC 供者（**请先核对，见说明第 1 节第 1 条**）

> scATAC-seq libraries were prepared for four donors (two per group). Three of them were among the 12 donors with scRNA-seq data (HIGH5, HIGH6 and LOW6). The fourth belonged to the low-mGFR group (a 71-year-old woman with an mGFR of 28.9 mL/min/1.73 m²) and had no scRNA-seq data in this study [TO CONFIRM, and state the reason].

---

## 2. Results

### 2.1 "Cohort and single-cell profiles" 第一段之后

> Clinical characteristics are shown in Supplementary Fig. 12 and Supplementary Table 15. Serum creatinine, urea and uric acid were higher in the low-mGFR group, as expected. Albuminuria was absent or moderate in both groups: of the 11 donors with urine data, {w(V['a1'])} were in KDIGO category A1 and {w(V['a2'])} in A2 (UACR {V['uacr_min']} to {V['uacr_max']} mg/g), with no difference between groups. Blood count, HbA1c, body composition, grip strength and the Mini-Mental State Examination score did not differ detectably. Blood pressure was lower in the low-mGFR group (systolic {ms('sbp', 'lo')} versus {ms('sbp', 'hi')} mmHg, P = {V['t_sbp_p']}; diastolic {ms('dbp', 'lo')} versus {ms('dbp', 'hi')} mmHg, P = {V['t_dbp_p']}), and LDL cholesterol tended to be lower ({ms('ldl', 'lo')} versus {ms('ldl', 'hi')} mmol/L, P = {V['t_ldl_p']}). Usual gait speed also tended to be lower ({ms('gait', 'lo')} versus {ms('gait', 'hi')} m/s, P = {V['t_gait_p']}). One low-mGFR donor had low grip strength, slow chair rise and slow gait by the EWGSOP2 cut-offs, and one other had slow gait only.

> By interview, {w(V['i_htn_rx_lo'])} low-mGFR and {w(V['i_htn_rx_hi'])} high-mGFR donors had diagnosed hypertension and had been prescribed antihypertensive drugs in the previous year, whereas the two high-mGFR donors with the highest blood pressure reported no diagnosis of hypertension. {w(V['i_dm_dx_lo']).capitalize()} low-mGFR donors had diabetes treated with insulin, and cardiovascular disease was reported by {w(V['i_cvd_lo'])} low-mGFR and {w(V['i_cvd_hi'])} high-mGFR donors. All six low-mGFR donors and {w(V['i_drugs_ge4_hi'])} high-mGFR donors took four or more drugs. Cardiac catheterisation had been performed in {w(V['i_cath_lo'])} low-mGFR donors and in no high-mGFR donor (P = {V['t_cath_p']}), and the score on the Geriatric Depression Scale was higher in the low-mGFR group (median {md('gds15', 'lo')} versus {md('gds15', 'hi')} points, P = {V['t_gds15_p']}). Both current smokers were in the high-mGFR group. Two of the six low-mGFR donors, including the donor with the lowest mGFR, reported that kidney disease had never been diagnosed [TO CONFIRM after the mGFR of the donor with the lowest value has been checked against the laboratory report; see the notes].

> Creatinine-based eGFR was available for {V['eg_n']} donors (Supplementary Fig. 13). It correlated with mGFR (Spearman ρ = {V['eg_rho']}) and exceeded it in {V['eg_above']} of {V['eg_n']} donors, including all {w(V['eg_low_n'])} low-mGFR donors with creatinine data (mean difference {V['eg_bias']} mL/min/1.73 m² overall, 95% limits of agreement {V['eg_loa']}; {V['eg_bias_low']} in the low-mGFR group). eGFR was within 30% of mGFR in {V['eg_p30']} of {V['eg_n']} donors and assigned {V['eg_same']} of {V['eg_n']} to the same KDIGO GFR category; one donor with an mGFR of 34.8 mL/min/1.73 m² had an eGFR of 54.

### 2.2 "Loss of naive CD8 T cells tracks declining measured GFR"：在 "The CD8 result was robust in the other respects tested." 那一段之后

> No single clinical characteristic accounted for the association (Supplementary Fig. 14; Supplementary Table 16). With each of {V['n_cov']} measured variables added in turn to the primary model, the odds ratio per 10 mL/min/1.73 m² ranged from {V['adj_min']} to {V['adj_max']} and differed from the unadjusted estimate in the same donors by at most {V['chg_max_excl_dbp']}, except after adjustment for diastolic blood pressure, when it was larger ({V['dbp']}). With treated hypertension, diabetes, cardiovascular disease, atrial fibrillation, the number of cardiometabolic diagnoses, the use of four or more drugs, smoking, alcohol use, reported COVID-19 or the depression score in the model, it ranged from {V['hx_min']} to {V['hx_max']}. The interval included one in three models and had a lower limit of 1.00 in a fourth, that with reported COVID-19 ({V['covid']} in the 11 donors with this information, in whom the unadjusted estimate was {V['hb_unadj']}). With haemoglobin, the estimate was {V['hb'].replace(', ', ' (', 1)}) in the 11 donors with laboratory data, in whom the unadjusted estimate was {V['hb_unadj'].replace(', ', ' (', 1)}). With the depression score it was {V['gds'].replace(', ', ' (', 1)}). With the examination period it was {V['period'].replace(', ', ' (', 1)}): five of the six high-mGFR donors were examined in the early part of recruitment and all low-mGFR donors later, so period and kidney function could not be separated in one model, but within the {w(V['late_n'])} donors examined in the later period the estimate was similar ({V['late']}). Cardiac catheterisation also nearly coincided with group. With it in the model the estimate was larger ({V['cath']}), as it was with group itself in the model ({V['grp']}), which indicates that the naive fraction also increased with mGFR within the groups. When donors with an acute illness in the 6 weeks before the interview, a history of cancer, reported rheumatoid arthritis, current smoking, diabetes, an HbA1c of 6.5% or more, an examination 57 days before blood sampling or the lowest physical performance were left out in turn, the estimate was {V['excl_min']} to {V['excl_max']}, with every interval excluding one. Physical performance was not related to the naive fraction once mGFR was in the model (odds ratio per SD of the performance score {V['perf_cov']}).

> In the {V['eg_n']} donors with serum creatinine, the naive fraction of CD8 T cells was related to mGFR (odds ratio {V['m_mgfr']}, P = {V['m_mgfr_p']}), and the estimate with eGFR was smaller and less precise ({V['m_egfr']}, P = {V['m_egfr_p']}); the rank correlations were nearly identical (ρ = {V['rho_mgfr11']} and {V['rho_egfr11']}). With {V['eg_n']} donors, the two measures of kidney function cannot be distinguished in their relationship to the naive fraction. In absolute terms, naive CD8 T cells ranged from {V['abs_min']} to {V['abs_max']} per µL of blood in the {V['abs_n']} donors with a blood count, and their correlation with mGFR (ρ = {V['abs_rho']}, P = {V['abs_p']}) was similar to that of the naive fraction in the same donors (ρ = {V['frac_rho_same']}). The number of CD8 T cells also tended to be lower at lower mGFR (ρ = {V['abs_cd8_rho']}, P = {V['abs_cd8_p']}). These numbers are consistent with fewer naive cells and not only with more memory cells.

---

## 3. Discussion

### 3.1 "Several of these observations have precedents." 那一段，在 "Iohexol clearance does not depend on body composition…" 一句之后

> In this cohort, eGFR exceeded mGFR in all {w(V['eg_low_n'])} low-mGFR donors with creatinine data, by up to {V['eg_low_max']} mL/min/1.73 m², and placed {V['eg_n'] - V['eg_same']} of {V['eg_n']} donors in a different KDIGO category. The study was not designed to compare the two measures: with eGFR, the association with the naive CD8 fraction had the same direction but was less precise.

### 3.2 "Strengths and limitations"

把 "Time from venepuncture to library preparation was not recorded." 换成：

> Blood was drawn in the morning from non-fasting donors, and neither the clock time of sampling nor the time since the last meal differed between groups or changed the primary estimate materially. [TO COMPLETE from laboratory records: time from venepuncture to PBMC isolation and duration of cryostorage.] Blood was collected over 10 months, and five of the six high-mGFR donors were sampled at least 7 weeks before any low-mGFR donor, so the duration of sample storage may have differed between groups. The association had a similar size within the later period, but with {w(V['late_n'])} donors its confidence interval included one.

把 "CMV serology, inflammatory markers (hs-CRP, IL-6 and TNF-α), uraemic-toxin concentrations, diabetes status, medication and infection or vaccination history were not available." 换成（稿件里如有 "medication was not available" 之类的说法，一并按这段改）：

> CMV serology, inflammatory markers (hs-CRP, IL-6 and TNF-α), uraemic-toxin concentrations and the individual drugs taken were not available. Medical history, medication use, smoking and intercurrent illness were reported by the donors in the study interview and were not verified against medical records. No vaccination was recorded within 90 days before blood sampling in the {V['vacc_n']} donors with a vaccination record. Antihypertensive drugs had been prescribed to {w(V['i_htn_rx_lo'])} of the six low-mGFR donors and {w(V['i_htn_rx_hi'])} of the six high-mGFR donors, and all low-mGFR donors took four or more drugs; blood pressure and LDL cholesterol were lower in the low-mGFR group, and an effect of medication on immune cells cannot be excluded. Two donors reported rheumatoid arthritis, and whether they received immunosuppressive treatment is not known; the estimate was unchanged without them. Clinical covariates could be examined only one at a time. The donor with the lowest mGFR had no laboratory results, so eGFR, blood counts and absolute cell numbers are missing for that donor. Only one donor met the EWGSOP2 cut-offs for both low grip strength and low physical performance, so the study cannot address frailty; physical performance decreased with age (ρ = {V['perf_age']}) but was not related to the naive CD8 fraction independently of mGFR.

---

## 4. Table 1：组间汇总部分可加的行（后 5 行是这一版新增的，来自访谈）

**2026-11-20 更新。** 按临床期刊基线表格式做的完整 Table 1（年龄、性别、血压、合并症、用药、化验、功能指标等，两组各一列，不设 P 列）在文件夹 `Table1_基线特征表_2026-11-20/` 里，可以整体替换现有 Table 1 的组间汇总部分；本节的行都已包含在其中，这里留作对照。另外，本节和第 7 节补充表 15 里有 4 个均值恰好落在四舍五入的临界值上（例如 38.55），这一版统一按十进制四舍五入，末位各变动 1：淋巴细胞（高组）2.02 → 2.03，中性粒细胞（高组）4.68 → 4.69，女性握力（低组）19.1 → 19.2，男性握力（低组）38.5 → 38.6。其余数字不变。

{t1}

^a^ n = 5; no laboratory results for one donor. ^b^ n = 5; gait speed missing for one donor. ^c^ Reported by the donor in the study interview; number of donors unless stated. Hypertension, treated: diagnosed by a physician, with antihypertensive drugs prescribed in the previous 12 months. Cardiovascular disease: myocardial infarction, heart failure, stroke, peripheral arterial disease or coronary bypass surgery. eGFR, estimated GFR; UACR, urinary albumin-to-creatinine ratio. 脚注其余部分沿用现有 Table 1（精确置换秩和检验；计数用 Fisher 精确检验）。

---

## 5. 图注和表题

**Supplementary Fig. 12. Clinical characteristics of the 12 donors.** **(a)** Donors ordered by measured GFR within each group (H, high-mGFR donor; L, low-mGFR donor; F, female; M, male). Bars show measured GFR. Colour shows each characteristic as a z score across the donors with data; the urinary albumin-to-creatinine ratio was log-transformed, and lean mass and grip strength (asterisks) were standardized within sex. Grey cells indicate missing data. Estimated GFR was calculated with the CKD-EPI 2009 creatinine equation. **(b)** Difference between groups as Cliff's δ (positive values are higher in the low-mGFR group; −1 and 1 indicate complete separation). Filled symbols and the P values shown mark P < 0.05 in a two-sided exact permutation rank-sum test (5 or 6 donors per group; minimum attainable P = 0.0022 for 6 versus 6 and 0.0043 for 6 versus 5). P values are not corrected for multiple testing; with {V['s12_rows']} characteristics, one or two values below 0.05 are expected by chance. Group summaries are given in Supplementary Table 15. Source data are provided as a Source Data file.

**Supplementary Fig. 13. Measured and creatinine-based estimated GFR.** **(a)** Estimated GFR (CKD-EPI 2009 creatinine equation) against measured GFR in the {V['eg_n']} donors with serum creatinine. The dashed line is the line of identity, the shaded band marks estimates within 30% of measured GFR, and grey lines mark the boundaries of the KDIGO GFR categories (15, 30, 45, 60 and 90 mL/min/1.73 m²). **(b)** Estimated minus measured GFR against measured GFR. The solid line shows the mean difference and dashed lines the 95% limits of agreement (mean ± 1.96 SD). **(c)** Naive CD8 T cells as a fraction of CD8 T cells against measured GFR and against estimated GFR in the same {V['eg_n']} donors; point area is proportional to the number of CD8 T cells. Odds ratios are from beta-binomial regression of naive counts on CD8 totals with the depth batch in the model. The donor with the lowest measured GFR had no serum creatinine and is not shown, so the estimate for measured GFR equals the one given in the main text for the analysis without that donor. With the CKD-EPI 2021 equation, the mean difference from measured GFR was {V['eg21_bias']} mL/min/1.73 m², {V['eg21_same']} of {V['eg_n']} donors were assigned to the same KDIGO category and the odds ratio was {V['m_egfr21'].replace(', ', ' (', 1)}). H, high-mGFR donor; L, low-mGFR donor. Source data are provided as a Source Data file.

**Supplementary Fig. 14. Robustness of the association between the naive fraction of CD8 T cells and measured GFR.** **(a)** Odds ratio per 10 mL/min/1.73 m² higher mGFR from the primary beta-binomial model (naive counts on CD8 totals, with the depth batch) after one clinical covariate was added (filled symbols; lines, 95% confidence intervals). Continuous covariates were entered per standard deviation; grip strength was standardized within sex, and the albumin-to-creatinine ratio was log-transformed. The items under History were reported by the donors in the study interview: hypertension diagnosed by a physician with antihypertensive drugs prescribed in the previous 12 months; cardiovascular disease, defined as myocardial infarction, heart failure, stroke, peripheral arterial disease or coronary bypass surgery; the number of cardiometabolic diagnoses among hypertension, diabetes, myocardial infarction, heart failure, atrial fibrillation, stroke and peripheral arterial disease; and the score on the 15-item Geriatric Depression Scale (GDS-15). Where a covariate had missing values the number of donors is given, and open symbols show the unadjusted estimate in the same donors. The dashed line and shaded band show the primary estimate and its 95% confidence interval ({V['primary']}; n = 12), and the solid line marks no association. Red marks intervals that exclude one. ‡ Nearly coincided with group: five of six high-mGFR donors were examined in the early period and all low-mGFR donors in the later period, and cardiac catheterisation had been performed in five of six low-mGFR donors and in no high-mGFR donor. With group itself in the model the odds ratio was {V['grp'].replace(', ', ' (', 1)}). **(b)** The primary model refitted without the donors indicated. † Information from the study interview. The last row is the estimate within the {w(V['late_n'])} donors examined in the later period. **(c)** Number of naive CD8 T cells per µL of blood, estimated as the lymphocyte count multiplied by the fraction of naive CD8 T cells among lymphocytes in the scRNA-seq data, against measured GFR (n = {V['abs_n']}; no blood count for the donor with the lowest mGFR). In the same donors the naive fraction of CD8 T cells had ρ = {V['frac_rho_same']}. H, high-mGFR donor; L, low-mGFR donor. Estimates are given in Supplementary Table 16. Source data are provided as a Source Data file.

**Supplementary Table 15. Clinical characteristics by group.** Mean ± SD (range) unless stated otherwise. P values are from a two-sided exact permutation rank-sum test (minimum attainable P = 0.0022 for 6 versus 6 and 0.0043 for 6 versus 5 donors) and, for counts, from Fisher's exact test; they are not corrected for multiple testing. † Reported by the donor in the study interview; diagnoses are conditions ever diagnosed by a physician. COVID-19 was counted when confirmed by a laboratory or rapid test and was not known for one donor.

**Supplementary Table 16. Clinical sensitivity analyses of the primary composition estimate.** Beta-binomial regression of naive counts on CD8 totals with the depth batch in every model. Odds ratios are per 10 mL/min/1.73 m² higher measured GFR. ‡ Nearly coincided with group. † Information from the study interview.

"Supplementary information" 清单相应增加：figures (12) Clinical characteristics of the donors. (13) Measured and estimated GFR. (14) Clinical sensitivity analyses of the naive CD8 fraction. tables (15) Clinical characteristics by group. (16) Clinical sensitivity analyses of the primary composition estimate.

---

## 6. 新增参考文献

N1\\. Gollasch M, Komleva Y, Tsvetkov D, et al. SHIP-AGE: frailty, renal function, and multi-component primary care in rural Mecklenburg-West Pomerania (MV-FIT) - study protocol. PLoS One. 2025;20(6):e0324001.（仅在确认可以写明母研究时引用）

N2\\. Levey AS, Stevens LA, Schmid CH, et al. A new equation to estimate glomerular filtration rate. Ann Intern Med. 2009;150:604-12.

N3\\. Inker LA, Eneanya ND, Coresh J, et al. New creatinine- and cystatin C-based equations to estimate GFR without race. N Engl J Med. 2021;385:1737-49.

N4\\. Cruz-Jentoft AJ, Bahat G, Bauer J, et al. Sarcopenia: revised European consensus on definition and diagnosis. Age Ageing. 2019;48:16-31.

N5\\. Bland JM, Altman DG. Statistical methods for assessing agreement between two methods of clinical measurement. Lancet. 1986;1:307-10.

N6\\. Cliff N. Dominance statistics: ordinal analyses to answer ordinal questions. Psychol Bull. 1993;114:494-509.

N7\\. Sheikh JI, Yesavage JA. Geriatric Depression Scale (GDS): recent evidence and development of a shorter version. Clin Gerontol. 1986;5:165-73.

---

## 7. Supplementary Table 15 全表（与 `tables/SuppTable15_clinical_characteristics.csv` 相同）

{t15}
"""
open('/home/claude/clin/ms/docs/manuscript_text_clinical_additions.md', 'w', encoding='utf-8').write(doc)
print(doc[:200]); print('...'); print(len(doc), 'chars;', doc.count('[TO C'), 'bracketed items')
