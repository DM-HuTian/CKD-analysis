# Table 1 documents: content file for the Word document, the delivered CSV and the Markdown notes (Chinese notes, English table, English notes for review).
# Footnote symbols are assigned here, in the order in which the footnotes are first cited in the table.
import json, re, os, pandas as pd
OUT = '/home/claude/clin/ms/out'; DEL = '/home/claude/clin/ms/deliver_t1'; os.makedirs(DEL, exist_ok=True)
T = pd.read_csv(f'{OUT}/Table1_baseline_characteristics.csv', dtype=str, keep_default_na=False)
SYM = ['*', '†', '‡', '§', '¶', '‖', '**', '††', '‡‡', '§§']
FN = {
 'general': 'Plus–minus values are means ± SD and are followed by the range in parentheses; where indicated, the median and range are given instead. Counts are numbers of participants; percentages are not shown because each group comprised six participants. The high-mGFR group had a measured GFR of at least 60 mL/min/1.73 m² and the low-mGFR group a measured GFR below 40 mL/min/1.73 m². Data were available for all participants unless otherwise noted. GFR denotes glomerular filtration rate, KDIGO Kidney Disease: Improving Global Outcomes, and mGFR measured GFR.',
 'bmi': 'The body-mass index is the weight in kilograms divided by the square of the height in metres; weight and height were measured.',
 'interview': 'Reported by the participants in the study interview. Smoking status refers to cigarettes. Coexisting conditions are conditions ever diagnosed by a physician or procedures ever performed; cardiovascular disease denotes any of the five conditions listed below it. Antihypertensive drugs denote a prescription in the previous 12 months, insulin and oral glucose-lowering drugs the current treatment of diabetes, and four or more drugs the number of different drugs taken at the time of the interview. Walking aid denotes a cane or wheeled walker, and long-term care grade a care grade assigned under the German long-term care insurance.',
 'mgfr': 'GFR was measured by plasma clearance of iohexol and indexed to a body-surface area of 1.73 m². The KDIGO GFR categories (in mL/min/1.73 m²) were applied to measured GFR.',
 'lab': 'Laboratory results were not available for one participant in the low-mGFR group; serum, urine and blood-count values in that group are therefore based on five participants. Estimated GFR was calculated from serum creatinine with the 2009 creatinine equation of the Chronic Kidney Disease Epidemiology Collaboration (CKD-EPI).',
 'bp': 'Blood pressure and heart rate are the means of three consecutive seated readings. Pulse-wave velocity was not measured in one participant in the low-mGFR group.',
 'fasting': 'Blood was drawn 1.8 to 4.2 hours after the last meal, so lipid values are non-fasting.',
 'function': 'Gait speed was measured at usual pace and was not available for one participant in the low-mGFR group. The timed up-and-go result is the faster of two trials, and grip strength the highest of three measurements with each hand. Chair-rise time and jump height were measured on a force plate; jump height is the highest of three two-leg jumps and was not available for one participant in each group. Scores on the Tinetti test range from 0 to 28, with higher scores indicating better gait and balance.',
 'dxa': 'Body fat and lean mass were measured by whole-body dual-energy X-ray absorptiometry (DXA). The hip T-score is the lower of the DXA values for the left and right hip and was not available for one participant in the high-mGFR group.',
 'scores': 'Scores on the Mini-Mental State Examination range from 0 to 30, with higher scores indicating better cognitive function. Scores on the 15-item Geriatric Depression Scale range from 0 to 15, with higher scores indicating more depressive symptoms.'}
BY_KEY = {'bmi': 'bmi', 'smoking': 'interview', 'alcohol_4wk': 'interview', 'living_alone': 'interview', 'mGFR': 'mgfr', 'kdigo_g': 'mgfr', 'crea': 'lab', 'eGFR09': 'lab', 'urea': 'lab', 'uric': 'lab', 'uacr': 'lab',
          'kdigo_a': 'lab', 'chol': 'fasting', 'ldl': 'fasting', 'hdl': 'fasting', 'tg': 'fasting', 'walking_aid': 'interview', 'care_level': 'interview'}
BY_SECTION = {'Blood pressure and heart rate': 'bp', 'Coexisting conditions, no.': 'interview', 'Medication, no.': 'interview', 'Laboratory values': 'lab', 'Physical function': 'function',
              'Body composition and bone density': 'dxa', 'Cognition and mood': 'scores'}
order = ['general']; fid = []
for r in T.itertuples():
    k = BY_SECTION.get(r.label) if r.kind == 'section' else BY_KEY.get(r.key)
    if k and k not in order: order.append(k)
    fid.append(k or '')
assert set(order) == set(FN) and len(order) <= len(SYM), (order, set(FN) - set(order))
sym = {k: SYM[i] for i, k in enumerate(order)}
T['footnote'] = [sym.get(k, '') for k in fid]
# facts quoted in the footnotes, checked against the table
g = lambda key: T[T.key == key].iloc[0]
assert all(g(k).n_low == '5' and g(k).n_high == '6' for k in ['crea', 'eGFR09', 'urea', 'uric', 'uacr', 'hgb', 'wbc', 'lymph', 'potassium', 'hba1c', 'chol', 'ldl', 'hdl', 'tg', 'pwv', 'gait'])
assert (g('jump_cm').n_high, g('jump_cm').n_low, g('hip_t').n_high, g('hip_t').n_low) == ('5', '5', '5', '6')
full = T[(T.high != '') & ~T.key.isin(['crea', 'eGFR09', 'urea', 'uric', 'uacr', 'hgb', 'wbc', 'lymph', 'potassium', 'hba1c', 'chol', 'ldl', 'hdl', 'tg', 'pwv', 'gait', 'jump_cm', 'hip_t', 'grip_F', 'grip_M']) & ~T.key.str.startswith('kdigo_a')]
assert (full.n_high == '6').all() and (full.n_low == '6').all()
M = pd.read_csv(f'{OUT}/donor_master.csv'); lab_ok = M.crea.notna(); assert (round(M.meal_h[lab_ok].min(), 1), round(M.meal_h[lab_ok].max(), 1)) == (1.8, 4.2) and (round(M.meal_h.min(), 1), round(M.meal_h.max(), 1)) == (1.8, 4.2)
assert (M.mGFR[M.group == 'HIGH'].min() >= 60) and (M.mGFR[M.group == 'LOW'].max() < 40)
low_bad = M[(M.group == 'LOW') & (M.mGFR < 30)].mGFR.round(1).tolist(); assert sorted(low_bad) == [9.4, 21.7]
W = pd.read_csv('/home/claude/clin/out/MVFIT_clinical_function_wide.csv', usecols=['donor', 'group', 'jump_s2lj_height_max_cm', 'gait_usual_m_s', 'gait_unit_recorded', 'tinetti_total_source', 'dxa_hip_left_t', 'pwv_m_s'])
I = pd.read_csv(f'{OUT}/interview_decoded.csv'); lowest = M.donor[M.mGFR.idxmin()]; assert (W.donor == M.donor).all() and (I.donor == M.donor).all()
assert M.loc[M.donor == lowest, ['crea', 'pwv', 'hgb', 'uacr']].isna().all().all() and W.loc[W.donor == lowest, ['jump_s2lj_height_max_cm', 'pwv_m_s']].isna().all().all() and I.loc[I.donor == lowest, 'kidney_dx'].item() == 0
assert M.pwv.isna().sum() == 1 and M.crea.isna().sum() == 1                                   # pulse-wave velocity and laboratory results are missing only for that participant
gm = W[W.gait_usual_m_s.isna()]; assert len(gm) == 1 and gm.group.item() == 'LOW' and gm.donor.item() != lowest
jm = W[W.jump_s2lj_height_max_cm.isna()]; assert sorted(jm.group) == ['HIGH', 'LOW'] and lowest in jm.donor.values
hm = W[W.dxa_hip_left_t.isna()]; assert len(hm) == 1 and hm.group.item() == 'HIGH'
assert (W.gait_unit_recorded == 'cm/s').sum() == 5 and (W.tinetti_total_source == 'derived').sum() == 5
sig = T[(T.P != '') & (T.P.astype(str) != '1.0') & (pd.to_numeric(T.P, errors='coerce') < 0.05)].key.tolist()
assert sig == ['mGFR', 'kdigo_g', 'crea', 'eGFR09', 'urea', 'uric', 'sbp', 'dbp', 'cath', 'gds15'], sig
assert (g('cath').high, g('cath').low) == ('0', '5') and g('chair5').high.endswith('(4.8 to 11.1)') and g('potassium').low.endswith('to 6.3)')

TITLE = 'Table 1. Baseline characteristics of the participants, according to measured GFR.'
COLS = ['Characteristic', 'High mGFR', 'Low mGFR']; NCOL = '(n = 6)'
sup = lambda s: s.replace('10⁹/L', '10^9^/L')          # superscripts are written ^...^ and turned into real superscripts in each output format
rows = []
for r in T.itertuples():
    rows.append(dict(kind='section' if r.kind == 'section' else ('group' if r.kind == 'group' else 'data'), level=int(r.level), label=sup(r.label), symbol=r.footnote, high=r.high, low=r.low))
NOTES_TITLE = 'Notes for review (not part of the table)'
NOTES = [
 ('Scope', 'The table covers the parameters discussed earlier (blood pressure, body weight, gait speed, timed up-and-go, grip strength, DXA, Tinetti test, jump test and five-times chair rise) and the standard items of a baseline table (age, sex, body size, smoking, kidney function, coexisting conditions, medication and laboratory values). All values were calculated from the MV-FIT baseline export of the 12 participants with the study data dictionary of 19 November 2026. Measured GFR, age, sex and body-mass index are the values already used in the manuscript.', []),
 ('Layout', "The two columns follow the design of the study, with six participants in each group. P values are not shown, as is usual for baseline tables; they were calculated for every row (exact permutation rank-sum test or Fisher's exact test) and are in the accompanying CSV file, so a column can be added. Without correction for multiple testing, P was below 0.05 for the markers of kidney function (by design), systolic and diastolic blood pressure (both lower in the low-mGFR group), previous cardiac catheterisation (none versus five participants) and the depression score.", []),
 ('Missing data', 'The participant with the lowest measured GFR (9.4 mL/min/1.73 m²) has no laboratory results, pulse-wave velocity or jump test. Gait speed is missing for one other participant in the low-mGFR group, and the jump test and the hip DXA scan are each missing for one participant in the high-mGFR group.', []),
 ('Points to check with the study centre', '', [
   'The measured GFR of 9.4 mL/min/1.73 m²: there is no serum creatinine to compare it with, the participant reported that kidney disease had never been diagnosed, and the recorded time of the iohexol injection is later than the recorded end of that examination.',
   'Two participants have a measured GFR below 30 mL/min/1.73 m² (21.7 and 9.4), whereas the published protocol gives a measured GFR of at least 30 as an inclusion criterion. The Methods should state how they came to be included.',
   'Potassium was 6.3 mmol/L in one participant in the low-mGFR group; the export contains no haemolysis index.',
   'One chair-rise time in the high-mGFR group (4.8 s for five rises) is implausibly short.',
   'Gait speed had been entered in cm/s for five participants and was converted to m/s. The Tinetti total was not stored for five participants and was calculated from the item scores.',
   'A fourth blood-pressure reading and stored mean values exist for some participants but are not defined in the dictionary; the table uses readings 1 to 3.',
   'The region of the hip DXA measurement (total hip or femoral neck) is not stated in the export.']),
 ('Not available', 'The coded medication list is defined in the data dictionary but was not part of the export, so renin–angiotensin system inhibitors, diuretics, statins, anticoagulants and immunosuppressive drugs cannot be shown. Ethnicity is not among the exported variables. The self-completed questionnaire is in the export (285 variables) but not in the dictionary; it would be needed for physical activity and a frailty phenotype. C-reactive protein, cystatin C, serum albumin, phosphate, parathyroid hormone and bicarbonate are not among the exported laboratory results, nor is cytomegalovirus serology.', []),
 ('Use in the manuscript', 'Proposed: this table replaces the group summary of the present Table 1; the list of individual participants with the sequencing metrics moves to Supplementary Table 1; and the extended clinical table with P values remains Supplementary Table 15. The limitations paragraph, which states that diabetes status and medication were not available, has to be revised accordingly.', [])]
content = dict(title=TITLE, title_symbol=sym['general'], columns=COLS, column_n=NCOL, rows=rows, footnotes=[[sym[k], FN[k]] for k in order], notes_title=NOTES_TITLE,
               notes=[dict(head=h, text=t, sub=s) for h, t, s in NOTES], footer='Draft for review, 20 November 2026')
json.dump(content, open(f'{OUT}/table1_content.json', 'w', encoding='utf-8'), ensure_ascii=False, indent=1)

# ---- delivered CSV (one line per table row; the printed table shows the columns high_mGFR and low_mGFR only)
C = T.rename(columns={'label': 'characteristic', 'high': 'high_mGFR', 'low': 'low_mGFR', 'all': 'all_participants', 'key': 'variable', 'level': 'indent_level'})
C['row_type'] = C.kind.map({'section': 'section heading', 'group': 'group heading', 'msd': 'mean ± SD (range)', 'med': 'median (range)', 'count': 'number of participants'})
C[['row', 'section', 'characteristic', 'footnote', 'indent_level', 'row_type', 'n_high', 'high_mGFR', 'n_low', 'low_mGFR', 'n_all', 'all_participants', 'P', 'test', 'variable']].to_csv(f'{DEL}/Table1_baseline_characteristics.csv', index=False, encoding='utf-8')

# ---- Markdown: Chinese notes, the table (pandoc pipe table, ready for the manuscript) and the English notes for review
esc = lambda s: s.replace('*', '\\*')
md = lambda s: s.replace('m²', 'm²')
L = ['| Characteristic | High mGFR (n = 6) | Low mGFR (n = 6) |', '|:' + '-' * 54 + '|:' + '-' * 27 + ':|:' + '-' * 27 + ':|']
for r in rows:
    lab = r['label'] + esc(r['symbol'])
    if r['kind'] == 'section': L.append(f'| **{lab}** | | |')
    else: L.append(f"| {'&emsp;' * r['level']}{lab} | {r['high']} | {r['low']} |")
table_md = '\n'.join(L)
foot_md = '\n\n'.join(f'{esc(s)} {t}' for s, t in content['footnotes'])
notes_md = []
for i, n in enumerate(content['notes'], 1):
    notes_md.append(f"{i}. **{n['head']}.** {n['text']}".rstrip())
    notes_md += [f"    {chr(96 + j)}. {t}" for j, t in enumerate(n['sub'], 1)]
notes_md = '\n'.join(notes_md)
V = json.load(open(f'{OUT}/values_for_text.json'))
doc = f"""# Table 1：基线临床特征表（临床期刊格式）及说明（2026-11-20）

对应 Dmitry 邮件的要求：做一张类似 NEJM 论文 Table 1 的基线临床特征表，包含此前讨论过的指标（血压、体重、步速、TUG、握力、DXA、Tinetti、跳跃、五次起坐）和常规临床信息（年龄、性别、血压、合并症等）。

文件夹 `Table1_基线特征表_2026-11-20/` 里的文件：

- `Table1_baseline_characteristics.docx`：英文表、脚注，最后一页是供讨论用的英文说明；可直接发给 Dmitry。
- `Table1_baseline_characteristics.csv`：表中每一行的数值，另有每组有数据的人数、12 人合计一列和 P 值（表里没有印）。
- `Baseline_characteristics_2026-11-20.xlsx`：Excel 版（11 月 20 日补充）。**Data** 表每位参与者一行，列出基线表用到的全部指标（68 列；灰色格是缺失，黄色格是需要核实的数值并带批注，标 [calc.] 的列是公式）；**Table1** 表是分组的基线表本身，每个单元格都是对 Data 表的公式，结果与 Word 版逐格一致。表里只用稿件中的参与者标签，不含研究编号和日期；逐人数据供课题组内部核对用，不是用于发表的版本。
- 本文件：第 2 节是可直接粘进稿件的 Markdown 表，第 3 节是给 Dmitry 的英文说明（与 Word 文件最后一页相同），第 4 节是放进稿件时要一起改的地方。

## 1. 表的做法

1. **内容。** 9 个部分、{int((T.high != '').sum())} 行数据：人口学和体型、肾功能、血压和心率、合并症、用药、化验、体能、体成分和骨密度、认知和情绪。此前讨论过的指标都在表里。
2. **分列。** 高 mGFR 组和低 mGFR 组各一列（各 6 人），与研究设计一致。CSV 里另有 12 人合计一列，需要时可以加上。
3. **不设 P 列。** NEJM 的 Table 1 一般不设 P 列，STROBE 也建议描述性表格不做显著性检验；{int((T.high != '').sum())} 行逐一检验还有多重比较的问题。P 值都已算好放在 CSV 里（连续变量用精确置换秩和检验，计数用 Fisher 精确检验），Dmitry 如果想要可以加一列。未校正 P < 0.05 的只有：肾功能指标（设计如此）、收缩压和舒张压（低组更低）、心导管检查史（0 对 5 人）和 GDS-15 评分。年龄、BMI、性别匹配的 P 值仍保留在正文和图 1b。
4. **只写人数，不写百分比。** 每组只有 6 人，百分比没有意义；有缺失的行在脚注里写明人数。
5. **连续变量写均值 ± 标准差（范围）**，与稿件现有 Table 1 一致；偏态变量和量表评分写中位数（范围）。单位和拼写沿用稿件。
6. **定义。** mGFR、年龄、性别、BMI 用稿件现有数值；合并症和用药来自研究访谈（参与者自报的医生诊断和处方）；eGFR 用 CKD-EPI 2009 肌酐公式；血压取 3 次读数的均值；化验为非空腹血。详见表下脚注。
7. **核对。** 表由脚本从导出数据计算；另用 R 直接从原始导出文件独立重算（年龄、性别、BMI、mGFR 取稿件 Table 1 印出的数值，eGFR 和 Tinetti 总分取此前已核对过的中间表），{int((T.high != '').sum())} 行、{5 * int((T.high != '').sum())} 个单元格（两组、合计、两组人数）全部一致。与稿件 Table 1（年龄、性别、BMI、mGFR）和补充表 15 相同的行，数值一致。

### 顺带更新的旧文件（`临床数据补充分析_2026-11-19/`）

做这张表时发现补充表 15 有 4 个均值恰好落在四舍五入的临界值上（例如男性握力低组的均值正好是 38.55）。原先的程序按二进制浮点数舍入，印成了 38.5；现在统一按十进制四舍五入（38.55 印成 38.6），末位各变动 1：

| 行 | 原值 | 现值 |
| --- | --- | --- |
| 中性粒细胞，高组 | 4.68 ± 1.63 | 4.69 ± 1.63 |
| 淋巴细胞，高组 | 2.02 ± 1.07 | 2.03 ± 1.07 |
| 女性握力，低组 | 19.1 ± 9.8 | 19.2 ± 9.8 |
| 男性握力，低组 | 38.5 ± 6.0 | 38.6 ± 6.0 |

已更新 `tables/SuppTable15_clinical_characteristics.csv` 和 `manuscript_text_clinical_additions.md`（第 4 节和第 7 节的表），旧版放在 `_第二版_已被替换/`。检验、P 值、模型和图都不受影响。

另有一处拼写留意：稿件正文用 -ize 拼写（normalized、standardized），而补充图 14、补充表 15 和 16 以及这张表里的 catheterisation 用的是 -is-。为了前后一致这张表沿用了 catheterisation，投稿前统一成哪一种由你定。

## 2. Table 1（英文，可直接用于稿件）

**{TITLE}{esc(sym['general'])}**

{table_md}

{foot_md}

## 3. Notes for review (English, for Dmitry)

{notes_md}

## 4. 放进稿件时要一起改的地方

1. **Table 1。** 用第 2 节的表替换现有 Table 1 的组间汇总部分。现有 Table 1 里逐个供者的那张表（含细胞数、每细胞基因数、测序批次）不属于临床基线特征，建议并入补充表 1（该表本来就是细胞数和质控）；是否保留在正文由你和 Dmitry 决定。
2. **Results 第一段。** `manuscript_text_clinical_additions.md` 第 2.1 节的第一句改为：

    > Baseline characteristics are shown in Table 1, and further clinical variables in Supplementary Fig. 12 and Supplementary Table 15.

    该节其余句子的数字与本表一致，不用改。
3. **Methods，"Clinical assessment"**（`manuscript_text_clinical_additions.md` 第 1.1 节）在握力一句之后加：

    > Jump height was measured on a force plate as the highest of three two-leg jumps, and the T-score of the hip, taken as the lower of the two sides, by dual-energy X-ray absorptiometry.

    在化验一句的 "Serum creatinine, urea, uric acid" 之后加 "potassium"；在访谈一段 "smoking and alcohol use" 之后加 "household size, use of a walking aid and long-term care grade"。
4. **Limitations。** "diabetes status, medication … were not available" 一句按 `manuscript_text_clinical_additions.md` 第 3.2 节的替换文字改。
5. **补充表 15** 仍保留（带检验的扩展表）；与 Table 1 重复的行是否删减，等 Table 1 定稿后再定。

## 5. 仍需向研究中心确认的事项

第 3 节第 4 条列出的 7 项，其中最要紧的是前两项：mGFR 为 9.4 的那位参与者的数值需要对照碘海醇报告核实；有两位参与者的 mGFR 低于方案的入选标准（≥ 30），Methods 里需要说明。另外，用药模块（ATC 编码的药物清单）没有随数据导出，拿到之后可以在 "Medication" 部分补上 RAAS 抑制剂、利尿剂、他汀、抗凝药和免疫抑制剂。
"""
assert '{' not in doc.replace('{=openxml}', '') and '}' not in doc.replace('{=openxml}', '')
open(f'{DEL}/Table1_基线特征表_说明_2026-11-20.md', 'w', encoding='utf-8').write(doc)
print('footnote symbols:', {k: sym[k] for k in order}); print(len(rows), 'rows;', len(doc), 'chars in the notes')
print(table_md[:1500])
