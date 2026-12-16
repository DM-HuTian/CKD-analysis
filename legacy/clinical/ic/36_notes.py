# Chinese notes for the immune-cell x clinical-data analysis; every number is read from the result files.
import pandas as pd, numpy as np, shutil, os
from scipy.stats import rankdata
D = pd.read_csv('immune_clinical_donor_table.csv'); R = pd.read_csv('immune_clinical_correlations.csv'); G = pd.read_csv('immune_clinical_whole_map_test.csv').set_index('quantity')['value']
CAL = pd.read_csv('composition_models_wald_calibration.csv'); PR = pd.read_csv('primary_model_permutation.csv').iloc[0]
OUT = 'deliver'; os.makedirs(OUT, exist_ok=True)
def g(i, k): return R[(R.immune == i) & (R.clinical == k)].iloc[0]
def f2(v): return f'{v:.2f}'.replace('-', '−')
def fp(p): return f'{p:.3f}' if p < 0.095 else f'{p:.2f}'
def part(x, y, z):
    ok = ~(np.isnan(x) | np.isnan(y) | np.isnan(z)); rx, ry, rz = rankdata(x[ok]), rankdata(y[ok]), rankdata(z[ok]); A = np.column_stack([np.ones(ok.sum()), rz])
    res = lambda v: v - A @ np.linalg.lstsq(A, v, rcond=None)[0]; return np.corrcoef(res(rx), res(ry))[0, 1]
def sp(x, y):
    ok = ~(np.isnan(x) | np.isnan(y)); return np.corrcoef(rankdata(x[ok]), rankdata(y[ok]))[0, 1]
num = lambda c: D[c].values.astype(float)
npair = len(R); nsig = int((R.P < 0.05).sum()); exp = round(0.05 * npair); minfdr = R.FDR.min()
top = R.sort_values('P').reset_index(drop=True); rank_primary = int(top[(top.immune == 'naive_CD8') & (top.clinical == 'mGFR')].index[0]) + 1
n8 = R[R.immune == 'naive_CD8'].copy(); assert n8.loc[n8.rho.abs().idxmax(), 'clinical'] == 'mGFR'          # mGFR is the strongest clinical correlate of the naive CD8 fraction
weak = n8[n8.clinical.isin(['grip_z', 'TUG', 'chair_rise', 'jump_height'])].rho.abs().max(); assert weak <= 0.29
zero = [k for k in R.clinical.unique() if (R[R.clinical == k].P < 0.05).sum() == 0]
assert set(zero) == {'UACR_log', 'age', 'SBP', 'DBP', 'gait_speed', 'chair_rise', 'grip_z', 'jump_height', 'performance_score', 'hip_T', 'HbA1c', 'cardiometabolic_n', 'hypertension'}, zero
assert top.loc[0, 'immune'] == 'gd_T_of_T' and top.loc[0, 'clinical'] == 'BMI' and list(top.loc[1:3, 'immune']) == ['MLR', 'T_cells', 'naive_CD8']
mlr_age = part(num('MLR'), num('PWV'), num('age')); sc_ratio = (D.n_mono / (D.n_T + D.n_B + D.n_NK)).values; agree = sp(num('MLR'), sc_ratio); pwv_mgfr = sp(num('PWV'), num('mGFR')); pwv_age = sp(num('PWV'), num('age'))
V = pd.read_csv('immune_clinical_per_variable_test.csv'); vs = V.sort_values('P_strongest_of_26'); vbest, vsecond = vs.iloc[0], vs.iloc[1]; vm = V[V.clinical == 'mGFR'].iloc[0]
VL = {'BMI': 'BMI', 'PWV': 'PWV', 'mGFR': 'mGFR', 'Tinetti': 'Tinetti'}; assert vbest.P_strongest_of_26 > 0.05 and vbest.clinical in VL and vsecond.clinical in VL
M6 = pd.read_csv('clinical_vs_mGFR.csv').set_index('clinical'); m6 = lambda k: f2(M6.loc[k, 'rho']); M7 = R[R.clinical == 'mGFR']; n7 = int((M7.P < 0.05).sum())
assert list(M6.index[M6.P < 0.05]) == ['eGFR', 'LDL', 'GDS15'] and set(M7.immune[M7.P < 0.05]) == {'naive_CD8', 'naive_CD4'}
assert all(0.38 < M6.loc[k, 'rho'] < 0.49 for k in ['Tinetti', 'gait_speed', 'performance_score', 'grip_z', 'SBP']) and all(abs(M6.loc[k, 'rho']) < 0.25 for k in ['PWV', 'BMI', 'age', 'TUG'])
tin28 = int((D.Tinetti == 28).sum()); gd_lo, gd_hi = D.gd_T_of_T.min(), D.gd_T_of_T.max(); pooled = np.average(CAL.share_wald_below_0_05 if 'share_wald_below_0_05' in CAL else CAL['share_wald_below_0.05'], weights=CAL.permutations)
assert abs(PR.odds_ratio_per_10 - 1.27) < 0.006 and abs(PR.P_wald - 0.0019) < 0.0001
from scipy.stats import t as tdist
import math
cal_share = CAL['share_wald_below_0.05']; cal_lo, cal_hi = cal_share.min(), cal_share.max()
SIM = pd.read_csv('count_model_null_simulation.csv').iloc[0]; beta = math.log(PR.odds_ratio_per_10); se = beta / PR.z_observed; p_t = 2 * tdist.sf(abs(PR.z_observed), 9)
ci_t = (math.exp(beta - tdist.ppf(.975, 9) * se), math.exp(beta + tdist.ppf(.975, 9) * se)); ci_w = (math.exp(beta - 1.96 * se), math.exp(beta + 1.96 * se)); assert abs(ci_w[0] - 1.09) < 0.006 and abs(ci_w[1] - 1.47) < 0.006
# small file with the permutation check of the count models
C = CAL.rename(columns={'share_wald_below_0.05': 'share_of_permuted_data_with_wald_P_below_0.05', 'share_wald_below_0.01': 'share_of_permuted_data_with_wald_P_below_0.01'}).copy()
i = C[(C.feature == 'naive_CD8') & (C.clinical == 'mGFR')].index[0]
C.loc[i, ['permutations', 'P_permutation', 'share_of_permuted_data_with_wald_P_below_0.05', 'share_of_permuted_data_with_wald_P_below_0.01']] = [PR.permutations, PR.P_permutation, PR['share_wald_below_0.05'], PR['share_wald_below_0.01']]
C.insert(2, 'check', 'clinical variable permuted within the depth batch; model: cells of this type / denominator ~ clinical variable + depth batch (beta-binomial)')
C.loc[len(C)] = {'feature': 'naive_CD8', 'clinical': 'mGFR', 'check': 'counts simulated from the fitted model without mGFR (no effect); same model fitted', 'n': 12, 'permutations': int(SIM.simulated_data_sets),
                 'share_of_permuted_data_with_wald_P_below_0.05': SIM['share_wald_P_below_0.05'], 'share_of_permuted_data_with_wald_P_below_0.01': SIM['share_wald_P_below_0.01']}
C = C.rename(columns={'permutations': 'permuted_or_simulated_data_sets', 'share_of_permuted_data_with_wald_P_below_0.05': 'share_with_wald_P_below_0.05', 'share_of_permuted_data_with_wald_P_below_0.01': 'share_with_wald_P_below_0.01'})
C.to_csv(f'{OUT}/count_model_permutation_check.csv', index=False)
a = lambda i, k: f2(g(i, k).rho)
doc = f"""# 免疫细胞与临床数据的关联分析（2026-11-23）

**结论**：12 位参与者，{R.immune.nunique()} 个免疫细胞指标 × {R.clinical.nunique()} 个临床指标共 {npair} 对。P < 0.05 的有 {nsig} 对，随机情况下预期约 {exp} 对；多重校正后一对不剩。所以除了事先设定的 mGFR 与 naive CD8 这一对，没有哪个临床指标可以单独报告为"与免疫细胞相关"。对稿件来说有两点：naive CD8 比例最贴近的临床指标仍是 mGFR；功能指标与 naive CD8 的相关都比 mGFR 弱，而且这些指标本身也随 mGFR 升高。另有两个模式值得在组会上讨论（第 2 节）。

## 文件夹内容

- `说明_免疫细胞与临床数据_2026-11-23.md`：本说明。
- 图，每张都有 PNG 和 PDF：
  - `Fig1_immune_cells_vs_clinical_data`：a 是全部 {npair} 对的 Spearman 相关（黑点：未校正 P < 0.05；黑框：稿件预先设定的那一对）；b–e 是全图最强的四对。
  - `Fig2_naive_CD8_vs_clinical_parameters`：naive CD8 比例对 12 个临床指标逐个作图（mGFR、收缩压、BMI、步速、TUG、五次起坐、握力、跳跃高度、Tinetti、体脂、瘦体重、髋部 T 值），每格给出 ρ 和 P。
  - `Fig3_kidney_function_and_naive_T_cells`：a–c 是 naive CD8 比例、naive CD4 比例和 naive CD8 绝对数对 mGFR；d 是 naive CD8 比例与 {R.clinical.nunique()} 个临床指标的 ρ 排序。
  - `Fig4_arterial_stiffness_balance_and_monocytes`：a–c 是 PWV 对 MLR、T 细胞占比、单核细胞占比；d–e 是 Tinetti 对 NLR、单核细胞占比；f 是单核/淋巴比值在血常规和单细胞数据之间的一致性。
  - `Fig5_how_much_is_chance`：a 是把临床数据打乱 10,000 次后过线对数的分布和实际值；b 是每个临床指标最强的免疫相关与随机水平的比较。
  - `Fig6_clinical_parameters_vs_mGFR`：{len(M6)} 个临床指标逐个对 mGFR，每格的横轴都是 mGFR。四个是/否诊断（性别、高血压、房颤、心血管病）不适合画散点，按组的人数见 Table 1。
  - `Fig7_immune_cells_vs_mGFR`：{len(M7)} 个免疫细胞指标逐个对 mGFR。
- `data/`：图背后的数据表。
  - `immune_clinical_correlations.csv`：{npair} 对的结果（ρ、置换 P、FDR；另有几列敏感性分析：控制 mGFR 或测序深度批次后的 ρ、去掉一位参与者后最弱的 ρ 及去掉的是谁）。
  - `immune_clinical_donor_table.csv`：每位参与者一行的分析数据，只用稿件标签（HIGH1 至 LOW6）。含逐人诊断，仅供内部使用。
  - `immune_clinical_whole_map_test.csv`：整图置换的结果（随机情况下有多少对过线）。
  - `immune_clinical_per_variable_test.csv`：Fig5b 的数值（每个临床指标最强的免疫相关、随机水平和 P）。
  - `clinical_vs_mGFR.csv`：Fig6 的数值（每个临床指标与 mGFR 的 ρ、置换 P 和人数）。
  - `count_model_permutation_check.csv`：计数模型 P 值的置换和模拟核对（第 4 节）。
- `_旧版_已被替换/`：上一版的 Fig2、Fig3、Fig4、Fig6 和说明（含控制 mGFR 的结果）。
- 重跑代码时把工作目录设为 `data/`，图会生成在 `data/` 里；第一张图生成时的文件名是 `Immune_cells_vs_clinical_data`。

## 1. 做法

- 免疫指标：单细胞数据的细胞比例，分母与稿件一致（谱系占全部细胞，CD8 亚群占 CD8 T 细胞，CD4 亚群占 CD4 T 细胞）；加上血常规的淋巴细胞、单核细胞、单核/淋巴比值（MLR）、中性粒/淋巴比值（NLR）和估算的 naive CD8 绝对数。
- 临床指标：mGFR、eGFR、UACR；年龄、性别；BMI、体脂、瘦体重、髋部 T 值；收缩压、舒张压、PWV；步速、TUG、五次起坐、握力、跳跃高度、Tinetti、体能综合评分；血红蛋白、HbA1c、LDL；心血管代谢诊断数、高血压、房颤、心血管病；GDS-15、MMSE。
- 统计：Spearman 相关，P 值由置换得到；{npair} 对一起做 Benjamini–Hochberg 校正；再把临床数据整行在参与者之间打乱 10,000 次，看随机情况下有多少对过线。LOW5 没有化验结果和 PWV，涉及的配对是 11 人。

## 2. 结果

**整体**：{nsig} 对 P < 0.05（预期约 {exp} 对），最小的 FDR 是 {minfdr:.2f}。整图置换：随机情况下过线的对数中位数是 {G['expected by chance: median of permutations']}（95% 范围 {G['expected by chance: 2.5th to 97.5th percentile'].replace(' to ', ' 到 ')}），实际按同一标准是 {G['pairs with nominal P < 0.05 (t approximation)']}，P = {float(G['permutation P for the number of pairs with P < 0.05']):.2f}。全图最强的一对（γδ T 与 BMI，ρ = {a('gd_T_of_T', 'BMI')}）放回 {npair} 对里，family-wise P = {float(G['family-wise P of the strongest pair']):.2f}。

**逐个临床指标看（Fig5b）**：对每个临床指标取 {R.immune.nunique()} 个免疫指标里最强的相关，与临床数据打乱后最强相关的分布比较。没有一个临床指标超过随机水平：最接近的是 {VL[vbest.clinical]}（P = {vbest.P_strongest_of_26:.2f}）和 {VL[vsecond.clinical]}（P = {vsecond.P_strongest_of_26:.2f}），mGFR 是 {vm.P_strongest_of_26:.2f}。随机情况下，{R.immune.nunique()} 个里最强的相关有 5% 的机会达到 {V.chance_95th_percentile.min():.2f} 到 {V.chance_95th_percentile.max():.2f}。

**临床指标对 mGFR（Fig6）**：{len(M6)} 个临床指标里，与 mGFR 相关 P < 0.05 的是 eGFR（{m6('eGFR')}）、LDL（{m6('LDL')}）和 GDS-15（{m6('GDS15')}）。体能评分、握力、步速、Tinetti 和收缩压随 mGFR 升高（ρ {m6('Tinetti')} 到 {m6('grip_z')}），但单个都不过线；PWV、BMI、年龄和 TUG 与 mGFR 几乎无关（|ρ| < 0.25）。低 mGFR 组 LDL 较低，可能反映降脂治疗（低组 5 人做过心导管），但导出数据里没有药物清单，无法核实。

**肾功能**：naive CD8 比例与 mGFR 的 ρ = {a('naive_CD8', 'mGFR')}（P = {fp(g('naive_CD8', 'mGFR').P)}），在 {npair} 对里排第 {rank_primary}；对 naive CD8 比例来说，{R.clinical.nunique()} 个临床指标中 mGFR 最强。naive CD4 与 mGFR 是 {a('naive_CD4', 'mGFR')}。{len(M7)} 个免疫指标逐个对 mGFR（Fig7），只有这两项 P < 0.05（随机预期约 {0.05 * len(M7):.1f} 个）；naive CD8 绝对数是 {a('naive_CD8_per_uL', 'mGFR')}（P = {fp(g('naive_CD8_per_uL', 'mGFR').P)}，11 人）。它与图里其他几对的区别不在于相关更强，而在于它是事先设定的假设，并有外部数据集方向一致的支持。

**功能指标与 naive CD8**：最接近的是 Tinetti（{a('naive_CD8', 'Tinetti')}）和步速（{a('naive_CD8', 'gait_speed')}），体能综合评分是 {a('naive_CD8', 'performance_score')}。这几项本身也随 mGFR 升高（Tinetti {m6('Tinetti')}、步速 {m6('gait_speed')}、体能评分 {m6('performance_score')}，Fig6），所以它们与 naive CD8 的相关可能有一部分来自肾功能。握力、TUG、五次起坐、跳跃高度与它没有关系（|ρ| ≤ 0.29）。

**值得讨论的两个模式（只是线索）**：

1. 血管硬度与单核/淋巴平衡。PWV 越快，血常规的 MLR 越高（ρ = {a('MLR', 'PWV')}，11 人），单细胞数据里 T 细胞占比越低（{a('T_cells', 'PWV')}），树突状细胞占比越高（{a('Dendritic_cells', 'PWV')}）。MLR 这一对去掉任何一位参与者后最低是 {f2(g('MLR', 'PWV').rho_leave_one_out_weakest)}。常规化验和单细胞是两套独立的测量，方向一致。PWV 与 mGFR 无关（ρ = {f2(pwv_mgfr)}，Fig6），所以这条线索不是肾功能带来的；PWV 与年龄是 {f2(pwv_age)}。
2. 平衡和步态。Tinetti 分数越低，NLR 越高（{a('NLR', 'Tinetti')}）、单核细胞占比越高（{a('Monocytes', 'Tinetti')}）、MLR 越高（{a('MLR', 'Tinetti')}），naive CD8 比例越低（{a('naive_CD8', 'Tinetti')}）。TUG 越慢，T 细胞占比越低（{a('T_cells', 'TUG')}）。Tinetti 有天花板：12 人里 {tin28} 人是满分 28。

**其余零散信号**：γδ T 占 T 细胞的比例与 BMI（{a('gd_T_of_T', 'BMI')}；终末效应 CD8 与 BMI {a('TE_CD8', 'BMI')}，同向）；女性的 Th1 比例较低（{a('Th1_CD4', 'female')}；体脂和 LDL 上的信号是同一件事）；终末效应 CD4 与 LDL、瘦体重、eGFR、心血管病。其余见 CSV。

**没有任何免疫指标过线的临床指标**：收缩压、舒张压、步速、握力、五次起坐、跳跃高度、体能综合评分、髋部 T 值、HbA1c、UACR、年龄、高血压、心血管代谢诊断数。

## 3. 限制

- 12 人、{npair} 次比较：单独一对的 P 值不能当证据，这张图用来看全貌和找线索。
- 两组按 mGFR 的两端抽取，随分组一起变化的指标（血压、GDS-15、心导管史）与肾功能分不开。
- 临床数值按 11 月 20 日的表原样使用，标为待核实的几项（LOW5 的 mGFR、HIGH3 的五次起坐等）没有改动。握力和瘦体重按性别标准化；体能综合评分是步速、TUG、五次起坐、握力四项 z 分的均值。
- 谱系比例（T 细胞、单核细胞占全部细胞）受样本处理影响：单核/淋巴比值在血常规和单细胞数据之间的一致性只有 ρ = {f2(agree)}（11 人）。谱系内部的比例（如 naive 占 CD8）不受影响。
- "γδ T"是参考集注释的标签，这里占 T 细胞的 {gd_lo:.1f}% 到 {gd_hi:.1f}%，高于通常的 γδ T 比例，很可能混入了其他细胞毒性 T 细胞。
- 只分析了细胞组成。稿件中的表达指标（BACH2、MIF、IL1B、单核细胞 NF-κB 评分）需要服务器导出的逐人数据。

## 4. 顺带发现：计数模型的 P 值偏小（与稿件有关）

核对稿件所用的 beta-binomial 模型时发现，12 人的情况下它的 Wald P 值偏乐观。

- 在没有肾功能效应的模拟数据里（按拟合的模型生成 {int(SIM.simulated_data_sets):,} 次），名义 5% 的检验有 {100 * SIM['share_wald_P_below_0.05']:.0f}% 过线；把真实数据的 mGFR 在测序深度批次内打乱后重新拟合，主模型是 {100 * PR['share_wald_below_0.05']:.0f}%（另外几个模型 {100 * cal_lo:.0f}% 到 {100 * cal_hi:.0f}%）。
- 稿件主模型（naive CD8 ~ mGFR + 批次）：Wald P = {PR.P_wald:.4f}；批次内置换 P = {PR.P_permutation:.3f}（{int(PR.permutations):,} 次置换），与 Spearman 的 P = {fp(g('naive_CD8', 'mGFR').P)} 基本一致。
- OR {PR.odds_ratio_per_10:.2f} 不受影响；95% 置信区间（{ci_w[0]:.2f} 到 {ci_w[1]:.2f}）同样偏窄。
- 两种改法：主结果报告置换 P；或把参照分布从正态换成 t 分布（自由度 9），得到 P = {p_t:.3f}、区间 {ci_t[0]:.2f} 到 {ci_t[1]:.2f}（模拟中这样做的假阳性率是 {100 * SIM['share_P_below_0.05_with_t9_reference']:.0f}%）。稿件里用同一模型在这 12 人上得到的其他 P 值和区间也是如此。

## 5. 核对

补充图里新增的数值（逐个临床指标的随机水平和 P、临床指标与 mGFR 的相关、血常规与单细胞的一致性）也用 Python 独立重算，结果一致。相关系数、偏相关、去一法和 FDR 用 Python 独立重算，{npair} 对全部一致。P 值：187 对用穷举得到精确值，其余 541 对用另一套随机数重做置换，P < 0.05 的同样是 {nsig} 对。计数模型（包括稿件主模型）用 Python 独立拟合，OR 和置信区间相差不到 0.03%。
"""
open(f'{OUT}/说明_免疫细胞与临床数据_2026-11-23.md', 'w', encoding='utf-8').write(doc)
FIGS = ['Fig2_naive_CD8_vs_clinical_parameters', 'Fig3_kidney_function_and_naive_T_cells', 'Fig4_arterial_stiffness_balance_and_monocytes', 'Fig5_how_much_is_chance', 'Fig6_clinical_parameters_vs_mGFR', 'Fig7_immune_cells_vs_mGFR']
for f in ['Immune_cells_vs_clinical_data.pdf', 'Immune_cells_vs_clinical_data.png', 'immune_clinical_correlations.csv', 'immune_clinical_donor_table.csv', 'immune_clinical_whole_map_test.csv', 'immune_clinical_per_variable_test.csv', 'clinical_vs_mGFR.csv'] + [x + e for x in FIGS for e in ('.pdf', '.png')]: shutil.copy(f, f'{OUT}/{f}')
print(doc); print(len(doc), 'chars'); print(C.round(4).to_string(index=False))
