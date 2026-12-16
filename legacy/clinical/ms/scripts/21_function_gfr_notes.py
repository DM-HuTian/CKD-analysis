# Chinese notes for the per-participant extract (files, missing items, values to check, items not in the export) and the three Markdown tables shown in the reply.
import json, pandas as pd
from decimal import Decimal, ROUND_HALF_UP
OUT = '/home/claude/clin/ms/out'; DEL = '/home/claude/clin/ms/deliver_fx'
C = json.load(open(f'{OUT}/function_gfr_content.json', encoding='utf-8'))
X = pd.DataFrame(C['rows']).set_index('donor'); short = lambda d: d.replace('HIGH', 'H').replace('LOW', 'L')
def f(v, d):
    if v is None or pd.isna(v): return '缺'
    s = format(Decimal(repr(round(float(v), 10))).quantize(Decimal(1).scaleb(-d), rounding=ROUND_HALF_UP), 'f'); return s.replace('-', '−')
FLAG = {('LOW5', 'mgfr_indexed_manuscript'), ('LOW5', 'mgfr_absolute'), ('HIGH4', 'mgfr_indexed_manuscript'), ('HIGH3', 'chair_rise_5x_s'), ('HIGH2', 'dxa_spine_t')}
def c(d, v, dec): return f(X.loc[d, v], dec) + ('*' if (d, v) in FLAG else '')
def pair(d, a, b, dec): x, y = f(X.loc[d, a], dec), f(X.loc[d, b], dec); return '缺' if x == y == '缺' else f'{x}/{y}'
T1 = ['| 参与者 | mGFR（稿件值） | mGFR 绝对值 | 肌酐 | eGFR | 血压 | 心率 | PWV | 体重 | 身高 | BMI | 腰围 |', '|' + '---|' * 12]
T2 = ['| 参与者 | 性别 | 步速（常速） | 步速（最快） | TUG | 握力 | 五次起坐 | Tinetti | 跳跃高度 | EFI |', '|' + '---|' * 10]
T3 = ['| 参与者 | 体脂 | 瘦体重 | 骨矿含量 | 腰椎 BMD | 腰椎 T 值 | 髋部 BMD 左/右 | 髋部 T 值 左/右 |', '|' + '---|' * 8]
for d in X.index:
    T1.append(f"| {short(d)} | {c(d, 'mgfr_indexed_manuscript', 1)} | {c(d, 'mgfr_absolute', 1)} | {c(d, 'creatinine_umol_l', 0)} | {c(d, 'egfr_ckdepi2009', 0)} | "
              f"{pair(d, 'sbp_mean', 'dbp_mean', 0)} | {c(d, 'hr_mean', 0)} | {c(d, 'pwv_m_s', 1)} | {c(d, 'weight_kg', 1)} | {c(d, 'height_cm', 1)} | {c(d, 'bmi', 1)} | {c(d, 'waist_cm', 1)} |")
    T2.append(f"| {short(d)} | {X.loc[d, 'sex']} | {c(d, 'gait_usual_m_s', 2)} | {c(d, 'gait_max_m_s', 2)} | {c(d, 'tug_best_s', 0)} | {c(d, 'grip_max_kg', 1)} | {c(d, 'chair_rise_5x_s', 2)} | {c(d, 'tinetti_total', 0)} | {c(d, 'jump_height_max_cm', 0)} | {c(d, 'jump_efi_max_pct', 0)} |")
    T3.append(f"| {short(d)} | {c(d, 'dxa_fat_pct', 1)} | {c(d, 'dxa_lean_kg', 1)} | {c(d, 'dxa_bmc_kg', 2)} | {c(d, 'dxa_spine_bmd', 3)} | {c(d, 'dxa_spine_t', 1)} | {pair(d, 'dxa_hip_left_bmd', 'dxa_hip_right_bmd', 3)} | {pair(d, 'dxa_hip_left_t', 'dxa_hip_right_t', 1)} |")
chat = '\n'.join(T1) + '\n\n' + '\n'.join(T2) + '\n\n' + '\n'.join(T3) + '\n'
open(f'{OUT}/function_gfr_chat.md', 'w', encoding='utf-8').write(chat)
nmiss = sum(len(m['variables']) for m in C['missing']); assert nmiss == 16 and len({m['donor'] for m in C['missing']}) == 5
doc = f"""# 功能指标与 GFR 逐人数据及缺项说明（2026-11-20）

把此前讨论的指标（血压、体重、步行和步态、TUG、握力、DXA、Tinetti、跳跃、五次起坐）加上 GFR，单独整理成每位参与者一行的数据表，并列出缺项。

## 文件（文件夹 `功能指标与GFR_逐人数据_2026-11-20/`）

- `Function_GFR_per_participant_2026-11-20.xlsx`，三个工作表：
  - **Data**：12 人、{len(C['variables'])} 列，按 GFR、血压、体型、步行和步态、TUG、握力、五次起坐、Tinetti、跳跃、DXA 分组。灰色格是缺失，黄色格是需要核实的数值（带批注），标 [calc.] 的列是公式（体表面积、重算的 mGFR、KDIGO 分期、血压和心率均值、BMI、TUG 较快一次、握力最大值）。
  - **Missing**：缺项清单（英文，可直接给 Dmitry）。
  - **Variables**：每个变量的单位、来源模块和算法，以及数据字典是否收录。
- `Function_GFR_per_participant_2026-11-20.csv`：与 Data 表相同的数值，供 R 读取。

表里只用稿件中的参与者标签（HIGH1 至 LOW6），不含研究编号和日期。标签与研究编号的对应关系在 `临床数据核对_2026-11-18/MVFIT_clinical_function_wide.csv`。

## 1. 缺项（共 {nmiss} 个空格，涉及 5 人）

| 参与者 | 缺的项目 | 数据库里的记录 |
| --- | --- | --- |
| LOW5 | 血肌酐、eGFR | 该参与者没有任何化验结果 |
| LOW5 | PWV | 模块记为未做（原因代码 4），没有文字说明 |
| LOW5 | 跳跃高度、EFI | 模块记为未做（原因代码 4），备注：左侧人工髋关节 |
| LOW3 | 步速（常速和最快） | 步态模块没有记录，未注明原因 |
| HIGH6 | 跳跃高度、EFI | 模块记为未做（原因代码 1），备注：脊柱融合术后不能跳 |
| HIGH2 | 髋部 DXA（两侧 BMD 和 T 值） | 该项被排除（原因代码 8），备注：双侧髋关节置换 |
| HIGH4 | 腰椎 DXA（BMD 和 T 值） | 模块记为已做，但没有录入结果 |

12 人齐全的项目：mGFR（绝对值和按体表面积校正的值）、血压和心率（各 3 次读数）、体重、身高、腰围、TUG（2 次）、握力（每只手 3 次）、五次起坐、Tinetti、全身 DXA（体脂、瘦体重、骨矿含量）。

原因代码的含义查不到：这些模块没有收进 2026-11-19 的数据字典。

## 2. 有数值但需要留意

1. **LOW5 的 mGFR**（校正值 9.4，绝对值 12.3）：需要对照碘海醇报告核实；该参与者没有血肌酐可以对照，访谈中自述从未诊断过肾脏病。
2. **HIGH4 的 mGFR**：稿件用 88.2；用导出的绝对值和实测身高体重重算是 89.6。其余 11 人两者相差不超过 0.1。
3. **HIGH3 的五次起坐 4.78 秒**：对五次起坐来说快得不合常理。
4. **HIGH2 的腰椎 T 值 −1.0**：对应的 BMD 是 1.339 g/cm²，T 值应在 +1.0 左右，疑似正负号录反。
5. **步速**：HIGH1、HIGH2、HIGH4、HIGH5、HIGH6 在数据库里按 cm/s 录入，表中已换算成 m/s。
6. **Tinetti 总分**：HIGH1、HIGH2、HIGH4、HIGH5、HIGH6 的总分数据库里没有存，由 16 个分项算出；同样的算法能重现另外 7 人已存的总分。
7. **LOW1**：步速测试和 TUG 第 1 次是借助助行器完成的。
8. **血压**：12 人都有第 4 次读数，但数据字典没有说明它是什么，表中没有放。
9. **DXA 的 Z 值**：只有 7 人有（HIGH3 和 6 位低 mGFR 参与者），表中没有放。

## 3. 导出数据里没有的项目

- **Walking**：没有单独的步行测试（例如 6 分钟步行）。步态模块每人只有两个数：常速步速和最快步速。
- **步态参数**：没有步长、步频等参数。
- **跳跃**：只有双腿单次跳的高度和 EFI，没有力和功率。连续跳和平衡测试在另外几个模块里，数据字典没有收录，这次没有放。
- **DXA**：没有四肢瘦体重和全身骨密度；髋部测量没有注明是全髋还是股骨颈。
- **数据字典**：步态、TUG、五次起坐、跳跃、Tinetti、DXA、PWV 和 mGFR 这几个模块都不在 2026-11-19 的数据字典里，单位是根据变量名和数值范围判断的。

## 4. 核对

表中数值取自 11 月 18 日从导出文件提取、已核对过的宽表；这次另用 R 直接从原始导出文件把 51 列、612 个单元格逐一重算，全部一致。工作簿里 108 个公式的计算结果也与核对过的数值一致。
"""
open(f'{DEL}/说明_功能指标与GFR逐人数据_2026-11-20.md', 'w', encoding='utf-8').write(doc)
print(chat); print(len(doc), 'chars in the notes')
