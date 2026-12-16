"""MV-FIT clinical export: cross-check against the simple ID table and extraction of a per-donor wide table.

Usage: python3 -I extract_mvfit.py <filtered_patients.csv> <clinical_date.xlsx> <outdir>

Outputs (in <outdir>):
  MVFIT_crosscheck_ID_birth_height_weight_mGFR.csv   one row per participant of the simple table, no birth dates
  MVFIT_clinical_function_wide.csv                   one row per donor (12), harmonised units, derived variables
  MVFIT_variable_dictionary.csv                      one row per column of the wide table
  MVFIT_module_inventory.csv                         one row per module of the complete table
  MVFIT_group_summary.csv                            median (min-max) by group, Spearman rho with mGFR
"""
import sys, re, math, itertools
from datetime import datetime, timedelta
import numpy as np, pandas as pd
from openpyxl import load_workbook
from scipy import stats

CSV, XLSX, OUT = sys.argv[1:4]
SAS0 = datetime(1960, 1, 1)


def missing(x):
    return x == "" or re.fullmatch(r"\.[A-Z_]?", x) is not None


def sasdt(x):
    """SAS datetime (seconds since 1960-01-01); negative sentinels are missing."""
    if missing(x):
        return None
    v = float(x)
    return None if v < 0 else SAS0 + timedelta(seconds=v)


def commit(x):
    return None if missing(x) else datetime.strptime(x, "%m/%d/%Y %H:%M:%S")


# ---------------------------------------------------------------- simple table
ws = load_workbook(XLSX, read_only=True, data_only=True).active
rows = [r for r in ws.iter_rows(values_only=True)]
hdr = [str(h).strip() if h is not None else "" for h in rows[0]]
simple = pd.DataFrame([r for r in rows[1:] if r[0] is not None], columns=hdr)
simple["pid"] = simple["Probanden-ID"].map(lambda v: str(int(v)) if isinstance(v, (int, float)) else str(v).strip())
mcol = [c for c in simple.columns if c.startswith("mGFR")][0]
simple["mgfr_simple_is_text"] = simple[mcol].map(lambda v: isinstance(v, str))
simple["mgfr_simple"] = simple[mcol].map(lambda v: float(str(v).replace(",", ".")))
k = {"HIGH": 0, "LOW": 0}
labs = []
for g in simple["Group"]:
    k[g] += 1
    labs.append(f"{g}{k[g]}")
simple["donor"] = labs


def to_date(v):
    if isinstance(v, datetime):
        return v.date()
    s = str(v).strip()
    for f in ("%d.%m.%Y", "%Y-%m-%d", "%d/%m/%Y", "%m/%d/%Y"):
        try:
            return datetime.strptime(s, f).date()
        except ValueError:
            pass
    return None


simple["birth_simple"] = simple["Birth"].map(to_date)

# -------------------------------------------------------------- complete table
raw = pd.read_csv(CSV, dtype=str, keep_default_na=False)
dup = [c for c in raw.columns if c.startswith("working_files/")]
n_dup_nonempty = int((raw[dup] != "").any(axis=0).sum())
full = raw.drop(columns=dup).set_index("pseudo_id")
assert full.index.is_unique


def col(module, var):
    name = f"{module}/{var}"
    assert name in full.columns, name
    return full[name]


def num(module, var):
    return col(module, var).map(lambda x: np.nan if missing(x) else float(x))


# ------------------------------------------------------------------ cross-check
ids_simple, ids_full = list(simple["pid"]), list(full.index)
print("simple table participants:", len(ids_simple), "| complete table participants:", len(ids_full))
print("in simple but not in complete:", [(simple.set_index('pid').loc[i, 'donor'], simple.set_index('pid').loc[i, 'Sample-ID']) for i in ids_simple if i not in ids_full])
print("in complete but not in simple:", [i for i in ids_full if i not in ids_simple])
print("duplicate IDs: simple", simple["pid"].duplicated().sum(), "| duplicate sample IDs", simple["Sample-ID"].duplicated().sum())
print("duplicated column block 'working_files/': columns", len(dup), "| with any value", n_dup_nonempty)

S = simple.set_index("pid")
order = [i for i in ids_simple if i in ids_full]          # manuscript donor order
F = full.loc[order]
h = num("MEX/SOMATOM", "t_somatom_som_height").loc[order]
w = num("MEX/SOMATOM", "t_somatom_som_weight").loc[order]
mg = num("MEX/MGFR", "t_mgfr_mgfr_mgfr").loc[order]
bsa = {"DuBois": 0.007184 * w ** 0.425 * h ** 0.725,
       "Mosteller": np.sqrt(h * w / 3600),
       "Haycock": 0.024265 * w ** 0.5378 * h ** 0.3964}
sexc = num("INT", "t_int_mvfit_int_ident_06").loc[order]
birth_full = col("INT", "t_int_mvfit_int_ident_05a").loc[order].map(to_date)

cc = []
for pid in ids_simple:
    r = {"donor": S.loc[pid, "donor"], "probanden_id": pid, "sample_id": S.loc[pid, "Sample-ID"], "group": S.loc[pid, "Group"],
         "in_complete_table": pid in ids_full}
    if pid in ids_full:
        bs, bf = S.loc[pid, "birth_simple"], birth_full[pid]
        r["sex_simple"] = S.loc[pid, "Sex"]
        r["sex_complete_code"] = int(sexc[pid])
        r["sex_match"] = (S.loc[pid, "Sex"] == "M") == (sexc[pid] == 1)
        r["birth_match"] = bs == bf
        r["birth_difference"] = "" if bs == bf else "; ".join(
            f"{n}: complete {getattr(bf, a)} vs simple {getattr(bs, a)}" for n, a in (("day", "day"), ("month", "month"), ("year", "year")) if getattr(bf, a) != getattr(bs, a))
        r["height_simple"], r["height_complete"] = float(S.loc[pid, "Height(cm)"]), h[pid]
        r["height_match"] = abs(r["height_simple"] - r["height_complete"]) < 0.05
        r["weight_simple"], r["weight_complete"] = float(S.loc[pid, "Weight(kg)"]), w[pid]
        r["weight_match"] = abs(r["weight_simple"] - r["weight_complete"]) < 0.05
        r["mgfr_abs_complete_mL_min"] = mg[pid]
        r["bsa_dubois_m2"] = round(bsa["DuBois"][pid], 4)
        r["mgfr_indexed_from_complete"] = round(mg[pid] * 1.73 / bsa["DuBois"][pid], 2)
        r["mgfr_simple"] = S.loc[pid, "mgfr_simple"]
        r["mgfr_simple_stored_as_text"] = bool(S.loc[pid, "mgfr_simple_is_text"])
        r["mgfr_difference"] = round(r["mgfr_simple"] - r["mgfr_indexed_from_complete"], 2)
        tol = 0.05 * 1.73 / bsa["DuBois"][pid] + 0.05          # rounding of the absolute value plus rounding of the simple-table value
        r["mgfr_rounding_tolerance"] = round(tol, 3)
        r["mgfr_match"] = abs(r["mgfr_difference"]) <= tol + 1e-9
    cc.append(r)
CC = pd.DataFrame(cc)
CC.loc[~CC["in_complete_table"], "donor"] = "not in manuscript (13th row of the simple table)"
CC.to_csv(f"{OUT}/MVFIT_crosscheck_ID_birth_height_weight_mGFR.csv", index=False)
print("\ncross-check (12 shared participants):")
for c in ("sex_match", "birth_match", "height_match", "weight_match", "mgfr_match"):
    bad = CC.loc[CC["in_complete_table"] & (CC[c] == False), "donor"].tolist()
    print(f"  {c}: {int((CC[c] == True).sum())}/12  mismatches: {bad}")
print(CC.loc[CC["in_complete_table"], ["donor", "mgfr_abs_complete_mL_min", "bsa_dubois_m2", "mgfr_indexed_from_complete", "mgfr_simple", "mgfr_difference", "mgfr_match", "birth_difference"]].to_string(index=False))
for name, b in bsa.items():
    idx = mg * 1.73 / b
    print(f"  BSA {name}: |indexed - simple| <= 0.05 in {int(((idx - S.loc[order, 'mgfr_simple']).abs() <= 0.051).sum())}/12")
bmi_simple = S.loc[order, "BMI"].astype(float)
print("simple-table BMI equals weight/height(m):", bool(((bmi_simple - w / (h / 100)).abs() < 0.01).all()),
      "| equals weight/height(m)^2:", bool(((bmi_simple - w / (h / 100) ** 2).abs() < 0.01).all()))

# ------------------------------------------------------------------ wide table
W = pd.DataFrame(index=order)
D = []   # dictionary rows


def add(name, values, source, unit, meaning, conf="确定", note=""):
    W[name] = values
    D.append({"column": name, "source": source, "unit": unit, "meaning": meaning, "interpretation_confidence": conf, "note": note})


def addn(name, module, var, unit, meaning, conf="确定", note=""):
    add(name, num(module, var).loc[order], f"{module}/{var}", unit, meaning, conf, note)


add("donor", S.loc[order, "donor"], "simple table row order", "", "稿件中的供者编号（简表行序：HIGH1-6，LOW1-6）")
add("group", S.loc[order, "Group"], "simple table Group", "", "mGFR 分组")
add("probanden_id", order, "pseudo_id / Probanden-ID", "", "研究假名 ID")
add("sample_id", S.loc[order, "Sample-ID"], "simple table Sample-ID", "", "单细胞样本编号")
add("sex", S.loc[order, "Sex"].map({"W": "F", "M": "M"}), "simple table Sex; INT/t_int_mvfit_int_ident_06 (0 = 女, 1 = 男)", "", "性别", note="两表 12/12 一致")
d_exam = col("MEX/SOMATOM", "t_somatom_commitdate").loc[order].map(commit)
d_ioh = col("MEX/IHOXOL_0", "t_ihoxol_0_commitdate").loc[order].map(commit)
d_blood = col("MEX/BLOOD1", "t_blood1_commitdate").loc[order].map(commit)


def age_at(b, d):
    return d.year - b.year - ((d.month, d.day) < (b.month, b.day))


add("exam_date", d_exam.map(lambda d: d.date().isoformat()), "MEX/SOMATOM/t_somatom_commitdate", "date", "体格与功能检查日期（人体测量模块提交日期）")
add("iohexol_date", d_ioh.map(lambda d: d.date().isoformat()), "MEX/IHOXOL_0/t_ihoxol_0_commitdate", "date", "碘海醇注射与采血日期")
add("days_exam_to_iohexol", [(a.date() - b.date()).days for a, b in zip(d_ioh, d_exam)], "derived", "days", "功能检查到碘海醇检查的间隔天数", note="仅 HIGH5 不为 0")
add("exam_period", d_exam.map(lambda d: "early" if d < datetime(2024, 6, 15) else "late"), "derived: exam_date", "", "检查时期：early = 2024-05-27 及之前，late = 2024-07-17 及之后",
    note="early 的 5 例全部是 HIGH；Tinetti 总分、血压均值、DXA Z 值只在 late 的 7 例有记录，步速单位也在两期之间不同")
add("age_exam", [age_at(b, d.date()) for b, d in zip(birth_full, d_exam)], "derived: INT/t_int_mvfit_int_ident_05a + exam_date", "years", "功能检查当天的周岁年龄（按完整表出生日期）")
add("age_iohexol", [age_at(b, d.date()) for b, d in zip(birth_full, d_ioh)], "derived", "years", "碘海醇检查当天的周岁年龄（按完整表出生日期）")

addn("mgfr_abs", "MEX/MGFR", "t_mgfr_mgfr_mgfr", "mL/min", "碘海醇实测 GFR，未按体表面积校正")
addn("height_cm", "MEX/SOMATOM", "t_somatom_som_height", "cm", "身高")
addn("weight_kg", "MEX/SOMATOM", "t_somatom_som_weight", "kg", "体重")
add("bsa_dubois", (0.007184 * W["weight_kg"] ** 0.425 * W["height_cm"] ** 0.725).round(4), "derived", "m2", "体表面积（DuBois）")
add("mgfr_indexed_recalc", (W["mgfr_abs"] * 1.73 / W["bsa_dubois"]).round(1), "derived: mgfr_abs x 1.73 / bsa_dubois", "mL/min/1.73 m2", "按体表面积校正的 mGFR（由完整表重算）", note="完整表绝对值只保留 1 位小数，重算值与简表可差 0.1；HIGH4 差 1.4")
add("mgfr_manuscript", S.loc[order, "mgfr_simple"], "simple table mGFR[mL/min/1.73]", "mL/min/1.73 m2", "简表和稿件 Table 1 使用的 mGFR", note="HIGH4 为 88.2，按完整表重算为 89.6")
addn("iohexol_timer_used", "MEX/IHOXOL_0", "t_ihoxol_0_iohex_0_timer", "0/1", "碘海醇检查是否使用计时器", "较确定", "仅 HIGH4 为 0")
t_b = col("MEX/BLOOD1", "t_blood1_blood1_start").loc[order].map(sasdt)
t_meal = col("MEX/BLOOD1", "t_blood1_blood1_meal_datetime").loc[order].map(sasdt)
t_inj = col("MEX/IHOXOL_0", "t_ihoxol_0_iohex_0_time").loc[order].map(sasdt)
t_s2 = col("MEX/IOHEX_2", "t_iohex_2_iohex_2_start").loc[order].map(sasdt)
add("blood_draw_time", t_b.map(lambda d: f"{d.hour:02d}:{d.minute:02d}"), "MEX/BLOOD1/t_blood1_blood1_start", "HH:MM", "基线采血的钟点", note="12 例都在 08:17-10:28")
add("hours_since_last_meal", [round((a - b).total_seconds() / 3600, 2) for a, b in zip(t_b, t_meal)], "derived: 采血时间 - MEX/BLOOD1/t_blood1_blood1_meal_datetime", "h", "基线采血距末次进食的小时数", note="1.8-4.2 h，均非空腹")
add("blood_draw_min_before_iohexol", [round((b - a).total_seconds() / 60) for a, b in zip(t_b, t_inj)], "derived: MEX/IHOXOL_0/t_ihoxol_0_iohex_0_time - 采血时间", "min", "基线采血早于碘海醇注射的分钟数", note="12 例均为注射前 4-21 min")
add("iohexol_sample_min_after_injection", [round((b - a).total_seconds() / 60) for a, b in zip(t_inj, t_s2)], "derived: MEX/IOHEX_2/t_iohex_2_iohex_2_start - 注射时间", "min", "碘海醇注射到清除率采血的分钟数", note="每人只有一次采血，163-224 min")
addn("anticoagulant_at_blood_draw", "MEX/BLOOD1", "t_blood1_blood1_anticoagulants", "0/1", "采血记录：是否使用抗凝药", "较确定")
add("bmi", (W["weight_kg"] / (W["height_cm"] / 100) ** 2).round(1), "derived", "kg/m2", "体重指数", note="简表 BMI 列是体重/身高(m)，不能用")
addn("waist_cm", "MEX/SOMATOM", "t_somatom_som_waist", "cm", "腰围")
addn("hip_cm", "MEX/SOMATOM", "t_somatom_som_hip", "cm", "臀围")
add("waist_hip_ratio", (W["waist_cm"] / W["hip_cm"]).round(3), "derived", "", "腰臀比")
for side in ("right", "left"):
    addn(f"upper_arm_circ_{side}_cm", "MEX/SOMATOM", f"t_somatom_som_uarm_circ_{side}", "cm", f"上臂围（{'右' if side == 'right' else '左'}）")
    addn(f"calf_circ_{side}_cm", "MEX/SOMATOM", f"t_somatom_som_calf_circ_{side}", "cm", f"小腿围（{'右' if side == 'right' else '左'}）")

# blood pressure
for i in (1, 2, 3, 4):
    extra = "第 4 次读数在 11/12 例高于前 3 次中的每一次（收缩压平均约高 10 mmHg），心率也更快，另有复测/说话/不安标记字段；很可能是另一种体位或条件下的测量，需查 SOP，不要与前 3 次合并" if i == 4 else ""
    addn(f"sbp{i}", "MEX/BLOODPRE", f"t_bloodpre_rr_ps{i}", "mmHg", f"收缩压，第 {i} 次读数", note=extra)
    addn(f"dbp{i}", "MEX/BLOODPRE", f"t_bloodpre_rr_pd{i}", "mmHg", f"舒张压，第 {i} 次读数", note=extra)
    addn(f"hr{i}", "MEX/BLOODPRE", f"t_bloodpre_rr_hr{i}", "/min", f"心率，第 {i} 次读数", note=extra)
for p, lab in (("sbp", "收缩压"), ("dbp", "舒张压"), ("hr", "心率")):
    add(f"{p}_mean_1to3", W[[f"{p}1", f"{p}2", f"{p}3"]].mean(axis=1).round(1), "derived", "mmHg" if p != "hr" else "/min", f"{lab}，第 1-3 次读数均值",
        note="系统记录的均值字段在 7 例中有 6 例等于此值" if p == "sbp" else ("系统记录的均值字段 7 例全部等于此值（四舍五入）" if p == "dbp" else ""))
    add(f"{p}_mean_2to3", W[[f"{p}2", f"{p}3"]].mean(axis=1).round(1), "derived", "mmHg" if p != "hr" else "/min", f"{lab}，第 2-3 次读数均值", note="SHIP 系列研究常用的取法，备选")
add("pulse_pressure_mean_1to3", (W["sbp_mean_1to3"] - W["dbp_mean_1to3"]).round(1), "derived", "mmHg", "脉压（第 1-3 次均值）")
addn("sbp_avg_recorded", "MEX/BLOODPRE", "t_bloodpre_rr_avgrr", "mmHg", "系统记录的收缩压均值", "较确定", "只有较晚检查的 7 例有值；LOW6 记录 132，与第 1-3 次均值 135.3 不符")
addn("dbp_avg_recorded", "MEX/BLOODPRE", "t_bloodpre_rr_avgrrd", "mmHg", "系统记录的舒张压均值", "较确定", "只有较晚检查的 7 例有值")
addn("bp_arm_circ_cm", "MEX/BLOODPRE", "t_bloodpre_rr_armu", "cm", "测压侧上臂围", note="11 例等于右上臂围（右臂测压）；LOW6 记录为 28.0，与两侧上臂围（25.5、25.7）都不同")
addn("bp_cuff_code", "MEX/BLOODPRE", "t_bloodpre_rr_mansch", "code", "袖带型号代码", "需码本确认", "HIGH3 为 172，应为录入错误")

# orthostatic test
for i in (1, 2, 3):
    addn(f"ortho_sbp_lying{i}", "MEX/SCHELLONG", f"t_schellong_schellong_rr_lying_{i}", "mmHg", f"卧立位试验：卧位收缩压第 {i} 次", note="HIGH3 第 1 次卧位收缩压/舒张压录反（69/156）" if i == 1 else "")
    addn(f"ortho_dbp_lying{i}", "MEX/SCHELLONG", f"t_schellong_schellong_rr_dias_lying_{i}", "mmHg", f"卧立位试验：卧位舒张压第 {i} 次", note="HIGH3 第 1 次卧位收缩压/舒张压录反（69/156）" if i == 1 else "")
for i, (sv, dv) in enumerate((("t_schellong_schellong_rr_standing1", "t_schellong_schellong_rr_pd_standing_1"),
                              ("t_schellong_schellong_rr_standing2", "t_schellong_schellong_rr_pd_standing2"),
                              ("t_schellong_schellong_rr_standing3", "t_schellong_schellong_rr_pd_standing3")), 1):
    addn(f"ortho_sbp_standing{i}", "MEX/SCHELLONG", sv, "mmHg", f"卧立位试验：立位收缩压第 {i} 次")
    addn(f"ortho_dbp_standing{i}", "MEX/SCHELLONG", dv, "mmHg", f"卧立位试验：立位舒张压第 {i} 次")
add("ortho_sbp_change_min", (W[[f"ortho_sbp_standing{i}" for i in (1, 2, 3)]].min(axis=1) - W["ortho_sbp_lying3"]), "derived: min(standing 1-3) - lying 3", "mmHg",
    "立位最低收缩压减去最后一次卧位收缩压", note="n = 8；未做：HIGH1、HIGH2、LOW1、LOW4，原因备注都与手指有关（关节病、手指冰冷），提示用的是指套式连续测压")
add("ortho_dbp_change_min", (W[[f"ortho_dbp_standing{i}" for i in (1, 2, 3)]].min(axis=1) - W["ortho_dbp_lying3"]), "derived: min(standing 1-3) - lying 3", "mmHg",
    "立位最低舒张压减去最后一次卧位舒张压", note="n = 8")
addn("pwv_m_s", "MEX/PWV", "t_pwv_pwv_velocity", "m/s", "脉搏波传导速度（示波法）", "较确定", "LOW5 未测；5 例有备注（记录到的搏动数少）")
add("pwv_note_flag", num("MEX/PWV", "t_pwv_pwv_notes_yn").loc[order], "MEX/PWV/t_pwv_pwv_notes_yn", "0/1", "PWV 是否有检查备注")

# gait
gu, gm = num("MEX/GAIT", "t_gait_gait_velocity").loc[order], num("MEX/GAIT", "t_gait_gait_velocity_max").loc[order]
add("gait_usual_recorded", gu, "MEX/GAIT/t_gait_gait_velocity", "cm/s 或 m/s（混用）", "步速，常速，原始录入值")
add("gait_max_recorded", gm, "MEX/GAIT/t_gait_gait_velocity_max", "cm/s 或 m/s（混用）", "步速，最快，原始录入值")
add("gait_unit_recorded", gu.map(lambda v: "" if np.isnan(v) else ("cm/s" if v > 10 else "m/s")), "derived: 值 > 10 判为 cm/s", "", "原始录入单位（按数值大小推断）",
    "较确定", "2024-05-27 及之前检查的 5 例（均为 HIGH）为 cm/s，2024-07-17 起的 6 例为 m/s；需向研究中心确认")
add("gait_usual_m_s", gu.map(lambda v: v / 100 if v > 10 else v).round(3), "derived", "m/s", "步速，常速，统一为 m/s", "较确定", "LOW3 未测，原因未记录（同日其他测试备注右膝疼痛）；LOW1 使用助行器")
add("gait_max_m_s", gm.map(lambda v: v / 100 if v > 10 else v).round(3), "derived", "m/s", "步速，最快，统一为 m/s", "较确定")
add("gait_walker", num("MEX/GAIT", "t_gait_gait_walker_yn").loc[order].map({1.0: 1, 2.0: 0}), "MEX/GAIT/t_gait_gait_walker_yn (1 = 是, 2 = 否)", "0/1", "步速测试时使用助行器", "较确定")
# TUG
addn("tug_trial1_s", "MEX/TUG", "t_tug_tug_timer_time", "s", "起立行走计时测试（TUG），第 1 次", note="整秒记录")
addn("tug_trial2_s", "MEX/TUG", "t_tug_tug_timer_time_2", "s", "TUG，第 2 次", note="整秒记录")
add("tug_best_s", W[["tug_trial1_s", "tug_trial2_s"]].min(axis=1), "derived", "s", "TUG 两次中较快的一次")
add("tug_mean_s", W[["tug_trial1_s", "tug_trial2_s"]].mean(axis=1), "derived", "s", "TUG 两次均值")
addn("tug_walker_trial1", "MEX/TUG", "t_tug_tug_walker_yn", "0/1", "TUG 第 1 次使用助行器", "较确定", "仅 LOW1")
# grip
for t in (1, 2, 3):
    for side in ("left", "right"):
        addn(f"grip_{side}_{t}_kg", "MEX/HANDGRIP", f"t_handgrip_greif_m{t}_{side}", "kg", f"握力，{'左' if side == 'left' else '右'}手第 {t} 次")
add("grip_max_left_kg", W[[f"grip_left_{t}_kg" for t in (1, 2, 3)]].max(axis=1), "derived", "kg", "左手握力最大值")
add("grip_max_right_kg", W[[f"grip_right_{t}_kg" for t in (1, 2, 3)]].max(axis=1), "derived", "kg", "右手握力最大值")
add("grip_max_kg", W[["grip_max_left_kg", "grip_max_right_kg"]].max(axis=1), "derived", "kg", "握力最大值（两手 6 次中的最大值）", note="握力与性别强相关，分组比较需分性别看")
addn("grip_hand_problem", "MEX/HANDGRIP", "t_handgrip_greif_03", "0/1", "手部有不适或疾病（关节病、震颤等）", "较确定", "有文字备注")
# chair rise
addn("chair_rise_5x_s", "MEX/JUMP_5CHRT", "t_jump_5chrt_jump_5chrt_totaltime", "s", "5 次起坐试验总时间（测力台）", note="LOW3 备注膝痛")
# Tinetti
TIN = ["balance", "standup", "standup_balance", "standing_stability", "balance_closedeyes", "rotation", "push", "sitdown",
       "step_initiation", "step_height", "step_length", "step_symmetry", "step_continuity", "step_deviation", "trunk_stability", "step_width"]
T = pd.DataFrame({k: num("MEX/TINETTI", f"t_tinetti_tinetti_{k}").loc[order] for k in TIN})
ded = (T.max(axis=0) - T)
tin_rec = num("MEX/TINETTI", "t_tinetti_tinetti_score").loc[order]
tin_der = 28 - ded.sum(axis=1)
ok = tin_rec.notna()
print("\nTinetti: recorded totals n =", int(ok.sum()), "| rule 28 - sum(max code - code) reproduces", int((tin_der[ok] == tin_rec[ok]).sum()), "of them")
add("tinetti_total", tin_rec.where(ok, tin_der), "MEX/TINETTI/t_tinetti_tinetti_score；缺失时按 16 个条目推导", "分（满分 28）", "Tinetti 活动能力测试总分",
    "较确定", "总分只记录了较晚检查的 7 例；其余 5 例按“28 减去各条目距最高编码的差”推导，该规则可重现全部 7 个已记录总分")
add("tinetti_total_source", ok.map({True: "recorded", False: "derived"}), "derived", "", "Tinetti 总分来源")
add("tinetti_balance_deduction", ded[TIN[:8]].sum(axis=1), "derived", "分", "平衡部分 8 个条目的扣分合计", "较确定")
add("tinetti_gait_deduction", ded[TIN[8:]].sum(axis=1), "derived", "分", "步态部分 8 个条目的扣分合计", "较确定")
# jumping mechanography
JH = pd.DataFrame({i: num("MEX/JUMP_S2LJ", "t_jump_s2lj_jump_s2lj_jumpheight" + ("" if i == 1 else f"_{i}")).loc[order] for i in (1, 2, 3)})
EF = pd.DataFrame({i: num("MEX/JUMP_S2LJ", "t_jump_s2lj_jump_s2lj_efi" + ("" if i == 1 else f"_{i}")).loc[order] for i in (1, 2, 3)})
for i in (1, 2, 3):
    add(f"jump_s2lj_height{i}_cm", JH[i], "MEX/JUMP_S2LJ/t_jump_s2lj_jump_s2lj_jumpheight" + ("" if i == 1 else f"_{i}"), "cm", f"双腿纵跳（s2LJ）跳跃高度，第 {i} 次", "较确定")
    add(f"jump_s2lj_efi{i}_pct", EF[i], "MEX/JUMP_S2LJ/t_jump_s2lj_jump_s2lj_efi" + ("" if i == 1 else f"_{i}"), "%", f"双腿纵跳 Esslinger Fitness Index，第 {i} 次", "较确定")
add("jump_s2lj_height_max_cm", JH.max(axis=1), "derived", "cm", "双腿纵跳最大跳跃高度", "较确定", "n = 10；未做：HIGH6（椎体问题）、LOW5（左腿问题）")
add("jump_s2lj_efi_max_pct", EF.max(axis=1), "derived", "%", "双腿纵跳最大 EFI（按年龄、性别参考值标化的相对峰值功率）", "较确定", "n = 10")
addn("hop_m1lh_fmax", "MEX/JUMP_M1LH", "t_jump_m1lh_jump_m1lh_fmax_2", "未注明（kN 或体重倍数）", "单腿多次跳（m1LH）最大力", "需码本确认", "n = 9；单位需查 SOP")
addn("hop_m1lh_avg_dh", "MEX/JUMP_M1LH", "t_jump_m1lh_jump_m1lh_averagedeltah2", "未注明", "单腿多次跳平均 Δh", "需码本确认", "n = 9")
addn("hop_m2lh_free_avg_dh", "MEX/JUMP_M2LH_FREE", "t_jump_m2lh_free_jump_m2lh_free_averagedeltah", "未注明", "双腿多次跳（自由节律）平均 Δh", "需码本确认", "n = 11")
h2 = num("MEX/JUMP_M2LH_FREQ2_2HZ", "t_jump_m2lh_freq2_2hz_jump_m2lh_freq2_avragedeltah")
h2int = num("MEX/JUMP_M2LH_FREQ2_2HZ", "t_jump_m2lh_freq2_2hz_jump_m2lh_freq2_inter_yn")
add("hop_m2lh_2hz_avg_dh", h2.where(~(h2int == 1)).loc[order], "MEX/JUMP_M2LH_FREQ2_2HZ/t_jump_m2lh_freq2_2hz_jump_m2lh_freq2_avragedeltah", "未注明", "双腿多次跳（2 Hz）平均 Δh",
    "需码本确认", "LOW5 中断且记录为 0，已置为缺失；有效 n = 9")
addn("hop_m2lh_highfreq_avg_dh", "MEX/JUMPM2LH_FREQ2HIGH", "t_jumpm2lh_freq2high_jumpm2lh_freq2high_avgdeltah", "未注明", "双腿多次跳（高频）平均 Δh", "需码本确认", "n = 9")
# DXA
addn("dxa_spine_t", "MEX/DXA_APSPINE", "t_dxa_apspine_dxa_apspine_t_score", "SD", "腰椎正位 T 值", note="HIGH4 无值；HIGH2 脊柱侧弯、HIGH6 椎体问题有备注")
addn("dxa_spine_z", "MEX/DXA_APSPINE", "t_dxa_apspine_dxa_apspine_z_score", "SD", "腰椎正位 Z 值", note="只有较晚检查的 7 例有值")
addn("dxa_spine_bmd", "MEX/DXA_APSPINE", "t_dxa_apspine_dxa_apspine_bmd", "g/cm2", "腰椎正位骨密度")
addn("dxa_hip_left_t", "MEX/DXA_HIP", "t_dxa_hip_dxa_hip_t_score", "SD", "左髋 T 值", "较确定", "HIGH2 未测（双侧髋部排除）；测量区域（全髋或股骨颈）需码本确认")
addn("dxa_hip_left_bmd", "MEX/DXA_HIP", "t_dxa_hip_dxa_hip_bmd", "g/cm2", "左髋骨密度", "较确定")
addn("dxa_hip_right_t", "MEX/DXA_HIP", "t_dxa_hip_dxa_hip_t_score_right", "SD", "右髋 T 值", "较确定")
addn("dxa_hip_right_bmd", "MEX/DXA_HIP", "t_dxa_hip_dxa_hip_bmd_right", "g/cm2", "右髋骨密度", "较确定")
add("dxa_min_t", W[["dxa_spine_t", "dxa_hip_left_t", "dxa_hip_right_t"]].min(axis=1), "derived", "SD", "腰椎与双髋中最低的 T 值")
addn("dxa_fat_pct", "MEX/DXA_TOTALBODY", "t_dxa_totalbody_dxa_totalbody_fat", "%", "全身体脂百分比")
add("dxa_lean_kg", (num("MEX/DXA_TOTALBODY", "t_dxa_totalbody_dxa_totalbody_lean_mass").loc[order] / 1000).round(2), "MEX/DXA_TOTALBODY/t_dxa_totalbody_dxa_totalbody_lean_mass", "kg", "全身瘦体重",
    note="原始单位 g；没有四肢瘦体重，不能算 ASMI")
add("dxa_bmc_kg", (num("MEX/DXA_TOTALBODY", "t_dxa_totalbody_dxa_totalbody_bmc").loc[order] / 1000).round(3), "MEX/DXA_TOTALBODY/t_dxa_totalbody_dxa_totalbody_bmc", "kg", "全身骨矿含量", note="原始单位 g")
add("dxa_lean_index", (W["dxa_lean_kg"] / (W["height_cm"] / 100) ** 2).round(2), "derived", "kg/m2", "全身瘦体重指数（瘦体重/身高平方）", note="不是四肢骨骼肌指数")
# BIA
BIA = [("bia_phase_angle", "phasenwinkel", "°", "相位角（50 kHz）"), ("bia_resistance_50", "widerstand50", "Ω", "电阻（50 kHz）"), ("bia_reactance_50", "reaktanz50", "Ω", "电抗（50 kHz）"),
       ("bia_tbw_l", "koerperwasser", "L", "体内总水"), ("bia_ffm_kg", "magermasse", "kg", "去脂体重"), ("bia_ecm_kg", "ecm", "kg", "细胞外质量"), ("bia_bcm_kg", "bcm", "kg", "体细胞质量"),
       ("bia_ecm_bcm", "ecm_bcm_index", "", "ECM/BCM 指数"), ("bia_cell_pct", "zellanteil_prozent", "%", "体细胞占去脂体重的百分比"), ("bia_bmr_kcal", "grundumsatz", "kcal/d", "基础代谢率（估算）"),
       ("bia_fat_kg", "koerperfett_unkorr_in_kg", "kg", "体脂量（未校正）")]
for name, var, unit, meaning in BIA:
    addn(name, "MEX/BIAMES", f"t_biames_bia_{var}", unit, f"生物电阻抗：{meaning}", "较确定", "n = 11；LOW1 未测（起搏器）")
# cognition, mood
addn("mmse_total", "MEX/MMSE", "t_mmse_mmse_score", "分（满分 30）", "MMSE 总分")
for i in (1, 2, 3, 4):
    addn(f"vlmt_score{i}", "MEX/VLMT", f"t_vlmt_vlmt_score{i}", "词数（0-15）", f"VLMT 词语学习测验第 {i} 轮正确数", "较确定", "n = 11（HIGH5 未做）；第 4 轮是否为延迟回忆需码本确认")
add("vlmt_sum_1to3", W[["vlmt_score1", "vlmt_score2", "vlmt_score3"]].sum(axis=1, min_count=3), "derived", "词数", "VLMT 第 1-3 轮正确数合计", "较确定")
G = pd.DataFrame({i: num("INT", f"t_int_mvfit_int_gds_{i}").loc[order] for i in range(1, 16)})
rev = [1, 5, 7, 11, 13]
gds = G[[i for i in range(1, 16) if i not in rev]].sum(axis=1) + (1 - G[rev]).sum(axis=1)
add("gds15_total_derived", gds, "derived: INT/t_int_mvfit_int_gds_1..15", "分（0-15）", "老年抑郁量表 GDS-15 总分（推导）", "需码本确认",
    "假设条目顺序为标准 GDS-15、1 = 是，第 1、5、7、11、13 条反向计分；原表没有总分字段")
# laboratory
LABS = [("crea_s_umol_l", "crea_s", "µmol/L", "血清肌酐"), ("urea_s_mmol_l", "urea_s", "mmol/L", "血清尿素"), ("uric_acid_umol_l", "hrs_s", "µmol/L", "血清尿酸"),
        ("k_s_mmol_l", "k_s", "mmol/L", "血钾"), ("na_s_mmol_l", "na_s", "mmol/L", "血钠"), ("ca_s_mmol_l", "ca_s", "mmol/L", "血钙"), ("prot_s_g_l", "prot_s", "g/L", "血清总蛋白"),
        ("hba1c_pct", "hba1c", "%", "HbA1c"), ("glucose_mmol_l", "gluc_nf", "mmol/L", "血糖（变量名后缀 nf，应指氟化钠管；采血时均非空腹）"),
        ("chol_mmol_l", "chol_s", "mmol/L", "总胆固醇"), ("ldl_mmol_l", "ldlch", "mmol/L", "LDL 胆固醇"), ("hdl_mmol_l", "hdlch", "mmol/L", "HDL 胆固醇"), ("tg_mmol_l", "tg_s", "mmol/L", "甘油三酯"),
        ("tsh_mu_l", "tsh", "mU/L", "TSH"), ("wbc_gpt_l", "wbc", "10^9/L", "白细胞"), ("hgb_mmol_l", "hgb", "mmol/L", "血红蛋白"), ("hct", "hct", "L/L", "红细胞压积"),
        ("mcv_fl", "mcv", "fL", "平均红细胞体积"), ("rdw_pct", "rdw", "%", "红细胞分布宽度"), ("plt_gpt_l", "plt", "10^9/L", "血小板"),
        ("neut_abs", "ne_e", "10^9/L", "中性粒细胞绝对数"), ("lymph_abs", "ly_e", "10^9/L", "淋巴细胞绝对数"), ("mono_abs", "mo_e", "10^9/L", "单核细胞绝对数"),
        ("eos_abs", "eo_e", "10^9/L", "嗜酸性粒细胞绝对数"), ("neut_pct", "ne_pct_e", "%", "中性粒细胞百分比"), ("lymph_pct", "ly_pct_e", "%", "淋巴细胞百分比"), ("mono_pct", "mo_pct_e", "%", "单核细胞百分比"),
        ("uacr_mg_g", "alb_u_crea_u_t", "mg/g", "尿白蛋白/肌酐比（按尿白蛋白 mg/L 和尿肌酐 mmol/L 验算，单位为 mg/g）"), ("alb_u_mg_l", "alb_u", "mg/L", "尿白蛋白"), ("crea_u_mmol_l", "crea_u", "mmol/L", "尿肌酐")]
for name, var, unit, meaning in LABS:
    addn(name, "LAB", f"t_lab_{var}", unit, meaning, "较确定", "n = 11；LOW5 整套化验无结果")
add("hgb_g_dl", (W["hgb_mmol_l"] * 1.6114).round(1), "derived: mmol/L x 1.6114", "g/dL", "血红蛋白（换算）", "较确定")
add("nlr", (W["neut_abs"] / W["lymph_abs"]).round(2), "derived", "", "中性粒细胞/淋巴细胞比值", "较确定")
add("lmr", (W["lymph_abs"] / W["mono_abs"]).round(2), "derived", "", "淋巴细胞/单核细胞比值", "较确定")
age_b = pd.Series([age_at(b, d.date()) for b, d in zip(birth_full, d_blood)], index=order)
scr = W["crea_s_umol_l"] / 88.4
fem = W["sex"] == "F"
kap, alp = np.where(fem, 0.7, 0.9), np.where(fem, -0.329, -0.411)
egfr09 = 141 * np.minimum(scr / kap, 1) ** alp * np.maximum(scr / kap, 1) ** -1.209 * 0.993 ** age_b * np.where(fem, 1.018, 1)
a21 = np.where(fem, -0.241, -0.302)
egfr21 = 142 * np.minimum(scr / kap, 1) ** a21 * np.maximum(scr / kap, 1) ** -1.200 * 0.9938 ** age_b * np.where(fem, 1.012, 1)
add("egfr_ckdepi2009", egfr09.round(0), "derived: CKD-EPI 2009 肌酐公式（年龄取采血当天）", "mL/min/1.73 m2", "估算 GFR（CKD-EPI 2009，肌酐）", "较确定",
    "化验室只对 6 例 HIGH 报告了 CKD-EPI 数值，这里对 11 例统一重算")
add("egfr_ckdepi2021", egfr21.round(0), "derived: CKD-EPI 2021 肌酐公式", "mL/min/1.73 m2", "估算 GFR（CKD-EPI 2021，肌酐，不含种族项）", "较确定")
addn("egfr_lab_ckdepi", "LAB", "t_lab_gfr_ckdepi_crea", "mL/min/1.73 m2", "化验室报告的 CKD-EPI eGFR", "较确定", "只有 6 例 HIGH 有值")
addn("egfr_lab_mdrd", "LAB", "t_lab_gfrmdrd", "mL/min/1.73 m2", "化验室报告的 MDRD eGFR", "较确定", "只有低于 60 的 5 例 LOW 有值，其余报告为 > 60")

male = W["sex"] == "M"
add("low_grip_ewgsop2", (W["grip_max_kg"] < np.where(male, 27, 16)).astype(int), "derived: grip_max_kg < 27 kg（男）或 < 16 kg（女）", "0/1", "握力低于 EWGSOP2 界值", note="Cruz-Jentoft 2019, Age Ageing 48:16-31")
add("slow_chair_rise_ewgsop2", (W["chair_rise_5x_s"] > 15).astype(int), "derived: chair_rise_5x_s > 15 s", "0/1", "5 次起坐超过 EWGSOP2 界值（> 15 s）", note="Cruz-Jentoft 2019, Age Ageing 48:16-31")
add("slow_gait_ewgsop2", W["gait_usual_m_s"].map(lambda v: np.nan if np.isnan(v) else int(v <= 0.8)), "derived: gait_usual_m_s <= 0.8 m/s", "0/1", "常速步速不超过 0.8 m/s", note="Cruz-Jentoft 2019, Age Ageing 48:16-31；LOW3 缺失")
t_blood = col("MEX/BLOOD1", "t_blood1_blood1_start").loc[order].map(sasdt)
vcols = [c for c in full.columns if re.fullmatch(r"INT/t_int_mvfit_int_impf_2a_\d+", c)]
dsl = []
for pid in order:
    ds = [d for d in (sasdt(full.loc[pid, c]) for c in vcols) if d is not None and d <= t_blood[pid]]
    dsl.append(min((t_blood[pid] - d).days for d in ds) if ds else np.nan)
add("vaccination_record", num("INT", "t_int_mvfit_int_impf_1").loc[order], "INT/t_int_mvfit_int_impf_1", "0/1", "访谈时有可用的疫苗接种记录", "需码本确认", "HIGH3、LOW2 为 0")
add("days_since_last_vaccination", dsl, "derived: INT/t_int_mvfit_int_impf_2a_1..25 与采血时间", "days", "采血前最近一次有日期的疫苗接种（任何种类）距采血的天数", "需码本确认",
    "25 个日期字段各对应一种疫苗，种类需码本；10 例有记录，最短 113 天")
add("diabetes_interview", num("INT", "t_int_mvfit_int_diab_1").loc[order], "INT/t_int_mvfit_int_diab_1", "0/1", "访谈：糖尿病（自报）", "需码本确认", "LOW2、LOW5 为 1；HIGH6 的 HbA1c 为 6.9% 但自报为 0")
W.to_csv(f"{OUT}/MVFIT_clinical_function_wide.csv", index=False)
nn = W.notna() & (W != "")
DD = pd.DataFrame(D)
DD.insert(1, "n_nonmissing", [int(nn[c].sum()) for c in DD["column"]])
DD.to_csv(f"{OUT}/MVFIT_variable_dictionary.csv", index=False)
print("\nwide table:", W.shape, "| dictionary rows:", len(DD))
lab6 = W["egfr_lab_ckdepi"].notna()
print("CKD-EPI 2009 recomputed vs lab-reported (6 HIGH):", list(zip(W.loc[lab6, "egfr_ckdepi2009"].astype(int), W.loc[lab6, "egfr_lab_ckdepi"].astype(int))))

# -------------------------------------------------------------- group summary
numcols = [c for c in W.columns if c not in ("donor", "group", "probanden_id", "sample_id", "sex", "exam_date", "iohexol_date", "gait_unit_recorded", "tinetti_total_source", "mgfr_indexed_recalc", "exam_period", "blood_draw_time")
           and pd.api.types.is_numeric_dtype(W[c])]


def fmt(v):
    v = v.dropna()
    return "" if len(v) == 0 else f"{v.median():.4g} ({v.min():.4g}-{v.max():.4g})"


def perm_p(x, y):
    """Exact two-sided permutation p-value of the rank-sum statistic (handles ties)."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    if len(x) < 2 or len(y) < 2:
        return np.nan
    r = stats.rankdata(np.concatenate([x, y]))
    n, tot = len(x), len(x) + len(y)
    obs = abs(r[:n].sum() - n * (tot + 1) / 2)
    cnt = hits = 0
    for idx in itertools.combinations(range(tot), n):
        cnt += 1
        hits += abs(r[list(idx)].sum() - n * (tot + 1) / 2) >= obs - 1e-9
    return hits / cnt


GS = []
hi, lo = W["group"] == "HIGH", W["group"] == "LOW"
for c in numcols:
    v = W[c].astype(float)
    okc = v.notna()
    rho = stats.spearmanr(v[okc], W.loc[okc, "mgfr_manuscript"]).statistic if okc.sum() >= 5 and v[okc].nunique() > 1 else np.nan
    GS.append({"column": c, "meaning": DD.set_index("column").loc[c, "meaning"], "unit": DD.set_index("column").loc[c, "unit"],
               "n_HIGH": int((okc & hi).sum()), "HIGH_median_range": fmt(v[hi]), "n_LOW": int((okc & lo).sum()), "LOW_median_range": fmt(v[lo]),
               "p_exact_ranksum": round(perm_p(v[hi & okc], v[lo & okc]), 4), "spearman_rho_with_mGFR": None if np.isnan(rho) else round(rho, 2), "n_for_rho": int(okc.sum())})
GS = pd.DataFrame(GS)
GS.to_csv(f"{OUT}/MVFIT_group_summary.csv", index=False)
print("group summary rows:", len(GS), "| sex by group:", W.groupby("group")["sex"].value_counts().to_dict())

# ------------------------------------------------------------ module inventory
mods = {}
for c in full.columns:
    path, var = c.rsplit("/", 1)
    v = full.loc[order, c]
    nz = int((~v.map(missing)).sum())
    m = mods.setdefault(path, {"module": path, "n_variables": 0, "n_variables_with_values": 0, "n_variables_complete_12": 0})
    m["n_variables"] += 1
    m["n_variables_with_values"] += nz > 0
    m["n_variables_complete_12"] += nz == 12
pd.DataFrame(mods.values()).to_csv(f"{OUT}/_modules_counts.csv", index=False)
print("modules:", len(mods), "| variables:", sum(m["n_variables"] for m in mods.values()))
