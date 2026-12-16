"""Module inventory and interview/questionnaire block inventory for the MV-FIT export.

Usage: python3 -I inventory.py <filtered_patients.csv> <outdir>
Reads <outdir>/_modules_counts.csv written by extract_mvfit.py.
"""
import sys, re
import pandas as pd

CSV, OUT = sys.argv[1:3]
A, B, C, D, E = "可直接用", "处理后可用", "受限", "需码本", "管理字段"
MOD = {
    "INT": ("计算机辅助访谈：出生日期、性别、症状、就医、各系统病史、手术、辅助器具、用药概况、新冠与疫苗接种、GDS-15、MNA、饮酒、吸烟、睡眠、社会人口学", D,
            "性别（ident_06）和出生日期（ident_05a）已核对可用；GDS-15 的 15 个条目 12 例齐全，可按标准计分；其余条目只有编号，没有题目文本和选项编码"),
    "LAB": ("中心化验室：尿试纸、尿蛋白/白蛋白/肌酐、血常规及分类、凝血、电解质、HbA1c、血糖、肌酐、尿素、尿酸、肝酶、血脂、TSH、化验室 eGFR", B,
            "11 例有结果，LOW5 整套缺失；没有 CRP、胱抑素 C、CMV 血清学；单位为 SI（血红蛋白 mmol/L、酶 µkat/L）；带 _z、_p 后缀的是检出限处理值和比较符"),
    "MEX/BIA": ("生物电阻抗检查的执行记录（状态、未做原因、室温）", E, "LOW1 因起搏器未做"),
    "MEX/BIAMES": ("生物电阻抗测量值：电阻、电抗、相位角、体水、去脂体重、ECM、BCM、体脂", B, "11 例；LOW1 未测"),
    "MEX/BLOOD1": ("采血记录：采血时间、末次进食和饮水时间、是否用抗凝药、采血管编号", B, "12 例齐全；可得到采血钟点、距末次进食的时间、采血与碘海醇注射的先后"),
    "MEX/BLOODPRE": ("血压和心率，4 次读数；上臂围、袖带、室温", A, "12 例齐全；用第 1-3 次读数；第 4 次读数系统性偏高，测量条件需查 SOP；系统均值字段只有 7 例"),
    "MEX/CC": ("推测为画钟测验（Clock Completion）的执行记录", C, "只有状态字段，没有得分"),
    "MEX/CC_READING": ("推测为画钟测验的复核评分记录", C, "只有 2 例有记录，没有得分"),
    "MEX/DXA_APSPINE": ("DXA 腰椎正位：T 值、Z 值、骨密度", B, "11 例（HIGH4 无值）；Z 值只有 7 例；HIGH2 脊柱侧弯、HIGH6 腰椎融合，数值受影响"),
    "MEX/DXA_HIP": ("DXA 双侧髋部：T 值、Z 值、骨密度", B, "11 例（HIGH2 双髋置换未测）；Z 值只有 7 例；测量区域需码本确认"),
    "MEX/DXA_TOTALBODY": ("DXA 全身：体脂百分比、瘦体重、骨矿含量", A, "12 例齐全；没有四肢瘦体重"),
    "MEX/GAIT": ("步态分析（研究方案为 GAITRite 步道）：常速和最快步速、是否使用助行器", B, "11 例（LOW3 未测）；2024-05-27 及之前的 5 例单位为 cm/s，之后的 6 例为 m/s，须先统一"),
    "MEX/HANDGRIP": ("握力：左右手各 3 次；手部疾病；运动习惯（冬、夏）", A, "12 例齐全；7 例有手部关节病或震颤备注"),
    "MEX/IHOXOL_0": ("碘海醇注射记录：注射时间、过敏史、是否使用计时器", A, "12 例齐全；HIGH4 未用计时器"),
    "MEX/INTERVIEW": ("访谈执行记录", E, "只有 2025 年检查的 2 例有记录"),
    "MEX/IOHEX_2": ("碘海醇注射后采血记录：采血时间、采血管编号", A, "12 例齐全；每人一次采血"),
    "MEX/JUMPM2LH_FREQ2HIGH": ("Leonardo 测力台：双腿多次跳，高频", C, "9 例；只有平均 Δh，单位未注明"),
    "MEX/JUMP_5CHRT": ("Leonardo 测力台：5 次起坐试验总时间", A, "12 例齐全"),
    "MEX/JUMP_BALANCE": ("Leonardo 测力台：平衡测试的执行记录", E, "只有状态字段，没有测量值"),
    "MEX/JUMP_M1LH": ("Leonardo 测力台：单腿多次跳，最大力和平均 Δh", C, "9 例；单位未注明；2 例在辅助下完成"),
    "MEX/JUMP_M2LH_FREE": ("Leonardo 测力台：双腿多次跳，自由节律", C, "11 例；只有平均 Δh，单位未注明"),
    "MEX/JUMP_M2LH_FREQ2_2HZ": ("Leonardo 测力台：双腿多次跳，2 Hz", C, "有效 9 例；LOW5 中断"),
    "MEX/JUMP_S2LJ": ("Leonardo 测力台：双腿纵跳 3 次，跳跃高度和 EFI", B, "10 例（HIGH6、LOW5 未做）"),
    "MEX/MGFR": ("碘海醇清除率测得的 GFR（绝对值，mL/min）", A, "12 例齐全；需按体表面积校正后才等于稿件数值"),
    "MEX/MMSE": ("简易精神状态检查：各条目和总分", A, "12 例齐全；25-30 分"),
    "MEX/PROTEIN": ("推测为蛋白质摄入筛查的执行记录", C, "只有 3 例有记录，没有测量值"),
    "MEX/PWV": ("示波法脉搏波传导速度", B, "11 例（LOW5 未测）；5 例备注记录到的搏动数少"),
    "MEX/SCHELLONG": ("卧立位血压试验：卧位 3 次、立位 3 次的血压和脉搏", C, "8 例；4 例因手指问题未能测量；HIGH3 第 1 次卧位收缩压和舒张压录反"),
    "MEX/SOMATOM": ("人体测量：身高、体重、腰围、臀围、上臂围、小腿围", A, "12 例齐全"),
    "MEX/TINETTI": ("Tinetti 活动能力测试：16 个条目和总分", B, "条目 12 例齐全；总分只有 7 例，其余可由条目推导；23-28 分，有天花板效应"),
    "MEX/TUG": ("起立行走计时测试，2 次", A, "12 例齐全；整秒记录"),
    "MEX/URINEOPD": ("尿样采集记录", E, ""),
    "MEX/VLMT": ("VLMT 词语学习测验：4 轮的逐词记录和得分", B, "11 例（HIGH5 未做）"),
    "MEX/VLMT_READING": ("VLMT 复核评分", C, "只有 2 例"),
    "OPD/BEF": ("检查结果报告的生成记录", E, ""),
    "OPD/FINDINGS": ("检查结果的发布记录", E, "只有 2 例"),
    "OPD/INTRO": ("知情同意：各检查项目和数据使用的同意情况", E, "12 例各项均为同意"),
    "OPD/POST": ("检查结果的寄送记录", E, ""),
    "SAQ/SAQ_MVFIT": ("自填问卷：体力活动（body）、日常生活能力（life）、家族史与过敏（genetic）、睡眠（slp）、健康状况（health）、症状与功能（condition）、社会交往（contacts）、社会人口（sozio）、居住（wohn）", D,
                      "睡眠条目的变量名可读，可直接用；其余只有编号，没有题目文本和选项编码"),
}
cnt = pd.read_csv(f"{OUT}/_modules_counts.csv")
assert set(cnt["module"]) == set(MOD), set(cnt["module"]) ^ set(MOD)
cnt["content"] = cnt["module"].map(lambda m: MOD[m][0])
cnt["usability"] = cnt["module"].map(lambda m: MOD[m][1])
cnt["note"] = cnt["module"].map(lambda m: MOD[m][2])
cnt.to_csv(f"{OUT}/MVFIT_module_inventory.csv", index=False)
print(cnt[["module", "n_variables", "n_variables_with_values", "n_variables_complete_12", "usability"]].to_string(index=False))
print(cnt["usability"].value_counts().to_dict())

# ------------------------------------------------- interview / questionnaire blocks
INT = {
    "ident": ("出生日期（05a）、性别（06）", "确定"), "agreement": ("访谈同意", "较确定"), "interviewer": ("访谈员编号", "确定"), "visit_id": ("访视编号", "确定"), "thanks": ("访谈结束标记", "较确定"),
    "beschwerden": ("症状清单（15 项，分级作答）和其他不适的文字说明", "需码本"), "inan": ("医疗服务利用：就诊、住院、手术及年份", "需码本"), "blut": ("血液相关病史", "需码本"),
    "khk": ("心血管病史及确诊年龄或年份", "需码本"), "mi": ("心肌梗死及相关治疗", "需码本"), "herz": ("其他心脏疾病", "需码本"), "stroke": ("卒中", "需码本"), "angpect": ("心绞痛问卷", "需码本"),
    "lunge": ("肺部疾病", "需码本"), "gastro": ("消化系统疾病", "需码本"), "uro": ("泌尿系统", "需码本"), "niere": ("肾脏疾病：是否有、类型、确诊年龄或年份", "需码本"),
    "so": ("按性别分支的专科疾病", "需码本"), "frau": ("女性专项", "需码本"), "bauch": ("腹部疾病", "需码本"), "stoff": ("代谢病", "需码本"), "diab": ("糖尿病：是否有、确诊时间、治疗方式", "需码本"),
    "end": ("内分泌疾病", "需码本"), "rheum": ("风湿和关节疾病", "需码本"), "muskul": ("肌肉疾病", "需码本"), "knochen": ("骨病、骨折", "需码本"), "unfall": ("意外或跌倒", "需码本"),
    "ruecken": ("背痛", "需码本"), "krebs": ("肿瘤病史", "需码本"), "neuro": ("神经系统疾病", "需码本"), "oper": ("手术史", "需码本"), "hoer": ("听力", "需码本"), "augen": ("视力和眼病", "需码本"),
    "hilf": ("辅助器具", "需码本"), "med": ("用药概况（是否用药的几个是非题和文字），没有逐药清单", "需码本"), "covid": ("新冠感染史", "需码本"),
    "impf": ("疫苗接种：25 种疫苗的是否接种和接种日期", "需码本"), "gds": ("老年抑郁量表 GDS-15", "较确定"), "mna": ("简易营养评估 MNA（10 个字段）", "需码本"),
    "alko": ("饮酒", "需码本"), "rau": ("吸烟", "需码本"), "drogen": ("其他物质使用", "需码本"), "schlaf": ("睡眠（4 项）", "需码本"), "sozio": ("社会人口学", "需码本"),
}
SAQ = {
    "visit_id": ("访视编号", "确定"), "mvfit_submitdate": ("问卷提交时间", "确定"), "mvfit_body": ("体力活动和运动", "需码本"), "mvfit_life": ("日常生活能力（10 项，可能是 Barthel 指数）", "需码本"),
    "mvfit_genetic": ("家族史和过敏", "需码本"), "mvfit_slp": ("睡眠：上床和起床时间、时长、质量、入睡、夜醒、早醒、打鼾、呼吸暂停、午睡", "较确定"),
    "mvfit_health": ("自评健康和生活质量（研究方案列有 SF-12、EQ-5D-5L）", "需码本"), "mvfit_condition": ("症状、疼痛和功能受限（研究方案列有 IADL、衰弱问卷）", "需码本"),
    "mvfit_contacts": ("社会交往", "需码本"), "mvsozio": ("业余活动", "需码本"), "mvfit_sozio": ("社会人口", "需码本"), "mvfit_wohn": ("居住条件", "需码本"),
    "intro_cons": ("问卷部分的知情同意", "确定"),
}
raw = pd.read_csv(CSV, dtype=str, keep_default_na=False)
miss = lambda x: x == "" or re.fullmatch(r"\.[A-Z_]?", x) is not None
rows = []
for c in raw.columns:
    if c.startswith("INT/"):
        v = re.sub(r"^t_int_(mvfit_int_)?", "", c.split("/", 1)[1])
        key = re.match(r"[a-z]+(?:_id)?", v).group(0)
        key = "visit_id" if v == "visit_id" else key
        src, table = "INT", INT
    elif c.startswith("SAQ/"):
        v = re.sub(r"^t_saq_mvfit_", "", c.rsplit("/", 1)[1])
        key = next((k for k in sorted(SAQ, key=len, reverse=True) if v.startswith(k)), None)
        src, table = "SAQ", SAQ
    else:
        continue
    assert key in table, (c, key)
    rows.append((src, key, int((~raw[c].map(miss)).sum())))
bl = pd.DataFrame(rows, columns=["source", "block", "n"]).groupby(["source", "block"], sort=False)["n"].agg(
    n_variables="size", n_variables_with_values=lambda s: int((s > 0).sum()), n_variables_complete_12=lambda s: int((s == 12).sum()), max_participants_with_value="max").reset_index()
bl["likely_content"] = [dict(INT=INT, SAQ=SAQ)[s][b][0] for s, b in zip(bl["source"], bl["block"])]
bl["interpretation_confidence"] = [dict(INT=INT, SAQ=SAQ)[s][b][1] for s, b in zip(bl["source"], bl["block"])]
bl.to_csv(f"{OUT}/MVFIT_interview_questionnaire_blocks.csv", index=False)
print(bl[["source", "block", "n_variables", "n_variables_with_values", "n_variables_complete_12"]].to_string(index=False))
print("INT variables:", bl.loc[bl.source == "INT", "n_variables"].sum(), "| SAQ variables:", bl.loc[bl.source == "SAQ", "n_variables"].sum())
