# Per-participant extract of the parameters requested for review (blood pressure, body size, gait/walking, TUG, grip strength, chair rise, Tinetti, jump, DXA)
# plus the GFR values, and the list of missing items. Values come from the wide table extracted on 18 Nov (verified against the raw export) and the donor master table.
# Output: a content file (JSON) for the workbook, a CSV twin for R, and the inline Markdown table. Donor labels only; no study IDs and no dates.
import sys, json, os, re; sys.path.insert(0, '/home/claude/clin/dd/scripts')
from load import *
OUT = '/home/claude/clin/ms/out'; DEL = '/home/claude/clin/ms/deliver_fx'; os.makedirs(DEL, exist_ok=True)
M = pd.read_csv(f'{OUT}/donor_master.csv').set_index('donor'); Wd = W.set_index('donor')
assert list(M.index) == list(Wd.index) == list(raw.index)

# (name, domain, label, unit, source, derivation, decimals, kind) ; kind: 'v' value, 'f' formula in the workbook, 't' text
V = [
 ('donor', 'Participant', 'Participant', '', 'manuscript', 'Label used in the manuscript (HIGH1 to HIGH6, LOW1 to LOW6)', None, 't'),
 ('group', 'Participant', 'Group', '', 'manuscript', 'High mGFR: at least 60; low mGFR: below 40 mL/min/1.73 m²', None, 't'),
 ('sex', 'Participant', 'Sex', 'F/M', 'manuscript', '', None, 't'),
 ('age_years', 'Participant', 'Age', 'years', 'manuscript', 'Age as given in Table 1 of the manuscript', 0, 'v'),
 ('mgfr_indexed_manuscript', 'GFR', 'Measured GFR, indexed (value used in the manuscript)', 'mL/min/1.73 m²', 'manuscript, Table 1', 'Iohexol plasma clearance indexed to 1.73 m² body-surface area; as printed in the manuscript (the figure source data hold 31.19 for LOW6)', 1, 'v'),
 ('mgfr_absolute', 'GFR', 'Measured GFR, absolute (as stored in the study database)', 'mL/min', 'MEX/MGFR: mgfr_mgfr', 'Not indexed to body-surface area', 1, 'v'),
 ('bsa_dubois_m2', 'GFR', 'Body-surface area (DuBois)', 'm²', 'calculated', '0.007184 × weight^0.425 × height^0.725', 4, 'f'),
 ('mgfr_indexed_recalculated', 'GFR', 'Measured GFR, indexed, recalculated from the export', 'mL/min/1.73 m²', 'calculated', 'Absolute mGFR × 1.73 / body-surface area', 1, 'f'),
 ('kdigo_gfr_category', 'GFR', 'KDIGO GFR category (by the manuscript value)', '', 'calculated', 'G1 ≥ 90, G2 60–89, G3a 45–59, G3b 30–44, G4 15–29, G5 < 15 mL/min/1.73 m²', None, 'f'),
 ('creatinine_umol_l', 'GFR', 'Serum creatinine', 'µmol/L', 'LAB: crea_s', '', 0, 'v'),
 ('egfr_ckdepi2009', 'GFR', 'Estimated GFR (CKD-EPI 2009, creatinine)', 'mL/min/1.73 m²', 'calculated', 'From serum creatinine, sex and age at blood sampling', 0, 'v'),
 ('sbp1', 'Blood pressure', 'Systolic BP, reading 1', 'mmHg', 'MEX/BLOODPRE: rr_ps1', '', 0, 'v'), ('dbp1', 'Blood pressure', 'Diastolic BP, reading 1', 'mmHg', 'MEX/BLOODPRE: rr_pd1', '', 0, 'v'), ('hr1', 'Blood pressure', 'Heart rate, reading 1', 'beats/min', 'MEX/BLOODPRE: rr_hr1', '', 0, 'v'),
 ('sbp2', 'Blood pressure', 'Systolic BP, reading 2', 'mmHg', 'MEX/BLOODPRE: rr_ps2', '', 0, 'v'), ('dbp2', 'Blood pressure', 'Diastolic BP, reading 2', 'mmHg', 'MEX/BLOODPRE: rr_pd2', '', 0, 'v'), ('hr2', 'Blood pressure', 'Heart rate, reading 2', 'beats/min', 'MEX/BLOODPRE: rr_hr2', '', 0, 'v'),
 ('sbp3', 'Blood pressure', 'Systolic BP, reading 3', 'mmHg', 'MEX/BLOODPRE: rr_ps3', '', 0, 'v'), ('dbp3', 'Blood pressure', 'Diastolic BP, reading 3', 'mmHg', 'MEX/BLOODPRE: rr_pd3', '', 0, 'v'), ('hr3', 'Blood pressure', 'Heart rate, reading 3', 'beats/min', 'MEX/BLOODPRE: rr_hr3', '', 0, 'v'),
 ('sbp_mean', 'Blood pressure', 'Systolic BP, mean of readings 1 to 3', 'mmHg', 'calculated', 'Mean of the three readings (value used in Table 1)', 1, 'f'),
 ('dbp_mean', 'Blood pressure', 'Diastolic BP, mean of readings 1 to 3', 'mmHg', 'calculated', 'Mean of the three readings (value used in Table 1)', 1, 'f'),
 ('hr_mean', 'Blood pressure', 'Heart rate, mean of readings 1 to 3', 'beats/min', 'calculated', 'Mean of the three readings (value used in Table 1)', 1, 'f'),
 ('pwv_m_s', 'Blood pressure', 'Pulse-wave velocity', 'm/s', 'MEX/PWV: pwv_velocity', '', 1, 'v'),
 ('weight_kg', 'Body size', 'Body weight', 'kg', 'MEX/SOMATOM: som_weight', 'Measured', 1, 'v'), ('height_cm', 'Body size', 'Height', 'cm', 'MEX/SOMATOM: som_height', 'Measured', 1, 'v'),
 ('bmi', 'Body size', 'Body-mass index', 'kg/m²', 'calculated', 'Weight / height²', 1, 'f'), ('waist_cm', 'Body size', 'Waist circumference', 'cm', 'MEX/SOMATOM: som_waist', '', 1, 'v'),
 ('gait_usual_m_s', 'Walking and gait', 'Gait speed, usual pace', 'm/s', 'MEX/GAIT: gait_velocity', 'Entered in cm/s for five participants and converted to m/s', 3, 'v'),
 ('gait_max_m_s', 'Walking and gait', 'Gait speed, maximal pace', 'm/s', 'MEX/GAIT: gait_velocity_max', 'Entered in cm/s for five participants and converted to m/s', 3, 'v'),
 ('gait_walking_aid', 'Walking and gait', 'Walking aid used in the gait test', '1 = yes, 0 = no', 'MEX/GAIT: gait_walker_yn', '', 0, 'v'),
 ('tug_trial1_s', 'Timed up-and-go', 'Timed up-and-go, trial 1', 's', 'MEX/TUG: tug_timer_time', '', 0, 'v'), ('tug_trial2_s', 'Timed up-and-go', 'Timed up-and-go, trial 2', 's', 'MEX/TUG: tug_timer_time_2', '', 0, 'v'),
 ('tug_best_s', 'Timed up-and-go', 'Timed up-and-go, faster trial', 's', 'calculated', 'Minimum of the two trials (value used in Table 1)', 0, 'f'),
 ('tug_walking_aid_trial1', 'Timed up-and-go', 'Walking aid used in trial 1', '1 = yes, 0 = no', 'MEX/TUG: tug_walker_yn', 'No walking aid was recorded for trial 2 in any participant', 0, 'v'),
 ('grip_max_left_kg', 'Grip strength', 'Grip strength, left hand (highest of three)', 'kg', 'MEX/HANDGRIP: greif_m1_left to greif_m3_left', '', 1, 'v'),
 ('grip_max_right_kg', 'Grip strength', 'Grip strength, right hand (highest of three)', 'kg', 'MEX/HANDGRIP: greif_m1_right to greif_m3_right', '', 1, 'v'),
 ('grip_max_kg', 'Grip strength', 'Grip strength, highest value', 'kg', 'calculated', 'Maximum of the two hands (value used in Table 1)', 1, 'f'),
 ('chair_rise_5x_s', 'Five-times chair rise', 'Five-times chair rise, total time', 's', 'MEX/JUMP_5CHRT: jump_5chrt_totaltime', '', 2, 'v'),
 ('tinetti_total', 'Tinetti', 'Tinetti score (0 to 28)', 'points', 'MEX/TINETTI: tinetti_score or item scores', 'Stored total for seven participants; for the other five, 28 minus the points lost on the 16 items (this calculation reproduces the seven stored totals)', 0, 'v'),
 ('tinetti_total_source', 'Tinetti', 'Source of the Tinetti total', '', 'MEX/TINETTI', 'recorded = total stored in the database; derived = calculated from the item scores', None, 't'),
 ('jump_height_max_cm', 'Jump', 'Jump height, highest of three two-leg jumps', 'cm', 'MEX/JUMP_S2LJ: jump_s2lj_jumpheight (three jumps)', '', 0, 'v'),
 ('jump_efi_max_pct', 'Jump', 'Esslinger Fitness Index, highest of three jumps', '%', 'MEX/JUMP_S2LJ: jump_s2lj_efi (three jumps)', '', 0, 'v'),
 ('dxa_fat_pct', 'DXA', 'Body fat (whole body)', '%', 'MEX/DXA_TOTALBODY: dxa_totalbody_fat', '', 1, 'v'), ('dxa_lean_kg', 'DXA', 'Lean mass (whole body)', 'kg', 'MEX/DXA_TOTALBODY: dxa_totalbody_lean_mass', 'Exported in g', 3, 'v'),
 ('dxa_bmc_kg', 'DXA', 'Bone mineral content (whole body)', 'kg', 'MEX/DXA_TOTALBODY: dxa_totalbody_bmc', 'Exported in g', 3, 'v'),
 ('dxa_spine_bmd', 'DXA', 'Lumbar spine BMD', 'g/cm²', 'MEX/DXA_APSPINE: dxa_apspine_bmd', '', 3, 'v'), ('dxa_spine_t', 'DXA', 'Lumbar spine T-score', '', 'MEX/DXA_APSPINE: dxa_apspine_t_score', '', 1, 'v'),
 ('dxa_hip_left_bmd', 'DXA', 'Hip BMD, left', 'g/cm²', 'MEX/DXA_HIP: dxa_hip_bmd', 'Region (total hip or femoral neck) not stated in the export', 3, 'v'), ('dxa_hip_left_t', 'DXA', 'Hip T-score, left', '', 'MEX/DXA_HIP: dxa_hip_t_score', '', 1, 'v'),
 ('dxa_hip_right_bmd', 'DXA', 'Hip BMD, right', 'g/cm²', 'MEX/DXA_HIP: dxa_hip_bmd_right', 'Region (total hip or femoral neck) not stated in the export', 3, 'v'), ('dxa_hip_right_t', 'DXA', 'Hip T-score, right', '', 'MEX/DXA_HIP: dxa_hip_t_score_right', '', 1, 'v')]
names = [v[0] for v in V]; assert len(set(names)) == len(names)

X = pd.DataFrame(index=M.index)
X['donor'] = M.index; X['group'] = M.group.map({'HIGH': 'High mGFR', 'LOW': 'Low mGFR'}); X['sex'] = M.sex; X['age_years'] = M.age.astype(int)
X['mgfr_indexed_manuscript'] = M.mGFR.round(1); X['mgfr_absolute'] = Wd.mgfr_abs
X['bsa_dubois_m2'] = (0.007184 * Wd.weight_kg ** 0.425 * Wd.height_cm ** 0.725)
X['mgfr_indexed_recalculated'] = (Wd.mgfr_abs * 1.73 / X.bsa_dubois_m2).round(1); X['bsa_dubois_m2'] = X.bsa_dubois_m2.round(4)
X['kdigo_gfr_category'] = M.kdigo_g; X['creatinine_umol_l'] = Wd.crea_s_umol_l; X['egfr_ckdepi2009'] = Wd.egfr_ckdepi2009
for i in (1, 2, 3):
    for p in ('sbp', 'dbp', 'hr'): X[f'{p}{i}'] = Wd[f'{p}{i}']
for p in ('sbp', 'dbp', 'hr'): X[f'{p}_mean'] = Wd[f'{p}_mean_1to3']
X['pwv_m_s'] = Wd.pwv_m_s; X['weight_kg'] = Wd.weight_kg; X['height_cm'] = Wd.height_cm; X['bmi'] = M.bmi; X['waist_cm'] = Wd.waist_cm
X['gait_usual_m_s'] = Wd.gait_usual_m_s; X['gait_max_m_s'] = Wd.gait_max_m_s; X['gait_walking_aid'] = Wd.gait_walker
X['tug_trial1_s'] = Wd.tug_trial1_s; X['tug_trial2_s'] = Wd.tug_trial2_s; X['tug_best_s'] = Wd.tug_best_s; X['tug_walking_aid_trial1'] = Wd.tug_walker_trial1
X['grip_max_left_kg'] = Wd.grip_max_left_kg; X['grip_max_right_kg'] = Wd.grip_max_right_kg; X['grip_max_kg'] = Wd.grip_max_kg; X['chair_rise_5x_s'] = Wd.chair_rise_5x_s
X['tinetti_total'] = Wd.tinetti_total; X['tinetti_total_source'] = Wd.tinetti_total_source
X['jump_height_max_cm'] = Wd.jump_s2lj_height_max_cm; X['jump_efi_max_pct'] = Wd.jump_s2lj_efi_max_pct
lean_g = pd.to_numeric(raw['MEX/DXA_TOTALBODY/t_dxa_totalbody_dxa_totalbody_lean_mass']); bmc_g = pd.to_numeric(raw['MEX/DXA_TOTALBODY/t_dxa_totalbody_dxa_totalbody_bmc']); assert (lean_g == lean_g.round()).all() and (bmc_g == bmc_g.round()).all()
X['dxa_fat_pct'] = Wd.dxa_fat_pct; X['dxa_lean_kg'] = lean_g / 1000; X['dxa_bmc_kg'] = bmc_g / 1000          # stored as whole grams, so kg to three decimals is exact
assert np.allclose(X.dxa_lean_kg, Wd.dxa_lean_kg, atol=0.0051) and np.allclose(X.dxa_bmc_kg, Wd.dxa_bmc_kg); X['dxa_spine_bmd'] = Wd.dxa_spine_bmd; X['dxa_spine_t'] = Wd.dxa_spine_t
X['dxa_hip_left_bmd'] = Wd.dxa_hip_left_bmd; X['dxa_hip_left_t'] = Wd.dxa_hip_left_t; X['dxa_hip_right_bmd'] = Wd.dxa_hip_right_bmd; X['dxa_hip_right_t'] = Wd.dxa_hip_right_t
X = X[names]
# internal consistency of the derived columns with their components (these are formulas in the workbook)
assert np.allclose(X[['sbp1', 'sbp2', 'sbp3']].mean(axis=1).round(1), X.sbp_mean) and np.allclose(X[['dbp1', 'dbp2', 'dbp3']].mean(axis=1).round(1), X.dbp_mean) and np.allclose(X[['hr1', 'hr2', 'hr3']].mean(axis=1).round(1), X.hr_mean)
assert (X[['tug_trial1_s', 'tug_trial2_s']].min(axis=1) == X.tug_best_s).all() and (X[['grip_max_left_kg', 'grip_max_right_kg']].max(axis=1) == X.grip_max_kg).all()
assert np.allclose((X.weight_kg / (X.height_cm / 100) ** 2).round(1), X.bmi) and np.allclose(X.mgfr_indexed_recalculated, Wd.mgfr_indexed_recalc) and np.allclose(X.bsa_dubois_m2, Wd.bsa_dubois, atol=5e-5)
assert (X.tug_walking_aid_trial1.isin([0, 1])).all() and (pd.to_numeric(raw['MEX/TUG/t_tug_tug_walker_yn_2']) == 0).all()
assert np.allclose(pd.to_numeric(raw['MEX/MGFR/t_mgfr_mgfr_mgfr']), X.mgfr_absolute)

# ---- missing items: every empty cell must be explained, and every explanation must correspond to empty cells
r = lambda col: raw[col]
MISS = [  # (domain, variables, donor, status as recorded, recorded reason / comment, check)
 ('GFR', ['creatinine_umol_l', 'egfr_ckdepi2009'], 'LOW5', 'No laboratory results for this participant', 'All laboratory result fields of the export are empty', M.loc['LOW5', ['crea', 'hgb', 'uacr', 'chol']].isna().all()),
 ('Blood pressure', ['pwv_m_s'], 'LOW5', 'Module recorded as not done (cause code 4)', 'No note; the code is not defined in the data dictionary',
  r('MEX/PWV/t_pwv_pwv_status')['LOW5'] == '0.0' and r('MEX/PWV/t_pwv_pwv_cause')['LOW5'] == '4.0'),
 ('Walking and gait', ['gait_usual_m_s', 'gait_max_m_s', 'gait_walking_aid'], 'LOW3', 'No record in the gait module', 'Reason not documented',
  r('MEX/GAIT/t_gait_gait_status')['LOW3'] == '' and r('MEX/GAIT/t_gait_gait_velocity')['LOW3'] == ''),
 ('Jump', ['jump_height_max_cm', 'jump_efi_max_pct'], 'HIGH6', 'Module recorded as not done (cause code 1)', 'Note in the database: unable to hop because of spinal fusion',
  r('MEX/JUMP_S2LJ/t_jump_s2lj_jump_s2lj_status')['HIGH6'] == '0.0' and r('MEX/JUMP_S2LJ/t_jump_s2lj_jump_s2lj_cause')['HIGH6'] == '1.0' and 'Wirbelversteifung' in r('MEX/JUMP_S2LJ/t_jump_s2lj_jump_s2lj_cause_notes')['HIGH6']),
 ('Jump', ['jump_height_max_cm', 'jump_efi_max_pct'], 'LOW5', 'Module recorded as not done (cause code 4)', 'Note in the database: artificial hip joint, left leg',
  r('MEX/JUMP_S2LJ/t_jump_s2lj_jump_s2lj_status')['LOW5'] == '0.0' and r('MEX/JUMP_S2LJ/t_jump_s2lj_jump_s2lj_cause')['LOW5'] == '4.0' and 'Hüftgelenk' in r('MEX/JUMP_S2LJ/t_jump_s2lj_jump_s2lj_cause_notes')['LOW5']),
 ('DXA', ['dxa_hip_left_bmd', 'dxa_hip_left_t', 'dxa_hip_right_bmd', 'dxa_hip_right_t'], 'HIGH2', 'Excluded from the hip scan (cause code 8)', 'Note in the database: hip replacement on both sides',
  r('MEX/DXA_HIP/t_dxa_hip_dxa_hip_excl')['HIGH2'] == '1.0' and r('MEX/DXA_HIP/t_dxa_hip_dxa_hip_status')['HIGH2'] == '0.0' and r('MEX/DXA_HIP/t_dxa_hip_dxa_hip_cause')['HIGH2'] == '8.0' and 'TEP' in r('MEX/DXA_HIP/t_dxa_hip_dxa_hip_cause_notes')['HIGH2']),
 ('DXA', ['dxa_spine_bmd', 'dxa_spine_t'], 'HIGH4', 'Module recorded as done, but no result entered', 'No note',
  r('MEX/DXA_APSPINE/t_dxa_apspine_dxa_apspine_status')['HIGH4'] == '1.0' and r('MEX/DXA_APSPINE/t_dxa_apspine_dxa_apspine_t_score')['HIGH4'] == '' and r('MEX/DXA_APSPINE/t_dxa_apspine_dxa_apspine_bmd')['HIGH4'] == '')]
assert all(m[5] for m in MISS), [m[:3] for m in MISS if not m[5]]
empty = {(c, d) for c in names for d in X.index if pd.isna(X.loc[d, c])}
explained = {(c, m[2]) for m in MISS for c in m[1]}
assert empty == explained, (empty - explained, explained - empty)
complete = [c for c in names if X[c].notna().all()]
# values to read with caution (each fact checked)
assert X.loc['HIGH3', 'chair_rise_5x_s'] == 4.78 and X.loc['HIGH2', 'dxa_spine_t'] == -1.0 and X.loc['HIGH2', 'dxa_spine_bmd'] == 1.339 and X.loc['LOW5', 'mgfr_indexed_manuscript'] == 9.4
assert (X.loc['HIGH4', 'mgfr_indexed_manuscript'], X.loc['HIGH4', 'mgfr_indexed_recalculated']) == (88.2, 89.6)
dif = (X.mgfr_indexed_manuscript - X.mgfr_indexed_recalculated).abs().round(1); assert dif.drop('HIGH4').max() <= 0.1, dif
cm = sorted(Wd.index[Wd.gait_unit_recorded == 'cm/s']); der = sorted(X.index[X.tinetti_total_source == 'derived']); assert cm == der == ['HIGH1', 'HIGH2', 'HIGH4', 'HIGH5', 'HIGH6']
assert X.index[X.gait_walking_aid == 1].tolist() == ['LOW1'] and X.index[X.tug_walking_aid_trial1 == 1].tolist() == ['LOW1']
zs = r('MEX/DXA_APSPINE/t_dxa_apspine_dxa_apspine_z_score'); zh = r('MEX/DXA_HIP/t_dxa_hip_dxa_hip_z_score'); assert sorted(zs.index[zs != '']) == sorted(zh.index[zh != '']) == ['HIGH3', 'LOW1', 'LOW2', 'LOW3', 'LOW4', 'LOW5', 'LOW6']
assert (Wd.sbp4.notna()).all()
CAUTION = [
 ('LOW5', 'Measured GFR (9.4 indexed, 12.3 absolute)', 'To be checked against the iohexol report: there is no serum creatinine to compare it with, and the participant reported that kidney disease had never been diagnosed.'),
 ('HIGH4', 'Measured GFR, indexed', 'The manuscript uses 88.2; the absolute value and the measured height and weight give 89.6. For all other participants the two agree to within 0.1.'),
 ('HIGH3', 'Five-times chair rise (4.78 s)', 'Implausibly short for five rises.'),
 ('HIGH2', 'Lumbar spine T-score (−1.0 at a BMD of 1.339 g/cm²)', 'The sign is probably reversed; the BMD corresponds to a T-score of about +1.0.'),
 ('HIGH1, HIGH2, HIGH4, HIGH5, HIGH6', 'Gait speed', 'Entered in cm/s in the database and converted to m/s here.'),
 ('HIGH1, HIGH2, HIGH4, HIGH5, HIGH6', 'Tinetti total', 'Not stored in the database; calculated from the 16 item scores. The same calculation reproduces the seven stored totals.'),
 ('LOW1', 'Gait speed and timed up-and-go', 'A walking aid was used in the gait test and in the first trial of the timed up-and-go test.'),
 ('All', 'Blood pressure', 'A fourth reading exists for all 12 participants but is not defined in the data dictionary; it is not included here.'),
 ('HIGH1, HIGH2, HIGH4, HIGH5, HIGH6', 'DXA Z-scores', 'Z-scores of spine and hip are stored for seven participants only and are not included here.')]
NOTAVAIL = [
 ('Walking', 'The export contains no separate walking test (such as a 6-minute walk). The gait module holds two values per participant: gait speed at usual pace and at maximal pace.'),
 ('Gait', 'No step-level gait parameters (step length, cadence, variability) are in the export.'),
 ('Jump', 'Only jump height and the Esslinger Fitness Index of the single two-leg jump are stored; force and power values are not. Hopping and balance tests are stored in separate modules that the data dictionary does not describe; they are not included here.'),
 ('DXA', 'No regional lean mass (arms and legs) and no whole-body bone mineral density are in the export; the region of the hip measurement is not stated.'),
 ('Data dictionary', 'The modules for gait, timed up-and-go, chair rise, jump, Tinetti, DXA, pulse-wave velocity and measured GFR are not described in the data dictionary of 19 November 2026, so their units are those implied by the variable names and value ranges.')]
indict = {v[0]: None for v in V}
for nm, key in [('weight_kg', 'som_weight'), ('height_cm', 'som_height'), ('waist_cm', 'som_waist'), ('sbp1', 'rr_ps1'), ('dbp1', 'rr_pd1'), ('hr1', 'rr_hr1'), ('sbp2', 'rr_ps2'), ('dbp2', 'rr_pd2'), ('hr2', 'rr_hr2'), ('sbp3', 'rr_ps3'), ('dbp3', 'rr_pd3'), ('hr3', 'rr_hr3'),
                ('grip_max_left_kg', 'greif_m1_left'), ('grip_max_right_kg', 'greif_m1_right'), ('creatinine_umol_l', 'crea_s'), ('gait_usual_m_s', 'gait_velocity'), ('tug_trial1_s', 'tug_timer_time'), ('chair_rise_5x_s', 'jump_5chrt_totaltime'),
                ('tinetti_total', 'tinetti_score'), ('jump_height_max_cm', 'jump_s2lj_jumpheight'), ('dxa_fat_pct', 'dxa_totalbody_fat'), ('dxa_spine_bmd', 'dxa_apspine_bmd'), ('dxa_hip_left_bmd', 'dxa_hip_bmd'), ('pwv_m_s', 'pwv_velocity'), ('mgfr_absolute', 'mgfr_mgfr')]:
    indict[nm] = dd(key) is not None
print('documented in the dictionary:', {k: v for k, v in indict.items() if v is not None})
doc_mod = {'MEX/SOMATOM': indict['weight_kg'], 'MEX/BLOODPRE': indict['sbp1'], 'MEX/HANDGRIP': indict['grip_max_left_kg'], 'LAB': indict['creatinine_umol_l'], 'MEX/GAIT': indict['gait_usual_m_s'], 'MEX/TUG': indict['tug_trial1_s'], 'MEX/JUMP_5CHRT': indict['chair_rise_5x_s'],
           'MEX/TINETTI': indict['tinetti_total'], 'MEX/JUMP_S2LJ': indict['jump_height_max_cm'], 'MEX/DXA_TOTALBODY': indict['dxa_fat_pct'], 'MEX/DXA_APSPINE': indict['dxa_spine_bmd'], 'MEX/DXA_HIP': indict['dxa_hip_left_bmd'], 'MEX/PWV': indict['pwv_m_s'], 'MEX/MGFR': indict['mgfr_absolute']}
assert all(doc_mod[m] for m in ['MEX/SOMATOM', 'MEX/BLOODPRE', 'MEX/HANDGRIP', 'LAB']) and not any(doc_mod[m] for m in ['MEX/GAIT', 'MEX/TUG', 'MEX/JUMP_5CHRT', 'MEX/TINETTI', 'MEX/JUMP_S2LJ', 'MEX/DXA_TOTALBODY', 'MEX/DXA_APSPINE', 'MEX/DXA_HIP', 'MEX/PWV', 'MEX/MGFR'])
def documented(src):
    m = src.split(':')[0]; return {True: 'yes', False: 'no'}.get(doc_mod.get(m), '')

# ---- outputs
X.to_csv(f'{DEL}/Function_GFR_per_participant_2026-11-20.csv', index=False, encoding='utf-8')
rows = [{c: (None if pd.isna(X.loc[d, c]) else (X.loc[d, c].item() if hasattr(X.loc[d, c], 'item') else X.loc[d, c])) for c in names} for d in X.index]
json.dump(dict(variables=[dict(name=v[0], domain=v[1], label=v[2], unit=v[3], source=v[4], derivation=v[5], decimals=v[6], kind=v[7], documented=documented(v[4])) for v in V], rows=rows,
               missing=[dict(domain=m[0], variables=m[1], donor=m[2], status=m[3], reason=m[4]) for m in MISS], complete=complete, caution=CAUTION, notavail=NOTAVAIL),
          open(f'{OUT}/function_gfr_content.json', 'w', encoding='utf-8'), ensure_ascii=False, indent=1)
print(X.shape, '| empty cells:', len(empty), '| columns complete for all 12:', len(complete), 'of', len(names))
print('missing by variable:', {c: [d for d in X.index if pd.isna(X.loc[d, c])] for c in names if X[c].isna().any()})
