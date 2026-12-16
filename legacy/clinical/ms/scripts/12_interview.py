# Interview items decoded with the MV-FIT data dictionary (MVFIT-0, German version of 19.11.2026): one row per donor, donor labels only.
# Every item is checked against the dictionary label before it is used, so a change in the dictionary or the export stops the script.
import sys; sys.path.insert(0, '/home/claude/clin/dd/scripts')
from load import *
OUT = '/home/claude/clin/ms/out'
CHECKED = set()
def item(v, must):
    e = dd('mvfit_int_' + v); assert e is not None and must.lower() in e['label'].lower(), (v, e and e['label'])
    CHECKED.add(v)
    return raw['INT/t_int_mvfit_int_' + v]
def yes(v, must, code='1'):
    s = item(v, must); return s.map(lambda x: 1.0 if x in (code, code + '.0') else (np.nan if x in ('', '.A') or MISS.match(x) else 0.0))
I = pd.DataFrame(index=raw.index)
I['htn_dx']      = yes('khk_1', 'erhöhter Blutdruck')                       # physician-diagnosed high blood pressure, ever
I['htn_rx']      = yes('khk_2', 'Medikamtente gegen hohen Blutdruck').fillna(0)   # asked only if diagnosed; prescription in the last 12 months
I['dm_dx']       = yes('diab_1', 'Diabetes mellitus')
I['dm_insulin']  = yes('diab_2c', 'Insulin').fillna(0)
I['dm_tablets']  = yes('diab_2b', 'Tabletten').fillna(0)
I['mi']          = yes('mi_1', 'Herzinfarkt')
I['cath']        = yes('mi_4', 'Herzkatheter')
I['af']          = yes('mi_5', 'Vorhofflimmern')
I['pacemaker']   = yes('mi_5a', 'Herzschrittmacher')
I['cabg']        = yes('mi_8', 'Bypass')
I['valve']       = yes('mi_9', 'Herzklappenfehler')
I['hf']          = yes('herz_1', 'Herzinsuffizienz')
I['stroke']      = yes('stroke_1', 'Schlaganfall')
I['pad']         = yes('khk_10', 'pAVK')
I['vte']         = yes('khk_12', 'Venenthrombose')
I['kidney_dx']   = yes('niere_1', 'Erkrankung der Niere')
I['ckd_dx']      = yes('niere_1_4', 'Chronische Niereninsuffizienz').fillna(0)
I['dyslip']      = yes('stoff_1', 'Fettstoffwechselstörung')
I['gout']        = yes('stoff_2', 'Gicht')
I['thyroid']     = yes('end_1', 'Schilddrüse')
I['lung']        = yes('lunge_1', 'chronische Lungenerkrankung')
I['cancer']      = yes('krebs_1', 'Krebserkrankung')
I['ra']          = yes('rheum_1_1', 'Rheumatoide Arthritis').fillna(0)
I['oa']          = yes('rheum_1_12', 'Arthrose').fillna(0)
I['smoke_ever']  = yes('rau_1', 'jemals Zigaretten')
I['smoke_now']   = yes('rau_3', 'zurzeit Zigaretten').fillna(0)
I['alcohol_4wk'] = yes('alko_2', 'Wie oft trinken Sie Alkohol', code='4').fillna(0)   # four times a week or more
I['acute_6wk']   = yes('beschwerden_2', 'letzten 6 Wochen eine akute Erkrankung')
I['drugs_ge4']   = yes('med_3', '4 oder mehr verschiedene Medikamente')
I['adr_ever']    = yes('med_4', 'unerwünschte Arzneimittelwirkung')
I['hosp_12m']    = yes('inan_9', 'letzten 12 Monate zur stationären Behandlung')
I['care_level']  = yes('inan_14', 'Pflegegrad')
I['vacc_card']   = yes('impf_1', 'Impfpass')
cv = [yes('covid_1_1', 'COVID-19'), yes('covid_1_3', 'COVID-19'), yes('covid_1_4', 'COVID-19')]; no = yes('covid_1_0', 'COVID-19'); unk = yes('covid_1_2', 'COVID-19')
I['covid_ever']  = np.where(unk == 1, np.nan, np.where((cv[0] + cv[1] + cv[2]) > 0, 1.0, np.where(no == 1, 0.0, np.nan)))
# GDS-15: 0 = Nein, 1 = Ja in the dictionary; items 1, 5, 7, 11 and 13 score when answered "no"
GDS = {1: 'zufrieden', 2: 'aufgegeben', 3: 'unausgefüllt', 4: 'langweilig', 5: 'guter Laune', 6: 'Angst', 7: 'glücklich', 8: 'hilflos', 9: 'zu Hause', 10: 'Gedächtnis', 11: 'schön, jetzt zu leben', 12: 'wertlos',
       13: 'voller Energie', 14: 'hoffnungslos', 15: 'besser geht'}          # item order of the standard 15-item scale
g = pd.DataFrame({k: yes(f'gds_{k}', GDS[k]) for k in range(1, 16)}); assert g.notna().all().all()
assert all(dd(f'mvfit_int_gds_{k}')['values'] == [['0', 'Nein'], ['1', 'Ja']] for k in range(1, 16))
for k in (1, 5, 7, 11, 13): g[k] = 1 - g[k]
I['gds15'] = g.sum(axis=1)
I['cvd'] = I[['mi', 'hf', 'stroke', 'pad', 'cabg']].max(axis=1)                 # myocardial infarction, heart failure, stroke, peripheral arterial disease or bypass surgery
I['cardiomet_n'] = I[['htn_dx', 'dm_dx', 'mi', 'hf', 'af', 'stroke', 'pad']].sum(axis=1)
I['smoking'] = np.where(I.smoke_now == 1, 'current', np.where(I.smoke_ever == 1, 'former', 'never'))
I.insert(0, 'group', W.set_index('donor')['group']); I.index.name = 'donor'
assert I.drop(columns=['covid_ever']).notna().all().all()
I.to_csv(f'{OUT}/interview_decoded.csv')
pd.set_option('display.width', 300); pd.set_option('display.max_columns', 60)
print(I.T.to_string())
print('interview items checked against the dictionary label:', len(CHECKED))
