// Word (print) version of Baseline_characteristics_2026-11-20.xlsx.
// Part 1 (portrait): Table 1 by group, from the sheet "Table1". Part 2 (landscape): each participant, from the sheet "Data", transposed so that
// participants are columns and characteristics are rows. All text comes from the JSON written by 23_baseline_print_prep.py.
const fs = require('fs');
const { Document, Packer, Paragraph, TextRun, Table, TableRow, TableCell, WidthType, AlignmentType, BorderStyle, Footer, PageNumber, VerticalAlign, ShadingType, PageOrientation } = require('docx');
const [JSONFILE, OUTFILE] = process.argv.slice(2);
const C = JSON.parse(fs.readFileSync(JSONFILE, 'utf8'));
const FONT = 'Arial';
const NONE = { style: BorderStyle.NONE, size: 0, color: 'FFFFFF' }, THICK = { style: BorderStyle.SINGLE, size: 12, color: '000000' }, THIN = { style: BorderStyle.SINGLE, size: 4, color: '000000' };
const HAIR = { style: BorderStyle.SINGLE, size: 2, color: 'BFBFBF' }, VSEP = { style: BorderStyle.SINGLE, size: 4, color: '808080' };
const runs = (text, o = {}) => String(text).split(/\^([^^]+)\^/).map((t, i) => new TextRun({ text: t, font: FONT, size: o.size, bold: !!o.bold, superScript: i % 2 === 1 }));
const para = (children, o = {}) => new Paragraph({ children, alignment: o.align || AlignmentType.LEFT, indent: o.indent ? { left: o.indent } : undefined, spacing: { before: 0, after: 0, line: o.line || 228 }, keepNext: !!o.keepNext });
function cell(children, width, o = {}) {
  return new TableCell({ children, width: { size: width, type: WidthType.DXA }, columnSpan: o.span, verticalAlign: VerticalAlign.CENTER,
    margins: { top: o.top === undefined ? 6 : o.top, bottom: o.bottom === undefined ? 6 : o.bottom, left: o.lr === undefined ? 60 : o.lr, right: o.lr === undefined ? 60 : o.lr },
    shading: o.fill ? { type: ShadingType.CLEAR, fill: o.fill, color: 'auto' } : undefined,
    borders: { top: o.borderTop || NONE, bottom: o.borderBottom || NONE, left: o.borderLeft || NONE, right: NONE } });
}
const tableOf = (rows, W) => new Table({ rows, width: { size: W.reduce((a, b) => a + b, 0), type: WidthType.DXA }, columnWidths: W,
  borders: { top: NONE, bottom: NONE, left: NONE, right: NONE, insideHorizontal: NONE, insideVertical: NONE } });
const note = (text, o = {}) => new Paragraph({ spacing: { before: o.first ? 90 : 0, after: 30, line: 210 }, children: runs(text, { size: o.size || 15 }) });
const title = (text, o = {}) => new Paragraph({ spacing: { before: 0, after: 120 }, keepNext: true, children: [new TextRun({ text, font: FONT, size: 21, bold: true })] });

// ------------------------------------------------------------------ Part 1: Table 1 (A4 portrait, 2 cm margins: 9638 DXA)
const W1 = [4338, 2650, 2650], SZ1 = 17;
const r1 = [new TableRow({ tableHeader: true, cantSplit: true, children: C.t1_columns.map((t, j) => {
  const m = j === 0 ? [t] : [t.replace(/ \(n = \d+\)$/, ''), (t.match(/\(n = \d+\)$/) || [''])[0]];
  return cell(m.map(x => para(runs(x, { size: SZ1, bold: true }), { align: j ? AlignmentType.CENTER : AlignmentType.LEFT })), W1[j], { borderTop: THICK, borderBottom: THIN, top: 50, bottom: 30 }); }) })];
const T = C.t1_rows;
const keep1 = T.map(r => r.kind !== 'row');                                       // headings and sub-headings stay with the next row
T.forEach((r, i) => { if (i + 1 < T.length && T[i + 1].level > r.level && r.kind === 'row') keep1[i] = true; });
T.forEach((r, i) => {
  const bb = i === T.length - 1 ? THICK : NONE;
  if (r.kind === 'section') r1.push(new TableRow({ cantSplit: true, children: [cell([para(runs(r.label, { size: SZ1, bold: true }), { keepNext: true })], 9638, { span: 3, top: 56 })] }));
  else r1.push(new TableRow({ cantSplit: true, children: [
    cell([para(runs(r.label, { size: SZ1 }), { indent: 170 + 300 * (r.level - 1), keepNext: keep1[i] })], W1[0], { borderBottom: bb }),
    cell([para(runs(r.high, { size: SZ1 }), { align: AlignmentType.CENTER, keepNext: keep1[i] })], W1[1], { borderBottom: bb }),
    cell([para(runs(r.low, { size: SZ1 }), { align: AlignmentType.CENTER, keepNext: keep1[i] })], W1[2], { borderBottom: bb }) ] }));
});
// footnote: which characteristics have fewer than six values per group (checked against the workbook)
const key = C.counts.map(([l, h, lo]) => `${l}|${h}|${lo}`).sort().join(';');
const expected = ['Estimated GFR (CKD-EPI 2009) (mL/min/1.73 m²)|6|5', 'HDL cholesterol (mmol/L)|6|5', 'Haemoglobin (g/dL)|6|5', 'HbA1c (%)|6|5', 'Hip T-score, lower side|5|6', 'Jump height, highest of three jumps (cm)|5|5',
  'LDL cholesterol (mmol/L)|6|5', 'Leukocytes (10⁹/L)|6|5', 'Lymphocytes (10⁹/L)|6|5', 'Potassium (mmol/L)|6|5', 'Pulse-wave velocity (m/s)|6|5', 'Serum creatinine (µmol/L)|6|5', 'Serum urea (mmol/L)|6|5',
  'Serum uric acid (µmol/L)|6|5', 'Total cholesterol (mmol/L)|6|5', 'Triglycerides (mmol/L)|6|5', 'Urinary albumin-to-creatinine ratio (mg/g)|6|5', 'Usual gait speed (m/s)|6|5'].sort().join(';');
if (key !== expected) throw new Error('the numbers of available values differ from the footnote: ' + key);
const part1 = [title(C.t1_title), tableOf(r1, W1),
  note('Values are mean ± SD (range) or, where stated, median (range); counts are numbers of participants. Participants were selected from the two ends of the measured GFR distribution.', { first: true }),
  note('Values were available for five participants in the low group for creatinine, estimated GFR, urea, uric acid, albumin-to-creatinine ratio and all laboratory values (one participant has no laboratory results), pulse-wave velocity and gait speed; for five in each group for jump height; and for five in the high group for the hip T-score.'),
  note('Cardiovascular disease: myocardial infarction, heart failure, stroke, peripheral arterial disease or coronary bypass surgery. Grip strength is the highest of three measurements with each hand. Hip T-score is the lower of the two sides.'),
  note('GFR denotes glomerular filtration rate, KDIGO Kidney Disease: Improving Global Outcomes, CKD-EPI Chronic Kidney Disease Epidemiology Collaboration, HbA1c glycated haemoglobin, LDL low-density lipoprotein, and HDL high-density lipoprotein.')];

// ------------------------------------------------------------------ Part 2: each participant (A4 landscape, 1.27 cm margins: 15398 DXA)
const SZ2 = 15, LABW = 3998, COLW = 950, W2 = [LABW, ...Array(12).fill(COLW)];
const hdr = [
  new TableRow({ tableHeader: true, cantSplit: true, children: [cell([para(runs('', { size: SZ2 }))], LABW, { borderTop: THICK, top: 40 }),
    cell([para(runs('High mGFR (n = 6)', { size: SZ2, bold: true }), { align: AlignmentType.CENTER })], COLW * 6, { span: 6, borderTop: THICK, borderBottom: THIN, top: 40 }),
    cell([para(runs('Low mGFR (n = 6)', { size: SZ2, bold: true }), { align: AlignmentType.CENTER })], COLW * 6, { span: 6, borderTop: THICK, borderBottom: THIN, borderLeft: VSEP, top: 40 })] }),
  new TableRow({ tableHeader: true, cantSplit: true, children: [cell([para(runs('Characteristic', { size: SZ2, bold: true }))], LABW, { borderBottom: THIN, top: 30, bottom: 30 }),
    ...C.donors.map((d, j) => cell([para(runs(d, { size: SZ2, bold: true }), { align: AlignmentType.CENTER })], COLW, { borderBottom: THIN, borderLeft: j === 6 ? VSEP : undefined, top: 30, bottom: 30, lr: 30 }))] }) ];
const short = l => l.replace(', mean of three readings', '').replace(' (1 = yes, 0 = no)', '');
const r2 = [...hdr]; const nb = C.bands.length;
C.bands.forEach((b, bi) => {
  r2.push(new TableRow({ cantSplit: true, children: [cell([para(runs(b.band, { size: SZ2, bold: true }), { keepNext: true, line: 204 })], LABW, { top: 46, bottom: 6 }),
    ...Array.from({ length: 12 }, (_, j) => cell([para(runs('', { size: SZ2 }), { keepNext: true, line: 204 })], COLW, { borderLeft: j === 6 ? VSEP : undefined, top: 46, bottom: 6 }))] }));
  b.rows.forEach((r, ri) => {
    const last = bi === nb - 1 && ri === b.rows.length - 1, bb = last ? THICK : HAIR, kn = b.rows.length <= 6 && ri < b.rows.length - 1;   // short sections stay on one page
    r2.push(new TableRow({ cantSplit: true, children: [cell([para(runs(short(r.label), { size: SZ2 }), { indent: 140, line: 204, keepNext: kn })], LABW, { borderBottom: bb, top: 4, bottom: 4 }),
      ...r.values.map((v, j) => cell([para(runs(v, { size: SZ2 }), { align: AlignmentType.CENTER, line: 204, keepNext: kn })], COLW,
        { borderBottom: bb, borderLeft: j === 6 ? VSEP : undefined, fill: r.missing[j] ? 'D9D9D9' : undefined, top: 4, bottom: 4, lr: 30 }))] }));
  });
});
const part2 = [title(C.data_title), tableOf(r2, W2),
  note('Grey cells: missing (' + C.n_missing + ' cells). LOW5 has no laboratory results, and pulse-wave velocity and the jump test were not done for this participant; the jump test was not done for HIGH6; LOW3 has no gait-speed record; hip DXA was not done for HIGH2 (bilateral hip replacement).', { first: true }),
  note('Grip strength appears again in the row for the participant’s sex; the row for the other sex is left blank. For yes/no items, 1 = yes and 0 = no. Blood pressure and heart rate are means of three readings.'),
  ...C.notes.map(([s, t]) => note(s + ' ' + t))];

const footer = new Footer({ children: [new Paragraph({ style: 'FooterText', alignment: AlignmentType.CENTER, children: [
  new TextRun({ text: 'Baseline characteristics of the 12 participants (data as of 20 November 2026)  |  for internal use  |  page ', font: FONT, size: 14, color: '666666' }),
  new TextRun({ children: [PageNumber.CURRENT], font: FONT, size: 14, color: '666666' }), new TextRun({ text: ' of ', font: FONT, size: 14, color: '666666' }),
  new TextRun({ children: [PageNumber.TOTAL_PAGES], font: FONT, size: 14, color: '666666' })] })] });
const doc = new Document({ title: 'Baseline characteristics of the 12 participants', creator: '', styles: { default: { document: { run: { font: FONT, size: 20 } } }, paragraphStyles: [{ id: 'FooterText', name: 'Footer Text', basedOn: 'Normal', run: { font: FONT, size: 14, color: '666666' } }] },
  sections: [
    { properties: { page: { size: { width: 11906, height: 16838 }, margin: { top: 794, bottom: 794, left: 1134, right: 1134, footer: 400 } } }, footers: { default: footer }, children: part1 },
    { properties: { page: { size: { width: 11906, height: 16838, orientation: PageOrientation.LANDSCAPE }, margin: { top: 600, bottom: 600, left: 720, right: 720, footer: 320 } } }, footers: { default: footer }, children: part2 } ] });
Packer.toBuffer(doc).then(buf => { fs.writeFileSync(OUTFILE, buf); console.log('written', OUTFILE, buf.length, 'bytes'); });
