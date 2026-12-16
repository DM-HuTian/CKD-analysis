// Baseline table in the layout of Table 2 of the NEJM article (characteristics at baseline): one row per characteristic, medians (IQR) and no. (%),
// difference between the groups (low minus high mGFR, 95% CI), plus a P-value column (Fisher's exact or exact Mann-Whitney test). All text comes from the JSON written in the
// analysis (results/table1_nejm/table1_nejm.json); this script only lays it out. A4 portrait, 2 cm margins (text width 9638 DXA).
const fs = require('fs');
const { Document, Packer, Paragraph, TextRun, Table, TableRow, TableCell, WidthType, AlignmentType, BorderStyle, Footer, PageNumber, VerticalAlign, ShadingType, TabStopType } = require('docx');
const [JSONFILE, OUTFILE] = process.argv.slice(2);
const C = JSON.parse(fs.readFileSync(JSONFILE, 'utf8'));
const FONT = 'Arial', SZ = 16, SZN = 14;                                   // 8 pt table, 7 pt footnotes
const RED = '9E1B1E', CREAM = 'FBF6EA', ZEBRA = 'FDF8EC', RULE = 'E3DCC8', BOX = '8C8C8C';
const NONE = { style: BorderStyle.NONE, size: 0, color: 'FFFFFF' }, B_BOX = { style: BorderStyle.SINGLE, size: 4, color: BOX };
const B_RULE = { style: BorderStyle.SINGLE, size: 2, color: RULE }, B_HEAD = { style: BorderStyle.SINGLE, size: 6, color: '595959' };
const W = [3518, 1700, 1700, 1920, 800], TW = W.reduce((a, b) => a + b, 0);
if (TW !== 9638) throw new Error('column widths');
const txt = (t, o = {}) => new TextRun({ text: t, font: FONT, size: o.size || SZ, bold: !!o.bold, italics: !!o.it, color: o.color, superScript: !!o.sup });
// footnote letters are marked ^a^ in the JSON and set as superscript; superscript nine (U+2079) is missing from Word's Arial,
// so "×10⁹" is written as "×10" plus a superscript "9"
const rich = (t, o = {}) => t.replace(/⁹/g, '^9^').split('^').flatMap((part, i) => part ? [txt(part, { ...o, sup: i % 2 === 1 })] : []);
const para = (children, o = {}) => new Paragraph({ children, alignment: o.align || AlignmentType.LEFT, keepNext: !!o.keepNext,
  indent: o.left !== undefined ? { left: o.left + (o.hang || 0), hanging: o.hang || 0 } : undefined, spacing: { before: 0, after: 0, line: 240 } });   // single spacing: a multiple below 1 makes lines overlap in Word
function cell(children, j, o = {}) {
  const first = j === 0, last = j === W.length - 1;
  return new TableCell({ children, width: { size: o.width || W[j], type: WidthType.DXA }, columnSpan: o.span, verticalAlign: o.valign || VerticalAlign.CENTER,
    margins: { top: o.top || 14, bottom: o.bottom || 14, left: 80, right: 80 },
    shading: o.fill ? { type: ShadingType.CLEAR, fill: o.fill, color: 'auto' } : undefined,
    borders: { top: o.bTop || NONE, bottom: o.bBottom || B_RULE, left: first ? B_BOX : NONE, right: (last || o.span) ? B_BOX : NONE } });
}
// ---- header row (repeats on every page)
const hdrCell = (lines, j) => cell(lines.map(([t, it]) => para(rich(t, { bold: !it, it }),{ align: j ? AlignmentType.CENTER : AlignmentType.LEFT })), j,
  { bBottom: B_HEAD, valign: VerticalAlign.BOTTOM, top: 60, bottom: 50 });
const [c0, c1, c2, c3, c4] = C.columns;
const mt = C.title.match(/^(Table \d+\.)\s*(.*)$/);
const rows = [new TableRow({ tableHeader: true, cantSplit: true, children: [new TableCell({ columnSpan: 5, width: { size: TW, type: WidthType.DXA },
  margins: { top: 70, bottom: 70, left: 90, right: 90 }, shading: { type: ShadingType.CLEAR, fill: CREAM, color: 'auto' },
  borders: { top: B_BOX, bottom: B_BOX, left: B_BOX, right: B_BOX },
  children: [para([txt(mt[1] + ' ', { bold: true, size: 18, color: RED }), ...rich(mt[2], { bold: true, size: 18 })])] })] }),
  new TableRow({ tableHeader: true, cantSplit: true, children: [
  hdrCell([[c0]], 0), hdrCell([[c1], [C.n]], 1), hdrCell([[c2], [C.n]], 2),
  hdrCell([[c3], ['low minus high mGFR', true]], 3), hdrCell([[c4]], 4)] })];
// ---- body: alternate shading, bold section rows, indented level rows, hanging indent for wrapped labels
const R = C.rows;
R.forEach((r, i) => {
  const fill = i % 2 === 0 ? ZEBRA : undefined, lastRow = i === R.length - 1, bB = lastRow ? B_BOX : B_RULE;
  const keep = r.kind === 'section' || r.kind === 'cat' || r.kind === 'header' || (i + 1 < R.length && R[i + 1].kind === 'level');
  const left = r.kind === 'level' || r.level === 1 ? 240 : 0;
  const label = para(rich(r.label, { bold: r.kind === 'section' }), { left, hang: 300, keepNext: keep });
  const val = t => para([txt(t || '')], { align: AlignmentType.CENTER, keepNext: keep });
  rows.push(new TableRow({ cantSplit: true, children: [cell([label], 0, { fill, bBottom: bB }), cell([val(r.high)], 1, { fill, bBottom: bB }), cell([val(r.low)], 2, { fill, bBottom: bB }),
    cell([val(r.diff)], 3, { fill, bBottom: bB }), cell([val(r.P_value)], 4, { fill, bBottom: bB })] }));
});
const table = new Table({ rows, width: { size: TW, type: WidthType.DXA }, columnWidths: W,
  borders: { top: NONE, bottom: NONE, left: NONE, right: NONE, insideHorizontal: NONE, insideVertical: NONE } });
// ---- footnotes: symbol, tab, text with hanging indent
const notes = C.footnotes.map(([s, t], k) => new Paragraph({ spacing: { before: k === 0 ? 120 : 0, after: 30, line: 240 }, keepLines: true, indent: { left: 260, hanging: 260 },
  tabStops: [{ type: TabStopType.LEFT, position: 260 }], children: [txt(s + '\t' + t, { size: SZN })] }));          // letters in the list at full size, for print
const footer = new Footer({ children: [new Paragraph({ style: 'FooterText', alignment: AlignmentType.CENTER, children: [
  new TextRun({ text: 'Baseline characteristics of the 12 participants, NEJM-style layout (data as of 20 November 2026)  |  for internal use  |  page ', font: FONT, size: 14, color: '666666' }),
  new TextRun({ children: [PageNumber.CURRENT], font: FONT, size: 14, color: '666666' }), new TextRun({ text: ' of ', font: FONT, size: 14, color: '666666' }),
  new TextRun({ children: [PageNumber.TOTAL_PAGES], font: FONT, size: 14, color: '666666' })] })] });
const doc = new Document({ title: 'Characteristics of the participants at baseline', creator: '',
  styles: { default: { document: { run: { font: FONT, size: 20 } } }, paragraphStyles: [{ id: 'FooterText', name: 'Footer Text', basedOn: 'Normal', run: { font: FONT, size: 14, color: '666666' } }] },
  sections: [{ properties: { page: { size: { width: 11906, height: 16838 }, margin: { top: 794, bottom: 794, left: 1134, right: 1134, footer: 400 } } },
    footers: { default: footer }, children: [table, ...notes] }] });
Packer.toBuffer(doc).then(buf => { fs.writeFileSync(OUTFILE, buf); console.log('written', OUTFILE, buf.length, 'bytes'); });
