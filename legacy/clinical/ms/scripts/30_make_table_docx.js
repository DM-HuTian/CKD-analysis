// NEJM-style baseline table as .docx. Generalised from legacy/clinical/ms/scripts/26_table1_nejm_docx.js (12-07):
// all numbers and text come from the JSON written by the analysis; this script only lays them out.
// JSON: { title, columns: [[ [text, italic?], ... ], ...], fields: [...], widths: [...], landscape, footer, rows: [...], footnotes: [[letter, text], ...] }
// Footnote letters are written ^x^ in the JSON and set as superscript.
const fs = require('fs');
const { Document, Packer, Paragraph, TextRun, Table, TableRow, TableCell, WidthType, AlignmentType, BorderStyle, Footer, PageNumber,
        VerticalAlign, ShadingType, TabStopType, PageOrientation } = require('docx');
const [JSONFILE, OUTFILE] = process.argv.slice(2);
const C = JSON.parse(fs.readFileSync(JSONFILE, 'utf8'));
const FONT = 'Arial', SZ = 16, SZN = 14;                                   // 8 pt table, 7 pt footnotes
const RED = '9E1B1E', CREAM = 'FBF6EA', ZEBRA = 'FDF8EC', RULE = 'E3DCC8', BOX = '8C8C8C';
const NONE = { style: BorderStyle.NONE, size: 0, color: 'FFFFFF' }, B_BOX = { style: BorderStyle.SINGLE, size: 4, color: BOX };
const B_RULE = { style: BorderStyle.SINGLE, size: 2, color: RULE }, B_HEAD = { style: BorderStyle.SINGLE, size: 6, color: '595959' };
const W = C.widths, TW = W.reduce((a, b) => a + b, 0), NC = W.length;
const PAGE_W = C.landscape ? 16838 : 11906, PAGE_H = C.landscape ? 11906 : 16838, MARGIN = 1134;
if (TW !== PAGE_W - 2 * MARGIN) throw new Error(`column widths sum to ${TW}, text width is ${PAGE_W - 2 * MARGIN}`);
if (C.columns.length !== NC || C.fields.length !== NC) throw new Error('columns, fields and widths differ in length');
const txt = (t, o = {}) => new TextRun({ text: t, font: FONT, size: o.size || SZ, bold: !!o.bold, italics: !!o.it, color: o.color, superScript: !!o.sup });
// superscript nine (U+2079) is missing from Word's Arial, so "×10⁹" is written as "×10" plus a superscript "9"
const rich = (t, o = {}) => String(t).replace(/⁹/g, '^9^').split('^').flatMap((part, i) => part ? [txt(part, { ...o, sup: i % 2 === 1 })] : []);
const para = (children, o = {}) => new Paragraph({ children, alignment: o.align || AlignmentType.LEFT, keepNext: !!o.keepNext,
  indent: o.left !== undefined ? { left: o.left + (o.hang || 0), hanging: o.hang || 0 } : undefined, spacing: { before: 0, after: 0, line: 240 } });
function cell(children, j, o = {}) {
  const first = j === 0, last = j === NC - 1;
  return new TableCell({ children, width: { size: W[j], type: WidthType.DXA }, verticalAlign: o.valign || VerticalAlign.CENTER,
    margins: { top: o.top || 14, bottom: o.bottom || 14, left: 80, right: 80 },
    shading: o.fill ? { type: ShadingType.CLEAR, fill: o.fill, color: 'auto' } : undefined,
    borders: { top: o.bTop || NONE, bottom: o.bBottom || B_RULE, left: first ? B_BOX : NONE, right: last ? B_BOX : NONE } });
}
const hdrCell = (lines, j) => cell(lines.map(([t, it]) => para(rich(t, { bold: !it, it: !!it }), { align: j ? AlignmentType.CENTER : AlignmentType.LEFT })), j,
  { bBottom: B_HEAD, valign: VerticalAlign.BOTTOM, top: 60, bottom: 50 });
const mt = C.title.match(/^((?:Supplementary )?Table \d+\.)\s*(.*)$/);
const rows = [new TableRow({ tableHeader: true, cantSplit: true, children: [new TableCell({ columnSpan: NC, width: { size: TW, type: WidthType.DXA },
    margins: { top: 70, bottom: 70, left: 90, right: 90 }, shading: { type: ShadingType.CLEAR, fill: CREAM, color: 'auto' },
    borders: { top: B_BOX, bottom: B_BOX, left: B_BOX, right: B_BOX },
    children: [para([txt(mt[1] + ' ', { bold: true, size: 18, color: RED }), ...rich(mt[2], { bold: true, size: 18 })])] })] }),
  new TableRow({ tableHeader: true, cantSplit: true, children: C.columns.map((lines, j) => hdrCell(lines, j)) })];
const R = C.rows;
R.forEach((r, i) => {
  const fill = i % 2 === 0 ? ZEBRA : undefined, bB = i === R.length - 1 ? B_BOX : B_RULE;
  const keep = r.kind === 'section' || r.kind === 'cat' || r.kind === 'header' || (i + 1 < R.length && R[i + 1].kind === 'level');
  const left = (r.kind === 'level' || r.level === 1) ? 240 : 0;
  const children = C.fields.map((f, j) => {
    if (j === 0) return cell([para(rich(r.label, { bold: r.kind === 'section' }), { left, hang: 300, keepNext: keep })], j, { fill, bBottom: bB });
    return cell([para([txt(r[f] || '')], { align: AlignmentType.CENTER, keepNext: keep })], j, { fill, bBottom: bB });
  });
  rows.push(new TableRow({ cantSplit: true, children }));
});
const table = new Table({ rows, width: { size: TW, type: WidthType.DXA }, columnWidths: W,
  borders: { top: NONE, bottom: NONE, left: NONE, right: NONE, insideHorizontal: NONE, insideVertical: NONE } });
const notes = C.footnotes.map(([s, t], k) => new Paragraph({ spacing: { before: k === 0 ? 120 : 0, after: 30, line: 240 }, keepLines: true,
  indent: { left: 260, hanging: 260 }, tabStops: [{ type: TabStopType.LEFT, position: 260 }], children: [txt(s + '\t' + t, { size: SZN })] }));
const grey = { font: FONT, size: 14, color: '666666' };
const footer = new Footer({ children: [new Paragraph({ style: 'FooterText', alignment: AlignmentType.CENTER, children: [
  new TextRun({ text: C.footer, ...grey }), new TextRun({ children: [PageNumber.CURRENT], ...grey }), new TextRun({ text: ' of ', ...grey }),
  new TextRun({ children: [PageNumber.TOTAL_PAGES], ...grey })] })] });
const doc = new Document({ title: mt[2].replace(/\^[a-z]\^/g, ''), creator: '',
  styles: { default: { document: { run: { font: FONT, size: 20 } } },
    paragraphStyles: [{ id: 'FooterText', name: 'Footer Text', basedOn: 'Normal', run: { font: FONT, size: 14, color: '666666' } }] },
  sections: [{ properties: { page: { size: { width: 11906, height: 16838,   // portrait dimensions; docx swaps them for landscape
      orientation: C.landscape ? PageOrientation.LANDSCAPE : PageOrientation.PORTRAIT },
      margin: { top: 794, bottom: 794, left: MARGIN, right: MARGIN, footer: 400 } } },
    footers: { default: footer }, children: [table, ...notes] }] });
Packer.toBuffer(doc).then(buf => { fs.writeFileSync(OUTFILE, buf); console.log('written', OUTFILE, buf.length, 'bytes'); });
