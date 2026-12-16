// Word version of Table 1: title, three-column table with section headings and indented sub-rows, footnotes, and a last page of notes for review.
// All text comes from out/table1_content.json (written by 17_table1_docs.py), so the Word file and the Markdown table cannot drift apart.
const fs = require('fs');
const { Document, Packer, Paragraph, TextRun, Table, TableRow, TableCell, WidthType, AlignmentType, BorderStyle, Footer, PageNumber, LevelFormat, VerticalAlign } = require('docx');
const C = JSON.parse(fs.readFileSync('/home/claude/clin/ms/out/table1_content.json', 'utf8'));
const OUTFILE = process.argv[2];
const FONT = 'Arial', W = [4338, 2650, 2650], TOTAL = W.reduce((a, b) => a + b, 0);       // A4 with 2 cm margins: 9638 DXA of text width
const NONE = { style: BorderStyle.NONE, size: 0, color: 'FFFFFF' }, THICK = { style: BorderStyle.SINGLE, size: 12, color: '000000' }, THIN = { style: BorderStyle.SINGLE, size: 4, color: '000000' };
const SZ = 17;                                                                              // 8.5 pt in the table, so that table and footnotes fill two pages
// text with ^...^ superscripts -> runs
function runs(text, opt = {}) {
  return text.split(/\^([^^]+)\^/).map((t, i) => new TextRun({ text: t, font: FONT, size: opt.size || SZ, bold: !!opt.bold, superScript: i % 2 === 1 })).filter((r, i, a) => true);
}
function cell(children, width, o = {}) {
  return new TableCell({ children, width: { size: width, type: WidthType.DXA }, columnSpan: o.span, verticalAlign: VerticalAlign.CENTER,
    margins: { top: o.top === undefined ? 6 : o.top, bottom: 6, left: 60, right: 60 },
    borders: { top: o.borderTop || NONE, bottom: o.borderBottom || NONE, left: NONE, right: NONE } });
}
const para = (children, o = {}) => new Paragraph({ children, alignment: o.align || AlignmentType.LEFT, indent: o.indent ? { left: o.indent } : undefined, spacing: { before: 0, after: 0, line: 228 }, keepNext: !!o.keepNext });

const rows = [];
rows.push(new TableRow({ tableHeader: true, cantSplit: true, children: [
  cell([para(runs(C.columns[0], { bold: true }))], W[0], { borderTop: THICK, borderBottom: THIN, top: 50 }),
  cell([para(runs(C.columns[1], { bold: true }), { align: AlignmentType.CENTER }), para(runs(C.column_n, { bold: true }), { align: AlignmentType.CENTER })], W[1], { borderTop: THICK, borderBottom: THIN, top: 50 }),
  cell([para(runs(C.columns[2], { bold: true }), { align: AlignmentType.CENTER }), para(runs(C.column_n, { bold: true }), { align: AlignmentType.CENTER })], W[2], { borderTop: THICK, borderBottom: THIN, top: 50 }) ] }));
// Page breaks: a section heading stays with its first row, short sections (up to six rows) stay on one page, and a row stays with its indented sub-rows
const keep = C.rows.map(r => r.kind === 'section');
for (let i = 0, start = 0; i <= C.rows.length; i++) {
  if (i === C.rows.length || C.rows[i].kind === 'section') { if (i - start <= 7) for (let j = start; j < i - 1; j++) keep[j] = true; start = i; }
}
C.rows.forEach((r, i) => { if (i + 1 < C.rows.length && C.rows[i + 1].level === 1) keep[i] = true; });
C.rows.forEach((r, i) => {
  const last = i === C.rows.length - 1, bb = last ? THICK : NONE, label = r.label + r.symbol, k = keep[i];
  if (r.kind === 'section') {
    rows.push(new TableRow({ cantSplit: true, children: [cell([para(runs(label, { bold: true }), { keepNext: k })], TOTAL, { span: 3, top: 56 })] }));
  } else {
    rows.push(new TableRow({ cantSplit: true, children: [
      cell([para(runs(label), { indent: 170 + 300 * r.level, keepNext: k })], W[0], { borderBottom: bb }),
      cell([para(runs(r.high), { align: AlignmentType.CENTER, keepNext: k })], W[1], { borderBottom: bb }),
      cell([para(runs(r.low), { align: AlignmentType.CENTER, keepNext: k })], W[2], { borderBottom: bb }) ] }));
  }
});
const table = new Table({ rows, width: { size: TOTAL, type: WidthType.DXA }, columnWidths: W,
  borders: { top: NONE, bottom: NONE, left: NONE, right: NONE, insideHorizontal: NONE, insideVertical: NONE } });

const body = [];
body.push(new Paragraph({ spacing: { before: 0, after: 120 }, keepNext: true, children: [new TextRun({ text: C.title + C.title_symbol, font: FONT, size: 21, bold: true })] }));
body.push(table);
C.footnotes.forEach(([s, t], i) => body.push(new Paragraph({ spacing: { before: i === 0 ? 80 : 0, after: 30, line: 210 }, alignment: AlignmentType.LEFT,
  children: [new TextRun({ text: s + ' ', font: FONT, size: 15 }), new TextRun({ text: t, font: FONT, size: 15 })] })));
body.push(new Paragraph({ pageBreakBefore: true, spacing: { before: 0, after: 160 }, keepNext: true, children: [new TextRun({ text: C.notes_title, font: FONT, size: 22, bold: true })] }));
C.notes.forEach(n => {
  body.push(new Paragraph({ numbering: { reference: 'notes', level: 0 }, spacing: { before: 0, after: 110, line: 270 },
    children: [new TextRun({ text: n.head + '.' + (n.text ? ' ' : ''), font: FONT, size: 19, bold: true }), new TextRun({ text: n.text, font: FONT, size: 19 })] }));
  n.sub.forEach(t => body.push(new Paragraph({ numbering: { reference: 'notes', level: 1 }, spacing: { before: 0, after: 80, line: 270 }, children: [new TextRun({ text: t, font: FONT, size: 19 })] })));
});
const footer = new Footer({ children: [new Paragraph({ style: 'FooterText', alignment: AlignmentType.CENTER, children: [
  new TextRun({ text: C.footer + '  |  page ', font: FONT, size: 15, color: '666666' }), new TextRun({ children: [PageNumber.CURRENT], font: FONT, size: 15, color: '666666' }),
  new TextRun({ text: ' of ', font: FONT, size: 15, color: '666666' }), new TextRun({ children: [PageNumber.TOTAL_PAGES], font: FONT, size: 15, color: '666666' }) ] })] });
const doc = new Document({
  title: 'Table 1. Baseline characteristics of the participants', description: 'Draft for review', creator: '',
  styles: { default: { document: { run: { font: FONT, size: 20 } } }, paragraphStyles: [{ id: 'FooterText', name: 'Footer Text', basedOn: 'Normal', run: { font: FONT, size: 15, color: '666666' } }] },
  numbering: { config: [{ reference: 'notes', levels: [
    { level: 0, format: LevelFormat.DECIMAL, text: '%1.', alignment: AlignmentType.LEFT, style: { paragraph: { indent: { left: 420, hanging: 420 } }, run: { font: FONT, size: 19, bold: true } } },
    { level: 1, format: LevelFormat.LOWER_LETTER, text: '(%2)', alignment: AlignmentType.LEFT, style: { paragraph: { indent: { left: 900, hanging: 480 } }, run: { font: FONT, size: 19 } } } ] }] },
  sections: [{ properties: { page: { size: { width: 11906, height: 16838 }, margin: { top: 794, bottom: 794, left: 1134, right: 1134, footer: 400 } } }, footers: { default: footer }, children: body }] });
Packer.toBuffer(doc).then(buf => { fs.writeFileSync(OUTFILE, buf); console.log('written', OUTFILE, buf.length, 'bytes;', C.rows.length, 'table rows;', C.footnotes.length, 'footnotes'); });
