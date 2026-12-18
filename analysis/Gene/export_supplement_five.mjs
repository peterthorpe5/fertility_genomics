/** Export a typed public supplement payload as an editable workbook. */
import fs from 'node:fs/promises';
import path from 'node:path';
import assert from 'node:assert/strict';
import {parseArgs} from 'node:util';
import {Workbook, SpreadsheetFile} from '@oai/artifact-tool';

/** Return an Excel column name for a validated, named zero-based index. */
export function columnLabel({index}) {
  if (!Number.isInteger(index) || index < 0) throw new Error('Invalid column index');
  let value = index+1;
  let label = '';
  while (value > 0) {
    label = String.fromCharCode(65+(value-1)%26)+label;
    value = Math.floor((value-1)/26);
  }
  return label;
}
assert.equal(columnLabel({index: 0}), 'A');
assert.equal(columnLabel({index: 25}), 'Z');
assert.equal(columnLabel({index: 26}), 'AA');
assert.equal(columnLabel({index: 69}), 'BR');
assert.throws(() => columnLabel({index: -1}));
assert.throws(() => columnLabel({index: 1.5}));

const {values} = parseArgs({allowPositionals: false, options: {
  'payload-file': {type: 'string'}, 'output-dir': {type: 'string'}, 'preview-dir': {type: 'string'}}});
for (const name of ['payload-file', 'output-dir', 'preview-dir']) {
  if (!values[name] || !path.isAbsolute(values[name])) throw new Error(`Absolute --${name} is required`);
}
const payload = JSON.parse(await fs.readFile(values['payload-file'], 'utf8'));
const workbook = Workbook.create();
await fs.mkdir(values['output-dir'], {recursive: true});
await fs.mkdir(values['preview-dir'], {recursive: true});
for (const [index, data] of payload.sheets.entries()) {
  const sheet = workbook.worksheets.add(data.name);
  sheet.showGridLines = false;
  const rows = data.data.length+1;
  const last = columnLabel({index: data.columns.length-1});
  assert(data.data.every(row => row.length === data.columns.length));
  sheet.getRange(`A1:${last}${rows}`).values = [data.columns, ...data.data];
  const used = sheet.getRange(`A1:${last}${rows}`);
  used.format.font = {name: 'Arial', size: 10, color: '#202B35'};
  used.format.verticalAlignment = 'center';
  used.format.rowHeight = 22;
  sheet.getRange(`A1:${last}1`).format = {
    fill: '#245886', font: {name: 'Arial', size: 10, bold: true, color: '#FFFFFF'},
    wrapText: true, rowHeight: 58, horizontalAlignment: 'center', verticalAlignment: 'center'};
  for (const [column, label] of data.columns.entries()) {
    const letter = columnLabel({index: column});
    let width = Math.max(150, Math.min(280, label.length*8+25));
    if (label === 'string_id' || label === 'ensembl_gene_id' || label.startsWith('protein')) width = 260;
    if (data.name === 'Summary') width = column === 0 ? 340 : 850;
    if (label === 'url') width = 1050;
    if (label === 'sha256') width = 560;
    sheet.getRange(`${letter}1:${letter}${rows}`).format.columnWidthPx =
      data.column_widths?.[label] ?? width;
    if (data.name === 'Tissue_medians' && column > 1) {
      sheet.getRange(`${letter}2:${letter}${rows}`).setNumberFormat('0.0000');
    }
    if (data.number_formats?.[label] && rows > 1) {
      sheet.getRange(`${letter}2:${letter}${rows}`).setNumberFormat(data.number_formats[label]);
    }
  }
  if (data.name === 'Summary') {
    used.format.wrapText = true;
    used.format.rowHeight = 40;
    sheet.tabColor = '#245886';
  } else {
    sheet.freezePanes.freezeRows(1);
    sheet.freezePanes.freezeColumns(data.name === 'Tissue_medians' ? 2 : 1);
    const table = sheet.tables.add(`A1:${last}${rows}`, true, `Public_figure_data_${index+1}`);
    table.style = 'TableStyleMedium2';
  }
}
workbook.recalculate();
console.log((await workbook.inspect({kind: 'table', range: 'Summary!A1:B8',
  include: 'values,formulas', tableMaxRows: 8, tableMaxCols: 2, maxChars: 1800})).ndjson);
console.log((await workbook.inspect({kind: 'match',
  searchTerm: '#REF!|#DIV/0!|#VALUE!|#NAME\\?|#NUM!|#NULL!|#SPILL!|#CALC!',
  options: {useRegex: true, maxResults: 20}, maxChars: 1000})).ndjson);
for (const data of payload.sheets) {
  const last = columnLabel({index: Math.min(4, data.columns.length-1)});
  const preview = await workbook.render({sheetName: data.name,
    range: `A1:${last}${Math.min(9, data.data.length+1)}`, scale: 1.2, format: 'png'});
  await fs.writeFile(path.join(values['preview-dir'], data.name+'.png'),
    new Uint8Array(await preview.arrayBuffer()));
}
await (await SpreadsheetFile.exportXlsx(workbook)).save(path.join(values['output-dir'], payload.filename));
console.log(`Saved ${payload.filename}`);
