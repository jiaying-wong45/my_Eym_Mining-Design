import fs from "node:fs/promises";
import path from "node:path";
import { SpreadsheetFile, Workbook } from "@oai/artifact-tool";

const folder = path.resolve(process.argv[2]);
const data = JSON.parse(await fs.readFile(path.join(folder, "workbook_tables.json"), "utf8"));
const book = Workbook.create();

function letters(value) {
  let name = "";
  while (value > 0) {
    value--;
    name = String.fromCharCode(65 + value % 26) + name;
    value = Math.floor(value / 26);
  }
  return name;
}

for (const {sheet: name, headers, rows} of data) {
  const sheet = book.worksheets.add(name);
  const last = letters(headers.length);
  sheet.getRange(`A1:${last}1`).values = [headers];
  if (rows.length) sheet.getRange(`A2:${last}${rows.length+1}`).values = rows;
  const header = sheet.getRange(`A1:${last}1`);
  header.format.fill = "#19445B";
  header.format.font.color = "#FFFFFF";
  header.format.font.bold = true;
  header.format.wrapText = true;
  header.format.rowHeight = 34;
  sheet.freezePanes.freezeRows(1);
  for (let n = 0; n < headers.length; n++) {
    const column = letters(n + 1);
    sheet.getRange(`${column}:${column}`).format.columnWidth = Math.max(13, Math.min(27, headers[n].length + 3));
    if (rows.length && ["label_coverage", "assayed_positive_fraction", "recall", "known_positive_recall", "precision_at_k", "jaccard"].includes(headers[n])) {
      sheet.getRange(`${column}2:${column}${rows.length+1}`).setNumberFormat("0.0%");
    }
  }
}

book.recalculate();
const output = await SpreadsheetFile.exportXlsx(book);
await output.save(path.join(folder, "ablation_results.xlsx"));
console.log((await book.inspect({kind:"sheet", include:"id,name", maxChars:2000})).ndjson);
const image = await book.render({sheetName:"实验命中", range:"A1:M12", scale: 1, format:"png"});
await fs.writeFile(path.join(folder, "workbook_preview.png"), new Uint8Array(await image.arrayBuffer()));
