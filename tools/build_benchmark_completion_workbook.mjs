import fs from "node:fs/promises";
import path from "node:path";
import { SpreadsheetFile, Workbook } from "@oai/artifact-tool";

const output = path.resolve(process.argv[2] ?? "results/benchmark_data_completion");
const inputs = JSON.parse(await fs.readFile(path.join(output, "workbook_input.json"), "utf8"));
const book = Workbook.create();
const fills = {
  Blocked: "#FCE6DF",
  Completed: "#D4EDDB",
  "N/A": "#EBEFF3",
  Partial: "#FFEEBE",
  Pending: "#DDECF8",
};

function column(index) {
  let result = "";
  for (let n = index + 1; n > 0; n = Math.floor((n - 1) / 26)) {
    result = String.fromCharCode(65 + ((n - 1) % 26)) + result;
  }
  return result;
}

for (const { name, headers, rows } of inputs) {
  const sheet = book.worksheets.add(name);
  const end = column(headers.length - 1);
  const header = sheet.getRange(`A1:${end}1`);
  header.values = [headers];
  header.format.fill = "#14364A";
  header.format.font.color = "#FFFFFF";
  header.format.font.bold = true;
  header.format.wrapText = true;
  header.format.rowHeight = 34;
  if (rows.length) sheet.getRange(`A2:${end}${rows.length + 1}`).values = rows;
  sheet.freezePanes.freezeRows(1);

  headers.forEach((title, index) => {
    const letter = column(index);
    const width = name === "Comparison" ? (index === 0 ? 17 : 14) :
      ["reason", "limitation", "official_link", "evidence"].includes(title) ? 48 : 20;
    sheet.getRange(`${letter}:${letter}`).format.columnWidth = width;
    if (rows.length && ["search_space_recall", "recall", "precision_at_k"].includes(title)) {
      sheet.getRange(`${letter}2:${letter}${rows.length + 1}`).setNumberFormat("0.0%");
    }
  });

  if (name === "Comparison") {
    rows.forEach((row, index) => {
      sheet.getRange(`A${index + 2}`).format.font.bold = true;
      row.slice(1).forEach((value, offset) => {
        const cell = sheet.getRange(`${column(offset + 1)}${index + 2}`);
        cell.format.fill = fills[value.split(" (")[0]];
        cell.format.rowHeight = 25;
      });
    });
  }
}

book.recalculate();
const file = await SpreadsheetFile.exportXlsx(book);
await file.save(path.join(output, "enzyme_retrieval_benchmark.xlsx"));
const image = await book.render({ sheetName: "Comparison", range: "A1:I10", scale: 1, format: "png" });
await fs.writeFile(path.join(output, "workbook_preview.png"), new Uint8Array(await image.arrayBuffer()));
console.log((await book.inspect({ kind: "sheet", include: "id,name", maxChars: 2000 })).ndjson);
