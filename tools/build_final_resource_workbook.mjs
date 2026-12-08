import fs from "node:fs/promises";
import path from "node:path";
import { SpreadsheetFile, Workbook } from "@oai/artifact-tool";

const directory = path.resolve(process.argv[2] ?? "results/final_data_completion");
const data = JSON.parse(await fs.readFile(path.join(directory, "workbook_input.json"), "utf8"));
const book = Workbook.create();

for (const { name, headers, rows } of data) {
  if (headers.length > 26) throw new Error("Worksheet columns exceed the supported layout");
  const sheet = book.worksheets.add(name);
  const end = String.fromCharCode(64 + headers.length);
  const head = sheet.getRange(`A1:${end}1`);
  head.values = [headers];
  head.format.fill = "#17475B";
  head.format.font.color = "#FFFFFF";
  head.format.font.bold = true;
  head.format.wrapText = true;
  head.format.rowHeight = 34;
  if (rows.length) sheet.getRange(`A2:${end}${rows.length + 1}`).values = rows;
  sheet.freezePanes.freezeRows(1);
  headers.forEach((title, index) => {
    const letter = String.fromCharCode(65 + index);
    const explanation = /reason|verification|required_inputs|官方|核查|目录/.test(title);
    sheet.getRange(`${letter}:${letter}`).format.columnWidth = explanation ? 36 : index === 0 ? 13 : 20;
  });
  if (name === "24组验收") {
    const missingIndex = headers.indexOf("下载受阻资源数");
    const missingColumn = String.fromCharCode(65 + missingIndex);
    const evidenceIndex = headers.indexOf("B03 序列证据");
    const evidenceColumn = String.fromCharCode(65 + evidenceIndex);
    if (evidenceIndex >= 0) sheet.getRange(`${evidenceColumn}:${evidenceColumn}`).format.columnWidth = 46;
    rows.forEach((row, index) => {
      const line = index + 2;
      if (index % 2 === 0) sheet.getRange(`A${line}:${end}${line}`).format.fill = "#EEF4F8";
      sheet.getRange(`A${line}`).format.font.bold = true;
      if (row[missingIndex] > 0) sheet.getRange(`${missingColumn}${line}`).format.fill = "#FFE5CB";
      if (row[evidenceIndex]) {
        const cell = sheet.getRange(`${evidenceColumn}${line}`);
        cell.format.wrapText = true;
        cell.format.rowHeight = 65;
      }
    });
  }
  if (name === "模型可运行性") {
    rows.forEach((row, index) => {
      const detailMethod = String(row[1]);
      if (!detailMethod.startsWith("EnzymeCAGE (kojibiose") && !detailMethod.startsWith("ReactZyme ") &&
          !detailMethod.startsWith("CYPstrate ") && !detailMethod.startsWith("EZSpecificity (author demo)") &&
          !detailMethod.startsWith("EZSpecificity HaloS")) return;
      const line = index + 2;
      const detail = sheet.getRange(`A${line}:${end}${line}`);
      detail.format.wrapText = true;
      detail.format.rowHeight = 70;
    });
  }
  if (name === "下载和校验" || name === "缺项与处理") {
    sheet.getRange("B:B").format.columnWidth = 48;
    sheet.getRange("E:E").format.columnWidth = 34;
    rows.forEach((row, index) => {
      if (String(row[1]).length <= 48) return;
      const cell = sheet.getRange(`B${index + 2}`);
      cell.format.wrapText = true;
      cell.format.rowHeight = 30;
    });
  }
}

book.recalculate();
const file = await SpreadsheetFile.exportXlsx(book);
await file.save(path.join(directory, "24组最终资源验收.xlsx"));
const preview = await book.render({ sheetName: "24组验收", range: "A1:J12", format: "png" });
await fs.writeFile(path.join(directory, "workbook_preview.png"), new Uint8Array(await preview.arrayBuffer()));
