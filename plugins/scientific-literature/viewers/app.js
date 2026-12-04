"use strict";

const byId = (id) => document.getElementById(id);
const results = byId("results"),
  controls = byId("controls"),
  tabs = byId("tabs");
let state,
  previous = "",
  tableName,
  datasetTab = "数据表",
  page = 0,
  refreshing = false,
  editing;
let sourceRequest = 0;
function el(tag, text, className) {
  const node = document.createElement(tag);
  if (text != null) node.textContent = text;
  if (className) node.className = className;
  return node;
}
function button(text, fn, className) {
  const node = el("button", text, className);
  node.type = "button";
  node.onclick = () => Promise.resolve(fn()).catch(showError);
  return node;
}
function link(text, url) {
  const node = el("a", text);
  node.href = url;
  node.target = "_blank";
  node.rel = "noopener noreferrer";
  return node;
}
function showError(error) {
  byId("error").textContent = error.message || String(error);
}
function fmt(x) {
  return x == null ? "" : typeof x === "object" ? JSON.stringify(x) : String(x);
}
async function request(path, data) {
  const options =
    data === undefined
      ? {}
      : {
          method: "POST",
          headers: { "Content-Type": "application/json" },
          body: JSON.stringify(data),
        };
  const response = await fetch(path, options);
  if (!response.ok) throw Error((await response.text()).slice(0, 300));
  return response;
}
async function change(path, data) {
  await request(path, data);
  await refresh();
}
function tab(label, selected, action) {
  const node = button(label, action);
  node.setAttribute("aria-selected", String(selected));
  tabs.append(node);
}
function field(name, value) {
  const p = el("p");
  p.append(el("strong", name + " "), document.createTextNode(value));
  return p;
}
async function source(item, hint = {}) {
  if (!item) return;
  const current = ++sourceRequest,
    pane = byId("evidence");
  const query = new URLSearchParams({ id: item.id });
  const url = "file?" + query,
    name = item.file.toLowerCase();
  const quote = hint.target_text || hint.verbatim_source_text || "";
  byId("filename").textContent = item.file;
  if (!byId("source").open) byId("source").showModal();
  pane.replaceChildren(link("打开源文件", url));
  if (quote) pane.append(el("blockquote", quote));
  if (name.endsWith(".pdf")) {
    let number = hint.page_number || 1;
    let rects = hint.rects?.length ? hint.rects : hint.box ? [hint.box] : [];
    if (!rects.length && quote) {
      const location = await (
        await request(
          "locate?" +
            new URLSearchParams({
              id: item.id,
              page: number,
              quote,
            }),
        )
      ).json();
      if (current !== sourceRequest) return;
      number = location.page;
      rects = location.rects;
      if (!location.matched)
        pane.append(el("p", "此引文未在 PDF 文本层中定位。"));
    }
    pane.append(el("p", "第 " + number + " 页"));
    const frame = el("div", null, "pdf"),
      image = el("img");
    image.alt = item.file + " 第 " + number + " 页";
    image.src = "page?" + query + "&page=" + number;
    frame.append(image);
    for (const box of rects) {
      const mark = el("span", null, "box");
      for (const [attr, key] of [
        ["left", "x"],
        ["top", "y"],
        ["width", "width"],
        ["height", "height"],
      ])
        mark.style[attr] = Number(box[key]) * 100 + "%";
      frame.append(mark);
    }
    pane.append(frame);
  } else if (/\.(csv|tsv|xlsx)$/.test(name)) {
    const loc = hint.table_locator || {},
      number = loc.row_index || 1;
    const table = await (
      await request(
        "sheet?" +
          new URLSearchParams({
            id: item.id,
            page: number,
            sheet: loc.sheet_name || "",
          }),
      )
    ).json();
    if (current !== sourceRequest) return;
    pane.append(
      field(
        loc.sheet_name || "表格",
        "第 " + number + " 行 " + fmt(loc.cell_coordinates),
      ),
    );
    const grid = el("table");
    table.rows.forEach((cells, i) => {
      const row = el("tr", null, table.first + i === number ? "picked" : "");
      row.append(el("th", table.first + i));
      for (const value of cells) row.append(el("td", value));
      grid.append(row);
    });
    const scroll = el("div", null, "scroll");
    scroll.append(grid);
    pane.append(scroll);
  } else if (/\.(txt|md|xml|json)$/.test(name)) {
    const text = await (await request(url)).text();
    if (current !== sourceRequest) return;
    const index = quote ? text.toLowerCase().indexOf(quote.toLowerCase()) : -1,
      pre = el("pre");
    if (index >= 0)
      pre.append(
        text.slice(Math.max(0, index - 700), index),
        el("mark", text.slice(index, index + quote.length)),
        text.slice(index + quote.length, index + quote.length + 900),
      );
    else pre.textContent = text.slice(0, 8000);
    pane.append(pre);
  } else if (/\.(png|jpe?g|webp)$/.test(name)) {
    const image = el("img");
    image.alt = item.file;
    image.src = url;
    image.style.maxWidth = "100%";
    pane.append(image);
  }
}
byId("close").onclick = () => byId("source").close();
function markReview(key) {
  const label = el("label"),
    input = el("input");
  input.type = "checkbox";
  input.checked = state.reviewed.includes(key);
  input.onchange = () =>
    change("review", { key, value: input.checked }).catch(showError);
  label.append(input, "已审阅");
  return label;
}
function citations() {
  const isRefs = state.tab === "BIBLIOGRAPHY";
  tab("参考文献", isRefs, () => change("tab", { tab: "BIBLIOGRAPHY" }));
  tab("论断与证据", !isRefs, () => change("tab", { tab: "CLAIMS" }));
  if (state.manuscript)
    controls.append(button("查看稿件", () => source(state.manuscript)));
  if (isRefs)
    for (const { ref, report, source: doc, key } of state.references) {
      const card = el("article");
      card.append(
        el("small", ref.id + " · " + (report.status || "尚未核对")),
        el("h3", ref.title || ref.doi || ref.id),
      );
      const names = (ref.authors || []).map((a) =>
        Array.isArray(a) ? a.slice(0, 2).filter(Boolean).join(" ") : a,
      );
      card.append(
        el(
          "p",
          [names.join(", "), ref.journal, ref.year].filter(Boolean).join(" · "),
        ),
      );
      if (ref.doi)
        card.append(link(ref.doi, "https://doi.org/" + encodeURI(ref.doi)));
      for (const message of report.discrepancies || [])
        card.append(el("p", message));
      for (const [k, v] of Object.entries(report.matched_fields || {}))
        if (["no", "partial"].includes(v.match))
          card.append(field(k, fmt(v.extracted) + " → " + fmt(v.found)));
      const tools = el("div", null, "tools");
      if (doc) tools.append(button("查看来源", () => source(doc)));
      tools.append(markReview(key));
      card.append(tools);
      results.append(card);
    }
  if (!isRefs) {
    for (const finding of state.claims) {
      const card = el("article");
      card.append(
        el("small", finding.ref_id + " · " + finding.verdict),
        el("h3", finding.claim),
        el("p", finding.rationale),
      );
      const quotes = Array.isArray(finding.evidence)
        ? finding.evidence
        : [finding.evidence];
      for (const q of quotes.filter(Boolean)) {
        card.append(el("blockquote", q));
        if (finding.source)
          card.append(
            button("定位证据", () =>
              source(finding.source, { target_text: q }),
            ),
          );
      }
      if (finding.source && !quotes.some(Boolean))
        card.append(button("查看来源", () => source(finding.source)));
      if (state.manuscript) {
        const citation = state.citations.find(
          (c) =>
            (c.reference_ids || []).includes(finding.ref_id) &&
            (c.attributed_points || []).some((p) => p.text === finding.claim),
        );
        const point = citation?.attributed_points.find(
          (p) => p.text === finding.claim,
        );
        if (point)
          card.append(
            button("定位稿件", () =>
              source(state.manuscript, {
                target_text: citation.snippets?.[point.snippet_index],
              }),
            ),
          );
      }
      card.append(markReview(finding.key));
      results.append(card);
    }
    if (!state.claims.length) {
      results.append(el("p", "尚无全文论断核查结果。"));
      for (const c of state.citations)
        for (const q of c.snippets || []) results.append(el("blockquote", q));
    }
  }
}
function sourceEntries(row) {
  const provenance = row.provenance || {
    file_path: row.local_file_path,
    target_text: row.verbatim_source_text,
  };
  return Array.isArray(provenance) ? provenance : [provenance];
}
function visibleData(table) {
  const view = state.view,
    hidden = new Set([
      "provenance",
      "local_file_path",
      "verbatim_source_text",
      ...view.hiddenColumns,
    ]);
  const available = new Set(table.rows.flatMap(Object.keys));
  const columns = [...new Set([...view.columnOrder, ...available])].filter(
    (k) => available.has(k) && !hidden.has(k),
  );
  const includes = (v, q) =>
    fmt(v).toLocaleLowerCase().includes(fmt(q).toLocaleLowerCase());
  const rows = table.rows
    .map((r, i) => ({ r, i }))
    .filter(
      ({ r }) =>
        (!view.search || columns.some((k) => includes(r[k], view.search))) &&
        view.columnFilters.every((f) => includes(r[f.id], f.value)),
    );
  rows.sort((a, b) => {
    for (const sort of view.sorting) {
      const cmp = fmt(a.r[sort.id]).localeCompare(
        fmt(b.r[sort.id]),
        undefined,
        { numeric: true },
      );
      if (cmp) return sort.desc ? -cmp : cmp;
    }
    return a.i - b.i;
  });
  return { rows, columns };
}
async function download(format, table, data) {
  const response = await request("export", {
    format,
    table: table.name,
    columns: data.columns,
    indices: data.rows.map((r) => r.i),
  });
  const url = URL.createObjectURL(await response.blob()),
    a = el("a");
  a.href = url;
  a.download = "dataset." + format;
  a.click();
  setTimeout(() => URL.revokeObjectURL(url), 1000);
}
function drawTable(table) {
  results.replaceChildren();
  const data = visibleData(table),
    size =
      state.view.pageSize === "all"
        ? Math.max(1, data.rows.length)
        : state.view.pageSize;
  page = Math.max(0, Math.min(page, Math.ceil(data.rows.length / size) - 1));
  const tools = el("div", null, "tools");
  tools.append(
    el("span", data.rows.length + " 条记录"),
    button("导出 CSV", () => download("csv", table, data)),
    button("导出 XLSX", () => download("xlsx", table, data)),
  );
  results.append(tools);
  if (!data.rows.length) {
    results.append(el("p", table.status || "暂无匹配记录"));
    return;
  }
  const grid = el("table"),
    head = el("tr");
  for (const col of data.columns) {
    const th = el("th"),
      sort = state.view.sorting.find((s) => s.id === col);
    th.append(
      button(col + (sort ? (sort.desc ? " ↓" : " ↑") : ""), () =>
        change("view", {
          sorting: [{ id: col, desc: sort ? !sort.desc : false }],
        }),
      ),
    );
    head.append(th);
  }
  head.append(el("th", "证据"));
  grid.append(head);
  for (const { r } of data.rows.slice(page * size, (page + 1) * size)) {
    const row = el("tr"),
      prov = sourceEntries(r);
    for (const col of data.columns) {
      const cell = el("td"),
        base = prov.find((p) => p?.fields?.[col]),
        spec = base?.fields?.[col];
      const hint = base && { ...base, ...spec },
        file = hint && state.files[hint.file_path];
      if (file)
        cell.append(button(fmt(r[col]), () => source(file, hint), "cell"));
      else cell.textContent = fmt(r[col]);
      row.append(cell);
    }
    const evidence = el("td");
    for (const item of prov.filter(Boolean)) {
      const file = state.files[item.file_path];
      if (file) evidence.append(button("来源", () => source(file, item)));
      else if (item.target_text)
        evidence.append(el("blockquote", item.target_text));
      for (const [key, fieldHint] of Object.entries(item.fields || {})) {
        if (data.columns.includes(key)) continue;
        const hint = { ...item, ...fieldHint },
          doc = state.files[hint.file_path];
        if (doc) evidence.append(button(key, () => source(doc, hint)));
      }
    }
    row.append(evidence);
    grid.append(row);
  }
  const scroll = el("div", null, "scroll");
  scroll.append(grid);
  results.append(scroll);
  if (data.rows.length > size) {
    const n = el("div", null, "pages"),
      prev = button("上一页", () => {
        page--;
        drawTable(table);
      });
    const next = button("下一页", () => {
      page++;
      drawTable(table);
    });
    prev.disabled = page === 0;
    next.disabled = (page + 1) * size >= data.rows.length;
    n.append(prev, el("span", String(page + 1)), next);
    results.append(n);
  }
}
function dataset() {
  for (const name of ["数据表", "进度", "论文"])
    tab(name, datasetTab === name, () => {
      datasetTab = name;
      render();
    });
  if (datasetTab === "进度") {
    const c = el("article"),
      p = state.progress;
    c.append(
      field("状态", p.status),
      field("阶段", p.stage || "—"),
      field("论文", p.papersTotal),
      field("记录", p.records),
    );
    if (p.message) c.append(el("p", p.message));
    results.append(c);
    return;
  }
  if (datasetTab === "论文") {
    for (const pid of new Set([
      ...state.inputs,
      ...Object.keys(state.paperCounts),
    ])) {
      const c = el("article");
      c.append(
        el("h3", pid),
        el("p", (state.paperCounts[pid] || 0) + " 条记录"),
      );
      for (const doc of Object.values(state.files))
        if (doc.file.includes(pid))
          c.append(button(doc.file, () => source(doc)));
      results.append(c);
    }
    return;
  }
  const table =
    state.tables.find((t) => t.name === tableName) || state.tables[0];
  if (!table) {
    results.append(el("p", "等待数据文件。"));
    return;
  }
  tableName = table.name;
  const tools = el("div", null, "tools"),
    input = el("input");
  input.type = "search";
  input.placeholder = "搜索记录";
  input.id = "search";
  input.setAttribute("aria-label", "搜索记录");
  input.value = state.view.search;
  input.oninput = () => {
    const q = input.value;
    state.view.search = q;
    page = 0;
    drawTable(table);
    clearTimeout(editing);
    editing = setTimeout(async () => {
      try {
        await request("view", { search: q });
      } catch (e) {
        showError(e);
      } finally {
        editing = null;
      }
    }, 220);
  };
  tools.append(input);
  if (state.tables.length > 1) {
    const select = el("select");
    select.setAttribute("aria-label", "结果文件");
    for (const t of state.tables) {
      const o = el("option", t.name);
      o.selected = t.name === tableName;
      select.append(o);
    }
    select.onchange = () => {
      tableName = select.value;
      page = 0;
      render();
    };
    tools.append(select);
  }
  controls.append(tools);
  drawTable(table);
}
function render() {
  const focus = document.activeElement?.id === "search",
    caret = focus ? document.activeElement.selectionStart : null;
  controls.replaceChildren();
  results.replaceChildren();
  tabs.replaceChildren();
  const audit = state.kind === "citations";
  document.title = byId("title").textContent = audit
    ? "引用核查"
    : "文献数据整理";
  if (audit) citations();
  else dataset();
  if (focus && byId("search")) {
    byId("search").focus();
    byId("search").setSelectionRange(caret, caret);
  }
}
async function refresh() {
  if (refreshing || editing) return;
  refreshing = true;
  try {
    const response = await request("state"),
      text = await response.text();
    if (text !== previous && !editing) {
      state = JSON.parse(text);
      previous = text;
      render();
    }
    byId("error").textContent = "";
  } catch (e) {
    showError(e);
  } finally {
    refreshing = false;
  }
}
refresh();
setInterval(refresh, 1000);
