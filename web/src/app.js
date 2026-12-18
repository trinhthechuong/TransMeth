/* TransMeth offline app: page logic. The models live in core.js (TMCore). */
(function () {
  "use strict";

  var ASSETS = JSON.parse(document.getElementById("tm-assets").textContent);
  var M = TMCore.createModels(ASSETS);
  var ORDER = ["PMS-Low", "PMS-Int", "PMS-High"];
  var COLORS = { "PMS-High": "#C0392B", "PMS-Int": "#E67E22", "PMS-Low": "#2980B9" };
  var MEANING = {
    "PMS-High": "Aggressive; low angiogenesis, high proliferation",
    "PMS-Int": "Intermediate",
    "PMS-Low": "High angiogenesis; better prognosis"
  };
  var TEXT = {
    rna: {
      hint: "TransMeth infers the subtype from tumor RNA.",
      lead: "Assign clear cell renal cell carcinomas to PMS-High, PMS-Int or PMS-Low from tumor RNA.",
      help: "Expression table with HGNC gene symbols in the first column and one column per tumor (or the " +
            "transpose). The whole matrix is fine: only the TransMeth genes are kept. TPM or FPKM for RNA-seq, " +
            "normalized intensities for microarray, linear or log2. Raw read counts are not accepted.",
      kept: "Only the TransMeth genes were kept; the rest of the file was discarded in this browser.",
      example: "example_rna.csv"
    },
    pms: {
      hint: "The PMS classifier assigns the subtype from promoter methylation of KEGG pathways.",
      lead: "Assign clear cell renal cell carcinomas to PMS-High, PMS-Int or PMS-Low from DNA methylation " +
            "(450K, EPIC or EPIC v2).",
      help: "Beta values (0 to 1) after your usual quality control and normalization (BMIQ in the paper), with " +
            "Illumina probe IDs in the first column and one column per tumor (or the transpose). The whole " +
            "array is fine: only the model's promoter probes are kept.",
      kept: "Only the model's promoter probes were kept; the rest of the file was discarded in this browser.",
      example: "example_pms.csv.gz"
    }
  };

  var $ = function (id) { return document.getElementById(id); };
  var state = { model: "rna", data: { rna: null, pms: null }, result: { rna: null, pms: null }, sort: null };

  function el(tag, attrs, children) {
    var e = document.createElement(tag);
    Object.keys(attrs || {}).forEach(function (k) {
      if (k === "text") e.textContent = attrs[k];
      else if (k === "class") e.className = attrs[k];
      else e.setAttribute(k, attrs[k]);
    });
    (children || []).forEach(function (c) { if (c) e.appendChild(typeof c === "string" ? document.createTextNode(c) : c); });
    return e;
  }
  function chip(lab) { return el("span", { class: "chip", style: "--c:" + COLORS[lab], text: lab }); }
  function fmt(x, d) { return Number.isFinite(x) ? x.toFixed(d) : "NA"; }

  /* ---------- settings ---------- */

  function setModel(model) {
    state.model = model;
    state.sort = null;
    document.querySelectorAll("[data-model]").forEach(function (b) {
      b.setAttribute("aria-pressed", String(b.getAttribute("data-model") === model));
    });
    $("model-hint").textContent = TEXT[model].hint;
    $("lead").textContent = TEXT[model].lead;
    $("input-help").textContent = TEXT[model].help;
    $("rna-opts").hidden = model !== "rna";
    $("rna-genes").hidden = model !== "rna";
    $("model-badge").textContent = model === "rna" ? "TransMeth" : "PMS classifier";
    $("opt-rows").textContent = model === "rna" ? "Genes in rows" : "Probes in rows";
    showError(null);
    renderStatus();
    compute();
  }

  /* ---------- reading ---------- */

  async function load(blob, name) {
    var model = state.model;
    showError(null);
    if (/\.xlsx?$/i.test(name)) {
      showError("Excel files are not read by the offline app. Save the sheet as CSV (File › Save as › CSV) " +
                "and load that file.");
      return;
    }
    $("progress").hidden = false;
    setProgress(0, "Reading " + name + "…");
    try {
      var raw = await TMCore.readTable(blob, name, M[model].keyOf, function (f) {
        setProgress(f, "Reading " + name + "… " + Math.round(f * 100) + "%");
      });
      state.data[model] = { name: name, raw: raw };
      state.result[model] = null;
    } catch (e) {
      showError(e.tm ? e.message : "The file could not be read: " + e.message);
      return;
    } finally {
      $("progress").hidden = true;
    }
    if (model === state.model) { renderStatus(); compute(); }
  }

  function setProgress(f, text) {
    $("progress-bar").style.width = Math.round(f * 100) + "%";
    $("progress-text").textContent = text;
  }

  function orientChoice() {
    return { auto: null, rows: false, cols: true }[$("orient").value];
  }

  function compute() {
    var model = state.model, d = state.data[model];
    showError(null);
    state.result[model] = null;
    if (!d) { render(); return; }
    try {
      var data = TMCore.orient(d.raw, orientChoice(), M[model].orientKey);
      d.oriented = data;
      state.result[model] = model === "rna"
        ? TMCore.predictRNA(M, data, { allowMissing: $("allow-missing").checked })
        : TMCore.predictPMS(M, data);
    } catch (e) {
      showError(e.tm ? e.message : "Could not score the tumors: " + e.message);
    }
    renderStatus();
    render();
  }

  function showError(msg) {
    $("error").hidden = !msg;
    $("error-text").textContent = msg || "";
  }

  function renderStatus() {
    var d = state.data[state.model], box = $("data-status");
    box.textContent = "";
    if (!d) return;
    var n = d.oriented ? d.oriented.samples.length : null;
    var layout = d.oriented ? (d.oriented.samplesInRows ? "tumors in rows" : "tumors in columns") : "";
    box.appendChild(el("p", { class: "ok" }, [
      el("strong", { text: d.name }),
      n === null ? "" : " · " + n + (n === 1 ? " tumor" : " tumors") + " detected (" + layout + "); all of them are scored."
    ]));
    box.appendChild(el("p", { class: "hint", text: TEXT[state.model].kept }));
  }

  /* ---------- results ---------- */

  function render() {
    var res = state.result[state.model];
    $("results").hidden = !res;
    if (!res) return;
    var t = res.table, n = t.length;
    var counts = {};
    ORDER.forEach(function (l) { counts[l] = t.filter(function (r) { return r.subtype === l; }).length; });

    var cards = $("cards");
    cards.textContent = "";
    ORDER.forEach(function (l) {
      cards.appendChild(el("div", { class: "card stat", style: "--c:" + COLORS[l] }, [
        chip(l),
        el("div", { class: "big", text: String(counts[l]) }),
        el("p", { class: "hint", text: Math.round(100 * counts[l] / n) + "% of " + n + " tumors · " + MEANING[l] })
      ]));
    });

    var summary = ORDER.map(function (l) { return counts[l] + " " + l; }).join(", ");
    if (state.model === "rna") {
      $("chart-title").textContent = "TransMeth score";
      $("chart").innerHTML = scoreChart(t, summary);
      $("chart-caption").textContent = "Dashed lines are the cut-offs: below 0.47 PMS-Low, from 0.68 PMS-High, " +
        "PMS-Int in between. Hover a tumor to see its score.";
    } else {
      $("chart-title").textContent = "Classifier probabilities";
      $("chart").innerHTML = probaChart(t, summary);
      $("chart-caption").textContent = "PMS-High when only P(PMS-High) ≥ 0.5, PMS-Low when only P(PMS-Low) " +
        "≥ 0.5, PMS-Int when neither is.";
    }
    renderTable(t);
    renderQC(res.qc);
  }

  function esc(s) {
    return String(s).replace(/[&<>"]/g, function (c) { return { "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;" }[c]; });
  }

  var W = 720, H = 300, PAD = { l: 48, r: 16, t: 34, b: 44 };

  function axisX(x, label, y0, h) {
    var s = "";
    [0, 0.2, 0.4, 0.6, 0.8, 1].forEach(function (v) {
      s += '<line class="tick" x1="' + x(v) + '" x2="' + x(v) + '" y1="' + y0 + '" y2="' + (y0 + 5) + '"/>' +
           '<text class="tl" x="' + x(v) + '" y="' + (y0 + 18) + '" text-anchor="middle">' + v + "</text>";
    });
    return s + '<line class="axis" x1="' + PAD.l + '" x2="' + (W - PAD.r) + '" y1="' + y0 + '" y2="' + y0 + '"/>' +
      '<text class="al" x="' + ((PAD.l + W - PAD.r) / 2) + '" y="' + (h - 6) + '" text-anchor="middle">' + label + "</text>";
  }

  function scoreChart(t, summary) {
    var plotW = W - PAD.l - PAD.r;
    var x = function (v) { return PAD.l + v * plotW; };
    // Beeswarm: one dot per tumor at its exact score, stacked upwards where dots would overlap.
    // Dots shrink for large cohorts so that the plot stays below about 260 px.
    var sorted = t.slice().sort(function (p, q) { return p.score - q.score; });
    var d = 10, placed, levels;
    function place() {
      placed = []; levels = 0;
      var top = [];  // per level, x of the last dot placed (dots arrive in increasing x)
      sorted.forEach(function (r) {
        var cx = x(r.score), j = 0;
        while (top[j] !== undefined && cx - top[j] < d) j++;
        top[j] = cx;
        placed.push({ r: r, cx: cx, j: j });
        levels = Math.max(levels, j + 1);
      });
    }
    place();
    while (levels * d > 260 && d > 3) { d = Math.max(3, d * 0.8); place(); }
    var ph = Math.max(90, levels * d + 12);
    var top = PAD.t, y0 = top + ph, h = y0 + PAD.b;
    var s = '<svg viewBox="0 0 ' + W + " " + h + '" role="img" aria-label="TransMeth scores with the 0.47 and 0.68 ' +
            "cut-offs: " + esc(summary) + '">';
    [[0, 0.47, "PMS-Low"], [0.47, 0.68, "PMS-Int"], [0.68, 1, "PMS-High"]].forEach(function (z) {
      s += '<rect x="' + x(z[0]) + '" y="' + top + '" width="' + (x(z[1]) - x(z[0])) + '" height="' + ph +
           '" fill="' + COLORS[z[2]] + '" opacity="0.06"/>' +
           '<text class="region" x="' + ((x(z[0]) + x(z[1])) / 2) + '" y="' + (top - 10) + '" text-anchor="middle" fill="' +
           COLORS[z[2]] + '">' + z[2] + "</text>";
    });
    var tip = function (r) { return "<title>" + esc(r.sample) + ": " + r.score.toFixed(3) + " (" + r.subtype + ")</title>"; };
    placed.forEach(function (o) {
      s += '<circle cx="' + o.cx + '" cy="' + (y0 - 6 - d * (o.j + 0.5)) + '" r="' + Math.max(1, d / 2 - 0.6) + '" fill="' +
           COLORS[o.r.subtype] + '" fill-opacity="0.9">' + tip(o.r) + "</circle>";
    });
    [0.47, 0.68].forEach(function (c) {
      s += '<line class="cut" x1="' + x(c) + '" x2="' + x(c) + '" y1="' + top + '" y2="' + y0 + '"/>' +
           '<text class="tl" x="' + (x(c) + 4) + '" y="' + (top + 12) + '">' + c + "</text>";
    });
    return s + axisX(x, "TransMeth score (probability of PMS-High)", y0, h) + "</svg>";
  }

  function probaChart(t, summary) {
    var side = H - PAD.t - PAD.b + 10;
    var left = (W - side) / 2;
    var top = PAD.t - 10;
    var x = function (v) { return left + v * side; };
    var y = function (v) { return top + (1 - v) * side; };
    var s = '<svg viewBox="0 0 ' + W + " " + H + '" role="img" aria-label="Probabilities of PMS-High and PMS-Low ' +
            "with the 0.5 thresholds: " + esc(summary) + '">';
    s += '<rect class="frame" x="' + left + '" y="' + top + '" width="' + side + '" height="' + side + '"/>';
    [0, 0.5, 1].forEach(function (v) {
      s += '<text class="tl" x="' + x(v) + '" y="' + (top + side + 16) + '" text-anchor="middle">' + v + "</text>" +
           '<text class="tl" x="' + (left - 6) + '" y="' + (y(v) + 4) + '" text-anchor="end">' + v + "</text>";
    });
    s += '<line class="cut" x1="' + x(0.5) + '" x2="' + x(0.5) + '" y1="' + top + '" y2="' + (top + side) + '"/>' +
         '<line class="cut" x1="' + left + '" x2="' + (left + side) + '" y1="' + y(0.5) + '" y2="' + y(0.5) + '"/>';
    t.forEach(function (r) {
      s += '<circle cx="' + x(r.P_High) + '" cy="' + y(r.P_Low) + '" r="5" fill="' + COLORS[r.subtype] +
           '" fill-opacity="0.85" stroke="var(--bg)" stroke-width="1"><title>' + esc(r.sample) + ": P(PMS-High) " +
           r.P_High.toFixed(3) + ", P(PMS-Low) " + r.P_Low.toFixed(3) + "</title></circle>";
    });
    s += '<text class="al" x="' + (left + side / 2) + '" y="' + (H - 4) + '" text-anchor="middle">P(PMS-High)</text>' +
         '<text class="al" transform="translate(' + (left - 34) + " " + (top + side / 2) + ') rotate(-90)" ' +
         'text-anchor="middle">P(PMS-Low)</text>';
    return s + "</svg>";
  }

  function columns() {
    return state.model === "rna"
      ? [["sample", "Tumor"], ["subtype", "Subtype"], ["score", "TransMeth score"], ["n_pairs_filled", "Gene pairs set to 0"]]
      : [["sample", "Tumor"], ["subtype", "Subtype"], ["P_High", "P(PMS-High)"], ["P_Low", "P(PMS-Low)"], ["conflict", "Both ≥ 0.5"]];
  }

  function bar(v, color) {
    return el("div", { class: "pbar" }, [
      el("span", { class: "track" }, [el("span", { class: "fill", style: "width:" + (100 * v).toFixed(1) + "%;background:" + color })]),
      el("span", { class: "num", text: fmt(v, 3) })
    ]);
  }

  function renderTable(t) {
    var cols = columns(), tab = $("table");
    tab.textContent = "";
    var rows = t.slice();
    if (state.sort) {
      var k = state.sort[0], dir = state.sort[1];
      rows.sort(function (a, b) {
        var va = k === "subtype" ? ORDER.indexOf(a[k]) : a[k], vb = k === "subtype" ? ORDER.indexOf(b[k]) : b[k];
        return (va < vb ? -1 : va > vb ? 1 : 0) * dir;
      });
    }
    var tr = el("tr");
    cols.forEach(function (c) {
      var mark = state.sort && state.sort[0] === c[0] ? (state.sort[1] > 0 ? " ▲" : " ▼") : "";
      var th = el("th", { scope: "col" }, [el("button", { type: "button", text: c[1] + mark })]);
      th.firstChild.addEventListener("click", function () {
        state.sort = [c[0], state.sort && state.sort[0] === c[0] ? -state.sort[1] : 1];
        renderTable(t);
      });
      tr.appendChild(th);
    });
    tab.appendChild(el("thead", {}, [tr]));
    var body = el("tbody");
    rows.forEach(function (r) {
      var row = el("tr");
      cols.forEach(function (c) {
        var k = c[0], v = r[k], td;
        if (k === "subtype") td = el("td", {}, [chip(v)]);
        else if (k === "score" || k === "P_High") td = el("td", {}, [bar(v, COLORS["PMS-High"])]);
        else if (k === "P_Low") td = el("td", {}, [bar(v, COLORS["PMS-Low"])]);
        else if (k === "conflict") td = el("td", { text: v ? "yes" : "" });
        else td = el("td", { text: String(v) });
        row.appendChild(td);
      });
      body.appendChild(row);
    });
    tab.appendChild(body);
  }

  function renderQC(qc) {
    var box = $("qc"), items = [];
    var OK = "ok", INFO = "info", WARN = "warn";
    if (state.model === "rna") {
      items.push([INFO, "No batch correction: each tumor was scored on its own, as for the validation cohort in " +
                  "the paper. For ComBat, use the Python package."]);
      items.push([INFO, "Scale: " + qc.scale + "."]);
      var ren = Object.keys(qc.renamed_genes);
      if (ren.length) {
        items.push([INFO, "Renamed to current gene symbols: " +
                    ren.map(function (a) { return a + " → " + qc.renamed_genes[a]; }).join(", ") + "."]);
      }
      items.push(qc.missing_model_genes.length
        ? [WARN, "Model genes not found: " + qc.missing_model_genes.join(", ") + "."]
        : [OK, "All model genes found."]);
    } else {
      if (qc.level === "gene") items.push([INFO, "Gene-level beta values were detected and used as supplied."]);
      else items.push([INFO, "Model promoter probes found in your data: " + Math.round(100 * qc.model_probes_matched) + "%."]);
      items.push([qc.gene_coverage >= 0.95 ? OK : WARN,
                  "Model genes covered: " + Math.round(100 * qc.gene_coverage) + "% (95% or more recommended)."]);
      items.push([qc.pathway_coverage >= 1 ? OK : WARN, "Pathways scored: " + Math.round(100 * qc.pathway_coverage) + "%."]);
    }
    qc.warnings.forEach(function (w) { items.push([WARN, w]); });
    box.textContent = "";
    var ul = el("ul", { class: "qc" });
    items.forEach(function (it) { ul.appendChild(el("li", { class: it[0], text: it[1] })); });
    box.appendChild(ul);
  }

  /* ---------- downloads ---------- */

  function download(text, name, type) {
    var url = URL.createObjectURL(new Blob([text], { type: type }));
    var a = el("a", { href: url, download: name });
    document.body.appendChild(a);
    a.click();
    a.remove();
    setTimeout(function () { URL.revokeObjectURL(url); }, 1000);
  }

  function csvField(v) {
    var s = typeof v === "boolean" ? (v ? "True" : "False") : String(v);
    return /[",\n]/.test(s) ? '"' + s.replace(/"/g, '""') + '"' : s;
  }

  function downloadCSV() {
    var res = state.result[state.model];
    var cols = state.model === "rna" ? ["sample", "score", "subtype", "n_pairs_filled"]
      : ["sample", "P_High", "P_Low", "subtype", "conflict"];
    var lines = [cols.join(",")].concat(res.table.map(function (r) {
      return cols.map(function (c) { return csvField(r[c]); }).join(",");
    }));
    download(lines.join("\n") + "\n", "transmeth_" + state.model + "_results.csv", "text/csv");
  }

  function downloadQC() {
    var res = state.result[state.model];
    var qc = Object.assign({ app: "TransMeth offline app", version: M.version, file: state.data[state.model].name }, res.qc);
    download(JSON.stringify(qc, null, 1), "transmeth_" + state.model + "_qc.json", "application/json");
  }

  /* ---------- example data ---------- */

  function exampleBlob(model) {
    if (model === "rna") return new Blob([$("ex-rna").textContent.trim() + "\n"], { type: "text/csv" });
    var b64 = $("ex-pms").textContent.replace(/\s+/g, "");
    var bin = atob(b64), bytes = new Uint8Array(bin.length);
    for (var i = 0; i < bin.length; i++) bytes[i] = bin.charCodeAt(i);
    return new Blob([bytes], { type: "application/gzip" });
  }

  /* ---------- wiring ---------- */

  document.querySelectorAll("[data-model]").forEach(function (b) {
    b.addEventListener("click", function () { setModel(b.getAttribute("data-model")); });
  });
  $("allow-missing").addEventListener("change", compute);
  $("orient").addEventListener("change", compute);
  $("choose").addEventListener("click", function () { $("file").click(); });
  $("file").addEventListener("change", function (e) {
    var f = e.target.files[0];
    if (f) load(f, f.name);
    e.target.value = "";
  });
  $("example").addEventListener("click", function () {
    load(exampleBlob(state.model), TEXT[state.model].example);
  });
  var drop = $("drop");
  ["dragenter", "dragover"].forEach(function (ev) {
    drop.addEventListener(ev, function (e) { e.preventDefault(); drop.classList.add("over"); });
  });
  ["dragleave", "drop"].forEach(function (ev) {
    drop.addEventListener(ev, function (e) { e.preventDefault(); drop.classList.remove("over"); });
  });
  drop.addEventListener("drop", function (e) {
    var f = e.dataTransfer.files[0];
    if (f) load(f, f.name);
  });
  $("dl-csv").addEventListener("click", downloadCSV);
  $("dl-qc").addEventListener("click", downloadQC);
  $("rna-gene-list").textContent = M.rna.genes.join(", ");
  setModel("rna");
})();
