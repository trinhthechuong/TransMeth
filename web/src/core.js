/* TransMeth offline core: reading tables and both models, in plain JavaScript.
 *
 * Mirrors the Python package (src/transmeth: io.py, rna.py, pms.py, predict_rna with
 * batch_correction=False, predict_pms). tests/test_web.py runs this file under Node on the CPTAC
 * fixtures and requires the same scores, probabilities and labels as the Python package.
 * Works in the browser (global TMCore) and in Node (module.exports).
 */
(function (root, factory) {
  if (typeof module === "object" && module.exports) module.exports = factory();
  else root.TMCore = factory();
})(typeof self !== "undefined" ? self : this, function () {
  "use strict";

  var LABELS = { High: "PMS-High", Intermediate: "PMS-Int", Low: "PMS-Low" };
  var PAIR_SEP = "__vs__";
  var EPIC_V2 = /_(TC|BC|TO|BO)\d+$/;
  // QC thresholds, as in src/transmeth/qc.py (benchmarks/03).
  var MIN_GENE_COVERAGE = 0.95;
  var MIN_PATHWAY_COVERAGE = 1.0;
  var PMS_THR = 0.2;
  var PMS_MIN_GENES = 5;

  function TMError(message) {
    var e = new Error(message);
    e.tm = true;
    return e;
  }

  /* ---------- models built from the shipped assets ---------- */

  function createModels(assets) {
    var tmj = assets.transmeth;
    var genes = {};
    tmj.pairs.forEach(function (p) { p.split(PAIR_SEP).forEach(function (g) { genes[g] = true; }); });
    var rnaGenes = Object.keys(genes).sort();
    var aliases = assets.aliases;
    var rnaKeys = new Set(rnaGenes.concat(Object.keys(aliases)));

    var probeGene = new Map(); // probe -> [genes]
    Object.keys(assets.probes).forEach(function (g) {
      assets.probes[g].forEach(function (p) {
        if (!probeGene.has(p)) probeGene.set(p, []);
        probeGene.get(p).push(g);
      });
    });
    var modelGenes = new Set();
    Object.keys(assets.members).forEach(function (k) {
      assets.members[k].forEach(function (g) { modelGenes.add(g); });
    });

    return {
      version: assets.version,
      rna: {
        pairs: tmj.pairs, coef: tmj.coef, intercept: tmj.intercept || {}, cutoffs: tmj.cutoffs,
        genes: rnaGenes, aliases: aliases,
        keyOf: function (id) { return rnaKeys.has(id) ? id : null; },
        orientKey: function (k) { return genes[k] === true; }
      },
      pms: {
        ovr: assets.pms_ovr, members: assets.members, probes: assets.probes, modelGenes: modelGenes,
        keyOf: function (id) {
          var c = id.replace(EPIC_V2, "");
          if (probeGene.has(c)) return "p:" + c;
          if (modelGenes.has(id)) return "g:" + id;
          return null;
        },
        orientKey: function () { return true; }
      }
    };
  }

  /* ---------- streaming table reader ---------- */

  function unquote(s) {
    s = s.trim();
    if (s.length >= 2 && s.charCodeAt(0) === 34 && s.charCodeAt(s.length - 1) === 34) s = s.slice(1, -1).trim();
    return s;
  }

  function detectDelimiter(line) {
    if (line.indexOf("\t") >= 0) return "\t";
    if (line.indexOf(",") >= 0) return ",";
    if (line.indexOf(";") >= 0) return ";";
    return "\t";
  }

  function makeNumber(decimalComma) {
    return function (s) {
      s = unquote(s);
      if (s === "") return NaN;
      if (decimalComma) s = s.replace(",", ".");
      return Number(s); // NA, NaN, null -> NaN
    };
  }

  /* Read a CSV/TSV/TXT table (optionally gzip-compressed) line by line and keep only the rows and
   * columns whose ID `keyOf` recognises. Everything else is discarded as it is read.
   * Returns both possible orientations; `orient` picks one. */
  async function readTable(blob, name, keyOf, onProgress) {
    var total = blob.size || 0;
    var done = 0;
    var stream = blob.stream();
    if (onProgress) {
      stream = stream.pipeThrough(new TransformStream({
        transform: function (chunk, ctl) { done += chunk.byteLength; onProgress(total ? done / total : 0); ctl.enqueue(chunk); }
      }));
    }
    if (/\.gz$/i.test(name)) stream = stream.pipeThrough(new DecompressionStream("gzip"));
    var reader = stream.pipeThrough(new TextDecoderStream()).getReader();

    var st = {
      header: null, delim: null, num: null, offset: null,
      colIdx: [], colKeys: [], // header columns that are features (samples in rows)
      rowKeys: [], rowVals: [], // feature rows (features in rows)
      rowIds: [], colVals: [], // every data row's ID and its feature columns (samples in rows)
      nRows: 0
    };

    function onLine(line) {
      if (line.length && line.charCodeAt(line.length - 1) === 13) line = line.slice(0, -1);
      if (!line.trim()) return;
      if (st.header === null) {
        st.delim = detectDelimiter(line);
        st.num = makeNumber(st.delim !== ",");
        st.header = line.split(st.delim).map(unquote);
        return;
      }
      var d = st.delim;
      var cut = line.indexOf(d);
      var id = unquote(cut < 0 ? line : line.slice(0, cut));
      var fields = null;
      if (st.offset === null) {
        // R writes no header cell above the row names: the header is then one field shorter.
        fields = line.split(d);
        st.offset = fields.length === st.header.length + 1 ? 1 : 0;
        for (var j = 1 - st.offset; j < st.header.length; j++) {
          var k = keyOf(st.header[j]);
          if (k !== null) { st.colIdx.push(j + st.offset); st.colKeys.push(k); }
        }
      }
      st.nRows++;
      st.rowIds.push(id);
      var key = keyOf(id);
      if (key !== null || st.colIdx.length) {
        if (fields === null) fields = line.split(d);
        if (key !== null) {
          var n = st.header.length - (1 - st.offset);
          var v = new Float64Array(n);
          for (var i = 0; i < n; i++) v[i] = i + 1 < fields.length ? st.num(fields[i + 1]) : NaN;
          st.rowKeys.push(key);
          st.rowVals.push(v);
        }
        if (st.colIdx.length) {
          var c = new Float64Array(st.colIdx.length);
          for (var q = 0; q < st.colIdx.length; q++) {
            var f = st.colIdx[q];
            c[q] = f < fields.length ? st.num(fields[f]) : NaN;
          }
          st.colVals.push(c);
        }
      }
    }

    var buf = "";
    for (;;) {
      var r = await reader.read();
      if (r.done) break;
      buf += r.value;
      var start = 0, i;
      while ((i = buf.indexOf("\n", start)) >= 0) { onLine(buf.slice(start, i)); start = i + 1; }
      buf = buf.slice(start);
    }
    if (buf.length) onLine(buf);
    if (st.header === null || st.offset === null) throw TMError("The file is empty or has no data rows.");
    st.sampleNames = st.header.slice(1 - st.offset);
    return st;
  }

  // Average values that share a feature ID, ignoring missing values (pandas groupby mean).
  function groupMean(keys, vecs, n) {
    var sum = new Map(), cnt = new Map(), order = [];
    for (var a = 0; a < keys.length; a++) {
      var k = keys[a];
      if (!sum.has(k)) { sum.set(k, new Float64Array(n)); cnt.set(k, new Float64Array(n)); order.push(k); }
      var s = sum.get(k), c = cnt.get(k), v = vecs[a];
      for (var i = 0; i < n; i++) if (!Number.isNaN(v[i])) { s[i] += v[i]; c[i] += 1; }
    }
    var out = new Map();
    order.forEach(function (k) {
      var s = sum.get(k), c = cnt.get(k), m = new Float64Array(n);
      for (var i = 0; i < n; i++) m[i] = c[i] > 0 ? s[i] / c[i] : NaN;
      out.set(k, m);
    });
    return out;
  }

  /* Features x samples. samplesInRows: null (detect: the side holding more model features is the
   * feature axis, ties -> features in rows), true or false. */
  function orient(st, samplesInRows, orientKey) {
    var nCol = st.colKeys.filter(orientKey).length;
    var nRow = st.rowKeys.filter(orientKey).length;
    var sir = samplesInRows === null || samplesInRows === undefined ? nCol > nRow : samplesInRows;
    if (!sir) {
      return { samplesInRows: false, samples: st.sampleNames.slice(),
               features: groupMean(st.rowKeys, st.rowVals, st.sampleNames.length) };
    }
    var nS = st.rowIds.length;
    // st.colVals holds one entry per data row only when the header had feature columns.
    var vecs = st.colKeys.map(function (_, q) {
      var v = new Float64Array(nS);
      for (var s = 0; s < nS; s++) v[s] = st.colVals.length ? st.colVals[s][q] : NaN;
      return v;
    });
    return { samplesInRows: true, samples: st.rowIds.slice(), features: groupMean(st.colKeys, vecs, nS) };
  }

  function sigmoid(x) { return 1 / (1 + Math.exp(-x)); }

  /* ---------- TransMeth (RNA) ---------- */

  function predictRNA(models, data, opts) {
    var m = models.rna;
    var allowMissing = !!(opts && opts.allowMissing);
    var F = new Map(data.features);
    var nS = data.samples.length;
    if (!nS) throw TMError("No tumors (sample columns) were found in the file.");
    var qc = { model: "TransMeth", n_samples: nS, renamed_genes: {}, warnings: [],
               batch_correction: { applied: false, reason: "not available in the offline app" } };

    Object.keys(m.aliases).forEach(function (old) {
      var cur = m.aliases[old];
      if (F.has(old) && !F.has(cur)) { F.set(cur, F.get(old)); qc.renamed_genes[old] = cur; }
    });
    var missing = m.genes.filter(function (g) { return !F.has(g); });
    qc.missing_model_genes = missing;
    if (missing.length === m.genes.length) {
      throw TMError("None of the TransMeth genes were found. The first column (or the header, if tumors are in " +
                    "rows) must hold HGNC gene symbols, such as KDR or BCL2.");
    }
    if (missing.length && !allowMissing) {
      throw TMError("Model genes not found in the data: " + missing.join(", ") +
                    ". Check gene symbols, or turn on “Score with missing model genes”.");
    }

    var allInt = true, vmax = -Infinity, nFinite = 0;
    m.genes.forEach(function (g) {
      if (!F.has(g)) return;
      F.get(g).forEach(function (x) {
        if (Number.isFinite(x)) { nFinite++; if (x !== Math.round(x)) allInt = false; if (x > vmax) vmax = x; }
      });
    });
    if (nFinite && allInt && vmax > 1000) {
      throw TMError("These values look like raw read counts (whole numbers, large values). TransMeth needs TPM " +
                    "or FPKM for RNA-seq, or normalized intensities for microarray. Convert the counts to TPM " +
                    "over the whole transcriptome, then load the table again.");
    }

    var ok = m.pairs.filter(function (p) { return p.split(PAIR_SEP).every(function (g) { return F.has(g); }); });
    var used = {};
    ok.forEach(function (p) { p.split(PAIR_SEP).forEach(function (g) { used[g] = true; }); });
    var usedGenes = Object.keys(used);
    var mx = -Infinity;
    usedGenes.forEach(function (g) { F.get(g).forEach(function (x) { if (x > mx) mx = x; }); });
    var linear = mx > 30;
    var present = m.genes.filter(function (g) { return F.has(g); });
    var pmx = -Infinity;
    present.forEach(function (g) { F.get(g).forEach(function (x) { if (x > pmx) pmx = x; }); });
    qc.scale = pmx > 30 ? "linear, transformed to log2(x + 1)" : "log2 as supplied";

    var L = {};
    usedGenes.forEach(function (g) {
      var v = F.get(g);
      L[g] = linear ? Array.prototype.map.call(v, function (x) { return Math.log2(Math.max(x, 0) + 1); }) : v;
    });

    var keys = Object.keys(m.coef);
    var nMissPairs = m.pairs.length - ok.length;
    var rows = [], anyNaN = false;
    for (var s = 0; s < nS; s++) {
      var z = new Float64Array(m.pairs.length), nNaN = 0;
      for (var k = 0; k < m.pairs.length; k++) {
        var p = m.pairs[k];
        if (ok.indexOf(p) < 0) { z[k] = 0; continue; }
        var ab = p.split(PAIR_SEP);
        var d = Math.fround(L[ab[0]][s] - L[ab[1]][s]); // float32 log-ratios, as in the fitted model
        if (Number.isNaN(d)) { nNaN++; d = 0; }
        z[k] = d;
      }
      if (nNaN) anyNaN = true;
      var psum = 0;
      keys.forEach(function (key) {
        var c = m.coef[key], acc = 0;
        for (var j = 0; j < c.length; j++) acc += z[j] * c[j];
        psum += sigmoid(acc + (m.intercept[key] || 0));
      });
      var score = psum / keys.length;
      var lab = score >= m.cutoffs[1] ? "High" : score < m.cutoffs[0] ? "Low" : "Intermediate";
      rows.push({ sample: data.samples[s], score: score, subtype: LABELS[lab], n_pairs_filled: nNaN + nMissPairs });
    }
    if (anyNaN && !allowMissing) {
      throw TMError("Some tumors have missing values in model genes. Turn on “Score with missing model " +
                    "genes” to score them without these genes.");
    }
    if (rows.some(function (r) { return r.n_pairs_filled > 0; })) {
      qc.warnings.push("Some gene pairs could not be computed and were set to 0. Scores keep their ranking, but " +
                       "labels change for about one tumor in four even when a single model gene is missing; " +
                       "treat the labels of the affected tumors with caution.");
    }
    return { table: rows, qc: qc };
  }

  /* ---------- PMS classifier (DNA methylation) ---------- */

  function median(a) {
    if (!a.length) return NaN;
    a.sort(function (x, y) { return x - y; });
    var h = a.length >> 1;
    return a.length % 2 ? a[h] : (a[h - 1] + a[h]) / 2;
  }

  function predictPMS(models, data) {
    var m = models.pms;
    var nS = data.samples.length;
    if (!nS) throw TMError("No tumors (sample columns) were found in the file.");
    var nP = 0, nG = 0;
    data.features.forEach(function (_, k) { if (k.charCodeAt(0) === 112) nP++; else nG++; });
    var level = nP > 0 && nP >= nG ? "probe" : "gene";
    var qc = { model: "PMS", level: level, n_samples: nS, warnings: [] };

    var gb = new Map(); // gene -> Float64Array (gene-level beta)
    if (level === "probe") {
      var modelProbes = new Set(), have = 0;
      Object.keys(m.probes).forEach(function (g) { m.probes[g].forEach(function (p) { modelProbes.add(p); }); });
      modelProbes.forEach(function (p) { if (data.features.has("p:" + p)) have++; });
      qc.model_probes_matched = modelProbes.size ? have / modelProbes.size : 0;
      Object.keys(m.probes).forEach(function (g) {
        var vs = m.probes[g].filter(function (p) { return data.features.has("p:" + p); })
          .map(function (p) { return data.features.get("p:" + p); });
        if (!vs.length) return;
        var out = new Float64Array(nS);
        for (var s = 0; s < nS; s++) {
          var a = [];
          for (var t = 0; t < vs.length; t++) if (!Number.isNaN(vs[t][s])) a.push(vs[t][s]);
          out[s] = median(a);
        }
        gb.set(g, out);
      });
    } else {
      data.features.forEach(function (v, k) { if (k.charCodeAt(0) === 103) gb.set(k.slice(2), v); });
    }

    var vmin = Infinity, vmax = -Infinity, nFinite = 0;
    gb.forEach(function (v) {
      v.forEach(function (x) { if (Number.isFinite(x)) { nFinite++; if (x < vmin) vmin = x; if (x > vmax) vmax = x; } });
    });
    if (!nFinite) {
      throw TMError("None of the model's promoter probes or genes were found. The first column (or the header, " +
                    "if tumors are in rows) must hold Illumina probe IDs (450K, EPIC or EPIC v2, such as " +
                    "cg00000029) or gene symbols.");
    }
    if (vmin < 0 || vmax > 1) {
      throw TMError("Values outside [0, 1]: the PMS classifier needs beta values, not M-values.");
    }

    qc.gene_coverage = gb.size / m.modelGenes.size;
    var names = Object.keys(m.members), scored = 0;
    var X = {};
    names.forEach(function (name) {
      var g = m.members[name].filter(function (x) { return gb.has(x); });
      var col = new Float64Array(nS);
      if (g.length >= PMS_MIN_GENES) {
        scored++;
        for (var s = 0; s < nS; s++) {
          var c = 0;
          for (var t = 0; t < g.length; t++) if (gb.get(g[t])[s] >= PMS_THR) c++;
          col[s] = c / g.length;
        }
      }
      X[name] = col;
    });
    qc.pathway_coverage = scored / names.length;
    if (qc.gene_coverage < MIN_GENE_COVERAGE || qc.pathway_coverage < MIN_PATHWAY_COVERAGE) {
      qc.warnings.push("Low coverage of the model's genes or pathways; PMS labels may be unreliable.");
    }

    var o = m.ovr, thr = o.threshold, rows = [];
    for (var s2 = 0; s2 < nS; s2++) {
      var zh = 0, zl = 0;
      for (var f = 0; f < o.features.length; f++) {
        var xs = (X[o.features[f]][s2] - o.scaler_mean[f]) / o.scaler_scale[f];
        zh += xs * o.c_high.coef[f];
        zl += xs * o.c_low.coef[f];
      }
      var ph = sigmoid(zh + o.c_high.intercept), pl = sigmoid(zl + o.c_low.intercept);
      var hi = ph >= thr, lo = pl >= thr;
      var lab = hi && !lo ? "High" : lo && !hi ? "Low" : !hi && !lo ? "Intermediate" : ph >= pl ? "High" : "Low";
      rows.push({ sample: data.samples[s2], P_High: ph, P_Low: pl, subtype: LABELS[lab], conflict: hi && lo });
    }
    return { table: rows, qc: qc };
  }

  return {
    LABELS: LABELS, createModels: createModels, readTable: readTable, orient: orient,
    predictRNA: predictRNA, predictPMS: predictPMS
  };
});
