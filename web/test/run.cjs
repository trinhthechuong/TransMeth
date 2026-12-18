// Run the core of the built offline app under Node, for tests/test_web.py.
// usage: node run.cjs <transmeth.html> <rna|pms> <table file> '<options JSON>'
// Prints {table, qc} as JSON, or {error} when the app would show an error.
"use strict";
const fs = require("fs");

function block(html, id) {
  const m = html.match(new RegExp('<script id="' + id + '"[^>]*>([\\s\\S]*?)</script>'));
  if (!m) throw new Error("no script block " + id);
  return m[1];
}

(async () => {
  const [htmlPath, kind, file, optsJSON] = process.argv.slice(2);
  const opts = JSON.parse(optsJSON || "{}");
  const html = fs.readFileSync(htmlPath, "utf8");
  const mod = { exports: {} };
  new Function("module", "exports", block(html, "tm-core"))(mod, mod.exports);
  const TM = mod.exports;
  const M = TM.createModels(JSON.parse(block(html, "tm-assets")));
  try {
    const blob = await fs.openAsBlob(file);
    const raw = await TM.readTable(blob, file, M[kind].keyOf);
    const sir = opts.samplesInRows === undefined ? null : opts.samplesInRows;
    const data = TM.orient(raw, sir, M[kind].orientKey);
    const res = kind === "rna" ? TM.predictRNA(M, data, opts) : TM.predictPMS(M, data);
    process.stdout.write(JSON.stringify(res));
  } catch (e) {
    if (!e.tm) throw e;
    process.stdout.write(JSON.stringify({ error: e.message }));
  }
})();
