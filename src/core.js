// Randomization lists and how they behave. Pure logic: no page access.
// ---------- repeatable random numbers: cyrb128 seeding, sfc32 generator ----------
export function stream(seed) {
  let a = 1779033703, b = 3144134277, c = 1013904242, d = 2773480762; const M = Math.imul; for (const ch of String(seed)) { const k = ch.codePointAt(0); a = b ^ M(a ^ k, 597399067); b = c ^ M(b ^ k, 2869860233); c = d ^ M(c ^ k, 951274213); d = a ^ M(d ^ k, 2716044179); }
  a = M(c ^ (a >>> 18), 597399067); b = M(d ^ (b >>> 22), 2869860233); c = M(a ^ (c >>> 17), 951274213); d = M(b ^ (d >>> 19), 2716044179); a ^= b ^ c ^ d; b ^= a; c ^= a; d ^= a;
  const u = () => { a |= 0; b |= 0; c |= 0; d |= 0; const t = (a + b | 0) + d | 0; d = d + 1 | 0; a = b ^ b >>> 9; b = c + (c << 3) | 0; c = c << 21 | c >>> 11; c = c + t | 0; return t >>> 0; }; for (let i = 0; i < 16; i++) u();
  const int = (n) => { const top = 4294967296 - 4294967296 % n; let x; do x = u(); while (x >= top); return x % n; };   // no bias towards small numbers
  return { int, frac: () => u() / 4294967296 };
}
const total = (d) => d.arms.reduce((s, a) => s + a.ratio, 0);
const pickBy = (w, r) => { let x = r.frac() * w.reduce((a, b) => a + b, 0); for (let i = 0; i < w.length; i++) if ((x -= w[i]) < 0) return i; return w.length - 1; };
const byRatio = (d, r) => { let x = r.int(total(d)); for (let i = 0; i < d.arms.length; i++) if ((x -= d.arms[i].ratio) < 0) return i; };
export function block(d, size, r) { const one = size / total(d), b = d.arms.flatMap((a, i) => Array(a.ratio * one).fill(i)); for (let i = b.length - 1; i > 0; i--) { const j = r.int(i + 1); [b[i], b[j]] = [b[j], b[i]]; } return b; }

// ---------- strata ----------
export function strata(d) {   // one list for each combination of site and stratified factor
  let out = [{ site: null, lv: [] }]; if (d.bySite && d.sites > 1) out = Array.from({ length: d.sites }, (_, i) => ({ site: i, lv: [] })); for (const f of d.factors) out = out.flatMap((s) => f.levels.map((_, i) => ({ site: s.site, lv: [...s.lv, i] }))); return out;
}
export const siteName = (i) => `Site ${String(i + 1).padStart(2, "0")}`, label = (d, s) => [...(s.site === null ? [] : [siteName(s.site)]), ...s.lv.map((l, i) => `${d.factors[i].name}: ${d.factors[i].levels[l]}`)].join(", ") || "Whole trial";
export function placesFor(d) { const n = d.method === "simple" ? 1 : strata(d).length; if (d.places) return d.places; return n === 1 ? d.n : Math.max(Math.max(...d.sizes) * 2, Math.ceil(d.n / n * 2)); }

// ---------- the lists ----------
export function schedule(d) {   // each list has its own stream, so adding a site leaves the others as they were
  const lists = d.method === "simple" ? [{ site: null, lv: [] }] : strata(d), want = placesFor(d), w = String(lists.length).length < 2 ? 2 : String(lists.length).length; let no = 0;
  return lists.map((s, k) => { const name = label(d, s), r = stream(`${d.seed}|${d.method}|${name}`), rows = []; let b = 0; while (rows.length < want) { if (d.method === "simple") rows.push({ arm: byRatio(d, r), block: null }); else { const size = d.sizes[d.sizes.length > 1 ? r.int(d.sizes.length) : 0]; b++; block(d, size, r).forEach((arm) => rows.push({ arm, block: b, size })); } } rows.forEach((x, i) => { x.id = `${String(k + 1).padStart(w, "0")}-${String(i + 1).padStart(3, "0")}`; x.no = ++no; }); return { ...s, name, rows }; });
}
const CRC = Array.from({ length: 256 }, (_, n) => { for (let k = 0; k < 8; k++) n = n & 1 ? 0xedb88320 ^ (n >>> 1) : n >>> 1; return n >>> 0; });
const crc32 = (b) => { let c = ~0; for (const x of b) c = CRC[(c ^ x) & 255] ^ (c >>> 8); return ~c >>> 0; };
export const fingerprint = (d, lists) => crc32(new TextEncoder().encode(lists.flatMap((l) => l.rows.map((r) => `${l.name}|${r.id}|${d.arms[r.arm].name}`)).join("\n"))).toString(16).toUpperCase().padStart(8, "0").replace(/(....)/, "$1-");

// ---------- minimization, Pocock and Simon 1975 ----------
export function minimizer(d, r) {
  const K = d.arms.length, zero = () => Array(K).fill(0), all = zero(), site = Array.from({ length: d.sites }, zero), fac = d.factors.map((f) => f.levels.map(zero)), use = d.bySite && d.sites > 1;
  return (p) => { const sets = [all, ...(use ? [site[p.site]] : []), ...p.lv.map((l, i) => fac[i][l])], cost = d.arms.map((_, k) => sets.reduce((s, c) => { let lo = Infinity, hi = -Infinity; for (let j = 0; j < K; j++) { const v = (c[j] + (j === k)) / d.arms[j].ratio; if (v < lo) lo = v; if (v > hi) hi = v; } return s + hi - lo; }, 0)), best = Math.min(...cost), win = cost.map((c) => c - best < 1e-9), few = win.filter(Boolean).length;
    let arm; if (few === K) arm = byRatio(d, r); else { const inside = r.frac() < d.p; arm = pickBy(d.arms.map((a, k) => win[k] === inside ? a.ratio : 0), r); } sets.forEach((c) => c[arm]++); return { arm, cost, sure: few < K && d.p === 1 && few === 1 }; };
}

// ---------- how a method behaves ----------
// People arrive at random, equally likely at any site and any level. The guesser is someone at a site in an
// open-label trial who remembers every earlier treatment in their own list (or site), and knows a fixed block size.
export function behave(d, sims, seed, acc) {
  const K = d.arms.length, R = total(d), share = d.arms.map((a) => a.ratio / R), r = stream(`behave|${seed}|${d.method}|${d.sizes}`), nf = d.factors.length, zero = () => Array(K).fill(0), off = (c) => { const n = c.reduce((a, b) => a + b); let m = 0; for (let k = 0; k < K; k++) m = Math.max(m, Math.abs(c[k] - n * share[k])); return m; }; acc ||= { t: 0, all: [], site: 0, fac: 0, right: 0, sure: 0, people: 0 };
  const top = Math.max(...d.arms.map((a) => a.ratio)), avg = d.sizes.reduce((a, b) => a + b, 0) / d.sizes.length;
  for (let s = 0; s < sims; s++) {
    const all = zero(), site = Array.from({ length: d.sites }, zero), fac = d.factors.map((f) => f.levels.map(zero)), lists = new Map(), min = d.method === "min" ? minimizer(d, r) : null;
    for (let i = 0; i < d.n; i++) {
      const p = { site: r.int(d.sites), lv: d.factors.map((f) => r.int(f.levels.length)) }; let arm, seen, m, sure = false;
      if (d.method === "simple") { arm = byRatio(d, r); }
      else if (min) { arm = (seen = site[p.site], m = seen.reduce((a, b) => a + b) + R, min(p)); sure = arm.sure && d.sites === 1; arm = arm.arm; }
      else { const key = `${d.bySite ? p.site : ""}|${p.lv}`; let l = lists.get(key); if (!l) lists.set(key, l = { q: [], had: zero(), done: 0 }); if (!l.q.length) { const size = d.sizes[d.sizes.length > 1 ? r.int(d.sizes.length) : 0]; l.q = block(d, size, r); l.start = l.done; } const own = d.bySite || d.sites === 1; if (own) { seen = l.had; m = d.sizes.length > 1 ? (Math.floor(l.done / avg) + 1) * avg : l.start + d.sizes[0]; if (d.sizes.length === 1) sure = l.q.every((v) => v === l.q[0]); } arm = l.q.shift(); l.done++; seen = own ? [...l.had] : undefined; l.had[arm]++; }
      const score = d.arms.map((a, k) => seen ? m * share[k] - seen[k] : a.ratio), hi = Math.max(...score), tie = score.map((v) => v > hi - 1e-9), c = tie.filter(Boolean).length; if (tie[arm]) acc.right += 1 / c; if (sure) acc.sure++; acc.people++;
      all[arm]++; site[p.site][arm]++; p.lv.forEach((l, j) => fac[j][l][arm]++);
    }
    acc.t++; acc.all.push(off(all)); acc.site += site.reduce((a, c) => a + off(c), 0) / d.sites; if (nf) acc.fac += fac.reduce((a, f) => a + f.reduce((x, c) => x + off(c), 0) / f.length, 0) / nf;
  }
  acc.base = top / R; return acc;
}
export function sum(a, d) { const v = [...a.all].sort((x, y) => x - y); return { all: v.reduce((x, y) => x + y, 0) / a.t, worst: v[Math.min(v.length - 1, Math.floor(v.length * 0.95))], site: a.site / a.t, fac: d.factors.length ? a.fac / a.t : null, right: a.right / a.people, sure: a.sure / a.people, base: a.base }; }

// ---------- checking the setup ----------
export function problems(d) {
  const e = [], R = total(d), int = (v, a, b) => Number.isInteger(v) && v >= a && v <= b, names = d.arms.map((a) => a.name.trim().toLowerCase());
  if (!int(d.n, 4, 5000)) e.push(["n", "Enter 4 to 5,000 people."]); if (!int(d.sites, 1, 200)) e.push(["sites", "Enter 1 to 200 sites."]);
  d.arms.forEach((a, i) => { if (!a.name.trim()) e.push([`an${i}`, "Give every group a name."]); else if (names.indexOf(names[i]) !== i) e.push([`an${i}`, "Give each group a different name."]); if (!int(a.ratio, 1, 10)) e.push([`ar${i}`, "Use whole numbers from 1 to 10 for each group's share."]); });
  d.factors.forEach((f, i) => { if (!f.name.trim()) e.push([`fn${i}`, "Name each factor, or remove it."]); if (f.levels.length < 2 || f.levels.length > 6) e.push([`fl${i}`, "List 2 to 6 levels for each factor, separated by commas."]); else if (new Set(f.levels.map((l) => l.toLowerCase())).size < f.levels.length) e.push([`fl${i}`, "Each level of a factor needs a different name."]); }); if (e.length) return e;
  if (d.method === "block" || d.method === "mixed") { if (!d.sizes.length || d.sizes.some((s) => !int(s, R, 60) || s % R)) e.push(["sizes", `Block sizes must be multiples of ${R} (${d.arms.map((a) => a.ratio).join(" + ")}), up to 60.`]); else if (d.method === "mixed" && new Set(d.sizes).size < 2) e.push(["sizes", "Give at least two different sizes, separated by commas."]); if (!e.length && (strata(d).length > 1000 || strata(d).length * placesFor(d) > 50000)) e.push(["places", "That makes too many lists or places. Use fewer factors or sites, or balance with minimization."]); }
  if (d.method === "min" && !(d.p >= 0.5 && d.p <= 1)) e.push(["p", "Enter a chance from 50 to 100%."]); if (d.places !== null && !int(d.places, 1, 5000)) e.push(["places", "Enter 1 to 5,000 places, or leave it empty."]); if (!String(d.seed).trim()) e.push(["seed", "Enter a seed. Any words or numbers will do."]); return e;
}
export function advice(d) {
  const out = [], R = total(d); if (d.n % R) out.push(`${d.n} people can't be split exactly ${d.arms.map((a) => a.ratio).join(":")}. A multiple of ${R} can.`);
  if (d.method === "block" || d.method === "mixed") { const k = strata(d).length, per = d.n / k; if (k > 1 && per < Math.max(...d.sizes) * 1.5) out.push(`${k} lists for ${d.n} people is about ${per < 10 ? per.toFixed(1) : Math.round(per)} people per list. Many blocks will not be finished, which weakens the balance. Consider fewer factors, smaller blocks or minimization.`); if (Math.min(...d.sizes) === R && d.arms.length === 2 && d.sizes.length === 1) out.push("With the smallest possible block, staff who learn the first treatments in a block can work out the last one every time."); }
  if (d.method === "simple" && d.n < 200) out.push("With fewer than about 200 people, chance alone can leave the groups noticeably uneven."); if (d.method === "min" && d.p === 1) out.push("At 100%, almost every assignment is fixed by the people before it. A chance of 80% or so keeps some surprise."); return out;
}
export function people(d) {   // a worked example for minimization, with made-up arrivals
  const r = stream(`${d.seed}|people`), m = minimizer(d, stream(`${d.seed}|min`)); return Array.from({ length: d.n }, (_, i) => { const p = { site: r.int(d.sites), lv: d.factors.map((f) => r.int(f.levels.length)) }; return { id: String(i + 1).padStart(3, "0"), ...p, arm: m(p).arm }; });
}

// ---------- words and files ----------
const and = (a) => a.length < 2 ? a.join("") : `${a.slice(0, -1).join(", ")} and ${a.at(-1)}`;
export function paragraph(d) {
  const ratio = d.arms.map((a) => a.ratio).join(":"), arms = and(d.arms.map((a) => a.name)), by = and([...(d.bySite && d.sites > 1 ? ["site"] : []), ...d.factors.map((f) => `${f.name.toLowerCase()} (${f.levels.join(", ")})`)]), open = `Participants will be randomly assigned to ${arms} in a ${ratio} ratio `;
  const how = d.method === "simple" ? "by simple randomization, without blocks or stratification. " : d.method === "min" ? `by minimization (Pocock and Simon), balancing ${by ? `${by}, and ` : ""}the trial as a whole. Imbalance is measured by the range, with equal weight for each factor. The group giving the least imbalance is chosen with a probability of ${Math.round(d.p * 100)}%. ` : `using permuted blocks${by ? `, stratified by ${by}` : ""}. `;
  return `${open}${how}${d.method === "block" || d.method === "mixed" ? "Block sizes will be recorded in a restricted document and not disclosed in this protocol or to site staff. " : ""}The ${d.method === "min" ? "allocation program" : "randomization list"} will be prepared by [name or role], who has no other part in the trial. Assignments will be concealed by [central system or sealed envelopes] until each participant has been enrolled. [Who is blinded, and how unblinding is handled in an emergency.]`;
}
const METHOD = { simple: "Simple randomization", block: "Permuted blocks, one size", mixed: "Permuted blocks, mixed sizes", min: "Minimization" };
export function settings(d, fp) { return [["Setting", "Value"], ["Method", METHOD[d.method]], ["Groups", d.arms.map((a) => `${a.name} (${a.ratio})`).join(", ")], ["People planned", String(d.n)], ["Sites", String(d.sites)], ["Separate list or balance by site", d.sites > 1 && d.method !== "simple" ? (d.bySite ? "Yes" : "No") : "Not used"], ["Factors", d.method === "simple" ? "Not used" : d.factors.map((f) => `${f.name}: ${f.levels.join(", ")}`).join("; ") || "None"], ["Block sizes", d.method === "block" || d.method === "mixed" ? d.sizes.join(", ") : "Not used"], ["Chance of the best-balanced group", d.method === "min" ? `${Math.round(d.p * 100)}%` : "Not used"], ["Places per list", d.method === "min" ? "Not used" : String(placesFor(d))], ["Seed", String(d.seed)], ["Fingerprint", fp], ["Random numbers", "sfc32 generator seeded with cyrb128, one stream per list"], ["Status", "Made with a proof of concept. Not validated. Not for enrolling real participants."]]; }
export function openBook(d, lists, fp) {
  const rows = [["Randomization number", "List", ...(lists.some((l) => l.site !== null) ? ["Site"] : []), ...(d.method === "simple" ? [] : d.factors.map((f) => f.name)), ...(d.method === "simple" ? [] : ["Block", "Block size"]), "Treatment"]], site = rows[0].includes("Site"); lists.forEach((l, k) => l.rows.forEach((r) => rows.push([r.id, String(k + 1), ...(site ? [siteName(l.site)] : []), ...l.lv.map((v, i) => d.factors[i].levels[v]), ...(r.block === null ? [] : [String(r.block), String(r.size)]), d.arms[r.arm].name])));
  return { "CONFIDENTIAL schedule": rows, Totals: [["List", ...d.arms.map((a) => a.name)], ...lists.map((l) => [l.name, ...d.arms.map((_, k) => String(l.rows.filter((r) => r.arm === k).length))])], Settings: settings(d, fp) };
}
export function blindBook(d, lists) {   // no treatment, block or seed: any of them could give an assignment away
  const site = lists.some((l) => l.site !== null), rows = [["Randomization number", ...(site ? ["Site"] : []), ...(d.method === "simple" ? [] : d.factors.map((f) => f.name)), "Participant ID", "Date", "Entered by"]]; lists.forEach((l) => l.rows.forEach((r) => rows.push([r.id, ...(site ? [siteName(l.site)] : []), ...l.lv.map((v, i) => d.factors[i].levels[v]), "", "", ""]))); return { "Enrolment list": rows };
}
export function exampleBook(d, list, fp) { return { "Made-up example": [["Order", "Site", ...d.factors.map((f) => f.name), "Treatment"], ...list.map((p) => [String(+p.id), siteName(p.site), ...p.lv.map((v, i) => d.factors[i].levels[v]), d.arms[p.arm].name])], Settings: settings(d, fp) }; }
const NUM = ["List", "Block", "Block size", "Order"];
export function xlsx(sheets) {
  const X = (s) => String(s ?? "").replace(/[\u0000-\u0008\u000b\u000c\u000e-\u001f\ufffe\uffff]/g, "").slice(0, 32000).replace(/[&<>"]/g, (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;" })[c]), col = (i) => String.fromCharCode(65 + i), H = '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>', ns = "http://schemas.openxmlformats.org/", names = Object.keys(sheets), files = {};
  files["[Content_Types].xml"] = `${H}<Types xmlns="${ns}package/2006/content-types"><Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/><Default Extension="xml" ContentType="application/xml"/><Override PartName="/xl/workbook.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet.main+xml"/><Override PartName="/xl/styles.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.styles+xml"/>${names.map((_, i) => `<Override PartName="/xl/worksheets/sheet${i + 1}.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.worksheet+xml"/>`).join("")}</Types>`;
  files["_rels/.rels"] = `${H}<Relationships xmlns="${ns}package/2006/relationships"><Relationship Id="rId1" Type="${ns}officeDocument/2006/relationships/officeDocument" Target="xl/workbook.xml"/></Relationships>`;
  files["xl/workbook.xml"] = `${H}<workbook xmlns="${ns}spreadsheetml/2006/main" xmlns:r="${ns}officeDocument/2006/relationships"><sheets>${names.map((n, i) => `<sheet name="${X(n)}" sheetId="${i + 1}" r:id="rId${i + 1}"/>`).join("")}</sheets></workbook>`;
  files["xl/_rels/workbook.xml.rels"] = `${H}<Relationships xmlns="${ns}package/2006/relationships">${names.map((_, i) => `<Relationship Id="rId${i + 1}" Type="${ns}officeDocument/2006/relationships/worksheet" Target="worksheets/sheet${i + 1}.xml"/>`).join("")}<Relationship Id="rId${names.length + 1}" Type="${ns}officeDocument/2006/relationships/styles" Target="styles.xml"/></Relationships>`;
  files["xl/styles.xml"] = `${H}<styleSheet xmlns="${ns}spreadsheetml/2006/main"><fonts count="2"><font><sz val="11"/><name val="Calibri"/></font><font><b/><sz val="11"/><name val="Calibri"/></font></fonts><fills count="3"><fill><patternFill patternType="none"/></fill><fill><patternFill patternType="gray125"/></fill><fill><patternFill patternType="solid"><fgColor rgb="FFFFE66B"/></patternFill></fill></fills><borders count="1"><border/></borders><cellStyleXfs count="1"><xf/></cellStyleXfs><cellXfs count="2"><xf applyAlignment="1"><alignment vertical="top" wrapText="1"/></xf><xf fontId="1" fillId="2" applyFont="1" applyFill="1" applyAlignment="1"><alignment vertical="top" wrapText="1"/></xf></cellXfs><cellStyles count="1"><cellStyle name="Normal" xfId="0" builtinId="0"/></cellStyles></styleSheet>`;
  names.forEach((n, i) => { const rows = sheets[n], num = rows[0].map((h, c) => NUM.includes(h) || n === "Totals" && c > 0), w = rows[0].map((_, c) => Math.min(60, Math.max(...rows.slice(0, 400).map((r) => String(r[c] ?? "").length), 10) + 2)), last = `${col(rows[0].length - 1)}${rows.length}`;
    files[`xl/worksheets/sheet${i + 1}.xml`] = `${H}<worksheet xmlns="${ns}spreadsheetml/2006/main"><sheetViews><sheetView workbookViewId="0"><pane ySplit="1" topLeftCell="A2" activePane="bottomLeft" state="frozen"/></sheetView></sheetViews><cols>${w.map((x, c) => `<col min="${c + 1}" max="${c + 1}" width="${x}" customWidth="1"/>`).join("")}</cols><sheetData>${rows.map((r, y) => `<row r="${y + 1}">${r.map((v, c) => v === "" || v == null ? "" : y && num[c] && /^\d+$/.test(v) ? `<c r="${col(c)}${y + 1}" s="0"><v>${v}</v></c>` : `<c r="${col(c)}${y + 1}" s="${y ? 0 : 1}" t="inlineStr"><is><t xml:space="preserve">${X(v)}</t></is></c>`).join("")}</row>`).join("")}</sheetData><autoFilter ref="A1:${last}"/></worksheet>`; });
  const enc = new TextEncoder(), parts = [], cd = []; let off = 0;
  for (const [name, text] of Object.entries(files)) { const nb = enc.encode(name), b = enc.encode(text), crc = crc32(b); const h = (sg, extra) => { const d = new DataView(new ArrayBuffer(extra ? 46 : 30)); let p = 0; const u4 = (x) => { d.setUint32(p, x, true); p += 4; }, u2 = (x) => { d.setUint16(p, x, true); p += 2; }; u4(sg); if (extra) u2(20); u2(20); u2(0x800); u2(0); u2(0); u2(0x5a21); u4(crc); u4(b.length); u4(b.length); u2(nb.length); u2(0); if (extra) { u2(0); u2(0); u2(0); u4(0); u4(off); } return new Uint8Array(d.buffer); }; const local = h(0x04034b50); cd.push(h(0x02014b50, true), nb); parts.push(local, nb, b); off += local.length + nb.length + b.length; }
  const size = cd.reduce((a, x) => a + x.length, 0), e = new DataView(new ArrayBuffer(22)), n = Object.keys(files).length; e.setUint32(0, 0x06054b50, true); e.setUint16(8, n, true); e.setUint16(10, n, true); e.setUint32(12, size, true); e.setUint32(16, off, true);
  const all = [...parts, ...cd, new Uint8Array(e.buffer)], out = new Uint8Array(off + size + 22); let p = 0; for (const x of all) { out.set(x, p); p += x.length; } return out;
}
