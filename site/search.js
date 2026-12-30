(() => {
  const byId = id => document.getElementById(id);
  const form = byId("filters");
  const query = byId("query");
  const area = byId("area");
  const model = byId("model");
  const proof = byId("proof");
  const fullHint = query.placeholder;
  const compact = window.matchMedia("(max-width: 410px)");
  function updateHint() {
    query.placeholder = compact.matches ? "Keyword or problem number" : fullHint;
  }
  compact.addEventListener("change", updateHint);
  updateHint();

  const norm = s => s.toLowerCase().normalize("NFKD")
    .replace(/\p{M}/gu, "")
    .replace(/(\d)\.(\d)/g, "$1point$2").replace(/[^\p{L}\p{N}]+/gu, " ").trim();
  const numberKey = s => /^\d+$/.test(s) ? s.replace(/^0+(?=\d)/, "") : s;
  const platforms = new Set();
  function searchEntry(el, work = null) {
    const raw = JSON.parse(el.dataset.refs || "[]");
    const refs = raw.map(([name, id]) => {
      const platform = norm(name);
      platforms.add(platform);
      return [platform, numberKey(norm(id))];
    });
    const shared = work ? [work.querySelector("h2").textContent, work.dataset.area, ...raw.flat()] : [];
    // Index the same text as an ordinary listing. Part titles already occur in data-search.
    let content = el;
    if (el.querySelector(".featured")) {
      content = el.cloneNode(true);
      const lean = content.querySelector(".part-title .lean");
      if (lean) (content.querySelector(".category") || content).append(lean);
      content.querySelectorAll(".featured, .part-title").forEach(node => node.remove());
    }
    const index = norm([content.textContent, ...shared, el.dataset.search, ...refs.map(ref => ref.join(" "))].join(" "));
    return { el, refs, index, merged: index.replaceAll(" ", "") };
  }

  const list = document.querySelector(".list");
  const rows = [...list.children].map(el => {
    const parts = [...el.querySelectorAll(".paper-row[data-search]")].map(part => ({
      ...searchEntry(part, el), badge: part.querySelector(".featured")
    }));
    return { ...searchEntry(el), parts, pinned: el.hasAttribute("data-position") };
  });
  // The static page already puts featured papers first. Recover the catalogue
  // order once so a match on another part can return to its usual position.
  const original = rows.filter(row => !row.pinned);
  for (const row of rows) {
    if (row.pinned) original.splice(Number(row.el.dataset.position), 0, row);
  }

  // Keep each catalogue paired with its own number, including on multipart pages.
  function referenceFilter(q) {
    if (!q) return null;
    if (platforms.has(q)) return ([name]) => name === q;
    // Match a full preprint identifier before interpreting trailing digits as a problem number.
    const preprint = q.match(/^(.*\D)?(\d{4}point\d{4,}(?:v\d+)?)$/);
    const match = preprint || q.match(/^(.*\D)?(\d+)$/);
    if (!match) return null;
    const platform = (match[1] || "").trim();
    if (platform && !platforms.has(platform)) return null;
    const number = numberKey(match[2]);
    return ([name, id]) => (!platform || platform === name) &&
      (id === number || (preprint && id.replace(/v\d+$/, "") === number));
  }

  const fields = {q: query, area, model, proof};
  function restore() {
    const params = new URLSearchParams(location.search);
    for (const [key, el] of Object.entries(fields)) el.value = params.get(key) || "";
    update(false);
  }
  function update(save = true) {
    const q = norm(query.value);
    const matchesRef = referenceFilter(q);
    const tokens = q.split(" ").filter(Boolean);
    function matches({el, refs, index, merged}) {
      const d = el.dataset;
      if (model.value && !d.model.split(" / ").includes(model.value)) return false;
      if (proof.value && d.lean !== "1") return false;
      return matchesRef ? refs.some(matchesRef) :
        tokens.every(t => index.includes(t) || (t.length >= 5 && merged.includes(t)));
    }
    let found = 0;
    let reorder = false;
    for (const row of rows) {
      const { el, parts } = row;
      el.hidden = (area.value && el.dataset.area !== area.value) || !matches(row);
      if (el.hidden) continue;
      found++;
      if (!parts.length) continue;
      for (const part of parts) part.badge.hidden = !matches(part);
      const pinned = parts.some(part => !part.badge.hidden);
      if (pinned !== row.pinned) {
        row.pinned = pinned;
        reorder = true;
      }
    }
    if (reorder) {
      const ordered = [...original].sort((a, b) => b.pinned - a.pinned);
      list.append(...ordered.map(row => row.el));
    }
    byId("total").textContent = found + (found === 1 ? " problem" : " problems");
    byId("empty").hidden = found > 0;
    const params = new URLSearchParams();
    for (const [key, el] of Object.entries(fields)) if (el.value) params.set(key, el.value);
    byId("clear").hidden = !params.size;
    if (save && /^https?:$/.test(location.protocol)) {
      history.replaceState(null, "", location.pathname + (params.size ? "?" + params : ""));
    }
  }
  form.hidden = false;
  form.addEventListener("input", () => update());
  form.addEventListener("submit", e => e.preventDefault());
  form.addEventListener("reset", () => requestAnimationFrame(() => { update(); query.focus(); }));
  window.addEventListener("pageshow", restore);
  restore();
})();
