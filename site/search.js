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
  const rows = [...document.querySelectorAll(".list li")].map(el => {
    const refs = JSON.parse(el.dataset.refs || "[]").map(([name, id]) => {
      const platform = norm(name);
      platforms.add(platform);
      return [platform, numberKey(norm(id))];
    });
    const index = norm([el.textContent, el.dataset.search, ...refs.map(ref => ref.join(" "))].join(" "));
    return { el, refs, index, merged: index.replaceAll(" ", "") };
  });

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
    let found = 0;
    for (const {el, refs, index, merged} of rows) {
      const d = el.dataset;
      const hit = matchesRef ? refs.some(matchesRef) :
        tokens.every(t => index.includes(t) || (t.length >= 5 && merged.includes(t)));
      el.hidden = !hit || (area.value && d.area !== area.value) ||
        (model.value && !d.model.split(" / ").includes(model.value)) ||
        (proof.value && d.lean !== "1");
      if (!el.hidden) found++;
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
