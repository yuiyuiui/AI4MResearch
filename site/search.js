(() => {
  const byId = id => document.getElementById(id);
  const form = byId("filters");
  const query = byId("query");
  const area = byId("area");
  const model = byId("model");
  const proof = byId("proof");
  const norm = s => s.toLowerCase().normalize("NFKD")
    .replace(/\p{M}/gu, "").replace(/\baim\s*#?\s*(\d+)/g, "aim $1")
    .replace(/(\d)\.(\d)/g, "$1point$2").replace(/[^\p{L}\p{N}]+/gu, " ").trim();
  const rows = [...document.querySelectorAll(".list li")].map(el => {
    const ref = el.querySelector(".category").textContent.match(/^AIM (\d+)/);
    const index = norm([el.textContent, el.dataset.search, ref ? "AIM " + Number(ref[1]) : ""].join(" "));
    return { el, ref, index, merged: index.replaceAll(" ", "") };
  });
  const fields = {q: query, area, model, proof};
  function restore() {
    const params = new URLSearchParams(location.search);
    for (const [key, el] of Object.entries(fields)) el.value = params.get(key) || "";
    update(false);
  }
  function update(save = true) {
    const q = norm(query.value);
    const number = q.match(/^(?:aim )?(\d{1,3})$/);
    const tokens = q.split(" ").filter(Boolean);
    let found = 0;
    for (const {el, ref, index, merged} of rows) {
      const d = el.dataset;
      const numberMatch = ref && number && Number(ref[1]) === Number(number[1]);
      const hit = number ? numberMatch :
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
