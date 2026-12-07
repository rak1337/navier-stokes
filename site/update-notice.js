// update-notice.js: shows a small "new version" bar when the deployed site changes.
// Reads /version.json (written at build time) on load, when the tab regains focus,
// and every 10 minutes. No dependencies, no cookies, nothing sent anywhere.
(() => {
  const URL_ = "/version.json";
  const EVERY = 10 * 60 * 1000;
  let current = null;
  let shown = false;

  const read = () =>
    fetch(URL_, { cache: "no-store" })
      .then((r) => (r.ok ? r.json() : null))
      .catch(() => null);

  const label = (v) => (v && v.version ? `v${v.version}` : "A new version");

  const show = (next) => {
    if (shown) return;
    shown = true;
    const bar = document.createElement("div");
    bar.setAttribute("role", "status");
    bar.style.cssText =
      "position:fixed;left:50%;bottom:16px;transform:translateX(-50%);z-index:2147483647;" +
      "display:flex;gap:12px;align-items:center;padding:10px 14px;border-radius:10px;" +
      "background:#111;color:#f5f5f5;border:1px solid #333;font:13px/1.3 system-ui,sans-serif;" +
      "box-shadow:0 6px 24px rgba(0,0,0,.35);max-width:calc(100vw - 32px)";
    const text = document.createElement("span");
    text.textContent = `${label(next)} is out.`;
    const reload = document.createElement("button");
    reload.type = "button";
    reload.textContent = "Reload";
    reload.style.cssText =
      "font:inherit;font-weight:600;padding:6px 10px;border-radius:7px;border:0;" +
      "background:#f5f5f5;color:#111;cursor:pointer";
    reload.onclick = () => location.reload();
    const close = document.createElement("button");
    close.type = "button";
    close.setAttribute("aria-label", "Dismiss");
    close.textContent = "×";
    close.style.cssText =
      "font:16px/1 system-ui;background:none;border:0;color:#aaa;cursor:pointer;padding:0 2px";
    close.onclick = () => bar.remove();
    bar.append(text, reload, close);
    document.body.appendChild(bar);
  };

  const check = async () => {
    const v = await read();
    if (!v || !v.build) return;
    if (current === null) current = v.build;
    else if (v.build !== current) show(v);
  };

  check();
  document.addEventListener("visibilitychange", () => {
    if (document.visibilityState === "visible") check();
  });
  setInterval(check, EVERY);
})();
