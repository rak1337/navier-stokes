// How hard the simulations may push this device. Lower tiers use a coarser lattice and fewer pixels;
// a tunnel that still can't keep up steps down a tier on its own, and the last tier just holds still.
const Q = (() => {
  const low = (navigator.hardwareConcurrency || 8) <= 4 || (navigator.deviceMemory || 8) <= 4;
  const coarse = matchMedia('(pointer: coarse)').matches;
  return { tier: low ? 2 : coarse ? 1 : 0, gpu: [{ cells: 230000, dpr: 1.5 }, { cells: 110000, dpr: 1.25 }, { cells: 55000, dpr: 1 }], cpu: [80000, 45000, 26000] };
})();
const fitLattice = (W, H, nx0, cells) => { let nx = nx0, ny = Math.round(nx * H / W); if (nx * ny > cells) { const k = Math.sqrt(cells / (nx * ny)); nx = Math.round(nx * k); ny = Math.round(ny * k); } return [Math.max(64, nx), Math.max(24, ny)]; };

// A wind tunnel on the GPU: D2Q9 lattice Boltzmann in WebGL2, shown as ink carried by the flow.
// Walls come from a mask (text) and/or a cylinder that follows the cursor. Returns false if the GPU can't do it.
function gpuTunnel(root, opt) {
  const cv = root.querySelector('canvas.flow'), lc = root.querySelector('canvas.letters');
  const gl = cv.getContext('webgl2', { antialias: false, alpha: false, premultipliedAlpha: false, preserveDrawingBuffer: false });
  if (!gl || !gl.getExtension('EXT_color_buffer_float')) return false;
  const css = (n) => getComputedStyle(document.documentElement).getPropertyValue(n).trim();
  const rgb = (n) => css(n).split(',').map((v) => +v / 255);
  const reduce = matchMedia('(prefers-reduced-motion: reduce)').matches;

  const VS = `#version 300 es
  in vec2 p; void main() { gl_Position = vec4(p, 0., 1.); }`;
  const LBM = `#version 300 es
  precision highp float; precision highp int; precision highp sampler2D;
  uniform sampler2D F0, F1, F2, M; uniform ivec2 N; uniform vec4 C; uniform vec2 CV; uniform float U, OM, WOB;
  layout(location = 0) out vec4 o0; layout(location = 1) out vec4 o1; layout(location = 2) out vec4 o2;
  const ivec2 E[9] = ivec2[9](ivec2(0,0), ivec2(1,0), ivec2(0,1), ivec2(-1,0), ivec2(0,-1), ivec2(1,1), ivec2(-1,1), ivec2(-1,-1), ivec2(1,-1));
  const float W[9] = float[9](4./9., 1./9., 1./9., 1./9., 1./9., 1./36., 1./36., 1./36., 1./36.);
  const int OP[9] = int[9](0, 3, 4, 1, 2, 7, 8, 5, 6);
  float get(ivec2 q, int k) { vec4 a = k < 4 ? texelFetch(F0, q, 0) : (k < 8 ? texelFetch(F1, q, 0) : texelFetch(F2, q, 0)); return a[k % 4]; }
  bool solid(ivec2 q) { return texelFetch(M, q, 0).r > .5 || (C.w > 0. && length(vec2(q) + .5 - C.xy) < C.z); }
  float feq(int k, float r, vec2 u) { float eu = dot(vec2(E[k]), u); return W[k] * r * (1. + 3. * eu + 4.5 * eu * eu - 1.5 * dot(u, u)); }
  void main() {
    ivec2 p = ivec2(gl_FragCoord.xy);
    float f[9];
    if (solid(p)) { for (int k = 0; k < 9; k++) f[k] = feq(k, 1., CV); o0 = vec4(f[0], f[1], f[2], f[3]); o1 = vec4(f[4], f[5], f[6], f[7]); o2 = vec4(f[8], 1., CV); return; }
    for (int k = 0; k < 9; k++) {
      ivec2 q = p - E[k]; q.y = (q.y + N.y) % N.y;
      if (q.x < 0) f[k] = feq(k, 1., vec2(U, WOB));
      else if (q.x >= N.x) f[k] = get(p, k);
      else if (solid(q)) f[k] = get(p, OP[k]) + 6. * W[k] * dot(vec2(E[k]), CV);
      else f[k] = get(q, k);
    }
    float r = 0.; vec2 u = vec2(0);
    for (int k = 0; k < 9; k++) { r += f[k]; u += f[k] * vec2(E[k]); }
    u /= r; float s = length(u); if (s > .3) u *= .3 / s;
    for (int k = 0; k < 9; k++) f[k] += OM * (feq(k, r, u) - f[k]);
    o0 = vec4(f[0], f[1], f[2], f[3]); o1 = vec4(f[4], f[5], f[6], f[7]); o2 = vec4(f[8], r, u);
  }`;
  // The ink is a smooth field: where each bit of fluid entered the tunnel, stored as an angle so it wraps.
  // Lines are drawn where that entry height crosses a whole stripe, so they stay crisp however long they travel.
  const DYE = `#version 300 es
  precision highp float; precision highp sampler2D;
  uniform sampler2D D, F2; uniform ivec2 N; uniform float DT;
  out vec4 o;
  vec2 vel(vec2 g) {
    g -= .5; ivec2 i = ivec2(floor(g)); vec2 t = fract(g);
    ivec2 a = clamp(i, ivec2(0), N - 1), b = clamp(i + ivec2(1, 0), ivec2(0), N - 1), c = clamp(i + ivec2(0, 1), ivec2(0), N - 1), d = clamp(i + 1, ivec2(0), N - 1);
    return mix(mix(texelFetch(F2, a, 0).zw, texelFetch(F2, b, 0).zw, t.x), mix(texelFetch(F2, c, 0).zw, texelFetch(F2, d, 0).zw, t.x), t.y);
  }
  void main() {
    vec2 g = gl_FragCoord.xy;
    vec2 d = texture(D, (g - vel(g) * DT) / vec2(N)).rg;
    if (g.x < 1.5) { float t = 6.2831853 * g.y / float(N.y); d = vec2(cos(t), sin(t)); }
    o = vec4(d, 0, 1);
  }`;
  const SHOW = `#version 300 es
  precision highp float; precision highp sampler2D;
  uniform sampler2D D, F2; uniform ivec2 N; uniform vec2 R; uniform vec4 C; uniform vec3 PAPER, INK, HOT; uniform float K, LW;
  out vec4 o;
  void main() {
    vec2 uv = gl_FragCoord.xy / R, g = uv * vec2(N);
    vec2 cs = texture(D, uv).rg; float m = max(length(cs), 1e-4);
    float phi = atan(cs.y, cs.x) / 6.2831853 * K;
    vec2 dx = dFdx(cs), dy = dFdy(cs);
    float fw = (abs(cs.x * dx.y - cs.y * dx.x) + abs(cs.x * dy.y - cs.y * dy.x)) / (m * m) / 6.2831853 * K;
    float dist = abs(fract(phi + .5) - .5);
    float line = 1. - smoothstep(LW, LW + fw * 1.3 + .01, dist);
    line *= smoothstep(.2, .7, m) * (1. - smoothstep(.2, .45, fw));
    ivec2 i = clamp(ivec2(g), ivec2(1), N - 2);
    float curl = (texelFetch(F2, i + ivec2(1, 0), 0).w - texelFetch(F2, i - ivec2(1, 0), 0).w) - (texelFetch(F2, i + ivec2(0, 1), 0).z - texelFetch(F2, i - ivec2(0, 1), 0).z);
    vec3 col = mix(INK, HOT, clamp(abs(curl) * 9., 0., .7));
    vec3 c = mix(PAPER, col, line * .34);
    if (C.w > 0.) { float px = float(N.x) / R.x, dd = length(g - C.xy) - C.z; c = mix(c, INK, 1. - smoothstep(-px, px, dd)); }
    o = vec4(c, 1);
  }`;
  const sh = (t, s) => { const x = gl.createShader(t); gl.shaderSource(x, s); gl.compileShader(x); if (!gl.getShaderParameter(x, gl.COMPILE_STATUS)) throw new Error(gl.getShaderInfoLog(x)); return x; };
  const prog = (fs) => { const p = gl.createProgram(); gl.attachShader(p, sh(gl.VERTEX_SHADER, VS)); gl.attachShader(p, sh(gl.FRAGMENT_SHADER, fs)); gl.bindAttribLocation(p, 0, 'p'); gl.linkProgram(p); if (!gl.getProgramParameter(p, gl.LINK_STATUS)) throw new Error(gl.getProgramInfoLog(p)); const u = {}; return { p, u: (n) => (u[n] ??= gl.getUniformLocation(p, n)) }; };
  let P;
  try { P = { lbm: prog(LBM), dye: prog(DYE), show: prog(SHOW) }; } catch (e) { console.warn(e); return false; }
  const vb = gl.createBuffer(); gl.bindBuffer(gl.ARRAY_BUFFER, vb); gl.bufferData(gl.ARRAY_BUFFER, new Float32Array([-1, -1, 3, -1, -1, 3]), gl.STATIC_DRAW);
  gl.enableVertexAttribArray(0); gl.vertexAttribPointer(0, 2, gl.FLOAT, false, 0, 0);

  const tex = (w, h, ifmt, fmt, type, data, filt) => {
    const t = gl.createTexture(); owned.push(t); gl.bindTexture(gl.TEXTURE_2D, t);
    gl.texImage2D(gl.TEXTURE_2D, 0, ifmt, w, h, 0, fmt, type, data);
    gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_MIN_FILTER, filt); gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_MAG_FILTER, filt);
    gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_WRAP_S, gl.CLAMP_TO_EDGE); gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_WRAP_T, gl.REPEAT);
    return t;
  };
  const fbo = (ts) => { const f = gl.createFramebuffer(); owned.push(f); gl.bindFramebuffer(gl.FRAMEBUFFER, f); ts.forEach((t, i) => gl.framebufferTexture2D(gl.FRAMEBUFFER, gl.COLOR_ATTACHMENT0 + i, gl.TEXTURE_2D, t, 0)); gl.drawBuffers(ts.map((_, i) => gl.COLOR_ATTACHMENT0 + i)); return f; };

  const U = .1, RE = opt.re || 150, sm = (a, b, x) => { const t = Math.max(0, Math.min(1, (x - a) / (b - a))); return t * t * (3 - 2 * t); };
  let W, H, NX, NY, DX, DY, sc, sc0, D, OM, A, B, dA, dB, mask, cyl = null, tgt = null, home = null, visible = true, wob = 0, shape = null, warm = 0, held = false, owned = [];

  function setup() {
    const T = Q.gpu[Q.tier], dpr = Math.min(devicePixelRatio || 1, T.dpr);
    owned.forEach((o) => (o instanceof WebGLTexture ? gl.deleteTexture(o) : gl.deleteFramebuffer(o))); owned = [];
    W = cv.clientWidth; H = cv.clientHeight; cv.width = Math.round(W * dpr); cv.height = Math.round(H * dpr);
    if (lc) { lc.width = Math.round(W * Math.min(devicePixelRatio || 1, 2)); lc.height = Math.round(H * Math.min(devicePixelRatio || 1, 2)); }
    const nx0 = Math.round(Math.max(260, Math.min(640, W / 2.4))); sc0 = W / nx0;
    [NX, NY] = fitLattice(W, H, nx0, T.cells); sc = W / NX;
    DX = NX; DY = NY;
    const narrow = W < 860;
    // Walls from text, if any (drawn y-down, uploaded y-up).
    const m = new Uint8Array(NX * NY);
    if (opt.make) {
      shape = opt.make(NX, NY, narrow);
      const c = document.createElement('canvas'); c.width = NX; c.height = NY; const x = c.getContext('2d'); x.fillStyle = '#fff'; shape(x);
      const a = x.getImageData(0, 0, NX, NY).data, s = new Uint8Array(NX * NY);
      for (let i = 0; i < NX * NY; i++) s[i] = a[4 * i + 3] > 120 ? 1 : 0;
      const seen = new Uint8Array(NX * NY), st = [];
      for (let y = 0; y < NY; y++) if (!s[y * NX]) { seen[y * NX] = 1; st.push(y * NX); }
      while (st.length) { const i = st.pop(), xx = i % NX, yy = (i / NX) | 0; for (const [dx, dy] of [[1, 0], [-1, 0], [0, 1], [0, -1]]) { const X = xx + dx, Y = (yy + dy + NY) % NY; if (X < 0 || X >= NX) continue; const j = Y * NX + X; if (!seen[j] && !s[j]) { seen[j] = 1; st.push(j); } } }
      for (let y = 0; y < NY; y++) for (let xx = 0; xx < NX; xx++) { const i = y * NX + xx; m[(NY - 1 - y) * NX + xx] = (s[i] || !seen[i]) ? 255 : 0; }
    }
    gl.pixelStorei(gl.UNPACK_ALIGNMENT, 1);
    mask = tex(NX, NY, gl.R8, gl.RED, gl.UNSIGNED_BYTE, m, gl.NEAREST);
    // Cylinder that follows the cursor.
    if (opt.cylinder) {
      const r = NY * (narrow ? .05 : .065);
      home = { x: NX * (narrow ? .28 : .2), y: NY * (narrow ? .26 : .3) };
      cyl = { x: home.x, y: home.y, r }; tgt = { ...home };
      D = 2 * r;
    } else D = opt.len * NX;
    OM = 1 / (3 * U * D / RE + .5);
    // Lattice state: start everywhere at the inlet speed.
    const init = (k0) => { const a = new Float32Array(NX * NY * 4); const w = [4/9, 1/9, 1/9, 1/9, 1/9, 1/36, 1/36, 1/36, 1/36], ex = [0, 1, 0, -1, 0, 1, -1, -1, 1];
      for (let i = 0; i < NX * NY; i++) for (let c = 0; c < 4; c++) { const k = k0 + c; if (k > 8) { a[4 * i + c] = c === 1 ? 1 : c === 2 ? U : 0; continue; } const eu = ex[k] * U; a[4 * i + c] = w[k] * (1 + 3 * eu + 4.5 * eu * eu - 1.5 * U * U); } return a; };
    const mk = () => { const t = [init(0), init(4), init(8)].map((d) => tex(NX, NY, gl.RGBA32F, gl.RGBA, gl.FLOAT, d, gl.NEAREST)); return { t, f: fbo(t) }; };
    A = mk(); B = mk();
    const ent = new Float32Array(DX * DY * 4);
    for (let y = 0; y < DY; y++) { const t = 2 * Math.PI * (y + .5) / DY; for (let x = 0; x < DX; x++) { ent[4 * (y * DX + x)] = Math.cos(t); ent[4 * (y * DX + x) + 1] = Math.sin(t); } }
    const mkd = () => { const t = tex(DX, DY, gl.RGBA16F, gl.RGBA, gl.FLOAT, ent, gl.LINEAR); return { t, f: fbo([t]) }; };
    dA = mkd(); dB = mkd();
    const re = root.querySelector('[data-re]'); if (re) re.textContent = RE;
    drawLetters();
    // Spin-up happens a slice per frame in the loop (it used to be ~900 passes in one go, which froze weak GPUs).
    warm = Math.round(600 * NX / 640) + 300; held = false; if (!cv.style.opacity) cv.style.opacity = 0;
  }

  function drawLetters() {
    if (!lc || !shape) return; const x = lc.getContext('2d'), k = lc.width / NX;
    x.setTransform(k, 0, 0, k, 0, 0); x.clearRect(0, 0, NX, NY); x.fillStyle = css('--ink'); shape(x);
  }

  const bindF = (pr, S) => { S.t.forEach((t, i) => { gl.activeTexture(gl.TEXTURE0 + i); gl.bindTexture(gl.TEXTURE_2D, t); }); gl.uniform1i(pr.u('F0'), 0); gl.uniform1i(pr.u('F1'), 1); gl.uniform1i(pr.u('F2'), 2); gl.activeTexture(gl.TEXTURE3); gl.bindTexture(gl.TEXTURE_2D, mask); gl.uniform1i(pr.u('M'), 3); };
  const cylU = (pr) => gl.uniform4f(pr.u('C'), cyl ? cyl.x : 0, cyl ? NY - cyl.y : 0, cyl ? cyl.r : 0, cyl ? 1 : 0);

  function step() {
    let cvx = 0, cvy = 0;
    if (cyl) { // move toward the cursor, no faster than the wall rule stays accurate
      const dx = tgt.x - cyl.x, dy = tgt.y - cyl.y, d = Math.hypot(dx, dy), v = Math.min(d * .012, .05);
      if (d > 1e-3) { cvx = dx / d * v; cvy = dy / d * v; cyl.x += cvx; cyl.y += cvy; }
    }
    wob += .011;
    const pr = P.lbm; gl.useProgram(pr.p); gl.bindFramebuffer(gl.FRAMEBUFFER, B.f); gl.viewport(0, 0, NX, NY);
    bindF(pr, A); gl.uniform2i(pr.u('N'), NX, NY); cylU(pr); gl.uniform2f(pr.u('CV'), cvx, -cvy);
    gl.uniform1f(pr.u('U'), U); gl.uniform1f(pr.u('OM'), OM); gl.uniform1f(pr.u('WOB'), .004 * Math.sin(wob));
    gl.drawArrays(gl.TRIANGLES, 0, 3); [A, B] = [B, A];
  }
  function advect(dt) {
    const pr = P.dye; gl.useProgram(pr.p); gl.bindFramebuffer(gl.FRAMEBUFFER, dB.f); gl.viewport(0, 0, DX, DY);
    gl.activeTexture(gl.TEXTURE0); gl.bindTexture(gl.TEXTURE_2D, dA.t); gl.uniform1i(pr.u('D'), 0);
    gl.activeTexture(gl.TEXTURE1); gl.bindTexture(gl.TEXTURE_2D, A.t[2]); gl.uniform1i(pr.u('F2'), 1);
    gl.uniform2i(pr.u('N'), NX, NY); gl.uniform1f(pr.u('DT'), dt);
    gl.drawArrays(gl.TRIANGLES, 0, 3); [dA, dB] = [dB, dA];
  }
  let PAPER, INK, HOT;
  const paint = () => { PAPER = rgb('--paper-rgb'); INK = rgb('--flow'); HOT = rgb('--hot'); drawLetters(); if (held) show(); }; // a held tunnel has no next frame to pick the colours up
  addEventListener('themechange', paint);
  function show() {
    const pr = P.show; gl.useProgram(pr.p); gl.bindFramebuffer(gl.FRAMEBUFFER, null); gl.viewport(0, 0, cv.width, cv.height);
    gl.activeTexture(gl.TEXTURE0); gl.bindTexture(gl.TEXTURE_2D, dA.t); gl.uniform1i(pr.u('D'), 0);
    gl.activeTexture(gl.TEXTURE1); gl.bindTexture(gl.TEXTURE_2D, A.t[2]); gl.uniform1i(pr.u('F2'), 1);
    gl.uniform2i(pr.u('N'), NX, NY); gl.uniform2f(pr.u('R'), cv.width, cv.height); cylU(pr);
    gl.uniform1f(pr.u('K'), Math.round(H / sc0 / (opt.gap || 6))); gl.uniform1f(pr.u('LW'), .032);
    gl.uniform3fv(pr.u('PAPER'), PAPER); gl.uniform3fv(pr.u('INK'), INK); gl.uniform3fv(pr.u('HOT'), HOT);
    gl.drawArrays(gl.TRIANGLES, 0, 3);
  }

  if (opt.cylinder) {
    const aim = (e) => { const b = cv.getBoundingClientRect(); tgt.x = Math.max(cyl.r * 3, Math.min(NX * .8, (e.clientX - b.left) / sc)); tgt.y = Math.max(cyl.r * 1.5, Math.min(NY - cyl.r * 1.5, (e.clientY - b.top) / sc)); };
    root.addEventListener('pointermove', aim); root.addEventListener('pointerdown', aim);
    root.addEventListener('pointerleave', () => Object.assign(tgt, home));
  }
  new IntersectionObserver((es) => { visible = es[0].isIntersecting; }).observe(root);
  paint(); setup();
  let rz; addEventListener('resize', () => { clearTimeout(rz); rz = setTimeout(() => { if (Math.abs(cv.clientWidth - W) > 40 || Math.abs(cv.clientHeight - H) > 120) setup(); }, 250); });
  const fpsEl = root.querySelector('[data-fps]'); let fr = 0, ft = performance.now(), last = 0, due = 0, slow = 0, seen = 0;
  const loop = (now) => {
    requestAnimationFrame(loop);
    if (!visible || document.hidden || held) { last = 0; return; }
    if (warm > 0) { // a slice of spin-up per frame; the fade-in hides the start
      const n = Math.min(warm, [36, 24, 14][Q.tier]); for (let s = 0; s < n; s++) { step(); if (warm - s <= 300 && (warm - s) % 5 === 0) advect(5); }
      warm -= n; if (warm === 0) { show(); cv.style.transition = 'opacity .9s'; cv.style.opacity = 1; if (reduce) held = true; } return;
    }
    const dt = last ? Math.min(now - last, 50) : 16.7; last = now;
    // Same on-screen speed whatever the refresh rate or lattice size: 4 steps per 60 Hz frame at the original scale.
    due += 4 * (dt / 16.7) * (sc0 / sc); let n = Math.min(Math.floor(due), 8); due -= n;
    for (let s = 0; s < n; s++) step(); if (n) advect(n);
    show();
    // Can't keep up? Step down a tier (coarser lattice, fewer pixels); at the last tier, hold the current frame.
    seen++; if (dt > 26) slow++;
    if (seen >= 45) { if (slow > 30) { if (Q.tier < 2) { Q.tier++; setup(); } else held = true; } seen = slow = 0; }
    fr++; if (now - ft > 1000) { if (fpsEl) fpsEl.textContent = Math.round(fr * 1000 / (now - ft)); fr = 0; ft = now; }
  };
  requestAnimationFrame(loop);
  return true;
}
