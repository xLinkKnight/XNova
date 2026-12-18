/* The background: red blood cells drifting, turning and tumbling at four
   depths (far ones small and soft, near ones large and out of focus). Each
   cell is a biconcave disc in 3D (Evans & Fung's red-cell shape: 2.6 µm at
   the rim, 0.8 µm at its centre, 7.8 µm across), ray-cast once at 24 tilts
   and lit from the viewer's side, so that it looks the same whichever way it
   has turned: glowing where the line of sight crosses more of it, a sheen
   where its rim faces the viewer, a bright edge where it turns away. Edge-on
   it is a thick rounded rod; tilted, its near rim hides part of the dimple.
   Sprites on one canvas; paused while the tab is hidden, still for people
   who ask their system for reduced motion. */

const background = (() => {
  const cv = $("bg"), ctx = cv.getContext("2d");
  let W = 0, H = 0, DPR = 1, cells = [], sprites = [], glows = [], bases = null, baseTheme = "", backdrop = null, last = 0, running = true, started = false, mx = 0, my = 0, tmx = 0, tmy = 0;
  const reduce = matchMedia("(prefers-reduced-motion: reduce)").matches;
  const rnd = Math.random;
  // res: the sprites' resolution (the near, blurred layer at half, drawn twice as large)
  const layers = [
    { scale: 0.62, blur: 6, alpha: 0.38, speed: 0.4, share: 0.30, par: 3, res: 1 },
    { scale: 0.8, blur: 1.6, alpha: 0.72, speed: 0.65, share: 0.30, par: 7, res: 1 },
    { scale: 1.12, blur: 0, alpha: 0.96, speed: 1.0, share: 0.26, par: 14, res: 1 },
    { scale: 2.5, blur: 13, alpha: 0.55, speed: 1.45, share: 0.14, par: 28, res: 0.5 },
  ];
  const BASE_R = 36, TILTS = 24, RAY_R = 96;
  const theme = () => document.body.dataset.theme || "dark";

  /* the cell's half-thickness at distance r from its axis, its radius 1
     (Evans & Fung 1972: R 3.91 µm; C0 0.81, C2 7.83, C4 -4.39 µm), and its slope */
  const K = 0.5 / 3.91, K2 = K * K, C0 = 0.81, C2 = 7.83, C4 = -4.39;
  const half = r => { const q = r * r; return q >= 1 ? 0 : K * Math.sqrt(1 - q) * (C0 + C2 * q + C4 * q * q); };
  const slope = r => { const q = Math.min(r * r, 0.99998), s = Math.sqrt(1 - q); return K * (-r / s * (C0 + C2 * q + C4 * q * q) + s * (2 * C2 * r + 4 * C4 * q * r)); };
  let HMAX = 0;
  for (let i = 0; i <= 400; i++) HMAX = Math.max(HMAX, half(i / 400));
  // how far the tilted cell reaches from its centre, up the screen: 1 face-on, HMAX edge-on
  const reach = th => { const c = Math.cos(th), s = Math.sin(th); let m = 0; for (let i = 0; i <= 96; i++) { const r = i / 96; m = Math.max(m, r * c + half(r) * s); } return m; };
  const REACH = Array.from({ length: 91 }, (_, d) => reach(d * Math.PI / 180));
  const reachAt = th => { const d = Math.min(90, Math.max(0, th * 180 / Math.PI)), i = Math.min(89, Math.floor(d)); return REACH[i] + (REACH[i + 1] - REACH[i]) * (d - i); };
  const TILT = Array.from({ length: TILTS }, (_, k) => k / (TILTS - 1) * Math.PI / 2);
  const TILT_REACH = TILT.map(reach);

  /* one line of sight through the cell tilted by (cos c, sin s) about the
     screen's x axis, at (u, v) (radius 1): does it hit, how squarely does
     the surface it meets face the viewer, and how much cell does it cross */
  const STEP = 0.03;
  function cast(u, v, c, s, out) {
    const uu = u * u;
    if (uu >= 1) return false;
    const sy = Math.sqrt(1 - uu);
    let w0 = -Infinity, w1 = Infinity;
    // within the cylinder around the cell, and the slab it fills
    if (s > 1e-6) { const a = (-sy - v * c) / s, b = (sy - v * c) / s; w0 = Math.max(w0, Math.min(a, b)); w1 = Math.min(w1, Math.max(a, b)); }
    else if (Math.abs(v * c) > sy) return false;
    if (c > 1e-6) { const a = (v * s - HMAX) / c, b = (v * s + HMAX) / c; w0 = Math.max(w0, Math.min(a, b)); w1 = Math.min(w1, Math.max(a, b)); }
    else if (Math.abs(v * s) > HMAX) return false;
    if (!(w1 > w0)) return false;
    // inside: Z² within the half-thickness squared (no square root: this runs millions of times)
    const vc = v * c, vs = v * s;
    const inside = w => { const Y = vc + w * s, Z = w * c - vs, q = uu + Y * Y; if (q >= 1) return false; const P = C0 + q * (C2 + C4 * q); return Z * Z <= K2 * (1 - q) * P * P; };
    const n = Math.min(200, Math.max(10, Math.ceil((w1 - w0) / STEP))), dw = (w1 - w0) / n;
    // every step to the surface, then every other one for how much cell the line crosses
    let hit = NaN, tau = 0, i = 0;
    while (i <= n) {
      const w = w1 - i * dw;
      if (hit === hit) { if (inside(w)) tau += 2 * dw; i += 2; continue; }
      if (inside(w)) {
        // the surface, between the last point outside and this one
        let lo = w, hi = Math.min(w1, w + dw);
        for (let b = 0; b < 7; b++) { const m = (lo + hi) / 2; if (inside(m)) lo = m; else hi = m; }
        hit = lo; tau += dw;
      }
      i++;
    }
    if (hit !== hit) return false;
    const Y = v * c + hit * s, Z = -v * s + hit * c, r = Math.sqrt(uu + Y * Y);
    let nx = 0, ny = 0, nz = Z >= 0 ? 1 : -1;
    if (r > 1e-6) { const d = slope(Math.min(r, 0.99999)); nx = -d * u / r; ny = -d * Y / r; }
    const len = Math.hypot(nx, ny, nz);
    out.face = Math.max(0, Math.min(1, (ny * s + nz * c) / len));
    out.tau = tau;
    return true;
  }
  /* a point's colour and opacity: the cell glows where the line of sight
     crosses more of it, is shaded as its surface turns away, with a sheen
     where its rim faces the viewer and a bright edge on its outline */
  function shade(face, tau, th, out) {
    const e = 1 - Math.exp(-2.4 * tau), edge = Math.pow(1 - face, 3), sheen = Math.pow(face, 24) * e * e;
    if (th === "dark") {
      const d = 0.45 + 0.55 * face;
      out[0] = (66 + 186 * e) * d + 220 * edge + 150 * sheen;
      out[1] = (2 + 40 * e) * d + 90 * edge + 120 * sheen;
      out[2] = (12 + 48 * e) * d + 96 * edge + 120 * sheen;
      out[3] = 0.8 + 0.2 * e;
    } else {
      const w = 0.6 * sheen;
      out[0] = 203 + (255 - 203) * w; out[1] = 69 + (255 - 69) * w; out[2] = 55 + (255 - 55) * w;
      out[3] = Math.min(1, 0.08 + 0.3 * e + 0.22 * edge + 0.25 * sheen);
    }
  }
  /* the cell at each tilt, RAY_R pixels in radius: each pixel's coverage,
     facing and thickness (0-255), once; edge pixels from four rays */
  const TAU_MAX = 2.2;
  let shapes = null;
  function makeShapes() {
    const N = 2 * (RAY_R + 2), mid = N / 2, q = { face: 0, tau: 0 };
    return TILT.map(t => {
      const c = Math.cos(t), s = Math.sin(t), cover = new Uint8Array(N * N), face = new Uint8Array(N * N), tau = new Uint8Array(N * N);
      const put = (i, j, cv, f, ta) => { for (const x of [i, N - 1 - i]) { const o = j * N + x; cover[o] = cv; face[o] = f; tau[o] = ta; } };
      const tq = x => Math.min(255, Math.round(x / TAU_MAX * 255));
      // one ray per pixel (the image is symmetric left to right)
      for (let j = 0; j < N; j++) for (let i = 0; i < mid; i++) {
        if (cast((i + 0.5 - mid) / RAY_R, (j + 0.5 - mid) / RAY_R, c, s, q)) put(i, j, 255, Math.round(q.face * 255), tq(q.tau));
      }
      // the outline anti-aliased: four rays in each pixel with a neighbour of the other kind
      const hit = (i, j) => cover[j * N + i] > 0;
      const edges = [];
      for (let j = 1; j < N - 1; j++) for (let i = 1; i < mid; i++) {
        const h = hit(i, j);
        if (h !== hit(i - 1, j) || h !== hit(i + 1, j) || h !== hit(i, j - 1) || h !== hit(i, j + 1)) edges.push(i, j);
      }
      for (let e = 0; e < edges.length; e += 2) {
        const i = edges[e], j = edges[e + 1];
        let n = 0, f = 0, ta = 0;
        for (const [di, dj] of [[-0.25, -0.25], [0.25, -0.25], [-0.25, 0.25], [0.25, 0.25]]) {
          if (!cast((i + 0.5 + di - mid) / RAY_R, (j + 0.5 + dj - mid) / RAY_R, c, s, q)) continue;
          n++; f += q.face; ta += q.tau;
        }
        put(i, j, Math.round(n / 4 * 255), n ? Math.round(f / n * 255) : 0, n ? tq(ta / n) : 0);
      }
      return { N, cover, face, tau };
    });
  }
  /* the shapes in a theme's colours */
  function makeBases(th) {
    if (!shapes) {
      const t0 = performance.now();
      shapes = makeShapes();
      try { performance.measure("xnova background cells", { start: t0, end: performance.now() }); } catch (e) { }
    }
    const col = [0, 0, 0, 0];
    return shapes.map(({ N, cover, face, tau }) => {
      const canvas = document.createElement("canvas");
      canvas.width = canvas.height = N;
      const g = canvas.getContext("2d"), img = g.createImageData(N, N), px = img.data;
      for (let o = 0; o < N * N; o++) {
        if (!cover[o]) continue;
        shade(face[o] / 255, tau[o] / 255 * TAU_MAX, th, col);
        px[4 * o] = col[0]; px[4 * o + 1] = col[1]; px[4 * o + 2] = col[2]; px[4 * o + 3] = col[3] * cover[o];
      }
      g.putImageData(img, 0, 0);
      return canvas;
    });
  }
  /* a layer's cells at every tilt: scaled to its size, blurred for its depth */
  function layerSprites(L) {
    const R = BASE_R * L.scale * 1.2 * DPR * L.res, blur = L.blur * DPR * L.res, pad = Math.ceil(blur * 2.5 + 3), size = Math.ceil(2 * (R + pad));
    return bases.map(b => {
      const c = document.createElement("canvas");
      c.width = c.height = size;
      const g = c.getContext("2d");
      if (blur > 0) g.filter = `blur(${blur}px)`;
      const d = b.width * R / RAY_R;
      g.drawImage(b, (size - d) / 2, (size - d) / 2, d, d);
      return { c, size, R };
    });
  }
  /* the soft glow around a cell (the dark theme's), squeezed with its tilt when drawn */
  function glowSprite(L, th) {
    const R = BASE_R * L.scale * 1.2 * DPR * L.res, blur = L.blur * DPR * L.res, size = Math.ceil(2 * (R * 1.42 + blur * 2.5 + 3)), c = document.createElement("canvas");
    c.width = c.height = size;
    const g = c.getContext("2d"), x = size / 2;
    if (blur > 0) g.filter = `blur(${blur}px)`;
    const glow = g.createRadialGradient(x, x, R * 0.7, x, x, R * 1.42);
    glow.addColorStop(0, th === "dark" ? "rgba(255, 40, 60, 0.20)" : "rgba(203, 69, 55, 0.05)"); glow.addColorStop(1, "rgba(255, 40, 60, 0)");
    g.fillStyle = glow; g.beginPath(); g.arc(x, x, R * 1.42, 0, Math.PI * 2); g.fill();
    return { c, size, R };
  }
  function makeSprites(th) {
    if (!bases || baseTheme !== th) { bases = makeBases(th); baseTheme = th; }
    sprites = layers.map(layerSprites);
    glows = layers.map(L => glowSprite(L, th));
  }
  function makeBackdrop(th) {
    const c = document.createElement("canvas"); c.width = Math.max(1, W * DPR); c.height = Math.max(1, H * DPR);
    const g = c.getContext("2d"), cx = c.width * 0.62, cy = c.height * 0.38, r = Math.hypot(c.width, c.height) * 0.75;
    const grad = g.createRadialGradient(cx, cy, 0, cx, cy, r);
    if (th === "dark") { grad.addColorStop(0, "#4a0812"); grad.addColorStop(0.4, "#22050a"); grad.addColorStop(1, "#050103"); }
    else { grad.addColorStop(0, "#fbf4f4"); grad.addColorStop(0.6, "#f4ecec"); grad.addColorStop(1, "#ece2e3"); }
    g.fillStyle = grad; g.fillRect(0, 0, c.width, c.height);
    return c;
  }
  function spawn(li) {
    const L = layers[li], dir = rnd() * Math.PI * 2, sp = (5 + rnd() * 13) * L.speed;
    return { li, R: (0.7 + rnd() * 0.45) * BASE_R * L.scale, x: rnd() * W, y: rnd() * H, vx: Math.cos(dir) * sp, vy: Math.sin(dir) * sp,
      a: rnd() * Math.PI * 2, va: (rnd() - 0.5) * 0.32, tilt: rnd() * Math.PI * 2, vt: (0.06 + rnd() * 0.18) * (rnd() < 0.5 ? -1 : 1), wob: rnd() * Math.PI * 2 };
  }
  function resize() {
    DPR = Math.min(devicePixelRatio || 1, 1.75); W = innerWidth; H = innerHeight;
    cv.width = W * DPR; cv.height = H * DPR;
    backdrop = makeBackdrop(theme());
    makeSprites(theme());
    const total = Math.round(Math.min(110, Math.max(34, W * H / 15000)));
    if (cells.length === 0) for (let li = 0; li < layers.length; li++) for (let k = 0; k < Math.round(total * layers[li].share); k++) cells.push(spawn(li));
    draw(0);
  }
  function draw(dt) {
    ctx.setTransform(1, 0, 0, 1, 0, 0); ctx.drawImage(backdrop, 0, 0);
    mx += (tmx - mx) * Math.min(1, dt * 2); my += (tmy - my) * Math.min(1, dt * 2);
    const dark = theme() === "dark";
    for (let li = 0; li < layers.length; li++) {
      const L = layers[li], Sp = sprites[li], G = glows[li];
      ctx.globalAlpha = L.alpha;
      for (const c of cells) {
        if (c.li !== li) continue;
        c.x += c.vx * dt; c.y += c.vy * dt; c.a += c.va * dt; c.tilt += c.vt * dt; c.wob += dt * 0.6;
        // each cell's direction wanders slowly
        const turn = Math.sin(c.wob) * 0.08 * dt, vx = c.vx * Math.cos(turn) - c.vy * Math.sin(turn);
        c.vy = c.vx * Math.sin(turn) + c.vy * Math.cos(turn); c.vx = vx;
        const mm = c.R * 2.5;
        if (c.x < -mm) c.x = W + mm; if (c.x > W + mm) c.x = -mm; if (c.y < -mm) c.y = H + mm; if (c.y > H + mm) c.y = -mm;
        // its tilt: the nearest of the rendered ones, stretched to the true reach (a tilt past
        // 90 degrees is the cell seen from its other side: the same image, mirrored)
        let t = c.tilt % Math.PI; if (t < 0) t += Math.PI;
        const mirror = t > Math.PI / 2, th = mirror ? Math.PI - t : t;
        const k = Math.min(TILTS - 1, Math.round(th / (Math.PI / 2) * (TILTS - 1))), reachNow = reachAt(th);
        ctx.setTransform(DPR, 0, 0, DPR, (c.x + mx * L.par) * DPR, (c.y + my * L.par) * DPR);
        ctx.rotate(c.a);
        if (dark) {
          const gs = G.size * (c.R / (G.R / DPR)) / DPR;
          ctx.save(); ctx.scale(1, Math.max(0.42, reachNow)); ctx.drawImage(G.c, -gs / 2, -gs / 2, gs, gs); ctx.restore();
        }
        ctx.scale(1, (mirror ? -1 : 1) * reachNow / TILT_REACH[k]);
        const S = Sp[k], size = S.size * (c.R / (S.R / DPR)) / DPR;
        ctx.drawImage(S.c, -size / 2, -size / 2, size, size);
      }
    }
    ctx.globalAlpha = 1;
  }
  function loop(ts) {
    const dt = last ? Math.min(0.05, (ts - last) / 1000) : 0; last = ts;
    if (running && !document.hidden) draw(dt);
    requestAnimationFrame(loop);
  }
  return {
    start(on) {
      running = on && !reduce;
      if (started) return;
      started = true;
      addEventListener("resize", debounce(resize, 120));
      addEventListener("pointermove", ev => { tmx = (ev.clientX / innerWidth - 0.5) * -1; tmy = (ev.clientY / innerHeight - 0.5) * -1; });
      document.addEventListener("visibilitychange", () => { last = 0; });
      resize();
      requestAnimationFrame(loop);
    },
    toggle() { running = !running; last = 0; return running; },
    running: () => running,
    retheme() { backdrop = makeBackdrop(theme()); makeSprites(theme()); draw(0); },
  };
})();
