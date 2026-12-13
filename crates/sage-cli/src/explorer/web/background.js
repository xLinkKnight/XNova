/* The background: red blood cells drifting, turning and tilting at four
   depths (far ones small and soft, near ones large and out of focus).
   Pre-rendered sprites on one canvas; paused while the tab is hidden, still
   for people who ask their system for reduced motion. */

const background = (() => {
  const cv = $("bg"), ctx = cv.getContext("2d");
  let W = 0, H = 0, DPR = 1, cells = [], sprites = [], backdrop = null, last = 0, running = true, started = false, mx = 0, my = 0, tmx = 0, tmy = 0;
  const reduce = matchMedia("(prefers-reduced-motion: reduce)").matches;
  const rnd = Math.random;
  const layers = [
    { scale: 0.62, blur: 6, alpha: 0.38, speed: 0.4, share: 0.30, par: 3 },
    { scale: 0.8, blur: 1.6, alpha: 0.72, speed: 0.65, share: 0.30, par: 7 },
    { scale: 1.12, blur: 0, alpha: 0.96, speed: 1.0, share: 0.26, par: 14 },
    { scale: 2.5, blur: 13, alpha: 0.55, speed: 1.45, share: 0.14, par: 28 },
  ];
  const BASE_R = 36;
  const theme = () => document.body.dataset.theme || "dark";
  function sprite(R, blur, th) {
    const pad = Math.ceil(blur * 2.5 + R * 0.45 + 3), size = Math.ceil(2 * (R + pad)), c = document.createElement("canvas");
    c.width = c.height = size;
    const g = c.getContext("2d"), x = size / 2;
    if (blur > 0) g.filter = `blur(${blur}px)`;
    const glow = g.createRadialGradient(x, x, R * 0.7, x, x, R * 1.42);
    glow.addColorStop(0, th === "dark" ? "rgba(255, 40, 60, 0.20)" : "rgba(203, 69, 55, 0.06)"); glow.addColorStop(1, "rgba(255, 40, 60, 0)");
    g.fillStyle = glow; g.beginPath(); g.arc(x, x, R * 1.42, 0, Math.PI * 2); g.fill();
    const body = g.createRadialGradient(x, x, 0, x, x, R);
    if (th === "dark") {
      body.addColorStop(0.00, "rgba(60, 0, 8, 0.80)"); body.addColorStop(0.32, "rgba(96, 3, 14, 0.88)");
      body.addColorStop(0.62, "rgba(176, 14, 30, 0.95)"); body.addColorStop(0.83, "rgba(240, 52, 64, 1)");
      body.addColorStop(0.95, "rgba(255, 112, 112, 0.62)"); body.addColorStop(1.00, "rgba(255, 120, 120, 0)");
    } else {
      body.addColorStop(0.00, "rgba(205, 60, 70, 0.10)"); body.addColorStop(0.40, "rgba(205, 60, 70, 0.14)");
      body.addColorStop(0.80, "rgba(203, 69, 55, 0.30)"); body.addColorStop(0.94, "rgba(203, 69, 55, 0.20)"); body.addColorStop(1, "rgba(203, 69, 55, 0)");
    }
    g.fillStyle = body; g.beginPath(); g.arc(x, x, R, 0, Math.PI * 2); g.fill();
    // a soft highlight on the rim and the darker dimple
    g.globalCompositeOperation = "source-atop";
    const hl = g.createRadialGradient(x - R * 0.42, x - R * 0.48, R * 0.05, x - R * 0.42, x - R * 0.48, R * 0.85);
    hl.addColorStop(0, th === "dark" ? "rgba(255, 210, 210, 0.42)" : "rgba(255, 255, 255, 0.55)"); hl.addColorStop(1, "rgba(255, 210, 210, 0)");
    g.fillStyle = hl; g.fillRect(0, 0, size, size);
    const dim = g.createRadialGradient(x + R * 0.08, x + R * 0.1, 0, x + R * 0.08, x + R * 0.1, R * 0.5);
    dim.addColorStop(0, th === "dark" ? "rgba(20, 0, 4, 0.55)" : "rgba(120, 20, 30, 0.10)"); dim.addColorStop(1, "rgba(20, 0, 4, 0)");
    g.fillStyle = dim; g.fillRect(0, 0, size, size);
    return { c, size, R };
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
    sprites = layers.map(L => sprite(BASE_R * L.scale * 1.2 * DPR, L.blur * DPR, theme()));
    const total = Math.round(Math.min(110, Math.max(34, W * H / 15000)));
    if (cells.length === 0) for (let li = 0; li < layers.length; li++) for (let k = 0; k < Math.round(total * layers[li].share); k++) cells.push(spawn(li));
    draw(0);
  }
  function draw(dt) {
    ctx.setTransform(1, 0, 0, 1, 0, 0); ctx.drawImage(backdrop, 0, 0);
    mx += (tmx - mx) * Math.min(1, dt * 2); my += (tmy - my) * Math.min(1, dt * 2);
    for (let li = 0; li < layers.length; li++) {
      const L = layers[li], Sp = sprites[li];
      ctx.globalAlpha = L.alpha;
      for (const c of cells) {
        if (c.li !== li) continue;
        c.x += c.vx * dt; c.y += c.vy * dt; c.a += c.va * dt; c.tilt += c.vt * dt; c.wob += dt * 0.6;
        // each cell's direction wanders slowly
        const turn = Math.sin(c.wob) * 0.08 * dt, vx = c.vx * Math.cos(turn) - c.vy * Math.sin(turn);
        c.vy = c.vx * Math.sin(turn) + c.vy * Math.cos(turn); c.vx = vx;
        const mm = c.R * 2.5;
        if (c.x < -mm) c.x = W + mm; if (c.x > W + mm) c.x = -mm; if (c.y < -mm) c.y = H + mm; if (c.y > H + mm) c.y = -mm;
        // tilting in 3D: the disc seen at an angle
        const squash = 0.3 + 0.7 * Math.abs(Math.cos(c.tilt)), size = Sp.size * (c.R / (Sp.R / DPR)) / DPR;
        ctx.setTransform(DPR, 0, 0, DPR, (c.x + mx * L.par) * DPR, (c.y + my * L.par) * DPR);
        ctx.rotate(c.a); ctx.scale(1, squash);
        ctx.drawImage(Sp.c, -size / 2, -size / 2, size, size);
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
    retheme() { backdrop = makeBackdrop(theme()); sprites = layers.map(L => sprite(BASE_R * L.scale * 1.2 * DPR, L.blur * DPR, theme())); draw(0); },
  };
})();
