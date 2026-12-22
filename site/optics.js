// Doble: small ray tracer for the folded, hollow eyepiece. Units: millimetres. z grows from the eye outwards.
// Rays run backwards: eye, dome (passes), shell (reflects), dome (reflects), shell (refracts), film.
const N = 1.4935;
export const sag = (r2, s) => s[0] * r2 / (1 + Math.sqrt(Math.max(1e-6, 1 - (1 + s[1]) * s[0] * s[0] * r2))) + r2 * r2 * (s[2] + r2 * (s[3] + r2 * s[4]));
const slope = (r2, s) => (sag(r2 + 1e-3, s) - sag(Math.max(r2 - 1e-3, 0), s)) / (r2 > 1e-3 ? 2e-3 : 1e-3 + r2);
function hit(p, d, z0, s) {
  let t = (z0 - p[2]) / d[2], g = 0;
  for (let i = 0; i < 9; i++) { const x = p[0] + t * d[0], y = p[1] + t * d[1], r2 = x * x + y * y; g = slope(r2, s); t -= (p[2] + t * d[2] - z0 + sag(r2, s)) / (d[2] + 2 * g * (x * d[0] + y * d[1])); }
  const x = p[0] + t * d[0], y = p[1] + t * d[1], l = Math.hypot(2 * g * x, 2 * g * y, 1); return [[x, y, p[2] + t * d[2]], [2 * g * x / l, 2 * g * y / l, 1 / l]];
}
const dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2], mirror = (d, n) => { const k = 2 * dot(d, n); return [d[0] - k * n[0], d[1] - k * n[1], d[2] - k * n[2]]; };
function bend(d, n, m) { const c = dot(d, n), k = Math.sqrt(Math.max(0, 1 - m * m * (1 - c * c))) - m * Math.abs(c), s = Math.sign(c); return [m * d[0] + k * s * n[0], m * d[1] + k * s * n[1], m * d[2] + k * s * n[2]]; }
/** One ray up to just inside the shell: path, point and direction. */
export function trace(L, deg, px = 0, py = 0) {
  const a = deg * Math.PI / 180; let p = [px, py, 0], d = [Math.sin(a), 0, Math.cos(a)], n; const path = [p], zs = L.relief + L.gap;
  [p] = hit(p, d, L.relief, L.dome); path.push(p); [p, n] = hit(p, d, zs, L.shell); path.push(p); d = mirror(d, n);
  [p, n] = hit(p, d, L.relief, L.dome); path.push(p); d = mirror(d, n); [p, n] = hit(p, d, zs, L.shell); path.push(p); d = bend(d, n, 1 / N); return { path, p, d };
}
const PUPIL = []; for (let i = -2; i <= 2; i++) for (let j = -2; j <= 2; j++) if (i * i + j * j <= 4.5) PUPIL.push([i * .82, j * .82]);
const FIELD = [0, 8, 16, 24, 32, 40];
const rms = pts => { const n = pts.length, x = pts.reduce((s, p) => s + p[0], 0) / n, y = pts.reduce((s, p) => s + p[1], 0) / n; return Math.sqrt(pts.reduce((s, p) => s + (p[0] - x) ** 2 + (p[1] - y) ** 2, 0) / n); };
/** Blur in arc minutes for each viewing angle. First the air gap and the curve of the film re-tune themselves, so only the shape of the mirrors is judged. */
export function blur(L0, refit = true) {
  const evalua = (g, dc) => {
    const L = { ...L0, gap: L0.gap + g }, s = [L0.film[0] + dc, ...L0.film.slice(1)], z = L.relief + L.gap + L.thick, q = r => hit(r.p, r.d, z, s)[0];
    for (const r of [8, 16, 24]) { const t = L.thick + sag(r * r, L.shell) - sag(r * r, s); if (t < .3 || t > 4) return FIELD.map(() => 300); }   // the film has to fit inside a thin shell
    return FIELD.map(f => { const m = Math.abs(q(trace(L, f + .2))[0] - q(trace(L, f))[0]) / .2, b = rms(PUPIL.map(([x, y]) => q(trace(L, f, x, y)))) / m * 60; return Number.isFinite(b) ? Math.min(b, 400) : 400; });
  };
  let b = [0, 0], w = evalua(0, 0); const cost = v => v.reduce((s, x) => s + x * x, 0); let c = cost(w);
  if (refit) for (let h = [2, .02], k = 0; k < 40; k++) { let ok = false; for (const [u, v] of [[1, 0], [-1, 0], [0, 1], [0, -1], [1, 1], [-1, -1], [1, -1], [-1, 1]]) { const t = [Math.max(4 - L0.gap, Math.min(18 - L0.gap, b[0] + u * h[0])), Math.max(-.05, Math.min(.05, b[1] + v * h[1]))], e = evalua(...t), g = cost(e); if (g < c - 1e-9) { b = t; c = g; w = e; ok = true; } } if (!ok) h = [h[0] / 1.9, h[1] / 1.9]; if (h[0] < .01) break; }
  return { field: FIELD, blur: w, lens: { ...L0, gap: L0.gap + b[0], film: [L0.film[0] + b[1], ...L0.film.slice(1)] } };
}
/** Same lens with the dome and shell bent by a factor. 1 is the design, 0 is flat. */
export const bent = (L, dome, shell) => ({ ...L, dome: [L.dome[0] * dome, L.dome[1], ...L.dome.slice(2).map(v => v * dome)], shell: [L.shell[0] * shell, L.shell[1], ...L.shell.slice(2).map(v => v * shell)] });
