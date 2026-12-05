// Goddard rockets launched side by side.
// data = { r0, m0, mf, rockets: [{ label, t: [], r: [], v: [], m: [], u: [] }, …] }
// The rockets share one clock: each stops at its own final time.
function scene(data) {
  const W = 760, H = 440;
  const R = data.rockets;
  const n = R.length;
  const tMax = Math.max(...R.map((k) => k.t[k.t.length - 1]));
  const rMax = Math.max(...R.map((k) => Math.max(...k.r)));
  const vMax = Math.max(...R.map((k) => Math.max(...k.v.map(Math.abs))));
  const top = 60, bottom = 90, base = H - bottom;
  const zone = W / n;
  const scaleR = (base - top) / (rMax - data.r0);

  function at(t, ts, ys) {
    if (t <= ts[0]) return ys[0];
    let i = 0;
    while (i < ts.length - 1 && ts[i + 1] < t) i++;
    if (i >= ts.length - 1) return ys[ys.length - 1];
    const a = (t - ts[i]) / (ts[i + 1] - ts[i] || 1);
    return ys[i] + a * (ys[i + 1] - ys[i]);
  }

  function gauge(ctx, x, y, w, h, level, C, vertical) {
    ctx.fillStyle = C.grid;
    ctx.fillRect(x, y, w, h);
    ctx.fillStyle = level > 0.5 ? C.palette[2] : level > 0.2 ? C.palette[4] : C.palette[1];
    if (vertical) ctx.fillRect(x, y + h * (1 - level), w, h * level);
    else ctx.fillRect(x, y, w * level, h);
  }

  function rocket(ctx, k, idx, t, C) {
    const col = C.palette[idx % C.palette.length];
    const r = at(t, k.t, k.r), v = at(t, k.t, k.v), m = at(t, k.t, k.m), u = at(t, k.t, k.u);
    const x0 = idx * zone, cx = x0 + zone / 2 - 15;
    const y = base - scaleR * (r - data.r0);
    // ground
    ctx.strokeStyle = C.muted; ctx.lineWidth = 2;
    ctx.beginPath(); ctx.moveTo(x0 + 20, base + 22); ctx.lineTo(x0 + zone - 20, base + 22); ctx.stroke();
    // trail of the altitude already climbed
    ctx.strokeStyle = col; ctx.globalAlpha = 0.25; ctx.lineWidth = 6;
    ctx.beginPath(); ctx.moveTo(cx, base + 18); ctx.lineTo(cx, y + 18); ctx.stroke();
    ctx.globalAlpha = 1;
    // flame, as long as the thrust
    if (u > 0.05) {
      const f = 8 + 22 * u;
      ctx.fillStyle = '#e67e22';
      ctx.beginPath(); ctx.moveTo(cx - 9, y + 18); ctx.lineTo(cx, y + 18 + f); ctx.lineTo(cx + 9, y + 18); ctx.fill();
      ctx.fillStyle = '#f1c40f';
      ctx.beginPath(); ctx.moveTo(cx - 4, y + 18); ctx.lineTo(cx, y + 18 + 0.6 * f); ctx.lineTo(cx + 4, y + 18); ctx.fill();
    }
    // body, nose, fins, window
    ctx.fillStyle = col;
    ctx.beginPath(); ctx.moveTo(cx, y - 36); ctx.lineTo(cx - 11, y - 10); ctx.lineTo(cx + 11, y - 10); ctx.fill();
    ctx.fillRect(cx - 11, y - 10, 22, 28);
    ctx.beginPath(); ctx.moveTo(cx - 11, y + 6); ctx.lineTo(cx - 22, y + 20); ctx.lineTo(cx - 11, y + 18); ctx.fill();
    ctx.beginPath(); ctx.moveTo(cx + 11, y + 6); ctx.lineTo(cx + 22, y + 20); ctx.lineTo(cx + 11, y + 18); ctx.fill();
    ctx.fillStyle = 'rgba(255,255,255,0.6)';
    ctx.beginPath(); ctx.arc(cx, y + 2, 4.5, 0, 2 * Math.PI); ctx.fill();
    // altitude
    ctx.fillStyle = C.fg; ctx.font = 'bold 13px sans-serif'; ctx.textAlign = 'center';
    ctx.fillText('r = ' + r.toFixed(4), cx, y - 44);
    // fuel (vertical) and speed (horizontal) gauges
    const fx = cx + 62;
    gauge(ctx, fx, base - 160, 14, 160, (m - data.mf) / (data.m0 - data.mf), C, true);
    ctx.fillStyle = C.muted; ctx.font = '12px sans-serif';
    ctx.fillText('fuel', fx + 7, base - 168);
    gauge(ctx, cx - 30, base + 34, 60, 7, Math.abs(v) / vMax, C, false);
    ctx.fillText('speed', cx, base + 56);
    ctx.fillStyle = C.fg; ctx.font = 'bold 14px sans-serif';
    ctx.fillText(k.label, x0 + zone / 2, base + 78);
  }

  return {
    width: W, height: H, duration: 8,
    label: (s) => 't = ' + (s * tMax).toFixed(3),
    draw(ctx, s, C) {
      const t = s * tMax;
      R.forEach((k, i) => rocket(ctx, k, i, t, C));
      ctx.fillStyle = C.fg; ctx.font = 'bold 15px sans-serif'; ctx.textAlign = 'center';
      ctx.fillText('t = ' + t.toFixed(3), W / 2, 26);
    },
  };
}
