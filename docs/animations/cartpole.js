// A cart-pole along a trajectory, with the control force drawn as an arrow.
// data = { t: [], x: [], theta: [], u: [], l, periodic }
// theta = 0 is the upright position. A periodic orbit is looped without a pause.
function scene(data) {
  const W = 760, H = 300;
  const T = data.t[data.t.length - 1];
  const xMin = Math.min(...data.x), xMax = Math.max(...data.x);
  const uMax = Math.max(...data.u.map(Math.abs)) || 1;
  // the cart and the pole fit in the canvas, whatever the amplitude of the motion
  const scale = Math.min(60, (W - 160) / Math.max(xMax - xMin + 2 * data.l, 1e-9), (H - 90) / (1.15 * data.l));
  const xMid = 0.5 * (xMin + xMax);
  const cy = H - 70;

  function at(t, ys) {
    const ts = data.t;
    let i = 0;
    while (i < ts.length - 1 && ts[i + 1] < t) i++;
    if (i >= ts.length - 1) return ys[ys.length - 1];
    const a = (t - ts[i]) / (ts[i + 1] - ts[i] || 1);
    return ys[i] + a * (ys[i + 1] - ys[i]);
  }

  return {
    width: W, height: H, duration: Math.max(T, 2), hold: data.periodic ? 0 : 1.5,
    label: (s) => 't = ' + (s * T).toFixed(2) + ' / ' + T.toFixed(2),
    draw(ctx, s, C) {
      const t = s * T;
      const x = at(t, data.x), th = at(t, data.theta), u = at(t, data.u);
      const cx = W / 2 + (x - xMid) * scale;
      // rail, and the upright direction as a faint reference
      ctx.strokeStyle = C.muted; ctx.lineWidth = 2;
      ctx.beginPath(); ctx.moveTo(20, cy + 17); ctx.lineTo(W - 20, cy + 17); ctx.stroke();
      ctx.setLineDash([4, 4]); ctx.strokeStyle = C.grid;
      ctx.beginPath(); ctx.moveTo(cx, cy); ctx.lineTo(cx, cy - data.l * scale); ctx.stroke();
      ctx.setLineDash([]);
      // cart
      ctx.fillStyle = C.palette[0];
      ctx.fillRect(cx - 30, cy - 15, 60, 30);
      // pole and bob
      const px = cx + data.l * scale * Math.sin(th), py = cy - data.l * scale * Math.cos(th);
      ctx.strokeStyle = C.fg; ctx.lineWidth = 5; ctx.lineCap = 'round';
      ctx.beginPath(); ctx.moveTo(cx, cy); ctx.lineTo(px, py); ctx.stroke();
      ctx.fillStyle = C.palette[1];
      ctx.beginPath(); ctx.arc(px, py, 9, 0, 2 * Math.PI); ctx.fill();
      ctx.fillStyle = C.fg;
      ctx.beginPath(); ctx.arc(cx, cy, 5, 0, 2 * Math.PI); ctx.fill();
      // control force
      const len = 70 * u / uMax;
      if (Math.abs(len) > 3) {
        const ay = cy + 36, sgn = Math.sign(len);
        ctx.strokeStyle = C.palette[2]; ctx.fillStyle = C.palette[2]; ctx.lineWidth = 4;
        ctx.beginPath(); ctx.moveTo(cx, ay); ctx.lineTo(cx + len, ay); ctx.stroke();
        ctx.beginPath(); ctx.moveTo(cx + len + 6 * sgn, ay); ctx.lineTo(cx + len - 6 * sgn, ay - 7);
        ctx.lineTo(cx + len - 6 * sgn, ay + 7); ctx.fill();
      }
      ctx.fillStyle = C.muted; ctx.font = '13px sans-serif'; ctx.textAlign = 'left';
      ctx.fillText('u = ' + u.toFixed(2), 20, 24);
      ctx.fillText('θ = ' + th.toFixed(3), 20, 42);
    },
  };
}
