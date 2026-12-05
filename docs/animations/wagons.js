// Wagons on parallel rails, driven by a force u, on one common clock.
// data = { tlim: [a, b], xlim: [c, d], target, wagons: [{ label, t: [], x: [], u: [] }, …] }
// Before its own initial time a wagon waits at its start; after its final time, at its end.
function scene(data) {
  const W = 760, rail = 78, top = 46;
  const H = top + rail * data.wagons.length + 24;
  const [ta, tb] = data.tlim, [xa, xb] = data.xlim;
  const left = 150, right = 40;
  const X = (x) => left + (x - xa) / (xb - xa) * (W - left - right);

  function at(t, ts, ys) {
    if (t <= ts[0]) return ys[0];
    let i = 0;
    while (i < ts.length - 1 && ts[i + 1] < t) i++;
    if (i >= ts.length - 1) return ys[ys.length - 1];
    const a = (t - ts[i]) / (ts[i + 1] - ts[i] || 1);
    return ys[i] + a * (ys[i + 1] - ys[i]);
  }

  return {
    width: W, height: H, duration: 6,
    label: (s) => 't = ' + (ta + s * (tb - ta)).toFixed(2),
    draw(ctx, s, C) {
      const t = ta + s * (tb - ta);
      ctx.fillStyle = C.fg; ctx.font = 'bold 15px sans-serif'; ctx.textAlign = 'center';
      ctx.fillText('t = ' + t.toFixed(2), W / 2, 26);
      data.wagons.forEach((w, k) => {
        const y = top + rail * k + rail / 2 + 6;
        const col = C.palette[k % C.palette.length];
        const t0 = w.t[0], tf = w.t[w.t.length - 1];
        const moving = t >= t0 && t <= tf;
        // rail, start and target
        ctx.strokeStyle = C.muted; ctx.lineWidth = 2;
        ctx.beginPath(); ctx.moveTo(X(xa), y + 16); ctx.lineTo(X(xb), y + 16); ctx.stroke();
        ctx.strokeStyle = C.palette[2]; ctx.setLineDash([4, 4]);
        ctx.beginPath(); ctx.moveTo(X(data.target), y - 22); ctx.lineTo(X(data.target), y + 22); ctx.stroke();
        ctx.setLineDash([]);
        // label, with the interval of the wagon
        ctx.fillStyle = C.fg; ctx.font = 'bold 13px sans-serif'; ctx.textAlign = 'left';
        ctx.fillText(w.label, 12, y - 4);
        ctx.fillStyle = C.muted; ctx.font = '12px sans-serif';
        ctx.fillText('[' + t0.toFixed(2) + ', ' + tf.toFixed(2) + ']', 12, y + 14);
        // wagon
        const x = at(t, w.t, w.x), u = moving ? at(t, w.t, w.u) : 0;
        ctx.globalAlpha = moving ? 1 : 0.45;
        ctx.fillStyle = col;
        ctx.fillRect(X(x) - 20, y - 10, 40, 20);
        ctx.fillStyle = C.fg;
        ctx.beginPath(); ctx.arc(X(x) - 11, y + 12, 4, 0, 2 * Math.PI); ctx.arc(X(x) + 11, y + 12, 4, 0, 2 * Math.PI); ctx.fill();
        ctx.globalAlpha = 1;
        // force
        if (Math.abs(u) > 0.05) {
          const len = 34 * u, sgn = Math.sign(u), ay = y - 20;
          ctx.strokeStyle = C.palette[1]; ctx.fillStyle = C.palette[1]; ctx.lineWidth = 3;
          ctx.beginPath(); ctx.moveTo(X(x), ay); ctx.lineTo(X(x) + len, ay); ctx.stroke();
          ctx.beginPath(); ctx.moveTo(X(x) + len + 5 * sgn, ay); ctx.lineTo(X(x) + len - 5 * sgn, ay - 6);
          ctx.lineTo(X(x) + len - 5 * sgn, ay + 6); ctx.fill();
        }
      });
    },
  };
}
