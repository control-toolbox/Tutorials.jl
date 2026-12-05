// Newton's method on a scalar shooting function S(p0) = x(tf; p0) - xf.
// data = {
//   t0, tf, x0, xf,
//   curve: { p: [], S: [] },                                   // S sampled on an interval
//   iterates: [{ p0, S, dS, t: [], x: [], p: [] }, …]          // Newton iterates
// }
// Each iterate: the state is integrated from (x0, p0) up to tf (left: x(t); middle: the
// extremal in phase space (x, p)), then the miss S(p0) is read off, and the tangent of S
// at p0 gives the next p0 (right).
function scene(data) {
  const W = 1040, H = 360, m = 50, gap = 56;
  const pw = (W - 2 * m - 2 * gap) / 3, ph = H - 2 * m;
  const its = data.iterates, n = its.length;
  const xs = its.flatMap((it) => it.x).concat([data.x0, data.xf]);
  const xlo = Math.min(...xs), xhi = Math.max(...xs);
  const ps = its.flatMap((it) => it.p);
  const qlo = Math.min(...ps), qhi = Math.max(...ps);
  const pl = Math.min(...data.curve.p), ph_ = Math.max(...data.curve.p);
  const Sl = Math.min(...data.curve.S), Sh = Math.max(...data.curve.S);
  const LX = (t) => m + (t - data.t0) / (data.tf - data.t0) * pw;
  const LY = (x) => m + ph - (x - xlo) / (xhi - xlo || 1) * ph;
  const MX = (x) => m + pw + gap + (x - xlo) / (xhi - xlo || 1) * pw;
  const MY = (q) => m + ph - (q - qlo) / (qhi - qlo || 1) * ph;
  const R0 = m + 2 * (pw + gap);
  const RX = (p) => R0 + (p - pl) / (ph_ - pl) * pw;
  const RY = (S) => m + ph - (S - Sl) / (Sh - Sl || 1) * ph;

  const fmt = (v) => (Math.abs(v) >= 100 || (Math.abs(v) < 0.01 && v !== 0)) ? v.toExponential(0) : +v.toFixed(2) + '';

  function axes(ctx, x0, C, xlabel, ylabel, xr, yr) {
    ctx.strokeStyle = C.grid; ctx.lineWidth = 1;
    ctx.setLineDash([]);
    ctx.strokeRect(x0, m, pw, ph);
    ctx.fillStyle = C.muted; ctx.font = '11px sans-serif';
    ctx.textAlign = 'left'; ctx.fillText(fmt(xr[0]), x0, m + ph + 14);
    ctx.textAlign = 'right'; ctx.fillText(fmt(xr[1]), x0 + pw, m + ph + 14);
    ctx.fillText(fmt(yr[0]), x0 - 4, m + ph); ctx.fillText(fmt(yr[1]), x0 - 4, m + 10);
    ctx.font = '13px sans-serif'; ctx.textAlign = 'center';
    ctx.fillText(xlabel, x0 + pw / 2, H - 12);
    ctx.save(); ctx.translate(x0 - 34, m + ph / 2); ctx.rotate(-Math.PI / 2);
    ctx.fillText(ylabel, 0, 0); ctx.restore();
  }

  function trajectory(ctx, it, frac, col, width) {
    const k = Math.max(1, Math.round(frac * (it.t.length - 1)));
    ctx.strokeStyle = col; ctx.lineWidth = width;
    ctx.beginPath();
    for (let i = 0; i <= k; i++) {
      if (i === 0) ctx.moveTo(LX(it.t[i]), LY(it.x[i])); else ctx.lineTo(LX(it.t[i]), LY(it.x[i]));
    }
    ctx.stroke();
    return [LX(it.t[k]), LY(it.x[k])];
  }

  function extremal(ctx, it, frac, col, width) {
    const k = Math.max(1, Math.round(frac * (it.t.length - 1)));
    ctx.strokeStyle = col; ctx.lineWidth = width;
    ctx.beginPath();
    for (let i = 0; i <= k; i++) {
      if (i === 0) ctx.moveTo(MX(it.x[i]), MY(it.p[i])); else ctx.lineTo(MX(it.x[i]), MY(it.p[i]));
    }
    ctx.stroke();
    return [MX(it.x[k]), MY(it.p[k])];
  }

  return {
    width: W, height: H, duration: 3 * n, hold: 2.5,
    label: (s) => 'iterate ' + Math.min(n, Math.floor(s * n) + 1) + ' / ' + n,
    draw(ctx, s, C) {
      const pos = Math.min(s * n, n - 1e-9), j = Math.floor(pos), f = pos - j;
      axes(ctx, m, C, 't', 'x(t)', [data.t0, data.tf], [xlo, xhi]);
      axes(ctx, m + pw + gap, C, 'x', 'p', [xlo, xhi], [qlo, qhi]);
      axes(ctx, R0, C, 'p₀', 'S(p₀)', [pl, ph_], [Sl, Sh]);
      // left: target line, past iterates faded, current one drawn progressively
      ctx.strokeStyle = C.palette[2]; ctx.setLineDash([5, 4]); ctx.lineWidth = 1.5;
      ctx.beginPath(); ctx.moveTo(LX(data.t0), LY(data.xf)); ctx.lineTo(LX(data.tf), LY(data.xf)); ctx.stroke();
      ctx.setLineDash([]);
      ctx.globalAlpha = 0.3;
      for (let i = 0; i < j; i++) trajectory(ctx, its[i], 1, C.palette[0], 1.5);
      ctx.globalAlpha = 1;
      const it = its[j], last = j === n - 1;
      const head = trajectory(ctx, it, Math.min(1, f / 0.55), last ? C.palette[2] : C.palette[0], 2.5);
      ctx.fillStyle = C.fg; ctx.beginPath(); ctx.arc(head[0], head[1], 4, 0, 2 * Math.PI); ctx.fill();
      // middle: the extremals in phase space, the target x = xf, the point reached at tf
      ctx.strokeStyle = C.palette[2]; ctx.setLineDash([5, 4]); ctx.lineWidth = 1.5;
      ctx.beginPath(); ctx.moveTo(MX(data.xf), MY(qlo)); ctx.lineTo(MX(data.xf), MY(qhi)); ctx.stroke();
      ctx.setLineDash([]);
      ctx.globalAlpha = 0.3;
      for (let i = 0; i < j; i++) extremal(ctx, its[i], 1, C.palette[0], 1.5);
      ctx.globalAlpha = 1;
      const hd = extremal(ctx, it, Math.min(1, f / 0.55), last ? C.palette[2] : C.palette[0], 2.5);
      ctx.fillStyle = C.fg; ctx.beginPath(); ctx.arc(hd[0], hd[1], 4, 0, 2 * Math.PI); ctx.fill();
      // right: S(p0), its zero, the iterates so far (clipped to the panel)
      ctx.save();
      ctx.beginPath(); ctx.rect(R0, m, pw, ph); ctx.clip();
      ctx.strokeStyle = C.muted; ctx.lineWidth = 1;
      ctx.beginPath(); ctx.moveTo(RX(pl), RY(0)); ctx.lineTo(RX(ph_), RY(0)); ctx.stroke();
      ctx.strokeStyle = C.palette[0]; ctx.lineWidth = 2;
      ctx.beginPath();
      data.curve.p.forEach((p, i) => { const y = RY(data.curve.S[i]); if (i === 0) ctx.moveTo(RX(p), y); else ctx.lineTo(RX(p), y); });
      ctx.stroke();
      ctx.fillStyle = C.palette[1];
      for (let i = 0; i < j; i++) { ctx.beginPath(); ctx.arc(RX(its[i].p0), RY(its[i].S), 4, 0, 2 * Math.PI); ctx.fill(); }
      if (f >= 0.55) {
        // the miss, read off at tf, then the tangent to the next iterate
        ctx.beginPath(); ctx.arc(RX(it.p0), RY(it.S), 5, 0, 2 * Math.PI); ctx.fill();
        if (!last && f >= 0.7) {
          const pNext = it.p0 - it.S / it.dS;
          ctx.strokeStyle = C.palette[1]; ctx.setLineDash([4, 4]); ctx.lineWidth = 1.5;
          ctx.beginPath(); ctx.moveTo(RX(it.p0), RY(it.S)); ctx.lineTo(RX(pNext), RY(0)); ctx.stroke();
          ctx.setLineDash([]);
        }
      }
      ctx.restore();
      ctx.fillStyle = C.fg; ctx.font = '13px sans-serif'; ctx.textAlign = 'left';
      ctx.fillText('p₀ = ' + it.p0.toFixed(6) + '    S(p₀) = ' + it.S.toExponential(2), m, 24);
    },
  };
}
