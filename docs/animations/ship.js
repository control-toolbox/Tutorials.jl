// A ship steered by model predictive control in a current that depends on the position.
// data = {
//   xlim: [a, b], ylim: [c, d],
//   start: [x, y, θ], target: [x, y, θ],
//   current: { x: [], y: [], wx: [], wy: [] },        // arrows, sampled on a grid
//   open: { x: [], y: [] },                            // open loop, for comparison
//   steps: [{ t1, t2, t: [], x: [], y: [], th: [],     // what the ship really did on [t1, t2]
//             px: [], py: [] }, …]                     // the plan computed at t1
// }
function scene(data) {
  const W = 620, H = 620, pad = 30;
  const [xa, xb] = data.xlim, [ya, yb] = data.ylim;
  const k = Math.min((W - 2 * pad) / (xb - xa), (H - 2 * pad) / (yb - ya));
  const X = (x) => pad + (x - xa) * k;
  const Y = (y) => H - pad - (y - ya) * k;
  const steps = data.steps;
  const T = steps[steps.length - 1].t2;

  function pose(t) {
    let j = steps.findIndex((st) => t <= st.t2);
    if (j < 0) j = steps.length - 1;
    const st = steps[j], ts = st.t;
    let i = 0;
    while (i < ts.length - 1 && ts[i + 1] < t) i++;
    const i1 = Math.min(i + 1, ts.length - 1);
    const a = i1 > i ? Math.max(0, Math.min(1, (t - ts[i]) / (ts[i1] - ts[i]))) : 0;
    const lerp = (v) => v[i] + a * (v[i1] - v[i]);
    return { j, i, x: lerp(st.x), y: lerp(st.y), th: lerp(st.th) };
  }

  function arrow(ctx, x, y, dx, dy, head) {
    ctx.beginPath(); ctx.moveTo(x, y); ctx.lineTo(x + dx, y + dy); ctx.stroke();
    const a = Math.atan2(dy, dx);
    ctx.beginPath();
    ctx.moveTo(x + dx, y + dy);
    ctx.lineTo(x + dx - head * Math.cos(a - 0.45), y + dy - head * Math.sin(a - 0.45));
    ctx.lineTo(x + dx - head * Math.cos(a + 0.45), y + dy - head * Math.sin(a + 0.45));
    ctx.closePath(); ctx.fill();
  }

  function marker(ctx, p, col) {
    ctx.strokeStyle = col; ctx.fillStyle = col; ctx.lineWidth = 2;
    ctx.beginPath(); ctx.arc(X(p[0]), Y(p[1]), 5, 0, 2 * Math.PI); ctx.fill();
    arrow(ctx, X(p[0]), Y(p[1]), 28 * Math.cos(p[2]), -28 * Math.sin(p[2]), 7);
  }

  function ship(ctx, x, y, th, col) {
    ctx.save();
    ctx.translate(X(x), Y(y)); ctx.rotate(-th);
    ctx.fillStyle = col;
    ctx.beginPath();
    ctx.moveTo(16, 0); ctx.lineTo(4, -7); ctx.lineTo(-12, -7); ctx.lineTo(-12, 7); ctx.lineTo(4, 7);
    ctx.closePath(); ctx.fill();
    ctx.restore();
  }

  function path(ctx, xs, ys, upto) {
    ctx.beginPath();
    for (let i = 0; i <= Math.min(upto, xs.length - 1); i++) {
      if (i === 0) ctx.moveTo(X(xs[i]), Y(ys[i])); else ctx.lineTo(X(xs[i]), Y(ys[i]));
    }
    ctx.stroke();
  }

  return {
    width: W, height: H, duration: 12, hold: 2,
    label: (s) => 't = ' + (s * T).toFixed(2),
    draw(ctx, s, C) {
      const t = s * T;
      const p = pose(t);
      // frame and current
      ctx.strokeStyle = C.grid; ctx.lineWidth = 1;
      ctx.strokeRect(X(xa), Y(yb), (xb - xa) * k, (yb - ya) * k);
      ctx.strokeStyle = C.muted; ctx.fillStyle = C.muted; ctx.lineWidth = 1;
      const cur = data.current;
      for (let i = 0; i < cur.x.length; i++) {
        arrow(ctx, X(cur.x[i]), Y(cur.y[i]), 0.45 * k * cur.wx[i], -0.45 * k * cur.wy[i], 4);
      }
      // open loop, for comparison
      ctx.strokeStyle = C.palette[1]; ctx.globalAlpha = 0.6; ctx.lineWidth = 2;
      ctx.setLineDash([2, 5]); path(ctx, data.open.x, data.open.y, Infinity); ctx.setLineDash([]);
      ctx.globalAlpha = 1;
      marker(ctx, data.start, C.fg);
      marker(ctx, data.target, C.palette[2]);
      // the plan of the current step
      const st = steps[p.j];
      ctx.strokeStyle = C.palette[3]; ctx.lineWidth = 2; ctx.setLineDash([7, 5]);
      path(ctx, st.px, st.py, Infinity); ctx.setLineDash([]);
      // replanning points so far, and what the ship really did
      ctx.strokeStyle = C.palette[0]; ctx.lineWidth = 3;
      for (let j = 0; j < p.j; j++) path(ctx, steps[j].x, steps[j].y, Infinity);
      ctx.beginPath();
      ctx.moveTo(X(st.x[0]), Y(st.y[0]));
      for (let i = 1; i <= p.i; i++) ctx.lineTo(X(st.x[i]), Y(st.y[i]));
      ctx.lineTo(X(p.x), Y(p.y)); ctx.stroke();
      ctx.fillStyle = C.palette[3];
      for (let j = 0; j <= p.j; j++) {
        ctx.beginPath(); ctx.arc(X(steps[j].x[0]), Y(steps[j].y[0]), 4, 0, 2 * Math.PI); ctx.fill();
      }
      ship(ctx, p.x, p.y, p.th, C.palette[0]);
      // legend
      ctx.font = '13px sans-serif'; ctx.textAlign = 'left';
      ctx.fillStyle = C.bg; ctx.globalAlpha = 0.9;
      ctx.fillRect(pad + 2, pad + 2, 130, 78); ctx.fillRect(W - pad - 128, pad + 2, 124, 22);
      ctx.globalAlpha = 1;
      const items = [[C.palette[0], 'real trajectory'], [C.palette[3], 'current plan'],
                     [C.palette[1], 'open loop'], [C.palette[2], 'target']];
      items.forEach(([c, txt], i) => {
        ctx.fillStyle = c; ctx.fillRect(pad + 8, pad + 8 + 18 * i, 14, 4);
        ctx.fillStyle = C.fg; ctx.fillText(txt, pad + 28, pad + 14 + 18 * i);
      });
      ctx.textAlign = 'right';
      ctx.fillText('MPC step ' + (p.j + 1) + ' / ' + steps.length, W - pad - 6, pad + 16);
    },
  };
}
