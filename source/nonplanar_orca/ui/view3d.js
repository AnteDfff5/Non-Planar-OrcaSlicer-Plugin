// The 3D view of the Cut planes tool, of the By group tab and of the preview tab: the parts with a depth for every pixel (R153), Orca's
// views and its axes. Each page draws its own things over it.
var View3D = (function () {
  "use strict";
  var VIEWS = {iso: [-0.75, 0.42], front: [0, 0.02], side: [-Math.PI / 2, 0.02], top: [0, Math.PI / 2 - 0.001]};
  // Orca's axis colours (its 3D view and view cube): X red, Y green, Z blue
  var AXES = [["X", [1, 0, 0], "#ff3c5b"], ["Y", [0, 1, 0], "#64c818"], ["Z", [0, 0, 1], "#2f88e9"]];
  function normals(m) {
    var v = m.v, f = m.f, n = new Float32Array(f.length);
    for (var t = 0; t < f.length; t += 3) {
      var a = f[t] * 3, b = f[t + 1] * 3, c = f[t + 2] * 3;
      var ux = v[b] - v[a], uy = v[b + 1] - v[a + 1], uz = v[b + 2] - v[a + 2], wx = v[c] - v[a], wy = v[c + 1] - v[a + 1], wz = v[c + 2] - v[a + 2];
      var nx = uy * wz - uz * wy, ny = uz * wx - ux * wz, nz = ux * wy - uy * wx, l = Math.sqrt(nx * nx + ny * ny + nz * nz) || 1;
      n[t] = nx / l; n[t + 1] = ny / l; n[t + 2] = nz / l;
    }
    return n;
  }
  function camera(view, s, ox, oy, mid) {  // s: pixels per mm; mid: the point it turns about, drawn at ox, oy
    var cy = Math.cos(view.yaw), sy = Math.sin(view.yaw), cp = Math.cos(view.pitch), sp = Math.sin(view.pitch), x0 = mid[0], y0 = mid[1], zc = mid[2];
    return {cy: cy, sy: sy, cp: cp, sp: sp, s: s, ox: ox, oy: oy, zc: zc, P: function (x, y, z) {  // -> [screen x, screen y, depth]
      x -= x0; y -= y0;
      var xr = x * cy - y * sy, yr = x * sy + y * cy, zr = z - zc;
      return [ox + xr * s, oy - (yr * sp + zr * cp) * s, yr * cp - zr * sp];
    }};
  }
  function shades(hex) {  // a colour in 80 steps of light
    var rgb = [1, 3, 5].map(function (q) { return parseInt(hex.slice(q, q + 2), 16); }), out = new Uint32Array(81);
    for (var q = 0; q < 81; q++) { var c = rgb.map(function (u) { return Math.min(255, Math.round(u * q / 50)); }); out[q] = (255 << 24 | c[2] << 16 | c[1] << 8 | c[0]) >>> 0; }
    return out;
  }
  // Paints triangle by triangle, keeping what is nearest at every pixel: painted far to near, a large flat face covered
  // what stands on it. Drawn finer than the screen and scaled down, so the edges are smooth.
  // parts: [{mesh: {v, f, n}, at: [x, y], ink: colour number -> its shades, slots: a colour number per face, or null,
  //   phi, runs, band: the layer stripes (how high each face lies in its layers; per colour that height as a x + b y + c z + d;
  //   how high a stripe is), rim: a colour round it}]
  function painter() {
    var pic = null, finer = 2;
    function paint(ctx, W, H, dpr, k, diag, parts) {
      var start = Date.now(), scale = Math.max(dpr, Math.min(finer * dpr, Math.sqrt(1.6e6 / (W * H)))), w = Math.round(W * scale), h = Math.round(H * scale);
      if (!pic || pic.w !== w || pic.h !== h) {
        var c = document.createElement("canvas"); c.width = w; c.height = h;
        var img = c.getContext("2d").createImageData(w, h);
        pic = {w: w, h: h, c: c, img: img, px: new Uint32Array(img.data.buffer), z: new Float32Array(w * h), who: new Uint16Array(w * h)};
      }
      pic.scale = scale; pic.px.fill(0); pic.z.fill(1e30); pic.who.fill(0);
      parts.forEach(function (p, n) { one(p, n + 1, k, scale, diag); });
      if (parts.some(function (p) { return p.rim; })) rims(parts, Math.max(1, Math.round(1.6 * scale)));
      pic.c.getContext("2d").putImageData(pic.img, 0, 0);
      ctx.imageSmoothingQuality = "high"; ctx.drawImage(pic.c, 0, 0, W, H);
      if (Date.now() - start > 30 && finer > 1) finer = Math.max(1, finer * 0.75);  // a slow computer: fewer pixels
    }
    function one(p, id, k, scale, diag) {
      var px = pic.px, zb = pic.z, who = pic.who, w = pic.w, h = pic.h, v = p.mesh.v, f = p.mesh.f, nrm = p.mesh.n, nv = v.length / 3, nf = f.length / 3, i, t;
      var X = new Float64Array(nv), Y = new Float64Array(nv), D = new Float64Array(nv), x0 = p.at[0], y0 = p.at[1];
      for (i = 0; i < nv; i++) { var q0 = k.P(v[3 * i] + x0, v[3 * i + 1] + y0, v[3 * i + 2]); X[i] = q0[0] * scale; Y[i] = q0[1] * scale; D[i] = q0[2]; }
      var lx = -0.42, ld = -0.62, lu = 0.66, slots = p.slots, phi = p.phi, runs = p.runs || {}, band = p.band;
      function side(back) {  // the faces towards you; then the others, for open and inside-out meshes
        for (t = 0; t < nf; t++) {
          var nx = nrm[3 * t], ny = nrm[3 * t + 1], nz = nrm[3 * t + 2], nr = nx * k.cy - ny * k.sy, nyr = nx * k.sy + ny * k.cy;
          var nD = nyr * k.cp - nz * k.sp, nU = nyr * k.sp + nz * k.cp;
          if (back ? nD < 0.02 : nD >= 0.02) continue;
          var a = f[3 * t], b = f[3 * t + 1], c = f[3 * t + 2], q;
          if (Y[a] > Y[b]) { q = a; a = b; b = q; } if (Y[b] > Y[c]) { q = b; b = c; c = q; } if (Y[a] > Y[b]) { q = a; a = b; b = q; }
          var ax = X[a], ay = Y[a], bx = X[b], by = Y[b], cx = X[c], cy = Y[c], ya = Math.max(0, Math.ceil(ay - 0.5)), yb = Math.min(h - 1, Math.ceil(cy - 0.5) - 1);
          var det = (bx - ax) * (cy - ay) - (cx - ax) * (by - ay);
          if (yb < ya || Math.abs(det) < 1e-9) continue;
          var gx = ((D[b] - D[a]) * (cy - ay) - (D[c] - D[a]) * (by - ay)) / det, gy = ((D[c] - D[a]) * (bx - ax) - (D[b] - D[a]) * (cx - ax)) / det;
          var s = back ? -1 : 1, light = 0.5 + 0.55 * Math.max(0, s * (nr * lx + nD * ld + nU * lu));
          var slot = slots ? slots[t] : 0, ink = p.ink(slot), col = ink[Math.min(80, Math.round(light * 50))], dim = ink[Math.min(80, Math.round(light * 43))], run = runs[slot];
          if (phi && !run && Math.floor(phi[t] / band) % 2) col = dim;
          if (run) {
            var ha = (run[0] * v[3 * a] + run[1] * v[3 * a + 1] + run[2] * v[3 * a + 2] + run[3]) / band, hb = (run[0] * v[3 * b] + run[1] * v[3 * b + 1] + run[2] * v[3 * b + 2] + run[3]) / band - ha,
              hc = (run[0] * v[3 * c] + run[1] * v[3 * c + 1] + run[2] * v[3 * c + 2] + run[3]) / band - ha, hx = (hb * (cy - ay) - hc * (by - ay)) / det, hy = (hc * (bx - ax) - hb * (cx - ax)) / det;
          }
          for (var y = ya; y <= yb; y++) {
            var yc = y + 0.5, xl = ax + (cx - ax) * (yc - ay) / (cy - ay), xr = yc < by ? ax + (bx - ax) * (yc - ay) / (by - ay) : bx + (cx - bx) * (yc - by) / (cy - by);
            if (xl > xr) { q = xl; xl = xr; xr = q; }
            var xa = Math.max(0, Math.ceil(xl - 0.5)), xb = Math.min(w - 1, Math.ceil(xr - 0.5) - 1);
            var d = D[a] + gx * (xa + 0.5 - ax) + gy * (yc - ay) + (back ? 0.002 * diag : 0), at = y * w + xa, x;
            if (!run) { for (x = xa; x <= xb; x++, at++, d += gx) if (d < zb[at]) { zb[at] = d; px[at] = col; who[at] = id; } }
            else for (var u = ha + hx * (xa + 0.5 - ax) + hy * (yc - ay) + 1000 + 1e-4, x2 = xa; x2 <= xb; x2++, at++, d += gx, u += hx) if (d < zb[at]) { zb[at] = d; px[at] = u & 1 ? dim : col; who[at] = id; }
          }
        }
      }
      side(false); side(true);
    }
    function rims(parts, r) {  // a line round the parts that ask for one, along the edge of what is seen of them
      var w = pic.w, h = pic.h, who = pic.who, ink = parts.map(function (p) { return p.rim ? shades(p.rim)[50] : 0; });
      for (var y = 0; y < h; y++) for (var x = 0; x < w; x++) {
        var at = y * w + x, n = who[at];
        if (n && ink[n - 1] && (x < r || x >= w - r || y < r || y >= h - r || who[at - r] !== n || who[at + r] !== n || who[at - r * w] !== n || who[at + r * w] !== n)) pic.px[at] = ink[n - 1];
      }
    }
    return {paint: paint, at: function (x, y) {  // which of the parts is drawn there (-1: none)
      if (!pic) return -1;
      var i = Math.floor(x * pic.scale), j = Math.floor(y * pic.scale); return i < 0 || j < 0 || i >= pic.w || j >= pic.h ? -1 : pic.who[j * pic.w + i] - 1; }};
  }
  // the build plate: its corners at z = 0, and lines every `step` mm from where `from` says
  function plate(ctx, P, x0, y0, x1, y1, step, from, dark) {
    var c0 = P(x0, y0, 0), c1 = P(x1, y0, 0), c2 = P(x1, y1, 0), c3 = P(x0, y1, 0);
    ctx.beginPath(); ctx.moveTo(c0[0], c0[1]); ctx.lineTo(c1[0], c1[1]); ctx.lineTo(c2[0], c2[1]); ctx.lineTo(c3[0], c3[1]); ctx.closePath();
    ctx.fillStyle = dark ? "rgba(255,255,255,0.05)" : "rgba(40,60,70,0.06)"; ctx.fill();
    ctx.strokeStyle = dark ? "rgba(255,255,255,0.08)" : "rgba(40,60,70,0.10)"; ctx.lineWidth = 1;
    function line(a, b) { ctx.beginPath(); ctx.moveTo(a[0], a[1]); ctx.lineTo(b[0], b[1]); ctx.stroke(); }
    for (var g = from[0]; g <= x1; g += step) line(P(g, y0, 0), P(g, y1, 0));
    for (g = from[1]; g <= y1; g += step) line(P(x0, g, 0), P(x1, g, 0));
  }
  function axes(ctx, P, x, y, L) {  // at the plate's front-left corner, as Orca draws them at the bed's origin
    var o = P(x, y, 0);
    ctx.lineWidth = 2; ctx.lineCap = "butt";
    AXES.forEach(function (a) {
      var e = P(x + L * a[1][0], y + L * a[1][1], L * a[1][2]);
      ctx.strokeStyle = a[2]; ctx.beginPath(); ctx.moveTo(o[0], o[1]); ctx.lineTo(e[0], e[1]); ctx.stroke();
    });
  }
  // the axes again in the view's bottom-left corner, labelled and turning with the view (Orca's view cube)
  function cornerAxes(ctx, H, k, dark) {
    var ox = 30, oy = H - 30, L = 21;
    var arms = AXES.map(function (a) {
      var d = a[1], xr = d[0] * k.cy - d[1] * k.sy, yr = d[0] * k.sy + d[1] * k.cy;
      return {a: a, x: xr, y: -(yr * k.sp + d[2] * k.cp), depth: yr * k.cp - d[2] * k.sp};
    });
    arms.sort(function (p, q) { return q.depth - p.depth; });  // the far ones first
    ctx.fillStyle = dark ? "rgba(38,38,42,0.78)" : "rgba(255,255,255,0.72)";  // a backing, as Orca's cube has
    ctx.beginPath(); if (ctx.roundRect) ctx.roundRect(3, H - 63, 60, 60, 6); else ctx.rect(3, H - 63, 60, 60); ctx.fill();
    ctx.lineWidth = 2.5; ctx.lineCap = "round"; ctx.textAlign = "center"; ctx.textBaseline = "middle";
    ctx.font = "600 11px " + getComputedStyle(document.body).fontFamily;
    arms.forEach(function (m) {
      ctx.strokeStyle = m.a[2]; ctx.fillStyle = m.a[2];
      ctx.beginPath(); ctx.moveTo(ox, oy); ctx.lineTo(ox + L * m.x, oy + L * m.y); ctx.stroke();
      var r = Math.hypot(m.x, m.y);
      if (r > 0.2) ctx.fillText(m.a[0], ox + (L + 8) * m.x / Math.max(r, 0.6), oy + (L + 8) * m.y / Math.max(r, 0.6));
      else ctx.fillText(m.a[0], ox + 9, oy - 9);  // pointing at you: its letter beside the middle
    });
    ctx.textAlign = "start"; ctx.textBaseline = "alphabetic";
  }
  // the mouse, as in Orca: drag turns the view the way it moves, the other buttons shift it, the wheel zooms
  function turn(view, dx, dy) { view.yaw += dx * 0.01; view.pitch = Math.max(-0.2, Math.min(Math.PI / 2 - 0.001, view.pitch + dy * 0.01)); }
  function zoom(view, wheel, most) { view.zoom = Math.max(0.3, Math.min(most || 8, view.zoom * Math.exp(-wheel * 0.0015))); }
  function look(view, name) { var v = VIEWS[name] || VIEWS.iso; view.yaw = v[0]; view.pitch = v[1]; view.zoom = 1; view.px = 0; view.py = 0; }
  function canvas(cv) {  // cleared and as fine as the screen: [context, width, height, pixels per unit], or null while it isn't shown
    var dpr = window.devicePixelRatio || 1, W = cv.clientWidth, H = cv.clientHeight;
    if (!W || !H) return null;
    if (cv.width !== Math.round(W * dpr) || cv.height !== Math.round(H * dpr)) { cv.width = Math.round(W * dpr); cv.height = Math.round(H * dpr); }
    var ctx = cv.getContext("2d"); ctx.setTransform(dpr, 0, 0, dpr, 0, 0); ctx.clearRect(0, 0, W, H);
    return [ctx, W, H, dpr];
  }
  return {normals: normals, camera: camera, shades: shades, painter: painter, plate: plate, axes: axes, cornerAxes: cornerAxes, turn: turn, zoom: zoom, look: look, canvas: canvas};
})();
