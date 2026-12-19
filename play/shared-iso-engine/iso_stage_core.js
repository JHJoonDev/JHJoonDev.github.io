/* ==========================================================================
   JHJ Toy Labs — Shared Isometric & Plan2D Stage Core Engine v2 (Zero-CDN)
   Includes 3D Cuboid/Voxel Renderer (drawIsoBox), A* Pathfinding, Tile Picking,
   Camera Controller, and Retro Web Audio Micro-SFX Synthesizer.
   Exposes window.JHJ_ISO_ENGINE (browser) and module.exports (Node/CommonJS).
   ========================================================================== */

(function (globalScope) {
  "use strict";

  var DEFAULT_OPTS = {
    tileW: 54,
    tileH: 27,
    zScale: 24,
    planScale: 42,
    originX: 640,
    originY: 96
  };

  function mergeOpts(opts) {
    var out = {};
    var k;
    for (k in DEFAULT_OPTS) {
      if (Object.prototype.hasOwnProperty.call(DEFAULT_OPTS, k)) {
        out[k] = DEFAULT_OPTS[k];
      }
    }
    if (opts) {
      for (k in opts) {
        if (Object.prototype.hasOwnProperty.call(opts, k) && opts[k] !== undefined) {
          out[k] = opts[k];
        }
      }
    }
    return out;
  }

  /**
   * Project grid coordinates (gx, gy, gz) to 2D stage coordinates (sx, sy).
   */
  function project(gx, gy, gz, mode, opts) {
    var o = mergeOpts(opts);
    var z = typeof gz === "number" ? gz : 0;
    if (mode === "plan2d") {
      return {
        x: o.originX + gx * o.planScale,
        y: o.originY + gy * o.planScale
      };
    }
    var halfW = o.tileW / 2;
    var halfH = o.tileH / 2;
    return {
      x: o.originX + (gx - gy) * halfW,
      y: o.originY + (gx + gy) * halfH - z * o.zScale
    };
  }

  /**
   * Inverse-project stage coordinates (sx, sy) back to floor grid (gx, gy) at gz=0.
   */
  function unproject(sx, sy, mode, opts) {
    var o = mergeOpts(opts);
    if (mode === "plan2d") {
      return {
        gx: (sx - o.originX) / o.planScale,
        gy: (sy - o.originY) / o.planScale
      };
    }
    var halfW = o.tileW / 2;
    var halfH = o.tileH / 2;
    var dx = (sx - o.originX) / halfW;
    var dy = (sy - o.originY) / halfH;
    return {
      gx: (dx + dy) / 2,
      gy: (dy - dx) / 2
    };
  }

  /**
   * Convert client screen coordinates on a canvas into grid & integer tile coordinates.
   */
  function screenToGridTile(clientX, clientY, canvasRect, cameraState, mode, opts) {
    var localX = clientX - canvasRect.left;
    var localY = clientY - canvasRect.top;
    var cam = cameraState || { x: 0, y: 0, zoom: 1 };
    var zoom = cam.zoom || 1;
    var stageX = (localX - (cam.x || 0)) / zoom;
    var stageY = (localY - (cam.y || 0)) / zoom;
    var g = unproject(stageX, stageY, mode, opts);
    return {
      gx: g.gx,
      gy: g.gy,
      tx: Math.floor(g.gx),
      ty: Math.floor(g.gy),
      stageX: stageX,
      stageY: stageY
    };
  }

  /**
   * Lighten or darken a hex color by delta (-100..100) for cohesive 3D shading.
   */
  function shadeHex(hex, delta) {
    if (!hex || hex.charAt(0) !== "#" || (hex.length !== 7 && hex.length !== 4)) {
      return hex || "#94a3b8";
    }
    var full = hex.length === 4
      ? "#" + hex[1] + hex[1] + hex[2] + hex[2] + hex[3] + hex[3]
      : hex;
    var num = parseInt(full.slice(1), 16);
    var r = Math.max(0, Math.min(255, ((num >> 16) & 255) + delta));
    var g = Math.max(0, Math.min(255, ((num >> 8) & 255) + delta));
    var b = Math.max(0, Math.min(255, (num & 255) + delta));
    return "#" + ((1 << 24) + (r << 16) + (g << 8) + b).toString(16).slice(1);
  }

  function fillPoly(ctx, pts, fill, stroke, lineWidth) {
    ctx.beginPath();
    ctx.moveTo(pts[0].x, pts[0].y);
    for (var i = 1; i < pts.length; i += 1) {
      ctx.lineTo(pts[i].x, pts[i].y);
    }
    ctx.closePath();
    if (fill) {
      ctx.fillStyle = fill;
      ctx.fill();
    }
    if (stroke) {
      ctx.strokeStyle = stroke;
      ctx.lineWidth = lineWidth || 1;
      ctx.lineJoin = "round";
      ctx.stroke();
    }
  }

  /**
   * Draw a 3D isometric cuboid/voxel box (or crisp top-down block in plan2d).
   * style: { top, left, right, base, stroke, lineWidth, shadow, alpha }
   */
  function drawIsoBox(ctx, gx, gy, gz, dx, dy, dz, style, mode, opts) {
    var st = style || {};
    var base = st.base || "#cbd5e1";
    var topCol = st.top || base;
    var leftCol = st.left || shadeHex(base, -24);
    var rightCol = st.right || shadeHex(base, -44);
    var strokeCol = st.stroke !== undefined ? st.stroke : "rgba(30, 36, 43, 0.38)";
    var lw = st.lineWidth || 1;

    ctx.save();
    if (typeof st.alpha === "number") {
      ctx.globalAlpha = st.alpha;
    }

    if (mode === "plan2d") {
      var p0 = project(gx, gy, 0, "plan2d", opts);
      var p1 = project(gx + dx, gy + dy, 0, "plan2d", opts);
      var w = p1.x - p0.x;
      var h = p1.y - p0.y;
      if (st.shadow) {
        ctx.fillStyle = "rgba(15, 23, 42, 0.14)";
        ctx.fillRect(p0.x + 2, p0.y + 2, w, h);
      }
      ctx.fillStyle = topCol;
      ctx.fillRect(p0.x, p0.y, w, h);
      if (strokeCol) {
        ctx.strokeStyle = strokeCol;
        ctx.lineWidth = lw;
        ctx.strokeRect(p0.x, p0.y, w, h);
      }
      ctx.restore();
      return;
    }

    // Bottom 4 corners (at gz) and Top 4 corners (at gz + dz)
    var bTL = project(gx, gy, gz, "isometric", opts);
    var bTR = project(gx + dx, gy, gz, "isometric", opts);
    var bBR = project(gx + dx, gy + dy, gz, "isometric", opts);
    var bBL = project(gx, gy + dy, gz, "isometric", opts);

    var tTL = project(gx, gy, gz + dz, "isometric", opts);
    var tTR = project(gx + dx, gy, gz + dz, "isometric", opts);
    var tBR = project(gx + dx, gy + dy, gz + dz, "isometric", opts);
    var tBL = project(gx, gy + dy, gz + dz, "isometric", opts);

    if (st.shadow && gz <= 0.05) {
      var shOff = 3;
      fillPoly(ctx, [
        { x: bTL.x + shOff, y: bTL.y + shOff },
        { x: bTR.x + shOff, y: bTR.y + shOff },
        { x: bBR.x + shOff, y: bBR.y + shOff },
        { x: bBL.x + shOff, y: bBL.y + shOff }
      ], "rgba(15, 23, 42, 0.16)", null, 0);
    }

    // Front-left face (gy + dy)
    if (dz > 0.001) {
      fillPoly(ctx, [bBL, bBR, tBR, tBL], leftCol, strokeCol, lw);
      // Front-right face (gx + dx)
      fillPoly(ctx, [bTR, bBR, tBR, tTR], rightCol, strokeCol, lw);
    }
    // Top face
    fillPoly(ctx, [tTL, tTR, tBR, tBL], topCol, strokeCol, lw);
    ctx.restore();
  }

  /**
   * 4-directional orthogonal A* pathfinding on a cols x rows grid.
   * Supports optional opts.canStep(fx, fy, tx, ty) for thin edge walls and
   * nearest walkable neighbor fallback when goal tile is occupied by furniture.
   */
  function findPathAStar(cols, rows, isWalkableFn, start, goal, opts) {
    if (!start || !goal) return [];
    var sx = Math.floor(start.tx);
    var sy = Math.floor(start.ty);
    var gx = Math.floor(goal.tx);
    var gy = Math.floor(goal.ty);
    var cfg = opts || {};
    var canStep = typeof cfg.canStep === "function" ? cfg.canStep : null;
    var maxNodes = typeof cfg.maxNodes === "number" ? cfg.maxNodes : cols * rows * 4;

    function inBounds(x, y) {
      return x >= 0 && y >= 0 && x < cols && y < rows;
    }

    if (!inBounds(sx, sy)) return [];

    // If target tile itself is occupied (e.g., furniture), pick nearest walkable adjacent tile
    if (!inBounds(gx, gy) || !isWalkableFn(gx, gy)) {
      var best = null;
      var bestDist = Infinity;
      var dirs = [[0, 1], [1, 0], [0, -1], [-1, 0], [1, 1], [-1, 1], [1, -1], [-1, -1]];
      for (var d = 0; d < dirs.length; d += 1) {
        var nx = gx + dirs[d][0];
        var ny = gy + dirs[d][1];
        if (inBounds(nx, ny) && isWalkableFn(nx, ny)) {
          var dist = Math.abs(nx - sx) + Math.abs(ny - sy);
          if (dist < bestDist) {
            bestDist = dist;
            best = { tx: nx, ty: ny };
          }
        }
      }
      if (!best) return [];
      gx = best.tx;
      gy = best.ty;
    }

    if (sx === gx && sy === gy) return [];

    function key(x, y) { return x + "," + y; }
    function heuristic(x, y) { return Math.abs(x - gx) + Math.abs(y - gy); }

    var open = [{ x: sx, y: sy, g: 0, f: heuristic(sx, sy) }];
    var gScore = {};
    var cameFrom = {};
    var closed = {};
    gScore[key(sx, sy)] = 0;

    var expanded = 0;
    var neighbors = [[1, 0], [-1, 0], [0, 1], [0, -1]];

    while (open.length > 0 && expanded < maxNodes) {
      // Pop lowest f-score
      var bestIdx = 0;
      for (var i = 1; i < open.length; i += 1) {
        if (open[i].f < open[bestIdx].f) bestIdx = i;
      }
      var cur = open.splice(bestIdx, 1)[0];
      var ck = key(cur.x, cur.y);
      if (closed[ck]) continue;
      closed[ck] = true;
      expanded += 1;

      if (cur.x === gx && cur.y === gy) {
        var path = [];
        var trace = ck;
        while (trace && trace !== key(sx, sy)) {
          var parts = trace.split(",");
          path.push({ tx: parseInt(parts[0], 10), ty: parseInt(parts[1], 10) });
          trace = cameFrom[trace];
        }
        path.reverse();
        return path;
      }

      for (var n = 0; n < neighbors.length; n += 1) {
        var tx = cur.x + neighbors[n][0];
        var ty = cur.y + neighbors[n][1];
        if (!inBounds(tx, ty)) continue;
        var nk = key(tx, ty);
        if (closed[nk]) continue;
        if (!isWalkableFn(tx, ty)) continue;
        if (canStep && !canStep(cur.x, cur.y, tx, ty)) continue;

        var tentativeG = cur.g + 1;
        if (gScore[nk] === undefined || tentativeG < gScore[nk]) {
          cameFrom[nk] = ck;
          gScore[nk] = tentativeG;
          open.push({ x: tx, y: ty, g: tentativeG, f: tentativeG + heuristic(tx, ty) });
        }
      }
    }
    return [];
  }

  /**
   * Project a grid rectangle (x, y, w, h, z) into 4 corner points (TL, TR, BR, BL).
   */
  function projectRect(x, y, w, h, z, mode, opts) {
    var tl = project(x, y, z, mode, opts);
    var tr = project(x + w, y, z, mode, opts);
    var br = project(x + w, y + h, z, mode, opts);
    var bl = project(x, y + h, z, mode, opts);
    var center = project(x + w / 2, y + h / 2, z, mode, opts);
    return {
      tl: tl,
      tr: tr,
      br: br,
      bl: bl,
      center: center,
      points: [tl, tr, br, bl].map(function (p) {
        return p.x.toFixed(1) + "," + p.y.toFixed(1);
      }).join(" ")
    };
  }

  function projectRoomBox(room, mode, opts) {
    var wallH = typeof room.wallHeight === "number" ? room.wallHeight : 1.05;
    var floor = projectRect(room.x, room.y, room.w, room.h, 0, mode, opts);
    if (mode === "plan2d") {
      return { mode: "plan2d", floor: floor, labelAnchor: floor.center };
    }
    var top = projectRect(room.x, room.y, room.w, room.h, wallH, mode, opts);
    return { mode: "isometric", floor: floor, top: top, labelAnchor: floor.center };
  }

  function computeStageBounds(rects, mode, opts) {
    var minX = Infinity, minY = Infinity, maxX = -Infinity, maxY = -Infinity;
    for (var i = 0; i < rects.length; i += 1) {
      var box = projectRoomBox(rects[i], mode, opts);
      var pts = [box.floor.tl, box.floor.tr, box.floor.br, box.floor.bl];
      if (box.top) pts.push(box.top.tl, box.top.tr, box.top.br, box.top.bl);
      for (var j = 0; j < pts.length; j += 1) {
        if (pts[j].x < minX) minX = pts[j].x;
        if (pts[j].y < minY) minY = pts[j].y;
        if (pts[j].x > maxX) maxX = pts[j].x;
        if (pts[j].y > maxY) maxY = pts[j].y;
      }
    }
    if (!isFinite(minX)) {
      return { minX: 0, minY: 0, maxX: 800, maxY: 600, width: 800, height: 600 };
    }
    return {
      minX: minX, minY: minY, maxX: maxX, maxY: maxY,
      width: Math.max(1, maxX - minX),
      height: Math.max(1, maxY - minY)
    };
  }

  function buildArcPath(fromPt, toPt, lift) {
    var arcLift = typeof lift === "number" ? lift : 44;
    var mx = (fromPt.x + toPt.x) / 2;
    var my = (fromPt.y + toPt.y) / 2;
    var dist = Math.hypot(toPt.x - fromPt.x, toPt.y - fromPt.y) || 1;
    var cy = my - Math.min(95, Math.max(24, arcLift + dist * 0.08));
    return {
      d: "M " + fromPt.x.toFixed(1) + " " + fromPt.y.toFixed(1) +
        " Q " + mx.toFixed(1) + " " + cy.toFixed(1) +
        " " + toPt.x.toFixed(1) + " " + toPt.y.toFixed(1),
      control: { x: mx, y: cy },
      mid: { x: 0.25 * fromPt.x + 0.5 * mx + 0.25 * toPt.x, y: 0.25 * fromPt.y + 0.5 * cy + 0.25 * toPt.y }
    };
  }

  function createCameraController(initial) {
    var cfg = initial || {};
    var state = {
      x: typeof cfg.x === "number" ? cfg.x : 0,
      y: typeof cfg.y === "number" ? cfg.y : 0,
      zoom: typeof cfg.zoom === "number" ? cfg.zoom : 1,
      minZoom: typeof cfg.minZoom === "number" ? cfg.minZoom : 0.5,
      maxZoom: typeof cfg.maxZoom === "number" ? cfg.maxZoom : 2.2
    };
    var listeners = [];

    function clampZoom(z) { return Math.max(state.minZoom, Math.min(state.maxZoom, z)); }
    function emit() {
      var snap = { x: state.x, y: state.y, zoom: state.zoom };
      for (var i = 0; i < listeners.length; i += 1) listeners[i](snap);
    }

    return {
      getState: function () { return { x: state.x, y: state.y, zoom: state.zoom }; },
      onChange: function (fn) { if (typeof fn === "function") listeners.push(fn); },
      panBy: function (dx, dy) { state.x += dx; state.y += dy; emit(); },
      setZoom: function (nextZoom, px, py) {
        var clamped = clampZoom(nextZoom);
        var ratio = clamped / state.zoom;
        if (typeof px === "number" && typeof py === "number") {
          state.x = px - (px - state.x) * ratio;
          state.y = py - (py - state.y) * ratio;
        }
        state.zoom = clamped;
        emit();
      },
      zoomBy: function (factor, px, py) {
        this.setZoom(state.zoom * factor, px, py);
      },
      fitToBounds: function (bounds, vw, vh, padding) {
        var pad = typeof padding === "number" ? padding : 32;
        var zx = Math.max(120, vw - pad * 2) / Math.max(1, bounds.width);
        var zy = Math.max(120, vh - pad * 2) / Math.max(1, bounds.height);
        var z = clampZoom(Math.min(zx, zy));
        var cx = (bounds.minX + bounds.maxX) / 2;
        var cy = (bounds.minY + bounds.maxY) / 2;
        state.zoom = z;
        state.x = vw / 2 - cx * z;
        state.y = vh / 2 - cy * z;
        emit();
      },
      focusPoint: function (wx, wy, vw, vh, targetZoom) {
        var z = typeof targetZoom === "number" ? clampZoom(targetZoom) : clampZoom(Math.max(state.zoom, 1.1));
        state.zoom = z;
        state.x = vw / 2 - wx * z;
        state.y = vh / 2 - wy * z;
        emit();
      },
      getTransformCSS: function () {
        return "translate(" + state.x.toFixed(1) + "px, " + state.y.toFixed(1) + "px) scale(" + state.zoom.toFixed(3) + ")";
      }
    };
  }

  function createLayerState(initial) {
    var layers = { agents: true, equipment: true, flows: true, bubbles: true };
    if (initial) Object.keys(initial).forEach(function (k) { layers[k] = Boolean(initial[k]); });
    return {
      getAll: function () { return Object.assign({}, layers); },
      isVisible: function (name) { return Boolean(layers[name]); },
      set: function (name, val) { layers[name] = Boolean(val); return layers[name]; },
      toggle: function (name) { layers[name] = !layers[name]; return layers[name]; }
    };
  }

  function createRetroDioramaAudio() {
    var ctx = null;
    var muted = true;

    function ensureContext() {
      if (ctx) return ctx;
      var AudioCtx = globalScope.AudioContext || globalScope.webkitAudioContext;
      if (!AudioCtx) return null;
      try { ctx = new AudioCtx(); } catch (_err) { ctx = null; }
      return ctx;
    }

    function unlock() {
      var c = ensureContext();
      if (c && c.state === "suspended" && typeof c.resume === "function") {
        try { c.resume(); } catch (_err) {}
      }
    }

    function playTone(opts) {
      if (muted) return false;
      var c = ensureContext();
      if (!c) return false;
      if (c.state === "suspended") unlock();
      var now = c.currentTime + (opts.delay || 0);
      var dur = Math.max(0.06, opts.duration || 0.12);
      var fade = 0.03;
      var osc = c.createOscillator();
      var gain = c.createGain();
      osc.type = opts.type || "triangle";
      osc.frequency.setValueAtTime(opts.freqStart || 440, now);
      if (opts.freqEnd) osc.frequency.exponentialRampToValueAtTime(Math.max(40, opts.freqEnd), now + dur);
      var peak = typeof opts.gain === "number" ? opts.gain : 0.08;
      gain.gain.setValueAtTime(0.0001, now);
      gain.gain.linearRampToValueAtTime(peak, now + Math.min(fade, dur * 0.4));
      gain.gain.setValueAtTime(peak, now + Math.max(fade, dur - fade));
      gain.gain.linearRampToValueAtTime(0.0001, now + dur);
      osc.connect(gain);
      gain.connect(c.destination);
      osc.start(now);
      osc.stop(now + dur + 0.01);
      return true;
    }

    return {
      isMuted: function () { return muted; },
      setMuted: function (next) { muted = Boolean(next); if (!muted) unlock(); return muted; },
      toggleMute: function () { muted = !muted; if (!muted) unlock(); return muted; },
      unlock: unlock,
      play: function (soundName) {
        if (muted) return false;
        switch (soundName) {
          case "click_tile":
            return playTone({ type: "triangle", freqStart: 520, freqEnd: 340, duration: 0.08, gain: 0.06 });
          case "place_item":
            playTone({ type: "triangle", freqStart: 392, freqEnd: 523, duration: 0.09, gain: 0.08 });
            return playTone({ type: "sine", freqStart: 587, freqEnd: 784, duration: 0.11, delay: 0.06, gain: 0.07 });
          case "remove_item":
            return playTone({ type: "triangle", freqStart: 360, freqEnd: 180, duration: 0.1, gain: 0.07 });
          case "stamp_ok":
            playTone({ type: "triangle", freqStart: 200, freqEnd: 110, duration: 0.09, gain: 0.09 });
            return playTone({ type: "sine", freqStart: 659, freqEnd: 1046, duration: 0.16, delay: 0.06, gain: 0.07 });
          case "stamp_fail":
            return playTone({ type: "sawtooth", freqStart: 220, freqEnd: 110, duration: 0.16, gain: 0.07 });
          case "alert_siren":
            playTone({ type: "sine", freqStart: 700, freqEnd: 500, duration: 0.12, gain: 0.06 });
            return playTone({ type: "sine", freqStart: 500, freqEnd: 700, duration: 0.12, delay: 0.13, gain: 0.06 });
          default:
            return false;
        }
      }
    };
  }

  var api = {
    version: "2.0.0",
    DEFAULT_OPTS: DEFAULT_OPTS,
    project: project,
    unproject: unproject,
    screenToGridTile: screenToGridTile,
    shadeHex: shadeHex,
    drawIsoBox: drawIsoBox,
    findPathAStar: findPathAStar,
    projectRect: projectRect,
    projectRoomBox: projectRoomBox,
    computeStageBounds: computeStageBounds,
    buildArcPath: buildArcPath,
    createCameraController: createCameraController,
    createLayerState: createLayerState,
    createRetroDioramaAudio: createRetroDioramaAudio
  };

  if (typeof module !== "undefined" && module.exports) {
    module.exports = api;
  }
  if (globalScope) {
    globalScope.JHJ_ISO_ENGINE = api;
  }
})(typeof window !== "undefined" ? window : globalThis);
