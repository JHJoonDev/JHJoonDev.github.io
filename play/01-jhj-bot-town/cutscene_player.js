/* ==========================================================================
   JHJ Bot Town — Zero-CDN Silent-Loop Cinematic Cutscene Card & Modal Player
   3 Scenes: opening_morning · churu_break · sprint_finale
   Features: autoplay muted loop playsinline · [건너뛰기 Esc] · reduced-motion
   Zero external URLs · Pure DOM API · Works offline over file://
   ========================================================================== */

(function (global) {
  "use strict";

  var CUTSCENE_DEFS = [
    {
      id: "opening_morning",
      shortLabel: "01 출근 오프닝",
      badge: "아침 햇살 오프닝",
      title: "아침 햇살 고양이 연구소 출근 오프닝",
      caption: "따스한 아침 햇살이 쏟아지는 JHJ 냥이 사옥. 12마리 고양이 사원들이 캣푸치노 향기와 함께 즐거운 하루를 시작합니다.",
      theme: "morning",
      sprites: ["cat_serverbot_walk", "cat_toybot_work", "cat_ideabot_walk", "prop_espresso", "prop_desk"]
    },
    {
      id: "churu_break",
      shortLabel: "02 츄르 타임",
      badge: "평화 휴식 루프",
      title: "츄르 브레이크 타임 평화 루프",
      caption: "중앙 캣카페 라운지에 모인 고양이 사원들이 황금 츄르와 따끈한 피에로기를 나누며 여유로운 휴식을 만끽합니다.",
      theme: "churu",
      sprites: ["cat_toybot_walk", "cat_contentbot_work", "cat_medbot_walk", "prop_pierogi_table", "prop_cat_tower"]
    },
    {
      id: "sprint_finale",
      shortLabel: "03 완주 피날레",
      badge: "스프린트 축배",
      title: "전 에이전트 스프린트 완주 축배 피날레",
      caption: "긴급 마감과 품질 발도장 검사를 완벽히 마친 12마리 고양이 사원들이 황금 냥트로피 아래 모여 완주 축배를 듭니다.",
      theme: "finale",
      sprites: ["cat_verifybot_work", "cat_scoutbot_walk", "cat_toybot_work", "prop_trophy", "prop_arcade"]
    }
  ];

  var CUTSCENE_MAP = {};
  CUTSCENE_DEFS.forEach(function (c) {
    CUTSCENE_MAP[c.id] = c;
  });

  function isReducedMotion(win) {
    var targetWin = win || global;
    try {
      return Boolean(
        targetWin &&
        typeof targetWin.matchMedia === "function" &&
        targetWin.matchMedia("(prefers-reduced-motion: reduce)").matches
      );
    } catch (_err) {
      return false;
    }
  }

  function getCutsceneDef(id) {
    return CUTSCENE_MAP[id] || CUTSCENE_DEFS[0];
  }

  function getAssetEntry(id, customAssets) {
    var reg = customAssets || (global && global.JHJ_CUTSCENE_ASSETS) || {};
    var cuts = reg && reg.cuts ? reg.cuts : {};
    return cuts[id] || null;
  }

  function isSafeMediaDataUri(uri, prefix) {
    if (typeof uri !== "string" || !uri) return false;
    if (uri.indexOf(prefix) === 0) return true;
    if (/^(?:https?:|\/\/|javascript:|vbscript:)/i.test(uri)) return false;
    if (uri.indexOf("..") !== -1 && uri.indexOf("../assets/flow_media/") !== 0) return false;
    return uri.indexOf("../assets/flow_media/") === 0 || uri.indexOf("./assets/flow_media/") === 0 || uri.indexOf("assets/flow_media/") === 0;
  }

  function resolveMediaMode(cutId, reducedMotion, customAssets) {
    var entry = getAssetEntry(cutId, customAssets);
    var hasVideo = Boolean(entry && isSafeMediaDataUri(entry.videoSrc, "data:video/"));
    if (reducedMotion) {
      return "poster-reduced-motion";
    }
    if (hasVideo) {
      return "video";
    }
    return "poster-still";
  }

  /* ------------------------------------------------------------------------
     Offline Canvas Poster Generator (Uses real Nano Banana 3 sprites, 0 HTTP)
     ------------------------------------------------------------------------ */
  var posterCache = {};

  function drawRoundedRect(ctx, x, y, w, h, r) {
    ctx.beginPath();
    ctx.moveTo(x + r, y);
    ctx.lineTo(x + w - r, y);
    ctx.quadraticCurveTo(x + w, y, x + w, y + r);
    ctx.lineTo(x + w, y + h - r);
    ctx.quadraticCurveTo(x + w, y + h, x + w - r, y + h);
    ctx.lineTo(x + r, y + h);
    ctx.quadraticCurveTo(x, y + h, x, y + h - r);
    ctx.lineTo(x, y + r);
    ctx.quadraticCurveTo(x, y, x + r, y);
    ctx.closePath();
  }

  function renderFallbackPosterDataUrl(def, getSpriteFn) {
    if (posterCache[def.id]) return posterCache[def.id];
    if (typeof document === "undefined") return "";
    var canvas = document.createElement("canvas");
    canvas.width = 640;
    canvas.height = 360;
    var ctx = canvas.getContext("2d");
    if (!ctx) return "";

    // Warm Cat Office palette (zero purple gradients!)
    var grad = ctx.createLinearGradient(0, 0, 640, 360);
    if (def.theme === "morning") {
      grad.addColorStop(0, "#fff4d6");
      grad.addColorStop(0.55, "#fde6ba");
      grad.addColorStop(1, "#f6d29e");
    } else if (def.theme === "churu") {
      grad.addColorStop(0, "#e6fbf2");
      grad.addColorStop(0.55, "#fff4df");
      grad.addColorStop(1, "#fed7aa");
    } else {
      grad.addColorStop(0, "#fef3c7");
      grad.addColorStop(0.5, "#fde68a");
      grad.addColorStop(1, "#bae6fd");
    }
    ctx.fillStyle = grad;
    ctx.fillRect(0, 0, 640, 360);

    // Sunbeam stripes
    ctx.save();
    ctx.fillStyle = "rgba(255, 255, 255, 0.34)";
    for (var s = 0; s < 3; s += 1) {
      ctx.beginPath();
      ctx.moveTo(70 + s * 190, 0);
      ctx.lineTo(155 + s * 190, 0);
      ctx.lineTo(75 + s * 190, 360);
      ctx.lineTo(-10 + s * 190, 360);
      ctx.closePath();
      ctx.fill();
    }
    ctx.restore();

    // Cozy honey-oak floor strip
    ctx.fillStyle = "#e7c391";
    ctx.fillRect(0, 238, 640, 122);
    ctx.strokeStyle = "#b98d59";
    ctx.lineWidth = 2;
    ctx.beginPath();
    ctx.moveTo(0, 238);
    ctx.lineTo(640, 238);
    ctx.stroke();

    // Isometric floor tiles accent
    ctx.strokeStyle = "rgba(139, 98, 57, 0.22)";
    ctx.lineWidth = 1.5;
    for (var tx = -40; tx < 720; tx += 64) {
      ctx.beginPath();
      ctx.moveTo(tx, 238);
      ctx.lineTo(tx - 48, 360);
      ctx.stroke();
    }

    // Window pane frame on upper wall
    ctx.fillStyle = "#fffdf7";
    ctx.strokeStyle = "#5c4332";
    ctx.lineWidth = 3;
    drawRoundedRect(ctx, 210, 26, 220, 114, 14);
    ctx.fill();
    ctx.stroke();
    ctx.fillStyle = def.theme === "finale" ? "#fef08a" : "#bae6fd";
    drawRoundedRect(ctx, 222, 38, 196, 90, 8);
    ctx.fill();
    ctx.strokeStyle = "#5c4332";
    ctx.lineWidth = 2.5;
    ctx.beginPath();
    ctx.moveTo(320, 38);
    ctx.lineTo(320, 128);
    ctx.moveTo(222, 83);
    ctx.lineTo(418, 83);
    ctx.stroke();

    // Draw real Nano Banana 3 sprites if loaded
    var placements = [
      { idx: 3, x: 96, y: 205, size: 112 },
      { idx: 4, x: 542, y: 205, size: 112 },
      { idx: 0, x: 205, y: 244, size: 108 },
      { idx: 1, x: 320, y: 256, size: 118 },
      { idx: 2, x: 435, y: 244, size: 108 }
    ];
    placements.forEach(function (pl) {
      var spKey = def.sprites[pl.idx];
      var im = typeof getSpriteFn === "function" ? getSpriteFn(spKey) : null;
      ctx.fillStyle = "rgba(92, 67, 50, 0.16)";
      ctx.beginPath();
      ctx.ellipse(pl.x, pl.y + pl.size * 0.36, pl.size * 0.36, pl.size * 0.12, 0, 0, Math.PI * 2);
      ctx.fill();
      if (im) {
        ctx.drawImage(im, pl.x - pl.size / 2, pl.y - pl.size / 2, pl.size, pl.size);
      }
    });

    // Subtle celebration sparks for finale or floating hearts for churu
    if (def.theme === "finale") {
      var confColors = ["#f59e0b", "#10b981", "#38bdf8", "#fb7185"];
      for (var c = 0; c < 18; c += 1) {
        ctx.fillStyle = confColors[c % confColors.length];
        var cx = 36 + ((c * 37) % 568);
        var cy = 24 + ((c * 29) % 130);
        ctx.fillRect(cx, cy, 10, 5);
      }
    }

    // Bottom subtle letterbox vignette
    var botGrad = ctx.createLinearGradient(0, 290, 0, 360);
    botGrad.addColorStop(0, "rgba(74, 51, 36, 0)");
    botGrad.addColorStop(1, "rgba(74, 51, 36, 0.32)");
    ctx.fillStyle = botGrad;
    ctx.fillRect(0, 290, 640, 70);

    try {
      var dataUrl = canvas.toDataURL("image/png");
      if (typeof getSpriteFn === "function" && getSpriteFn(def.sprites[0])) {
        posterCache[def.id] = dataUrl;
      }
      return dataUrl;
    } catch (_err) {
      return "";
    }
  }

  function createController(options) {
    var opts = options || {};
    var getSpriteFn = opts.getSprite;
    var onStateChange = typeof opts.onStateChange === "function" ? opts.onStateChange : function () {};

    var ctrlState = {
      activeId: "opening_morning",
      modalOpen: false,
      dockVisible: false,
      dismissed: false
    };

    var els = {
      dock: document.getElementById("cutsceneDock"),
      modalBackdrop: document.getElementById("cutsceneModalBackdrop")
    };

    function createMediaElement(def, reduced) {
      var entry = getAssetEntry(def.id);
      var mode = resolveMediaMode(def.id, reduced);
      var posterUrl =
        entry && isSafeMediaDataUri(entry.posterSrc, "data:image/")
          ? entry.posterSrc
          : renderFallbackPosterDataUrl(def, getSpriteFn);

      var wrap = document.createElement("div");
      wrap.className = "cutscene-stage-16x9";
      wrap.setAttribute("data-media-mode", mode);
      wrap.setAttribute("data-cutscene-id", def.id);

      function buildPosterImg() {
        var img = document.createElement("img");
        img.className = "cutscene-poster";
        img.alt = def.title;
        if (posterUrl) img.src = posterUrl;
        return img;
      }

      if (mode === "video") {
        var video = document.createElement("video");
        video.className = "cutscene-video";
        video.setAttribute("autoplay", "");
        video.setAttribute("muted", "");
        video.setAttribute("loop", "");
        video.setAttribute("playsinline", "");
        video.setAttribute("preload", "none");
        video.autoplay = true;
        video.muted = true;
        video.loop = true;
        video.playsInline = true;
        video.preload = "none";
        if (posterUrl) video.poster = posterUrl;
        video.src = entry.videoSrc;
        video.setAttribute("aria-label", def.title);
        video.addEventListener("error", function () {
          wrap.setAttribute("data-media-mode", "poster-still");
          wrap.replaceChildren(buildPosterImg());
        });
        wrap.appendChild(video);
        if (typeof IntersectionObserver === "function") {
          var io = new IntersectionObserver(
            function (entries) {
              entries.forEach(function (ent) {
                if (!video.isConnected) {
                  io.disconnect();
                  return;
                }
                if (!ent.isIntersecting || document.hidden || isReducedMotion()) {
                  try { video.pause(); } catch (_e) {}
                  wrap.setAttribute("data-video-paused-offscreen", "true");
                } else {
                  wrap.setAttribute("data-video-paused-offscreen", "false");
                  try {
                    var pr = video.play();
                    if (pr && typeof pr.catch === "function") pr.catch(function () {});
                  } catch (_e) {}
                }
              });
            },
            { threshold: 0.1 }
          );
          io.observe(wrap);
        }
        try {
          var p = video.play();
          if (p && typeof p.catch === "function") p.catch(function () {});
        } catch (_err) {
          // Ignore autoplay policy rejections in strict environments
        }
      } else {
        wrap.appendChild(buildPosterImg());
      }

      var pill = document.createElement("span");
      pill.className = "cutscene-mode-pill";
      if (mode === "poster-reduced-motion") {
        pill.textContent = "정지 포스터 모드";
      } else if (mode === "video") {
        pill.textContent = "무음 루프 재생";
      } else {
        pill.textContent = "시네마 스틸";
      }
      wrap.appendChild(pill);
      return wrap;
    }

    function buildReelButtons(currentId, isModal) {
      var reel = document.createElement("div");
      reel.className = "cutscene-reel";
      reel.setAttribute("role", "tablist");
      reel.setAttribute("aria-label", "사옥 시네마 장면 선택");
      CUTSCENE_DEFS.forEach(function (c) {
        var btn = document.createElement("button");
        btn.type = "button";
        btn.className = "cutscene-reel-btn" + (c.id === currentId ? " is-active" : "");
        btn.textContent = c.shortLabel;
        btn.setAttribute("aria-selected", c.id === currentId ? "true" : "false");
        btn.setAttribute("data-cutscene-select", c.id);
        btn.onclick = function () {
          ctrlState.activeId = c.id;
          if (isModal) ctrlState.modalOpen = true;
          else ctrlState.dockVisible = true;
          render();
          onStateChange(getState());
        };
        reel.appendChild(btn);
      });
      return reel;
    }

    function renderDock() {
      if (!els.dock) return;
      if (!ctrlState.dockVisible || ctrlState.modalOpen) {
        els.dock.classList.add("hidden");
        els.dock.replaceChildren();
        return;
      }
      var def = getCutsceneDef(ctrlState.activeId);
      var reduced = isReducedMotion();

      var head = document.createElement("div");
      head.className = "cutscene-dock-head";

      var badge = document.createElement("span");
      badge.className = "cutscene-badge";
      badge.textContent = "🎬 " + def.badge;

      var actions = document.createElement("div");
      actions.className = "cutscene-dock-actions";

      var expandBtn = document.createElement("button");
      expandBtn.type = "button";
      expandBtn.className = "cutscene-mini-btn";
      expandBtn.id = "btnCutsceneExpand";
      expandBtn.textContent = "크게 보기";
      expandBtn.onclick = function () {
        openModal(ctrlState.activeId);
      };

      var skipBtn = document.createElement("button");
      skipBtn.type = "button";
      skipBtn.className = "cutscene-mini-btn cutscene-skip-btn";
      skipBtn.id = "btnCutsceneDockSkip";
      var dockSkipLabel = document.createElement("span");
      dockSkipLabel.textContent = "건너뛰기";
      var dockSkipKbd = document.createElement("span");
      dockSkipKbd.className = "kbd-hint";
      dockSkipKbd.textContent = " (Esc)";
      skipBtn.appendChild(dockSkipLabel);
      skipBtn.appendChild(dockSkipKbd);
      skipBtn.onclick = function () {
        dismissAll();
      };

      actions.appendChild(expandBtn);
      actions.appendChild(skipBtn);
      head.appendChild(badge);
      head.appendChild(actions);

      var title = document.createElement("strong");
      title.className = "cutscene-dock-title";
      title.textContent = def.title;

      var caption = document.createElement("p");
      caption.className = "cutscene-dock-caption";
      caption.textContent = def.caption;

      els.dock.replaceChildren(
        head,
        createMediaElement(def, reduced),
        title,
        caption,
        buildReelButtons(def.id, false)
      );
      els.dock.classList.remove("hidden");
    }

    function renderModal() {
      if (!els.modalBackdrop) return;
      if (!ctrlState.modalOpen) {
        els.modalBackdrop.classList.add("hidden");
        els.modalBackdrop.replaceChildren();
        return;
      }
      var def = getCutsceneDef(ctrlState.activeId);
      var reduced = isReducedMotion();

      var dialog = document.createElement("div");
      dialog.className = "cutscene-modal";
      dialog.setAttribute("role", "dialog");
      dialog.setAttribute("aria-modal", "true");
      dialog.setAttribute("aria-label", def.title);
      dialog.setAttribute("data-testid", "cutscene-modal");

      var head = document.createElement("div");
      head.className = "cutscene-modal-head";

      var topRow = document.createElement("div");
      topRow.className = "cutscene-modal-toprow";

      var badge = document.createElement("span");
      badge.className = "cutscene-badge";
      badge.textContent = "🎬 " + def.badge;

      var skipBtn = document.createElement("button");
      skipBtn.type = "button";
      skipBtn.className = "hud-btn cutscene-skip-btn";
      skipBtn.id = "btnCutsceneSkip";
      skipBtn.setAttribute("data-testid", "cutscene-skip-btn");
      var modalSkipLabel = document.createElement("span");
      modalSkipLabel.textContent = "건너뛰기";
      var modalSkipKbd = document.createElement("span");
      modalSkipKbd.className = "kbd-hint";
      modalSkipKbd.textContent = " (Esc)";
      skipBtn.appendChild(modalSkipLabel);
      skipBtn.appendChild(modalSkipKbd);
      skipBtn.onclick = function () {
        dismissAll();
      };

      topRow.appendChild(badge);
      topRow.appendChild(skipBtn);

      var h2 = document.createElement("h2");
      h2.className = "cutscene-modal-title";
      h2.textContent = def.title;

      head.appendChild(topRow);
      head.appendChild(h2);

      var caption = document.createElement("p");
      caption.className = "cutscene-modal-caption";
      caption.textContent = def.caption;

      dialog.appendChild(head);
      dialog.appendChild(createMediaElement(def, reduced));
      dialog.appendChild(caption);
      dialog.appendChild(buildReelButtons(def.id, true));

      els.modalBackdrop.onclick = function (evt) {
        if (evt.target === els.modalBackdrop) {
          dismissAll();
        }
      };

      els.modalBackdrop.replaceChildren(dialog);
      els.modalBackdrop.classList.remove("hidden");
    }

    function render() {
      renderDock();
      renderModal();
    }

    function openModal(id) {
      if (id && CUTSCENE_MAP[id]) ctrlState.activeId = id;
      ctrlState.modalOpen = true;
      ctrlState.dockVisible = false;
      ctrlState.dismissed = false;
      render();
      onStateChange(getState());
    }

    function cueDock(id) {
      if (id && CUTSCENE_MAP[id]) ctrlState.activeId = id;
      if (typeof window !== "undefined" && (window.innerWidth <= 768 || (window.parent && window.parent !== window))) {
        // Keep 360x800 mobile canvas spacious; update active scene for modal
        ctrlState.dockVisible = false;
        render();
        onStateChange(getState());
        return;
      }
      ctrlState.dockVisible = true;
      ctrlState.dismissed = false;
      render();
      onStateChange(getState());
    }

    function hideDockForOverlay() {
      if (ctrlState.dockVisible) {
        ctrlState.dockVisible = false;
        render();
      }
    }

    function dismissAll() {
      var wasOpen = ctrlState.modalOpen || ctrlState.dockVisible;
      ctrlState.modalOpen = false;
      ctrlState.dockVisible = false;
      ctrlState.dismissed = true;
      render();
      if (wasOpen) onStateChange(getState());
      return wasOpen;
    }

    function getState() {
      var reduced = isReducedMotion();
      return {
        activeId: ctrlState.activeId,
        modalOpen: ctrlState.modalOpen,
        dockVisible: ctrlState.dockVisible,
        dismissed: ctrlState.dismissed,
        reducedMotion: reduced,
        mediaMode: resolveMediaMode(ctrlState.activeId, reduced),
        cutIds: CUTSCENE_DEFS.map(function (c) { return c.id; })
      };
    }

    return {
      openModal: openModal,
      cueDock: cueDock,
      hideDockForOverlay: hideDockForOverlay,
      dismissAll: dismissAll,
      getState: getState,
      render: render
    };
  }

  if (typeof document !== "undefined" && typeof document.addEventListener === "function") {
    document.addEventListener("visibilitychange", function () {
      if (!document.hidden) return;
      document.querySelectorAll(".cutscene-video").forEach(function (v) {
        try { v.pause(); } catch (_e) {}
      });
    });
  }

  var api = {
    CUTSCENE_DEFS: CUTSCENE_DEFS,
    getCutsceneDef: getCutsceneDef,
    isReducedMotion: isReducedMotion,
    resolveMediaMode: resolveMediaMode,
    createController: createController
  };

  if (typeof module !== "undefined" && module.exports) {
    module.exports = api;
  }
  if (global) {
    global.JHJ_CUTSCENE_PLAYER = api;
  }
})(typeof window !== "undefined" ? window : globalThis);
