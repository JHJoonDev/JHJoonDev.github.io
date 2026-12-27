/* Zero-CDN UI interactions: theme toggle, category filter, stage focus, link copy */
(function () {
  "use strict";

  var THEME_KEY = "jhjoon_blog_theme";

  function resolveInitialTheme() {
    try {
      var saved = window.localStorage.getItem(THEME_KEY);
      if (saved === "light" || saved === "dark") {
        return saved;
      }
    } catch (_) {
      // Ignore storage access restrictions
    }
    if (window.matchMedia && window.matchMedia("(prefers-color-scheme: dark)").matches) {
      return "dark";
    }
    return "light";
  }

  function syncToyStageTheme(theme) {
    var frame = document.getElementById("toyStageFrame");
    if (!frame || !frame.contentWindow) {
      return;
    }
    var origin = window.location.origin;
    if (!origin || origin === "null") {
      return;
    }
    try {
      var normalized = theme === "dark" ? "dark" : "light";
      frame.contentWindow.postMessage(
        { type: "jhjoon-blog-theme", theme: normalized },
        origin
      );
      frame.contentWindow.postMessage(
        { type: "lcms-detective-sync", theme: normalized },
        origin
      );
    } catch (_) {
      // Ignore postMessage errors before iframe finishes loading
    }
  }

  function applyTheme(theme) {
    document.documentElement.setAttribute("data-theme", theme);
    var btn = document.getElementById("themeToggle");
    if (btn) {
      var isDark = theme === "dark";
      btn.setAttribute("aria-pressed", isDark ? "true" : "false");
      btn.textContent = isDark ? "라이트 모드" : "다크 모드";
    }
    syncToyStageTheme(theme);
  }

  function bindToyThemeSync() {
    var frame = document.getElementById("toyStageFrame");
    if (!frame) {
      return;
    }
    var pushCurrent = function () {
      var current = document.documentElement.getAttribute("data-theme") || "light";
      syncToyStageTheme(current);
    };
    frame.addEventListener("load", pushCurrent);
    window.addEventListener("message", function (event) {
      if (event.origin !== window.location.origin) {
        return;
      }
      if (!event.data || typeof event.data !== "object") {
        return;
      }
      if (event.data.type === "jhjoon-toy-ready") {
        pushCurrent();
      } else if (event.data.type === "jhjoon-toy-height" && typeof event.data.height === "number") {
        var vp = frame.parentElement;
        if (vp && vp.classList && vp.classList.contains("stage-viewport")) {
          var clamped = Math.max(580, Math.min(2400, Math.ceil(event.data.height) + 24));
          vp.style.height = clamped + "px";
          vp.style.minHeight = clamped + "px";
        }
      }
    });
  }

  function bindHeroMotionToggle() {
    var video = document.getElementById("heroLabVideo");
    var toggleBtn = document.getElementById("heroMotionToggle");
    var frameEl = video ? video.closest(".hero-cinema-frame") : null;
    if (!video || !toggleBtn || !frameEl) {
      return;
    }

    var reducedMq = window.matchMedia ? window.matchMedia("(prefers-reduced-motion: reduce)") : null;

    function updateUi(paused, showPoster) {
      toggleBtn.setAttribute("aria-pressed", paused ? "true" : "false");
      toggleBtn.setAttribute("aria-label", paused ? "배경 모션 재생" : "배경 모션 일시정지");
      toggleBtn.textContent = paused ? "▶ 모션" : "⏸ 모션";
      frameEl.classList.toggle("is-motion-paused", paused);
      frameEl.classList.toggle("is-reduced-motion", Boolean(showPoster));
    }

    function pauseMotion(showPoster) {
      try {
        video.pause();
      } catch (_) {
        // Ignore pause errors
      }
      updateUi(true, showPoster);
    }

    function playMotion() {
      updateUi(false, false);
      try {
        var playPromise = video.play();
        if (playPromise && typeof playPromise.catch === "function") {
          playPromise.catch(function () {
            updateUi(true, true);
          });
        }
      } catch (_) {
        updateUi(true, true);
      }
    }

    if (reducedMq && reducedMq.matches) {
      pauseMotion(true);
    } else {
      playMotion();
    }

    if (reducedMq && typeof reducedMq.addEventListener === "function") {
      reducedMq.addEventListener("change", function (e) {
        if (e.matches) {
          pauseMotion(true);
        } else {
          playMotion();
        }
      });
    }

    // Offscreen: stop decoding/painting the looping hero video while it is
    // scrolled out of view, and resume only if the visitor had not paused it.
    if ("IntersectionObserver" in window) {
      var heroObserver = new IntersectionObserver(function (entries) {
        var onScreen = entries.some(function (entry) { return entry.isIntersecting; });
        if (!onScreen) {
          if (!video.paused) {
            try {
              video.pause();
            } catch (_) {
              // Ignore pause errors
            }
          }
        } else if (!frameEl.classList.contains("is-motion-paused") && video.paused) {
          try {
            var resume = video.play();
            if (resume && typeof resume.catch === "function") {
              resume.catch(function () {});
            }
          } catch (_) {
            // Ignore play errors
          }
        }
      }, { threshold: 0 });
      heroObserver.observe(frameEl);
    }

    toggleBtn.addEventListener("click", function () {
      if (video.paused || frameEl.classList.contains("is-motion-paused")) {
        playMotion();
      } else {
        pauseMotion(false);
      }
    });
  }

  function bindThemeToggle() {
    applyTheme(resolveInitialTheme());
    var btn = document.getElementById("themeToggle");
    if (!btn) {
      return;
    }
    btn.addEventListener("click", function () {
      var current = document.documentElement.getAttribute("data-theme") || "light";
      var next = current === "dark" ? "light" : "dark";
      applyTheme(next);
      try {
        window.localStorage.setItem(THEME_KEY, next);
      } catch (_) {
        // Ignore storage write errors
      }
    });
  }

  function bindCategoryFilters() {
    var chips = document.querySelectorAll(".filter-chip[data-category]");
    if (!chips.length) {
      return;
    }
    var items = document.querySelectorAll(".post-filter-item");
    var emptyEl = document.getElementById("emptyCategoryState");

    function applyCategory(catId) {
      var visibleCount = 0;
      items.forEach(function (item) {
        var raw = item.getAttribute("data-categories") || "";
        var list = raw.split(",").map(function (s) { return s.trim(); }).filter(Boolean);
        var match = catId === "all" || list.indexOf(catId) !== -1;
        if (match) {
          item.classList.remove("hidden");
          visibleCount += 1;
        } else {
          item.classList.add("hidden");
        }
      });
      if (emptyEl) {
        if (visibleCount === 0) {
          emptyEl.classList.remove("hidden");
        } else {
          emptyEl.classList.add("hidden");
        }
      }
      chips.forEach(function (chip) {
        chip.setAttribute("aria-pressed", chip.getAttribute("data-category") === catId ? "true" : "false");
      });
    }

    chips.forEach(function (chip) {
      chip.addEventListener("click", function () {
        applyCategory(chip.getAttribute("data-category") || "all");
      });
    });
  }

  function bindToyStageFocus() {
    var focusBtn = document.getElementById("btnFocusToy");
    var frame = document.getElementById("toyStageFrame");
    var feedback = document.getElementById("focusFeedback");
    if (!focusBtn || !frame) {
      return;
    }
    focusBtn.addEventListener("click", function () {
      try {
        frame.focus();
        if (frame.contentWindow) {
          frame.contentWindow.focus();
        }
      } catch (_) {
        // Fallback already focused iframe element
      }
      if (feedback) {
        feedback.textContent = "키보드 포커스 연결됨";
        window.setTimeout(function () {
          feedback.textContent = "";
        }, 2200);
      }
    });
  }

  function copyText(text) {
    if (navigator.clipboard && navigator.clipboard.writeText) {
      return navigator.clipboard.writeText(text);
    }
    return new Promise(function (resolve, reject) {
      try {
        var area = document.createElement("textarea");
        area.value = text;
        area.setAttribute("readonly", "");
        area.style.position = "fixed";
        area.style.opacity = "0";
        document.body.appendChild(area);
        area.select();
        document.execCommand("copy");
        document.body.removeChild(area);
        resolve();
      } catch (err) {
        reject(err);
      }
    });
  }

  function bindCopyButtons() {
    var buttons = document.querySelectorAll(".btn-copy-link[data-copy-url]");
    buttons.forEach(function (btn) {
      btn.addEventListener("click", function () {
        var url = btn.getAttribute("data-copy-url") || window.location.href;
        var original = btn.getAttribute("data-default-label") || btn.textContent;
        copyText(url).then(function () {
          btn.textContent = "링크 복사됨 ✓";
          window.setTimeout(function () {
            btn.textContent = original;
          }, 2000);
        }).catch(function () {
          btn.textContent = "복사 실패";
          window.setTimeout(function () {
            btn.textContent = original;
          }, 2000);
        });
      });
    });
  }


  function bindHoverCinemagraphs() {
    var cards = document.querySelectorAll("[data-cinema-card]");
    if (!cards.length) {
      return;
    }
    var reducedMq = window.matchMedia ? window.matchMedia("(prefers-reduced-motion: reduce)") : null;
    var isReduced = Boolean(reducedMq && reducedMq.matches);

    function syncReducedState(reduced) {
      isReduced = Boolean(reduced);
      cards.forEach(function (card) {
        var video = card.querySelector(".cinema-video");
        var btn = card.querySelector(".cinema-preview-btn");
        card.setAttribute("data-reduced-motion", isReduced ? "true" : "false");
        if (isReduced && video) {
          try {
            video.pause();
            video.currentTime = 0;
          } catch (_) {
            // Ignore pause errors
          }
          card.setAttribute("data-playing", "false");
          if (btn) {
            btn.setAttribute("aria-pressed", "false");
            btn.textContent = "▶ 프리뷰";
          }
        }
      });
    }

    cards.forEach(function (card) {
      var video = card.querySelector(".cinema-video");
      var btn = card.querySelector(".cinema-preview-btn");
      card.setAttribute("data-playing", "false");
      card.setAttribute("data-reduced-motion", isReduced ? "true" : "false");
      if (!video) {
        return;
      }

      function startPreview(manualOverride) {
        if (isReduced && !manualOverride) {
          return;
        }
        try {
          var p = video.play();
          card.setAttribute("data-playing", "true");
          if (btn) {
            btn.setAttribute("aria-pressed", "true");
            btn.textContent = "⏸ 정지";
          }
          if (p && typeof p.catch === "function") {
            p.catch(function () {
              card.setAttribute("data-playing", "false");
              if (btn) {
                btn.setAttribute("aria-pressed", "false");
                btn.textContent = "▶ 프리뷰";
              }
            });
          }
        } catch (_) {
          card.setAttribute("data-playing", "false");
        }
      }

      function stopPreview() {
        try {
          video.pause();
          video.currentTime = 0;
        } catch (_) {
          // Ignore pause errors
        }
        card.setAttribute("data-playing", "false");
        if (btn) {
          btn.setAttribute("aria-pressed", "false");
          btn.textContent = "▶ 프리뷰";
        }
      }

      card.addEventListener("mouseenter", function () {
        startPreview(false);
      });
      card.addEventListener("mouseleave", function () {
        stopPreview();
      });
      card.addEventListener("focusin", function () {
        startPreview(false);
      });
      card.addEventListener("focusout", function (evt) {
        if (!card.contains(evt.relatedTarget)) {
          stopPreview();
        }
      });
      if (btn) {
        btn.addEventListener("click", function (evt) {
          evt.preventDefault();
          evt.stopPropagation();
          if (card.getAttribute("data-playing") === "true") {
            stopPreview();
          } else {
            startPreview(true);
          }
        });
      }

      if ("IntersectionObserver" in window) {
        var cardObserver = new IntersectionObserver(function (entries) {
          var onScreen = entries.some(function (entry) { return entry.isIntersecting; });
          if (!onScreen && card.getAttribute("data-playing") === "true") {
            stopPreview();
          }
        }, { threshold: 0 });
        cardObserver.observe(card);
      }

      document.addEventListener("visibilitychange", function () {
        if (document.hidden && card.getAttribute("data-playing") === "true") {
          stopPreview();
        }
      });
    });

    if (reducedMq && typeof reducedMq.addEventListener === "function") {
      reducedMq.addEventListener("change", function (e) {
        syncReducedState(e.matches);
      });
    }
  }

  function bindPostHeroMotions() {
    var figures = document.querySelectorAll("[data-post-hero-motion]");
    if (!figures.length) {
      return;
    }
    var reducedMq = window.matchMedia ? window.matchMedia("(prefers-reduced-motion: reduce)") : null;
    function isReduced() {
      return Boolean(reducedMq && reducedMq.matches);
    }

    figures.forEach(function (fig) {
      var frame = fig.querySelector(".post-hero-frame");
      var video = fig.querySelector(".post-hero-video");
      var toggleBtn = fig.querySelector(".post-hero-toggle");
      if (!frame || !video) {
        return;
      }

      var hydrated = false;
      var userPaused = false;
      var inView = false;

      function hydrateSources() {
        if (hydrated) {
          return;
        }
        var sources = video.querySelectorAll("source[data-src]");
        sources.forEach(function (srcEl) {
          var url = srcEl.getAttribute("data-src");
          if (url) {
            srcEl.setAttribute("src", url);
            srcEl.removeAttribute("data-src");
          }
        });
        hydrated = true;
        try {
          video.load();
        } catch (_) {
          // Ignore load errors
        }
      }

      function updateUi(paused, showPoster) {
        frame.classList.toggle("is-motion-paused", Boolean(paused));
        frame.classList.toggle("is-poster-visible", Boolean(showPoster));
        frame.classList.toggle("is-reduced-motion", Boolean(isReduced() && showPoster));
        if (toggleBtn) {
          toggleBtn.setAttribute("aria-pressed", paused ? "true" : "false");
          toggleBtn.setAttribute("aria-label", paused ? "포스트 히어로 모션 재생" : "포스트 히어로 모션 일시정지");
          toggleBtn.textContent = paused ? "▶ 모션" : "⏸ 모션";
        }
      }

      function pauseMotion(showPoster) {
        try {
          video.pause();
        } catch (_) {
          // Ignore pause errors
        }
        updateUi(true, showPoster);
      }

      function playMotion(manualOverride) {
        if (isReduced() && !manualOverride) {
          pauseMotion(true);
          return;
        }
        hydrateSources();
        updateUi(false, !video.readyState || video.readyState < 2);
        try {
          var p = video.play();
          if (p && typeof p.catch === "function") {
            p.catch(function () {
              updateUi(true, true);
            });
          }
        } catch (_) {
          updateUi(true, true);
        }
      }

      video.addEventListener("playing", function () {
        if (!frame.classList.contains("is-motion-paused")) {
          frame.classList.remove("is-poster-visible");
          frame.classList.remove("is-reduced-motion");
        }
      });

      if (isReduced()) {
        pauseMotion(true);
      } else {
        updateUi(false, true);
      }

      if ("IntersectionObserver" in window) {
        var obs = new IntersectionObserver(function (entries) {
          inView = entries.some(function (entry) { return entry.isIntersecting; });
          if (!inView) {
            if (!video.paused) {
              try {
                video.pause();
              } catch (_) {
                // Ignore pause errors
              }
            }
          } else if (!userPaused && !isReduced()) {
            playMotion(false);
          }
        }, { threshold: 0 });
        obs.observe(frame);
      } else if (!isReduced()) {
        inView = true;
        playMotion(false);
      }

      document.addEventListener("visibilitychange", function () {
        if (document.hidden) {
          if (!video.paused) {
            try {
              video.pause();
            } catch (_) {
              // Ignore pause errors
            }
          }
        } else if (inView && !userPaused && !isReduced()) {
          playMotion(false);
        }
      });

      if (reducedMq && typeof reducedMq.addEventListener === "function") {
        reducedMq.addEventListener("change", function (e) {
          if (e.matches) {
            pauseMotion(true);
          } else if (inView && !userPaused) {
            playMotion(false);
          }
        });
      }

      if (toggleBtn) {
        toggleBtn.addEventListener("click", function () {
          if (video.paused || frame.classList.contains("is-motion-paused")) {
            userPaused = false;
            playMotion(true);
          } else {
            userPaused = true;
            pauseMotion(true);
          }
        });
      }
    });
  }

  document.addEventListener("DOMContentLoaded", function () {
    bindThemeToggle();
    bindToyThemeSync();
    bindHeroMotionToggle();
    bindCategoryFilters();
    bindToyStageFocus();
    bindCopyButtons();
    bindHoverCinemagraphs();
    bindPostHeroMotions();
  });
})();
