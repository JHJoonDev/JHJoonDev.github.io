/* Zero-CDN Engineering Showreel chapter switcher & reduced-motion guard */
(function () {
  "use strict";

  function initShowreel() {
    var data = window.JHJ_SHOWREEL_DATA;
    var root = document.getElementById("engineeringShowreel");
    if (!data || !Array.isArray(data.chapters) || !data.chapters.length || !root) {
      return;
    }

    var chapters = data.chapters;
    var byId = {};
    chapters.forEach(function (ch) {
      byId[ch.slotId] = ch;
    });

    var tabs = Array.prototype.slice.call(root.querySelectorAll(".showreel-tab[data-showreel-slot]"));
    var panel = document.getElementById("showreelStagePanel");
    var frame = document.getElementById("showreelFrame");
    var poster = document.getElementById("showreelPoster");
    var video = document.getElementById("showreelVideo");
    var toggleBtn = document.getElementById("showreelMotionToggle");
    var orderEl = document.getElementById("showreelOrder");
    var titleEl = document.getElementById("showreelTitle");
    var subtitleEl = document.getElementById("showreelSubtitle");
    var captionEl = document.getElementById("showreelCaption");

    var reducedMq = window.matchMedia ? window.matchMedia("(prefers-reduced-motion: reduce)") : null;
    function isReduced() {
      return Boolean(reducedMq && reducedMq.matches);
    }

    var userPaused = false;
    var activeId = chapters[0].slotId;

    function updateMotionUi(paused, showPoster) {
      if (!frame || !toggleBtn) {
        return;
      }
      toggleBtn.setAttribute("aria-pressed", paused ? "true" : "false");
      toggleBtn.setAttribute("aria-label", paused ? "쇼릴 모션 재생" : "쇼릴 모션 일시정지");
      toggleBtn.textContent = paused ? "▶ 모션" : "⏸ 모션";
      frame.classList.toggle("is-motion-paused", Boolean(paused));
      frame.classList.toggle("is-reduced-motion", Boolean(showPoster));
    }

    function stopVideo() {
      if (!video) {
        return;
      }
      try {
        video.pause();
      } catch (_) {
        // Ignore pause errors
      }
    }

    function playVideo() {
      if (!video || video.classList.contains("hidden")) {
        return;
      }
      updateMotionUi(false, false);
      try {
        var p = video.play();
        if (p && typeof p.catch === "function") {
          p.catch(function () {
            updateMotionUi(true, true);
          });
        }
      } catch (_) {
        updateMotionUi(true, true);
      }
    }

    function selectChapter(slotId) {
      var ch = byId[slotId];
      if (!ch) {
        return;
      }
      activeId = slotId;

      tabs.forEach(function (tab) {
        var isSel = tab.getAttribute("data-showreel-slot") === slotId;
        tab.setAttribute("aria-selected", isSel ? "true" : "false");
        tab.setAttribute("tabindex", isSel ? "0" : "-1");
        if (isSel && panel) {
          panel.setAttribute("aria-labelledby", tab.id);
        }
      });

      if (orderEl) {
        orderEl.textContent = String(ch.order).padStart(2, "0") + " / " + String(chapters.length).padStart(2, "0");
      }
      if (titleEl) {
        titleEl.textContent = ch.title;
      }
      if (subtitleEl) {
        subtitleEl.textContent = ch.subtitleEn;
      }
      if (captionEl) {
        captionEl.textContent = ch.caption;
      }
      if (poster) {
        poster.src = ch.poster;
        poster.alt = ch.title + " 프리뷰";
      }

      stopVideo();
      if (video) {
        while (video.firstChild) {
          video.removeChild(video.firstChild);
        }
      }

      if (ch.hasVideo && (ch.webm || ch.mp4) && video) {
        video.poster = ch.poster;
        if (ch.webm) {
          var sWebm = document.createElement("source");
          sWebm.src = ch.webm;
          sWebm.type = "video/webm";
          video.appendChild(sWebm);
        }
        if (ch.mp4) {
          var sMp4 = document.createElement("source");
          sMp4.src = ch.mp4;
          sMp4.type = "video/mp4";
          video.appendChild(sMp4);
        }
        video.classList.remove("hidden");
        if (toggleBtn) {
          toggleBtn.classList.remove("hidden");
        }
        video.load();

        if (isReduced() || userPaused) {
          updateMotionUi(true, true);
        } else {
          playVideo();
        }
      } else if (video) {
        video.classList.add("hidden");
        if (toggleBtn) {
          toggleBtn.classList.add("hidden");
        }
        if (frame) {
          frame.classList.add("is-reduced-motion");
        }
      }
    }

    tabs.forEach(function (tab, idx) {
      tab.addEventListener("click", function () {
        selectChapter(tab.getAttribute("data-showreel-slot"));
      });
      tab.addEventListener("keydown", function (evt) {
        if (evt.key === "ArrowRight" || evt.key === "ArrowLeft") {
          evt.preventDefault();
          var delta = evt.key === "ArrowRight" ? 1 : -1;
          var nextTab = tabs[(idx + delta + tabs.length) % tabs.length];
          nextTab.focus();
          selectChapter(nextTab.getAttribute("data-showreel-slot"));
        }
      });
    });

    if (toggleBtn) {
      toggleBtn.addEventListener("click", function () {
        if (!video || video.classList.contains("hidden")) {
          return;
        }
        if (video.paused || frame.classList.contains("is-motion-paused")) {
          userPaused = false;
          playVideo();
        } else {
          userPaused = true;
          stopVideo();
          updateMotionUi(true, true);
        }
      });
    }

    if (reducedMq && typeof reducedMq.addEventListener === "function") {
      reducedMq.addEventListener("change", function (e) {
        if (e.matches) {
          stopVideo();
          updateMotionUi(true, true);
        } else if (!userPaused) {
          selectChapter(activeId);
        }
      });
    }

    selectChapter(activeId);
  }

  document.addEventListener("DOMContentLoaded", initShowreel);
})();
