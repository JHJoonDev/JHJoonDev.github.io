/* Zero-CDN Everyday Molecule Museum interactive search, filter, and native <dialog> cinema player */
(function () {
  "use strict";

  function initMuseum() {
    var data = window.JHJ_MUSEUM_DATA;
    var grid = document.getElementById("museumGrid");
    var dialog = document.getElementById("moleculeDialog");
    if (!data || !Array.isArray(data.exhibits) || !grid || !dialog) {
      return;
    }

    var exhibits = data.exhibits;
    var exhibitById = {};
    exhibits.forEach(function (ex) {
      exhibitById[ex.id] = ex;
    });

    var searchInput = document.getElementById("museumSearch");
    var clearBtn = document.getElementById("museumSearchClear");
    var catChips = Array.prototype.slice.call(document.querySelectorAll(".museum-cat-chip[data-museum-cat]"));
    var cards = Array.prototype.slice.call(grid.querySelectorAll(".museum-card[data-museum-item]"));
    var countEl = document.getElementById("museumCount");
    var emptyEl = document.getElementById("museumEmptyState");
    var resetBtn = document.getElementById("museumResetBtn");

    var dialogCategory = document.getElementById("dialogCategory");
    var dialogOrder = document.getElementById("dialogOrder");
    var dialogTitle = document.getElementById("dialogMoleculeTitle");
    var dialogSubtitleEn = document.getElementById("dialogSubtitleEn");
    var dialogHook = document.getElementById("dialogHook");
    var dialogPoster = document.getElementById("dialogPoster");
    var dialogVideo = document.getElementById("dialogVideo");
    var dialogCinemaFrame = document.getElementById("dialogCinemaFrame");
    var dialogMotionToggle = document.getElementById("dialogMotionToggle");
    var dialogMediaNote = document.getElementById("dialogMediaNote");
    var dialogFocalStat = document.getElementById("dialogFocalStat");
    var dialogFocalLabel = document.getElementById("dialogFocalLabel");
    var dialogFocalVerdict = document.getElementById("dialogFocalVerdict");
    var dialogSteps = document.getElementById("dialogSteps");
    var dialogCompare = document.getElementById("dialogCompare");
    var dialogSources = document.getElementById("dialogSources");
    var dialogDisclaimer = document.getElementById("dialogDisclaimer");
    var dialogCloseBtn = document.getElementById("dialogCloseBtn");
    var dialogPrevBtn = document.getElementById("dialogPrevBtn");
    var dialogNextBtn = document.getElementById("dialogNextBtn");

    var activeCategory = "all";
    var searchTerm = "";
    var currentExhibitId = null;
    var lastTriggerEl = null;

    var reducedMq = window.matchMedia ? window.matchMedia("(prefers-reduced-motion: reduce)") : null;
    function isReducedMotion() {
      return Boolean(reducedMq && reducedMq.matches);
    }

    function getVisibleIds() {
      var ids = [];
      cards.forEach(function (card) {
        if (!card.classList.contains("hidden")) {
          ids.push(card.getAttribute("data-museum-item"));
        }
      });
      return ids;
    }

    function applyFilters() {
      var q = searchTerm.trim().toLowerCase();
      var visible = 0;

      cards.forEach(function (card) {
        var cat = card.getAttribute("data-museum-cat") || "";
        var blob = card.getAttribute("data-search") || "";
        var catMatch = activeCategory === "all" || cat === activeCategory;
        var textMatch = !q || blob.indexOf(q) !== -1;
        if (catMatch && textMatch) {
          card.classList.remove("hidden");
          visible += 1;
        } else {
          card.classList.add("hidden");
        }
      });

      if (countEl) {
        countEl.textContent = "전체 " + exhibits.length + "종 중 " + visible + "종 표시";
      }
      if (emptyEl) {
        if (visible === 0) {
          emptyEl.classList.remove("hidden");
        } else {
          emptyEl.classList.add("hidden");
        }
      }
      if (clearBtn) {
        if (q.length > 0) {
          clearBtn.classList.remove("hidden");
        } else {
          clearBtn.classList.add("hidden");
        }
      }
      catChips.forEach(function (chip) {
        var isActive = chip.getAttribute("data-museum-cat") === activeCategory;
        chip.setAttribute("aria-pressed", isActive ? "true" : "false");
      });
    }

    function updateDialogMotionUi(paused, showPoster) {
      if (!dialogMotionToggle || !dialogCinemaFrame) {
        return;
      }
      dialogMotionToggle.setAttribute("aria-pressed", paused ? "true" : "false");
      dialogMotionToggle.setAttribute("aria-label", paused ? "분자 시네마 모션 재생" : "분자 시네마 모션 일시정지");
      dialogMotionToggle.textContent = paused ? "▶ 모션" : "⏸ 모션";
      dialogCinemaFrame.classList.toggle("is-motion-paused", Boolean(paused));
      dialogCinemaFrame.classList.toggle("is-reduced-motion", Boolean(showPoster));
    }

    function stopDialogVideo() {
      if (!dialogVideo) {
        return;
      }
      try {
        dialogVideo.pause();
      } catch (_) {
        // Ignore pause errors
      }
    }

    function populateDialog(ex) {
      currentExhibitId = ex.id;
      dialogCategory.textContent = ex.categoryLabel;
      dialogOrder.textContent = String(ex.order).padStart(2, "0") + " / " + String(exhibits.length).padStart(2, "0");
      dialogTitle.textContent = ex.title;
      dialogSubtitleEn.textContent = ex.subtitleEn;
      dialogHook.textContent = ex.hookQuestion;
      dialogFocalStat.textContent = ex.focalStat;
      dialogFocalLabel.textContent = ex.focalLabel;
      dialogFocalVerdict.textContent = ex.focalVerdict;
      dialogDisclaimer.textContent = data.disclaimerShort;

      dialogPoster.src = ex.poster;
      dialogPoster.alt = ex.title + " 분자 시각화 포스터";

      // Reset video sources cleanly
      stopDialogVideo();
      while (dialogVideo.firstChild) {
        dialogVideo.removeChild(dialogVideo.firstChild);
      }

      if (ex.hasVideo && (ex.webm || ex.mp4)) {
        dialogVideo.poster = ex.poster;
        if (ex.webm) {
          var sWebm = document.createElement("source");
          sWebm.src = ex.webm;
          sWebm.type = "video/webm";
          dialogVideo.appendChild(sWebm);
        }
        if (ex.mp4) {
          var sMp4 = document.createElement("source");
          sMp4.src = ex.mp4;
          sMp4.type = "video/mp4";
          dialogVideo.appendChild(sMp4);
        }
        dialogVideo.classList.remove("hidden");
        dialogMotionToggle.classList.remove("hidden");
        dialogVideo.load();

        if (isReducedMotion()) {
          updateDialogMotionUi(true, true);
          dialogMediaNote.textContent = "모션 감축 설정에 따라 정지 포스터로 표시 중입니다. 필요하면 ▶ 모션 버튼으로 재생할 수 있습니다.";
        } else {
          updateDialogMotionUi(false, false);
          dialogMediaNote.textContent = "무음 3D 분자 모션 루프 재생 중 · ⏸ 모션 버튼으로 일시정지할 수 있습니다.";
          try {
            var p = dialogVideo.play();
            if (p && typeof p.catch === "function") {
              p.catch(function () {
                updateDialogMotionUi(true, true);
              });
            }
          } catch (_) {
            updateDialogMotionUi(true, true);
          }
        }
      } else {
        dialogVideo.classList.add("hidden");
        dialogMotionToggle.classList.add("hidden");
        dialogCinemaFrame.classList.add("is-reduced-motion");
        dialogMediaNote.textContent = "분자 구조 도해 보기 · 3D 시네마 루프 지원 무대";
      }

      // Render 3-step mechanism list safely with textContent
      dialogSteps.textContent = "";
      ex.mechanismSteps.forEach(function (stepText) {
        var li = document.createElement("li");
        li.textContent = stepText;
        dialogSteps.appendChild(li);
      });

      // Render comparison points safely
      dialogCompare.textContent = "";
      (ex.compareItems || []).forEach(function (pair) {
        var row = document.createElement("div");
        row.className = "museum-compare-row";
        var dt = document.createElement("dt");
        dt.textContent = pair.label;
        var dd = document.createElement("dd");
        dd.textContent = pair.value;
        row.appendChild(dt);
        row.appendChild(dd);
        dialogCompare.appendChild(row);
      });

      // Render authoritative PubChem / PMC / NCBI citations safely
      dialogSources.textContent = "";
      (ex.sources || []).forEach(function (src) {
        if (!src || typeof src.url !== "string" || src.url.indexOf("https://") !== 0) {
          return;
        }
        var li = document.createElement("li");
        var a = document.createElement("a");
        a.href = src.url;
        a.target = "_blank";
        a.rel = "noopener noreferrer";
        a.textContent = src.title + " ↗";
        li.appendChild(a);
        dialogSources.appendChild(li);
      });
    }

    function openExhibit(id, triggerEl) {
      var ex = exhibitById[id];
      if (!ex) {
        return;
      }
      if (triggerEl) {
        lastTriggerEl = triggerEl;
      }
      populateDialog(ex);
      if (!dialog.open) {
        if (typeof dialog.showModal === "function") {
          dialog.showModal();
        } else {
          dialog.setAttribute("open", "");
        }
      }
      if (dialogCloseBtn) {
        dialogCloseBtn.focus();
      }
    }

    function stepExhibit(delta) {
      if (!currentExhibitId) {
        return;
      }
      var visible = getVisibleIds();
      var pool = visible.length > 0 ? visible : exhibits.map(function (e) { return e.id; });
      var idx = pool.indexOf(currentExhibitId);
      if (idx === -1) {
        idx = 0;
      }
      var nextIdx = (idx + delta + pool.length) % pool.length;
      var nextEx = exhibitById[pool[nextIdx]];
      if (nextEx) {
        populateDialog(nextEx);
      }
    }

    function closeDialog() {
      stopDialogVideo();
      if (dialog.open && typeof dialog.close === "function") {
        dialog.close();
      } else {
        dialog.removeAttribute("open");
      }
    }

    // Event bindings (delegated & accessible)
    if (searchInput) {
      searchInput.addEventListener("input", function () {
        searchTerm = searchInput.value || "";
        applyFilters();
      });
    }

    if (clearBtn) {
      clearBtn.addEventListener("click", function () {
        searchTerm = "";
        if (searchInput) {
          searchInput.value = "";
          searchInput.focus();
        }
        applyFilters();
      });
    }

    if (resetBtn) {
      resetBtn.addEventListener("click", function () {
        activeCategory = "all";
        searchTerm = "";
        if (searchInput) {
          searchInput.value = "";
        }
        applyFilters();
      });
    }

    catChips.forEach(function (chip) {
      chip.addEventListener("click", function () {
        activeCategory = chip.getAttribute("data-museum-cat") || "all";
        applyFilters();
      });
    });

    grid.addEventListener("click", function (evt) {
      var btn = evt.target.closest("[data-open-exhibit]");
      if (!btn) {
        return;
      }
      openExhibit(btn.getAttribute("data-open-exhibit"), btn);
    });

    if (dialogCloseBtn) {
      dialogCloseBtn.addEventListener("click", closeDialog);
    }
    if (dialogPrevBtn) {
      dialogPrevBtn.addEventListener("click", function () {
        stepExhibit(-1);
      });
    }
    if (dialogNextBtn) {
      dialogNextBtn.addEventListener("click", function () {
        stepExhibit(1);
      });
    }
    if (dialogMotionToggle) {
      dialogMotionToggle.addEventListener("click", function () {
        if (!dialogVideo || dialogVideo.classList.contains("hidden")) {
          return;
        }
        if (dialogVideo.paused || dialogCinemaFrame.classList.contains("is-motion-paused")) {
          updateDialogMotionUi(false, false);
          try {
            var p = dialogVideo.play();
            if (p && typeof p.catch === "function") {
              p.catch(function () {
                updateDialogMotionUi(true, true);
              });
            }
          } catch (_) {
            updateDialogMotionUi(true, true);
          }
        } else {
          stopDialogVideo();
          updateDialogMotionUi(true, false);
        }
      });
    }

    // Backdrop click closes native <dialog>
    dialog.addEventListener("click", function (evt) {
      if (evt.target === dialog) {
        closeDialog();
      }
    });

    dialog.addEventListener("close", function () {
      stopDialogVideo();
      if (lastTriggerEl && typeof lastTriggerEl.focus === "function") {
        lastTriggerEl.focus();
      }
    });

    dialog.addEventListener("keydown", function (evt) {
      if (evt.key === "ArrowLeft") {
        evt.preventDefault();
        stepExhibit(-1);
      } else if (evt.key === "ArrowRight") {
        evt.preventDefault();
        stepExhibit(1);
      }
    });

    applyFilters();
  }

  document.addEventListener("DOMContentLoaded", initMuseum);
})();
