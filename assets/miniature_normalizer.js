/* Zero-CDN Interactive Isometric Store Miniature Normalizer Lab (pure DOM + inline SVG) */
(function () {
  "use strict";

  var SVG_NS = "http://www.w3.org/2000/svg";

  var STORES = [
    {
      id: "butter",
      name: "BUTTER CAT",
      kind: "디저트 카페",
      brandHex: "#E8C44C",
      pastelHex: "#F2F1ED",
      rawBg: "#F7F3E2",
      rawWidthPct: 62,
      rawShiftX: -9,
      rawShiftY: 8,
      signFill: "#2D2D2A",
      awningFill: "#E8C44C"
    },
    {
      id: "forest",
      name: "FOREST ROAST",
      kind: "로스터리 카페",
      brandHex: "#146E46",
      pastelHex: "#EDF2F0",
      rawBg: "#E6EFEA",
      rawWidthPct: 84,
      rawShiftX: 6,
      rawShiftY: -6,
      signFill: "#146E46",
      awningFill: "#2F8A61"
    },
    {
      id: "terra",
      name: "TERRA BAKERY",
      kind: "동네 베이커리",
      brandHex: "#C84B31",
      pastelHex: "#F2EEED",
      rawBg: "#F5E9E5",
      rawWidthPct: 76,
      rawShiftX: -5,
      rawShiftY: 5,
      signFill: "#C84B31",
      awningFill: "#D9745B"
    }
  ];

  function clearNode(node) {
    while (node && node.firstChild) {
      node.removeChild(node.firstChild);
    }
  }

  function svgEl(tag, attrs, text) {
    var node = document.createElementNS(SVG_NS, tag);
    if (attrs) {
      Object.keys(attrs).forEach(function (k) {
        node.setAttribute(k, String(attrs[k]));
      });
    }
    if (text !== undefined && text !== null) {
      node.textContent = String(text);
    }
    return node;
  }

  function el(tag, className, text) {
    var node = document.createElement(tag);
    if (className) {
      node.className = className;
    }
    if (text !== undefined && text !== null) {
      node.textContent = String(text);
    }
    return node;
  }

  function hexToRgb(hex) {
    var clean = hex.replace("#", "");
    return [
      parseInt(clean.slice(0, 2), 16),
      parseInt(clean.slice(2, 4), 16),
      parseInt(clean.slice(4, 6), 16)
    ];
  }

  function rgbToHls(r, g, b) {
    var rn = r / 255;
    var gn = g / 255;
    var bn = b / 255;
    var maxc = Math.max(rn, gn, bn);
    var minc = Math.min(rn, gn, bn);
    var l = (minc + maxc) / 2;
    if (minc === maxc) {
      return [0, l, 0];
    }
    var s = l <= 0.5 ? (maxc - minc) / (maxc + minc) : (maxc - minc) / (2 - maxc - minc);
    var rc = (maxc - rn) / (maxc - minc);
    var gc = (maxc - gn) / (maxc - minc);
    var bc = (maxc - bn) / (maxc - minc);
    var h;
    if (rn === maxc) {
      h = bc - gc;
    } else if (gn === maxc) {
      h = 2 + rc - bc;
    } else {
      h = 4 + gc - rc;
    }
    h = ((h / 6) % 1 + 1) % 1;
    return [h, l, s];
  }

  function hlsToRgb(h, l, s) {
    if (s === 0) {
      var v = Math.round(l * 255);
      return [v, v, v];
    }
    var m2 = l <= 0.5 ? l * (1 + s) : l + s - l * s;
    var m1 = 2 * l - m2;
    function vFn(hue) {
      var hh = ((hue % 1) + 1) % 1;
      if (hh < 1 / 6) return m1 + (m2 - m1) * hh * 6;
      if (hh < 0.5) return m2;
      if (hh < 2 / 3) return m1 + (m2 - m1) * (2 / 3 - hh) * 6;
      return m1;
    }
    return [
      Math.round(vFn(h + 1 / 3) * 255),
      Math.round(vFn(h) * 255),
      Math.round(vFn(h - 1 / 3) * 255)
    ];
  }

  function rgbToHex(rgb) {
    return (
      "#" +
      rgb
        .map(function (n) {
          var s = Math.max(0, Math.min(255, n)).toString(16).toUpperCase();
          return s.length === 1 ? "0" + s : s;
        })
        .join("")
    );
  }

  function computePastelHex(brandHex) {
    var rgb = hexToRgb(brandHex);
    var hls = rgbToHls(rgb[0], rgb[1], rgb[2]);
    var targetS = hls[2] > 0.08 ? 0.17 : 0.0;
    return {
      pastelHex: rgbToHex(hlsToRgb(hls[0], 0.94, targetS)),
      hueDeg: Math.round(hls[0] * 360),
      origSatPct: Math.round(hls[2] * 100),
      targetSatPct: Math.round(targetS * 100)
    };
  }

  function buildStoreSvg(store, normalized, showGuides) {
    var svg = svgEl("svg", {
      viewBox: "0 0 240 240",
      class: "mini-card-svg",
      role: "img",
      "aria-label": store.name + " " + (normalized ? "정규화 후 70% 폭" : "정규화 전 " + store.rawWidthPct + "% 폭")
    });

    svg.appendChild(
      svgEl("rect", {
        x: 0,
        y: 0,
        width: 240,
        height: 240,
        fill: normalized ? store.pastelHex : store.rawBg
      })
    );

    var scale = normalized ? 1.0 : store.rawWidthPct / 70.0;
    var tx = normalized ? 0 : store.rawShiftX;
    var ty = normalized ? 0 : store.rawShiftY;

    var g = svgEl("g", {
      transform:
        "translate(" +
        (120 + tx) +
        " " +
        (124 + ty) +
        ") scale(" +
        scale.toFixed(3) +
        ") translate(-120 -124)"
    });

    // Faint shadow artifact only shown in raw prompt mode on card 2
    if (!normalized && store.id === "forest") {
      g.appendChild(
        svgEl("ellipse", {
          cx: 132,
          cy: 158,
          rx: 94,
          ry: 34,
          fill: "rgba(30, 35, 32, 0.14)"
        })
      );
    }

    // Diamond base: width 168px (36..204) = exact 70.0% of 240px canvas; margins 36px = 15.0%
    g.appendChild(
      svgEl("polygon", {
        points: "120,104 204,152 120,200 36,152",
        fill: "#DDDCD6",
        stroke: "#2C2C2A",
        "stroke-width": 2.4
      })
    );
    g.appendChild(
      svgEl("polygon", {
        points: "36,152 120,200 120,209 36,161",
        fill: "#2C2C2A"
      })
    );
    g.appendChild(
      svgEl("polygon", {
        points: "204,152 120,200 120,209 204,161",
        fill: "#1B1B19"
      })
    );

    // Building volume (symmetric 30 deg isometric diagonals, vertical walls)
    g.appendChild(
      svgEl("polygon", {
        points: "68,68 124,100 124,166 68,134",
        fill: "#FAF8F2",
        stroke: "#2C2C2A",
        "stroke-width": 1.8
      })
    );
    g.appendChild(
      svgEl("polygon", {
        points: "124,100 174,71 174,137 124,166",
        fill: "#E4E0D5",
        stroke: "#2C2C2A",
        "stroke-width": 1.8
      })
    );
    g.appendChild(
      svgEl("polygon", {
        points: "68,68 118,39 174,71 124,100",
        fill: "#EFECE3",
        stroke: "#2C2C2A",
        "stroke-width": 1.8
      })
    );
    // Brand fascia sign
    g.appendChild(
      svgEl("polygon", {
        points: "68,68 124,100 124,116 68,84",
        fill: store.signFill
      })
    );
    // Awning
    g.appendChild(
      svgEl("polygon", {
        points: "64,86 122,119 112,132 54,99",
        fill: store.awningFill,
        stroke: "#2C2C2A",
        "stroke-width": 1.4
      })
    );
    // Window / door detail
    g.appendChild(
      svgEl("polygon", {
        points: "78,116 106,132 106,156 78,140",
        fill: "#D8E4E0",
        stroke: "#2C2C2A",
        "stroke-width": 1.4
      })
    );

    svg.appendChild(g);

    if (showGuides) {
      // 15% left/right margin reference lines (x=36, x=204) + center axis
      svg.appendChild(
        svgEl("line", {
          x1: 36,
          y1: 12,
          x2: 36,
          y2: 228,
          stroke: "#0F6E66",
          "stroke-width": 1.4,
          "stroke-dasharray": "4 3"
        })
      );
      svg.appendChild(
        svgEl("line", {
          x1: 204,
          y1: 12,
          x2: 204,
          y2: 228,
          stroke: "#0F6E66",
          "stroke-width": 1.4,
          "stroke-dasharray": "4 3"
        })
      );
      svg.appendChild(
        svgEl("line", {
          x1: 12,
          y1: 209,
          x2: 228,
          y2: 209,
          stroke: "#92400E",
          "stroke-width": 1.1,
          "stroke-dasharray": "4 4",
          opacity: 0.75
        })
      );
      var pct = normalized ? 70 : store.rawWidthPct;
      var pxW = Math.round((2048 * pct) / 100);
      svg.appendChild(
        svgEl(
          "text",
          {
            x: 120,
            y: 23,
            "text-anchor": "middle",
            "font-size": 11,
            "font-weight": 700,
            fill: normalized ? "#0F6E66" : "#92400E"
          },
          "폭 " + pct + "% (" + pxW + "px)"
        )
      );
    }

    return svg;
  }

  function renderShadowSvg(svg, extraPx) {
    clearNode(svg);
    var limit = 10;
    var rejected = extraPx > limit;

    // Background band
    svg.appendChild(svgEl("rect", { x: 0, y: 0, width: 460, height: 154, fill: "transparent" }));

    // Horizontal measurement bar showing solid base edge -> halo -> 10px limit
    svg.appendChild(
      svgEl("line", { x1: 28, y1: 102, x2: 432, y2: 102, stroke: "currentColor", "stroke-opacity": 0.25, "stroke-width": 1.5 })
    );

    // Solid charcoal base rim (channel diff > STRONG 96)
    svg.appendChild(svgEl("rect", { x: 28, y: 56, width: 220, height: 46, rx: 3, fill: "#2C2C2A" }));
    svg.appendChild(
      svgEl("text", { x: 138, y: 83, "text-anchor": "middle", "font-size": 12, "font-weight": 700, fill: "#FAF9F5" }, "단단한 차콜 받침대 (채널 차 > 96)")
    );

    // Faint shadow extension scaled visually (1px -> 10px on chart)
    if (extraPx > 0) {
      var haloW = extraPx * 10;
      svg.appendChild(
        svgEl("rect", {
          x: 248,
          y: 62,
          width: haloW,
          height: 40,
          rx: 2,
          fill: rejected ? "rgba(248, 113, 113, 0.24)" : "rgba(79, 209, 197, 0.22)",
          stroke: rejected ? "var(--status-danger)" : "var(--status-ok)",
          "stroke-width": 1.5
        })
      );
      svg.appendChild(
        svgEl(
          "text",
          {
            x: 248 + Math.max(haloW / 2, 26),
            y: 48,
            "text-anchor": "middle",
            "font-size": 11.5,
            "font-weight": 700,
            fill: rejected ? "var(--status-danger)" : "var(--status-ok)"
          },
          "+" + extraPx + "px"
        )
      );
    }

    // 10px limit vertical marker at x = 248 + 100 = 348
    svg.appendChild(
      svgEl("line", {
        x1: 348,
        y1: 26,
        x2: 348,
        y2: 120,
        stroke: "var(--status-danger)",
        "stroke-width": 2,
        "stroke-dasharray": "5 4"
      })
    );
    svg.appendChild(
      svgEl(
        "text",
        { x: 348, y: 138, "text-anchor": "middle", "font-size": 11.5, "font-weight": 700, fill: "var(--status-danger)" },
        "허용 한계 10px (0.5%)"
      )
    );
    svg.appendChild(
      svgEl(
        "text",
        { x: 248, y: 138, "text-anchor": "middle", "font-size": 11, fill: "currentColor", "fill-opacity": 0.72 },
        "0px (받침대 끝)"
      )
    );
  }

  function initLab() {
    var root = document.getElementById("miniatureNormalizerLab");
    if (!root) {
      return;
    }

    var state = {
      tab: "shelf",
      mode: "normalized",
      guides: true,
      specimen: "card",
      brandHex: "#E8C44C",
      brandLabel: "버터 캣 (노랑)",
      shadowPx: 0
    };

    var tabs = root.querySelectorAll("[data-mini-tab]");
    var panels = root.querySelectorAll("[data-mini-panel]");
    var modeBtns = root.querySelectorAll("[data-mini-mode]");
    var guideBtns = root.querySelectorAll("[data-mini-guides]");
    var specBtns = root.querySelectorAll("[data-mini-specimen]");
    var hexBtns = root.querySelectorAll("[data-mini-hex]");
    var resetBtn = document.getElementById("miniResetBtn");
    var liveStatus = document.getElementById("miniLiveStatus");

    var shelfSummary = document.getElementById("miniShelfSummary");
    var shelfGrid = document.getElementById("miniShelfGrid");
    var specimenFrame = document.getElementById("miniSpecimenFrame");
    var specimenImg = document.getElementById("miniSpecimenImg");
    var specimenGuides = document.getElementById("miniSpecimenGuides");

    var pastelResult = document.getElementById("miniPastelResult");
    var shadowSlider = document.getElementById("miniShadowSlider");
    var shadowVal = document.getElementById("miniShadowVal");
    var shadowVerdict = document.getElementById("miniShadowVerdict");
    var shadowSvg = document.getElementById("miniShadowSvg");

    function announce(msg) {
      if (liveStatus) {
        liveStatus.textContent = msg;
      }
    }

    function renderShelf() {
      var normalized = state.mode === "normalized";
      modeBtns.forEach(function (b) {
        b.setAttribute("aria-pressed", b.getAttribute("data-mini-mode") === state.mode ? "true" : "false");
      });
      guideBtns.forEach(function (b) {
        b.setAttribute("aria-pressed", (b.getAttribute("data-mini-guides") === "on") === state.guides ? "true" : "false");
      });

      if (shelfSummary) {
        shelfSummary.textContent = normalized
          ? "정규화 적용 상태: 세 매장의 피사체 폭이 모두 70.0%(1434px), 좌우 여백 15.0%(307px)로 잠겨 진열장 기준선이 일렬로 맞습니다."
          : "정규화 전 상태: 매장별 폭이 62%~84%(현상 설명용 예시 값)로 들쭉날쭉하고, 중심이 어긋나며 두 번째 카드에는 외부 그림자가 번져 보입니다.";
      }

      if (shelfGrid) {
        clearNode(shelfGrid);
        STORES.forEach(function (store) {
          var card = el("figure", "mini-shelf-card");
          card.appendChild(buildStoreSvg(store, normalized, state.guides));
          var cap = el("figcaption", "mini-shelf-cap");
          var titleRow = el("div", "mini-shelf-title-row");
          var dot = el("span", "mini-swatch");
          dot.style.backgroundColor = store.brandHex;
          dot.setAttribute("aria-hidden", "true");
          titleRow.appendChild(dot);
          titleRow.appendChild(el("strong", "", store.name));
          titleRow.appendChild(el("span", "mini-shelf-kind", store.kind));
          cap.appendChild(titleRow);

          var widthPct = normalized ? "70.0% (1434px)" : store.rawWidthPct + "% (비정규)";
          var marginTxt = normalized ? "좌우 각 15.0% (307px)" : "여백 불균일";
          cap.appendChild(el("div", "mini-shelf-meta", "폭 " + widthPct + " · " + marginTxt));
          card.appendChild(cap);
          shelfGrid.appendChild(card);
        });
      }

      if (specimenGuides) {
        specimenGuides.classList.toggle("hidden", !state.guides);
      }
    }

    function renderSpecimen() {
      specBtns.forEach(function (b) {
        b.setAttribute("aria-pressed", b.getAttribute("data-mini-specimen") === state.specimen ? "true" : "false");
      });
      if (specimenImg && specimenFrame) {
        var isTrans = state.specimen === "transparent";
        specimenImg.src = isTrans
          ? specimenImg.getAttribute("data-trans-src")
          : specimenImg.getAttribute("data-card-src");
        specimenFrame.classList.toggle("is-checkerboard", isTrans);
      }
    }

    function renderPastel() {
      hexBtns.forEach(function (b) {
        b.setAttribute("aria-pressed", b.getAttribute("data-mini-hex") === state.brandHex ? "true" : "false");
      });
      if (!pastelResult) {
        return;
      }
      var res = computePastelHex(state.brandHex);
      clearNode(pastelResult);

      var preview = el("div", "mini-pastel-preview");
      preview.style.backgroundColor = res.pastelHex;
      var chip = el("span", "mini-pastel-chip");
      chip.style.backgroundColor = state.brandHex;
      chip.setAttribute("aria-hidden", "true");
      preview.appendChild(chip);
      preview.appendChild(el("span", "mini-pastel-preview-label", state.brandLabel + " → 배경 " + res.pastelHex));
      pastelResult.appendChild(preview);

      var note = el(
        "p",
        "mini-pastel-formula",
        "입력 브랜드 색 " +
          state.brandHex +
          " (색상 " +
          res.hueDeg +
          "° · 원채도 " +
          res.origSatPct +
          "%) → 명도 94% · 채도 " +
          res.targetSatPct +
          "% 역산 결과: " +
          res.pastelHex
      );
      pastelResult.appendChild(note);
    }

    function renderShadow() {
      var extra = state.shadowPx;
      if (shadowVal) {
        shadowVal.textContent = extra + " px";
      }
      if (shadowSlider && String(shadowSlider.value) !== String(extra)) {
        shadowSlider.value = String(extra);
      }
      var rejected = extra > 10;
      if (shadowVerdict) {
        shadowVerdict.textContent = rejected
          ? "자동 거부(REJECT · +" + extra + "px > 10px 한계): 받침대 바깥 옅은 그림자가 피사체 폭 70% 계산에 섞이므로 무그림자로 다시 생성해야 합니다."
          : "통과(PASS · +" + extra + "px ≤ 10px 한계): 출력 2048px 대비 0.5% 미만 오차 범위로, 누끼 외곽 기준 폭 1434px·좌우 여백 307px 잠금이 유지됩니다(건물 본체만 재면 몇 px 달라질 수 있음).";
      }
      if (shadowSvg) {
        renderShadowSvg(shadowSvg, extra);
      }
    }

    function switchTab(tabId) {
      state.tab = tabId;
      tabs.forEach(function (t) {
        var sel = t.getAttribute("data-mini-tab") === tabId;
        t.setAttribute("aria-selected", sel ? "true" : "false");
        t.setAttribute("tabindex", sel ? "0" : "-1");
      });
      panels.forEach(function (p) {
        var show = p.getAttribute("data-mini-panel") === tabId;
        p.classList.toggle("hidden", !show);
        p.hidden = !show;
      });
    }

    var tabList = Array.prototype.slice.call(tabs);
    tabList.forEach(function (t, idx) {
      t.addEventListener("click", function () {
        switchTab(t.getAttribute("data-mini-tab"));
      });
      t.addEventListener("keydown", function (evt) {
        var nextIdx = null;
        if (evt.key === "ArrowRight") {
          nextIdx = (idx + 1) % tabList.length;
        } else if (evt.key === "ArrowLeft") {
          nextIdx = (idx - 1 + tabList.length) % tabList.length;
        } else if (evt.key === "Home") {
          nextIdx = 0;
        } else if (evt.key === "End") {
          nextIdx = tabList.length - 1;
        }
        if (nextIdx !== null) {
          evt.preventDefault();
          var target = tabList[nextIdx];
          switchTab(target.getAttribute("data-mini-tab"));
          target.focus();
          announce(target.textContent + " 탭으로 이동했습니다.");
        }
      });
    });

    modeBtns.forEach(function (b) {
      b.addEventListener("click", function () {
        state.mode = b.getAttribute("data-mini-mode");
        renderShelf();
        announce(state.mode === "normalized" ? "정규화 후 70% 폭 비교로 전환했습니다." : "정규화 전 원본 비교로 전환했습니다.");
      });
    });

    guideBtns.forEach(function (b) {
      b.addEventListener("click", function () {
        state.guides = b.getAttribute("data-mini-guides") === "on";
        renderShelf();
      });
    });

    specBtns.forEach(function (b) {
      b.addEventListener("click", function () {
        state.specimen = b.getAttribute("data-mini-specimen");
        renderSpecimen();
      });
    });

    hexBtns.forEach(function (b) {
      b.addEventListener("click", function () {
        state.brandHex = b.getAttribute("data-mini-hex");
        state.brandLabel = b.getAttribute("data-mini-brand") || state.brandHex;
        renderPastel();
      });
    });

    if (shadowSlider) {
      shadowSlider.addEventListener("input", function () {
        state.shadowPx = parseInt(shadowSlider.value, 10) || 0;
        renderShadow();
      });
    }

    if (resetBtn) {
      resetBtn.addEventListener("click", function () {
        state.mode = "normalized";
        state.guides = true;
        state.specimen = "card";
        state.brandHex = "#E8C44C";
        state.brandLabel = "버터 캣 (노랑)";
        state.shadowPx = 0;
        switchTab("shelf");
        renderShelf();
        renderSpecimen();
        renderPastel();
        renderShadow();
        announce("시뮬레이터 조건을 기본값으로 복원했습니다.");
      });
    }

    renderShelf();
    renderSpecimen();
    renderPastel();
    renderShadow();
  }

  document.addEventListener("DOMContentLoaded", initLab);
})();
