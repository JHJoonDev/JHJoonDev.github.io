/* Zero-CDN pure DOM + SVG interactive triage matrix for FDA/EMA CMC bottlenecks & UHPLC/LC-MS artifacts (v3) */
(function () {
  "use strict";

  var SVG_NS = "http://www.w3.org/2000/svg";

  var ARTIFACTS = [
    {
      id: "A1",
      name: "Erucamide (에루카마이드)",
      category: "소모품 슬립제 침출",
      symptoms: ["uv-silent", "prep-vial"],
      gates: ["G2", "G3"],
      formula: "C22H43NO",
      mh: "338.3417",
      fragments: "m/z 321.3152 (-NH3)",
      clue: "PP·LDPE 주사기와 플라스틱 튜브에서 용출됩니다. 210 nm 이상 UV에서는 거의 보이지 않지만 하전입자검출기(CAD)와 ESI(+)에서 큰 피크로 나타납니다.",
      protocol: "Gate 2 직교 검출(UV 무감응 vs CAD/MS 강신호) 확인 후 Gate 3-B(유리 피펫·사전 세척 대조군)로 소모품 기원 확정.",
      doi: "10.1016/j.aca.2008.04.043",
      tone: "warn"
    },
    {
      id: "A5",
      name: "PEG-8 (폴리에틸렌글리콜 올리고머)",
      category: "시린지 필터·세제 침출",
      symptoms: ["uv-silent", "prep-vial"],
      gates: ["G2", "G3"],
      formula: "C16H34O9",
      mh: "371.2276",
      fragments: "Δm/z 44.0262 반복 · MS/MS 89.0597",
      clue: "초기 여액을 버리지 않은 친수성 시린지 필터나 튜브 윤활제에서 유입됩니다. 44.0262 Da 간격의 일정 간격으로 반복되는 피크가 특징입니다.",
      protocol: "Gate 2 질량 간격(44.0262 Da) 확인 후 Gate 3-B(초기 여액 vs 2–3 mL 사전 플러시 여액 비교)로 감소 입증.",
      doi: "10.1016/j.aca.2008.04.043",
      tone: "warn"
    },
    {
      id: "A6",
      name: "D5 환형 실록산 (Decamethyl-cyclopentasiloxane)",
      category: "실리콘 셉타 코어링",
      symptoms: ["uv-silent", "blank-time"],
      gates: ["G1", "G2", "G3"],
      formula: "C10H30O5Si5",
      mh: "371.1012",
      fragments: "MS/MS 355.0699 (-CH4) · Δ74.0188 계열",
      clue: "바늘로 여러 번 천공한 실리콘 셉타에서 유입됩니다. PEG-8(371.2276)과 명목 질량 371이 겹치지만 정밀 질량 결손이 0.1264 Da 벌어집니다.",
      protocol: "Gate 2 고분해능 질량 결손 분리(371.1012 vs 371.2276) 후 Gate 3-B(미천공 PTFE/실리콘 신규 셉타 대조).",
      doi: "10.1016/j.aca.2008.04.043",
      tone: "warn"
    },
    {
      id: "B1",
      name: "DEHP (프탈레이트 가소제)",
      category: "용매·캡 라이너·유로 축적",
      symptoms: ["blank-time"],
      gates: ["G1", "G3"],
      formula: "C24H38O4",
      mh: "391.2843",
      fragments: "MS/MS 149.0233 (무수프탈산 이온)",
      clue: "이동상·용매 라인·캡 라이너에서 스며 나와 컬럼 헤드에 농축됩니다. 무주입(No-injection) 그래디언트에서 초기 평형 시간을 2배 늘리면 면적이 정비례해 커집니다.",
      protocol: "Gate 1 블랭크 대조 후 Gate 3-A(무주입 그래디언트 1× vs 2× 평형 시간)로 이동상/유로 농축 아티팩트 확정.",
      doi: "10.1016/j.chroma.2004.07.110",
      tone: "warn"
    },
    {
      id: "B5",
      name: "Ezetimibe 유리 알칼리 유발 이성질체",
      category: "미처리 Type I 유리 바이알",
      symptoms: ["prep-vial"],
      gates: ["G1", "G3"],
      formula: "C24H21F2NO3",
      mh: "410.1562",
      fragments: "동질량 이성질체 · 이합체 [2M+H]+ 819.3052 · [2M-H2O+H]+ 801.2946",
      clue: "같은 배치 시료를 여러 바이알에 나누었는데 약 15% 바이알에서만 불규칙하게(vial roulette) 나타납니다. 미처리 보로실리케이트 유리의 표면 알칼리가 원료의약품을 전환시킵니다.",
      protocol: "Gate 1 바이알 간 불규칙성 확인 후 Gate 3-B(인증 저알칼리 유리 또는 폴리프로필렌 바이알 분주 대조).",
      doi: "10.1016/j.jpba.2017.02.059",
      tone: "danger"
    },
    {
      id: "C3",
      name: "N-Cyanomethyl-mirabegron",
      category: "희석액 ACN 미량 HCN + 부형제 반응",
      symptoms: ["prep-vial"],
      gates: ["G2", "G3"],
      formula: "C23H25N5O2S",
      mh: "436.1802",
      fragments: "주성분(397.1693) +39.0109 Da · MS/MS 409.1693 (-HCN)",
      clue: "아세토니트릴(ACN) 희석액의 미량 시안화수소(HCN)와 부형제 폼알데하이드가 주성분 아민과 3성분 Strecker 반응을 일으켜 분석 중 새로 합성됩니다.",
      protocol: "Gate 2 정밀 질량차(+39.0109 Da) 확인 후 Gate 3-C(메탄올/대체 희석액 및 부형제 제외 대조군 비교).",
      doi: "10.1016/j.jpba.2019.01.045",
      tone: "danger"
    },
    {
      id: "C4",
      name: "N-Formylduloxetine",
      category: "초음파 전처리 유발 포밀화",
      symptoms: ["prep-vial"],
      gates: ["G2", "G3"],
      formula: "C19H19NO2S",
      mh: "326.1209",
      fragments: "주성분(298.1260) +27.9949 Da (+CO)",
      clue: "ACN/물 희석액에서 20분 초음파 추출 시 코팅 부형제와 2차 아민이 반응해 실제 정제에는 없던 포밀화 불순물이 생성됩니다.",
      protocol: "Gate 2 정밀 질량차(+27.9949 Da) 확인 후 Gate 3-C(초음파 대신 상온 기계적 진탕 및 저온 추출 대조).",
      doi: "10.1016/j.jpba.2010.05.007",
      tone: "danger"
    },
    {
      id: "D1",
      name: "Loratadine N-oxide 이온원 내 탈산소화(ISF)",
      category: "가열 이온원(APCI) 인소스 분해",
      symptoms: ["ion-source"],
      gates: ["G1", "G2", "G3"],
      formula: "C22H23ClN2O3",
      mh: "399.1470",
      fragments: "가열 APCI -15.9949 Da → m/z 383.1521 (주성분과 동일)",
      clue: "크로마토그래피상으로는 N-oxide 머무름 시간에 용리되지만 고온 APCI 이온원에서 산소가 떨어져 주성분 질량(383.1521)으로 오인됩니다. 반대로 주성분이 공용출(ΔtR ≤ 0.01분)하며 가짜 단편을 만들 수도 있습니다.",
      protocol: "Gate 1 공용출(ΔtR ≤ 0.01분) 점검 후 Gate 3-D(완화 ESI 전환·콘 전압 및 모세관 온도 단계 하향).",
      doi: "10.1002/rcm.475",
      tone: "ok"
    },
    {
      id: "E1",
      name: "Dimethyloctadecylsilanol (C18 컬럼 블리드)",
      category: "정지상 산성·열 가수분해",
      symptoms: ["uv-silent", "blank-time"],
      gates: ["G1", "G2", "G3"],
      formula: "C20H44OSi",
      mh: "329.3234",
      fragments: "MS/MS 75.0261 (디메틸실라놀 이온)",
      clue: "고유기용매 끝단에서 노화된 C18 실리카 결합상이 가수분해되어 용출됩니다. UV에서는 보이지 않고 블랭크와 시료 모두에서 동일한 머무름 시간에 반복 출현합니다.",
      protocol: "Gate 1 블랭크 반복 확인 후 Gate 3-E(25:25:25:25 세척·더블 블랭크·컬럼 바이패스 대조).",
      doi: "10.1016/j.chroma.2005.12.011",
      tone: "warn"
    }
  ];

  var CRL_CASES = [
    {
      drug: "neffy (에피네프린 비강스프레이)",
      doc: "FDA NDA 214697 · CRL 2023-09-19 (후속 승인)",
      axis: "ndsri",
      axisLabel: "비강 반복투여 · 니트로사민",
      finding: "2023년 9월 CRL의 주된 요구는 비강 알레르겐 유발 조건에서 반복 투여한 약동학·약력학 시험 추가였고, 2023년 8월 신규 가이던스에 따른 니트로사민(N-nitroso-epinephrine) 시험이 부가 요구됐습니다(2024년 4월 미검출 보고 후 승인).",
      gate: "허가 심사 도중 신규 니트로사민 가이던스가 발효되더라도 즉시 대응할 수 있게 고감도 LC-MS/MS 분석법과 배치 자료를 사전 준비.",
      tone: "warn"
    },
    {
      drug: "Cardamyst (에트리파밀 비강스프레이)",
      doc: "FDA NDA 218571 · CRL 2025-03-27",
      axis: "ndsri",
      axisLabel: "니트로사민 · 독성 근거",
      finding: "N-nitroso-etripamil 허용섭취량(AI)을 유사 구조 유추(read-across)만으로 산정했으나 기각됐습니다. 포유류 세포 변이원성·대사 시험과 유효기간 안정성 자료 보완이 요구됐습니다.",
      gate: "NDSRI 한도 설정 시 유추 근거만 의존하지 말고 CPCA·in vitro 대사/변이원성 및 실측 안정성 패키지를 사전 확보.",
      tone: "danger"
    },
    {
      drug: "Vivjoa (오테세코나졸)",
      doc: "EMA EPAR 심사 철회",
      axis: "ndsri",
      axisLabel: "불순물·원료 품질",
      finding: "원료의약품 제조 품질 관리와 아족시(azoxy) 계열 불순물 관리 체계에 대한 심사기관 우려가 해소되지 못해 신청이 철회됐습니다.",
      gate: "합성 경로상 유전독성 의심 불순물(아족시·니트로소 등)의 퍼지(purge) 인자와 실측 분석 근거를 원료(DMF/ASMF) 단계부터 고정.",
      tone: "danger"
    },
    {
      drug: "XS003 (닐로티닙 캡슐)",
      doc: "FDA NDA 217644 · CRL 2026-06-04",
      axis: "dissolution",
      axisLabel: "용출 · 생물학적 동등성",
      finding: "공복 조건 전신 노출이 대조약(Tasigna 200 mg) 대비 약 25% 낮게 측정됐고, 단일 함량 결과를 200/300 mg에 외삽한 근거가 기각됐습니다. CGMP 실사 483 지적도 겹쳤습니다.",
      gate: "용출 프로파일의 생체 내 상관성(IVIVC/PBPK) 검증과 함량별 동등성 근거, 실사 483 대응을 출원 전에 동시 마감.",
      tone: "warn"
    },
    {
      drug: "RizaFilm (리자트립탄 구강용해필름)",
      doc: "FDA NDA 205394 · CRL 2020-03-24",
      axis: "dissolution",
      axisLabel: "용출 · 안정성 규격",
      finding: "제조 공정 결함으로 기존 안정성 데이터가 무효화됐습니다. 신규 대표(exhibit) 배치의 12개월 장기 안정성과 붕해·15분 용출(Q%) 규격 강화가 요구됐습니다.",
      gate: "공정 변경 시 기존 안정성 데이터 효력 단절을 전제로 대표 배치 12개월 장기 안정성과 보수적 용출 규격을 선제 설정.",
      tone: "warn"
    },
    {
      drug: "CT-P43 (우스테키누맙 바이오시밀러)",
      doc: "FDA BLA 761338 · CRL 2024-09-30",
      axis: "sterility",
      axisLabel: "무균 · CCIT · 규격",
      finding: "정맥주사 바이알의 세균 보유 시험이 미흡했고, 비공정서 염료 침투(dye-ingress) 육안 용기 밀봉 무결성 시험(CCIT)의 분석자 간 재현성 밸리데이션이 빠졌습니다. 36개월 실측치보다 느슨한 투명도 규격도 지적됐습니다.",
      gate: "비공정서 CCIT는 분석자 간 재현성과 검출한계(LOD)를 정량 입증하고, 출하·안정성 규격은 실제 배치 추세에 맞춰 조여야 합니다.",
      tone: "warn"
    },
    {
      drug: "Armlupeg (페그필그라스팀 바이오시밀러)",
      doc: "FDA BLA 761212 · CRL",
      axis: "sterility",
      axisLabel: "CCIT 용기 대표성",
      finding: "20 µm 이하 미세 누출 CCIT 밸리데이션을 시판용 프리필드시린지(PFS)가 아닌 바이알 양성 대조군으로 수행해, 실제 PFS 검출한계(LOD)가 입증되지 않았습니다.",
      gate: "CCIT 양성 대조군은 반드시 최종 시판 용기(PFS·카트리지·바이알) 동일 형상과 재질로 미세 누출 검출한계를 입증.",
      tone: "warn"
    },
    {
      drug: "Onapgo (아포모르핀 피하주입제)",
      doc: "FDA NDA 214056 · CRL 2022-10-07 & 2024-04-05 (2025-02-03 승인)",
      axis: "leachables",
      axisLabel: "침출물(E&L) · 데이터 무결성",
      finding: "개정된 시험 보고서에서 기존 미지 침출물(leachables) 피크가 설명 없이 누락된 점과 함께, 잔존 침출물 변이원성 관리·기기(EPR) 등 복합 CMC 보완으로 두 차례 CRL을 받았습니다(첫 CRL부터 2025-02-03 승인까지 약 28개월 경과).",
      gate: "개정 보고서 간 불순물·침출물 피크 목록 변경은 ALCOA+ 감사추적과 정량 사유서 없이는 절대 삭제·생략 불가.",
      tone: "danger"
    },
    {
      drug: "RYONCIL (레메스템셀-L)",
      doc: "FDA BLA 125706 · CRL 후 보완 승인",
      axis: "potency",
      axisLabel: "생물학적 역가(Potency)",
      finding: "FDA ODAC 공개 자료상 TNFR1 녹다운 실험에서는 활성 감소가 보였으나, 비조작(unmanipulated) 실제 로트 간 TNFR1 함량과 T세포 억제 활성의 상관이 입증되지 않아 기각됐고 이후 IL-2Rα 억제 포함 2종 역가 매트릭스로 승인됐습니다.",
      gate: "세포·바이오의약품 역가 시험법은 실제 비조작 로트에서 작용기전(MoA)과의 상관을 입증한 기능 기반 매트릭스로 설계.",
      tone: "ok"
    },
    {
      drug: "LANTIDRA (도니슬레셀)",
      doc: "FDA BLA 125734 · CRL 2021-08-18",
      axis: "potency",
      axisLabel: "대표성 채취 · QC 교육",
      finding: "역가(GSI) 시험 시 최종 용기가 아닌 배양 전 상층액만 채취해 대표성을 잃었고, QC 분석자 교육·적격성 프로그램의 심각한 미비가 함께 지적됐습니다.",
      gate: "최종 충전 용기 대표 시료 채취 절차와 QC 분석자 적격성 기록을 밸리데이션 보고서와 동등한 수준으로 감사 대비.",
      tone: "danger"
    }
  ];

  var GATES = [
    { id: "G1", time: "0–5분", title: "Gate 1 · 원자료 대조", l1: "블랭크·캐리오버·바이알", l2: "주성분 공용출(ΔtR≤0.01분)", tone: "ink" },
    { id: "G2", time: "5–15분", title: "Gate 2 · 직교·질량결손", l1: "UV vs CAD/MS 반응 비교", l2: "Δ44.0262/74.0188·정밀 Δm", tone: "accent" },
    { id: "G3", time: "15–25분", title: "Gate 3 · 사전승인 검증", l1: "3-A 평형 · 3-B 소모품/바이알", l2: "3-C 희석 · 3-D 이온원 · 3-E 컬럼", tone: "warn" },
    { id: "G4", time: "25–30분", title: "Gate 4 · 판정·CAPA", l1: "실험실 원인(QA 무효화·CAPA)", l2: "미확정 시 실제 분해(Phase II)", tone: "danger" }
  ];

  function el(tag, className, text) {
    var node = document.createElement(tag);
    if (className) node.className = className;
    if (text !== undefined && text !== null) node.textContent = String(text);
    return node;
  }

  function svgEl(tag, attrs, text) {
    var node = document.createElementNS(SVG_NS, tag);
    Object.keys(attrs || {}).forEach(function (k) {
      node.setAttribute(k, String(attrs[k]));
    });
    if (text !== undefined && text !== null) {
      node.textContent = String(text);
    }
    return node;
  }

  function makeStatus(tone, label) {
    var wrap = el("span", "status-inline is-" + tone);
    var dot = el("span", "status-dot");
    dot.setAttribute("aria-hidden", "true");
    wrap.appendChild(dot);
    wrap.appendChild(document.createTextNode(label));
    return wrap;
  }

  function clearNode(node) {
    while (node.firstChild) {
      node.removeChild(node.firstChild);
    }
  }

  function initCmcLab() {
    var root = document.getElementById("cmcArtifactLab");
    if (!root) return;

    var state = {
      tab: "artifact",
      symptom: "all",
      gate: "all",
      axis: "all"
    };

    var tabs = Array.prototype.slice.call(root.querySelectorAll("[data-cmc-tab]"));
    var panels = Array.prototype.slice.call(root.querySelectorAll("[data-cmc-panel]"));
    var symBtns = Array.prototype.slice.call(root.querySelectorAll("[data-cmc-symptom]"));
    var gateBtns = Array.prototype.slice.call(root.querySelectorAll("[data-cmc-gate]"));
    var axisBtns = Array.prototype.slice.call(root.querySelectorAll("[data-cmc-axis]"));
    var resetBtn = document.getElementById("cmcResetBtn");
    var liveStatus = document.getElementById("cmcLiveStatus");

    function announce(msg) {
      if (liveStatus) liveStatus.textContent = msg;
    }

    function renderGateSvg() {
      var svg = document.getElementById("cmcGateSvg");
      var mobileGates = document.getElementById("cmcGateMobileList");
      var activeGate = state.gate;

      if (svg) {
        clearNode(svg);
        var boxW = 212;
        var gap = 18;
        var startX = 10;

        GATES.forEach(function (g, idx) {
          var x = startX + idx * (boxW + gap);
          var isSelected = activeGate === "all" || activeGate === g.id;
          var strokeColor =
            g.tone === "accent"
              ? "var(--accent)"
              : g.tone === "warn"
              ? "var(--status-warn)"
              : g.tone === "danger"
              ? "var(--status-danger)"
              : "var(--rule-strong)";

          var group = svgEl("g", { opacity: isSelected ? "1" : "0.35" });
          group.appendChild(
            svgEl("rect", {
              x: x,
              y: 10,
              width: boxW,
              height: 106,
              rx: 4,
              fill: "var(--surface)",
              stroke: activeGate === g.id ? strokeColor : "var(--border-strong)",
              "stroke-width": activeGate === g.id ? "2" : "1"
            })
          );
          group.appendChild(
            svgEl("line", {
              x1: x,
              y1: 10,
              x2: x + boxW,
              y2: 10,
              stroke: strokeColor,
              "stroke-width": "2.5"
            })
          );
          group.appendChild(
            svgEl(
              "text",
              {
                x: x + 16,
                y: 34,
                fill: "var(--ink-muted)",
                "font-size": "11.5",
                "font-weight": "650",
                "font-family": "var(--font-sans)"
              },
              g.time
            )
          );
          group.appendChild(
            svgEl(
              "text",
              {
                x: x + 16,
                y: 57,
                fill: "var(--ink)",
                "font-size": "13",
                "font-weight": "750",
                "font-family": "var(--font-sans)"
              },
              g.title
            )
          );
          group.appendChild(
            svgEl(
              "text",
              {
                x: x + 16,
                y: 80,
                fill: "var(--ink-muted)",
                "font-size": "11.2",
                "font-family": "var(--font-sans)"
              },
              g.l1
            )
          );
          group.appendChild(
            svgEl(
              "text",
              {
                x: x + 16,
                y: 99,
                fill: "var(--ink-muted)",
                "font-size": "11.2",
                "font-family": "var(--font-sans)"
              },
              g.l2
            )
          );

          if (idx < GATES.length - 1) {
            var ax1 = x + boxW + 2;
            var ax2 = x + boxW + gap - 2;
            svg.appendChild(
              svgEl("line", {
                x1: ax1,
                y1: 61,
                x2: ax2,
                y2: 61,
                stroke: "var(--ink-muted)",
                "stroke-width": "1.5"
              })
            );
            svg.appendChild(
              svgEl("polygon", {
                points: ax2 + ",61 " + (ax2 - 5) + ",57 " + (ax2 - 5) + ",65",
                fill: "var(--ink-muted)"
              })
            );
          }

          svg.appendChild(group);
        });
      }

      if (mobileGates) {
        clearNode(mobileGates);
        GATES.forEach(function (g) {
          var isSelected = activeGate === "all" || activeGate === g.id;
          var row = el("div", "mobile-repo-row");
          if (!isSelected) row.style.opacity = "0.4";
          var dt = el("dt", "", g.title + " (" + g.time + ")");
          var dd = el("dd", "", g.l1 + " · " + g.l2);
          row.appendChild(dt);
          row.appendChild(dd);
          mobileGates.appendChild(row);
        });
      }
    }

    function renderArtifacts() {
      var filtered = ARTIFACTS.filter(function (item) {
        var symOk = state.symptom === "all" || item.symptoms.indexOf(state.symptom) !== -1;
        var gateOk = state.gate === "all" || item.gates.indexOf(state.gate) !== -1;
        return symOk && gateOk;
      });

      var summaryEl = document.getElementById("cmcArtifactSummary");
      if (summaryEl) {
        summaryEl.textContent =
          "현재 조건에 해당하는 분석 아티팩트 " +
          filtered.length +
          "건(전체 9건 중)이 표시됩니다. 무단 재주입 없이 원자료 대조(Gate 1~2) 후 QA 승인 가설 검증(Gate 3) 순서로 확인하세요.";
      }

      var tbody = document.getElementById("cmcArtifactTableBody");
      var mobile = document.getElementById("cmcArtifactMobileList");
      if (!tbody || !mobile) return;
      clearNode(tbody);
      clearNode(mobile);

      if (!filtered.length) {
        var emptyTr = el("tr");
        var emptyTd = el("td", "", "선택한 증상과 게이트 조합에 해당하는 사례가 없습니다. 필터를 초기화해 전체 9건을 확인해 보세요.");
        emptyTd.colSpan = 4;
        emptyTr.appendChild(emptyTd);
        tbody.appendChild(emptyTr);
        mobile.appendChild(el("p", "audit-footnote", "해당 조건의 사례가 없습니다."));
        return;
      }

      filtered.forEach(function (item) {
        var tr = el("tr");

        var tdName = el("td");
        tdName.appendChild(el("strong", "", item.id + " · " + item.name));
        var catNote = el("span", "cell-note");
        catNote.appendChild(makeStatus(item.tone, item.category));
        tdName.appendChild(catNote);
        tr.appendChild(tdName);

        var tdMass = el("td");
        tdMass.appendChild(el("code", "", "[M+H]+ " + item.mh));
        tdMass.appendChild(el("span", "cell-note", item.formula + " · " + item.fragments));
        tr.appendChild(tdMass);

        var tdClue = el("td");
        tdClue.appendChild(document.createTextNode(item.clue));
        tdClue.appendChild(el("span", "cell-note", "DOI: " + item.doi));
        tr.appendChild(tdClue);

        var tdProto = el("td");
        tdProto.appendChild(document.createTextNode(item.protocol));
        tr.appendChild(tdProto);

        tbody.appendChild(tr);

        // Mobile hairline card
        var block = el("div", "mobile-repo-block");
        var head = el("div", "mobile-repo-head");
        head.appendChild(el("strong", "", item.id + " · " + item.name));
        head.appendChild(makeStatus(item.tone, item.category));
        block.appendChild(head);

        var dl = el("dl", "mobile-repo-dl");
        [
          ["정밀 질량 · 단편", "[M+H]+ " + item.mh + " (" + item.formula + ") · " + item.fragments],
          ["발생 단서 · 출처", item.clue + " (DOI: " + item.doi + ")"],
          ["30분 확인 절차", item.protocol]
        ].forEach(function (pair) {
          var row = el("div", "mobile-repo-row");
          row.appendChild(el("dt", "", pair[0]));
          row.appendChild(el("dd", "", pair[1]));
          dl.appendChild(row);
        });
        block.appendChild(dl);
        mobile.appendChild(block);
      });
    }

    function renderCrl() {
      var filtered = CRL_CASES.filter(function (c) {
        return state.axis === "all" || c.axis === state.axis;
      });

      var summaryEl = document.getElementById("cmcCrlSummary");
      if (summaryEl) {
        summaryEl.textContent =
          "공개 FDA CRL · EMA 심사 사례 " +
          filtered.length +
          "건(전체 10건 중)을 표시합니다. 임상 효능을 입증하고도 분석법·안정성·무균·데이터 무결성 결함으로 허가가 보류된 실제 사례입니다.";
      }

      var tbody = document.getElementById("cmcCrlTableBody");
      var mobile = document.getElementById("cmcCrlMobileList");
      if (!tbody || !mobile) return;
      clearNode(tbody);
      clearNode(mobile);

      filtered.forEach(function (c) {
        var tr = el("tr");

        var tdDrug = el("td");
        tdDrug.appendChild(el("strong", "", c.drug));
        tdDrug.appendChild(el("span", "cell-note", c.doc));
        tr.appendChild(tdDrug);

        var tdAxis = el("td");
        tdAxis.appendChild(makeStatus(c.tone, c.axisLabel));
        tr.appendChild(tdAxis);

        var tdFind = el("td", "", c.finding);
        tr.appendChild(tdFind);

        var tdGate = el("td", "", c.gate);
        tr.appendChild(tdGate);

        tbody.appendChild(tr);

        var block = el("div", "mobile-repo-block");
        var head = el("div", "mobile-repo-head");
        head.appendChild(el("strong", "", c.drug));
        head.appendChild(makeStatus(c.tone, c.axisLabel));
        block.appendChild(head);

        var dl = el("dl", "mobile-repo-dl");
        [
          ["허가 문서", c.doc],
          ["심사 지적 핵심", c.finding],
          ["사전 차단 기준", c.gate]
        ].forEach(function (pair) {
          var row = el("div", "mobile-repo-row");
          row.appendChild(el("dt", "", pair[0]));
          row.appendChild(el("dd", "", pair[1]));
          dl.appendChild(row);
        });
        block.appendChild(dl);
        mobile.appendChild(block);
      });
    }

    function syncPressed(buttons, attr, activeVal) {
      buttons.forEach(function (btn) {
        btn.setAttribute("aria-pressed", btn.getAttribute(attr) === activeVal ? "true" : "false");
      });
    }

    function activateTab(tabId, focusTab) {
      state.tab = tabId;
      tabs.forEach(function (btn) {
        var active = btn.getAttribute("data-cmc-tab") === tabId;
        btn.setAttribute("aria-selected", active ? "true" : "false");
        btn.setAttribute("tabindex", active ? "0" : "-1");
        if (active && focusTab) btn.focus();
      });
      panels.forEach(function (panel) {
        var show = panel.getAttribute("data-cmc-panel") === tabId;
        panel.classList.toggle("hidden", !show);
        if (show) {
          panel.removeAttribute("hidden");
        } else {
          panel.setAttribute("hidden", "");
        }
      });
      announce(tabId === "artifact" ? "분석 아티팩트 30분 판별 매트릭스 탭으로 전환됨" : "FDA CRL 및 EMA CMC 병목 5축 탭으로 전환됨");
    }

    tabs.forEach(function (btn, idx) {
      btn.addEventListener("click", function () {
        activateTab(btn.getAttribute("data-cmc-tab") || "artifact", false);
      });
      btn.addEventListener("keydown", function (e) {
        var nextIdx = -1;
        if (e.key === "ArrowRight") nextIdx = (idx + 1) % tabs.length;
        else if (e.key === "ArrowLeft") nextIdx = (idx - 1 + tabs.length) % tabs.length;
        else if (e.key === "Home") nextIdx = 0;
        else if (e.key === "End") nextIdx = tabs.length - 1;
        if (nextIdx !== -1) {
          e.preventDefault();
          activateTab(tabs[nextIdx].getAttribute("data-cmc-tab") || "artifact", true);
        }
      });
    });

    symBtns.forEach(function (btn) {
      btn.addEventListener("click", function () {
        state.symptom = btn.getAttribute("data-cmc-symptom") || "all";
        syncPressed(symBtns, "data-cmc-symptom", state.symptom);
        renderArtifacts();
        announce("관측 증상 필터가 갱신되었습니다.");
      });
    });

    gateBtns.forEach(function (btn) {
      btn.addEventListener("click", function () {
        state.gate = btn.getAttribute("data-cmc-gate") || "all";
        syncPressed(gateBtns, "data-cmc-gate", state.gate);
        renderGateSvg();
        renderArtifacts();
        announce("30분 Phase I OOS 게이트 필터가 갱신되었습니다.");
      });
    });

    axisBtns.forEach(function (btn) {
      btn.addEventListener("click", function () {
        state.axis = btn.getAttribute("data-cmc-axis") || "all";
        syncPressed(axisBtns, "data-cmc-axis", state.axis);
        renderCrl();
        announce("CMC 병목 축 필터가 갱신되었습니다.");
      });
    });

    if (resetBtn) {
      resetBtn.addEventListener("click", function () {
        state.symptom = "all";
        state.gate = "all";
        state.axis = "all";
        syncPressed(symBtns, "data-cmc-symptom", "all");
        syncPressed(gateBtns, "data-cmc-gate", "all");
        syncPressed(axisBtns, "data-cmc-axis", "all");
        renderGateSvg();
        renderArtifacts();
        renderCrl();
        announce("모든 필터가 초기화되었습니다.");
      });
    }

    renderGateSvg();
    renderArtifacts();
    renderCrl();
  }

  if (document.readyState === "loading") {
    document.addEventListener("DOMContentLoaded", initCmcLab);
  } else {
    initCmcLab();
  }
})();
