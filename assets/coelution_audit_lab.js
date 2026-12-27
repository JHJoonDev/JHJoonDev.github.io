(function () {
  'use strict';

  var SVG_NS = 'http://www.w3.org/2000/svg';
  var SQRT2 = Math.sqrt(2.0);
  var SQRT_PI = Math.sqrt(Math.PI);

  var PRESETS = {
    baseline: {
      label: '완전 분리 대조군 (Rs 1.55)',
      rs: 1.55,
      tail: 0.20,
      impPct: 4.0,
      noisePct: 0.15,
      rules: { mi01: false, mi02: false, mi03: false, mi04: false }
    },
    shoulder: {
      label: '꼬리끌림 숄더 은폐 (Rs 0.85)',
      rs: 0.85,
      tail: 0.70,
      impPct: 3.0,
      noisePct: 0.12,
      rules: { mi01: false, mi02: true, mi03: false, mi04: false }
    },
    trace: {
      label: '미량 유연물질 1.0% (ICH 보고 경계)',
      rs: 0.95,
      tail: 0.55,
      impPct: 1.0,
      noisePct: 0.08,
      rules: { mi01: true, mi02: false, mi03: false, mi04: true }
    },
    lowSnr: {
      label: '고노이즈 한계 경보 (SNR < 10)',
      rs: 0.70,
      tail: 0.90,
      impPct: 1.0,
      noisePct: 0.90,
      rules: { mi01: false, mi02: true, mi03: true, mi04: false }
    }
  };

  var AUDIT_RULES = {
    mi01: {
      id: '규칙 01',
      severity: '중대',
      title: '미검증 RT 구간 적분 억제(Inhibit Integration)',
      cfr: '21 CFR 211.160(b), 211.192',
      alcoa: 'Complete, Accurate',
      refCase: 'Unipack LLC (FDA WL #716621, 2025-12-19)',
      detail: '검증된 마스터 시험법 해시에 없는 보이드 볼륨 이후 RT 구간에 적분 억제를 설정해 미지 유연물질 피크 검출을 차단했습니다.'
    },
    mi02: {
      id: '규칙 02',
      severity: '중대',
      title: 'OOS → PASS 반복 재적분 / Skim 사후 전환',
      cfr: '21 CFR 211.194(a)',
      alcoa: 'Accurate, Consistent, Original',
      refCase: 'Intas Pharmaceuticals (FDA WL #652067, 2023-07-28)',
      detail: '동일 주입의 결과 버전이 3회 이상 생성되며 초기 OOS·OOT가 PASS로 전환되었거나, 주입 후 Valley-to-Valley·Tangent Skim 모드를 사후 변경했습니다.'
    },
    mi03: {
      id: '규칙 03',
      severity: '중대',
      title: '수동 적분 플래그(MM) 미표기 종이 출력',
      cfr: '21 CFR 211.194(a), 211.68(b)',
      alcoa: 'Original, Legible, Complete',
      refCase: 'Grupo Quimico SRL (FDA WL #674010, 2024-04-30)',
      detail: 'CDS 동적 결과 메타데이터에 수동 적분 플래그가 기록되어 있으나 전자서명 PDF·출력 보고서에는 수동 적분 표식이 누락되었습니다.'
    },
    mi04: {
      id: '규칙 04',
      severity: '높음',
      title: '분석자 무제한 메서드 편집 권한',
      cfr: '21 CFR 211.68(b) · EU GMP Annex 11',
      alcoa: 'Attributable, Consistent, Enduring',
      refCase: 'FOIA Form 483 Media ID 193887 (Chromeleon 7.3.2, 2023.01~2026.03)',
      detail: 'QC 분석자 역할에 Restricted/Custom Ruleset 통제 없이 무제한 메서드 편집 권한이 열려 있어 비승인 적분 파라미터 변경을 차단할 수 없습니다.'
    }
  };

  function el(tag, attrs, text) {
    var node = document.createElement(tag);
    if (attrs) {
      Object.keys(attrs).forEach(function (k) {
        if (attrs[k] !== undefined && attrs[k] !== null) {
          node.setAttribute(k, String(attrs[k]));
        }
      });
    }
    if (text !== undefined && text !== null) {
      node.textContent = String(text);
    }
    return node;
  }

  function svgEl(tag, attrs, text) {
    var node = document.createElementNS(SVG_NS, tag);
    if (attrs) {
      Object.keys(attrs).forEach(function (k) {
        if (attrs[k] !== undefined && attrs[k] !== null) {
          node.setAttribute(k, String(attrs[k]));
        }
      });
    }
    if (text !== undefined && text !== null) {
      node.textContent = String(text);
    }
    return node;
  }

  function clearNode(node) {
    while (node.firstChild) {
      node.removeChild(node.firstChild);
    }
  }

  // Scaled complementary error function erfcx(x) = exp(x^2) * erfc(x) for x >= 0
  // Abramowitz & Stegun 7.1.26 (max abs error < 1.5e-7) + asymptotic tail for x > 25
  function erfcxNonneg(x) {
    if (x <= 0) return 1.0;
    if (x > 25.0) {
      var inv = 1.0 / (x * x);
      return (1.0 / (SQRT_PI * x)) * (1.0 - 0.5 * inv + 0.75 * inv * inv);
    }
    var t = 1.0 / (1.0 + 0.3275911 * x);
    return t * (0.254829592 + t * (-0.284496736 + t * (1.421413741 + t * (-1.453152027 + t * 1.061405429))));
  }

  // Overflow-free unit-area Exponentially Modified Gaussian (matches emg_model.py)
  function emgUnit(t, mu, sigma, tau) {
    var dz = t - mu;
    var u = dz / sigma;
    if (tau < 1e-4) {
      if (Math.abs(u) > 11.0) return 0.0;
      return Math.exp(-0.5 * u * u) / (sigma * Math.sqrt(2.0 * Math.PI));
    }
    var z = (sigma / tau - u) / SQRT2;
    var g = Math.abs(u) < 11.0 ? Math.exp(-0.5 * u * u) : 0.0;
    var val;
    if (z >= 0.0) {
      val = g * erfcxNonneg(z);
    } else {
      var eArg = (sigma * sigma) / (2.0 * tau * tau) - dz / tau;
      var expTerm = eArg < -700.0 ? 0.0 : Math.exp(eArg);
      val = 2.0 * expTerm - g * erfcxNonneg(-z);
    }
    if (val < 0.0 || !isFinite(val)) return 0.0;
    return val / (2.0 * tau);
  }

  // Deterministic PRNG (Mulberry32) for reproducible baseline noise
  function makeNoise(n, seed) {
    var a = seed >>> 0;
    function rand() {
      a |= 0;
      a = (a + 0x6D2B79F5) | 0;
      var t = Math.imul(a ^ (a >>> 15), 1 | a);
      t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
      return ((t ^ (t >>> 14)) >>> 0) / 4294967296.0;
    }
    var out = new Float64Array(n);
    for (var i = 0; i < n; i += 2) {
      var u1 = Math.max(1e-9, rand());
      var u2 = rand();
      var r = Math.sqrt(-2.0 * Math.log(u1));
      var theta = 2.0 * Math.PI * u2;
      out[i] = r * Math.cos(theta);
      if (i + 1 < n) out[i + 1] = r * Math.sin(theta);
    }
    return out;
  }

  var UNIT_NOISE = makeNoise(320, 20261227);

  function smooth5(arr) {
    var n = arr.length;
    var out = new Float64Array(n);
    for (var i = 0; i < n; i++) {
      var acc = 0.0;
      var wsum = 0.0;
      for (var k = -2; k <= 2; k++) {
        var idx = i + k;
        if (idx >= 0 && idx < n) {
          var w = k === 0 ? 3.0 : (Math.abs(k) === 1 ? 2.0 : 1.0);
          acc += arr[idx] * w;
          wsum += w;
        }
      }
      out[i] = acc / wsum;
    }
    return out;
  }

  // Simulate composite waveform and compute Drop Perpendicular, Tangent Skim, and 2-EMG EM Deconvolution
  function runSimulation(params) {
    var N = 320;
    var tMin = 6.0;
    var tMax = 12.0;
    var dt = (tMax - tMin) / (N - 1);

    var sigma1 = 0.16;
    var tau1 = Math.max(0.0, params.tail * sigma1);
    var sigma2 = 0.14;
    var tau2 = 0.45 * tau1;

    var mu1 = 8.40;
    var tr1 = mu1 + tau1;
    var eff1 = Math.sqrt(sigma1 * sigma1 + tau1 * tau1);
    var eff2 = Math.sqrt(sigma2 * sigma2 + tau2 * tau2);
    // USP/EP Resolution Rs = 2*(tR2 - tR1) / (W1 + W2) where W_k = 4 * sigma_eff_k
    var deltaTr = 2.0 * params.rs * (eff1 + eff2);
    var tr2 = tr1 + deltaTr;
    var mu2 = tr2 - tau2;

    var trueImpArea = params.impPct;
    var trueMainArea = 100.0 - trueImpArea;

    var tGrid = new Float64Array(N);
    var yMain = new Float64Array(N);
    var yImp = new Float64Array(N);
    var yClean = new Float64Array(N);
    var maxMain = 0.0;
    var maxImp = 0.0;
    var maxClean = 0.0;

    for (var i = 0; i < N; i++) {
      var t = tMin + i * dt;
      tGrid[i] = t;
      var m = trueMainArea * emgUnit(t, mu1, sigma1, tau1);
      var imp = trueImpArea * emgUnit(t, mu2, sigma2, tau2);
      yMain[i] = m;
      yImp[i] = imp;
      yClean[i] = m + imp;
      if (m > maxMain) maxMain = m;
      if (imp > maxImp) maxImp = imp;
      if (yClean[i] > maxClean) maxClean = yClean[i];
    }

    var noiseRms = (params.noisePct / 100.0) * maxMain;
    var yObs = new Float64Array(N);
    for (var j = 0; j < N; j++) {
      yObs[j] = yClean[j] + noiseRms * UNIT_NOISE[j];
    }

    var minorSnr = noiseRms > 1e-9 ? maxImp / noiseRms : 999.0;
    var ySmooth = smooth5(yObs);

    // 1. Find main apex and check for a genuine valley + secondary apex (Drop Perpendicular & Tangent Skim)
    var mainApexIdx = 0;
    for (var k = 1; k < N; k++) {
      if (ySmooth[k] > ySmooth[mainApexIdx]) mainApexIdx = k;
    }

    var valleyIdx = -1;
    var riderApexIdx = -1;
    var minThreshold = Math.max(3.0 * noiseRms, 0.0008 * maxMain);
    var runningMinIdx = mainApexIdx;
    var runningMinVal = ySmooth[mainApexIdx];
    for (var s = mainApexIdx + 3; s < N - 4; s++) {
      if (ySmooth[s] < runningMinVal) {
        runningMinVal = ySmooth[s];
        runningMinIdx = s;
      } else if (
        ySmooth[s] > runningMinVal + minThreshold &&
        ySmooth[s] >= ySmooth[s - 1] &&
        ySmooth[s] >= ySmooth[s + 1] &&
        ySmooth[s] >= ySmooth[s - 2] &&
        ySmooth[s] >= ySmooth[s + 2]
      ) {
        valleyIdx = runningMinIdx;
        riderApexIdx = s;
        for (var r = s + 1; r < Math.min(N - 2, s + 25); r++) {
          if (ySmooth[r] > ySmooth[riderApexIdx]) riderApexIdx = r;
          else if (ySmooth[r] < ySmooth[riderApexIdx] - minThreshold) break;
        }
        break;
      }
    }

    var totalPosArea = 0.0;
    for (var a = 0; a < N; a++) {
      if (yObs[a] > 0.0) totalPosArea += yObs[a] * dt;
    }

    // Drop Perpendicular integration
    var dropDetected = valleyIdx > 0 && riderApexIdx > valleyIdx;
    var dropImpArea = 0.0;
    if (dropDetected) {
      var rightA = 0.0;
      for (var d = valleyIdx; d < N; d++) {
        if (yObs[d] > 0.0) rightA += yObs[d] * dt;
      }
      dropImpArea = rightA;
    }
    var dropImpPct = totalPosArea > 1e-9 ? (dropImpArea / totalPosArea) * 100.0 : 0.0;
    var dropRelErr = dropDetected ? ((dropImpPct - trueImpArea) / trueImpArea) * 100.0 : -100.0;

    // Tangent Skim integration (matches integrators.py _tangent lower-hull slope search)
    var skimDetected = dropDetected;
    var skimImpArea = 0.0;
    var skimTouchIdx = -1;
    var skimLine = null;
    if (skimDetected) {
      var yv = Math.max(0.0, ySmooth[valleyIdx]);
      var bestJ = Math.min(N - 1, riderApexIdx + 12);
      var bestSlope = Infinity;
      var endSearch = Math.min(N - 1, riderApexIdx + 80);
      for (var tj = riderApexIdx + 2; tj <= endSearch; tj++) {
        var yj = Math.max(0.0, ySmooth[tj]);
        var slope = (yj - yv) / (tj - valleyIdx);
        if (slope < bestSlope) {
          bestSlope = slope;
          bestJ = tj;
        }
        if (yj <= 1.2 * noiseRms && tj > riderApexIdx + 8) {
          break;
        }
      }
      skimTouchIdx = bestJ;
      skimLine = new Float64Array(N);
      var yEnd = Math.max(0.0, ySmooth[skimTouchIdx]);
      var span = Math.max(1, skimTouchIdx - valleyIdx);
      for (var ti = valleyIdx; ti <= skimTouchIdx; ti++) {
        var frac = (ti - valleyIdx) / span;
        var lVal = yv + frac * (yEnd - yv);
        skimLine[ti] = lVal;
        var above = yObs[ti] - lVal;
        if (above > 0.0) skimImpArea += above * dt;
      }
    }
    var skimImpPct = totalPosArea > 1e-9 ? (skimImpArea / totalPosArea) * 100.0 : 0.0;
    var skimRelErr = skimDetected ? ((skimImpPct - trueImpArea) / trueImpArea) * 100.0 : -100.0;

    // 2. Optimal 1-component EMG fit (variable projection on mu1_single)
    function eval1Peak(candMu) {
      var num = 0.0, den = 0.0;
      for (var p = 0; p < N; p++) {
        var hv = emgUnit(tGrid[p], candMu, sigma1, tau1);
        num += hv * yObs[p];
        den += hv * hv;
      }
      var amp = den > 1e-12 ? Math.max(0.0, num / den) : 0.0;
      var rss = 0.0;
      for (var q = 0; q < N; q++) {
        var diff = yObs[q] - amp * emgUnit(tGrid[q], candMu, sigma1, tau1);
        rss += diff * diff;
      }
      return { mu: candMu, amp: amp, rss: rss };
    }

    var best1 = eval1Peak(mu1);
    var step1 = 0.04;
    for (var s1 = 0; s1 < 10; s1++) {
      var left1 = eval1Peak(best1.mu - step1);
      var right1 = eval1Peak(best1.mu + step1);
      if (left1.rss < best1.rss && left1.rss <= right1.rss) best1 = left1;
      else if (right1.rss < best1.rss) best1 = right1;
      else step1 *= 0.5;
    }

    var resid1 = new Float64Array(N);
    var rss1 = best1.rss;
    for (var q1 = 0; q1 < N; q1++) {
      resid1[q1] = yObs[q1] - best1.amp * emgUnit(tGrid[q1], best1.mu, sigma1, tau1);
    }
    var resid1Smooth = smooth5(resid1);
    var maxLobeVal = 0.0;
    var maxLobeIdx = mainApexIdx + 10;
    for (var b = mainApexIdx + 3; b < N - 3; b++) {
      if (resid1Smooth[b] > maxLobeVal) {
        maxLobeVal = resid1Smooth[b];
        maxLobeIdx = b;
      }
    }
    var hiddenAlert = maxLobeVal > Math.max(2.6 * noiseRms, 0.0012 * maxMain);

    // 3. 2-Component EMG Variable-Projection Deconvolution (exact 2x2 NNLS + monotonic coordinate refinement)
    function eval2Peak(cMu1, cMu2) {
      if (cMu2 < cMu1 + 0.14 || cMu2 > tMax - 0.30 || cMu1 < 7.60 || cMu1 > 9.00) {
        return { mu1: cMu1, mu2: cMu2, a1: 0, a2: 0, rss: Infinity };
      }
      var s11 = 0.0, s12 = 0.0, s22 = 0.0, b1 = 0.0, b2 = 0.0;
      for (var c = 0; c < N; c++) {
        var v1 = emgUnit(tGrid[c], cMu1, sigma1, tau1);
        var v2 = emgUnit(tGrid[c], cMu2, sigma2, tau2);
        s11 += v1 * v1;
        s12 += v1 * v2;
        s22 += v2 * v2;
        b1 += v1 * yObs[c];
        b2 += v2 * yObs[c];
      }
      var det = s11 * s22 - s12 * s12;
      var a1 = 0.0, a2 = 0.0;
      if (det > 1e-12) {
        var candA1 = (s22 * b1 - s12 * b2) / det;
        var candA2 = (s11 * b2 - s12 * b1) / det;
        if (candA1 >= 0.0 && candA2 >= 0.0) {
          a1 = candA1;
          a2 = candA2;
        } else if (candA2 < 0.0) {
          a1 = Math.max(0.0, b1 / Math.max(1e-12, s11));
          a2 = 0.0;
        } else {
          a1 = 0.0;
          a2 = Math.max(0.0, b2 / Math.max(1e-12, s22));
        }
      }
      var rss = 0.0;
      for (var fi = 0; fi < N; fi++) {
        var d2 = yObs[fi] - (a1 * emgUnit(tGrid[fi], cMu1, sigma1, tau1) + a2 * emgUnit(tGrid[fi], cMu2, sigma2, tau2));
        rss += d2 * d2;
      }
      return { mu1: cMu1, mu2: cMu2, a1: a1, a2: a2, rss: rss };
    }

    // Coarse global scan for mu2
    var best2 = eval2Peak(best1.mu, Math.min(tMax - 0.35, Math.max(best1.mu + 0.16, tGrid[maxLobeIdx] - tau2)));
    for (var gi = 0; gi <= 30; gi++) {
      var candMu2 = best1.mu + 0.18 + gi * 0.075;
      if (candMu2 > tMax - 0.32) break;
      var trial = eval2Peak(best1.mu, candMu2);
      if (trial.rss < best2.rss) best2 = trial;
    }

    // Monotonic coordinate refinement on (mu1, mu2)
    var step2 = 0.06;
    for (var iter = 0; iter < 16; iter++) {
      var improved = false;
      var cands = [
        eval2Peak(best2.mu1 - step2, best2.mu2),
        eval2Peak(best2.mu1 + step2, best2.mu2),
        eval2Peak(best2.mu1, best2.mu2 - step2),
        eval2Peak(best2.mu1, best2.mu2 + step2)
      ];
      for (var ci = 0; ci < cands.length; ci++) {
        if (cands[ci].rss < best2.rss) {
          best2 = cands[ci];
          improved = true;
        }
      }
      if (!improved) {
        step2 *= 0.5;
        if (step2 < 0.002) break;
      }
    }

    var estMu1 = best2.mu1;
    var estMu2 = best2.mu2;
    var estA1 = best2.a1;
    var estA2 = best2.a2;

    var yFit1 = new Float64Array(N);
    var yFit2 = new Float64Array(N);
    var yFitSum = new Float64Array(N);
    var resid2 = new Float64Array(N);
    var rss2 = best2.rss;
    for (var fi2 = 0; fi2 < N; fi2++) {
      yFit1[fi2] = estA1 * emgUnit(tGrid[fi2], estMu1, sigma1, tau1);
      yFit2[fi2] = estA2 * emgUnit(tGrid[fi2], estMu2, sigma2, tau2);
      yFitSum[fi2] = yFit1[fi2] + yFit2[fi2];
      resid2[fi2] = yObs[fi2] - yFitSum[fi2];
    }

    var deltaBic = N * Math.log(Math.max(1e-12, rss1) / Math.max(1e-12, rss2)) - 2.0 * Math.log(N);
    var emDetected = deltaBic > 12.0 && estA2 > 0.15 && minorSnr >= 4.0;
    var emTotal = estA1 + estA2;
    var emImpPct = emDetected && emTotal > 1e-9 ? (estA2 / emTotal) * 100.0 : 0.0;
    var emRelErr = emDetected ? ((emImpPct - trueImpArea) / trueImpArea) * 100.0 : -100.0;

    return {
      tGrid: tGrid,
      tMin: tMin,
      tMax: tMax,
      maxY: Math.max(maxClean, maxMain) * 1.12,
      noiseRms: noiseRms,
      minorSnr: minorSnr,
      tr1: tr1,
      tr2: tr2,
      trueMainArea: trueMainArea,
      trueImpArea: trueImpArea,
      yMain: yMain,
      yImp: yImp,
      yObs: yObs,
      yFit1: yFit1,
      yFit2: yFit2,
      yFitSum: yFitSum,
      resid1: resid1,
      resid1Smooth: resid1Smooth,
      resid2: resid2,
      valleyIdx: valleyIdx,
      riderApexIdx: riderApexIdx,
      skimTouchIdx: skimTouchIdx,
      skimLine: skimLine,
      hiddenAlert: hiddenAlert,
      deltaBic: deltaBic,
      drop: { detected: dropDetected, impPct: dropImpPct, relErr: dropRelErr },
      skim: { detected: skimDetected, impPct: skimImpPct, relErr: skimRelErr },
      em: { detected: emDetected, impPct: emImpPct, relErr: emRelErr }
    };
  }

  if (typeof module !== 'undefined' && module.exports) {
    module.exports = { erfcxNonneg: erfcxNonneg, emgUnit: emgUnit, runSimulation: runSimulation, PRESETS: PRESETS, AUDIT_RULES: AUDIT_RULES };
    return;
  }

  function fmtPct(v) {
    return v.toFixed(2) + '%';
  }

  function fmtSignedPct(v) {
    var sign = v > 0 ? '+' : '';
    return sign + v.toFixed(1) + '%';
  }

  function buildPath(tGrid, yArr, mapX, mapY, startIdx, endIdx) {
    var s = startIdx || 0;
    var e = endIdx !== undefined ? endIdx : tGrid.length - 1;
    var parts = [];
    for (var i = s; i <= e; i++) {
      parts.push((i === s ? 'M' : 'L') + mapX(tGrid[i]).toFixed(1) + ',' + mapY(yArr[i]).toFixed(1));
    }
    return parts.join(' ');
  }

  function initWidget() {
    var root = document.getElementById('coelutionAuditLab');
    if (!root) return;

    var state = {
      rs: 0.85,
      tail: 0.70,
      impPct: 3.0,
      noisePct: 0.12,
      showDrop: true,
      showSkim: true,
      showEm: true,
      rules: { mi01: false, mi02: true, mi03: false, mi04: false }
    };

    var rsSlider = document.getElementById('coelRsSlider');
    var tailSlider = document.getElementById('coelTailSlider');
    var impSlider = document.getElementById('coelImpSlider');
    var noiseSlider = document.getElementById('coelNoiseSlider');

    var rsVal = document.getElementById('coelRsVal');
    var tailVal = document.getElementById('coelTailVal');
    var impVal = document.getElementById('coelImpVal');
    var noiseVal = document.getElementById('coelNoiseVal');

    var chromSvg = document.getElementById('coelChromSvg');
    var residSvg = document.getElementById('coelResidSvg');
    var metricsBody = document.getElementById('coelMetricsBody');
    var verdictBanner = document.getElementById('coelVerdictLine');
    var auditVerdict = document.getElementById('coelAuditVerdict');
    var auditList = document.getElementById('coelAuditTriggers');
    var liveStatus = document.getElementById('coelLiveStatus');

    var presetBtns = Array.prototype.slice.call(root.querySelectorAll('[data-coel-preset]'));
    var overlayChecks = {
      drop: document.getElementById('coelShowDrop'),
      skim: document.getElementById('coelShowSkim'),
      em: document.getElementById('coelShowEm')
    };
    var ruleChecks = {
      mi01: document.getElementById('coelRuleMi01'),
      mi02: document.getElementById('coelRuleMi02'),
      mi03: document.getElementById('coelRuleMi03'),
      mi04: document.getElementById('coelRuleMi04')
    };

    var tabs = Array.prototype.slice.call(root.querySelectorAll('[data-coel-tab]'));
    var panels = Array.prototype.slice.call(root.querySelectorAll('[data-coel-panel]'));
    var presetsBar = root.querySelector('.coel-presets');
    function activateTab(tabId) {
      if (presetsBar) { presetsBar.hidden = (tabId !== 'sim'); }
      tabs.forEach(function (t) {
        var active = t.getAttribute('data-coel-tab') === tabId;
        t.setAttribute('aria-selected', active ? 'true' : 'false');
        t.setAttribute('tabindex', active ? '0' : '-1');
      });
      panels.forEach(function (p) {
        var match = p.getAttribute('data-coel-panel') === tabId;
        p.hidden = !match;
      });
    }
    tabs.forEach(function (t, idx) {
      t.addEventListener('click', function () {
        activateTab(t.getAttribute('data-coel-tab'));
      });
      t.addEventListener('keydown', function (ev) {
        if (ev.key === 'ArrowRight' || ev.key === 'ArrowLeft') {
          ev.preventDefault();
          var nextIdx = (idx + (ev.key === 'ArrowRight' ? 1 : -1) + tabs.length) % tabs.length;
          tabs[nextIdx].focus();
          activateTab(tabs[nextIdx].getAttribute('data-coel-tab'));
        }
      });
    });

    function syncInputsFromState() {
      if (rsSlider) rsSlider.value = state.rs.toFixed(2);
      if (tailSlider) tailSlider.value = state.tail.toFixed(2);
      if (impSlider) impSlider.value = state.impPct.toFixed(1);
      if (noiseSlider) noiseSlider.value = state.noisePct.toFixed(2);

      if (rsVal) rsVal.textContent = 'Rs ' + state.rs.toFixed(2);
      if (tailVal) tailVal.textContent = state.tail.toFixed(2);
      if (impVal) impVal.textContent = state.impPct.toFixed(1) + '%';
      if (noiseVal) noiseVal.textContent = state.noisePct.toFixed(2) + '%';

      Object.keys(ruleChecks).forEach(function (k) {
        if (ruleChecks[k]) ruleChecks[k].checked = !!state.rules[k];
      });
    }

    function renderChromSvg(sim) {
      if (!chromSvg) return;
      clearNode(chromSvg);
      var rectW = chromSvg.getBoundingClientRect ? chromSvg.getBoundingClientRect().width : 0;
      var isCompact = (rectW > 0 ? rectW : window.innerWidth) < 520;
      var W = isCompact ? 390 : 760, H = isCompact ? 260 : 310;
      chromSvg.setAttribute('viewBox', '0 0 ' + W + ' ' + H);
      var padL = isCompact ? 38 : 56, padR = isCompact ? 16 : 36, padT = isCompact ? 28 : 24, padB = isCompact ? 42 : 42;
      var plotW = W - padL - padR;
      var plotH = H - padT - padB;

      function mapX(t) {
        return padL + ((t - sim.tMin) / (sim.tMax - sim.tMin)) * plotW;
      }
      function mapY(y) {
        var clamped = Math.max(-0.04 * sim.maxY, Math.min(sim.maxY, y));
        return padT + plotH - (clamped / sim.maxY) * plotH;
      }

      var tickStep = isCompact ? 2 : 1;
      for (var tTick = 6; tTick <= 12; tTick += tickStep) {
        var gx = mapX(tTick);
        chromSvg.appendChild(svgEl('line', { x1: gx, y1: padT, x2: gx, y2: padT + plotH, class: 'coel-svg-grid' }));
        var anchor = tTick === 12 ? 'end' : (tTick === 6 ? 'start' : 'middle');
        chromSvg.appendChild(svgEl('text', { x: gx, y: H - 14, 'text-anchor': anchor, class: 'coel-svg-axis' }, tTick.toFixed(1) + ' min'));
      }
      var baseY = mapY(0);
      chromSvg.appendChild(svgEl('line', { x1: padL, y1: baseY, x2: W - padR, y2: baseY, class: 'coel-svg-baseline' }));
      chromSvg.appendChild(svgEl('line', { x1: padL, y1: padT, x2: padL, y2: padT + plotH, class: 'coel-svg-baseline' }));
      chromSvg.appendChild(svgEl('text', { x: padL + 4, y: padT - 10, class: 'coel-svg-axis' }, 'mAU'));

      var impAreaD = buildPath(sim.tGrid, sim.yImp, mapX, mapY) +
        ' L' + mapX(sim.tMax).toFixed(1) + ',' + baseY.toFixed(1) +
        ' L' + mapX(sim.tMin).toFixed(1) + ',' + baseY.toFixed(1) + ' Z';
      chromSvg.appendChild(svgEl('path', { d: impAreaD, class: 'coel-svg-true-imp-fill' }));

      chromSvg.appendChild(svgEl('path', { d: buildPath(sim.tGrid, sim.yMain, mapX, mapY), class: 'coel-svg-true-main' }));
      chromSvg.appendChild(svgEl('path', { d: buildPath(sim.tGrid, sim.yImp, mapX, mapY), class: 'coel-svg-true-imp' }));

      if (state.showDrop && sim.drop.detected && sim.valleyIdx > 0) {
        var vx = mapX(sim.tGrid[sim.valleyIdx]);
        var vy = mapY(sim.yObs[sim.valleyIdx]);
        chromSvg.appendChild(svgEl('line', { x1: vx, y1: vy, x2: vx, y2: baseY, class: 'coel-svg-drop-line' }));
        chromSvg.appendChild(svgEl('circle', { cx: vx, cy: vy, r: 4, class: 'coel-svg-drop-dot' }));
        chromSvg.appendChild(svgEl('text', { x: vx + 6, y: Math.max(padT + 16, vy - 8), class: 'coel-svg-label-drop' }, '수직 분할'));
      }

      if (state.showSkim && sim.skim.detected && sim.valleyIdx > 0 && sim.skimTouchIdx > sim.valleyIdx && sim.skimLine) {
        var sx1 = mapX(sim.tGrid[sim.valleyIdx]);
        var sy1 = mapY(sim.skimLine[sim.valleyIdx]);
        var sx2 = mapX(sim.tGrid[sim.skimTouchIdx]);
        var sy2 = mapY(sim.skimLine[sim.skimTouchIdx]);
        chromSvg.appendChild(svgEl('line', { x1: sx1, y1: sy1, x2: sx2, y2: sy2, class: 'coel-svg-skim-line' }));
        chromSvg.appendChild(svgEl('circle', { cx: sx2, cy: sy2, r: 3.5, class: 'coel-svg-skim-dot' }));
      }

      if (state.showEm && sim.em.detected) {
        chromSvg.appendChild(svgEl('path', { d: buildPath(sim.tGrid, sim.yFit2, mapX, mapY), class: 'coel-svg-em-imp' }));
      }

      chromSvg.appendChild(svgEl('path', { d: buildPath(sim.tGrid, sim.yObs, mapX, mapY), class: 'coel-svg-obs' }));

      var mainPeakX = mapX(sim.tr1);
      chromSvg.appendChild(svgEl('text', { x: mainPeakX, y: padT + 14, 'text-anchor': 'middle', class: 'coel-svg-label-main' }, '주성분 API (tR ' + sim.tr1.toFixed(2) + ')'));

      var impIdx = Math.min(sim.tGrid.length - 1, Math.max(0, Math.round((sim.tr2 - sim.tMin) / ((sim.tMax - sim.tMin) / 319))));
      var impPeakX = isCompact ? Math.min(W - padR - 2, mapX(sim.tr2) + 86) : Math.min(W - padR - 92, mapX(sim.tr2) + 18);
      var impPeakY = isCompact ? Math.min(padT + plotH - 28, mapY(sim.yObs[impIdx]) - 22) : Math.max(padT + 38, mapY(sim.yObs[impIdx]) - 16);
      chromSvg.appendChild(svgEl('text', { x: impPeakX, y: impPeakY, 'text-anchor': isCompact ? 'end' : 'start', class: 'coel-svg-label-imp' }, '유연물질 ' + sim.trueImpArea.toFixed(1) + '%'));
    }

    function renderResidSvg(sim) {
      if (!residSvg) return;
      clearNode(residSvg);
      var rectW = residSvg.getBoundingClientRect ? residSvg.getBoundingClientRect().width : 0;
      var isCompact = (rectW > 0 ? rectW : window.innerWidth) < 520;
      var W = isCompact ? 390 : 760, H = isCompact ? 128 : 114;
      residSvg.setAttribute('viewBox', '0 0 ' + W + ' ' + H);
      var padL = isCompact ? 44 : 56, padR = isCompact ? 18 : 36, padT = isCompact ? 32 : 26, padB = isCompact ? 20 : 20;
      var plotW = W - padL - padR;
      var plotH = H - padT - padB;

      var maxAbs = Math.max(4.0 * sim.noiseRms, 0.015 * sim.maxY);
      for (var i = 0; i < sim.resid1Smooth.length; i++) {
        var a1 = Math.abs(sim.resid1Smooth[i]);
        var a2 = Math.abs(sim.resid2[i]);
        if (a1 > maxAbs) maxAbs = a1;
        if (a2 > maxAbs) maxAbs = a2;
      }
      maxAbs *= 1.15;

      function mapX(t) {
        return padL + ((t - sim.tMin) / (sim.tMax - sim.tMin)) * plotW;
      }
      function mapY(r) {
        return padT + plotH * 0.5 - (r / maxAbs) * (plotH * 0.48);
      }

      var bandTop = mapY(2.0 * sim.noiseRms);
      var bandBot = mapY(-2.0 * sim.noiseRms);
      residSvg.appendChild(svgEl('rect', { x: padL, y: bandTop, width: plotW, height: Math.max(1, bandBot - bandTop), class: 'coel-svg-band' }));
      residSvg.appendChild(svgEl('line', { x1: padL, y1: mapY(0), x2: W - padR, y2: mapY(0), class: 'coel-svg-baseline' }));
      residSvg.appendChild(svgEl('text', { x: padL, y: 15, class: 'coel-svg-axis' }, '잔차'));
      residSvg.appendChild(svgEl('text', { x: W - padR, y: 15, 'text-anchor': 'end', class: 'coel-svg-axis' }, isCompact ? '±2σ · 1피크(적) vs 2-EMG(실선)' : '±2σ 노이즈 대역 · 1피크 잔차(적색) vs 2-EMG 잔차(실선)'));

      residSvg.appendChild(svgEl('path', { d: buildPath(sim.tGrid, sim.resid1Smooth, mapX, mapY), class: 'coel-svg-resid-1' }));
      if (state.showEm && sim.em.detected) {
        residSvg.appendChild(svgEl('path', { d: buildPath(sim.tGrid, sim.resid2, mapX, mapY), class: 'coel-svg-resid-2' }));
      }
    }

    function renderMetricsTable(sim) {
      if (!metricsBody) return;
      clearNode(metricsBody);

      var rows = [
        {
          name: '수직 분할 (Drop Perpendicular)',
          est: sim.drop.detected ? fmtPct(sim.drop.impPct) : '미검출 (0.00%)',
          err: sim.drop.detected ? fmtSignedPct(sim.drop.relErr) : '-100.0%',
          status: sim.drop.detected
            ? (Math.abs(sim.drop.relErr) <= 15 ? '허용 근접' : '꼬리 면적 과대 포함')
            : '골짜기 소실 · 미검출',
          tone: !sim.drop.detected || Math.abs(sim.drop.relErr) > 25 ? 'is-alert' : 'is-ok'
        },
        {
          name: '탄젠트 스킴 (Tangent Skim)',
          est: sim.skim.detected ? fmtPct(sim.skim.impPct) : '미검출 (0.00%)',
          err: sim.skim.detected ? fmtSignedPct(sim.skim.relErr) : '-100.0%',
          status: sim.skim.detected
            ? (Math.abs(sim.skim.relErr) <= 15 ? '허용 근접' : '접선 절단 과소 추정')
            : '골짜기 소실 · 미검출',
          tone: !sim.skim.detected || Math.abs(sim.skim.relErr) > 25 ? 'is-alert' : 'is-ok'
        },
        {
          name: 'Multi-EMG EM 디컨볼루션',
          est: sim.em.detected ? fmtPct(sim.em.impPct) : 'BIC 한계 미검출',
          err: sim.em.detected ? fmtSignedPct(sim.em.relErr) : '-100.0%',
          status: sim.em.detected
            ? (Math.abs(sim.em.relErr) <= 15 ? '모델 분리 안정' : '저 SNR 분산 확대')
            : '정보량 한계(분리법 재개발 필요)',
          tone: sim.em.detected && Math.abs(sim.em.relErr) <= 15 ? 'is-ok' : 'is-warn'
        }
      ];

      rows.forEach(function (r) {
        var tr = el('tr');
        tr.appendChild(el('td', { 'data-label': '적분 방식' }, r.name));
        tr.appendChild(el('td', { 'data-label': '참값 면적', class: 'coel-num' }, fmtPct(sim.trueImpArea)));
        tr.appendChild(el('td', { 'data-label': '추정 면적', class: 'coel-num' }, r.est));
        tr.appendChild(el('td', { 'data-label': '상대 오차', class: 'coel-num ' + r.tone }, r.err));
        tr.appendChild(el('td', { 'data-label': '실무 판정', class: r.tone }, r.status));
        metricsBody.appendChild(tr);
      });

      if (verdictBanner) {
        var snrTxt = '유연물질 SNR ' + sim.minorSnr.toFixed(1);
        var bicTxt = 'ΔBIC ' + sim.deltaBic.toFixed(0);
        if (!sim.drop.detected && sim.hiddenAlert) {
          verdictBanner.textContent = '공용출 숄더 경보 (' + snrTxt + ' · ' + bicTxt + '): 골짜기가 사라져 수직 분할·탄젠트 스킴은 미검출이지만, 1피크 잔차에서 ±2σ를 넘는 숄더 로브가 포착되었습니다. 수동 적분 대신 PDA/LC-MS 확인 및 분리법 재개발이 필요합니다.';
          verdictBanner.className = 'coel-verdict-line is-alert';
        } else if (!sim.em.detected) {
          verdictBanner.textContent = '정보량 한계 (' + snrTxt + ' · ' + bicTxt + '): 노이즈 대비 신호가 낮거나 중첩이 과도해 수학적 디컨볼루션도 신뢰할 수 없습니다. 물리적 크로마토그래피 분리를 우선 확보해야 합니다.';
          verdictBanner.className = 'coel-verdict-line is-warn';
        } else if (sim.drop.detected && Math.abs(sim.drop.relErr) <= 15) {
          verdictBanner.textContent = '분리 양호 (' + snrTxt + ' · ' + bicTxt + '): 골짜기가 뚜렷해 자동 적분과 디컨볼루션 편차가 작습니다. 검증된 자동 적분 파라미터를 유지하세요.';
          verdictBanner.className = 'coel-verdict-line is-ok';
        } else {
          verdictBanner.textContent = '부분 중첩 주의 (' + snrTxt + ' · ' + bicTxt + '): 골짜기는 보이지만 수직 분할은 꼬리 면적을 과대 포함하고 탄젠트 스킴은 하부를 과소 절단합니다. 규칙 변경 시 SOP 근거와 감사 추적 검토가 필수입니다.';
          verdictBanner.className = 'coel-verdict-line is-warn';
        }
      }
    }

    function renderAuditPanel() {
      if (!auditVerdict || !auditList) return;
      clearNode(auditList);
      var activeKeys = Object.keys(AUDIT_RULES).filter(function (k) { return !!state.rules[k]; });
      var hasCritical = activeKeys.some(function (k) { return AUDIT_RULES[k].severity === '중대'; });

      if (activeKeys.length === 0) {
        auditVerdict.textContent = 'CDS 감사 추적 판정: PASS (위반 트리거 0건 · 잠긴 마스터 메소드 및 동적 전자 원본 검토 유지)';
        auditVerdict.className = 'coel-audit-verdict is-ok';
        auditList.appendChild(el('p', { class: 'coel-audit-empty' }, '현재 선택된 수동 적분·권한 위반 조건이 없습니다. 위 체크박스로 실제 FDA·EMA 적발 시나리오를 켜서 탐지 규칙을 확인해 보세요.'));
        return;
      }

      auditVerdict.textContent = 'CDS 감사 추적 판정: ' + (hasCritical ? '중대 출하 보류(Hold)' : '높음 권한 시정 필요') + ' (적발 규칙 ' + activeKeys.length + '건)';
      auditVerdict.className = 'coel-audit-verdict ' + (hasCritical ? 'is-alert' : 'is-warn');

      activeKeys.forEach(function (k) {
        var r = AUDIT_RULES[k];
        var item = el('div', { class: 'coel-audit-row' });
        var head = el('div', { class: 'coel-audit-row-head' });
        head.appendChild(el('span', { class: 'coel-rule-id ' + (r.severity === '중대' ? 'is-alert' : 'is-warn') }, r.id + ' · ' + r.severity));
        head.appendChild(el('strong', { class: 'coel-rule-title' }, r.title));
        item.appendChild(head);
        item.appendChild(el('p', { class: 'coel-rule-desc' }, r.detail));
        item.appendChild(el('p', { class: 'coel-rule-meta' }, '법령: ' + r.cfr + ' | 훼손 ALCOA+: ' + r.alcoa + ' | 사례: ' + r.refCase));
        auditList.appendChild(item);
      });
    }

    function updateAll(announce) {
      syncInputsFromState();
      var sim = runSimulation(state);
      renderChromSvg(sim);
      renderResidSvg(sim);
      renderMetricsTable(sim);
      renderAuditPanel();
      if (announce && liveStatus) {
        liveStatus.textContent = '시뮬레이션 갱신: Rs ' + state.rs.toFixed(2) + ', 유연물질 ' + state.impPct.toFixed(1) + '%, EM 추정 ' + (sim.em.detected ? fmtPct(sim.em.impPct) : '미검출');
      }
    }

    function bindSlider(slider, key) {
      if (!slider) return;
      slider.addEventListener('input', function () {
        state[key] = parseFloat(slider.value);
        presetBtns.forEach(function (b) { b.setAttribute('aria-pressed', 'false'); });
        updateAll(false);
      });
    }
    bindSlider(rsSlider, 'rs');
    bindSlider(tailSlider, 'tail');
    bindSlider(impSlider, 'impPct');
    bindSlider(noiseSlider, 'noisePct');

    if (overlayChecks.drop) overlayChecks.drop.addEventListener('change', function () { state.showDrop = overlayChecks.drop.checked; updateAll(false); });
    if (overlayChecks.skim) overlayChecks.skim.addEventListener('change', function () { state.showSkim = overlayChecks.skim.checked; updateAll(false); });
    if (overlayChecks.em) overlayChecks.em.addEventListener('change', function () { state.showEm = overlayChecks.em.checked; updateAll(false); });

    Object.keys(ruleChecks).forEach(function (k) {
      if (ruleChecks[k]) {
        ruleChecks[k].addEventListener('change', function () {
          state.rules[k] = ruleChecks[k].checked;
          renderAuditPanel();
        });
      }
    });

    presetBtns.forEach(function (btn) {
      btn.addEventListener('click', function () {
        var pid = btn.getAttribute('data-coel-preset');
        var p = PRESETS[pid];
        if (!p) return;
        state.rs = p.rs;
        state.tail = p.tail;
        state.impPct = p.impPct;
        state.noisePct = p.noisePct;
        state.rules = { mi01: p.rules.mi01, mi02: p.rules.mi02, mi03: p.rules.mi03, mi04: p.rules.mi04 };
        presetBtns.forEach(function (b) { b.setAttribute('aria-pressed', b === btn ? 'true' : 'false'); });
        updateAll(true);
      });
    });

    var resizeTimer = null;
    window.addEventListener('resize', function () {
      if (resizeTimer) window.clearTimeout(resizeTimer);
      resizeTimer = window.setTimeout(function () { updateAll(false); }, 120);
    });
    updateAll(false);
  }

  if (document.readyState === 'loading') {
    document.addEventListener('DOMContentLoaded', initWidget);
  } else {
    initWidget();
  }
})();
