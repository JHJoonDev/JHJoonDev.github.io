/* Zero-CDN Interactive Stage Pass-Rate, Comparator Fairness & Serum PK Lab
 * Exact 1:1 mirror of scripts/benchmark_funnel_widget.py::compute_benchmark_metrics
 */
(function (root) {
  'use strict';

  const CONTROLS = {
    gentamicin: { label: 'gentamicin (음성 대조 약물)', penetration: 0.15, note: '세포막 투과 극히 낮음 (세포 외 세척 전용)' },
    doxycycline: { label: '독시사이클린 (지용성 정균)', penetration: 0.55, note: '중등도 세포 내 축적 · 정균 비교 약물' },
    linezolid: { label: '리네졸리드 (임상 표준)', penetration: 0.70, note: '대식세포·조직 투과 우수 · 임상 비교 약물' },
    rifampicin: { label: '리팜피신 (대표 양성 표준)', penetration: 0.90, note: '높은 세포 내 투과·살균력 (단독 내성 주의)' },
  };

  const PRESETS = {
    apexduo: {
      synthesized: 60,
      solubleRate: 52 / 60,
      broadPct: 90.4,
      intraCondPct: 4.25,
      ctrlKey: 'gentamicin',
      doseRatio: 2.12,
      rawRatio: 1.72,
      serumHalfH: 1.0,
    },
    rifampicin: {
      synthesized: 60,
      solubleRate: 52 / 60,
      broadPct: 90.4,
      intraCondPct: 4.25,
      ctrlKey: 'rifampicin',
      doseRatio: 1.0,
      rawRatio: 1.72,
      serumHalfH: 1.0,
    },
    stabilized: {
      synthesized: 60,
      solubleRate: 0.90,
      broadPct: 80.0,
      intraCondPct: 22.0,
      ctrlKey: 'linezolid',
      doseRatio: 1.0,
      rawRatio: 1.72,
      serumHalfH: 4.5,
    },
  };

  function round4(x) {
    return Math.round(x * 10000) / 10000;
  }

  function computeBenchmarkMetrics(opts) {
    const synthesized = opts.synthesized != null ? opts.synthesized : 60;
    const solubleRate = opts.soluble_rate != null ? opts.soluble_rate : (52 / 60);
    const broadHitRate = opts.broad_hit_rate != null ? opts.broad_hit_rate : (47 / 52);
    const targetIntracellCondRate = opts.target_intracell_cond_rate != null ? opts.target_intracell_cond_rate : (2 / 47);
    const baselinePenetration = opts.baseline_penetration != null ? opts.baseline_penetration : 0.15;
    const molarDoseRatio = opts.molar_dose_ratio != null ? opts.molar_dose_ratio : (975 / 460);
    const rawInVivoRatio = opts.raw_in_vivo_ratio != null ? opts.raw_in_vivo_ratio : 1.72;
    const serum25HalfLifeH = opts.serum25_half_life_h != null ? opts.serum25_half_life_h : 1.0;
    const serum100Scale = opts.serum100_scale != null ? opts.serum100_scale : 2.8;

    const soluble = synthesized * solubleRate;
    const broadHits = soluble * broadHitRate;
    const intracellHits = broadHits * targetIntracellCondRate;
    const endToEndSolublePct = soluble > 0 ? (intracellHits / soluble) * 100.0 : 0.0;
    const endToEndSynthPct = synthesized > 0 ? (intracellHits / synthesized) * 100.0 : 0.0;
    const headlinePct = broadHitRate * 100.0;
    const funnelGapPp = headlinePct - endToEndSolublePct;

    const penetrationPenalty = Math.max(0.25, (1.0 - 0.65 * baselinePenetration) / (1.0 - 0.65 * 0.15));
    const doseFactor = 1.0 / Math.max(1.0, Math.pow(molarDoseRatio, 0.5));
    const adjustedMargin = rawInVivoRatio * penetrationPenalty * doseFactor;

    const tHalf100 = Math.max(0.08, serum25HalfLifeH / serum100Scale);
    const rem25_1h = 100.0 * Math.pow(0.5, 1.0 / serum25HalfLifeH);
    const rem25_3h = 100.0 * Math.pow(0.5, 3.0 / serum25HalfLifeH);
    const rem100_1h = 100.0 * Math.pow(0.5, 1.0 / tHalf100);
    const rem100_3h = 100.0 * Math.pow(0.5, 3.0 / tHalf100);
    const dosesPer6h = Math.max(1, Math.ceil(6.0 / Math.max(0.5, serum25HalfLifeH * 1.5)));

    return {
      synthesized: synthesized,
      soluble: round4(soluble),
      broad_hits: round4(broadHits),
      intracell_hits: round4(intracellHits),
      headline_pct: round4(headlinePct),
      end_to_end_soluble_pct: round4(endToEndSolublePct),
      end_to_end_synth_pct: round4(endToEndSynthPct),
      funnel_gap_pp: round4(funnelGapPp),
      adjusted_margin: round4(adjustedMargin),
      t_half_100: round4(tHalf100),
      rem_25_1h: round4(rem25_1h),
      rem_25_3h: round4(rem25_3h),
      rem_100_1h: round4(rem100_1h),
      rem_100_3h: round4(rem100_3h),
      doses_per_6h: dosesPer6h,
    };
  }

  if (typeof module !== 'undefined' && module.exports) {
    module.exports = { computeBenchmarkMetrics: computeBenchmarkMetrics, CONTROLS: CONTROLS, PRESETS: PRESETS };
  }

  if (typeof document === 'undefined') return;

  function init() {
    const host = document.getElementById('benchmarkFunnelLab');
    if (!host) return;

    const state = {
      preset: 'apexduo',
      synthesized: 60,
      solubleRate: 52 / 60,
      broadPct: 90.4,
      intraCondPct: 4.25,
      ctrlKey: 'gentamicin',
      doseRatio: 2.12,
      rawRatio: 1.72,
      serumHalfH: 1.0,
    };

    const elBroad = document.getElementById('bfBroadRate');
    const elIntra = document.getElementById('bfIntraCond');
    const elDose = document.getElementById('bfDoseRatio');
    const elSerum = document.getElementById('bfSerumHalf');

    const valBroad = document.getElementById('bfBroadRateVal');
    const valIntra = document.getElementById('bfIntraCondVal');
    const valDose = document.getElementById('bfDoseRatioVal');
    const valSerum = document.getElementById('bfSerumHalfVal');

    const mFunnel = document.getElementById('bfMetricFunnel');
    const mGap = document.getElementById('bfMetricGap');
    const mMargin = document.getElementById('bfMetricMargin');
    const mPk = document.getElementById('bfMetricPk');

    const funnelSvg = document.getElementById('bfFunnelSvg');
    const serumSvg = document.getElementById('bfSerumSvg');
    const funnelCap = document.getElementById('bfFunnelCap');
    const serumCap = document.getElementById('bfSerumCap');
    const auditBody = document.getElementById('bfAuditBody');

    const presetBtns = Array.from(host.querySelectorAll('[data-bf-preset]'));
    const ctrlBtns = Array.from(host.querySelectorAll('[data-bf-ctrl]'));

    function isDark() {
      return document.documentElement.getAttribute('data-theme') === 'dark';
    }

    function palette() {
      if (isDark()) {
        return {
          bg: '#1A1A1C',
          plot: '#131314',
          ink: '#EDEDEB',
          muted: '#B5B5AE',
          grid: '#333338',
          track: '#27272C',
          ok: '#4FD1C5',
          warn: '#FBBF24',
          bad: '#F87171',
        };
      }
      return {
        bg: '#FFFFFF',
        plot: '#FAF9F5',
        ink: '#171717',
        muted: '#4A4A46',
        grid: '#D6D3C8',
        track: '#EAE7DF',
        ok: '#0F6E66',
        warn: '#B45309',
        bad: '#C81E1E',
      };
    }

    function renderFunnelSvg(m) {
      const p = palette();
      const targetStage = Math.max(m.intracell_hits, Math.min(m.broad_hits, m.soluble * 0.1731));
      const rows = [
        { label: '수용성 진입', val: m.soluble, pct: 100.0, color: p.ink },
        { label: '12균주 MIC', val: m.broad_hits, pct: m.headline_pct, color: p.ok },
        { label: '표적 균주 진입', val: targetStage, pct: (targetStage / m.soluble) * 100.0, color: p.warn },
        { label: '세포 내 살균', val: m.intracell_hits, pct: m.end_to_end_soluble_pct, color: p.bad },
      ];
      const barX = 152;
      const barMaxW = 248;
      let body = '<rect x="0" y="0" width="540" height="310" fill="' + p.bg + '"/>';
      body += '<line x1="16" y1="26" x2="524" y2="26" stroke="' + p.grid + '" stroke-width="1.2"/>';

      rows.forEach(function (r, idx) {
        const y = 52 + idx * 58;
        const w = Math.max(4, Math.round((Math.min(100, r.pct) / 100) * barMaxW));
        body += '<text x="16" y="' + (y + 20) + '" font-size="15.5" font-weight="750" fill="' + (idx === 3 ? p.bad : p.ink) + '">' + r.label + '</text>';
        body += '<rect x="' + barX + '" y="' + y + '" width="' + barMaxW + '" height="28" fill="' + p.track + '"/>';
        body += '<rect x="' + barX + '" y="' + y + '" width="' + w + '" height="28" fill="' + r.color + '"/>';
        body += '<text x="524" y="' + (y + 20) + '" text-anchor="end" font-size="15.5" font-weight="800" fill="' + r.color + '">' + r.val.toFixed(1) + ' (' + r.pct.toFixed(1) + '%)</text>';
      });

      body += '<line x1="16" y1="274" x2="524" y2="274" stroke="' + p.grid + '" stroke-width="1.2"/>';
      body += '<text x="16" y="298" font-size="15" font-weight="750" fill="' + p.muted + '">합성 ' + m.synthesized + '종 대비 최종 수율 ' + m.end_to_end_synth_pct.toFixed(1) + '% · 격차 -' + m.funnel_gap_pp.toFixed(1) + '%p</text>';
      funnelSvg.innerHTML = body;
    }

    function renderSerumSvg(m) {
      const p = palette();
      const x0 = 64, x1 = 516, y0 = 36, y1 = 236;
      const w = x1 - x0, h = y1 - y0;
      const toX = function (t) { return x0 + (t / 6.0) * w; };
      const toY = function (pct) { return y1 - (pct / 100.0) * h; };

      const pts25 = [];
      const pts100 = [];
      for (let i = 0; i <= 30; i += 1) {
        const t = (i / 30) * 6.0;
        const c25 = 100.0 * Math.pow(0.5, t / state.serumHalfH);
        const c100 = 100.0 * Math.pow(0.5, t / m.t_half_100);
        pts25.push(toX(t).toFixed(1) + ',' + toY(c25).toFixed(1));
        pts100.push(toX(t).toFixed(1) + ',' + toY(c100).toFixed(1));
      }

      let body = '<rect x="0" y="0" width="540" height="310" fill="' + p.bg + '"/>';
      body += '<rect x="' + x0 + '" y="' + y0 + '" width="' + w + '" height="' + h + '" fill="' + p.plot + '" stroke="' + p.grid + '" stroke-width="1.2"/>';
      body += '<line x1="' + x0 + '" y1="' + toY(50).toFixed(1) + '" x2="' + x1 + '" y2="' + toY(50).toFixed(1) + '" stroke="' + p.grid + '" stroke-width="1.2" stroke-dasharray="6 5"/>';
      body += '<text x="' + (x0 - 8) + '" y="' + (y0 + 6) + '" text-anchor="end" font-size="15" font-weight="700" fill="' + p.muted + '">100%</text>';
      body += '<text x="' + (x0 - 8) + '" y="' + (toY(50) + 5).toFixed(1) + '" text-anchor="end" font-size="15" font-weight="700" fill="' + p.muted + '">50%</text>';
      body += '<text x="' + (x0 - 8) + '" y="' + (y1 + 5) + '" text-anchor="end" font-size="15" font-weight="700" fill="' + p.muted + '">0%</text>';

      [0, 1.5, 3.0, 4.5, 6.0].forEach(function (t) {
        const tx = toX(t).toFixed(1);
        if (t > 0 && t < 6) {
          body += '<line x1="' + tx + '" y1="' + y0 + '" x2="' + tx + '" y2="' + y1 + '" stroke="' + p.grid + '" stroke-width="1" stroke-dasharray="3 4"/>';
        }
        body += '<text x="' + tx + '" y="' + (y1 + 22) + '" text-anchor="middle" font-size="15" font-weight="700" fill="' + p.muted + '">' + t.toFixed(1) + 'h</text>';
      });

      body += '<polyline points="' + pts25.join(' ') + '" fill="none" stroke="' + p.ok + '" stroke-width="3.6"/>';
      body += '<polyline points="' + pts100.join(' ') + '" fill="none" stroke="' + p.bad + '" stroke-width="3.2" stroke-dasharray="7 5"/>';

      const hx25 = toX(Math.min(6, state.serumHalfH)).toFixed(1);
      body += '<circle cx="' + hx25 + '" cy="' + toY(50).toFixed(1) + '" r="6" fill="' + p.ok + '" stroke="' + p.bg + '" stroke-width="2"/>';
      body += '<line x1="' + x0 + '" y1="' + y1 + '" x2="' + x1 + '" y2="' + y1 + '" stroke="' + p.ink + '" stroke-width="1.8"/>';
      body += '<line x1="' + x0 + '" y1="' + y0 + '" x2="' + x0 + '" y2="' + y1 + '" stroke="' + p.ink + '" stroke-width="1.8"/>';

      body += '<rect x="180" y="46" width="16" height="4" fill="' + p.ok + '"/>';
      body += '<text x="202" y="54" font-size="15" font-weight="800" fill="' + p.ok + '">25% 혈청 (t1/2 ' + state.serumHalfH.toFixed(1) + 'h)</text>';
      body += '<rect x="180" y="72" width="16" height="4" fill="' + p.bad + '"/>';
      body += '<text x="202" y="80" font-size="15" font-weight="800" fill="' + p.bad + '">100% 추정 (t1/2 ' + m.t_half_100.toFixed(2) + 'h)</text>';
      body += '<text x="290" y="294" text-anchor="middle" font-size="15" font-weight="750" fill="' + p.muted + '">경과 시간 (0~6시간) · 6시간 권장 투여 횟수 약 ' + m.doses_per_6h + '회</text>';
      serumSvg.innerHTML = body;
    }

    function syncControls() {
      elBroad.value = String(state.broadPct);
      elIntra.value = String(state.intraCondPct);
      elDose.value = String(state.doseRatio);
      elSerum.value = String(state.serumHalfH);

      presetBtns.forEach(function (b) {
        b.setAttribute('aria-pressed', b.getAttribute('data-bf-preset') === state.preset ? 'true' : 'false');
      });
      ctrlBtns.forEach(function (b) {
        b.setAttribute('aria-pressed', b.getAttribute('data-bf-ctrl') === state.ctrlKey ? 'true' : 'false');
      });
    }

    function render() {
      const ctrl = CONTROLS[state.ctrlKey] || CONTROLS.gentamicin;
      const m = computeBenchmarkMetrics({
        synthesized: state.synthesized,
        soluble_rate: state.solubleRate,
        broad_hit_rate: state.broadPct / 100.0,
        target_intracell_cond_rate: state.intraCondPct / 100.0,
        baseline_penetration: ctrl.penetration,
        molar_dose_ratio: state.doseRatio,
        raw_in_vivo_ratio: state.rawRatio,
        serum25_half_life_h: state.serumHalfH,
        serum100_scale: 2.8,
      });

      valBroad.textContent = state.broadPct.toFixed(1) + '%';
      valIntra.textContent = state.intraCondPct.toFixed(2) + '%';
      valDose.textContent = state.doseRatio.toFixed(2) + '×';
      valSerum.textContent = state.serumHalfH.toFixed(2) + ' h';

      mFunnel.textContent = m.headline_pct.toFixed(1) + '% → ' + m.end_to_end_soluble_pct.toFixed(1) + '%';
      mFunnel.className = 'rdlab-metric-val ' + (m.end_to_end_soluble_pct < 10 ? 'is-alert' : 'is-ok');

      mGap.textContent = '-' + m.funnel_gap_pp.toFixed(1) + '%p';
      mGap.className = 'rdlab-metric-val ' + (m.funnel_gap_pp > 50 ? 'is-warn' : 'is-ok');

      mMargin.textContent = m.adjusted_margin.toFixed(2) + '×';
      mMargin.className = 'rdlab-metric-val ' + (m.adjusted_margin < 1.0 ? 'is-alert' : (m.adjusted_margin < 1.3 ? 'is-warn' : 'is-ok'));

      mPk.textContent = m.t_half_100.toFixed(2) + ' h · ' + m.rem_100_3h.toFixed(1) + '%';
      mPk.className = 'rdlab-metric-val ' + (m.t_half_100 < 1.0 ? 'is-alert' : 'is-ok');

      funnelCap.textContent =
        '수용성 ' + m.soluble.toFixed(1) + '종 중 1차 광범위 MIC 적중 ' + m.broad_hits.toFixed(1) +
        '종(' + m.headline_pct.toFixed(1) + '%) → 비독성 세포 내 살균 ' + m.intracell_hits.toFixed(1) +
        '종(' + m.end_to_end_soluble_pct.toFixed(1) + '%)';

      serumCap.textContent =
        '25% 혈청 1시간 잔존 ' + m.rem_25_1h.toFixed(1) + '% · 100% 혈청 추정 반감기 ' +
        m.t_half_100.toFixed(2) + '시간 (3시간 잔존 ' + m.rem_100_3h.toFixed(1) + '%, 6시간 약 ' + m.doses_per_6h + '회 투여)';

      const marginClass = m.adjusted_margin < 1.0 ? 'is-alert' : (m.adjusted_margin >= 1.3 ? 'is-ok' : '');
      const marginVerdict =
        m.adjusted_margin < 1.0
          ? '임상 표준 비교·동등 몰농도 보정 시 우위 역전 (< 1.0×)'
          : (m.adjusted_margin < 1.3 ? '보정 후 우위 폭 대폭 축소 (추가 검증 필요)' : '공정 조건에서도 유의한 마진 유지');
      const ctrlVerdict = state.ctrlKey === 'gentamicin'
        ? '세포 투과 음성 대조 약물 단독 비교 (임상 표준 누락)'
        : ctrl.note;
      const pkVerdict = m.t_half_100 < 1.0
        ? '전신 치료용 화학적 안정화(환화·D-치환 등) 필수'
        : '전임상 전신 노출 안정성 진입권';

      auditBody.innerHTML =
        '<tr><td>01. 단계별 누적 통과율</td>' +
        '<td class="rdlab-num">' + m.headline_pct.toFixed(1) + '%</td>' +
        '<td class="rdlab-num ' + (m.end_to_end_soluble_pct < 10 ? 'is-alert' : 'is-ok') + '">' +
          m.end_to_end_soluble_pct.toFixed(1) + '% (' + m.intracell_hits.toFixed(1) + ' / ' + m.soluble.toFixed(0) + ')</td>' +
        '<td>헤드라인 대비 -' + m.funnel_gap_pp.toFixed(1) + '%p 감소</td></tr>' +
        '<tr><td>02. 비교 약물 선정</td>' +
        '<td class="rdlab-num">' + state.rawRatio.toFixed(2) + '× 표기</td>' +
        '<td class="rdlab-num ' + (state.ctrlKey === 'gentamicin' ? 'is-alert' : 'is-ok') + '">' + ctrl.label + '</td>' +
        '<td>' + ctrlVerdict + '</td></tr>' +
        '<tr><td>03. 투여 몰농도·비교 약물 보정</td>' +
        '<td class="rdlab-num">몰농도 ' + state.doseRatio.toFixed(2) + '×</td>' +
        '<td class="rdlab-num ' + marginClass + '">보정 마진 ' + m.adjusted_margin.toFixed(2) + '×</td>' +
        '<td>' + marginVerdict + '</td></tr>' +
        '<tr><td>04. 혈청 안정성 (PK)</td>' +
        '<td class="rdlab-num">25% 혈청 ' + state.serumHalfH.toFixed(2) + ' h</td>' +
        '<td class="rdlab-num ' + (m.t_half_100 < 1.0 ? 'is-alert' : 'is-ok') + '">100% 추정 ' + m.t_half_100.toFixed(2) + ' h</td>' +
        '<td>' + pkVerdict + '</td></tr>';

      renderFunnelSvg(m);
      renderSerumSvg(m);
    }

    presetBtns.forEach(function (btn) {
      btn.addEventListener('click', function () {
        const key = btn.getAttribute('data-bf-preset');
        const pr = PRESETS[key];
        if (!pr) return;
        state.preset = key;
        state.synthesized = pr.synthesized;
        state.solubleRate = pr.solubleRate;
        state.broadPct = pr.broadPct;
        state.intraCondPct = pr.intraCondPct;
        state.ctrlKey = pr.ctrlKey;
        state.doseRatio = pr.doseRatio;
        state.rawRatio = pr.rawRatio;
        state.serumHalfH = pr.serumHalfH;
        syncControls();
        render();
      });
    });

    ctrlBtns.forEach(function (btn) {
      btn.addEventListener('click', function () {
        const key = btn.getAttribute('data-bf-ctrl');
        if (!CONTROLS[key]) return;
        state.ctrlKey = key;
        state.preset = '';
        syncControls();
        render();
      });
    });

    elBroad.addEventListener('input', function () {
      state.broadPct = parseFloat(elBroad.value);
      state.preset = '';
      syncControls();
      render();
    });
    elIntra.addEventListener('input', function () {
      state.intraCondPct = parseFloat(elIntra.value);
      state.preset = '';
      syncControls();
      render();
    });
    elDose.addEventListener('input', function () {
      state.doseRatio = parseFloat(elDose.value);
      state.preset = '';
      syncControls();
      render();
    });
    elSerum.addEventListener('input', function () {
      state.serumHalfH = parseFloat(elSerum.value);
      state.preset = '';
      syncControls();
      render();
    });

    if (typeof MutationObserver !== 'undefined') {
      new MutationObserver(function () { render(); }).observe(document.documentElement, {
        attributes: true,
        attributeFilter: ['data-theme'],
      });
    }

    syncControls();
    render();
  }

  if (document.readyState === 'loading') {
    document.addEventListener('DOMContentLoaded', init);
  } else {
    init();
  }
})(typeof window !== 'undefined' ? window : globalThis);
