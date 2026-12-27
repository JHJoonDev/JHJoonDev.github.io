(() => {
'use strict';

// --- core/escape.js ---
// Safe text normalization & XSS sanitization utilities (pure DOM textContent architecture)
function escapeHtml(value) {
  return String(value ?? '')
    .replace(/&/g, '&amp;')
    .replace(/</g, '&lt;')
    .replace(/>/g, '&gt;')
    .replace(/"/g, '&quot;')
    .replace(/'/g, '&#39;')
    .replace(/`/g, '&#96;');
}
function sanitizeSeedInput(raw) {
  const cleaned = String(raw ?? '')
    .replace(/[\u0000-\u001F\u007F-\u009F]/g, '')
    .replace(/[^\p{L}\p{N}_#-]/gu, '')
    .slice(0, 32)
    .toUpperCase();
  if (!cleaned) return 'SEED-20261213';
  return cleaned.startsWith('#') ? cleaned.slice(1) || 'SEED-20261213' : cleaned;
}
function sanitizeFormulaInput(raw) {
  return String(raw ?? '')
    .replace(/[\u0000-\u001F\u007F-\u009F]/g, '')
    .replace(/[^A-Za-z0-9]/g, '')
    .slice(0, 48);
}
function sanitizeQueryTheme(raw) {
  const v = String(raw ?? '').trim().toLowerCase();
  return v === 'light' || v === 'dark' ? v : null;
}
function sanitizeQueryLang(raw) {
  const v = String(raw ?? '').trim().toLowerCase();
  return v === 'ko' || v === 'en' ? v : null;
}
function sanitizeCaseId(raw, validIds) {
  const v = String(raw ?? '').trim().toLowerCase();
  return validIds.includes(v) ? v : null;
}
function safeText(value, maxLen = 400) {
  return String(value ?? '')
    .replace(/[\u0000-\u0008\u000B\u000C\u000E-\u001F\u007F]/g, '')
    .slice(0, maxLen);
}

// --- core/spectrum-engine.js ---
// Deterministic HRMS exact mass, multinomial isotope envelope, EMG chromatogram & CID MS/MS physics engine
const ELECTRON_MASS = 0.000548579909;

// IUPAC monoisotopic atomic weights & natural isotopic abundance distributions
const ATOMIC_ISOTOPES = {
  C: [
    { dm: 0, mass: 12.0000000, prob: 0.9893 },
    { dm: 1, mass: 13.0033548, prob: 0.0107 }
  ],
  H: [
    { dm: 0, mass: 1.007825032, prob: 0.999885 },
    { dm: 1, mass: 2.014101778, prob: 0.000115 }
  ],
  N: [
    { dm: 0, mass: 14.003074004, prob: 0.99636 },
    { dm: 1, mass: 15.000108898, prob: 0.00364 }
  ],
  O: [
    { dm: 0, mass: 15.994914620, prob: 0.99757 },
    { dm: 1, mass: 16.999131757, prob: 0.00038 },
    { dm: 2, mass: 17.999159613, prob: 0.00205 }
  ],
  F: [{ dm: 0, mass: 18.998403163, prob: 1.0 }],
  P: [{ dm: 0, mass: 30.973761998, prob: 1.0 }],
  S: [
    { dm: 0, mass: 31.972071174, prob: 0.9499 },
    { dm: 1, mass: 32.971458910, prob: 0.0075 },
    { dm: 2, mass: 33.967867004, prob: 0.0425 },
    { dm: 4, mass: 35.967080710, prob: 0.0001 }
  ],
  Cl: [
    { dm: 0, mass: 34.968852682, prob: 0.7576 },
    { dm: 2, mass: 36.965902602, prob: 0.2424 }
  ],
  Br: [
    { dm: 0, mass: 78.918337600, prob: 0.5069 },
    { dm: 2, mass: 80.916289700, prob: 0.4931 }
  ],
  I: [{ dm: 0, mass: 126.904471900, prob: 1.0 }],
  // Si: needed for stationary-phase bleed and siloxane ghost peaks (Season 2 artifact pack)
  Si: [
    { dm: 0, mass: 27.976926533, prob: 0.92223 },
    { dm: 1, mass: 28.976494700, prob: 0.04685 },
    { dm: 2, mass: 29.973770136, prob: 0.03092 }
  ],
  Na: [{ dm: 0, mass: 22.989769282, prob: 1.0 }]
};
const PROTON_MASS = ATOMIC_ISOTOPES.H[0].mass - ELECTRON_MASS;
const SODIUM_ION_MASS = ATOMIC_ISOTOPES.Na[0].mass - ELECTRON_MASS;
function parseFormula(formulaStr) {
  if (typeof formulaStr !== 'string') {
    throw new Error('Formula must be a string');
  }
  const clean = formulaStr.trim();
  if (!clean) {
    throw new Error('Empty molecular formula');
  }
  const tokenRx = /([A-Z][a-z]?)(\d*)/g;
  const counts = {};
  let consumed = 0;
  let match;
  while ((match = tokenRx.exec(clean)) !== null) {
    if (match.index !== consumed) {
      throw new Error(`Invalid token in formula: ${clean}`);
    }
    consumed = tokenRx.lastIndex;
    const elem = match[1];
    if (!ATOMIC_ISOTOPES[elem]) {
      throw new Error(`Unsupported element: ${elem}`);
    }
    const n = match[2] === '' ? 1 : Number.parseInt(match[2], 10);
    if (!Number.isFinite(n) || n <= 0 || n > 500) {
      throw new Error(`Invalid atom count for ${elem}: ${match[2]}`);
    }
    counts[elem] = (counts[elem] || 0) + n;
  }
  if (consumed !== clean.length || Object.keys(counts).length === 0) {
    throw new Error(`Unparseable molecular formula: ${clean}`);
  }
  return counts;
}
function formatFormula(counts) {
  const keys = Object.keys(counts).filter((k) => counts[k] > 0);
  const ordered = [];
  if (counts.C > 0) ordered.push('C');
  if (counts.H > 0) ordered.push('H');
  keys
    .filter((k) => k !== 'C' && k !== 'H')
    .sort()
    .forEach((k) => ordered.push(k));
  return ordered.map((k) => (counts[k] === 1 ? k : `${k}${counts[k]}`)).join('');
}
function applyFormulaDelta(baseFormula, addCounts = {}, subCounts = {}) {
  const base = typeof baseFormula === 'string' ? parseFormula(baseFormula) : { ...baseFormula };
  for (const [el, n] of Object.entries(addCounts)) {
    base[el] = (base[el] || 0) + n;
  }
  for (const [el, n] of Object.entries(subCounts)) {
    base[el] = (base[el] || 0) - n;
    if (base[el] < 0) {
      throw new Error(`Negative element count for ${el}`);
    }
    if (base[el] === 0) delete base[el];
  }
  return formatFormula(base);
}
function computeExactMass(formulaOrCounts) {
  const counts = typeof formulaOrCounts === 'string' ? parseFormula(formulaOrCounts) : formulaOrCounts;
  let mass = 0;
  for (const [elem, n] of Object.entries(counts)) {
    if (!n) continue;
    const iso = ATOMIC_ISOTOPES[elem];
    if (!iso) throw new Error(`Unsupported element: ${elem}`);
    mass += iso[0].mass * n;
  }
  return mass;
}
function computeIonMasses(formulaOrCounts) {
  const neutral = computeExactMass(formulaOrCounts);
  return {
    neutral,
    mhPlus: neutral + PROTON_MASS,
    mNaPlus: neutral + SODIUM_ION_MASS,
    mMinusH: neutral - PROTON_MASS
  };
}
function computeFormulaDelta(parentFormula, targetFormula) {
  const p = parseFormula(parentFormula);
  const t = parseFormula(targetFormula);
  const pIon = computeIonMasses(p);
  const tIon = computeIonMasses(t);
  const allElems = Array.from(new Set([...Object.keys(p), ...Object.keys(t)]));
  const diff = {};
  const parts = [];
  for (const el of allElems) {
    const d = (t[el] || 0) - (p[el] || 0);
    if (d !== 0) {
      diff[el] = d;
      parts.push(`${d > 0 ? '+' : ''}${d === 1 ? '' : d === -1 ? '-' : d}${el}`.replace('+-', '-'));
    }
  }
  return {
    deltaDa: tIon.mhPlus - pIon.mhPlus,
    parentMh: pIon.mhPlus,
    targetMh: tIon.mhPlus,
    diffCounts: diff,
    diffLabel: parts.length ? parts.join(' ') : '0 (Isomer)'
  };
}

// Multinomial convolution of natural isotope distributions up to nominal offset maxOffset
function convolveBins(a, b, maxOffset) {
  const out = Array.from({ length: maxOffset + 1 }, () => ({ prob: 0, weightedMass: 0 }));
  for (let i = 0; i <= maxOffset; i++) {
    if (a[i].prob <= 0) continue;
    for (let j = 0; j + i <= maxOffset; j++) {
      if (b[j].prob <= 0) continue;
      const p = a[i].prob * b[j].prob;
      const m = a[i].weightedMass / a[i].prob + b[j].weightedMass / b[j].prob;
      out[i + j].prob += p;
      out[i + j].weightedMass += p * m;
    }
  }
  return out;
}

function elementDistribution(elem, count, maxOffset) {
  const isoList = ATOMIC_ISOTOPES[elem];
  const single = Array.from({ length: maxOffset + 1 }, () => ({ prob: 0, weightedMass: 0 }));
  for (const iso of isoList) {
    if (iso.dm <= maxOffset) {
      single[iso.dm].prob += iso.prob;
      single[iso.dm].weightedMass += iso.prob * iso.mass;
    }
  }
  // Binary exponentiation for fast exact polynomial power
  let result = Array.from({ length: maxOffset + 1 }, () => ({ prob: 0, weightedMass: 0 }));
  result[0] = { prob: 1, weightedMass: 0 };
  let base = single;
  let exp = count;
  while (exp > 0) {
    if (exp & 1) {
      result = convolveBins(result, base, maxOffset);
    }
    exp >>= 1;
    if (exp > 0) {
      base = convolveBins(base, base, maxOffset);
    }
  }
  return result;
}
function computeIsotopeEnvelope(formulaOrCounts, adduct = 'M+H', maxOffset = 4) {
  const counts = typeof formulaOrCounts === 'string' ? parseFormula(formulaOrCounts) : { ...formulaOrCounts };
  const ionCounts = { ...counts };
  let massShift = -ELECTRON_MASS;

  if (adduct === 'M+H') {
    ionCounts.H = (ionCounts.H || 0) + 1;
    massShift = -ELECTRON_MASS;
  } else if (adduct === 'M+Na') {
    ionCounts.Na = (ionCounts.Na || 0) + 1;
    massShift = -ELECTRON_MASS;
  } else if (adduct === 'M-H') {
    if (!ionCounts.H || ionCounts.H < 1) throw new Error('Cannot compute [M-H]- without H');
    ionCounts.H -= 1;
    massShift = +ELECTRON_MASS;
  } else {
    massShift = 0;
  }

  let acc = Array.from({ length: maxOffset + 1 }, () => ({ prob: 0, weightedMass: 0 }));
  acc[0] = { prob: 1, weightedMass: 0 };

  for (const [elem, n] of Object.entries(ionCounts)) {
    if (!n) continue;
    const dist = elementDistribution(elem, n, maxOffset);
    acc = convolveBins(acc, dist, maxOffset);
  }

  const maxProb = Math.max(...acc.map((b) => b.prob), 1e-12);
  return acc.map((bin, idx) => {
    const mz = bin.prob > 0 ? bin.weightedMass / bin.prob + massShift : computeExactMass(counts) + PROTON_MASS + idx;
    return {
      offset: idx,
      label: idx === 0 ? 'M' : `M+${idx}`,
      mz: Number(mz.toFixed(4)),
      prob: bin.prob,
      relIntensity: Number(((bin.prob / maxProb) * 100).toFixed(2))
    };
  });
}

// Built-in delta mass transformation catalog (all masses computed dynamically from exact formulas)
const DELTA_CATALOG_SPEC = [
  { id: 'isomer', add: {}, sub: {}, ko: '위치/입체 이성질체 (Carry-over / 에피머)', en: 'Positional / Stereoisomer (Carry-over / Epimer)', tag: 'Isomer' },
  { id: 'methylation', add: { C: 1, H: 2 }, sub: {}, ko: '+CH2 메틸화 / 메틸 에스터화 (MeOH 아티팩트)', en: '+CH2 Methylation / Methyl Esterification (MeOH Artifact)', tag: '+CH2' },
  { id: 'demethylation', add: {}, sub: { C: 1, H: 2 }, ko: '-CH2 탈메틸화 (O-/N-Demethylation)', en: '-CH2 O-/N-Demethylation', tag: '-CH2' },
  { id: 'oxidation', add: { O: 1 }, sub: {}, ko: '+O 산화 (에폭시드 / N-옥사이드 / 설폭사이드)', en: '+O Oxidation (Epoxide / N-Oxide / Sulfoxide)', tag: '+O' },
  { id: 'deoxygenation', add: {}, sub: { O: 1 }, ko: '-O 탈산소 / N-옥사이드 이온원 탈산소화(IS-CID)', en: '-O Deoxygenation / N-Oxide In-Source CID', tag: '-O' },
  { id: 'hydration', add: { H: 2, O: 1 }, sub: {}, ko: '+H2O 수화 / 개환 가수분해', en: '+H2O Hydration / Ring-Opening Hydrolysis', tag: '+H2O' },
  { id: 'methanolysis', add: { C: 1, H: 4, O: 1 }, sub: {}, ko: '+CH3OH 베타-락탐 메탄올 가용매분해 (메틸 에스터 아티팩트)', en: '+CH3OH Beta-Lactam Methanolysis (Methyl Ester Artifact)', tag: '+CH3OH' },
  { id: 'sorbitol_ester', add: { C: 6, H: 12, O: 5 }, sub: {}, ko: '+C6H12O5 시럽 소르비톨 부형제 모노에스터 부가물', en: '+C6H12O5 Syrup Sorbitol Excipient Monoester Adduct', tag: '+Sorbitol-H2O' },
  { id: 'glycerol_ester', add: { C: 3, H: 6, O: 2 }, sub: {}, ko: '+C3H6O2 글리세롤 부형제 모노에스터 부가물', en: '+C3H6O2 Glycerol Excipient Monoester Adduct', tag: '+Glycerol-H2O' },
  { id: 'nitrosation', add: { N: 1, O: 1 }, sub: { H: 1 }, ko: '+NO -H N-니트로소화 (NDSRI / ICH M7 CoC)', en: '+NO -H N-Nitrosation (NDSRI / ICH M7 CoC)', tag: '+NO-H' },
  { id: 'loss_hn3', add: {}, sub: { H: 1, N: 3 }, ko: 'MS2 중성 손실 -HN3 (아지도 불순물 AZBT 특징)', en: 'MS2 Neutral Loss -HN3 (Azido Impurity AZBT Signature)', tag: '-HN3' },
  { id: 'dehydration', add: {}, sub: { H: 2, O: 1 }, ko: '-H2O 탈수 / 고리화', en: '-H2O Dehydration / Cyclization', tag: '-H2O' },
  { id: 'dma_snar', add: { C: 2, H: 6, N: 1 }, sub: { F: 1 }, ko: '-F + N(CH3)2 디메틸아민 SNAr 치환 (DMF 분해)', en: '-F + N(CH3)2 Dimethylamine SNAr (Hot DMF)', tag: '-F + NMe2' },
  { id: 'f_hydrolysis', add: { H: 1, O: 1 }, sub: { F: 1 }, ko: '-F + OH 가수분해 페놀화', en: '-F + OH Hydrolytic Defluorination', tag: '-F + OH' },
  { id: 'dechlorination', add: { H: 1 }, sub: { Cl: 1 }, ko: '-Cl + H 촉매 탈염소화 (3:1 M+2 소실)', en: '-Cl + H Protodechlorination (3:1 M+2 Loss)', tag: '-Cl + H' },
  { id: 'debromination', add: { H: 1 }, sub: { Br: 1 }, ko: '-Br + H 촉매 탈브롬화 (1:1 M+2 소실)', en: '-Br + H Protodebromination (1:1 M+2 Loss)', tag: '-Br + H' },
  { id: 'formylation', add: { C: 1, O: 1 }, sub: {}, ko: '+CO 포르밀화 (포름산 / DMF 부반응)', en: '+CO Formylation (Formic Acid / DMF)', tag: '+CO' },
  { id: 'acetylation', add: { C: 2, H: 2, O: 1 }, sub: {}, ko: '+C2H2O 아세틸화 (Ac2O / EtOAc 아실 전이)', en: '+C2H2O Acetylation (Ac2O / EtOAc Transacylation)', tag: '+Ac' },
  { id: 'ethylation', add: { C: 2, H: 4 }, sub: {}, ko: '+C2H4 에틸 에스터화 / 에틸화', en: '+C2H4 Ethyl Esterification / Ethylation', tag: '+C2H4' },
  { id: 'decarboxylation', add: {}, sub: { C: 1, O: 2 }, ko: '-CO2 탈카복실화', en: '-CO2 Decarboxylation', tag: '-CO2' },
  { id: 'loss_meoh', add: {}, sub: { C: 1, H: 4, O: 1 }, ko: 'MS2 중성 손실 -CH3OH (메틸 에스터 특징)', en: 'MS2 Neutral Loss -CH3OH (Methyl Ester Signature)', tag: '-MeOH' },
  { id: 'loss_dma', add: {}, sub: { C: 2, H: 7, N: 1 }, ko: 'MS2 중성 손실 -HN(CH3)2 (디메틸아미노 특징)', en: 'MS2 Neutral Loss -HN(CH3)2 (Dimethylamino Signature)', tag: '-HNMe2' },
  { id: 'loss_dea', add: {}, sub: { C: 4, H: 11, N: 1 }, ko: 'MS2 중성 손실 -HN(C2H5)2 (디에틸아미드 특징)', en: 'MS2 Neutral Loss -HN(C2H5)2 (Diethylamide Signature)', tag: '-Et2NH' },
  { id: 'acn_adduct', add: { C: 2, H: 3, N: 1 }, sub: {}, ko: '+C2H3N 아세토나이트릴 부가 (이온원 [M+ACN+H]+ 또는 공유결합 아미딘)', en: '+C2H3N Acetonitrile Addition (In-Source [M+ACN+H]+ or Covalent Amidine)', tag: '+ACN' },
  { id: 'tea_swap', add: { C: 4, H: 11, N: 1 }, sub: { C: 7, H: 8, F: 1, N: 1 }, ko: '4-플루오로벤질아민 → Et2NH 경쟁 커플링 (TEA 불순물)', en: '4-Fluorobenzylamine → Et2NH Competing Coupling (Aged TEA)', tag: '-ArCH2NH2 + Et2NH' }
];
const DELTA_CATALOG = DELTA_CATALOG_SPEC.map((item) => {
  let delta = 0;
  for (const [el, n] of Object.entries(item.add)) delta += ATOMIC_ISOTOPES[el][0].mass * n;
  for (const [el, n] of Object.entries(item.sub)) delta -= ATOMIC_ISOTOPES[el][0].mass * n;
  return {
    ...item,
    deltaDa: Number(delta.toFixed(4))
  };
});
function lookupDeltaSuggestions(deltaDa, toleranceDa = 0.05) {
  const num = Number(deltaDa);
  if (!Number.isFinite(num)) return [];
  return DELTA_CATALOG
    .map((entry) => ({
      ...entry,
      errorDa: Number(Math.abs(entry.deltaDa - num).toFixed(4))
    }))
    .filter((entry) => entry.errorDa <= toleranceDa)
    .sort((a, b) => a.errorDa - b.errorDa);
}

// Asymmetric EMG-approximated chromatographic peak profile
function emgPeakHeight(t, rt, sigma, tailing = 0.22) {
  const dt = t - rt;
  const effSigma = dt >= 0 ? sigma * (1 + tailing) : sigma;
  const z = dt / effSigma;
  if (Math.abs(z) > 6.5) return 0;
  return Math.exp(-0.5 * z * z);
}
function generateChromatogramSeries(peaks, options = {}) {
  const {
    tMin = 0,
    tMax = 12,
    steps = 360,
    mode = 'uv', // 'uv' | 'tic' | 'blank' | 'diluent-alt'
    seed = 1337
  } = options;

  const dt = (tMax - tMin) / steps;
  const points = [];
  let maxY = 0.01;

  for (let i = 0; i <= steps; i++) {
    const t = tMin + i * dt;
    // Gentle RP-C18 organic gradient baseline rise + void solvent front around t=0.85 min
    const voidFront = 6.5 * emgPeakHeight(t, 0.85, 0.09, 0.45);
    const gradDrift = mode === 'tic' ? 3.2 + 0.55 * t : 1.1 + 0.28 * t;
    const ripple = 0.22 * Math.sin(t * 9.7 + seed * 0.13) + 0.14 * Math.cos(t * 23.1 + seed * 0.07);
    let y = Math.max(0.2, gradDrift + voidFront + ripple);

    if (mode !== 'blank') {
      for (const pk of peaks) {
        let amp = 0;
        if (mode === 'uv') amp = pk.uvHeight ?? 0;
        else if (mode === 'tic') amp = pk.ticHeight ?? pk.uvHeight ?? 0;
        else if (mode === 'diluent-alt') amp = (options.detector === 'tic' && pk.diluentAltTicHeight !== undefined) ? pk.diluentAltTicHeight : (pk.diluentAltUvHeight ?? pk.uvHeight ?? 0);
        if (amp > 0) {
          y += amp * emgPeakHeight(t, pk.rt, pk.width ?? 0.11, pk.tailing ?? 0.26);
        }
      }
    } else {
      // Blank contains only void front & minor system gradient ghost at 10.6 min
      y += 2.2 * emgPeakHeight(t, 10.6, 0.12, 0.3);
    }

    if (y > maxY) maxY = y;
    points.push({ t: Number(t.toFixed(3)), y: Number(y.toFixed(3)) });
  }

  return { points, maxY: Number(maxY.toFixed(2)), tMin, tMax };
}

// CID energy (10..45 eV) precursor depletion & daughter ion breakdown curve
function simulateCidSpectrum(peakInfo, cidEv = 25) {
  const ev = Math.max(10, Math.min(45, Number(cidEv) || 25));
  const precursorFormula = peakInfo.formula;
  const precursorMz = Number(computeIonMasses(precursorFormula).mhPlus.toFixed(4));
  const e50 = peakInfo.cidMidpoint ?? 26;
  const slope = peakInfo.cidSlope ?? 0.22;

  // Logistic precursor survival fraction (10 eV ~ 92%, 45 eV ~ 8%)
  const precursorSurvival = 1 / (1 + Math.exp(slope * (ev - e50)));
  const peaks = [
    {
      mz: precursorMz,
      intensity: Number((precursorSurvival * 100).toFixed(2)),
      label: '[M+H]+',
      annotation: peakInfo.precursorLabel || '[M+H]+',
      isPrecursor: true
    }
  ];

  const fragList = peakInfo.ms2Fragments || [];
  for (const frag of fragList) {
    const mz = frag.formula
      ? Number((computeExactMass(frag.formula) - ELECTRON_MASS).toFixed(4))
      : Number(frag.mz.toFixed(4));
    const onset = frag.onsetEv ?? 14;
    const opt = frag.optEv ?? 32;
    const baseGain = frag.relWeight ?? 85;
    let factor = 0;
    if (ev >= onset) {
      const rise = 1 - Math.exp(-(ev - onset) / Math.max(4, (opt - onset) * 0.6));
      const overFragDecay = ev > opt ? Math.exp(-Math.pow((ev - opt) / 22, 2)) : 1;
      factor = rise * overFragDecay;
    }
    const intensity = Math.max(0.5, baseGain * factor);
    peaks.push({
      mz,
      intensity: Number(intensity.toFixed(2)),
      label: frag.label || `${mz.toFixed(4)}`,
      annotation: frag.annotation || '',
      neutralLoss: Number((precursorMz - mz).toFixed(4)),
      isPrecursor: false
    });
  }

  // Normalize to 100% base peak
  const maxInt = Math.max(...peaks.map((p) => p.intensity), 1);
  return {
    cidEv: ev,
    precursorMz,
    precursorSurvivalPct: Number((precursorSurvival * 100).toFixed(1)),
    peaks: peaks
      .map((p) => ({
        ...p,
        relIntensity: Number(((p.intensity / maxInt) * 100).toFixed(1))
      }))
      .sort((a, b) => a.mz - b.mz)
  };
}

// --- core/mol-svg-artifacts.js ---
// Season 2 artifact-forensics pack (S2-7..S2-11): 2D skeletal graphs for bleed, siloxane,
// plasticizer, carryover and acetonitrile-adduct suspects. Same graph shape as mol-svg.js
// ({ width, height, atoms, bonds, highlights }); label pills never overlap (checked in tests).

function artRing(cx, cy, n, r, startDeg) {
  const pts = [];
  for (let i = 0; i < n; i++) {
    const rad = ((startDeg + (i * 360) / n) * Math.PI) / 180;
    pts.push({ x: Number((cx + r * Math.cos(rad)).toFixed(1)), y: Number((cy + r * Math.sin(rad)).toFixed(1)) });
  }
  return pts;
}

// Adds a ring as unlabeled carbons (or { label, elem } entries) and returns its atom ids.
function artAddRing(atoms, bonds, prefix, pts, labels = [], doubles = []) {
  const ids = pts.map((p, i) => {
    const id = `${prefix}${i}`;
    const lab = labels[i];
    atoms.push(lab ? { id, x: p.x, y: p.y, label: lab.label, elem: lab.elem } : { id, x: p.x, y: p.y, label: '' });
    return id;
  });
  ids.forEach((id, i) => bonds.push({ a: id, b: ids[(i + 1) % ids.length], order: doubles.includes(i) ? 2 : 1 }));
  return ids;
}

function artTranexamic() {
  const atoms = [];
  const bonds = [];
  const ring = artAddRing(atoms, bonds, 'r', artRing(140, 66, 6, 24, 0));
  atoms.push({ id: 'am', x: 62, y: 66, label: 'H2N-CH2', elem: 'N' }, { id: 'co', x: 206, y: 66, label: 'COOH', elem: 'O' });
  bonds.push({ a: ring[3], b: 'am', order: 1 }, { a: ring[0], b: 'co', order: 1 });
  return { width: 250, height: 132, atoms, bonds, highlights: [] };
}

function artSilanol() {
  const atoms = [
    { id: 'si', x: 64, y: 66, label: 'Si', elem: 'Si' },
    { id: 'oh', x: 64, y: 26, label: 'OH', elem: 'O' },
    { id: 'm1', x: 24, y: 66, label: 'CH3', elem: 'C' },
    { id: 'm2', x: 64, y: 106, label: 'CH3', elem: 'C' },
    { id: 'c1', x: 94, y: 52, label: '' },
    { id: 'c2', x: 120, y: 66, label: '' },
    { id: 'c3', x: 146, y: 52, label: '' },
    { id: 'c4', x: 172, y: 66, label: '' },
    { id: 'c5', x: 198, y: 52, label: '' },
    { id: 'tail', x: 246, y: 66, label: 'C13H27', elem: 'C' }
  ];
  const bonds = [
    { a: 'si', b: 'oh', order: 1 },
    { a: 'si', b: 'm1', order: 1 },
    { a: 'si', b: 'm2', order: 1 },
    { a: 'si', b: 'c1', order: 1 },
    { a: 'c1', b: 'c2', order: 1 },
    { a: 'c2', b: 'c3', order: 1 },
    { a: 'c3', b: 'c4', order: 1 },
    { a: 'c4', b: 'c5', order: 1 },
    { a: 'c5', b: 'tail', order: 1 }
  ];
  return { width: 290, height: 132, atoms, bonds, highlights: [{ x: 64, y: 50, r: 30 }] };
}

// Fatty primary amides: H2N-C(=O)-(CH2)n-CH=CH-C8H17 (oleamide n=7, erucamide n=11)
function artFattyAmide(n) {
  const atoms = [
    { id: 'n', x: 26, y: 84, label: 'H2N', elem: 'N' },
    { id: 'c1', x: 60, y: 66, label: '' },
    { id: 'o', x: 60, y: 28, label: 'O', elem: 'O' },
    { id: 'ch2', x: 110, y: 84, label: `C${n}H${2 * n}`, elem: 'C' },
    { id: 'c9', x: 158, y: 66, label: '' },
    { id: 'c10', x: 188, y: 84, label: '' },
    { id: 'tail', x: 238, y: 66, label: 'C8H17', elem: 'C' }
  ];
  const bonds = [
    { a: 'n', b: 'c1', order: 1 },
    { a: 'c1', b: 'o', order: 2 },
    { a: 'c1', b: 'ch2', order: 1 },
    { a: 'ch2', b: 'c9', order: 1 },
    { a: 'c9', b: 'c10', order: 2 },
    { a: 'c10', b: 'tail', order: 1 }
  ];
  return { width: 280, height: 132, atoms, bonds, highlights: [{ x: 173, y: 75, r: 22 }] };
}

function artD5() {
  const atoms = [];
  const bonds = [];
  const labels = [];
  for (let i = 0; i < 10; i++) labels.push(i % 2 === 0 ? { label: 'SiMe2', elem: 'Si' } : { label: 'O', elem: 'O' });
  artAddRing(atoms, bonds, 'd', artRing(140, 72, 10, 56, -90), labels);
  atoms.push({ id: 'core', x: 140, y: 72, label: '(Me2SiO)5', elem: 'Si' });
  return { width: 280, height: 144, atoms, bonds, highlights: [] };
}

// Levetiracetam family: 2-oxopyrrolidin-1-yl-CH(Et)-C(=O)-X
function artLevetiracetam(tail, highlight) {
  const atoms = [];
  const bonds = [];
  const ring = artAddRing(atoms, bonds, 'p', artRing(78, 74, 5, 22, 0), [{ label: 'N', elem: 'N' }]);
  atoms.push(
    { id: 'ko', x: 94, y: 22, label: 'O', elem: 'O' },
    { id: 'ca', x: 134, y: 74, label: '' },
    { id: 'et', x: 134, y: 114, label: 'C2H5', elem: 'C' },
    { id: 'cc', x: 166, y: 56, label: '' },
    { id: 'ao', x: 166, y: 20, label: 'O', elem: 'O' },
    { id: 'x', x: 210, y: 74, label: tail, elem: tail === 'OH' ? 'O' : 'N' }
  );
  bonds.push(
    { a: ring[4], b: 'ko', order: 2 },
    { a: ring[0], b: 'ca', order: 1 },
    { a: 'ca', b: 'et', order: 1 },
    { a: 'ca', b: 'cc', order: 1 },
    { a: 'cc', b: 'ao', order: 2 },
    { a: 'cc', b: 'x', order: 1 }
  );
  return { width: 250, height: 132, atoms, bonds, highlights: highlight ? [{ x: 210, y: 74, r: 20 }] : [] };
}

// Polyether oligomers drawn as two explicit repeat units + a bracketed remainder
function artPolyether(kind) {
  const ppg = kind === 'ppg';
  const atoms = [
    { id: 'ho', x: 24, y: 70, label: 'HO', elem: 'O' },
    { id: 'a1', x: 52, y: 54, label: '' },
    { id: 'a2', x: 80, y: 70, label: '' },
    { id: 'o1', x: 108, y: 54, label: 'O', elem: 'O' },
    { id: 'b1', x: 136, y: 70, label: '' },
    { id: 'b2', x: 164, y: 54, label: '' },
    { id: 'o2', x: 192, y: 70, label: 'O', elem: 'O' },
    { id: 'rest', x: 246, y: 50, label: ppg ? '(C3H6O)4H' : '(C2H4O)6H', elem: 'O' }
  ];
  const bonds = [
    { a: 'ho', b: 'a1', order: 1 },
    { a: 'a1', b: 'a2', order: 1 },
    { a: 'a2', b: 'o1', order: 1 },
    { a: 'o1', b: 'b1', order: 1 },
    { a: 'b1', b: 'b2', order: 1 },
    { a: 'b2', b: 'o2', order: 1 },
    { a: 'o2', b: 'rest', order: 1 }
  ];
  if (ppg) {
    atoms.push({ id: 'm1', x: 80, y: 106, label: 'CH3', elem: 'C' }, { id: 'm2', x: 164, y: 18, label: 'CH3', elem: 'C' });
    bonds.push({ a: 'a2', b: 'm1', order: 1 }, { a: 'b2', b: 'm2', order: 1 });
  }
  return { width: 292, height: 132, atoms, bonds, highlights: [] };
}

// para-disubstituted benzene with labelled left and right groups
function artParaBenzene(left, right, opts = {}) {
  const atoms = [];
  const bonds = [];
  const ring = artAddRing(atoms, bonds, 'b', artRing(126, 70, 6, 24, 0), [], [0, 2, 4]);
  atoms.push({ id: 'l', x: 56, y: 70, label: left.label, elem: left.elem });
  bonds.push({ a: ring[3], b: 'l', order: 1 });
  const hl = [];
  if (right.kind === 'propanoic') {
    atoms.push(
      { id: 'ch', x: 180, y: 70, label: '' },
      { id: 'me', x: 180, y: 30, label: 'CH3', elem: 'C' },
      { id: 'co', x: 226, y: 90, label: 'COOH', elem: 'O' }
    );
    bonds.push({ a: ring[0], b: 'ch', order: 1 }, { a: 'ch', b: 'me', order: 1 }, { a: 'ch', b: 'co', order: 1 });
  } else {
    atoms.push({ id: 'r', x: 200, y: 70, label: right.label, elem: right.elem });
    bonds.push({ a: ring[0], b: 'r', order: 1 });
    if (right.highlight) hl.push({ x: 200, y: 70, r: 26 });
  }
  return { width: opts.width || 260, height: 132, atoms, bonds, highlights: hl };
}

function artPhthalate() {
  const atoms = [];
  const bonds = [];
  const ring = artAddRing(atoms, bonds, 'b', artRing(92, 70, 6, 24, -90), [], [0, 2, 4]);
  atoms.push(
    { id: 'e1', x: 176, y: 34, label: 'COO-C8H17', elem: 'O' },
    { id: 'e2', x: 176, y: 106, label: 'COO-C8H17', elem: 'O' }
  );
  bonds.push({ a: ring[1], b: 'e1', order: 1 }, { a: ring[2], b: 'e2', order: 1 });
  return { width: 250, height: 140, atoms, bonds, highlights: [{ x: 160, y: 70, r: 50 }] };
}

function artIrgafosOxide() {
  const atoms = [
    { id: 'p', x: 140, y: 64, label: 'P', elem: 'P' },
    { id: 'po', x: 140, y: 24, label: 'O', elem: 'O' },
    { id: 'o1', x: 104, y: 80, label: 'O', elem: 'O' },
    { id: 'o2', x: 176, y: 80, label: 'O', elem: 'O' },
    { id: 'o3', x: 140, y: 102, label: 'O', elem: 'O' },
    { id: 'a1', x: 50, y: 100, label: 'Ar(t-Bu)2', elem: 'C' },
    { id: 'a2', x: 230, y: 100, label: 'Ar(t-Bu)2', elem: 'C' },
    { id: 'a3', x: 140, y: 134, label: 'Ar(t-Bu)2', elem: 'C' }
  ];
  const bonds = [
    { a: 'p', b: 'po', order: 2 },
    { a: 'p', b: 'o1', order: 1 },
    { a: 'p', b: 'o2', order: 1 },
    { a: 'p', b: 'o3', order: 1 },
    { a: 'o1', b: 'a1', order: 1 },
    { a: 'o2', b: 'a2', order: 1 },
    { a: 'o3', b: 'a3', order: 1 }
  ];
  return { width: 280, height: 150, atoms, bonds, highlights: [{ x: 140, y: 30, r: 16 }] };
}

function artSds() {
  const atoms = [
    { id: 'tail', x: 40, y: 70, label: 'C11H23', elem: 'C' },
    { id: 'c1', x: 86, y: 54, label: '' },
    { id: 'o', x: 112, y: 70, label: 'O', elem: 'O' },
    { id: 's', x: 146, y: 70, label: 'S', elem: 'S' },
    { id: 'o1', x: 146, y: 32, label: 'O', elem: 'O' },
    { id: 'o2', x: 146, y: 108, label: 'O', elem: 'O' },
    { id: 'oh', x: 186, y: 70, label: 'OH', elem: 'O' }
  ];
  const bonds = [
    { a: 'tail', b: 'c1', order: 1 },
    { a: 'c1', b: 'o', order: 1 },
    { a: 'o', b: 's', order: 1 },
    { a: 's', b: 'o1', order: 2 },
    { a: 's', b: 'o2', order: 2 },
    { a: 's', b: 'oh', order: 1 }
  ];
  return { width: 224, height: 132, atoms, bonds, highlights: [] };
}

// Benzhydryl family: one phenyl drawn as a ring, the other as "Ph"
function artBenzhydryl(kind) {
  const atoms = [];
  const bonds = [];
  const ring = artAddRing(atoms, bonds, 'b', artRing(56, 70, 6, 22, 0), [], [0, 2, 4]);
  atoms.push({ id: 'ch', x: 104, y: 70, label: '' }, { id: 'ph', x: 104, y: 30, label: 'Ph', elem: 'C' });
  bonds.push({ a: ring[0], b: 'ch', order: 1 }, { a: 'ch', b: 'ph', order: 1 });
  const hl = [];
  if (kind === 'benzhydrol') {
    atoms.push({ id: 'oh', x: 136, y: 90, label: 'OH', elem: 'O' });
    bonds.push({ a: 'ch', b: 'oh', order: 1 });
    hl.push({ x: 136, y: 90, r: 18 });
    return { width: 180, height: 132, atoms, bonds, highlights: hl };
  }
  atoms.push(
    { id: 'o', x: 132, y: 88, label: 'O', elem: 'O' },
    { id: 'e1', x: 160, y: 70, label: '' },
    { id: 'e2', x: 188, y: 88, label: '' },
    { id: 'n', x: 216, y: 70, label: kind === 'noxide' ? 'N+' : 'N', elem: 'N' },
    { id: 'm1', x: 216, y: 30, label: 'CH3', elem: 'C' },
    { id: 'm2', x: 252, y: 88, label: 'CH3', elem: 'C' }
  );
  bonds.push(
    { a: 'ch', b: 'o', order: 1 },
    { a: 'o', b: 'e1', order: 1 },
    { a: 'e1', b: 'e2', order: 1 },
    { a: 'e2', b: 'n', order: 1 },
    { a: 'n', b: 'm1', order: 1 },
    { a: 'n', b: 'm2', order: 1 }
  );
  if (kind === 'noxide') {
    atoms.push({ id: 'no', x: 216, y: 112, label: 'O-', elem: 'O' });
    bonds.push({ a: 'n', b: 'no', order: 1 });
    hl.push({ x: 216, y: 100, r: 22 });
  }
  return { width: 284, height: 132, atoms, bonds, highlights: hl };
}

// Terfenadine / fexofenadine: para-substituted aryl-CH(OH)- linked to the piperidine carbinol
function artFenadine(fexo) {
  const atoms = [];
  const bonds = [];
  const ring = artAddRing(atoms, bonds, 'b', artRing(132, 58, 6, 22, -90), [], [0, 2, 4]);
  atoms.push(
    { id: 'l', x: fexo ? 52 : 74, y: 40, label: fexo ? 'HOOC-C(CH3)2' : '(CH3)3C', elem: fexo ? 'O' : 'C' },
    { id: 'ch', x: 182, y: 82, label: '' },
    { id: 'oh', x: 222, y: 64, label: 'OH', elem: 'O' },
    { id: 'r', x: 196, y: 128, label: '(CH2)3-Pip-C(OH)Ph2', elem: 'N' }
  );
  bonds.push(
    { a: ring[5], b: 'l', order: 1 },
    { a: ring[2], b: 'ch', order: 1 },
    { a: 'ch', b: 'oh', order: 1 },
    { a: 'ch', b: 'r', order: 1 }
  );
  return { width: 300, height: 150, atoms, bonds, highlights: fexo ? [{ x: 40, y: 40, r: 30 }] : [] };
}

// Pregabalin family: X-C(=O)-CH2-CH(CH2-Y)-CH2-CH(CH3)2
function artPregabalin(head, amine, hlSide) {
  const atoms = [
    { id: 'h', x: 34, y: 54, label: head, elem: 'O' },
    { id: 'c2', x: 80, y: 70, label: '' },
    { id: 'c3', x: 108, y: 54, label: '' },
    { id: 'cm', x: 108, y: 18, label: '' },
    { id: 'n', x: amine.length > 4 ? 186 : 150, y: 18, label: amine, elem: 'N' },
    { id: 'c4', x: 136, y: 70, label: '' },
    { id: 'c5', x: 164, y: 54, label: '' },
    { id: 'm1', x: 164, y: 94, label: 'CH3', elem: 'C' },
    { id: 'm2', x: 204, y: 70, label: 'CH3', elem: 'C' }
  ];
  const bonds = [
    { a: 'h', b: 'c2', order: 1 },
    { a: 'c2', b: 'c3', order: 1 },
    { a: 'c3', b: 'cm', order: 1 },
    { a: 'cm', b: 'n', order: 1 },
    { a: 'c3', b: 'c4', order: 1 },
    { a: 'c4', b: 'c5', order: 1 },
    { a: 'c5', b: 'm1', order: 1 },
    { a: 'c5', b: 'm2', order: 1 }
  ];
  const hl = hlSide === 'head' ? [{ x: 34, y: 54, r: 26 }] : hlSide === 'amine' ? [{ x: amine.length > 4 ? 186 : 150, y: 18, r: 16 }] : [];
  return { width: 260, height: 120, atoms, bonds, highlights: hl };
}

function artPregabalinLactam() {
  const atoms = [];
  const bonds = [];
  // N1 = v0, C2(=O) = v4, C4 (isobutyl) = v2
  const ring = artAddRing(atoms, bonds, 'p', artRing(70, 66, 5, 24, 180), [{ label: 'NH', elem: 'N' }]);
  atoms.push(
    { id: 'o', x: 50, y: 118, label: 'O', elem: 'O' },
    { id: 'ib', x: 150, y: 36, label: 'CH2CH(CH3)2', elem: 'C' }
  );
  bonds.push({ a: ring[4], b: 'o', order: 2 }, { a: ring[2], b: 'ib', order: 1 });
  return { width: 200, height: 132, atoms, bonds, highlights: [{ x: 54, y: 82, r: 28 }] };
}
function getArtifactStructureGraph(structureId) {
  switch (structureId) {
    // S2-7 column bleed (tranexamic acid CAD method)
    case 's2_07_api':
      return artTranexamic();
    case 's2_07_oleamide':
      return artFattyAmide(7);
    case 's2_07_silanol':
      return artSilanol();
    case 's2_07_erucamide':
      return artFattyAmide(11);
    case 's2_07_d5':
    case 's2_08_d5':
      return artD5();
    // S2-8 septum siloxane vs filter PEG (levetiracetam)
    case 's2_08_api':
      return artLevetiracetam('NH2', false);
    case 's2_08_peg8':
      return artPolyether('peg');
    case 's2_08_ppg6':
      return artPolyether('ppg');
    case 's2_08_acid':
      return artLevetiracetam('OH', true);
    // S2-9 phthalate gradient ghost (ibuprofen)
    case 's2_09_api':
      return artParaBenzene({ label: 'i-Bu', elem: 'C' }, { kind: 'propanoic' });
    case 's2_09_ibap':
      return artParaBenzene({ label: 'i-Bu', elem: 'C' }, { label: 'COCH3', elem: 'O', highlight: true });
    case 's2_09_dehp':
      return artPhthalate();
    case 's2_09_irgafos':
      return artIrgafosOxide();
    case 's2_09_sds':
      return artSds();
    // S2-10 autosampler carryover (diphenhydramine run)
    case 's2_10_api':
      return artBenzhydryl('api');
    case 's2_10_noxide':
      return artBenzhydryl('noxide');
    case 's2_10_terfenadine':
      return artFenadine(false);
    case 's2_10_fexo':
      return artFenadine(true);
    case 's2_10_benzhydrol':
      return artBenzhydryl('benzhydrol');
    // S2-11 acetonitrile amidine vs in-source adduct (pregabalin)
    case 's2_11_api':
      return artPregabalin('HOOC', 'NH2', null);
    case 's2_11_lactam':
      return artPregabalinLactam();
    case 's2_11_ethylester':
      return artPregabalin('EtOOC', 'NH2', 'head');
    case 's2_11_amidine':
      return artPregabalin('HOOC', 'NH-C(=NH)CH3', 'amine');
    case 's2_11_formyl':
      return artPregabalin('HOOC', 'NHCHO', 'amine');
    default:
      return null;
  }
}
const ARTIFACT_STRUCTURE_IDS = [
  's2_07_api', 's2_07_oleamide', 's2_07_silanol', 's2_07_erucamide', 's2_07_d5',
  's2_08_api', 's2_08_peg8', 's2_08_d5', 's2_08_ppg6', 's2_08_acid',
  's2_09_api', 's2_09_ibap', 's2_09_dehp', 's2_09_irgafos', 's2_09_sds',
  's2_10_api', 's2_10_noxide', 's2_10_terfenadine', 's2_10_fexo', 's2_10_benzhydrol',
  's2_11_api', 's2_11_lactam', 's2_11_ethylester', 's2_11_amidine', 's2_11_formyl'
];

// --- core/mol-svg.js ---
// Zero-dependency 2D skeletal chemical structure SVG builder (pure DOM createElementNS)
const SVG_NS = 'http://www.w3.org/2000/svg';

const ATOM_COLORS = {
  N: 'var(--atom-n, #0ea5e9)',
  O: 'var(--atom-o, #ef4444)',
  Cl: 'var(--atom-cl, #10b981)',
  Br: 'var(--atom-br, #f97316)',
  F: 'var(--atom-f, #84cc16)',
  S: 'var(--atom-s, #eab308)',
  Si: 'var(--atom-si, #a78bfa)',
  P: 'var(--atom-p, #f97316)'
};

function hexRing(cx, cy, r = 24, startAngleDeg = -90) {
  const pts = [];
  for (let i = 0; i < 6; i++) {
    const rad = ((startAngleDeg + i * 60) * Math.PI) / 180;
    pts.push({ x: Number((cx + r * Math.cos(rad)).toFixed(1)), y: Number((cy + r * Math.sin(rad)).toFixed(1)) });
  }
  return pts;
}

function pentaRing(cx, cy, r = 21, startAngleDeg = -90) {
  const pts = [];
  for (let i = 0; i < 5; i++) {
    const rad = ((startAngleDeg + i * 72) * Math.PI) / 180;
    pts.push({ x: Number((cx + r * Math.cos(rad)).toFixed(1)), y: Number((cy + r * Math.sin(rad)).toFixed(1)) });
  }
  return pts;
}

function buildBenzeneNodes(cx, cy, r = 24) {
  const pts = hexRing(cx, cy, r, -90);
  // 0: top, 1: top-right, 2: bottom-right, 3: bottom, 4: bottom-left, 5: top-left
  const bonds = [
    { a: 0, b: 1, order: 2 },
    { a: 1, b: 2, order: 1 },
    { a: 2, b: 3, order: 2 },
    { a: 3, b: 4, order: 1 },
    { a: 4, b: 5, order: 2 },
    { a: 5, b: 0, order: 1 }
  ];
  return { pts, bonds };
}

function makeBenzamideGraph(opts) {
  // Central benzene ring at (110, 68), right substituent at vertex 1/2 or horizontal ring
  // Horizontal orientation: vertex 0 = top-left (-120), 1 = top-right (-60), 2 = right (0), 3 = bottom-right (60), 4 = bottom-left (120), 5 = left (180)
  const cx = opts.cx ?? 108;
  const cy = opts.cy ?? 68;
  const r = opts.r ?? 24;
  const pts = hexRing(cx, cy, r, 180);
  // 0: left (para), 1: top-left (meta-top), 2: top-right (ortho-top), 3: right (ipso), 4: bottom-right, 5: bottom-left
  const atoms = pts.map((p, i) => ({ id: `r${i}`, x: p.x, y: p.y, label: '' }));
  const bonds = [
    { a: 'r0', b: 'r1', order: 2 },
    { a: 'r1', b: 'r2', order: 1 },
    { a: 'r2', b: 'r3', order: 2 },
    { a: 'r3', b: 'r4', order: 1 },
    { a: 'r4', b: 'r5', order: 2 },
    { a: 'r5', b: 'r0', order: 1 }
  ];
  const highlights = [];

  if (opts.leftGroup) {
    atoms.push({ id: 'lg', x: cx - r - 26, y: cy, label: opts.leftGroup.label, elem: opts.leftGroup.elem || 'C' });
    bonds.push({ a: 'r0', b: 'lg', order: 1 });
    if (opts.leftGroup.extra) {
      atoms.push({ id: 'lg2', x: cx - r - 48, y: cy - 14, label: opts.leftGroup.extra, elem: opts.leftGroup.extraElem || 'C' });
      bonds.push({ a: 'lg', b: 'lg2', order: 1 });
    }
    if (opts.leftGroup.highlight) {
      highlights.push({ x: cx - r - 26, y: cy, r: 17 });
    }
  }

  if (opts.metaTopGroup) {
    const mx = pts[1].x - 10;
    const my = pts[1].y - 20;
    atoms.push({ id: 'mt', x: mx, y: my, label: opts.metaTopGroup.label, elem: opts.metaTopGroup.elem || 'C' });
    bonds.push({ a: 'r1', b: 'mt', order: 1 });
    if (opts.metaTopGroup.highlight) highlights.push({ x: mx, y: my, r: 15 });
  }

  if (opts.metaBottomGroup) {
    const mx = pts[5].x - 10;
    const my = pts[5].y + 20;
    atoms.push({ id: 'mb', x: mx, y: my, label: opts.metaBottomGroup.label, elem: opts.metaBottomGroup.elem || 'C' });
    bonds.push({ a: 'r5', b: 'mb', order: 1 });
    if (opts.metaBottomGroup.highlight) highlights.push({ x: mx, y: my, r: 15 });
  }

  if (opts.rightGroup) {
    const rx = cx + r + 22;
    const ry = cy;
    if (opts.rightGroup.kind === 'acid' || opts.rightGroup.kind === 'ester') {
      atoms.push({ id: 'c1', x: rx, y: ry, label: '' });
      atoms.push({ id: 'o1', x: rx, y: ry - 24, label: 'O', elem: 'O' });
      atoms.push({ id: 'o2', x: rx + 24, y: ry + 12, label: opts.rightGroup.tailLabel, elem: 'O' });
      bonds.push({ a: 'r3', b: 'c1', order: 1 });
      bonds.push({ a: 'c1', b: 'o1', order: 2 });
      bonds.push({ a: 'c1', b: 'o2', order: 1 });
      if (opts.rightGroup.highlight) highlights.push({ x: rx + 24, y: ry + 12, r: 18 });
    } else if (opts.rightGroup.kind === 'amide') {
      atoms.push({ id: 'c1', x: rx, y: ry, label: '' });
      atoms.push({ id: 'o1', x: rx, y: ry - 24, label: 'O', elem: 'O' });
      atoms.push({ id: 'n1', x: rx + 22, y: ry + 10, label: opts.rightGroup.nLabel || 'NH', elem: 'N' });
      bonds.push({ a: 'r3', b: 'c1', order: 1 });
      bonds.push({ a: 'c1', b: 'o1', order: 2 });
      bonds.push({ a: 'c1', b: 'n1', order: 1 });
      if (opts.rightGroup.tail1) {
        atoms.push({ id: 't1', x: rx + 48, y: ry - 2, label: opts.rightGroup.tail1, elem: opts.rightGroup.tail1Elem || 'C' });
        bonds.push({ a: 'n1', b: 't1', order: 1 });
      }
      if (opts.rightGroup.tail2) {
        atoms.push({ id: 't2', x: rx + 42, y: ry + 28, label: opts.rightGroup.tail2, elem: opts.rightGroup.tail2Elem || 'C' });
        bonds.push({ a: 'n1', b: 't2', order: 1 });
      }
      if (opts.rightGroup.highlight) highlights.push({ x: rx + 34, y: ry + 10, r: 22 });
    } else if (opts.rightGroup.kind === 'simple') {
      atoms.push({ id: 'rs', x: rx + 6, y: ry, label: opts.rightGroup.label, elem: opts.rightGroup.elem || 'C' });
      bonds.push({ a: 'r3', b: 'rs', order: 1 });
      if (opts.rightGroup.highlight) highlights.push({ x: rx + 6, y: ry, r: 16 });
    }
  }

  return { width: 240, height: 132, atoms, bonds, highlights };
}

function makeDiarylAmideGraph(opts) {
  // Left ring (cx=58, cy=68, r=20) -- C(=O) -- N(R) -- CH2 -- Right ring (cx=184, cy=68, r=20)
  const lPts = hexRing(56, 68, 20, 180);
  const rPts = hexRing(184, 68, 20, 180);
  const atoms = [];
  const bonds = [];
  const highlights = [];

  lPts.forEach((p, i) => atoms.push({ id: `l${i}`, x: p.x, y: p.y, label: '' }));
  rPts.forEach((p, i) => atoms.push({ id: `r${i}`, x: p.x, y: p.y, label: '' }));

  for (const prefix of ['l', 'r']) {
    bonds.push(
      { a: `${prefix}0`, b: `${prefix}1`, order: 2 },
      { a: `${prefix}1`, b: `${prefix}2`, order: 1 },
      { a: `${prefix}2`, b: `${prefix}3`, order: 2 },
      { a: `${prefix}3`, b: `${prefix}4`, order: 1 },
      { a: `${prefix}4`, b: `${prefix}5`, order: 2 },
      { a: `${prefix}5`, b: `${prefix}0`, order: 1 }
    );
  }

  // Linker: l3 (76,68) -> c1 (96,68) -> n1 (118,76) -> ch2 (142,68) -> r0 (164,68)
  atoms.push({ id: 'c1', x: 96, y: 68, label: '' });
  atoms.push({ id: 'o1', x: 96, y: 44, label: 'O', elem: 'O' });
  atoms.push({ id: 'n1', x: 118, y: 78, label: opts.nLabel || 'NH', elem: 'N' });
  atoms.push({ id: 'ch2', x: 142, y: 68, label: '' });

  bonds.push(
    { a: 'l3', b: 'c1', order: 1 },
    { a: 'c1', b: 'o1', order: 2 },
    { a: 'c1', b: 'n1', order: 1 },
    { a: 'n1', b: 'ch2', order: 1 },
    { a: 'ch2', b: 'r0', order: 1 }
  );

  if (opts.nSub) {
    atoms.push({ id: 'ns', x: 118, y: 104, label: opts.nSub, elem: 'C' });
    bonds.push({ a: 'n1', b: 'ns', order: 1 });
    if (opts.nSubHighlight) highlights.push({ x: 118, y: 98, r: 16 });
  }

  if (opts.leftPara) {
    atoms.push({ id: 'lp', x: 14, y: 68, label: opts.leftPara.label, elem: opts.leftPara.elem || 'C' });
    bonds.push({ a: 'l0', b: 'lp', order: 1 });
    if (opts.leftPara.highlight) highlights.push({ x: 18, y: 68, r: 16 });
  }
  if (opts.leftMetaTop) {
    atoms.push({ id: 'lmt', x: lPts[1].x - 10, y: lPts[1].y - 18, label: opts.leftMetaTop.label, elem: opts.leftMetaTop.elem || 'O' });
    bonds.push({ a: 'l1', b: 'lmt', order: 1 });
    if (opts.leftMetaTop.highlight) highlights.push({ x: lPts[1].x - 10, y: lPts[1].y - 18, r: 15 });
  }
  if (opts.rightPara) {
    atoms.push({ id: 'rp', x: 224, y: 68, label: opts.rightPara.label, elem: opts.rightPara.elem || 'O' });
    bonds.push({ a: 'r3', b: 'rp', order: 1 });
    if (opts.rightPara.highlight) highlights.push({ x: 220, y: 68, r: 16 });
  }
  if (opts.rightMetaTop) {
    atoms.push({ id: 'rmt', x: rPts[2].x + 12, y: rPts[2].y - 18, label: opts.rightMetaTop.label, elem: opts.rightMetaTop.elem || 'O' });
    bonds.push({ a: 'r2', b: 'rmt', order: 1 });
    if (opts.rightMetaTop.highlight) highlights.push({ x: rPts[2].x + 12, y: rPts[2].y - 18, r: 16 });
  }

  return { width: 244, height: 132, atoms, bonds, highlights };
}

function makeFuranAcrylamideGraph(opts) {
  // 5-membered furan ring on left (cx=56, cy=68) -> alkene/epoxide/hydrate -> C(=O) - NHiBu
  const fPts = pentaRing(52, 68, 21, 18);
  // 0: right-top, 1: bottom-right, 2: bottom-left, 3: top-left, 4: top
  const atoms = [
    { id: 'f0', x: fPts[0].x, y: fPts[0].y, label: '' },
    { id: 'f1', x: fPts[1].x, y: fPts[1].y, label: 'O', elem: 'O' },
    { id: 'f2', x: fPts[2].x, y: fPts[2].y, label: '' },
    { id: 'f3', x: fPts[3].x, y: fPts[3].y, label: '' },
    { id: 'f4', x: fPts[4].x, y: fPts[4].y, label: '' }
  ];
  const bonds = [
    { a: 'f0', b: 'f1', order: 1 },
    { a: 'f1', b: 'f2', order: 1 },
    { a: 'f2', b: 'f3', order: 2 },
    { a: 'f3', b: 'f4', order: 1 },
    { a: 'f4', b: 'f0', order: 2 }
  ];
  const highlights = [];

  // Alkene / epoxide bridge from f0 (72, 61) -> cA (102, 74) -> cB (130, 58) -> cCarb (158, 72)
  atoms.push(
    { id: 'ca', x: 100, y: 74, label: '' },
    { id: 'cb', x: 128, y: 58, label: '' },
    { id: 'cc', x: 158, y: 72, label: '' },
    { id: 'co', x: 158, y: 44, label: 'O', elem: 'O' }
  );
  bonds.push(
    { a: 'f0', b: 'ca', order: 1 },
    { a: 'ca', b: 'cb', order: opts.alkeneOrder ?? 2 },
    { a: 'cb', b: 'cc', order: 1 },
    { a: 'cc', b: 'co', order: 2 }
  );

  if (opts.epoxide) {
    atoms.push({ id: 'ep', x: 114, y: 44, label: 'O', elem: 'O' });
    bonds.push({ a: 'ca', b: 'ep', order: 1 }, { a: 'cb', b: 'ep', order: 1 });
    highlights.push({ x: 114, y: 56, r: 22 });
  }
  if (opts.hydrateOh) {
    atoms.push({ id: 'oh', x: 100, y: 102, label: 'OH', elem: 'O' });
    bonds.push({ a: 'ca', b: 'oh', order: 1 });
    highlights.push({ x: 100, y: 98, r: 16 });
  }
  if (opts.dioxy) {
    atoms.push({ id: 'ox1', x: 52, y: 34, label: '=O', elem: 'O' });
    atoms.push({ id: 'ox2', x: 114, y: 44, label: 'O', elem: 'O' });
    bonds.push({ a: 'f4', b: 'ox1', order: 1 }, { a: 'ca', b: 'ox2', order: 1 }, { a: 'cb', b: 'ox2', order: 1 });
    highlights.push({ x: 84, y: 48, r: 26 });
  }

  if (opts.acidOnly) {
    atoms.push({ id: 'oh2', x: 186, y: 84, label: 'OH', elem: 'O' });
    bonds.push({ a: 'cc', b: 'oh2', order: 1 });
    highlights.push({ x: 186, y: 84, r: 16 });
  } else {
    atoms.push(
      { id: 'nh', x: 186, y: 82, label: 'NH', elem: 'N' },
      { id: 'ibu', x: 218, y: 70, label: 'i-Bu', elem: 'C' }
    );
    bonds.push({ a: 'cc', b: 'nh', order: 1 }, { a: 'nh', b: 'ibu', order: 1 });
  }

  return { width: 244, height: 132, atoms, bonds, highlights };
}

// --- Season 2 Real-World Pharmaceutical Scaffold Builders ---

function makeBetaLactamGraph(opts = {}) {
  // Left phenol-glycine arm -> central beta-lactam (or opened/DKP) -> thiazolidine ring + COOR
  const atoms = [
    { id: 'ph', x: 24, y: 66, label: 'HO-Ph', elem: 'O' },
    { id: 'ch', x: 76, y: 66, label: 'CHNH2', elem: 'N' },
    { id: 'co1', x: 112, y: 66, label: '' },
    { id: 'o1', x: 112, y: 40, label: 'O', elem: 'O' },
    { id: 'nh1', x: 136, y: 66, label: 'NH', elem: 'N' }
  ];
  const bonds = [
    { a: 'ph', b: 'ch', order: 1 },
    { a: 'ch', b: 'co1', order: 1 },
    { a: 'co1', b: 'o1', order: 2 },
    { a: 'co1', b: 'nh1', order: 1 }
  ];
  const highlights = [];

  if (opts.mode === 'dkp') {
    atoms.push(
      { id: 'd1', x: 162, y: 50, label: '' },
      { id: 'd2', x: 162, y: 84, label: 'NH', elem: 'N' },
      { id: 'd3', x: 132, y: 98, label: '=O', elem: 'O' },
      { id: 's1', x: 194, y: 46, label: 'S', elem: 'S' },
      { id: 'cme', x: 226, y: 66, label: 'CMe2', elem: 'C' },
      { id: 'cco', x: 204, y: 98, label: 'COOH', elem: 'O' }
    );
    bonds.push(
      { a: 'nh1', b: 'd1', order: 1 },
      { a: 'd1', b: 'd2', order: 1 },
      { a: 'd2', b: 'd3', order: 2 },
      { a: 'd3', b: 'ch', order: 1 },
      { a: 'd1', b: 's1', order: 1 },
      { a: 's1', b: 'cme', order: 1 },
      { a: 'cme', b: 'cco', order: 1 },
      { a: 'cco', b: 'd2', order: 1 }
    );
    highlights.push({ x: 148, y: 74, r: 22 });
  } else if (opts.mode === 'open-me' || opts.mode === 'open-oh') {
    const esterLabel = opts.mode === 'open-me' ? 'COOMe' : 'COOH';
    atoms.push(
      { id: 'c6', x: 164, y: 54, label: '' },
      { id: 'est', x: 164, y: 24, label: esterLabel, elem: 'O' },
      { id: 'c5', x: 190, y: 66, label: '' },
      { id: 's1', x: 210, y: 44, label: 'S', elem: 'S' },
      { id: 'c2', x: 238, y: 66, label: 'CMe2', elem: 'C' },
      { id: 'c3', x: 220, y: 98, label: 'COOH', elem: 'O' },
      { id: 'n4', x: 184, y: 96, label: 'NH', elem: 'N' }
    );
    bonds.push(
      { a: 'nh1', b: 'c6', order: 1 },
      { a: 'c6', b: 'est', order: 1 },
      { a: 'c6', b: 'c5', order: 1 },
      { a: 'c5', b: 's1', order: 1 },
      { a: 's1', b: 'c2', order: 1 },
      { a: 'c2', b: 'c3', order: 1 },
      { a: 'c3', b: 'n4', order: 1 },
      { a: 'n4', b: 'c5', order: 1 }
    );
    highlights.push({ x: 166, y: 32, r: 21 });
  } else {
    const tailLabel = opts.mode === 'closed-me' ? 'COOMe' : 'COOH';
    atoms.push(
      { id: 'c6', x: 162, y: 52, label: '' },
      { id: 'c7', x: 162, y: 84, label: '=O', elem: 'O' },
      { id: 'c5', x: 190, y: 52, label: '' },
      { id: 'n4', x: 190, y: 84, label: 'N', elem: 'N' },
      { id: 's1', x: 216, y: 42, label: 'S', elem: 'S' },
      { id: 'c2', x: 240, y: 68, label: 'CMe2', elem: 'C' },
      { id: 'c3', x: 220, y: 102, label: tailLabel, elem: 'O' }
    );
    bonds.push(
      { a: 'nh1', b: 'c6', order: 1 },
      { a: 'c6', b: 'c7', order: 1 },
      { a: 'c6', b: 'c5', order: 1 },
      { a: 'c7', b: 'n4', order: 1 },
      { a: 'c5', b: 'n4', order: 1 },
      { a: 'c5', b: 's1', order: 1 },
      { a: 's1', b: 'c2', order: 1 },
      { a: 'c2', b: 'c3', order: 1 },
      { a: 'c3', b: 'n4', order: 1 }
    );
    if (opts.mode === 'closed-me') {
      highlights.push({ x: 220, y: 102, r: 19 });
    }
  }
  return { width: 266, height: 132, atoms, bonds, highlights };
}

function makeCetirizineGraph(opts = {}) {
  // Cl-Ph / Ph benzhydryl on left -> piperazine ring -> side chain
  const pPts = hexRing(124, 68, 20, 180);
  const atoms = [
    { id: 'clph', x: 32, y: 40, label: '4-Cl-Ph', elem: 'Cl' },
    { id: 'ph', x: 32, y: 96, label: 'Ph', elem: 'C' },
    { id: 'ch', x: 74, y: 68, label: 'CH', elem: 'C' },
    { id: 'p0', x: pPts[0].x, y: pPts[0].y, label: 'N', elem: 'N' },
    { id: 'p1', x: pPts[1].x, y: pPts[1].y, label: '' },
    { id: 'p2', x: pPts[2].x, y: pPts[2].y, label: '' },
    { id: 'p3', x: pPts[3].x, y: pPts[3].y, label: opts.nOxide ? 'N+' : opts.impA ? 'NH' : 'N', elem: 'N' },
    { id: 'p4', x: pPts[4].x, y: pPts[4].y, label: '' },
    { id: 'p5', x: pPts[5].x, y: pPts[5].y, label: '' }
  ];
  const bonds = [
    { a: 'clph', b: 'ch', order: 1 },
    { a: 'ph', b: 'ch', order: 1 },
    { a: 'ch', b: 'p0', order: 1 },
    { a: 'p0', b: 'p1', order: 1 },
    { a: 'p1', b: 'p2', order: 1 },
    { a: 'p2', b: 'p3', order: 1 },
    { a: 'p3', b: 'p4', order: 1 },
    { a: 'p4', b: 'p5', order: 1 },
    { a: 'p5', b: 'p0', order: 1 }
  ];
  const highlights = [];

  if (opts.impA) {
    highlights.push({ x: pPts[3].x, y: pPts[3].y, r: 16 });
  } else {
    atoms.push(
      { id: 'eo', x: 176, y: 68, label: 'C2H4O', elem: 'O' },
      { id: 'tail', x: 234, y: 68, label: opts.tailLabel || 'COOH', elem: 'O' }
    );
    bonds.push(
      { a: 'p3', b: 'eo', order: 1 },
      { a: 'eo', b: 'tail', order: 1 }
    );
    if (opts.nOxide) {
      atoms.push({ id: 'ox', x: pPts[3].x, y: pPts[3].y - 26, label: 'O-', elem: 'O' });
      bonds.push({ a: 'p3', b: 'ox', order: 1 });
      highlights.push({ x: pPts[3].x, y: pPts[3].y - 16, r: 19 });
    }
    if (opts.tailHighlight) {
      highlights.push({ x: 234, y: 68, r: 22 });
    }
  }
  return { width: 272, height: 132, atoms, bonds, highlights };
}

function makeSartanBiphenylGraph(opts = {}) {
  // Left benzene (cx=72) -- Right benzene (cx=138) + Tetrazole ring on top-right + Left para substituent
  const lPts = hexRing(76, 76, 19, 180);
  const rPts = hexRing(136, 76, 19, 180);
  const tPts = pentaRing(174, 38, 16, -90);
  const atoms = [];
  const bonds = [];
  const highlights = [];

  lPts.forEach((p, i) => atoms.push({ id: `l${i}`, x: p.x, y: p.y, label: '' }));
  rPts.forEach((p, i) => atoms.push({ id: `r${i}`, x: p.x, y: p.y, label: '' }));
  const tetLabels = ['', 'N', 'N', 'NH', 'N'];
  tPts.forEach((p, i) => atoms.push({ id: `t${i}`, x: p.x, y: p.y, label: tetLabels[i], elem: tetLabels[i] ? 'N' : undefined }));

  for (const px of ['l', 'r']) {
    bonds.push(
      { a: `${px}0`, b: `${px}1`, order: 2 },
      { a: `${px}1`, b: `${px}2`, order: 1 },
      { a: `${px}2`, b: `${px}3`, order: 2 },
      { a: `${px}3`, b: `${px}4`, order: 1 },
      { a: `${px}4`, b: `${px}5`, order: 2 },
      { a: `${px}5`, b: `${px}0`, order: 1 }
    );
  }
  bonds.push(
    { a: 'l3', b: 'r0', order: 1 },
    { a: 'r2', b: 't0', order: 1 },
    { a: 't0', b: 't1', order: 2 },
    { a: 't1', b: 't2', order: 1 },
    { a: 't2', b: 't3', order: 1 },
    { a: 't3', b: 't4', order: 1 },
    { a: 't4', b: 't0', order: 1 }
  );

  atoms.push({ id: 'sub', x: 28, y: 76, label: opts.leftLabel || 'CH2-Val', elem: opts.leftElem || 'N' });
  bonds.push({ a: 'l0', b: 'sub', order: 1 });
  if (opts.leftHighlight) {
    highlights.push({ x: 30, y: 76, r: 22 });
  }
  if (opts.extraTag) {
    atoms.push({ id: 'ext', x: 28, y: 42, label: opts.extraTag, elem: 'O' });
    bonds.push({ a: 'sub', b: 'ext', order: 1 });
    if (opts.extraHighlight) highlights.push({ x: 28, y: 42, r: 17 });
  }
  return { width: 244, height: 132, atoms, bonds, highlights };
}

function makeRanitidineOrSmallGraph(opts = {}) {
  if (opts.kind === 'ndma') {
    // Explicit skeletal + methyl H detail for (CH3)2N-N=O (>= 6 atoms & bonds)
    const atoms = [
      { id: 'h1', x: 38, y: 26, label: 'H3', elem: 'C' },
      { id: 'c1', x: 64, y: 44, label: 'C', elem: 'C' },
      { id: 'h2', x: 38, y: 106, label: 'H3', elem: 'C' },
      { id: 'c2', x: 64, y: 88, label: 'C', elem: 'C' },
      { id: 'n1', x: 108, y: 66, label: 'N', elem: 'N' },
      { id: 'n2', x: 152, y: 66, label: 'N', elem: 'N' },
      { id: 'o1', x: 196, y: 66, label: 'O', elem: 'O' }
    ];
    const bonds = [
      { a: 'h1', b: 'c1', order: 1 },
      { a: 'h2', b: 'c2', order: 1 },
      { a: 'c1', b: 'n1', order: 1 },
      { a: 'c2', b: 'n1', order: 1 },
      { a: 'n1', b: 'n2', order: 1 },
      { a: 'n2', b: 'o1', order: 2 }
    ];
    return { width: 244, height: 132, atoms, bonds, highlights: [{ x: 158, y: 66, r: 26 }] };
  }
  if (opts.kind === 'dmf') {
    const atoms = [
      { id: 'h1', x: 38, y: 26, label: 'H3', elem: 'C' },
      { id: 'c1', x: 64, y: 44, label: 'C', elem: 'C' },
      { id: 'h2', x: 38, y: 106, label: 'H3', elem: 'C' },
      { id: 'c2', x: 64, y: 88, label: 'C', elem: 'C' },
      { id: 'n1', x: 108, y: 66, label: 'N', elem: 'N' },
      { id: 'ch', x: 154, y: 66, label: 'CH', elem: 'C' },
      { id: 'o1', x: 196, y: 48, label: 'O', elem: 'O' }
    ];
    const bonds = [
      { a: 'h1', b: 'c1', order: 1 },
      { a: 'h2', b: 'c2', order: 1 },
      { a: 'c1', b: 'n1', order: 1 },
      { a: 'c2', b: 'n1', order: 1 },
      { a: 'n1', b: 'ch', order: 1 },
      { a: 'ch', b: 'o1', order: 2 }
    ];
    return { width: 244, height: 132, atoms, bonds, highlights: [{ x: 168, y: 60, r: 22 }] };
  }

  // Furan core on left + Me2NCH2 + optional thioethyl-nitroethene right arm
  const fPts = pentaRing(88, 68, 20, 18);
  const atoms = [
    { id: 'dma', x: 26, y: 68, label: 'Me2NCH2', elem: 'N' },
    { id: 'f0', x: fPts[0].x, y: fPts[0].y, label: '' },
    { id: 'f1', x: fPts[1].x, y: fPts[1].y, label: 'O', elem: 'O' },
    { id: 'f2', x: fPts[2].x, y: fPts[2].y, label: '' },
    { id: 'f3', x: fPts[3].x, y: fPts[3].y, label: '' },
    { id: 'f4', x: fPts[4].x, y: fPts[4].y, label: '' }
  ];
  const bonds = [
    { a: 'dma', b: 'f2', order: 1 },
    { a: 'f0', b: 'f1', order: 1 },
    { a: 'f1', b: 'f2', order: 1 },
    { a: 'f2', b: 'f3', order: 2 },
    { a: 'f3', b: 'f4', order: 1 },
    { a: 'f4', b: 'f0', order: 2 }
  ];
  const highlights = [];

  if (opts.kind === 'impF') {
    atoms.push({ id: 'oh', x: 148, y: 62, label: 'CH2OH', elem: 'O' });
    bonds.push({ a: 'f0', b: 'oh', order: 1 });
    highlights.push({ x: 148, y: 62, r: 19 });
  } else {
    atoms.push(
      { id: 's1', x: 138, y: 68, label: opts.sOxide ? 'S=O' : 'S', elem: 'S' },
      { id: 'et', x: 184, y: 68, label: 'C2H4NH', elem: 'N' },
      { id: 'ne', x: 242, y: 68, label: '=CHNO2', elem: 'N' }
    );
    bonds.push(
      { a: 'f0', b: 's1', order: 1 },
      { a: 's1', b: 'et', order: 1 },
      { a: 'et', b: 'ne', order: 1 }
    );
    if (opts.sOxide) highlights.push({ x: 138, y: 68, r: 18 });
  }
  return { width: 274, height: 132, atoms, bonds, highlights };
}

function makeSorafenibGraph(opts = {}) {
  // Left pyridine ring (with N or N+-O-) -- O -- middle phenyl -- NHCONH -- Cl/CF3-Ph
  const pPts = hexRing(62, 72, 20, 180);
  const mPts = hexRing(130, 72, 18, 180);
  const atoms = [
    { id: 'am', x: 28, y: 34, label: opts.amideLabel || 'CONHMe', elem: 'N' },
    { id: 'p0', x: pPts[0].x, y: pPts[0].y, label: '' },
    { id: 'p1', x: pPts[1].x, y: pPts[1].y, label: '' },
    { id: 'p2', x: pPts[2].x, y: pPts[2].y, label: opts.nOxide ? 'N+' : 'N', elem: 'N' },
    { id: 'p3', x: pPts[3].x, y: pPts[3].y, label: '' },
    { id: 'p4', x: pPts[4].x, y: pPts[4].y, label: '' },
    { id: 'p5', x: pPts[5].x, y: pPts[5].y, label: '' },
    { id: 'eo', x: 96, y: 72, label: 'O', elem: 'O' },
    { id: 'ur', x: 178, y: 72, label: 'HNCONH', elem: 'N' },
    { id: 'ar', x: 242, y: 72, label: opts.desChloro ? 'CF3-Ph' : 'Cl,CF3-Ph', elem: opts.desChloro ? 'F' : 'Cl' }
  ];
  mPts.forEach((p, i) => atoms.push({ id: `m${i}`, x: p.x, y: p.y, label: '' }));
  const bonds = [
    { a: 'am', b: 'p1', order: 1 },
    { a: 'p0', b: 'p1', order: 2 },
    { a: 'p1', b: 'p2', order: 1 },
    { a: 'p2', b: 'p3', order: 2 },
    { a: 'p3', b: 'p4', order: 1 },
    { a: 'p4', b: 'p5', order: 2 },
    { a: 'p5', b: 'p0', order: 1 },
    { a: 'p3', b: 'eo', order: 1 },
    { a: 'eo', b: 'm0', order: 1 },
    { a: 'm0', b: 'm1', order: 2 },
    { a: 'm1', b: 'm2', order: 1 },
    { a: 'm2', b: 'm3', order: 2 },
    { a: 'm3', b: 'm4', order: 1 },
    { a: 'm4', b: 'm5', order: 2 },
    { a: 'm5', b: 'm0', order: 1 },
    { a: 'm3', b: 'ur', order: 1 },
    { a: 'ur', b: 'ar', order: 1 }
  ];
  const highlights = [];
  if (opts.nOxide) {
    atoms.push({ id: 'no', x: pPts[2].x + 14, y: pPts[2].y - 22, label: 'O-', elem: 'O' });
    bonds.push({ a: 'p2', b: 'no', order: 1 });
    highlights.push({ x: pPts[2].x + 8, y: pPts[2].y - 12, r: 21 });
  }
  if (opts.amideHighlight) highlights.push({ x: 28, y: 34, r: 20 });
  if (opts.desChloro) highlights.push({ x: 242, y: 72, r: 21 });
  return { width: 282, height: 132, atoms, bonds, highlights };
}

function makeFluoroquinoloneGraph(opts = {}) {
  // Left piperazine (or opened ethylenediamine) -- fused quinolone bicyclic ring -- C3 COOH (or H for Imp E)
  const bPts = hexRing(116, 68, 21, 180);
  const qPts = hexRing(154, 68, 21, 180);
  const atoms = [];
  const bonds = [];
  const highlights = [];

  bPts.forEach((p, i) => atoms.push({ id: `b${i}`, x: p.x, y: p.y, label: '' }));
  qPts.forEach((p, i) => {
    const lbl = i === 4 ? 'N' : '';
    atoms.push({ id: `q${i}`, x: p.x, y: p.y, label: lbl, elem: lbl ? 'N' : undefined });
  });

  bonds.push(
    { a: 'b0', b: 'b1', order: 2 },
    { a: 'b1', b: 'b2', order: 1 },
    { a: 'b2', b: 'b3', order: 2 },
    { a: 'b3', b: 'b4', order: 1 },
    { a: 'b4', b: 'b5', order: 2 },
    { a: 'b5', b: 'b0', order: 1 },
    { a: 'b2', b: 'q1', order: 1 },
    { a: 'q1', b: 'q2', order: 1 },
    { a: 'q2', b: 'q3', order: 2 },
    { a: 'q3', b: 'q4', order: 1 },
    { a: 'q4', b: 'b4', order: 1 }
  );

  // C=O at top of quinolone (q1) and cyclopropyl on N (q4)
  atoms.push(
    { id: 'ko', x: qPts[1].x, y: qPts[1].y - 22, label: 'O', elem: 'O' },
    { id: 'cp', x: qPts[4].x + 6, y: qPts[4].y + 24, label: 'c-Pr', elem: 'C' }
  );
  bonds.push(
    { a: 'q1', b: 'ko', order: 2 },
    { a: 'q4', b: 'cp', order: 1 }
  );

  // C-6 Fluorine (or H for Imp B)
  atoms.push({ id: 'f6', x: bPts[1].x - 8, y: bPts[1].y - 20, label: opts.desFluoro ? 'H' : 'F', elem: opts.desFluoro ? 'C' : 'F' });
  bonds.push({ a: 'b1', b: 'f6', order: 1 });
  if (opts.desFluoro) highlights.push({ x: bPts[1].x - 8, y: bPts[1].y - 20, r: 16 });

  // C-7 Piperazine / Ethylenediamine / N-Nitroso
  const leftLabel = opts.impC ? 'HN-C2H4-NH2' : opts.nNitroso ? 'ON-Pip' : 'HN-Pip';
  atoms.push({ id: 'pip', x: 46, y: 68, label: leftLabel, elem: 'N' });
  bonds.push({ a: 'b0', b: 'pip', order: 1 });
  if (opts.impC || opts.nNitroso) highlights.push({ x: 46, y: 68, r: 24 });

  // C-3 Carboxylic acid (or H for Imp E decarboxylated!)
  atoms.push({ id: 'c3', x: 218, y: 68, label: opts.decarboxylated ? 'H (-CO2)' : 'COOH', elem: opts.decarboxylated ? 'C' : 'O' });
  bonds.push({ a: 'q3', b: 'c3', order: 1 });
  if (opts.decarboxylated) highlights.push({ x: 218, y: 68, r: 22 });

  return { width: 262, height: 132, atoms, bonds, highlights };
}

// Library of clean 2D molecular structure graphs keyed by structureId
function getStructureGraph(structureId) {
  switch (structureId) {
    // --- Season 2 Case S2-1: Amoxicillin & Beta-Lactam Methanolysis ---
    case 's2_01_api':
      return makeBetaLactamGraph({ mode: 'intact' });
    case 's2_01_penicilloic':
      return makeBetaLactamGraph({ mode: 'open-oh' });
    case 's2_01_meoh_ester':
      return makeBetaLactamGraph({ mode: 'open-me' });
    case 's2_01_closed_me':
      return makeBetaLactamGraph({ mode: 'closed-me' });
    case 's2_01_dkp':
      return makeBetaLactamGraph({ mode: 'dkp' });

    // --- Season 2 Case S2-2: Cetirizine & Sorbitol/Glycerol Monoesters ---
    case 's2_02_api':
      return makeCetirizineGraph({ tailLabel: 'COOH' });
    case 's2_02_noxide':
      return makeCetirizineGraph({ tailLabel: 'COOH', nOxide: true });
    case 's2_02_sorbitol':
      return makeCetirizineGraph({ tailLabel: 'COO-Sorb', tailHighlight: true });
    case 's2_02_glycerol':
      return makeCetirizineGraph({ tailLabel: 'COO-Glyc', tailHighlight: true });
    case 's2_02_impa':
      return makeCetirizineGraph({ impA: true });

    // --- Season 2 Case S2-3: Valsartan & AZBT (ICH M7 Class 2) ---
    case 's2_03_api':
      return makeSartanBiphenylGraph({ leftLabel: 'CH2-Val', leftElem: 'N' });
    case 's2_03_azbt':
      return makeSartanBiphenylGraph({ leftLabel: 'CH2-N3', leftElem: 'N', leftHighlight: true });
    case 's2_03_ch2oh':
      return makeSartanBiphenylGraph({ leftLabel: 'CH2OH', leftElem: 'O', leftHighlight: true });
    case 's2_03_cho':
      return makeSartanBiphenylGraph({ leftLabel: 'CHO', leftElem: 'O', leftHighlight: true });
    case 's2_03_me_ester':
      return makeSartanBiphenylGraph({ leftLabel: 'CH2-Val', leftElem: 'N', extraTag: 'COOMe', extraHighlight: true });

    // --- Season 2 Case S2-4: Ranitidine & Thermal HS-GC-MS NDMA ---
    case 's2_04_api':
      return makeRanitidineOrSmallGraph({ kind: 'api' });
    case 's2_04_dmf':
      return makeRanitidineOrSmallGraph({ kind: 'dmf' });
    case 's2_04_ndma':
      return makeRanitidineOrSmallGraph({ kind: 'ndma' });
    case 's2_04_soxide':
      return makeRanitidineOrSmallGraph({ kind: 'api', sOxide: true });
    case 's2_04_impf':
      return makeRanitidineOrSmallGraph({ kind: 'impF' });

    // --- Season 2 Case S2-5: Sorafenib & Pyridine N-oxide IS-CID ---
    case 's2_05_api':
      return makeSorafenibGraph({});
    case 's2_05_desmethyl':
      return makeSorafenibGraph({ amideLabel: 'CONH2', amideHighlight: true });
    case 's2_05_deschloro':
      return makeSorafenibGraph({ desChloro: true });
    case 's2_05_noxide':
      return makeSorafenibGraph({ nOxide: true });
    case 's2_05_acid':
      return makeSorafenibGraph({ amideLabel: 'COOH', amideHighlight: true });

    // --- Season 2 Case S2-6: Ciprofloxacin & Impurity E (RRF 6.7) ---
    case 's2_06_api':
      return makeFluoroquinoloneGraph({});
    case 's2_06_impc':
      return makeFluoroquinoloneGraph({ impC: true });
    case 's2_06_impb':
      return makeFluoroquinoloneGraph({ desFluoro: true });
    case 's2_06_nitroso':
      return makeFluoroquinoloneGraph({ nNitroso: true });
    case 's2_06_impe':
      return makeFluoroquinoloneGraph({ decarboxylated: true });

    // --- Case 01: 4-(butyrylamino)benzoic acid & methyl ester artifact ---
    case 'c01_api':
      return makeBenzamideGraph({
        leftGroup: { label: 'BuCONH', elem: 'N' },
        rightGroup: { kind: 'acid', tailLabel: 'OH' }
      });
    case 'c01_me_ester':
      return makeBenzamideGraph({
        leftGroup: { label: 'BuCONH', elem: 'N' },
        rightGroup: { kind: 'ester', tailLabel: 'OCH3', highlight: true }
      });
    case 'c01_n_me':
      return makeBenzamideGraph({
        leftGroup: { label: 'BuCON(Me)', elem: 'N', highlight: true },
        rightGroup: { kind: 'acid', tailLabel: 'OH' }
      });
    case 'c01_et_ester':
      return makeBenzamideGraph({
        leftGroup: { label: 'BuCONH', elem: 'N' },
        rightGroup: { kind: 'ester', tailLabel: 'OEt', highlight: true }
      });
    case 'c01_decarb':
      return makeBenzamideGraph({
        leftGroup: { label: 'BuCONH', elem: 'N' },
        rightGroup: { kind: 'simple', label: 'H', elem: 'C', highlight: true }
      });

    // --- Case 02: 4-fluoro-3-nitro-N-propylbenzamide & DMA SNAr ---
    case 'c02_api':
      return makeBenzamideGraph({
        leftGroup: { label: 'F', elem: 'F' },
        metaTopGroup: { label: 'NO2', elem: 'N' },
        rightGroup: { kind: 'amide', nLabel: 'NH', tail1: 'Pr' }
      });
    case 'c02_dma':
      return makeBenzamideGraph({
        leftGroup: { label: 'NMe2', elem: 'N', highlight: true },
        metaTopGroup: { label: 'NO2', elem: 'N' },
        rightGroup: { kind: 'amide', nLabel: 'NH', tail1: 'Pr' }
      });
    case 'c02_phenol':
      return makeBenzamideGraph({
        leftGroup: { label: 'OH', elem: 'O', highlight: true },
        metaTopGroup: { label: 'NO2', elem: 'N' },
        rightGroup: { kind: 'amide', nLabel: 'NH', tail1: 'Pr' }
      });
    case 'c02_formyl':
      return makeBenzamideGraph({
        leftGroup: { label: 'F', elem: 'F' },
        metaTopGroup: { label: 'NO2', elem: 'N' },
        rightGroup: { kind: 'amide', nLabel: 'N', tail1: 'Pr', tail2: 'CHO', tail2Elem: 'O', highlight: true }
      });
    case 'c02_mma':
      return makeBenzamideGraph({
        leftGroup: { label: 'NHMe', elem: 'N', highlight: true },
        metaTopGroup: { label: 'NO2', elem: 'N' },
        rightGroup: { kind: 'amide', nLabel: 'NH', tail1: 'Pr' }
      });

    // --- Case 03: 4-chloro-N-(2-hydroxyethyl)-3-methylbenzamide & protodechlorination ---
    case 'c03_api':
      return makeBenzamideGraph({
        leftGroup: { label: 'Cl', elem: 'Cl' },
        metaTopGroup: { label: 'Me', elem: 'C' },
        rightGroup: { kind: 'amide', nLabel: 'NH', tail1: 'CH2CH2OH', tail1Elem: 'O' }
      });
    case 'c03_deschloro':
      return makeBenzamideGraph({
        leftGroup: { label: 'H', elem: 'C', highlight: true },
        metaTopGroup: { label: 'Me', elem: 'C' },
        rightGroup: { kind: 'amide', nLabel: 'NH', tail1: 'CH2CH2OH', tail1Elem: 'O' }
      });
    case 'c03_dehydroxyl':
      return makeBenzamideGraph({
        leftGroup: { label: 'Cl', elem: 'Cl' },
        metaTopGroup: { label: 'Me', elem: 'C' },
        rightGroup: { kind: 'amide', nLabel: 'NH', tail1: 'Et', highlight: true }
      });
    case 'c03_demethyl':
      return makeBenzamideGraph({
        leftGroup: { label: 'Cl', elem: 'Cl' },
        metaTopGroup: { label: 'H', elem: 'C', highlight: true },
        rightGroup: { kind: 'amide', nLabel: 'NH', tail1: 'CH2CH2OH', tail1Elem: 'O' }
      });
    case 'c03_acid':
      return makeBenzamideGraph({
        leftGroup: { label: 'Cl', elem: 'Cl' },
        metaTopGroup: { label: 'Me', elem: 'C' },
        rightGroup: { kind: 'acid', tailLabel: 'OH', highlight: true }
      });

    // --- Case 04: TEA diethylamine spy coupling ---
    case 'c04_api':
      return makeDiarylAmideGraph({
        leftPara: { label: 'OMe', elem: 'O' },
        leftMetaTop: { label: 'OMe', elem: 'O' },
        rightPara: { label: 'F', elem: 'F' }
      });
    case 'c04_diethyl':
      return makeBenzamideGraph({
        leftGroup: { label: 'OMe', elem: 'O' },
        metaTopGroup: { label: 'OMe', elem: 'O' },
        rightGroup: { kind: 'amide', nLabel: 'N', tail1: 'Et', tail2: 'Et', highlight: true }
      });
    case 'c04_hobt':
      return makeBenzamideGraph({
        leftGroup: { label: 'OMe', elem: 'O' },
        metaTopGroup: { label: 'OMe', elem: 'O' },
        rightGroup: { kind: 'ester', tailLabel: 'OBt', highlight: true }
      });
    case 'c04_demethyl':
      return makeDiarylAmideGraph({
        leftPara: { label: 'OH', elem: 'O', highlight: true },
        leftMetaTop: { label: 'OMe', elem: 'O' },
        rightPara: { label: 'F', elem: 'F' }
      });
    case 'c04_monoethyl':
      return makeBenzamideGraph({
        leftGroup: { label: 'OMe', elem: 'O' },
        metaTopGroup: { label: 'OMe', elem: 'O' },
        rightGroup: { kind: 'amide', nLabel: 'NH', tail1: 'Et', highlight: true }
      });

    // --- Case 05: Mass balance deficit UV-silent epoxide ---
    case 'c05_api':
      return makeFuranAcrylamideGraph({ alkeneOrder: 2 });
    case 'c05_epoxide':
      return makeFuranAcrylamideGraph({ alkeneOrder: 1, epoxide: true });
    case 'c05_acid':
      return makeFuranAcrylamideGraph({ alkeneOrder: 2, acidOnly: true });
    case 'c05_hydrate':
      return makeFuranAcrylamideGraph({ alkeneOrder: 1, hydrateOh: true });
    case 'c05_dioxy':
      return makeFuranAcrylamideGraph({ alkeneOrder: 1, dioxy: true });

    // --- Case 06: Two-step carry-over positional isomer ---
    case 'c06_api':
      return makeDiarylAmideGraph({
        leftPara: { label: 'Me', elem: 'C' },
        rightPara: { label: 'OMe', elem: 'O' }
      });
    case 'c06_meta':
      return makeDiarylAmideGraph({
        leftPara: { label: 'Me', elem: 'C' },
        rightMetaTop: { label: 'OMe', elem: 'O', highlight: true }
      });
    case 'c06_nme':
      return makeDiarylAmideGraph({
        nLabel: 'N',
        nSub: 'Me',
        nSubHighlight: true,
        rightPara: { label: 'OMe', elem: 'O' }
      });
    case 'c06_benzyl_oh':
      return makeDiarylAmideGraph({
        leftPara: { label: 'CH2OH', elem: 'O', highlight: true },
        rightPara: { label: 'OMe', elem: 'O' }
      });
    case 'c06_phenol':
      return makeDiarylAmideGraph({
        leftPara: { label: 'Me', elem: 'C' },
        rightPara: { label: 'OH', elem: 'O', highlight: true }
      });

    // --- Procedural Seed Templates ---
    default: {
      // Season 2 artifact-forensics pack (S2-7..S2-11) lives in its own module
      const artifactGraph = getArtifactStructureGraph(structureId);
      if (artifactGraph) return artifactGraph;
      // Dynamic procedural structure descriptors encoded as 'proc:<left>:<elem>:<right>:<highlight>'
      if (typeof structureId === 'string' && structureId.startsWith('proc:')) {
        const [, leftLabel, leftElem, rightKind, rightTail, hlSide] = structureId.split(':');
        return makeBenzamideGraph({
          leftGroup: leftLabel ? { label: leftLabel, elem: leftElem || 'C', highlight: hlSide === 'left' } : null,
          rightGroup:
            rightKind === 'ester'
              ? { kind: 'ester', tailLabel: rightTail || 'OMe', highlight: hlSide === 'right' }
              : rightKind === 'amide'
                ? { kind: 'amide', nLabel: 'NH', tail1: rightTail || 'Me', highlight: hlSide === 'right' }
                : rightKind === 'amide2'
                  ? { kind: 'amide', nLabel: 'N', tail1: rightTail || 'Ac', tail2: 'Pr', highlight: hlSide === 'right' }
                  : { kind: 'simple', label: rightTail || 'R', highlight: hlSide === 'right' }
        });
      }
      return makeBenzamideGraph({
        leftGroup: { label: 'R1', elem: 'C' },
        rightGroup: { kind: 'simple', label: 'R2', elem: 'C' }
      });
    }
  }
}
function createMoleculeSvgElement(doc, structureId, options = {}) {
  const { highlightDiff = true, ariaLabel = 'Chemical structure' } = options;
  const graph = getStructureGraph(structureId);
  const atomMap = new Map(graph.atoms.map((a) => [a.id, a]));

  const svg = doc.createElementNS(SVG_NS, 'svg');
  svg.setAttribute('viewBox', `0 0 ${graph.width} ${graph.height}`);
  svg.setAttribute('class', 'mol-svg');
  svg.setAttribute('role', 'img');
  svg.setAttribute('aria-label', ariaLabel);

  // Subtle modification highlight halo
  if (highlightDiff && graph.highlights && graph.highlights.length > 0) {
    for (const h of graph.highlights) {
      const circle = doc.createElementNS(SVG_NS, 'circle');
      circle.setAttribute('cx', String(h.x));
      circle.setAttribute('cy', String(h.y));
      circle.setAttribute('r', String(h.r));
      circle.setAttribute('class', 'mol-highlight-ring');
      svg.appendChild(circle);
    }
  }

  // Bonds
  for (const bond of graph.bonds) {
    const a = atomMap.get(bond.a);
    const b = atomMap.get(bond.b);
    if (!a || !b) continue;

    const dx = b.x - a.x;
    const dy = b.y - a.y;
    const len = Math.hypot(dx, dy) || 1;
    const nx = -dy / len;
    const ny = dx / len;

    const line1 = doc.createElementNS(SVG_NS, 'line');
    line1.setAttribute('x1', a.x.toFixed(1));
    line1.setAttribute('y1', a.y.toFixed(1));
    line1.setAttribute('x2', b.x.toFixed(1));
    line1.setAttribute('y2', b.y.toFixed(1));
    line1.setAttribute('class', 'mol-bond');
    svg.appendChild(line1);

    if (bond.order === 2) {
      const inset = 0.14;
      const offset = 3.6;
      const x1 = a.x + dx * inset + nx * offset;
      const y1 = a.y + dy * inset + ny * offset;
      const x2 = b.x - dx * inset + nx * offset;
      const y2 = b.y - dy * inset + ny * offset;
      const line2 = doc.createElementNS(SVG_NS, 'line');
      line2.setAttribute('x1', x1.toFixed(1));
      line2.setAttribute('y1', y1.toFixed(1));
      line2.setAttribute('x2', x2.toFixed(1));
      line2.setAttribute('y2', y2.toFixed(1));
      line2.setAttribute('class', 'mol-bond mol-bond-double');
      svg.appendChild(line2);
    }
  }

  // Atom labels with subtle background mask pill so bonds don't clutter letters
  for (const atom of graph.atoms) {
    if (!atom.label) continue;
    const estWidth = Math.max(14, atom.label.length * 7.2 + 6);
    const bg = doc.createElementNS(SVG_NS, 'rect');
    bg.setAttribute('x', (atom.x - estWidth / 2).toFixed(1));
    bg.setAttribute('y', (atom.y - 8).toFixed(1));
    bg.setAttribute('width', estWidth.toFixed(1));
    bg.setAttribute('height', '16');
    bg.setAttribute('rx', '4');
    bg.setAttribute('class', 'mol-atom-bg');
    svg.appendChild(bg);

    const text = doc.createElementNS(SVG_NS, 'text');
    text.setAttribute('x', atom.x.toFixed(1));
    text.setAttribute('y', (atom.y + 4).toFixed(1));
    text.setAttribute('text-anchor', 'middle');
    text.setAttribute('class', 'mol-atom-label');
    if (atom.elem && ATOM_COLORS[atom.elem]) {
      text.setAttribute('fill', ATOM_COLORS[atom.elem]);
    }
    text.textContent = atom.label;
    svg.appendChild(text);
  }

  return svg;
}

// --- core/cases.js ---
function enrichSuspect(s, parentFormula) {
  const ion = computeIonMasses(s.formula);
  const delta = computeFormulaDelta(parentFormula, s.formula);
  const iso = computeIsotopeEnvelope(s.formula, 'M+H', 4);
  return {
    ...s,
    mhPlus: Number(ion.mhPlus.toFixed(4)),
    neutralMass: Number(ion.neutral.toFixed(4)),
    deltaDa: Number(delta.deltaDa.toFixed(4)),
    deltaFormula: delta.diffLabel,
    mPlus2Rel: iso[2].relIntensity
  };
}
function enrichCase(raw) {
  const apiIon = computeIonMasses(raw.api.formula);
  const apiIso = computeIsotopeEnvelope(raw.api.formula, 'M+H', 4);
  const suspects = raw.suspects.map((s) => enrichSuspect(s, raw.api.formula));
  const peaks = raw.peaks.map((pk) => {
    const ion = computeIonMasses(pk.formula);
    const delta = computeFormulaDelta(raw.api.formula, pk.formula);
    return {
      ...pk,
      mhPlus: Number(ion.mhPlus.toFixed(4)),
      deltaDa: Number(delta.deltaDa.toFixed(4)),
      deltaFormula: delta.diffLabel,
      rrt: Number((pk.rt / raw.apiRt).toFixed(2))
    };
  });

  return {
    ...raw,
    api: {
      ...raw.api,
      mhPlus: Number(apiIon.mhPlus.toFixed(4)),
      neutralMass: Number(apiIon.neutral.toFixed(4)),
      mPlus2Rel: apiIso[2].relIntensity
    },
    suspects,
    peaks
  };
}

const RAW_EPISODES = [
  {
    id: 'case-01',
    forensic: { practiceId: 'lcms-peak-shaving' },
    code: 'EP-01',
    difficulty: 'intro',
    apiRt: 5.4,
    diluentInfo: {
      defaultLabel: { ko: 'MeOH / 0.1% FA (시료 용매)', en: 'MeOH / 0.1% FA (Sample Diluent)' },
      altLabel: { ko: 'MeCN / H2O 대조군', en: 'MeCN / H2O Control' }
    },
    title: {
      ko: '희석용매의 함정',
      en: 'The Diluent Trap'
    },
    subtitle: {
      ko: '입문 · ICH Q3A 0.05% 초과 미지 피크 (RRT 1.19, 0.22%)',
      en: 'Intro · Unknown Peak Above ICH Q3A 0.05% (RRT 1.19, 0.22%)'
    },
    briefing: {
      ko: '안정성 배치 출하시험에서 RRT 1.19(6.43 min)에 0.22% 미지 피크가 출현했습니다. 오토샘플러 24시간 대기 후 피크가 0.08% → 0.22%로 자랐습니다. 희석액 대조군과 MS/MS로 정체를 밝히세요.',
      en: 'A release batch showed an unknown 0.22% peak at RRT 1.19 (6.43 min). After 24 h in the autosampler tray, it grew from 0.08% to 0.22%. Compare the diluent branch and MS/MS to identify the culprit.'
    },
    api: {
      name: { ko: '4-(부티릴아미노)벤조산 (API)', en: '4-(Butyrylamino)benzoic acid (API)' },
      formula: 'C11H13NO3',
      structureId: 'c01_api'
    },
    batchLog: {
      ko: [
        '공정 단계: 최종 재결정 건조품 (카복실산 작용기 보유 API)',
        'HPLC 조건: C18 (4.6 × 150 mm, 3.5 µm), 0.1% Formic Acid / MeCN 기울기 용리',
        '시료 조제: 1 mg/mL in MeOH / 0.1% Formic Acid (실온 25 °C 오토샘플러 보관)',
        '특이 사항: 주입 0시간 0.03% → 12시간 0.12% → 24시간 0.22%로 선형 증가. MeCN/물 대조 시료에서는 0.00% 불검출.'
      ],
      en: [
        'Process Step: Final recrystallized dry API (bears a free carboxylic acid group)',
        'HPLC Method: C18 (4.6 × 150 mm, 3.5 µm), 0.1% Formic Acid / MeCN gradient',
        'Sample Prep: 1 mg/mL in MeOH / 0.1% Formic Acid (autosampler at 25 °C)',
        'Observation: Area grew linearly 0.03% (0 h) → 0.12% (12 h) → 0.22% (24 h). Completely absent (0.00%) in MeCN/water diluent control.'
      ]
    },
    peaks: [
      {
        id: 'api',
        role: 'api',
        label: { ko: '주성분 API', en: 'Main API' },
        rt: 5.4,
        areaPct: 99.78,
        uvHeight: 92,
        ticHeight: 90,
        diluentAltUvHeight: 92,
        width: 0.12,
        formula: 'C11H13NO3',
        cidMidpoint: 25,
        ms2Fragments: [
          { formula: 'C11H12NO2', label: '[M+H-H2O]+', annotation: '-18.0106 Da (H2O)', onsetEv: 13, optEv: 28, relWeight: 86 },
          { formula: 'C7H8NO2', label: '[M+H-C4H6O]+', annotation: '4-aminobenzoic acid ion', onsetEv: 16, optEv: 34, relWeight: 95 },
          { formula: 'C7H6NO', label: 'Acylium', annotation: '-H2O secondary', onsetEv: 22, optEv: 40, relWeight: 54 }
        ]
      },
      {
        id: 'unk',
        role: 'unknown',
        label: { ko: '미지 피크 U1', en: 'Unknown U1' },
        rt: 6.43,
        areaPct: 0.22,
        uvHeight: 28,
        ticHeight: 30,
        diluentAltUvHeight: 0,
        width: 0.11,
        formula: 'C12H15NO3',
        cidMidpoint: 24,
        ms2Fragments: [
          { formula: 'C11H12NO2', label: '[M+H-CH3OH]+', annotation: '-32.0262 Da (MeOH loss)', onsetEv: 12, optEv: 27, relWeight: 98 },
          { formula: 'C8H10NO2', label: '[M+H-C4H6O]+', annotation: 'Methyl 4-aminobenzoate', onsetEv: 16, optEv: 34, relWeight: 82 },
          { formula: 'C7H6NO', label: 'm/z 120.0444', annotation: 'Core benzoyl fragment', onsetEv: 24, optEv: 42, relWeight: 48 }
        ]
      }
    ],
    suspects: [
      {
        id: 's1',
        name: { ko: 'N-메틸 아미드 유도체', en: 'N-Methylated Amide Derivative' },
        formula: 'C12H15NO3',
        structureId: 'c01_n_me',
        hint: { ko: '동질량 (+14.0157 Da)이지만 유리 카복실산 유지', en: 'Same +14.0157 Da, but retains free -COOH' }
      },
      {
        id: 's2',
        name: { ko: '메틸 에스터 아티팩트', en: 'Methyl Ester Artifact' },
        formula: 'C12H15NO3',
        structureId: 'c01_me_ester',
        hint: { ko: '-COOH → -COOCH3 (+14.0157 Da), MS2에서 -32.026 Da (MeOH) 탈락', en: '-COOH → -COOCH3 (+14.0157 Da), loses -32.026 Da (MeOH) in MS2' }
      },
      {
        id: 's3',
        name: { ko: '에틸 에스터 유도체', en: 'Ethyl Ester Derivative' },
        formula: 'C13H17NO3',
        structureId: 'c01_et_ester',
        hint: { ko: '에탄올 재결정 잔류에 의한 +28.0313 Da (+C2H4)', en: 'Ethanol esterification (+28.0313 Da, +C2H4)' }
      },
      {
        id: 's4',
        name: { ko: '탈카복실화 분해물', en: 'Decarboxylated Degradant' },
        formula: 'C10H13NO',
        structureId: 'c01_decarb',
        hint: { ko: '-CO2 탈락 (-43.9898 Da)', en: '-CO2 loss (-43.9898 Da)' }
      }
    ],
    pathways: [
      { id: 'p1', ko: '산성 메탄올(MeOH/0.1% FA) 희석액 내 오토샘플러 피셔 에스터화(분석 아티팩트)', en: 'In-vial Fischer esterification in acidic MeOH diluent (analytical artifact)' },
      { id: 'p2', ko: '공정 중 과메틸화 반응 불순물 (합성 부반응)', en: 'Synthetic over-methylation side-reaction in batch' },
      { id: 'p3', ko: '컬럼 고정상 블리딩(Column Bleed) 유래 고스트 피크', en: 'Stationary-phase column bleed ghost peak' }
    ],
    capas: [
      { id: 'c1', ko: '재결정 공정을 3회 추가 반복해 불순물 제거', en: 'Add 3 extra recrystallization cycles to purge impurity' },
      { id: 'c2', ko: '시료 희석용매를 비친핵성 MeCN/물 혼합액으로 변경하고 용액 안정성 재검증', en: 'Switch sample diluent to non-nucleophilic MeCN/H2O and revalidate solution stability' },
      { id: 'c3', ko: '검출 파장을 254 nm에서 280 nm로 변경', en: 'Change UV detection wavelength from 254 nm to 280 nm' }
    ],
    answer: { suspectId: 's2', pathwayId: 'p1', capaId: 'c2' },
    hints: [
      {
        ko: '[1단계 · 관찰 포인트] 크로마토그램 상단의 [희석액 대조: MeCN / H2O 대조군] 칩을 켜서 RRT 1.19 피크가 사라지는지 확인하고, 오토샘플러 24시간 대기 중 피크가 자란 기록을 함께 보세요.',
        en: '[Stage 1 · Observe] Toggle [Diluent Branch: MeCN / H2O Control] on the chromatogram to see if RRT 1.19 disappears, and note its linear growth during 24 h autosampler hold.'
      },
      {
        ko: '[2단계 · Δm/z & MS2 단서] Δm/z = +14.0157 Da(+CH2)로 두 이성질체가 경합하지만, MeCN에서 0.00%로 사라지고 MS2에서 메틸 에스터 특유의 -32.0262 Da(CH3OH) 손실이 보입니다.',
        en: '[Stage 2 · Δm/z & MS2] Both isomers share +14.0157 Da (+CH2), but vanishing in MeCN and losing -32.0262 Da (CH3OH) in MS2 pinpoint an acidic-MeOH methyl ester artifact.'
      }
    ],
    cmcReport: {
      mechanism: {
        ko: '유리 카복실산(-COOH)을 가진 API를 산성 메탄올(MeOH / 0.1% Formic Acid)에 녹여 실온 오토샘플러에 두면, 바이알 안에서 피셔(Fischer) 메틸 에스터화가 천천히 진행됩니다.',
        en: 'Dissolving a carboxylic-acid API in acidic methanol (MeOH / 0.1% formic acid) triggers gradual in-vial Fischer esterification during room-temperature autosampler holds.'
      },
      prevention: {
        ko: '제조 공정을 건드리기 전에 반드시 비친핵성 희석용매(MeCN/물) 대조 시료를 주입해 분석 아티팩트 여부를 먼저 가려내고, 표준 시험법의 희석액을 MeCN/물로 교체해야 합니다.',
        en: 'Always inject a non-nucleophilic diluent control (MeCN/H2O) before investigating manufacturing. Replace MeOH with MeCN/H2O in the analytical method and revalidate solution stability.'
      },
      regulatory: {
        ko: 'ICH Q3A(R2) 보고 기준(0.05%)을 넘는 피크라도 시료 조제 중 생긴 분석 아티팩트임을 입증하면 불필요한 배치 폐기나 불순물 규격 추가를 막을 수 있습니다.',
        en: 'Proving an ICH Q3A(R2) >0.05% peak is a sample-prep artifact prevents unnecessary batch rejection and avoids adding a non-existent impurity to drug substance specifications.'
      }
    },
    explanation: {
      ko: 'Δm/z = +14.0157 Da(+CH2)로 두 이성질체(N-메틸화 vs 메틸 에스터)가 경합하지만, MeCN/물 대조군에서 피크가 0.00%로 사라지고 CID MS2에서 -32.0262 Da(CH3OH) 중성 손실이 관측되므로 산성 MeOH 희석액에서 생성된 메틸 에스터 분석 아티팩트입니다. 공정이 아닌 희석액 교체가 정답입니다.',
      en: 'Both N-methyl amide and methyl ester match Δm/z = +14.0157 Da (+CH2), but switching to MeCN/H2O drops the peak to 0.00% and MS2 shows the signature -32.0262 Da (CH3OH) loss of a methyl ester. Replace the sample diluent with MeCN/H2O.'
    }
  },
  {
    id: 'case-02',
    forensic: { practiceId: 'lcms-shoulder-skim' },
    code: 'EP-02',
    difficulty: 'easy',
    apiRt: 6.1,
    diluentInfo: {
      defaultLabel: { ko: 'MeCN / H2O (표준 희석액)', en: 'MeCN / H2O (Standard Diluent)' },
      altLabel: { ko: 'MeOH 대조군 (변화 없음)', en: 'MeOH Control (Unchanged)' }
    },
    title: {
      ko: 'DMF 용매 속 보이지 않는 손',
      en: 'The Unseen Hand in DMF'
    },
    subtitle: {
      ko: '초급 · 아릴 플루오라이드 가열 배치 미지 피크 (RRT 0.82, 0.18%)',
      en: 'Basic · Unknown Peak After Heated Aryl Fluoride Batch (RRT 0.82, 0.18%)'
    },
    briefing: {
      ko: '아릴 플루오라이드 중간체를 DMF/K2CO3 조건에서 110 °C 가열 반응시킨 배치에서 RRT 0.82(5.00 min)에 0.18% 피크가 출현했습니다. Δm/z와 CID 35 eV 단편을 확인해 원인을 규명하세요.',
      en: 'After heating an aryl fluoride intermediate in DMF/K2CO3 at 110 °C, a 0.18% unknown peak appeared at RRT 0.82 (5.00 min). Inspect Δm/z and the 35 eV CID MS2 fragments to identify it.'
    },
    api: {
      name: { ko: '4-플루오로-3-니트로-N-프로필벤즈아미드 (중간체)', en: '4-Fluoro-3-nitro-N-propylbenzamide (Intermediate)' },
      formula: 'C10H11FN2O3',
      structureId: 'c02_api'
    },
    batchLog: {
      ko: [
        '반응 조건: 110 °C, 14시간, 용매 = 미정제 산업용 DMF (수분 0.18%), 염기 = K2CO3',
        '기질 특징: 오르토-니트로기(-NO2)로 강하게 활성화된 아릴 플루오라이드(SNAr 반응성 매우 높음)',
        'IPC 기록: 60 °C 이하에서는 불검출, 110 °C 장시간 교반 후 0.18% 발생',
        '대조 실험: MeCN/물 및 MeOH 희석액 모두에서 동일 Area% 유지 (분석 아티팩트 아님)'
      ],
      en: [
        'Reaction: 110 °C, 14 h, unpurified technical-grade DMF (0.18% H2O), K2CO3 base',
        'Substrate: Ortho-nitro activated aryl fluoride (highly electrophilic toward SNAr)',
        'IPC Trend: Absent below 60 °C; climbed to 0.18% after prolonged 110 °C hold',
        'Control: Identical area% in MeCN/H2O and MeOH diluents (true process impurity)'
      ]
    },
    peaks: [
      {
        id: 'unk',
        role: 'unknown',
        label: { ko: '미지 피크 U2', en: 'Unknown U2' },
        rt: 5.0,
        areaPct: 0.18,
        uvHeight: 26,
        ticHeight: 34,
        diluentAltUvHeight: 26,
        width: 0.11,
        formula: 'C12H17N3O3',
        cidMidpoint: 27,
        ms2Fragments: [
          { formula: 'C2H8N', label: '[H2NMe2]+', annotation: 'm/z 46.0651 (DMA cation)', onsetEv: 18, optEv: 36, relWeight: 78 },
          { formula: 'C10H11N2O3', label: '[M+H-HNMe2]+', annotation: '-45.0578 Da (HNMe2 loss)', onsetEv: 14, optEv: 34, relWeight: 98 },
          { formula: 'C9H9N2O3', label: '[M+H-C3H7NH2]+', annotation: 'Amide cleavage acylium', onsetEv: 16, optEv: 32, relWeight: 72 }
        ]
      },
      {
        id: 'api',
        role: 'api',
        label: { ko: '주성분 중간체', en: 'Main Intermediate' },
        rt: 6.1,
        areaPct: 99.82,
        uvHeight: 94,
        ticHeight: 90,
        diluentAltUvHeight: 94,
        width: 0.12,
        formula: 'C10H11FN2O3',
        cidMidpoint: 26,
        ms2Fragments: [
          { formula: 'C7H3FNO3', label: '[M+H-C3H7NH2]+', annotation: 'Fluoro-nitrobenzoyl acylium', onsetEv: 14, optEv: 30, relWeight: 96 },
          { formula: 'C7H3FO', label: '[Acylium-NO2]+', annotation: '-NO2 radical/neutral loss', onsetEv: 22, optEv: 38, relWeight: 52 }
        ]
      }
    ],
    suspects: [
      {
        id: 's1',
        name: { ko: '4-하이드록시 가수분해 페놀체', en: '4-Hydroxy Hydrolysis Phenol' },
        formula: 'C10H12N2O4',
        structureId: 'c02_phenol',
        hint: { ko: '-F → -OH (-1.9957 Da)', en: '-F → -OH (-1.9957 Da)' }
      },
      {
        id: 's2',
        name: { ko: 'N-포르밀화 아미드체', en: 'N-Formylated Imide' },
        formula: 'C11H11FN2O4',
        structureId: 'c02_formyl',
        hint: { ko: '+CO (+27.9949 Da), 플루오린 유지', en: '+CO (+27.9949 Da), retains fluorine' }
      },
      {
        id: 's3',
        name: { ko: '4-(디메틸아미노) SNAr 치환체', en: '4-(Dimethylamino) SNAr Adduct' },
        formula: 'C12H17N3O3',
        structureId: 'c02_dma',
        hint: { ko: '-F + N(CH3)2 (+25.0516 Da), CID에서 -45.058 Da(HNMe2) & m/z 46.065', en: '-F + N(CH3)2 (+25.0516 Da), CID shows -45.058 Da (HNMe2) & m/z 46.065' }
      },
      {
        id: 's4',
        name: { ko: '4-(메틸아미노) 치환체', en: '4-(Methylamino) Adduct' },
        formula: 'C11H15N3O3',
        structureId: 'c02_mma',
        hint: { ko: '-F + NHCH3 (+11.0360 Da)', en: '-F + NHCH3 (+11.0360 Da)' }
      }
    ],
    pathways: [
      { id: 'p1', ko: '고온·염기 조건에서 DMF 열분해로 생성된 미량 Dimethylamine(HNMe2)의 친핵성 방향족 치환(SNAr)', en: 'SNAr substitution by trace Dimethylamine (HNMe2) from thermal/base degradation of DMF' },
      { id: 'p2', ko: '용매 중 수분에 의한 아릴 플루오라이드 직접 가수분해', en: 'Direct hydrolysis of aryl fluoride by residual water' },
      { id: 'p3', ko: 'HPLC 컬럼 내 포름산 이동상과의 온컬럼 포르밀화', en: 'On-column formylation with formic acid mobile phase' }
    ],
    capas: [
      { id: 'c1', ko: '반응 온도를 130 °C로 올려 반응 시간을 단축', en: 'Raise temperature to 130 °C to shorten batch duration' },
      { id: 'c2', ko: 'DMF를 아민 분해가 없는 DMSO 또는 NMP/MeCN으로 대체하거나 반응 온도를 75 °C 이하로 하향', en: 'Replace DMF with DMSO/MeCN (no DMA release) or lower reaction temperature below 75 °C' },
      { id: 'c3', ko: '시료 희석액을 MeOH로 교체', en: 'Change analytical diluent to MeOH' }
    ],
    answer: { suspectId: 's3', pathwayId: 'p1', capaId: 'c2' },
    hints: [
      {
        ko: '[1단계 · 관찰 포인트] U2 피크를 선택한 뒤 [CID MS/MS 단편화]로 전환해 35 eV 부근의 저질량 조각(m/z 46.065)과 배치 노트의 가열 용매(110 °C DMF)를 대조해 보세요.',
        en: '[Stage 1 · Observe] Select U2, switch to [CID MS/MS Fragments], slide to ~35 eV to spot the low-mass ion (m/z 46.065), and check the heated solvent (110 °C DMF) in the batch log.'
      },
      {
        ko: '[2단계 · Δm/z & MS2 단서] Δm/z = +25.0516 Da는 정확히 -F(-18.9984)가 빠지고 -N(CH3)2(+44.0500)가 치환된 값이며, MS2에서 -45.0578 Da(HNMe2)가 떨어져 나갑니다.',
        en: '[Stage 2 · Δm/z & MS2] Δm/z = +25.0516 Da equals -F (-18.9984) + N(CH3)2 (+44.0500), backed by the -45.0578 Da (HNMe2) neutral loss in MS2.'
      }
    ],
    cmcReport: {
      mechanism: {
        ko: 'DMF는 고온(100 °C 이상)과 염기·수분 조건에서 서서히 분해해 미량 디메틸아민(HNMe2)을 방출합니다. 오르토-니트로기로 활성화된 아릴 플루오라이드는 이 미량 아민과 빠르게 SNAr 치환 반응을 일으킵니다.',
        en: 'At elevated temperatures (>100 °C) with base and moisture, DMF slowly decomposes to trace dimethylamine (HNMe2), which rapidly displaces activated aryl fluorides via SNAr.'
      },
      prevention: {
        ko: '아민 분해가 없는 DMSO·MeCN·NMP로 용매를 바꾸거나, DMF를 유지해야 한다면 반응 온도를 75 °C 이하로 낮추고 수분과 유리 디메틸아민 입고 규격을 관리해야 합니다.',
        en: 'Switch solvent to non-degrading DMSO or MeCN, or keep DMF reactions below 75 °C with tight incoming moisture and free-dimethylamine limits.'
      },
      regulatory: {
        ko: '용매 분해 유래 불순물은 공급처나 보관 기간에 따라 배치마다 들쭉날쭉할 수 있어 ICH Q11 공정 이해 단계에서 온도·용매 위험요인(CPP)으로 선제 통제해야 합니다.',
        en: 'Solvent-degradant impurities vary sharply by vendor lot age and must be controlled proactively as a Critical Process Parameter (CPP) under ICH Q11.'
      }
    },
    explanation: {
      ko: '정확 질량 차이 Δm/z = +25.0516 Da는 -F(-18.9984) + N(CH3)2(+44.0500)에 정확히 일치하며, CID 35 eV에서 디메틸아민 중성 손실(-45.0578 Da)과 [H2NMe2]+(m/z 46.0651)가 함께 확인됩니다. 고온 DMF에서 나온 미량 HNMe2가 아릴 플루오라이드를 치환한 공정 불순물입니다.',
      en: 'Exact Δm/z = +25.0516 Da matches -F (-18.9984) + N(CH3)2 (+44.0500), confirmed at 35 eV CID by the -45.0578 Da (HNMe2) neutral loss and m/z 46.0651 [H2NMe2]+. Hot basic DMF degrades into trace dimethylamine that substitutes activated aryl fluorides.'
    }
  },
  {
    id: 'case-03',
    code: 'EP-03',
    difficulty: 'medium',
    apiRt: 6.6,
    diluentInfo: {
      defaultLabel: { ko: 'MeCN / H2O (표준 희석액)', en: 'MeCN / H2O (Standard Diluent)' },
      altLabel: { ko: 'MeOH 대조군 (변화 없음)', en: 'MeOH Control (Unchanged)' }
    },
    title: {
      ko: '사라진 3:1 염소 쌍둥이',
      en: 'The Vanished 3:1 Chlorine Twin'
    },
    subtitle: {
      ko: '중급 · Pd/C 촉매 환원 배치 전방 피크 (RRT 0.74, 0.14%)',
      en: 'Intermediate · Early-Eluting Peak After Pd/C Hydrogenation (RRT 0.74, 0.14%)'
    },
    briefing: {
      ko: '염소(Cl) 1개를 가진 API 배치에서 RRT 0.74(4.88 min)에 0.14% 극성 불순물이 검출되었습니다. 주성분과 미지 피크의 MS1 동위원소 엔벨로프(M : M+2)를 직접 클릭해 비교해 보세요.',
      en: 'A chlorinated API batch showed a 0.14% early-eluting impurity at RRT 0.74 (4.88 min). Click both the API and unknown peaks to compare their MS1 isotope envelopes (M vs M+2).'
    },
    api: {
      name: { ko: '4-클로로-N-(2-하이드록시에틸)-3-메틸벤즈아미드 (API)', en: '4-Chloro-N-(2-hydroxyethyl)-3-methylbenzamide (API)' },
      formula: 'C10H12ClNO2',
      structureId: 'c03_api'
    },
    batchLog: {
      ko: [
        '공정 단계: 10% Pd/C (5 mol%), H2 4 bar, 45 °C, 8시간 수소화 환원',
        'API 구조 특징: 방향족 고리 4번 위치에 염소(Cl, 35Cl:37Cl ≈ 3:1) 치환기 보유',
        'IPC 기록: 2시간 시점에 원료 완결되었으나 작업 교대로 6시간 추가 교반(과수소화) 발생',
        '극성 변화: 역상 C18에서 RRT 0.74로 앞당겨 용출(소수성 염소 상실 시 극성 증가)'
      ],
      en: [
        'Process Step: 10% Pd/C (5 mol%), H2 4 bar, 45 °C, 8 h catalytic hydrogenation',
        'API Feature: Aromatic C-Cl substituent (natural 35Cl:37Cl ≈ 3:1 twin at M+2)',
        'IPC Note: Starting material consumed at 2 h, but stirred 6 extra hours during shift handover',
        'Polarity: Earlier RP-C18 elution (RRT 0.74), consistent with losing a lipophilic Cl atom'
      ]
    },
    peaks: [
      {
        id: 'unk',
        role: 'unknown',
        label: { ko: '미지 피크 U3', en: 'Unknown U3' },
        rt: 4.88,
        areaPct: 0.14,
        uvHeight: 24,
        ticHeight: 28,
        diluentAltUvHeight: 24,
        width: 0.1,
        formula: 'C10H13NO2',
        cidMidpoint: 25,
        ms2Fragments: [
          { formula: 'C8H7O', label: 'm/z 119.0491', annotation: 'Des-chloro methylbenzoyl acylium', onsetEv: 13, optEv: 30, relWeight: 98 },
          { formula: 'C7H7', label: 'm/z 91.0542', annotation: 'Tropylium cation (-CO)', onsetEv: 20, optEv: 38, relWeight: 62 },
          { formula: 'C10H12NO', label: '[M+H-H2O]+', annotation: '-18.0106 Da (ethanolamide -H2O)', onsetEv: 12, optEv: 26, relWeight: 68 }
        ]
      },
      {
        id: 'api',
        role: 'api',
        label: { ko: '주성분 API (Cl 보유)', en: 'Main API (1 Cl)' },
        rt: 6.6,
        areaPct: 99.86,
        uvHeight: 95,
        ticHeight: 92,
        diluentAltUvHeight: 95,
        width: 0.12,
        formula: 'C10H12ClNO2',
        cidMidpoint: 26,
        ms2Fragments: [
          { formula: 'C8H6ClO', label: 'm/z 153.0102', annotation: 'Chloro-methylbenzoyl acylium', onsetEv: 14, optEv: 30, relWeight: 96 },
          { formula: 'C10H11ClNO', label: '[M+H-H2O]+', annotation: '-18.0106 Da', onsetEv: 12, optEv: 25, relWeight: 60 },
          { formula: 'C7H6Cl', label: 'm/z 125.0153', annotation: 'Chlorotropylium (-CO)', onsetEv: 22, optEv: 39, relWeight: 54 }
        ]
      }
    ],
    suspects: [
      {
        id: 's1',
        name: { ko: '탈염소화 유연물질 (Des-Cl)', en: 'Protodechlorinated Impurity (Des-Cl)' },
        formula: 'C10H13NO2',
        structureId: 'c03_deschloro',
        hint: { ko: '-Cl + H (-33.9610 Da), M+2 3:1 염소 쌍둥이 완전 소실', en: '-Cl + H (-33.9610 Da), complete loss of 3:1 M+2 Cl twin' }
      },
      {
        id: 's2',
        name: { ko: '탈수산화 에틸아미드', en: 'Dehydroxylated Ethylamide' },
        formula: 'C10H12ClNO',
        structureId: 'c03_dehydroxyl',
        hint: { ko: '-O (-15.9949 Da), Cl 3:1 동위원소 유지', en: '-O (-15.9949 Da), retains 3:1 Cl pattern' }
      },
      {
        id: 's3',
        name: { ko: '탈메틸화 유도체', en: 'Demethylated Impurity' },
        formula: 'C9H10ClNO2',
        structureId: 'c03_demethyl',
        hint: { ko: '-CH2 (-14.0157 Da), Cl 3:1 동위원소 유지', en: '-CH2 (-14.0157 Da), retains 3:1 Cl pattern' }
      },
      {
        id: 's4',
        name: { ko: '아미드 가수분해 클로로산', en: 'Hydrolyzed Chlorobenzoic Acid' },
        formula: 'C8H7ClO2',
        structureId: 'c03_acid',
        hint: { ko: '-C2H5N (-43.0422 Da), Cl 3:1 동위원소 유지', en: '-C2H5N (-43.0422 Da), retains 3:1 Cl pattern' }
      }
    ],
    pathways: [
      { id: 'p1', ko: 'Pd/C 촉매 과수소화(장시간 방치)에 의한 방향족 탈염소화(Protodechlorination)', en: 'Aromatic protodechlorination during prolonged Pd/C hydrogenation' },
      { id: 'p2', ko: '산성 이동상에서의 아미드 결합 가수분해', en: 'Amide hydrolysis in acidic mobile phase' },
      { id: 'p3', ko: '에탄올아민 측쇄의 산화적 탈메틸화', en: 'Oxidative demethylation of side chain' }
    ],
    capas: [
      { id: 'c1', ko: 'Pd/C 촉매량을 2배로 늘려 환원 속도 가속', en: 'Double Pd/C catalyst loading to accelerate reduction' },
      { id: 'c2', ko: '황화 백금 촉매(Pt/C-S)로 교체하고 IPC 종결 시점(2시간) 즉시 여과해 과수소화 차단', en: 'Switch to poisoned Pt/C-S catalyst and filter promptly at 2 h IPC endpoint' },
      { id: 'c3', ko: '오토샘플러 온도를 5 °C로 냉각', en: 'Cool autosampler tray to 5 °C' }
    ],
    answer: { suspectId: 's1', pathwayId: 'p1', capaId: 'c2' },
    hints: [
      {
        ko: '[1단계 · 관찰 포인트] 크로마토그램에서 [주성분 API]와 [미지 피크 U3]를 번갈아 클릭해 MS1의 M+2 높이(약 33% vs 0.9%) 변화를 직접 비교해 보세요.',
        en: '[Stage 1 · Observe] Alternate clicking [Main API] and [Unknown U3] on the chromatogram and compare their MS1 M+2 heights (~33% vs ~0.9%).'
      },
      {
        ko: '[2단계 · Δm/z & MS2 단서] Δm/z = -33.9610 Da(-Cl + H)와 3:1 염소 쌍둥이 소실, 그리고 아실륨 조각의 m/z 153.0102 → 119.0491 이동이 Pd/C 탈염소화를 지목합니다.',
        en: '[Stage 2 · Δm/z & MS2] Δm/z = -33.9610 Da (-Cl + H), loss of the 3:1 Cl twin, and the acylium shift 153.0102 → 119.0491 confirm Pd/C protodechlorination.'
      }
    ],
    cmcReport: {
      mechanism: {
        ko: '팔라듐(Pd/C) 촉매는 수소화 반응이 끝난 뒤에도 반응기에 오래 남아 있으면 방향족 C-Cl 결합까지 산화적 첨가로 끊어 염소를 수소로 바꿔 버립니다(Protodechlorination).',
        en: 'Once target reduction finishes, active Pd/C continues cleaving aromatic C-Cl bonds via oxidative addition, replacing chlorine with hydrogen (protodechlorination).'
      },
      prevention: {
        ko: '탈할로겐화 활성이 크게 낮은 황화 백금 촉매(Pt/C-S)나 Raney Ni로 전환하고, IPC 완결 시점(2시간)에 즉시 촉매를 여과해 과수소화 체류 시간을 차단해야 합니다.',
        en: 'Switch to poisoned sulfided Pt/C (Pt/C-S) and enforce immediate catalyst filtration at the 2 h IPC endpoint to eliminate over-hydrogenation hold time.'
      },
      regulatory: {
        ko: '탈염소화 유연물질은 주성분과 골격이 거의 같아 재결정으로 제거하기 어렵습니다. 공정 중 생성 자체를 0.05% 이하로 막는 전략(Design Space)이 정제보다 훨씬 경제적입니다.',
        en: 'Des-chloro impurities closely mimic API crystal packing and resist recrystallization purge; preventing formation below 0.05% via catalyst/endpoint control is far more reliable.'
      }
    },
    explanation: {
      ko: 'API는 염소 1개 덕분에 M+2 피크가 약 33%(3:1)로 뚜렷하지만, U3에서는 M+2가 약 0.9%로 사라지고 Δm/z = -33.9610 Da(-Cl + H)입니다. MS2 아실륨 이온도 m/z 153.0102에서 119.0491로 정확히 이동해 Pd/C 과수소화 탈염소화가 확정됩니다.',
      en: 'While the API displays a prominent ~33% (3:1) M+2 chlorine twin, U3 drops to ~0.9% M+2 with Δm/z = -33.9610 Da (-Cl + H), and its benzoyl acylium shifts from m/z 153.0102 to 119.0491. Sulfided Pt/C and prompt IPC filtration prevent protodechlorination.'
    }
  },
  {
    id: 'case-04',
    code: 'EP-04',
    difficulty: 'medium',
    apiRt: 7.2,
    diluentInfo: {
      defaultLabel: { ko: 'MeCN / H2O (표준 희석액)', en: 'MeCN / H2O (Standard Diluent)' },
      altLabel: { ko: 'MeOH 대조군 (변화 없음)', en: 'MeOH Control (Unchanged)' }
    },
    title: {
      ko: 'TEA 염기 병 속 스파이',
      en: 'The Spy Inside the TEA Bottle'
    },
    subtitle: {
      ko: '중급 · EDC/HOBt + TEA 아미드 커플링 미지 피크 (RRT 0.91, 0.16%)',
      en: 'Intermediate · Amide Coupling Unknown Peak (RRT 0.91, 0.16%)'
    },
    briefing: {
      ko: '3,4-디메톡시벤조산과 4-플루오로벤질아민의 EDC/HOBt + TEA 아미드 커플링 배치에서 RRT 0.91(6.55 min)에 0.16% 피크가 발견되었습니다. CID MS2의 공통 아실륨 이온과 중성 손실(-73.089 Da)을 추적하세요.',
      en: 'An EDC/HOBt + TEA amide coupling of 3,4-dimethoxybenzoic acid and 4-fluorobenzylamine yielded a 0.16% peak at RRT 0.91 (6.55 min). Trace the shared acylium ion and -73.089 Da neutral loss in CID MS2.'
    },
    api: {
      name: { ko: 'N-(4-플루오로벤질)-3,4-디메톡시벤즈아미드 (API)', en: 'N-(4-Fluorobenzyl)-3,4-dimethoxybenzamide (API)' },
      formula: 'C16H16FNO3',
      structureId: 'c04_api'
    },
    batchLog: {
      ko: [
        '공정 단계: 3,4-Dimethoxybenzoic acid + 4-Fluorobenzylamine, EDC·HCl / HOBt / TEA (2.5 eq) in DCM',
        '원료 기록: 개봉 후 14개월 경과된 소분 Triethylamine(TEA) 시약병 사용 (약간 황변)',
        'MS2 단서: 주성분과 미지 피크 모두 동일한 m/z 165.0546 (3,4-디메톡시벤조일 아실륨) 공유!',
        '질량 손실: 미지 피크 [M+H]+ (238.1438) → 165.0546의 정확한 중성 손실 = 73.0891 Da (C4H11N)'
      ],
      en: [
        'Process Step: 3,4-Dimethoxybenzoic acid + 4-Fluorobenzylamine, EDC·HCl / HOBt / TEA (2.5 eq) in DCM',
        'Reagent Log: Used a 14-month-old opened Triethylamine (TEA) bottle (faint yellow tint)',
        'MS2 Clue: Both API and U4 share the exact m/z 165.0546 (3,4-dimethoxybenzoyl acylium) ion!',
        'Neutral Loss: U4 [M+H]+ (238.1438) → 165.0546 equals an exact 73.0891 Da (C4H11N) loss'
      ]
    },
    peaks: [
      {
        id: 'unk',
        role: 'unknown',
        label: { ko: '미지 피크 U4', en: 'Unknown U4' },
        rt: 6.55,
        areaPct: 0.16,
        uvHeight: 27,
        ticHeight: 32,
        diluentAltUvHeight: 27,
        width: 0.11,
        formula: 'C13H19NO3',
        cidMidpoint: 25,
        ms2Fragments: [
          { formula: 'C9H9O3', label: 'Acylium 165.0546', annotation: '-73.0891 Da (Et2NH loss!)', onsetEv: 13, optEv: 29, relWeight: 100 },
          { formula: 'C8H9O2', label: 'm/z 137.0597', annotation: '[Acylium-CO]+', onsetEv: 22, optEv: 38, relWeight: 56 },
          { formula: 'C4H12N', label: '[Et2NH2]+', annotation: 'm/z 74.0964 (Diethylammonium)', onsetEv: 18, optEv: 35, relWeight: 44 }
        ]
      },
      {
        id: 'api',
        role: 'api',
        label: { ko: '주성분 API', en: 'Main API' },
        rt: 7.2,
        areaPct: 99.84,
        uvHeight: 94,
        ticHeight: 92,
        diluentAltUvHeight: 94,
        width: 0.12,
        formula: 'C16H16FNO3',
        cidMidpoint: 26,
        ms2Fragments: [
          { formula: 'C9H9O3', label: 'Acylium 165.0546', annotation: '3,4-dimethoxybenzoyl', onsetEv: 14, optEv: 29, relWeight: 98 },
          { formula: 'C7H6F', label: 'm/z 109.0448', annotation: '4-fluorobenzyl cation', onsetEv: 16, optEv: 34, relWeight: 78 },
          { formula: 'C8H9O2', label: 'm/z 137.0597', annotation: '[Acylium-CO]+', onsetEv: 23, optEv: 40, relWeight: 48 }
        ]
      }
    ],
    suspects: [
      {
        id: 's1',
        name: { ko: '잔류 HOBt 활성 에스터', en: 'Residual HOBt Active Ester' },
        formula: 'C15H13N3O4',
        structureId: 'c04_hobt',
        hint: { ko: '[M+H]+ 300.0979 (+9.9792 Da)', en: '[M+H]+ 300.0979 (+9.9792 Da)' }
      },
      {
        id: 's2',
        name: { ko: 'O-탈메틸화 API', en: 'O-Demethylated API' },
        formula: 'C15H14FNO3',
        structureId: 'c04_demethyl',
        hint: { ko: '[M+H]+ 276.1030 (-14.0157 Da)', en: '[M+H]+ 276.1030 (-14.0157 Da)' }
      },
      {
        id: 's3',
        name: { ko: 'N-에틸 모노아미드', en: 'N-Ethyl Monoamide' },
        formula: 'C11H15NO3',
        structureId: 'c04_monoethyl',
        hint: { ko: '[M+H]+ 210.1125 (-45.0578 Da EtNH2 손실)', en: '[M+H]+ 210.1125 (-45.0578 Da EtNH2 loss)' }
      },
      {
        id: 's4',
        name: { ko: 'N,N-디에틸-3,4-디메톡시벤즈아미드', en: 'N,N-Diethyl-3,4-dimethoxybenzamide' },
        formula: 'C13H19NO3',
        structureId: 'c04_diethyl',
        hint: { ko: '[M+H]+ 238.1438, CID에서 Acylium 165.0546 + -73.089 Da (Et2NH)', en: '[M+H]+ 238.1438, CID shows Acylium 165.0546 + -73.089 Da (Et2NH)' }
      }
    ],
    pathways: [
      { id: 'p1', ko: '노후 Triethylamine(TEA) 시약 내 미량 2차 아민 불순물(Diethylamine, Et2NH)의 경쟁 아미드 커플링', en: 'Competing amide coupling by trace secondary amine (Diethylamine, Et2NH) in aged TEA' },
      { id: 'p2', ko: 'EDC 과량 투입에 의한 HOBt 에스터 미반응 잔류', en: 'Unreacted HOBt ester from excess EDC' },
      { id: 'p3', ko: 'DCM 용매의 염소 라디칼 분해 부반응', en: 'Chlorine radical side-reaction from DCM' }
    ],
    capas: [
      { id: 'c1', ko: 'HOBt 당량을 3배로 증량', en: 'Triple HOBt stoichiometry' },
      { id: 'c2', ko: 'TEA의 2차 아민(Et2NH) GC 규격 관리(NMT 0.05%) 적용 또는 입체장애 염기 DIPEA/NMM으로 교체', en: 'Enforce GC Et2NH spec (NMT 0.05%) on TEA or switch base to hindered DIPEA/NMM' },
      { id: 'c3', ko: '컬럼 온도를 25 °C에서 45 °C로 상향', en: 'Increase HPLC column temperature to 45 °C' }
    ],
    answer: { suspectId: 's4', pathwayId: 'p1', capaId: 'c2' },
    hints: [
      {
        ko: '[1단계 · 관찰 포인트] API와 U4의 [CID MS/MS 단편화]를 비교해 두 물질이 공통으로 내는 m/z 165.0546 조각을 확인하고, 배치 노트의 오래된 시약(14개월 경과 TEA)에 주목하세요.',
        en: '[Stage 1 · Observe] Compare [CID MS/MS] of API vs U4 to spot the shared m/z 165.0546 acylium ion, and note the 14-month-old opened TEA bottle in the batch log.'
      },
      {
        ko: '[2단계 · Δm/z & MS2 단서] U4([M+H]+ 238.1438)에서 165.0546이 나올 때 사라진 중성 조각 -73.0891 Da는 정확히 C4H11N(Diethylamine, Et2NH)입니다. 아민 파트너가 통째로 바뀐 경쟁 커플링입니다.',
        en: '[Stage 2 · Δm/z & MS2] The exact -73.0891 Da neutral loss (238.1438 → 165.0546) matches C4H11N (Diethylamine, Et2NH)—competing amide coupling from trace secondary amine in TEA.'
      }
    ],
    cmcReport: {
      mechanism: {
        ko: '3차 아민 염기인 Triethylamine(TEA)은 제조·장기 보관 과정에서 미량 2차 아민(Diethylamine, Et2NH)을 품기 쉽습니다. 입체 장애가 작고 친핵성이 강한 Et2NH는 EDC/HOBt 활성 에스터와 목표 아민보다 빠르게 결합합니다.',
        en: 'Commercial or aged Triethylamine (TEA) frequently contains trace Diethylamine (Et2NH). Being less hindered and strongly nucleophilic, Et2NH outcompetes the intended amine for the EDC/HOBt active ester.'
      },
      prevention: {
        ko: '커플링 염기를 입체 장애가 큰 DIPEA(Hünig 염기)나 NMM으로 바꾸거나, TEA를 계속 써야 한다면 GC 시험으로 2차 아민 잔류량을 0.05% 이하로 입고 관리합니다.',
        en: 'Replace TEA with sterically hindered DIPEA or NMM, or enforce an incoming GC specification capping Et2NH at NMT 0.05%.'
      },
      regulatory: {
        ko: '아민 커플링 공정에서 염기 시약의 미량 1·2차 아민 불순물은 나이트로사민(NDSRI) 위험 평가와 함께 ICH M7·Q11 원료 관리 항목으로 반드시 검토됩니다.',
        en: 'Trace primary/secondary amine impurities in coupling bases are scrutinized under ICH Q11 raw-material control and nitrosamine risk assessments.'
      }
    },
    explanation: {
      ko: 'U4([M+H]+ = 238.1438)는 목표 아민 조각(m/z 109.0448) 대신 API와 같은 3,4-디메톡시벤조일 아실륨(m/z 165.0546)을 만들며 -73.0891 Da(Diethylamine)를 잃습니다. 노후 TEA에 섞인 Et2NH가 경쟁 커플링한 사건이므로 GC 규격 관리나 DIPEA/NMM 교체가 정답입니다.',
      en: 'U4 ([M+H]+ = 238.1438) lacks the fluorobenzyl fragment (109.0448) yet yields the identical 3,4-dimethoxybenzoyl acylium (165.0546) via an exact -73.0891 Da (Et2NH) neutral loss. Switch to DIPEA/NMM or enforce a GC Et2NH limit.'
    }
  },
  {
    id: 'case-05',
    code: 'EP-05',
    difficulty: 'hard',
    apiRt: 7.6,
    diluentInfo: {
      defaultLabel: { ko: 'UV 254 nm 기본 (질량수지 결손!)', en: 'UV 254 nm Default (Mass Balance Gap!)' },
      altLabel: { ko: 'MeCN 대조군 (UV 동일)', en: 'MeCN Control (Same UV)' }
    },
    title: {
      ko: '증발한 질량수지 (SMB vs RMB)',
      en: 'The Vanishing Mass Balance'
    },
    subtitle: {
      ko: '고급 · H2O2 강제분해 UV 96.2% 결손 — TIC 검출기 전환 필수!',
      en: 'Advanced · H2O2 Forced Degradation 96.2% UV Mass Balance Gap — Switch to TIC!'
    },
    briefing: {
      ko: '산화(3% H2O2) 강제분해 시료에서 API 함량은 4.2% 감소했는데 UV 254 nm 크로마토그램의 분해물 합은 0.4%뿐입니다(질량수지 96.2% 결손!). 상단 검출기 칩을 [TIC (MS/CAD)]로 전환해 숨은 피크를 찾으세요.',
      en: 'In an H2O2 oxidative stress sample, API assay fell by 4.2%, yet UV 254 nm degradants total only 0.4% (96.2% mass balance gap!). Toggle the detector chip to [TIC (MS/CAD)] to uncover the hidden peak.'
    },
    api: {
      name: { ko: '3-(퓨란-2-일)-N-이소부틸아크릴아미드 (API)', en: '3-(Furan-2-yl)-N-isobutylacrylamide (API)' },
      formula: 'C11H15NO2',
      structureId: 'c05_api'
    },
    batchLog: {
      ko: [
        '강제분해 조건: 3% H2O2 수용액, 40 °C, 24시간 산화 스트레스',
        '질량수지(SMB) 경보: API 함량 95.8% (-4.2%) vs UV 254 nm 검출 분해물 합계 0.4% → 3.8% 증발!',
        '발색단 분석: API는 퓨란-알켄-카보닐 확장 공액계(λmax 274 nm)로 UV 254 nm 흡광도가 매우 강함',
        '핵심 단서: 공액 이중결합이 산화·포화되면 UV 254 nm 몰흡광계수(ε)가 95% 이상 급감 → TIC/CAD 검출 필요'
      ],
      en: [
        'Stress Condition: 3% aqueous H2O2, 40 °C, 24 h oxidative forced degradation',
        'Mass Balance Alert: API assay 95.8% (-4.2%) vs UV 254 nm degradants sum 0.4% → 3.8% missing!',
        'Chromophore: API relies on extended furan-alkene-carbonyl conjugation (λmax 274 nm)',
        'Key Clue: Epoxidizing the conjugated alkene destroys UV 254 nm absorbance (>95% drop); switch to TIC/CAD'
      ]
    },
    peaks: [
      {
        id: 'unk',
        role: 'unknown',
        label: { ko: '무발색 피크 U5 (TIC 포착)', en: 'UV-Silent Peak U5 (TIC)' },
        rt: 3.19,
        areaPct: 3.8,
        uvHeight: 1.8,
        ticHeight: 54,
        diluentAltUvHeight: 1.8,
        width: 0.13,
        formula: 'C11H15NO3',
        cidMidpoint: 22,
        ms2Fragments: [
          { formula: 'C11H14NO2', label: '[M+H-H2O]+', annotation: '-18.0106 Da (Epoxide opening)', onsetEv: 12, optEv: 24, relWeight: 82 },
          { formula: 'C7H5O3', label: 'm/z 137.0233', annotation: '-73.0891 Da (i-BuNH2 loss)', onsetEv: 14, optEv: 29, relWeight: 98 },
          { formula: 'C6H5O2', label: 'm/z 109.0284', annotation: '[137 - CO]+ (oxirane CO loss)', onsetEv: 21, optEv: 36, relWeight: 70 }
        ]
      },
      {
        id: 'minor',
        role: 'minor',
        label: { ko: '미량 UV 피크 D1', en: 'Minor UV Peak D1' },
        rt: 5.1,
        areaPct: 0.4,
        uvHeight: 7,
        ticHeight: 8,
        diluentAltUvHeight: 7,
        width: 0.1,
        formula: 'C7H6O3',
        cidMidpoint: 24,
        ms2Fragments: [
          { formula: 'C7H5O2', label: '[M+H-H2O]+', annotation: '-18.0106 Da', onsetEv: 14, optEv: 28, relWeight: 90 }
        ]
      },
      {
        id: 'api',
        role: 'api',
        label: { ko: '주성분 API', en: 'Main API' },
        rt: 7.6,
        areaPct: 95.8,
        uvHeight: 92,
        ticHeight: 90,
        diluentAltUvHeight: 92,
        width: 0.12,
        formula: 'C11H15NO2',
        cidMidpoint: 26,
        ms2Fragments: [
          { formula: 'C7H5O2', label: 'm/z 121.0284', annotation: '3-(furan-2-yl)acryloyl acylium', onsetEv: 14, optEv: 30, relWeight: 100 },
          { formula: 'C6H5O', label: 'm/z 93.0335', annotation: '[Acylium-CO]+', onsetEv: 22, optEv: 38, relWeight: 58 }
        ]
      }
    ],
    suspects: [
      {
        id: 's1',
        name: { ko: '아미드 가수분해 아크릴산', en: 'Hydrolyzed Furanacrylic Acid' },
        formula: 'C7H6O3',
        structureId: 'c05_acid',
        hint: { ko: '-55.0786 Da, 공액 유지되어 UV 254 nm에서 잘 보임 (0.4% D1)', en: '-55.0786 Da, keeps conjugation & stays UV-active (minor D1)' }
      },
      {
        id: 's2',
        name: { ko: '알켄 에폭시드 산화물 (공액 절단)', en: 'Alkene Epoxide Oxide (Broken Conjugation)' },
        formula: 'C11H15NO3',
        structureId: 'c05_epoxide',
        hint: { ko: '+O (+15.9949 Da), 공액 소실로 UV 254 nm 무발색 → TIC/CAD RRT 0.42 거대 피크', en: '+O (+15.9949 Da), UV-silent due to lost conjugation → huge TIC/CAD peak at RRT 0.42' }
      },
      {
        id: 's3',
        name: { ko: '알켄 수화 하이드록시체', en: 'Alkene Hydration Alcohol' },
        formula: 'C11H17NO3',
        structureId: 'c05_hydrate',
        hint: { ko: '+H2O (+18.0106 Da)', en: '+H2O (+18.0106 Da)' }
      },
      {
        id: 's4',
        name: { ko: '이산화(+2O) 고리 산화물', en: 'Dioxygenated (+2O) Degradant' },
        formula: 'C11H15NO4',
        structureId: 'c05_dioxy',
        hint: { ko: '+2O (+31.9898 Da)', en: '+2O (+31.9898 Da)' }
      }
    ],
    pathways: [
      { id: 'p1', ko: 'H2O2 산화에 의한 공액 알켄 에폭시드화(+O)로 발색단 소실 → 단일 UV 254 nm 검출 사각지대 발생', en: 'H2O2 epoxidation (+O) breaks π-conjugation, creating a UV 254 nm blind spot (SMB deficit)' },
      { id: 'p2', ko: '비휘발성 분해물이 컬럼 프릿에 영구 흡착되어 용출 불가', en: 'Permanent irreversible adsorption onto column frit' },
      { id: 'p3', ko: '시료 바이알 증발로 인한 농도 오차', en: 'Vial evaporation concentration error' }
    ],
    capas: [
      { id: 'c1', ko: 'UV 254 nm 기준선 적분 임계값만 낮춰 0.4%를 과대 적분', en: 'Lower UV 254 nm integration threshold to inflate minor peaks' },
      { id: 'c2', ko: '저파장(205~210 nm) 보조 채널 또는 CAD/ELSD·LC-MS 직렬 검출법 도입 및 RRF 보정으로 질량수지 규명', en: 'Add low-UV (205–210 nm) or universal CAD/MS detection and determine RRF to close mass balance' },
      { id: 'c3', ko: '산화 강제분해 시험 항목을 규격에서 생략', en: 'Omit oxidative stress testing from protocol' }
    ],
    answer: { suspectId: 's2', pathwayId: 'p1', capaId: 'c2' },
    hints: [
      {
        ko: '[1단계 · 관찰 포인트] UV 254 nm 크로마토그램에서는 3.8%가 보이지 않습니다. 크로마토그램 상단의 [TIC (MS/CAD)] 검출기 버튼을 눌러 RRT 0.42 위치에 숨어 있던 거대 피크를 드러내 보세요.',
        en: '[Stage 1 · Observe] The missing 3.8% is invisible at UV 254 nm. Click the [TIC (MS/CAD)] detector chip above the chromatogram to uncover the huge RRT 0.42 peak.'
      },
      {
        ko: '[2단계 · Δm/z & MS2 단서] TIC에서 잡힌 U5의 Δm/z는 정확히 +15.9949 Da(+O)입니다. 퓨란-알켄 공액 이중결합이 에폭시드로 산화돼 UV 254 nm 발색단이 끊긴 결과입니다.',
        en: '[Stage 2 · Δm/z & MS2] U5 in TIC has Δm/z = +15.9949 Da (+O)—epoxidation of the conjugated alkene destroyed its UV 254 nm chromophore.'
      }
    ],
    cmcReport: {
      mechanism: {
        ko: '과산화수소(H2O2) 산화 스트레스로 공액 알켄 이중결합에 산소 1개가 붙어 에폭시드(+O)가 되면, 분자 내 π-공액 사슬이 끊어지면서 UV 254 nm 몰흡광계수(ε)가 95% 이상 급감합니다.',
        en: 'Oxidative epoxidation (+O) across the conjugated alkene interrupts the π-electron chromophore, collapsing UV 254 nm molar absorptivity by >95%.'
      },
      prevention: {
        ko: '단일 UV 파장만으로 안정성 지시 시험법(Stability-Indicating Method)을 검증하면 무발색 분해물을 놓칩니다. 205~210 nm 저파장 채널이나 보편 검출기(CAD/ELSD/MS)와 RRF 보정을 병행해 질량수지를 닫아야 합니다.',
        en: 'Never rely solely on a single UV wavelength for stability-indicating methods; pair low-UV (205–210 nm) or universal CAD/MS detection with RRF correction to close mass balance.'
      },
      regulatory: {
        ko: 'ICH Q2(R2) 분석법 밸리데이션 심사에서 강제분해 질량수지(SMB/RMB)가 95~105%를 벗어나면 발색단 소실 또는 휘발성 분해물 여부를 반드시 과학적으로 소명해야 합니다.',
        en: 'Under ICH Q2(R2), forced-degradation mass balance outside 95–105% requires documented scientific justification covering chromophore loss or volatile degradants.'
      }
    },
    explanation: {
      ko: 'UV 254 nm에서는 0.4%만 보이지만 TIC/CAD로 전환하면 RRT 0.42(3.19 min)에 3.8% 거대 피크(U5)가 나타나 질량수지(95.8 + 0.4 + 3.8 = 100%)가 맞물립니다. Δm/z = +15.9949 Da(+O)로 공액 발색단이 끊긴 에폭시드 산화물이므로 보편 검출기(CAD/MS)나 저파장 보완이 필수입니다.',
      en: 'Switching from UV 254 nm to TIC/CAD reveals the missing 3.8% peak at RRT 0.42 (3.19 min), closing mass balance cleanly (95.8 + 0.4 + 3.8 = 100%). Exact Δm/z = +15.9949 Da (+O) confirms conjugation-breaking epoxidation; universal CAD/MS or low-UV detection is required.'
    }
  },
  {
    id: 'case-06',
    code: 'EP-06',
    difficulty: 'master',
    apiRt: 7.4,
    diluentInfo: {
      defaultLabel: { ko: 'MeCN / H2O (표준 희석액)', en: 'MeCN / H2O (Standard Diluent)' },
      altLabel: { ko: 'MeOH 대조군 (변화 없음)', en: 'MeOH Control (Unchanged)' }
    },
    title: {
      ko: '2단계 전부터 따라온 그림자',
      en: 'The Two-Step Carry-Over Shadow'
    },
    subtitle: {
      ko: '마스터 · Δm/z = 0.0000 Da 동질량 이성질체 진검승부 (RRT 1.16, 0.19%)',
      en: 'Master · Exact Isobar Δm/z = 0.0000 Da MS2 Showdown (RRT 1.16, 0.19%)'
    },
    briefing: {
      ko: '최종 API와 정확 질량이 소수 넷째 자리까지 100% 동일한(Δm/z = 0.0000 Da) RRT 1.16(8.58 min) 후방 피크(0.19%)가 출현했습니다. MS1만으로는 구분 불가! API와 U6의 MS2 단편 비율과 2단계 전 출발물질 CoA를 대조해 진범을 찾으세요.',
      en: 'A late-eluting 0.19% peak at RRT 1.16 (8.58 min) has the exact same monoisotopic mass as the API to 4 decimal places (Δm/z = 0.0000 Da)! Compare MS2 fragmentation ratios of API vs U6 and inspect the Step N-2 starting material CoA.'
    },
    api: {
      name: { ko: 'N-(4-메톡시벤질)-4-메틸벤즈아미드 (para API)', en: 'N-(4-Methoxybenzyl)-4-methylbenzamide (para API)' },
      formula: 'C16H17NO2',
      structureId: 'c06_api'
    },
    batchLog: {
      ko: [
        '공정 경로: Step N-2 (4-Methoxybenzylamine 도입) → Step N-1 (정제) → Step N (4-Methylbenzoyl chloride 아실화)',
        'Step N-2 출발물질 CoA: 신규 공급처 Lot #M2409 — 주성분 99.6%, 3-Methoxybenzylamine (meta 이성질체) 0.25% (규격 NMT 0.50%)',
        '물성 단서: meta-메톡시벤질 이성질체는 para 대비 쌍극자 극성이 낮아(높은 logD) C18에서 RRT 1.16으로 후방 용출',
        'MS2 메커니즘: para-OMe는 벤질 양이온(m/z 121.0648)을 공명 안정화해 베이스 피크가 되지만, meta-OMe는 공명 불가로 4-메틸벤조일 아실륨(m/z 119.0491)이 지배적!'
      ],
      en: [
        'Synthetic Route: Step N-2 (4-Methoxybenzylamine) → Step N-1 (Workup) → Step N (4-Methylbenzoyl chloride acylation)',
        'Step N-2 CoA (New Vendor Lot #M2409): Assay 99.6%, 3-Methoxybenzylamine (meta isomer) 0.25% (Spec: NMT 0.50%)',
        'Retention: meta-Methoxybenzyl isomer has lower dipole polarity (higher logD), eluting later at RRT 1.16',
        'MS2 Mechanism: para-OMe resonance-stabilizes m/z 121.0648 (base peak); meta-OMe cannot, shifting base peak to 4-methylbenzoyl acylium m/z 119.0491!'
      ]
    },
    peaks: [
      {
        id: 'api',
        role: 'api',
        label: { ko: '주성분 para-API', en: 'Main para-API' },
        rt: 7.4,
        areaPct: 99.81,
        uvHeight: 94,
        ticHeight: 92,
        diluentAltUvHeight: 94,
        width: 0.12,
        formula: 'C16H17NO2',
        cidMidpoint: 24,
        ms2Fragments: [
          { formula: 'C8H9O', label: 'm/z 121.0648 (para-Resonance!)', annotation: '4-methoxybenzyl cation (dominant)', onsetEv: 12, optEv: 28, relWeight: 100 },
          { formula: 'C8H7O', label: 'm/z 119.0491', annotation: '4-methylbenzoyl acylium (minor)', onsetEv: 15, optEv: 32, relWeight: 28 },
          { formula: 'C7H7', label: 'm/z 91.0542', annotation: 'Tropylium', onsetEv: 22, optEv: 40, relWeight: 24 }
        ]
      },
      {
        id: 'unk',
        role: 'unknown',
        label: { ko: '동질량 피크 U6', en: 'Isobar Peak U6' },
        rt: 8.58,
        areaPct: 0.19,
        uvHeight: 28,
        ticHeight: 29,
        diluentAltUvHeight: 28,
        width: 0.11,
        formula: 'C16H17NO2',
        cidMidpoint: 26,
        ms2Fragments: [
          { formula: 'C8H7O', label: 'm/z 119.0491 (Acylium Base!)', annotation: '4-methylbenzoyl acylium (dominant)', onsetEv: 13, optEv: 30, relWeight: 100 },
          { formula: 'C7H7', label: 'm/z 91.0542', annotation: '[119 - CO]+ tropylium', onsetEv: 20, optEv: 38, relWeight: 56 },
          { formula: 'C8H9O', label: 'm/z 121.0648 (Weak meta)', annotation: 'No para-resonance stabilization', onsetEv: 15, optEv: 32, relWeight: 18 },
          { formula: 'C8H12NO', label: 'm/z 138.0913', annotation: 'Protonated 3-methoxybenzylamine', onsetEv: 16, optEv: 33, relWeight: 32 }
        ]
      }
    ],
    suspects: [
      {
        id: 's1',
        name: { ko: 'N-메틸 벤즈아미드 이성질체', en: 'N-Methyl Benzamide Regioisomer' },
        formula: 'C16H17NO2',
        structureId: 'c06_nme',
        hint: { ko: '동질량(0.0000 Da)이나 벤조일 아실륨이 105.0335(비치환)여야 함', en: 'Exact isobar (0.0000 Da), but acylium would be 105.0335 (unsubstituted)' }
      },
      {
        id: 's2',
        name: { ko: '벤질 알코올 과산화체 (+O)', en: 'Benzylic Alcohol (+O)' },
        formula: 'C16H17NO3',
        structureId: 'c06_benzyl_oh',
        hint: { ko: '+15.9949 Da (+O), 질량 불일치', en: '+15.9949 Da (+O), mass mismatch' }
      },
      {
        id: 's3',
        name: { ko: 'meta-메톡시벤질 Carry-over 이성질체', en: 'meta-Methoxybenzyl Carry-Over Isomer' },
        formula: 'C16H17NO2',
        structureId: 'c06_meta',
        hint: { ko: 'Δm/z = 0.0000 Da, RRT 1.16, MS2 m/z 119.0491 지배 + 121.0648 급감', en: 'Δm/z = 0.0000 Da, RRT 1.16, MS2 switches to m/z 119.0491 base + weak 121.0648' }
      },
      {
        id: 's4',
        name: { ko: 'O-탈메틸화 페놀체', en: 'O-Demethylated Phenol' },
        formula: 'C15H15NO2',
        structureId: 'c06_phenol',
        hint: { ko: '-14.0157 Da (-CH2), 질량 불일치', en: '-14.0157 Da (-CH2), mass mismatch' }
      }
    ],
    pathways: [
      { id: 'p1', ko: 'Step N-2 신규 공급처 출발물질 CoA에 혼입된 meta-위치이성질체(0.25%)의 2단계 Carry-over', en: 'Two-step carry-over of 0.25% meta-positional isomer from new Step N-2 starting material lot' },
      { id: 'p2', ko: '최종 아실화 단계의 과반응으로 발생한 N-메틸 전위 이성질체', en: 'Over-reaction N-methyl rearrangement during final acylation' },
      { id: 'p3', ko: '건조 공정 중 라디칼 벤질 산화 분해', en: 'Radical benzylic oxidation during drying' }
    ],
    capas: [
      { id: 'c1', ko: '최종 단계 반응 온도를 0 °C로 낮춰 과반응 억제', en: 'Cool final acylation to 0 °C to curb over-reaction' },
      { id: 'c2', ko: 'Step N-2 출발물질 CoA의 meta-이성질체 입고 규격을 NMT 0.10%로 강화하고 신규 공급처 변경관리(ICH Q11) 수행', en: 'Tighten Step N-2 starting material meta-isomer spec to NMT 0.10% under ICH Q11 vendor control' },
      { id: 'c3', ko: '질량분석기 분해능을 낮춰 두 피크를 하나로 합산 적분', en: 'Reduce resolution to co-elute both peaks' }
    ],
    answer: { suspectId: 's3', pathwayId: 'p1', capaId: 'c2' },
    hints: [
      {
        ko: '[1단계 · 관찰 포인트] MS1 질량이 소수 넷째 자리까지 같으므로 [CID MS/MS 단편화]로 넘어가 API와 U6를 번갈아 클릭하세요. 121.0648과 119.0491의 크기 역전이 핵심입니다.',
        en: '[Stage 1 · Observe] MS1 masses are identical to 4 decimals—switch to [CID MS/MS] and compare API vs U6 to see the base peak flip between m/z 121.0648 and 119.0491.'
      },
      {
        ko: '[2단계 · Δm/z & MS2 단서] N-메틸 이성질체라면 아실륨이 105.0335여야 하지만 U6는 4-메틸벤조일 아실륨(119.0491)을 유지합니다. Step N-2 CoA의 0.25% meta-이성질체 Carry-over를 확인하세요.',
        en: '[Stage 2 · Δm/z & MS2] The N-methyl isobar would give acylium m/z 105.0335, whereas U6 keeps 119.0491 while 121.0648 collapses—matching the 0.25% meta-isomer in Step N-2 CoA.'
      }
    ],
    cmcReport: {
      mechanism: {
        ko: 'para-메톡시벤질은 산소 비공유전자쌍이 벤질 양이온(m/z 121.0648)을 직접 공명 안정화하지만, meta-이성질체는 공명이 막혀 절단 경로가 4-메틸벤조일 아실륨(119.0491) 쪽으로 쏠립니다.',
        en: 'para-Methoxybenzyl directly resonance-stabilizes the m/z 121.0648 benzylic cation, whereas the meta-isomer cannot—diverting cleavage to the 4-methylbenzoyl acylium (119.0491).'
      },
      prevention: {
        ko: '위치이성질체 Carry-over는 하류 공정에서 제거 효율(Purge Factor)이 매우 낮습니다. Step N-2 출발물질 신규 공급처 CoA의 meta-이성질체 입고 규격을 NMT 0.10%로 강화해야 합니다.',
        en: 'Positional-isomer carry-over typically has poor downstream purge. Tighten the Step N-2 starting material meta-isomer limit to NMT 0.10% and audit the vendor change.'
      },
      regulatory: {
        ko: 'ICH Q11 출발물질(RSM) 공급처 변경 시 규격 내 미세 이성질체라도 최종 API의 ICH Q3A 동정 한계(0.10%)를 넘길 수 있으므로 단계별 운명·제거(Fate & Purge) 평가가 필수입니다.',
        en: 'Under ICH Q11, vendor changes for Regulatory Starting Materials require formal impurity fate-and-purge assessment so upstream isomers cannot breach final API ICH Q3A limits.'
      }
    },
    explanation: {
      ko: 'Δm/z = 0.0000 Da인 두 동질량 후보 중 N-메틸 이성질체는 비치환 아실륨(105.0335)을 내야 하지만, U6는 4-메틸벤조일 아실륨(119.0491)이 베이스 피크이고 121.0648이 18%로 급감합니다. Step N-2 출발물질 CoA의 0.25% meta-이성질체가 2단계를 통과한 Carry-over이므로 입고 규격 강화가 정답입니다.',
      en: 'Between the two Δm/z = 0.0000 Da isobars, the N-methyl isomer would give m/z 105.0335, whereas U6 retains the 4-methylbenzoyl acylium (119.0491 base peak) with weak 121.0648 (no para-resonance). Coupled with Step N-2 CoA (0.25% meta-isomer), tightening upstream vendor control (ICH Q11) is the CAPA.'
    }
  }
];
const EPISODES = RAW_EPISODES.map(enrichCase);

// --- Deterministic Procedural Mystery Generator (#SEED-...) ---
function fnv1a32(str) {
  let h = 0x811c9dc5;
  for (let i = 0; i < str.length; i++) {
    h ^= str.charCodeAt(i);
    h = Math.imul(h, 0x01000193);
  }
  return h >>> 0;
}

function mulberry32(seed) {
  let a = seed >>> 0;
  return function next() {
    a |= 0;
    a = (a + 0x6d2b79f5) | 0;
    let t = Math.imul(a ^ (a >>> 15), 1 | a);
    t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}

const SEED_SCAFFOLDS = [
  {
    id: 'br_benzamide',
    name: { ko: '4-브로모-N-프로필벤즈아미드', en: '4-Bromo-N-propylbenzamide' },
    formula: 'C10H12BrNO',
    leftLabel: 'Br',
    leftElem: 'Br',
    rightKind: 'amide',
    rightTail: 'Pr',
    coreAcylFormula: 'C7H4BrO',
    desHalAcylFormula: 'C7H5O',
    allowedMods: ['debromination', 'formylation', 'acetylation', 'oxidation', 'dimer']
  },
  {
    id: 'cl_benzamide',
    name: { ko: '4-클로로-N-부틸벤즈아미드', en: '4-Chloro-N-butylbenzamide' },
    formula: 'C11H14ClNO',
    leftLabel: 'Cl',
    leftElem: 'Cl',
    rightKind: 'amide',
    rightTail: 'Bu',
    coreAcylFormula: 'C7H4ClO',
    desHalAcylFormula: 'C7H5O',
    allowedMods: ['dechlorination', 'formylation', 'acetylation', 'oxidation', 'dimer']
  },
  {
    id: 'meo_benzamide',
    name: { ko: '4-메톡시-N-이소프로필벤즈아미드', en: '4-Methoxy-N-isopropylbenzamide' },
    formula: 'C11H15NO2',
    leftLabel: 'OMe',
    leftElem: 'O',
    rightKind: 'amide',
    rightTail: 'i-Pr',
    coreAcylFormula: 'C8H7O2',
    desHalAcylFormula: 'C8H7O2',
    allowedMods: ['formylation', 'acetylation', 'oxidation', 'dimer']
  },
  {
    id: 'br_aniline_amide',
    name: { ko: 'N-(4-브로모페닐)프로피온아미드', en: 'N-(4-Bromophenyl)propionamide' },
    formula: 'C9H10BrNO',
    leftLabel: 'Br',
    leftElem: 'Br',
    rightKind: 'amide',
    rightTail: 'Et',
    coreAcylFormula: 'C6H7BrN',
    desHalAcylFormula: 'C6H8N',
    allowedMods: ['debromination', 'formylation', 'acetylation', 'oxidation', 'dimer']
  }
];

const SEED_MODS = {
  formylation: {
    id: 'formylation',
    add: { C: 1, O: 1 },
    sub: {},
    rrtShift: 1.12,
    nameKo: 'N-포르밀화 불순물 (+CO)',
    nameEn: 'N-Formylated Impurity (+CO)',
    structRight: 'amide2',
    structTail: 'CHO',
    hlSide: 'right',
    pathwayKo: '포름산 잔류물 또는 DMF 고온 분해물과의 N-포르밀화 (+27.9949 Da)',
    pathwayEn: 'N-Formylation (+27.9949 Da) via residual formic acid or hot DMF',
    capaKo: '포름산 잔류 세척 강화 및 용매 DMF를 비포르밀화 용매(MeCN/EtOAc)로 교체',
    capaEn: 'Purge residual formic acid and replace DMF with non-formylating solvent (MeCN/EtOAc)',
    logKo: '배치 노트: 조생성물 세척 단계에 포름산/DMF 잔류 이력 있음',
    logEn: 'Batch Note: Residual formic acid / DMF noted during crude wash'
  },
  acetylation: {
    id: 'acetylation',
    add: { C: 2, H: 2, O: 1 },
    sub: {},
    rrtShift: 1.18,
    nameKo: 'N-아세틸화 불순물 (+C2H2O)',
    nameEn: 'N-Acetylated Impurity (+C2H2O)',
    structRight: 'amide2',
    structTail: 'Ac',
    hlSide: 'right',
    pathwayKo: '아세트산/초산에틸(EtOAc) 아실 전이 또는 Ac2O 잔류에 의한 아세틸화 (+42.0106 Da)',
    pathwayEn: 'Acetylation (+42.0106 Da) from EtOAc transacylation or trace Ac2O',
    capaKo: '재결정 용매를 EtOAc에서 MTBE/헵탄으로 변경하고 산 촉매 잔류 제어',
    capaEn: 'Replace EtOAc recrystallization solvent with MTBE/heptane and control acid trace',
    logKo: '배치 노트: 65 °C EtOAc 슬러리 건조 과정에서 0.15% 미지 피크 상승',
    logEn: 'Batch Note: Unknown rose to 0.15% during 65 °C EtOAc slurry drying'
  },
  debromination: {
    id: 'debromination',
    add: { H: 1 },
    sub: { Br: 1 },
    rrtShift: 0.72,
    nameKo: '탈브롬화 불순물 (-Br + H)',
    nameEn: 'Protodebrominated Impurity (-Br + H)',
    structLeft: 'H',
    structLeftElem: 'C',
    hlSide: 'left',
    pathwayKo: 'Pd 촉매 수소화 중 과환원으로 인한 탈브롬화 (-77.9105 Da, 1:1 Br 이중선 소실)',
    pathwayEn: 'Protodebromination (-77.9105 Da, 1:1 Br doublet vanished) during Pd hydrogenation',
    capaKo: '저활성 황화 촉매(Pt/C-S) 적용 및 H2 압력·반응시간 IPC 엄격 관리',
    capaEn: 'Switch to poisoned Pt/C-S catalyst and tighten H2 pressure/time IPC',
    logKo: '배치 노트: 브로모 기질(1:1 M/M+2 쌍둥이)을 Pd/C 조건에서 환원 처리함',
    logEn: 'Batch Note: Brominated substrate (1:1 M/M+2 doublet) underwent Pd/C reduction'
  },
  dechlorination: {
    id: 'dechlorination',
    add: { H: 1 },
    sub: { Cl: 1 },
    rrtShift: 0.75,
    nameKo: '탈염소화 불순물 (-Cl + H)',
    nameEn: 'Protodechlorinated Impurity (-Cl + H)',
    structLeft: 'H',
    structLeftElem: 'C',
    hlSide: 'left',
    pathwayKo: '촉매 환원 과교반에 의한 방향족 탈염소화 (-33.9610 Da, 3:1 Cl M+2 소실)',
    pathwayEn: 'Protodechlorination (-33.9610 Da, 3:1 Cl M+2 lost) from over-hydrogenation',
    capaKo: '촉매 피독(Pt/C-S) 전환 및 반응 종결 즉시 여과',
    capaEn: 'Use sulfided Pt/C and filter immediately upon IPC completion',
    logKo: '배치 노트: 클로로 기질(3:1 M/M+2) 수소화 환원 후 추가 교반 발생',
    logEn: 'Batch Note: Chlorinated substrate (3:1 M/M+2) held extra hours under H2'
  },
  oxidation: {
    id: 'oxidation',
    add: { O: 1 },
    sub: {},
    rrtShift: 0.68,
    nameKo: '산화 불순물 (+O, N-옥사이드/하이드록시)',
    nameEn: 'Oxidative Impurity (+O, N-Oxide/Hydroxy)',
    structRight: 'amide',
    structTail: 'R-OH',
    hlSide: 'right',
    pathwayKo: '용존 산소/과산화물(THF/에테르 잔류) 노출에 의한 산화 (+15.9949 Da)',
    pathwayEn: 'Oxidation (+15.9949 Da) via dissolved O2 or ether peroxides',
    capaKo: '질소 퍼지(N2 inerting) 적용 및 항산화제/과산화물 프리 용매 관리',
    capaEn: 'Enforce N2 inerting and peroxide-free solvent specification',
    logKo: '배치 노트: 질소 퍼지 미적용 상태에서 40 °C 공기 노출 건조 진행',
    logEn: 'Batch Note: Dried at 40 °C under air without N2 inerting'
  },
  dimer: {
    id: 'dimer',
    isDimer: true,
    rrtShift: 1.34,
    nameKo: '탈수 축합 이합체 (2M - H2O Dimer)',
    nameEn: 'Dehydration Condensation Dimer (2M - H2O)',
    structRight: 'simple',
    structTail: 'Ar-Dimer',
    hlSide: 'right',
    pathwayKo: '고농도·고온 건조 중 두 분자의 자기 축합 이합체화 (2M - H2O)',
    pathwayEn: 'Self-condensation dimerization (2M - H2O) under high concentration/heat',
    capaKo: '결정화 농도 희석 및 건조 온도를 45 °C 이하 진공 조건으로 하향',
    capaEn: 'Dilute crystallization concentration and lower vacuum drying below 45 °C',
    logKo: '배치 노트: 고농축 잔류액(85 °C) 장시간 방치 후 고분자량 후방 피크(RRT > 1.3) 발생',
    logEn: 'Batch Note: Late-eluting high-MW peak (RRT > 1.3) appeared after 85 °C concentrated hold'
  }
};

function computeModFormula(baseFormula, mod) {
  if (mod.isDimer) {
    const c = parseFormula(baseFormula);
    const doubled = {};
    for (const [el, n] of Object.entries(c)) doubled[el] = n * 2;
    return applyFormulaDelta(doubled, {}, { H: 2, O: 1 });
  }
  return applyFormulaDelta(baseFormula, mod.add, mod.sub);
}
function generateSeedCase(rawSeed = 'SEED-20261213') {
  const seedLabel = sanitizeSeedInput(rawSeed);
  const seedNum = fnv1a32(seedLabel);
  const rng = mulberry32(seedNum);

  const scaffold = SEED_SCAFFOLDS[Math.floor(rng() * SEED_SCAFFOLDS.length)];
  const trueModKey = scaffold.allowedMods[Math.floor(rng() * scaffold.allowedMods.length)];
  const trueMod = SEED_MODS[trueModKey];

  // Pick 3 distinct distractor mods (always producing distinct formulas!)
  const allModKeys = Object.keys(SEED_MODS);
  const trueFormula = computeModFormula(scaffold.formula, trueMod);
  const distractorMods = [];
  const usedFormulas = new Set([trueFormula]);

  // Deterministic shuffle of candidate mod keys
  const pool = allModKeys.filter((k) => k !== trueModKey);
  for (let i = pool.length - 1; i > 0; i--) {
    const j = Math.floor(rng() * (i + 1));
    [pool[i], pool[j]] = [pool[j], pool[i]];
  }
  for (const k of pool) {
    if (distractorMods.length >= 3) break;
    const mod = SEED_MODS[k];
    try {
      const f = computeModFormula(scaffold.formula, mod);
      if (!usedFormulas.has(f)) {
        usedFormulas.add(f);
        distractorMods.push(mod);
      }
    } catch {
      // Incompatible element removal (e.g. -Br on Cl scaffold), skip cleanly
    }
  }

  // Fallback distractor (+CH2 methylation) if fewer than 3 distractors
  if (distractorMods.length < 3) {
    const methylMod = {
      id: 'methyl_fallback',
      add: { C: 1, H: 2 },
      sub: {},
      rrtShift: 1.15,
      nameKo: '메틸화 부산물 (+CH2)',
      nameEn: 'Methylated Side-Product (+CH2)',
      structRight: 'ester',
      structTail: 'OMe',
      hlSide: 'right',
      pathwayKo: 'MeOH 희석액 내 메틸화 아티팩트 (+14.0157 Da)',
      pathwayEn: 'Methylation artifact in MeOH diluent (+14.0157 Da)',
      capaKo: '희석용매를 MeCN/물로 변경',
      capaEn: 'Switch diluent to MeCN/H2O'
    };
    distractorMods.push(methylMod);
  }

  const apiRt = Number((5.2 + rng() * 2.2).toFixed(2));
  const unkRt = Number(Math.max(1.8, Math.min(10.8, apiRt * trueMod.rrtShift)).toFixed(2));
  const areaPct = Number((0.11 + rng() * 0.24).toFixed(2));
  const apiArea = Number((100 - areaPct).toFixed(2));

  const buildStructId = (mod) => {
    const ll = mod.structLeft ?? scaffold.leftLabel;
    const le = mod.structLeftElem ?? scaffold.leftElem;
    const rk = mod.structRight ?? scaffold.rightKind;
    const rt = mod.structTail ?? scaffold.rightTail;
    return `proc:${ll}:${le}:${rk}:${rt}:${mod.hlSide || 'right'}`;
  };

  const apiStructId = `proc:${scaffold.leftLabel}:${scaffold.leftElem}:${scaffold.rightKind}:${scaffold.rightTail}:none`;

  // Assemble 4 suspects and deterministically shuffle their positions
  const rawSuspects = [
    {
      isTrue: true,
      name: { ko: trueMod.nameKo, en: trueMod.nameEn },
      formula: trueFormula,
      structureId: buildStructId(trueMod),
      hint: { ko: trueMod.pathwayKo, en: trueMod.pathwayEn }
    },
    ...distractorMods.slice(0, 3).map((dm) => ({
      isTrue: false,
      name: { ko: dm.nameKo, en: dm.nameEn },
      formula: computeModFormula(scaffold.formula, dm),
      structureId: buildStructId(dm),
      hint: { ko: dm.pathwayKo, en: dm.pathwayEn }
    }))
  ];

  for (let i = rawSuspects.length - 1; i > 0; i--) {
    const j = Math.floor(rng() * (i + 1));
    [rawSuspects[i], rawSuspects[j]] = [rawSuspects[j], rawSuspects[i]];
  }

  let trueSuspectId = 's1';
  const suspects = rawSuspects.map((s, idx) => {
    const id = `s${idx + 1}`;
    if (s.isTrue) trueSuspectId = id;
    return {
      id,
      name: s.name,
      formula: s.formula,
      structureId: s.structureId,
      hint: s.hint
    };
  });

  // Pathways (1 true + 2 from distractors, shuffled)
  const rawPathways = [
    { isTrue: true, ko: trueMod.pathwayKo, en: trueMod.pathwayEn },
    ...distractorMods.slice(0, 2).map((dm) => ({ isTrue: false, ko: dm.pathwayKo, en: dm.pathwayEn }))
  ];
  for (let i = rawPathways.length - 1; i > 0; i--) {
    const j = Math.floor(rng() * (i + 1));
    [rawPathways[i], rawPathways[j]] = [rawPathways[j], rawPathways[i]];
  }
  let truePathwayId = 'p1';
  const pathways = rawPathways.map((p, idx) => {
    const id = `p${idx + 1}`;
    if (p.isTrue) truePathwayId = id;
    return { id, ko: p.ko, en: p.en };
  });

  // CAPAs (1 true + 2 from distractors, shuffled)
  const rawCapas = [
    { isTrue: true, ko: trueMod.capaKo, en: trueMod.capaEn },
    ...distractorMods.slice(0, 2).map((dm) => ({ isTrue: false, ko: dm.capaKo, en: dm.capaEn }))
  ];
  for (let i = rawCapas.length - 1; i > 0; i--) {
    const j = Math.floor(rng() * (i + 1));
    [rawCapas[i], rawCapas[j]] = [rawCapas[j], rawCapas[i]];
  }
  let trueCapaId = 'c1';
  const capas = rawCapas.map((c, idx) => {
    const id = `c${idx + 1}`;
    if (c.isTrue) trueCapaId = id;
    return { id, ko: c.ko, en: c.en };
  });

  // Accurate MS2 fragments for API and generated unknown
  const apiFragFormula = scaffold.coreAcylFormula;
  const unkFragFormula =
    trueMod.id === 'debromination' || trueMod.id === 'dechlorination'
      ? scaffold.desHalAcylFormula
      : trueMod.isDimer
        ? scaffold.formula
        : apiFragFormula;

  const unkIon = computeIonMasses(trueFormula);
  const apiIon = computeIonMasses(scaffold.formula);
  const deltaVal = Number((unkIon.mhPlus - apiIon.mhPlus).toFixed(4));
  const deltaSign = deltaVal >= 0 ? `+${deltaVal.toFixed(4)}` : deltaVal.toFixed(4);

  const rawCase = {
    id: `seed-${seedLabel.toLowerCase()}`,
    isSeedMode: true,
    seedCode: seedLabel,
    seedNumeric: seedNum,
    code: `#${seedLabel}`,
    difficulty: 'challenge',
    apiRt,
    diluentInfo: {
      defaultLabel: { ko: 'MeCN / H2O (시드 챌린지)', en: 'MeCN / H2O (Seed Challenge)' },
      altLabel: { ko: 'MeOH 대조군', en: 'MeOH Control' }
    },
    title: {
      ko: `시드 챌린지 #${seedLabel}`,
      en: `Seed Challenge #${seedLabel}`
    },
    subtitle: {
      ko: `무한 시드 · RRT ${(unkRt / apiRt).toFixed(2)}, ${areaPct}% 미지 피크`,
      en: `Procedural Seed · RRT ${(unkRt / apiRt).toFixed(2)}, ${areaPct}% Unknown Peak`
    },
    briefing: {
      ko: `랜덤 시드 #${seedLabel} 배치에서 ICH Q3A 보고 기준(0.05%)을 초과한 ${areaPct}% 미지 피크(RT ${unkRt} min, RRT ${(unkRt / apiRt).toFixed(2)})가 검출되었습니다. MS1 동위원소 패턴, Δm/z, CID MS2 및 배치 노트로 정체를 밝히세요.`,
      en: `Batch #${seedLabel} triggered an ICH Q3A alert with a ${areaPct}% unknown peak at RT ${unkRt} min (RRT ${(unkRt / apiRt).toFixed(2)}). Inspect MS1 isotopes, Δm/z, CID MS2, and the batch note to solve it.`
    },
    api: {
      name: scaffold.name,
      formula: scaffold.formula,
      structureId: apiStructId
    },
    batchLog: {
      ko: [
        `시드 배치 번호: #${seedLabel} (결정적 재현 가능 시드)`,
        `주성분 기질: ${scaffold.name.ko} (${scaffold.formula})`,
        trueMod.logKo,
        `역상 C18 분석 결과: API RT ${apiRt} min (${apiArea}%), 미지 피크 RT ${unkRt} min (RRT ${(unkRt / apiRt).toFixed(2)}, ${areaPct}%)`
      ],
      en: [
        `Seed Batch ID: #${seedLabel} (deterministic reproducible seed)`,
        `API Scaffold: ${scaffold.name.en} (${scaffold.formula})`,
        trueMod.logEn,
        `RP-C18 Result: API RT ${apiRt} min (${apiArea}%), Unknown RT ${unkRt} min (RRT ${(unkRt / apiRt).toFixed(2)}, ${areaPct}%)`
      ]
    },
    peaks: [
      {
        id: 'api',
        role: 'api',
        label: { ko: '주성분 API', en: 'Main API' },
        rt: apiRt,
        areaPct: apiArea,
        uvHeight: 92,
        ticHeight: 90,
        diluentAltUvHeight: 92,
        width: 0.12,
        formula: scaffold.formula,
        cidMidpoint: 25,
        ms2Fragments: [
          {
            formula: apiFragFormula,
            label: `m/z ${(computeExactMass(apiFragFormula) - ELECTRON_MASS).toFixed(4)}`,
            annotation: 'Core diagnostic fragment',
            onsetEv: 14,
            optEv: 30,
            relWeight: 96
          }
        ]
      },
      {
        id: 'unk',
        role: 'unknown',
        label: { ko: '미지 피크 US', en: 'Unknown US' },
        rt: unkRt,
        areaPct,
        uvHeight: 28,
        ticHeight: 32,
        diluentAltUvHeight: 28,
        width: 0.11,
        formula: trueFormula,
        cidMidpoint: 24,
        ms2Fragments: [
          {
            formula: unkFragFormula,
            label: trueMod.isDimer ? '[API+H]+ Monomer' : `m/z ${(computeExactMass(unkFragFormula) - ELECTRON_MASS).toFixed(4)}`,
            annotation: trueMod.isDimer ? 'Dimer cleavage to monomer' : 'Diagnostic daughter ion',
            onsetEv: 13,
            optEv: 30,
            relWeight: 98
          },
          ...(trueMod.id === 'formylation' || trueMod.id === 'acetylation'
            ? [
                {
                  formula: applyFormulaDelta(scaffold.formula, { H: 1 }, {}),
                  label: '[API+H]+',
                  annotation: trueMod.id === 'formylation' ? '-27.9949 Da (-CO)' : '-42.0106 Da (-C2H2O ketene)',
                  onsetEv: 12,
                  optEv: 26,
                  relWeight: 84
                }
              ]
            : [])
        ]
      }
    ].sort((a, b) => a.rt - b.rt),
    suspects,
    pathways,
    capas,
    answer: {
      suspectId: trueSuspectId,
      pathwayId: truePathwayId,
      capaId: trueCapaId
    },
    hints: [
      {
        ko: `[1단계 · 관찰 포인트] API와 미지 피크 US를 번갈아 클릭해 RRT(${(unkRt / apiRt).toFixed(2)}), MS1 동위원소 M+2 변화, 배치 노트의 공정 이력을 먼저 대조해 보세요.`,
        en: `[Stage 1 · Observe] Alternate between API and Unknown US to compare RRT (${(unkRt / apiRt).toFixed(2)}), MS1 M+2 isotope changes, and the batch process note.`
      },
      {
        ko: `[2단계 · Δm/z & MS2 단서] 정확한 질량 차이는 Δm/z = ${deltaSign} Da입니다. 상단 [ΔDa 계산기]에 이 값을 넣거나 용의자 4종의 Δm/z를 직접 비교해 보세요.`,
        en: `[Stage 2 · Δm/z & MS2] The exact mass shift is Δm/z = ${deltaSign} Da. Enter this in [ΔDa Calc] or match it directly against the 4 suspect cards.`
      }
    ],
    cmcReport: {
      mechanism: {
        ko: `배치 #${seedLabel}의 미지 피크는 기준 API(${scaffold.formula})에서 Δm/z = ${deltaSign} Da 변환이 일어난 "${trueMod.nameKo}"(${trueFormula})입니다.`,
        en: `The unknown peak in batch #${seedLabel} matches "${trueMod.nameEn}" (${trueFormula}), shifted by Δm/z = ${deltaSign} Da from the parent API (${scaffold.formula}).`
      },
      prevention: {
        ko: trueMod.capaKo,
        en: trueMod.capaEn
      },
      regulatory: {
        ko: `ICH Q3A 보고 한계(0.05%)를 초과한 ${areaPct}% 미지 피크는 동정 후 공정 파라미터(온도·촉매·용매 규격)로 재발을 막아야 합니다.`,
        en: `At ${areaPct}% (above ICH Q3A 0.05% reporting threshold), this impurity requires identification and preventive process-parameter control.`
      }
    },
    explanation: {
      ko: `[시드 #${seedLabel}] 정확 질량 차이 Δm/z = ${deltaSign} Da와 동위원소 패턴 및 CID 단편화 결과는 "${trueMod.nameKo}"(${trueFormula})에 정확히 부합합니다. 권장 CAPA: ${trueMod.capaKo}.`,
      en: `[Seed #${seedLabel}] Exact Δm/z = ${deltaSign} Da, isotope envelope, and CID MS2 match "${trueMod.nameEn}" (${trueFormula}). Recommended CAPA: ${trueMod.capaEn}.`
    }
  };

  return enrichCase(rawCase);
}

// --- core/cases-season2.js ---
// Season 2: Real-World Marketed Drug & Analytical Artifact Investigation Pack (6 Cases)
// Grounded in Clinical Golden 387 (RDKit ExactMolWt) & Analytical Artifacts Filter (ART_001..ART_011)

const RAW_SEASON2_EPISODES = [
  // --- Case S2-1: Beta-Lactam Methanolysis Ghost Peak (+32.0262 Da) ---
  {
    id: 'case-s2-01',
    season: 2,
    code: 'S2-1',
    difficulty: 'easy',
    apiRt: 4.8,
    diluentInfo: {
      defaultLabel: { ko: 'MeOH / pH 8.0 완충액 (알칼리 전처리)', en: 'MeOH / pH 8.0 Buffer (Alkaline Prep)' },
      altLabel: { ko: 'H2O / MeCN 비메탄올 대조군', en: 'H2O / MeCN Non-MeOH Control' }
    },
    title: {
      ko: '베타-락탐의 유령 피크 (+32.03 Da)',
      en: 'Ghost Peak of the Beta-Lactam (+32.03 Da)'
    },
    subtitle: {
      ko: '시즌 2 · 아목시실린 알칼리 전처리 미지 피크 (RRT 1.24, 0.48%)',
      en: 'Season 2 · Amoxicillin Alkaline Prep Unknown Peak (RRT 1.24, 0.48%)'
    },
    briefing: {
      ko: '아목시실린(베타-락탐 항생제) 알칼리 완충액 전처리 시료에서 RRT 1.24(5.95 min)에 0.48% 미지 피크가 급증했습니다. 진짜 수용액 가수분해 분해산물(+18.01 Da)일까요, 아니면 메탄올(MeOH) 희석액이 만든 메틸 에스터 가용매분해(Methanolysis) 아티팩트(+32.03 Da)일까요? 비메탄올 희석액 대조와 MS2로 가리세요.',
      en: 'An alkaline-pretreated Amoxicillin (beta-lactam antibiotic) sample showed a 0.48% unknown peak at RRT 1.24 (5.95 min). Is it true hydrolytic penicilloic acid (+18.01 Da), or a methanolysis methyl ester artifact (+32.03 Da) generated by the MeOH diluent? Check the non-MeOH control and CID MS2.'
    },
    api: {
      name: { ko: '아목시실린 (Amoxicillin · 베타-락탐 API)', en: 'Amoxicillin (Beta-Lactam API)' },
      formula: 'C16H19N3O5S',
      structureId: 's2_01_api'
    },
    batchLog: {
      ko: [
        '공정·시료 정보: 시판 아목시실린 캡슐 함량·유연물질 시험 (유리관 알칼리 잔류/pH 8.0 완충액 사용)',
        '시료 희석액: MeOH / pH 8.0 인산완충액 (50:50), 오토샘플러 25 °C 보관 중 피크가 0.06% → 0.48%로 급증',
        '비메탄올 대조 실험: H2O / MeCN(또는 10% DMSO) 희석액으로 재조제해 즉시 주입하면 RRT 1.24 피크 완전 소실(0.00%)',
        'MS1/MS2 단서: 황(S) 1원자 특유의 M+2(~7.8%) 유지, API 대비 Δm/z = +32.0262 Da(+CH3OH), MS2에서 -32.0262 Da(CH3OH) 중성 손실'
      ],
      en: [
        'Sample Info: Commercial Amoxicillin capsule assay/impurities (alkaline pH 8.0 buffer / residual glass alkalinity)',
        'Diluent: MeOH / pH 8.0 phosphate buffer (50:50); peak surged from 0.06% to 0.48% in 25 °C autosampler',
        'Non-MeOH Control: Re-preparing in H2O / MeCN (or 10% DMSO) eliminates the RRT 1.24 peak completely (0.00%)',
        'MS1/MS2 Clue: Retains 34S M+2 (~7.8%), exact shift Δm/z = +32.0262 Da (+CH3OH), and CID MS2 shows -32.0262 Da (-CH3OH) loss'
      ]
    },
    peaks: [
      {
        id: 'api',
        role: 'api',
        label: { ko: '아목시실린 API', en: 'Amoxicillin API' },
        rt: 4.8,
        areaPct: 99.52,
        uvHeight: 92,
        ticHeight: 90,
        diluentAltUvHeight: 92,
        width: 0.12,
        formula: 'C16H19N3O5S',
        cidMidpoint: 23,
        ms2Fragments: [
          { formula: 'C16H17N2O5S', label: '[M+H-NH3]+', annotation: { ko: '-17.0265 Da (측쇄 알파-아민 NH3 탈락)', en: '-17.0265 Da (alpha-amine NH3 loss)' }, onsetEv: 11, optEv: 24, relWeight: 96 },
          { formula: 'C10H12N2O3', label: 'm/z 208.0842', annotation: { ko: '하이드록시페닐글라이신 측쇄 절단 조각', en: 'Hydroxyphenylglycine cleavage' }, onsetEv: 15, optEv: 30, relWeight: 72 },
          { formula: 'C6H10NO2S', label: 'm/z 160.0427', annotation: { ko: '티아졸리딘(Thiazolidine) 고리 핵심 이온', en: 'Thiazolidine ring ion' }, onsetEv: 18, optEv: 34, relWeight: 88 }
        ]
      },
      {
        id: 'unk',
        role: 'unknown',
        label: { ko: '미지 피크 U-S21', en: 'Unknown U-S21' },
        rt: 5.95,
        areaPct: 0.48,
        uvHeight: 36,
        ticHeight: 38,
        diluentAltUvHeight: 0,
        width: 0.11,
        formula: 'C17H23N3O6S',
        cidMidpoint: 22,
        ms2Fragments: [
          { formula: 'C16H20N3O5S', label: '[M+H-CH3OH]+', annotation: { ko: '-32.0262 Da (가용매분해 메틸 에스터 CH3OH 탈락)', en: '-32.0262 Da (MeOH methanolysis ester loss)' }, onsetEv: 11, optEv: 24, relWeight: 100 },
          { formula: 'C17H21N2O6S', label: '[M+H-NH3]+', annotation: { ko: '-17.0265 Da (측쇄 NH3 탈락)', en: '-17.0265 Da (side-chain NH3 loss)' }, onsetEv: 14, optEv: 28, relWeight: 76 },
          { formula: 'C6H10NO2S', label: 'm/z 160.0427', annotation: { ko: '온전한 티아졸리딘 고리 핵심 이온', en: 'Intact thiazolidine ring' }, onsetEv: 18, optEv: 35, relWeight: 84 }
        ]
      }
    ],
    suspects: [
      {
        id: 's1',
        name: { ko: '아목시실린 페니실로익산 (가수분해 개환)', en: 'Amoxicillin Penicilloic Acid (Hydrolysis)' },
        formula: 'C16H21N3O6S',
        structureId: 's2_01_penicilloic',
        hint: { ko: '+H2O (+18.0106 Da), 실제 수용액 가수분해 분해산물', en: '+H2O (+18.0106 Da), true aqueous beta-lactam hydrolysis degradant' }
      },
      {
        id: 's2',
        name: { ko: '베타-락탐 메탄올 개환 메틸 에스터 (아티팩트)', en: 'Beta-Lactam Methanolysis Methyl Ester (Artifact)' },
        formula: 'C17H23N3O6S',
        structureId: 's2_01_meoh_ester',
        hint: { ko: '+CH3OH (+32.0262 Da), 비메탄올 희석액에서 소실 · MS2 -32.026 Da', en: '+CH3OH (+32.0262 Da), vanishes in non-MeOH control · MS2 -32.026 Da' }
      },
      {
        id: 's3',
        name: { ko: '카복실산 메틸 에스터 (고리 유지)', en: 'Carboxyl Methyl Ester (Intact Ring)' },
        formula: 'C17H21N3O5S',
        structureId: 's2_01_closed_me',
        hint: { ko: '+CH2 (+14.0157 Da), 4원환 베타-락탐 유지', en: '+CH2 (+14.0157 Da), 4-membered beta-lactam ring intact' }
      },
      {
        id: 's4',
        name: { ko: '아목시실린 디케토피페라진 (DKP)', en: 'Amoxicillin Diketopiperazine (DKP)' },
        formula: 'C16H19N3O5S',
        structureId: 's2_01_dkp',
        hint: { ko: '0.0000 Da 분자 내 고리화 이성질체', en: '0.0000 Da intramolecular cyclization isomer' }
      }
    ],
    pathways: [
      { id: 'p1', ko: '알칼리 전처리 중 메탄올(MeOH) 희석액의 베타-락탐 고리 친핵 개환(가용매분해 · Methanolysis 아티팩트)', en: 'Nucleophilic ring-opening methanolysis of beta-lactam by MeOH diluent under alkaline prep (artifact)' },
      { id: 'p2', ko: '제조 보관 중 습기에 의한 베타-락탐 가수분해(페니실로익산 생성)', en: 'Moisture-driven beta-lactam hydrolysis to penicilloic acid during storage' },
      { id: 'p3', ko: '반합성 아실 커플링 원료(6-APA) 미반응 잔류(Carry-over)', en: 'Unreacted 6-APA precursor carry-over from semi-synthetic coupling' }
    ],
    capas: [
      { id: 'c1', ko: '완제품 전 배치를 습기 열화 불량으로 판정해 즉시 폐기', en: 'Reject and destroy the entire drug product batch for moisture degradation' },
      { id: 'c2', ko: '메탄올을 배제한 H2O/MeCN(또는 냉장 4 °C 완충액) 비메탄올 희석액으로 시험법 변경 및 용액 안정성 재검증', en: 'Switch sample diluent to MeOH-free H2O/MeCN (chilled 4 °C buffer) and revalidate solution stability' },
      { id: 'c3', ko: '컬럼 온도를 65 °C로 올려 피크를 주성분에 합쳐 정량', en: 'Raise column temperature to 65 °C to merge the peak into the API' }
    ],
    answer: { suspectId: 's2', pathwayId: 'p1', capaId: 'c2' },
    hints: [
      {
        ko: '[1단계 · 관찰 포인트] 크로마토그램의 [희석액 대조: H2O / MeCN 비메탄올 대조군] 칩을 켜세요. RRT 1.24 피크가 0.00%로 사라진다면 제품 불량이 아니라 시료 조제 용매 아티팩트입니다.',
        en: '[Stage 1 · Observe] Toggle [Diluent Branch: H2O / MeCN Non-MeOH Control]. If RRT 1.24 vanishes completely, the peak is a sample-prep solvent artifact rather than batch degradation.'
      },
      {
        ko: '[2단계 · Δm/z & MS2 단서] 진짜 가수분해(페니실로익산)는 +18.0106 Da(+H2O)이지만, 이 피크는 정확히 +32.0262 Da(+CH3OH)이며 MS2에서 -32.0262 Da 메탄올 탈락이 관측됩니다.',
        en: '[Stage 2 · Δm/z & MS2] True hydrolysis (penicilloic acid) gives +18.0106 Da (+H2O), whereas this peak is exactly +32.0262 Da (+CH3OH) and loses -32.0262 Da (CH3OH) in MS2.'
      }
    ],
    cmcReport: {
      mechanism: {
        ko: '고리 변형 에너지가 큰 베타-락탐(β-lactam) 카보닐은 알칼리 조건이나 유리 바이알 잔류 알칼리 존재 하에서 메탄올(MeOH)의 친핵 공격을 받아 개환되며, 정확히 +32.0262 Da(+CH3OH) 무거운 메틸 에스터 아티팩트를 생성합니다.',
        en: 'Strained beta-lactam carbonyls undergo rapid nucleophilic attack by methanol (MeOH) under mild alkalinity or glass-vial alkaline residue, yielding a ring-opened methyl ester artifact shifted by exactly +32.0262 Da (+CH3OH).'
      },
      prevention: {
        ko: '베타-락탐계(아목시실린·세팔로스포린) 및 에스터 프로드럭 시험법에서는 메탄올 희석액을 피하고, 물·MeCN·4 °C 냉장 오토샘플러 조건을 표준으로 채택하며 시료 조제 후 즉시 주입 시간을 규정해야 합니다.',
        en: 'Exclude MeOH from beta-lactam and ester-prodrug sample diluents; standardize on aqueous MeCN with a 4 °C autosampler and define strict post-prep injection time windows.'
      },
      regulatory: {
        ko: '규격 외 결과(OOS) 조사 1단계(시험실 오류 점검)에서 비메탄올 대조군으로 분석 아티팩트를 입증하면, 멀쩡한 시판 항생제 배치의 억울한 폐기와 허가 규격 변경을 방지할 수 있습니다.',
        en: 'Demonstrating a solvent artifact during Phase I OOS laboratory investigation using a non-MeOH control prevents unwarranted batch rejection and unnecessary specification changes.'
      }
    },
    literatureEvidence: {
      artifactRuleId: 'ART_001',
      goldenPairId: 'CG387_254',
      citations: ['PMID: 17478126', 'PMC12047831', 'PMC11572518 (PMID: 39558419)'],
      keyMetric: { ko: 'Δm/z +32.0262 Da (+CH3OH) · 비메탄올 대조 0.00% 소실', en: 'Δm/z +32.0262 Da (+CH3OH) · 0.00% in non-MeOH control' },
      summary: {
        ko: '베타-락탐 항생제(Amoxicillin/Cephalosporins) 및 프로드럭 에스터를 메탄올 희석액이나 알칼리 잔류 유리관으로 전처리하면 +32.026 Da 개환 메틸에스터(Methanolysis) 아티팩트가 인공 생성됨(PMID: 17478126 · PMC12047831). 반면 실제 알칼리 수용액 가수분해물인 페니실로익산은 +18.011 Da(+H2O)로 뚜렷이 구분됨(PMC11572518 · PMID: 39558419).',
        en: 'Treating beta-lactams (Amoxicillin/Cephalosporins) or prodrug esters in MeOH or alkaline glass vials creates an artificial +32.026 Da ring-opened methyl ester (PMID: 17478126; PMC12047831), distinct from true aqueous penicilloic acid (+18.011 Da, PMC11572518; PMID: 39558419).'
      },
      qcTip: {
        ko: 'HPLC에서 +14.016 Da(카복실산 에스터화) 또는 +32.026 Da(고리 개환 가용매분해) 미지 피크가 보이면, OOS 확정 전 30분 안에 H2O/MeCN 비메탄올 대조 시료 1바이알부터 찍어 아티팩트 여부를 먼저 가려내세요.',
        en: 'Whenever +14.016 Da (esterification) or +32.026 Da (ring-opening methanolysis) appears, run a single MeOH-free H2O/MeCN control vial before escalating an OOS.'
      }
    },
    explanation: {
      ko: '진짜 가수분해물인 페니실로익산은 +18.0106 Da(+H2O)이지만, 미지 피크 U-S21은 정확히 +32.0262 Da(+CH3OH)이고 MS2에서 -32.0262 Da(CH3OH)를 잃으며 H2O/MeCN 비메탄올 대조군에서 완전히 사라집니다. 따라서 알칼리 전처리 중 메탄올 희석액이 만든 베타-락탐 가용매분해 메틸 에스터 아티팩트이며, 비메탄올 희석액 변경이 정답입니다.',
      en: 'True hydrolytic penicilloic acid shifts by +18.0106 Da (+H2O), whereas U-S21 shifts by exactly +32.0262 Da (+CH3OH), loses -32.0262 Da (CH3OH) in MS2, and disappears in the MeOH-free control. Switching to a non-MeOH diluent resolves the artifact.'
    }
  },

  // --- Case S2-2: Sweet Allergy Syrup Intruder (Cetirizine Sorbitol/Glycerol Monoester, PMID: 20627436) ---
  {
    id: 'case-s2-02',
    season: 2,
    code: 'S2-2',
    difficulty: 'easy',
    apiRt: 5.5,
    diluentInfo: {
      defaultLabel: { ko: '구강 액제 시럽 (40 °C / 3개월 가속 보관)', en: 'Oral Syrup Formulation (40 °C / 3M Accelerated)' },
      altLabel: { ko: '무당(비폴리올) 대조 용액', en: 'Sugar-Free (Polyol-Free) Control' }
    },
    title: {
      ko: '달콤한 알레르기 시럽의 침입자 (PMID: 20627436)',
      en: 'Intruder in the Sweet Allergy Syrup (PMID: 20627436)'
    },
    subtitle: {
      ko: '시즌 2 · 세티리진 시럽 가속안정성 고분자량 피크 (RRT 1.38, 0.34%)',
      en: 'Season 2 · Cetirizine Syrup Accelerated Stability High-MW Peak (RRT 1.38, 0.34%)'
    },
    briefing: {
      ko: '알레르기 치료용 세티리진 구강 액제(시럽) 가속 보관(40 °C/3개월) 검체에서 RRT 1.38(7.59 min)에 0.34% 고분자량 미지 피크(Δm/z +164.07 Da)가 자라났고, 앞쪽에 작은 동반 피크 D1(+74.04 Da)도 보입니다. 염소(Cl) 3:1 동위원소와 MS2 단편화로 시럽 부형제와의 반응 산물을 특정하세요.',
      en: 'An accelerated-stability sample (40 °C / 3M) of Cetirizine oral syrup grew a 0.34% high-MW unknown peak at RRT 1.38 (Δm/z +164.07 Da) alongside a minor peak D1 (+74.04 Da). Use the 3:1 Cl isotope pattern and CID MS2 to identify the excipient-drug reaction adduct.'
    },
    api: {
      name: { ko: '세티리진 (Cetirizine · 2세대 항히스타민 API)', en: 'Cetirizine (2nd-Gen Antihistamine API)' },
      formula: 'C21H25ClN2O3',
      structureId: 's2_02_api'
    },
    batchLog: {
      ko: [
        '제형·부형제 처방: 세티리진 염산염 1 mg/mL 경구 시럽 (감미·보습 부형제: 70% 소르비톨 액, 글리세롤, pH 4.5 완충액)',
        '안정성 경향: 원료의약품(API 분말) 및 무당(비폴리올) 대조 용액에서는 40 °C 3개월 후에도 불검출(0.00%)',
        'MS1 동위원소: API(m/z 389.1626, M+2 35.3%)와 동일하게 염소 1원자(37Cl) 특유의 3:1 M+2 패턴(~38.2%)을 그대로 유지',
        'CID MS2 단서: m/z 553.2311에서 -164.0685 Da(-C6H12O5) 중성 손실로 온전한 세티리진 [M+H]+(389.1626)와 공통 조각 m/z 201.0466(Cl-벤즈하이드릴) 생성'
      ],
      en: [
        'Formulation: Cetirizine HCl 1 mg/mL oral syrup (polyol excipients: 70% sorbitol solution, glycerol, pH 4.5 buffer)',
        'Stability Trend: Absent (0.00%) in dry API powder and polyol-free control solution after 3 months at 40 °C',
        'MS1 Isotope: Retains the exact single-chlorine (37Cl) 3:1 M+2 signature (~38.2%), matching parent API (35.3%)',
        'CID MS2 Clue: Precursor 553.2311 loses -164.0685 Da (-C6H12O5) to regenerate intact Cetirizine [M+H]+ (389.1626) plus shared m/z 201.0466 (chlorobenzhydryl)'
      ]
    },
    peaks: [
      {
        id: 'api',
        role: 'api',
        label: { ko: '세티리진 API', en: 'Cetirizine API' },
        rt: 5.5,
        areaPct: 99.54,
        uvHeight: 92,
        ticHeight: 90,
        diluentAltUvHeight: 92,
        width: 0.12,
        formula: 'C21H25ClN2O3',
        cidMidpoint: 26,
        ms2Fragments: [
          { formula: 'C13H10Cl', label: 'm/z 201.0466', annotation: { ko: '클로로벤즈하이드릴 양이온 (핵심 공통 조각)', en: 'Chlorobenzhydryl cation (diagnostic core)' }, onsetEv: 13, optEv: 28, relWeight: 100 },
          { formula: 'C17H20ClN2', label: 'm/z 287.1310', annotation: { ko: '-102.0317 Da (에톡시아세트산 측쇄 탈락)', en: '-102.0317 Da (ethoxyacetic loss)' }, onsetEv: 18, optEv: 34, relWeight: 48 },
          { formula: 'C8H15N2O3', label: 'm/z 187.1077', annotation: { ko: '에톡시아세트산-피페라진 측쇄 조각', en: 'Ethoxyacetic-piperazine arm' }, onsetEv: 17, optEv: 33, relWeight: 56 }
        ]
      },
      {
        id: 'd1',
        role: 'minor',
        label: { ko: '동반 피크 D1 (글리세롤 에스터)', en: 'Minor Peak D1 (Glycerol Ester)' },
        rt: 6.65,
        areaPct: 0.12,
        uvHeight: 14,
        ticHeight: 16,
        diluentAltUvHeight: 0,
        width: 0.11,
        formula: 'C24H31ClN2O5',
        cidMidpoint: 24,
        ms2Fragments: [
          { formula: 'C21H26ClN2O3', label: '[Cetirizine+H]+', annotation: { ko: '-74.0368 Da (글리세롤 모노에스터 -C3H6O2 절단)', en: '-74.0368 Da (-C3H6O2 glycerol ester cleavage)' }, onsetEv: 12, optEv: 26, relWeight: 94 },
          { formula: 'C13H10Cl', label: 'm/z 201.0466', annotation: { ko: '공통 클로로벤즈하이드릴 양이온', en: 'Shared chlorobenzhydryl cation' }, onsetEv: 15, optEv: 31, relWeight: 100 }
        ]
      },
      {
        id: 'unk',
        role: 'unknown',
        label: { ko: '미지 피크 U-S22', en: 'Unknown U-S22' },
        rt: 7.59,
        areaPct: 0.34,
        uvHeight: 32,
        ticHeight: 35,
        diluentAltUvHeight: 0,
        width: 0.12,
        formula: 'C27H37ClN2O8',
        cidMidpoint: 23,
        ms2Fragments: [
          { formula: 'C21H26ClN2O3', label: '[Cetirizine+H]+', annotation: { ko: '-164.0685 Da (소르비톨 모노에스터 -C6H12O5 절단)', en: '-164.0685 Da (-C6H12O5 sorbitol ester cleavage)' }, onsetEv: 12, optEv: 25, relWeight: 96 },
          { formula: 'C13H10Cl', label: 'm/z 201.0466', annotation: { ko: '공통 클로로벤즈하이드릴 양이온', en: 'Shared chlorobenzhydryl cation' }, onsetEv: 15, optEv: 30, relWeight: 100 },
          { formula: 'C14H27N2O8', label: 'm/z 351.1762', annotation: { ko: '소르비톨 에스터 결합 피페라진 측쇄', en: 'Sorbitol-esterified piperazine arm' }, onsetEv: 18, optEv: 34, relWeight: 54 }
        ]
      }
    ],
    suspects: [
      {
        id: 's1',
        name: { ko: '세티리진 N-옥사이드 (산화 분해물)', en: 'Cetirizine N-Oxide (Oxidative)' },
        formula: 'C21H25ClN2O4',
        structureId: 's2_02_noxide',
        hint: { ko: '+O (+15.9949 Da), 피페라진 3차 아민 산화', en: '+O (+15.9949 Da), piperazine tertiary-amine oxidation' }
      },
      {
        id: 's2',
        name: { ko: '세티리진 소르비톨 모노에스터 (부형제 부가물)', en: 'Cetirizine Sorbitol Monoester (Excipient Adduct)' },
        formula: 'C27H37ClN2O8',
        structureId: 's2_02_sorbitol',
        hint: { ko: '+C6H12O5 (+164.0685 Da), MS2에서 세티리진(389.16)과 201.05 조각 재생', en: '+C6H12O5 (+164.0685 Da), regenerates Cetirizine (389.16) & 201.05 in MS2' }
      },
      {
        id: 's3',
        name: { ko: '세티리진 글리세롤 모노에스터', en: 'Cetirizine Glycerol Monoester' },
        formula: 'C24H31ClN2O5',
        structureId: 's2_02_glycerol',
        hint: { ko: '+C3H6O2 (+74.0368 Da), 동반 소피크 D1과 일치', en: '+C3H6O2 (+74.0368 Da), matches minor companion peak D1' }
      },
      {
        id: 's4',
        name: { ko: 'Ph. Eur. 불순물 A (측쇄 미알킬화 중간체)', en: 'Ph. Eur. Impurity A (Piperazine Intermediate)' },
        formula: 'C17H19ClN2',
        structureId: 's2_02_impa',
        hint: { ko: '-C4H6O3 (-102.0317 Da), 저분자량 합성 중간체', en: '-C4H6O3 (-102.0317 Da), low-MW synthetic intermediate' }
      }
    ],
    pathways: [
      { id: 'p1', ko: '산성 시럽 보관 중 세티리진 카복실산(-COOH)과 부형제 소르비톨·글리세롤 하이드록실기(-OH) 간 약물-부형제 에스터화 반응', en: 'Drug-excipient esterification between Cetirizine -COOH and syrup sorbitol/glycerol -OH during acidic storage' },
      { id: 'p2', ko: '과산화물 잔류에 의한 피페라진 고리 N-산화 분해', en: 'Peroxide-driven oxidative N-oxide formation on the piperazine ring' },
      { id: 'p3', ko: '원료 합성 단계 미반응 피페라진 중간체(Imp. A) 혼입', en: 'Carry-over of unreacted piperazine intermediate (Imp. A) from API synthesis' }
    ],
    capas: [
      { id: 'c1', ko: '원료의약품(API) 제조사의 합성 공정을 전면 변경', en: 'Overhaul the upstream API manufacturer synthesis route' },
      { id: 'c2', ko: '시럽 처방의 폴리올(소르비톨·글리세롤) 농도를 낮추고 pH를 중성 근방(pH 5.5~6.5)으로 최적화하며 대체 감미제·저온 보관 적용', en: 'Reduce polyol (sorbitol/glycerol) load, optimize syrup pH toward neutral (pH 5.5–6.5), evaluate non-polyol sweeteners, and control storage temperature' },
      { id: 'c3', ko: '시료 희석액에 메탄올을 추가해 에스터 피크를 용해 제거', en: 'Add methanol to the sample diluent to wash away the ester peak' }
    ],
    answer: { suspectId: 's2', pathwayId: 'p1', capaId: 'c2' },
    hints: [
      {
        ko: '[1단계 · 관찰 포인트] [희석액 대조: 무당(비폴리올) 대조 용액]을 켜면 D1과 U-S22가 모두 사라집니다. 원료 불량이 아니라 시럽 부형제(소르비톨·글리세롤)와의 상호작용이 핵심입니다.',
        en: '[Stage 1 · Observe] Toggling [Polyol-Free Control] removes both D1 and U-S22—pointing directly to syrup excipient (sorbitol/glycerol) interaction rather than API defects.'
      },
      {
        ko: '[2단계 · Δm/z & MS2 단서] U-S22의 Δm/z = +164.0685 Da는 소르비톨(182.0790)에서 물 1분자(18.0106)가 빠진 모노에스터 축합(+C6H12O5)이며, MS2에서 온전한 세티리진(389.1626)과 m/z 201.0466을 내놓습니다.',
        en: '[Stage 2 · Δm/z & MS2] U-S22 Δm/z = +164.0685 Da equals sorbitol (182.0790) minus H2O (18.0106) = +C6H12O5 monoester condensation, regenerating intact Cetirizine (389.1626) and m/z 201.0466 in MS2.'
      }
    ],
    cmcReport: {
      mechanism: {
        ko: '세티리진의 유리 카복실산(-COOH)은 약산성 경구 액제에서 다량의 감미·보습제인 소르비톨(+164.0685 Da) 및 글리세롤(+74.0368 Da)의 하이드록실기(-OH)와 서서히 탈수 축합해 여러 위치이성질체 모노에스터 부가물을 형성합니다.',
        en: 'In mildly acidic oral solutions, Cetirizine free carboxylic acid slowly condenses with abundant hydroxyl groups of sorbitol (+164.0685 Da) and glycerol (+74.0368 Da) to yield multiple positional monoester adducts.'
      },
      prevention: {
        ko: '제형 설계 단계에서 카복실산 보유 약물과 폴리올(소르비톨·글리세롤·프로필렌글리콜)의 약물-부형제 적합성(Drug-Excipient Compatibility)을 가속 평가하고, pH를 카복실레이트 이온화 영역(pH 5.5~6.5)으로 올려 에스터화 속도를 억제합니다.',
        en: 'Screen carboxylic-acid APIs against polyols during formulation compatibility studies and raise solution pH into the carboxylate-ionized window (pH 5.5–6.5) to suppress acid-catalyzed esterification.'
      },
      regulatory: {
        ko: 'ICH Q3B(R2) 완제의약품 불순물 지침은 주성분과 부형제의 반응 산물도 엄연한 유연물질·분해산물로 규제합니다. 액제 제형 변경 시 부형제 부가물 동정·규격화가 필수 심사 포인트입니다.',
        en: 'Under ICH Q3B(R2), API-excipient reaction adducts are regulated drug-product impurities requiring identification, qualification, and control in liquid dosage forms.'
      }
    },
    literatureEvidence: {
      artifactRuleId: 'CG387_283',
      goldenPairId: 'CG387_283',
      citations: ['PMID: 20627436', 'DOI: 10.1016/j.jpba.2010.05.001'],
      keyMetric: { ko: 'Δm/z +164.0685 Da (소르비톨 에스터) · +74.0368 Da (글리세롤 에스터)', en: 'Δm/z +164.0685 Da (Sorbitol ester) · +74.0368 Da (Glycerol ester)' },
      summary: {
        ko: '세티리진 액제·시럽 보관 중 주성분 카복실산이 부형제 소르비톨·글리세롤과 쉽게 반응해 모노에스터 부가물을 형성한다는 실증 보고(PMID: 20627436). 염소 3:1 동위원소 패턴과 m/z 201.05 공통 단편, -164.07/-74.04 Da 중성 손실로 확정.',
        en: 'Demonstrated in commercial Cetirizine oral liquids where the carboxylic acid readily esterifies with sorbitol and glycerol excipients (PMID: 20627436), confirmed by 37Cl M+2 retention, shared m/z 201.05 fragment, and -164.07/-74.04 Da losses.'
      },
      qcTip: {
        ko: '시럽·액제 안정성 시험에서 주성분보다 +74 Da(글리세롤), +58 Da(프로필렌글리콜), +164 Da(소르비톨) 무거운 피크가 여러 개 묶음으로 자란다면, 가장 먼저 카복실산-부형제 에스터 부가물과 보존제(메틸파라벤) 공용출을 의심하세요.',
        en: 'Clusters of late-eluting peaks at +58 Da (propylene glycol), +74 Da (glycerol), or +164 Da (sorbitol) in oral syrups strongly signal carboxylic-acid excipient monoesters.'
      }
    },
    explanation: {
      ko: '미지 피크 U-S22는 세티리진(389.1626) 대비 정확히 +164.0685 Da(+C6H12O5, 소르비톨 축합) 무겁고, 염소(37Cl) M+2 패턴을 유지하며, MS2에서 소르비톨 잔기를 잃고 온전한 세티리진(389.1626)과 m/z 201.0466을 재생합니다. 무당 대조군에서 사라지므로 시럽 부형제 소르비톨 모노에스터 부가물이며, 처방 폴리올 저감 및 pH 최적화가 정답입니다.',
      en: 'U-S22 is +164.0685 Da (+C6H12O5, sorbitol condensation) above Cetirizine (389.1626), retains the 37Cl M+2 signature, regenerates intact Cetirizine (389.1626) and m/z 201.0466 in MS2, and disappears in the polyol-free control. Optimizing syrup pH and polyol levels is the CAPA.'
    }
  },

  // --- Case S2-3: Sartan Synthesis Red Alert (AZBT, ICH M7 Class 2, PMID: 34365191) ---
  {
    id: 'case-s2-03',
    season: 2,
    code: 'S2-3',
    difficulty: 'medium',
    apiRt: 6.4,
    diluentInfo: {
      defaultLabel: { ko: 'MeCN / H2O (표준 시험법)', en: 'MeCN / H2O (Standard Method)' },
      altLabel: { ko: '비메탄올·냉장 대조군 (불변)', en: 'Non-MeOH / Chilled Control (Unchanged)' }
    },
    title: {
      ko: '사르탄 합성 공정의 숨은 적색경보 (AZBT · ICH M7)',
      en: 'Hidden Red Alert in Sartan Synthesis (AZBT · ICH M7)'
    },
    subtitle: {
      ko: '시즌 2 · 발사르탄 0.06%(600 ppm) 미량 피크의 치명적 함정 (RRT 0.72)',
      en: 'Season 2 · Deadly 0.06% (600 ppm) Trace Peak Trap in Valsartan (RRT 0.72)'
    },
    briefing: {
      ko: '혈압약 발사르탄(사르탄계 API) 출하 배치에서 RRT 0.72(4.61 min)에 면적백분율 0.06%(600 ppm) 미량 피크가 검출됐습니다. 일반 유연물질 동정 기준(0.10%) 미만이라 통과시켜도 될까요? 테트라졸 고리 합성·아지드 소광 공정 기록과 MS2(-HN3, -43.02 Da)를 분석해 변이원성 불순물(ICH M7 Class 2)을 가려내세요.',
      en: 'A commercial Valsartan batch shows a 0.06% (600 ppm) peak at RRT 0.72 (4.61 min)—below the standard 0.10% ICH Q3A identification threshold. Safe to release? Check the tetrazole/azide process log and CID MS2 (-HN3, -43.02 Da) to catch an ICH M7 Class 2 mutagen before a global recall.'
    },
    api: {
      name: { ko: '발사르탄 (Valsartan · ARB 사르탄계 API)', en: 'Valsartan (ARB Sartan API)' },
      formula: 'C24H29N5O3',
      structureId: 's2_03_api'
    },
    batchLog: {
      ko: [
        '합성 공정 이력: 시아노-비페닐 중간체 + 아지드화나트륨(NaN3)으로 테트라졸 고리 형성 후 아지드 소광(Quenching) 단계 수행',
        '원료 잔류 단서: 앞 단계 브로모메틸 비페닐 중간체(0.15%)가 미량 잔류한 상태에서 과량 NaN3와 부반응 가능성 확인',
        '규제 기준 함정: 일반 불순물 기준(ICH Q3A 0.10%) 미만인 0.06%(600 ppm)이나, 발사르탄 최대 1일 복용량(320 mg) 기준 변이원성 불순물 허용한계(TTC 1.5 µg/day)는 단 4.69 ppm(0.00047%)!',
        'MS1/MS2 단서: 저분자량 [M+H]+ = 278.1149(Δ -158.1194 Da, 질소 규칙상 홀수 중성질량 277.1076 = 홀수 질소 N7), MS2에서 -28.0061 Da(-N2) 및 아지도기 특유 -43.0170 Da(-HN3) 탈락'
      ],
      en: [
        'Process History: Tetrazole ring formation from cyano-biphenyl intermediate with NaN3 followed by azide quenching',
        'Carry-Over Clue: Trace bromomethyl-biphenyl intermediate (0.15%) persisted into the NaN3 step, enabling nucleophilic azidation',
        'Regulatory Trap: 0.06% (600 ppm) is below ICH Q3A 0.10%, but for Valsartan (320 mg/day max dose), the ICH M7 TTC limit (1.5 µg/day) is only 4.69 ppm (0.00047%)—over 120× above limit!',
        'MS1/MS2 Clue: [M+H]+ = 278.1149 (Δ -158.1194 Da, odd neutral mass 277.1076 = odd N count = N7!), CID loses -28.0061 Da (-N2) and diagnostic -43.0170 Da (-HN3 azide loss)'
      ]
    },
    peaks: [
      {
        id: 'unk',
        role: 'unknown',
        label: { ko: '미지 피크 U-S23 (600 ppm)', en: 'Unknown U-S23 (600 ppm)' },
        rt: 4.61,
        areaPct: 0.06,
        uvHeight: 24,
        ticHeight: 28,
        diluentAltUvHeight: 24,
        width: 0.11,
        formula: 'C14H11N7',
        cidMidpoint: 20,
        ms2Fragments: [
          { formula: 'C14H12N5', label: '[M+H-N2]+', annotation: { ko: '-28.0061 Da (아지도/테트라졸 N2 탈락)', en: '-28.0061 Da (N2 loss from azide/tetrazole)' }, onsetEv: 11, optEv: 22, relWeight: 88 },
          { formula: 'C14H11N4', label: '[M+H-HN3]+', annotation: { ko: '-43.0170 Da (아지도메틸 특유 -HN3 탈락)', en: '-43.0170 Da (diagnostic azidomethyl -HN3 loss)' }, onsetEv: 13, optEv: 26, relWeight: 100 },
          { formula: 'C14H11N2', label: 'm/z 207.0917', annotation: { ko: '-71.0232 Da (-HN3 -N2 공통 비페닐 모핵)', en: '-71.0232 Da (-HN3 -N2 shared biphenyl core)' }, onsetEv: 18, optEv: 34, relWeight: 78 }
        ]
      },
      {
        id: 'api',
        role: 'api',
        label: { ko: '발사르탄 API', en: 'Valsartan API' },
        rt: 6.4,
        areaPct: 99.94,
        uvHeight: 92,
        ticHeight: 90,
        diluentAltUvHeight: 92,
        width: 0.12,
        formula: 'C24H29N5O3',
        cidMidpoint: 25,
        ms2Fragments: [
          { formula: 'C18H21N4', label: 'm/z 293.1761', annotation: { ko: '발레릴-카복실 측쇄 절단 조각', en: 'Valeryl-carboxyl cleavage' }, onsetEv: 14, optEv: 28, relWeight: 74 },
          { formula: 'C14H11N4', label: 'm/z 235.0978', annotation: { ko: '비페닐-테트라졸 메틸 양이온', en: 'Biphenyl-tetrazole methyl cation' }, onsetEv: 16, optEv: 30, relWeight: 98 },
          { formula: 'C14H11N2', label: 'm/z 207.0917', annotation: { ko: '공통 테트라졸 -N2 비페닐 모핵', en: 'Shared tetrazole -N2 biphenyl core' }, onsetEv: 20, optEv: 36, relWeight: 92 }
        ]
      }
    ],
    suspects: [
      {
        id: 's1',
        name: { ko: 'AZBT (아지도메틸 비페닐 테트라졸 · ICH M7 Class 2)', en: 'AZBT (Azidomethyl Biphenyl Tetrazole · ICH M7 Class 2)' },
        formula: 'C14H11N7',
        structureId: 's2_03_azbt',
        hint: { ko: '[M+H]+ 278.1149 (홀수 중성질량=N7), MS2 -43.017 Da(-HN3) · Ames 양성 변이원', en: '[M+H]+ 278.1149 (odd neutral mass = 7 N), MS2 -43.017 Da (-HN3) · Ames+ mutagen' }
      },
      {
        id: 's2',
        name: { ko: '4′-하이드록시메틸 비페닐 테트라졸', en: '4′-Hydroxymethyl Biphenyl Tetrazole' },
        formula: 'C14H12N4O',
        structureId: 's2_03_ch2oh',
        hint: { ko: '[M+H]+ 253.1084 (-183.13 Da), 비변이원성 가수분해 부산물', en: '[M+H]+ 253.1084 (-183.13 Da), non-mutagenic hydrolytic side-product' }
      },
      {
        id: 's3',
        name: { ko: '4′-포르밀 비페닐 테트라졸', en: '4′-Formyl Biphenyl Tetrazole' },
        formula: 'C14H10N4O',
        structureId: 's2_03_cho',
        hint: { ko: '[M+H]+ 251.0927 (-185.14 Da), 알데하이드 산화 부산물', en: '[M+H]+ 251.0927 (-185.14 Da), aldehyde oxidation side-product' }
      },
      {
        id: 's4',
        name: { ko: '발사르탄 메틸 에스터', en: 'Valsartan Methyl Ester' },
        formula: 'C25H31N5O3',
        structureId: 's2_03_me_ester',
        hint: { ko: '[M+H]+ 450.2500 (+14.0157 Da), 희석액 에스터화 산물', en: '[M+H]+ 450.2500 (+14.0157 Da), diluent esterification artifact' }
      }
    ],
    pathways: [
      { id: 'p1', ko: '테트라졸 합성 공정에서 잔류 브로모메틸 비페닐 중간체와 아지드화나트륨(NaN3)이 부반응해 생성된 Ames 양성 아지도 불순물(AZBT · ICH M7 Class 2)', en: 'Side-reaction between residual bromomethyl-biphenyl intermediate and NaN3 during tetrazole synthesis forming Ames-positive AZBT (ICH M7 Class 2)' },
      { id: 'p2', ko: '시료 희석액의 메탄올 에스터화 반응 아티팩트', en: 'In-vial methanol esterification artifact during sample preparation' },
      { id: 'p3', ko: 'ICH Q3A 동정 기준(0.10%) 미만의 무해한 일반 공정 유연물질', en: 'Benign routine process impurity safely below ICH Q3A 0.10% limit' }
    ],
    capas: [
      { id: 'c1', ko: '일반 유연물질 기준(0.10%) 미만이므로 추가 조치 없이 배치 즉시 출하 승인', en: 'Release batch immediately since 0.06% is below the 0.10% ICH Q3A limit' },
      { id: 'c2', ko: '해당 배치 출하 보류(격리), 아지드 투입 전 브로모메틸 중간체 잔류 및 NaN3 소광 공정 제어, ppm 수준 LC-MS/MS TTC 규격(<= 4.69 ppm) 신설', en: 'Quarantine batch, control upstream bromomethyl residual & NaN3 quenching, and institute trace LC-MS/MS TTC specification (<= 4.69 ppm)' },
      { id: 'c3', ko: 'UV 검출 파장을 변경해 0.06% 피크 면적을 보고 한계(0.05%) 미만으로 낮춤', en: 'Shift UV detection wavelength so the 0.06% peak drops below 0.05% reporting threshold' }
    ],
    answer: { suspectId: 's1', pathwayId: 'p1', capaId: 'c2' },
    hints: [
      {
        ko: '[1단계 · 관찰 포인트] 비메탄올 대조군에서도 0.06% 피크가 그대로 남습니다(진짜 합성 불순물). 0.06%는 일반 기준(0.10%) 미만이지만, 600 ppm이라는 숫자와 아지드(NaN3) 공정 기록을 주목하세요!',
        en: '[Stage 1 · Observe] The 0.06% peak persists in the non-MeOH control (true synthetic impurity). Although below 0.10%, notice 600 ppm alongside NaN3 tetrazole chemistry!'
      },
      {
        ko: '[2단계 · Δm/z & MS2 단서] [M+H]+ = 278.1149(중성 277.1076, 질소 7개)이며, CID MS2에서 아지도(-N3) 특유의 -43.0170 Da(-HN3) 손실과 발사르탄 공통 비페닐 조각 m/z 207.0917이 검출됩니다.',
        en: '[Stage 2 · Δm/z & MS2] [M+H]+ = 278.1149 (odd neutral mass 277.1076 = 7 N atoms) shows diagnostic -43.0170 Da (-HN3 azide loss) and shared biphenyl core m/z 207.0917.'
      }
    ],
    cmcReport: {
      mechanism: {
        ko: '테트라졸계 사르탄(발사르탄·로사르탄·이르베사르탄 등) 합성 중 미반응 브로모메틸 비페닐 중간체가 과량의 아지드화나트륨(NaN3)과 치환 반응을 일으키면 아지도메틸 비페닐 테트라졸(AZBT)이 형성됩니다.',
        en: 'During tetrazole-sartan synthesis, carry-over of bromomethyl-biphenyl intermediate into excess NaN3 triggers nucleophilic substitution to form 5-(4′-(azidomethyl)-[1,1′-biphenyl]-2-yl)-1H-tetrazole (AZBT).'
      },
      prevention: {
        ko: '브로모메틸 중간체와 아지드 시약이 같은 단계에서 만나지 않도록 합성 순서와 정제·소광(Quenching) 공정을 재설계하고, ppb~ppm 감도의 LC-MS/MS(MRM) 전용 시험법으로 출하 전 AZBT를 검증해야 합니다.',
        en: 'Prevent co-existence of bromomethyl intermediates and azide reagents via step separation and quenching controls, and verify batches by trace LC-MS/MS prior to release.'
      },
      regulatory: {
        ko: 'AZBT는 박테리아 복귀돌연변이 시험(Ames 시험) 양성인 ICH M7 Class 2 변이원성 불순물입니다. 일반 ICH Q3A(0.10%)가 아니라 독성학적 우려 역치(TTC 1.5 µg/day) 기반 ppm 규격을 적용해야 하며, 기준 초과 출하 시 대규모 의약품 회수 대상이 됩니다.',
        en: 'AZBT is an Ames-positive ICH M7 Class 2 mutagenic impurity. It cannot be controlled at ICH Q3A 0.10%—it requires ppm-level TTC (1.5 µg/day) control to prevent mandatory recalls.'
      }
    },
    literatureEvidence: {
      artifactRuleId: 'CG387_008',
      goldenPairId: 'CG387_008',
      citations: ['PMID: 34365191', 'EMA/FDA Sartan Azido Alert (ICH M7 Class 2)'],
      keyMetric: { ko: 'AZBT [M+H]+ 278.1149 (Δ -158.1194 Da) · 600 ppm vs TTC 4.69 ppm (128× 초과)', en: 'AZBT [M+H]+ 278.1149 (Δ -158.1194 Da) · 600 ppm vs 4.69 ppm TTC (128× over)' },
      summary: {
        ko: '2021년 유럽(EMA)·미국(FDA)·한국(MFDS)에서 다수 사르탄 혈압약 회수를 촉발한 AZBT(PMID: 34365191). Ames 양성 ICH M7 Class 2 변이원성 불순물로, 일반 % 단위 HPLC가 아닌 ppm 단위 TTC 관리가 필수.',
        en: 'AZBT (PMID: 34365191) triggered global sartan recalls across EMA, FDA, and MFDS. Classified as an Ames-positive ICH M7 Class 2 mutagen requiring ppm-level TTC control.'
      },
      qcTip: {
        ko: '0.05%~0.09% 수준의 작은 피크라도 합성 공정에 아지드(NaN3), 설포네이트 에스터, 니트로소화 조건이 들어갔다면 절대 일반 Q3A 0.10% 기준으로 넘기지 말고 ICH M7 변이원성 여부와 TTC(ppm) 한계를 먼저 계산하세요.',
        en: 'Never waive a 0.05–0.09% peak under ICH Q3A when azides, alkylating sulfonates, or nitrosating agents appear in the synthesis—always compute its ICH M7 TTC limit in ppm first.'
      }
    },
    explanation: {
      ko: '0.06%(600 ppm) 피크 U-S23은 [M+H]+ = 278.1149(C14H11N7, 홀수 중성질량 277.1076)이며 CID MS2에서 아지도기(-N3) 특유의 -43.0170 Da(-HN3) 손실과 비페닐 테트라졸 공통 조각 m/z 207.0917을 보입니다. Ames 양성 ICH M7 Class 2 변이원성 불순물 AZBT가 TTC 한계(4.69 ppm)를 128배 넘겼으므로 즉시 격리 및 ppm LC-MS/MS 관리 구축이 정답입니다.',
      en: 'The 0.06% (600 ppm) peak matches AZBT (C14H11N7, [M+H]+ 278.1149) with diagnostic -43.0170 Da (-HN3) loss and shared m/z 207.0917 core. Because this Ames-positive ICH M7 Class 2 mutagen exceeds its 4.69 ppm TTC by 128×, quarantine and trace LC-MS/MS control are mandatory.'
    }
  },

  // --- Case S2-4: Ranitidine NDMA 100x Thermal Spike Mystery (PMID: 32779580) ---
  {
    id: 'case-s2-04',
    season: 2,
    code: 'S2-4',
    difficulty: 'medium',
    apiRt: 6.2,
    diluentInfo: {
      buttonPrefix: { ko: '시험법 대조', en: 'Method Control' },
      defaultLabel: { ko: '시험실 A: HS-GC-MS (110 °C 고온 기상 주입)', en: 'Lab A: HS-GC-MS (110 °C Heated Headspace)' },
      altLabel: { ko: '시험실 B: 저온 LC-MS/MS (25 °C)', en: 'Lab B: Cold LC-MS/MS (25 °C)' }
    },
    title: {
      ko: '라니티딘 NDMA 100배 폭증 미스터리 (PMID: 32779580)',
      en: 'The 100× Ranitidine NDMA Spike Mystery (PMID: 32779580)'
    },
    subtitle: {
      ko: '시즌 2 · 동일 배치인데 A시험실 34.2 ppm vs B시험실 <0.10 ppm (RRT 0.42)',
      en: 'Season 2 · Same Batch: Lab A 34.2 ppm vs Lab B <0.10 ppm (RRT 0.42)'
    },
    briefing: {
      ko: '동일한 라니티딘 정제 배치인데 시험실 A의 고온 기상 주입 가스크로마토그래피-질량분석(HS-GC-MS, 110 °C)에서는 발암성 니트로사민 NDMA가 기준치(0.32 ppm)의 100배를 넘는 34.2 ppm으로 폭증했고, 시험실 B의 저온 LC-MS/MS(25 °C)에서는 0.09 ppm 미만으로 나왔습니다. 어느 쪽이 진짜인지 판별해 억울한 오판정을 막으세요.',
      en: 'For the exact same Ranitidine batch, Lab A (heated HS-GC-MS at 110 °C) reported 34.2 ppm of carcinogenic NDMA (>100× the 0.32 ppm limit), while Lab B (ambient LC-MS/MS at 25 °C) found <0.09 ppm. Determine the root cause of the 100-fold discrepancy and lock in the valid test method.'
    },
    api: {
      name: { ko: '라니티딘 (Ranitidine · H2 수용체 길항제 API)', en: 'Ranitidine (H2-Receptor Antagonist API)' },
      formula: 'C13H22N4O3S',
      structureId: 's2_04_api'
    },
    batchLog: {
      ko: [
        '시험실 A (고온 HS-GC-MS): 헤드스페이스 오븐 110 °C / 주입구 가열 조건에서 NDMA 34.2 ppm 검출 (FDA 기준 0.32 ppm의 107배)',
        '시험실 B (저온 LC-MS/MS): 25 °C 냉각 수계 추출·저온 LC-MS/MS 분석 시 동일 배치에서 0.09 ppm (기준 이내, 피크 99% 이상 급감)',
        '화학 구조 단서: 라니티딘 한 분자 안에 디메틸아민기(-NMe2)와 니트로에텐기(-NO2)가 공존해 80~110 °C 가열 시 분석기 내부에서 자가 열분해로 NDMA가 폭발 생성됨',
        'MS1/MS2 단서: 미지 피크 [M+H]+ = 75.0553(C2H6N2O, Δ -240.0932 Da), FDA 표준 MRM 전이 75.0553 → 43.0291([CH3N2]+ 메틸디아조늄 정량 이온) 및 58.0525([C2H6N2]•+, -17.0027 Da •OH 라디칼 손실 정성 이온) 정확 일치'
      ],
      en: [
        'Lab A (Heated HS-GC-MS): 110 °C headspace oven / hot inlet yielded 34.2 ppm NDMA (107× FDA 0.32 ppm limit)',
        'Lab B (Cold LC-MS/MS): 25 °C cold aqueous extraction + LC-MS/MS on the identical batch yielded 0.09 ppm (>99% drop)',
        'Structural Clue: Ranitidine carries both dimethylamino (-NMe2) and nitroethene (-NO2) groups in one molecule, thermally pyrolyzing into NDMA at 80–110 °C inside the GC',
        'MS1/MS2 Clue: [M+H]+ = 75.0553 (C2H6N2O, Δ -240.0932 Da) matches FDA MRM transitions 75.0553 → 43.0291 ([CH3N2]+ methyldiazonium quantifier) and 58.0525 ([C2H6N2]•+, -17.0027 Da •OH radical loss qualifier)'
      ]
    },
    peaks: [
      {
        id: 'unk',
        role: 'unknown',
        label: { ko: '미지 피크 U-S24 (A실 34.2 ppm)', en: 'Unknown U-S24 (Lab A 34.2 ppm)' },
        rt: 2.6,
        areaPct: 0.34,
        uvHeight: 44,
        ticHeight: 54,
        diluentAltUvHeight: 1.2,
        width: 0.1,
        formula: 'C2H6N2O',
        cidMidpoint: 22,
        ms2Fragments: [
          { formula: 'C2H6N2', label: 'm/z 58.0525', annotation: { ko: '-17.0027 Da (•OH 히드록실 라디칼 손실, [C2H6N2]•+ 정성 이온 75→58)', en: '-17.0027 Da (•OH hydroxyl radical loss, [C2H6N2]•+ qualifier 75→58)' }, onsetEv: 12, optEv: 24, relWeight: 74 },
          { formula: 'C2H6N', label: 'm/z 44.0495', annotation: { ko: '-31.0058 Da (-HNO, 디메틸이미늄 이온)', en: '-31.0058 Da (-HNO, dimethyliminium ion)' }, onsetEv: 14, optEv: 28, relWeight: 62 },
          { formula: 'CH3N2', label: 'm/z 43.0291', annotation: { ko: '[CH3N2]+ 메틸디아조늄 정량 이온 (-32.0262 Da 재배열 손실)', en: '[CH3N2]+ methyldiazonium quantifier (-32.0262 Da rearrangement loss)' }, onsetEv: 13, optEv: 26, relWeight: 100 }
        ]
      },
      {
        id: 'api',
        role: 'api',
        label: { ko: '라니티딘 API', en: 'Ranitidine API' },
        rt: 6.2,
        areaPct: 99.66,
        uvHeight: 92,
        ticHeight: 90,
        diluentAltUvHeight: 92,
        width: 0.12,
        formula: 'C13H22N4O3S',
        cidMidpoint: 23,
        ms2Fragments: [
          { formula: 'C11H16N3O3S', label: '[M+H-HNMe2]+', annotation: { ko: '-45.0578 Da (디메틸아민 탈락)', en: '-45.0578 Da (dimethylamine loss)' }, onsetEv: 12, optEv: 25, relWeight: 90 },
          { formula: 'C5H10N3O2S', label: 'm/z 176.0488', annotation: { ko: '니트로에텐-티오에틸 핵심 조각', en: 'Nitroethene-thioethyl fragment' }, onsetEv: 15, optEv: 29, relWeight: 100 },
          { formula: 'C7H10NO', label: 'm/z 124.0757', annotation: { ko: '디메틸아미노메틸-푸란 양이온', en: 'Dimethylaminomethyl-furan cation' }, onsetEv: 18, optEv: 34, relWeight: 78 }
        ]
      }
    ],
    suspects: [
      {
        id: 's1',
        name: { ko: '잔류 용매 DMF (동중원소 간섭 후보)', en: 'Residual Solvent DMF (Isobaric Trap)' },
        formula: 'C3H7NO',
        structureId: 's2_04_dmf',
        hint: { ko: '[M+H]+ 74.0600 (15N-DMF만 75.0558 동중원소 간섭)', en: '[M+H]+ 74.0600 (only 15N-DMF interferes at 75.0558)' }
      },
      {
        id: 's2',
        name: { ko: 'NDMA (고온 HS-GC 열분해 위양성 아티팩트)', en: 'NDMA (High-Temp HS-GC Thermal Artifact)' },
        formula: 'C2H6N2O',
        structureId: 's2_04_ndma',
        hint: { ko: '[M+H]+ 75.0553 (Δ -240.0932 Da), MRM 75→43/58 · 저온 LC-MS에서 >99% 소실', en: '[M+H]+ 75.0553 (Δ -240.0932 Da), MRM 75→43/58 · drops >99% in cold LC-MS' }
      },
      {
        id: 's3',
        name: { ko: '라니티딘 S-옥사이드 (Ph. Eur. Imp. C)', en: 'Ranitidine S-Oxide (Ph. Eur. Imp. C)' },
        formula: 'C13H22N4O4S',
        structureId: 's2_04_soxide',
        hint: { ko: '+O (+15.9949 Da), 황(S) 산화 분해산물', en: '+O (+15.9949 Da), thioether S-oxidation degradant' }
      },
      {
        id: 's4',
        name: { ko: '푸란메탄올 유도체 (Ph. Eur. Imp. F)', en: 'Furanmethanol Analog (Ph. Eur. Imp. F)' },
        formula: 'C8H13NO2',
        structureId: 's2_04_impf',
        hint: { ko: '[M+H]+ 156.1019 (-159.0466 Da), 산성 가수분해 절단물', en: '[M+H]+ 156.1019 (-159.0466 Da), acid hydrolysis cleavage product' }
      }
    ],
    pathways: [
      { id: 'p1', ko: '고온 HS-GC-MS(110 °C) 가열 주입 중 라니티딘 주성분이 분석기 안에서 열분해돼 발생한 100배 이상 NDMA 위양성 아티팩트', en: '>100-fold false-positive NDMA artifact formed by in-instrument thermal pyrolysis of Ranitidine during 110 °C HS-GC-MS' },
      { id: 'p2', ko: '시험실 B의 LC-MS/MS 감도 부족으로 진짜 34.2 ppm NDMA를 놓친 위음성', en: 'False negative in Lab B LC-MS/MS missing genuine 34.2 ppm NDMA' },
      { id: 'p3', ko: '잔류 용매 DMF의 15N 동위원소가 NDMA로 잘못 찍힌 질량 간섭', en: 'Isobaric 15N-DMF solvent interference mimicking NDMA' }
    ],
    capas: [
      { id: 'c1', ko: '시험실 A의 34.2 ppm 결과만 근거로 즉시 전량 폐기하고 GC 오븐 온도를 130 °C로 상향', en: 'Destroy batch solely on Lab A 34.2 ppm result and raise GC oven temperature to 130 °C' },
      { id: 'c2', ko: '열민감성 라니티딘 시험에서 고온 HS-GC-MS를 폐기하고 FDA 권고 저온 전처리 LC-MS/MS(또는 LC-HRMS)를 공식 시험법으로 확정하며 보관 중 실온 안정성만 별도 추적', en: 'Replace heated HS-GC-MS with FDA-recommended cold-prep LC-MS/MS (or LC-HRMS) as the official method and separately monitor true ambient storage stability' },
      { id: 'c3', ko: 'UV 254 nm 면적백분율로만 NDMA를 정량하도록 시험법 간소화', en: 'Simplify NDMA assay to UV 254 nm area percent only' }
    ],
    answer: { suspectId: 's2', pathwayId: 'p1', capaId: 'c2' },
    hints: [
      {
        ko: '[1단계 · 관찰 포인트] 크로마토그램의 [희석액 대조: 시험실 B: 저온 LC-MS/MS (25 °C)] 칩을 켜세요. 110 °C에서 치솟던 U-S24 피크가 저온(25 °C)에서 99% 이상 주저앉습니다!',
        en: '[Stage 1 · Observe] Toggle [Lab B: Cold LC-MS/MS (25 °C)] on the chromatogram. The towering 110 °C peak collapses by >99% under ambient LC-MS/MS!'
      },
      {
        ko: '[2단계 · Δm/z & MS2 단서] [M+H]+ = 75.0553(NDMA, Δ -240.0932 Da)과 MS2 75→43.0291([CH3N2]+) 및 58.0525([C2H6N2]•+, •OH 라디칼 손실) 전이로 물질 자체는 NDMA가 맞지만, 110 °C 고온 분석기가 만든 열분해 위양성 아티팩트입니다.',
        en: '[Stage 2 · Δm/z & MS2] [M+H]+ = 75.0553 and MS2 75→43.0291 ([CH3N2]+) / 58.0525 ([C2H6N2]•+, •OH loss) confirm the molecule is NDMA, but the 100× spike was generated inside the 110 °C GC oven.'
      }
    ],
    cmcReport: {
      mechanism: {
        ko: '라니티딘 분자는 디메틸아미노기(-NMe2)와 니트로에텐기(-NO2)를 동시에 품고 있어, HS-GC-MS 오븐(80~110 °C)에서 가열하면 시료 속 진짜 함량보다 100배 이상 많은 NDMA가 측정 도중 열분해로 인공 생성됩니다(반면 실제 고체 장기보관 중에도 천천히 자가분해가 일어나므로 저온 정량 추적이 별도로 필요합니다).',
        en: 'Because Ranitidine contains both dimethylamino and nitroethene moieties, heating at 80–110 °C in HS-GC-MS pyrolyzes the API in situ into >100× artifactual NDMA—distinct from slow solid-state shelf degradation that must be measured cold.'
      },
      prevention: {
        ko: '니트로사민(NDMA·NDSRI) 시험법 개발 시 열불안정 원료에는 고온 GC를 금지하고, 저온 전처리 LC-MS/MS·LC-HRMS(R>=60,000) 및 아질산염 스캐빈저 첨가 대조군으로 분석 중 인공 생성(in situ nitrosation)이 0임을 입증해야 합니다.',
        en: 'For thermally labile APIs, ban heated GC-MS for nitrosamine testing; validate cold-prep LC-MS/MS or LC-HRMS (R>=60,000) with nitrite-scavenger spike controls to prove zero in situ formation.'
      },
      regulatory: {
        ko: 'FDA는 2019~2020년 라니티딘 조사 당시 사르탄용 고온 GC-MS 시험법이 위양성을 100배 부풀린다는 사실을 공식 발표(PMID: 32779580)하고 저온 LC-HRMS/LC-MS/MS 표준 시험법을 배포했습니다.',
        en: 'FDA formally warned that heated sartan GC-MS methods inflated Ranitidine NDMA >100-fold (PMID: 32779580) and published ambient LC-HRMS and LC-MS/MS methods.'
      }
    },
    literatureEvidence: {
      artifactRuleId: 'ART_004',
      goldenPairId: 'CG387_199',
      citations: ['PMID: 32779580', 'PMC10023554', 'PMC8817102'],
      keyMetric: { ko: 'NDMA [M+H]+ 75.0553 (Δ -240.0932 Da) · HS-GC 110 °C 100× 위양성 vs LC-MS 25 °C', en: 'NDMA [M+H]+ 75.0553 (Δ -240.0932 Da) · >100× HS-GC 110 °C artifact vs 25 °C LC-MS' },
      summary: {
        ko: 'HS-GC-MS 고온(80→110 °C) 주입 시 라니티딘 자체 열분해로 NDMA가 100배 이상 위양성 생성됨을 입증한 FDA·학계 핵심 문헌(PMID: 32779580 · PMC10023554 · PMC8817102). 저온 LC-MS/MS(MRM 75→43/58) 전환으로 분석 아티팩트와 실제 고체 보관 분해를 분리.',
        en: 'Key FDA and peer-reviewed evidence showing heated HS-GC-MS (80–110 °C) creates >100× false-positive NDMA from Ranitidine (PMID: 32779580; PMC10023554; PMC8817102), resolved by cold LC-MS/MS.'
      },
      qcTip: {
        ko: '니트로사민 OOS가 발생했을 때 가열 헤드스페이스 GC나 산성 전처리 열풍 건조 단계가 포함돼 있다면, 즉시 저온 LC-MS/MS와 중수소 표지 표준품(d6-NDMA) 회수율·스캐빈저 대조군으로 분석 중 인공 생성 여부를 먼저 교차 검증하세요.',
        en: 'Before declaring a nitrosamine OOS from heated GC or warm acidic prep, cross-verify with cold LC-MS/MS, d6-NDMA internal standard, and a nitrite-scavenger control.'
      }
    },
    explanation: {
      ko: '미지 피크 U-S24는 [M+H]+ = 75.0553과 FDA MRM 전이(75→43.0291 메틸디아조늄, 58.0525 •OH 라디칼 손실)로 NDMA임이 확실하지만, 시험실 B의 저온 LC-MS/MS(25 °C)에서 99% 이상 급감합니다. 110 °C HS-GC-MS 가열에 의한 라니티딘 열분해 위양성 아티팩트이므로 고온 GC를 폐기하고 저온 LC-MS/MS 공식 시험법을 확정하는 것이 정답입니다.',
      en: 'U-S24 is confirmed as NDMA ([M+H]+ 75.0553; FDA transitions 75→43.0291 methyldiazonium & 58.0525 •OH radical loss), yet drops >99% under cold 25 °C LC-MS/MS. The 100× jump was thermal pyrolysis in the 110 °C HS-GC-MS; adopting cold LC-MS/MS is the right CAPA.'
    }
  },

  // --- Case S2-5: Vanishing N-Oxide & Ion-Source Trickery (-15.9949 Da IS-CID, Sorafenib DP-5) ---
  {
    id: 'case-s2-05',
    season: 2,
    code: 'S2-5',
    difficulty: 'hard',
    apiRt: 6.8,
    diluentInfo: {
      buttonPrefix: { ko: '이온원 대조', en: 'Source Control' },
      defaultLabel: { ko: '저콘전압 ESI (15V · 온전한 N-옥사이드 포착)', en: 'Low Cone Voltage ESI (15V · Intact N-Oxide)' },
      altLabel: { ko: '고콘전압 60V (IS-CID -15.995 Da 탈산소)', en: 'High Cone 60V (IS-CID -15.995 Da Loss)' }
    },
    title: {
      ko: '사라진 N-oxide와 이온원의 속임수 (-16.00 Da IS-CID)',
      en: 'The Vanishing N-Oxide & Ion-Source Trick (-16.00 Da IS-CID)'
    },
    subtitle: {
      ko: '시즌 2 · 소라페닙 산화 스트레스 RRT 0.78 별도 피크의 MS 위음성 함정',
      en: 'Season 2 · Sorafenib Oxidative Stress RRT 0.78 Peak Masquerading as API in MS'
    },
    briefing: {
      ko: '항암제 소라페닙(Sorafenib) 과산화수소 산화 스트레스 시험에서 UV 크로마토그램 RRT 0.78(5.30 min)에 분명히 분리된 0.42% 피크가 떴습니다. 그런데 일상 고콘전압(60 V) ESI-MS에서는 주성분 소라페닙과 똑같은 m/z 465.0936으로 찍혀 "주성분 끌림(Tail)"으로 오해받았습니다! 저콘전압 MS1(+15.9949 Da)과 초저에너지 CID MS2(-15.9949 Da 탈산소화)로 이온원 내 충돌 탈산소화(IS-CID) 함정을 파헤치세요.',
      en: 'Under H2O2 oxidative stress of Sorafenib, UV cleanly resolves a 0.42% peak at RRT 0.78 (5.30 min). Yet routine high-cone (60 V) ESI-MS shows m/z 465.0936—identical to parent Sorafenib—tricking analysts into calling it API carryover! Inspect the low-cone MS1 (+15.9949 Da) and low-energy CID MS2 (-15.9949 Da deoxygenation) to expose In-Source CID.'
    },
    api: {
      name: { ko: '소라페닙 (Sorafenib · 표적항암제 TKI API)', en: 'Sorafenib (Targeted TKI API)' },
      formula: 'C21H16ClF3N4O3',
      structureId: 's2_05_api'
    },
    batchLog: {
      ko: [
        '스트레스 조건: 3% H2O2 산화 강제분해 시험, RP-C18에서 API(RT 6.80 min)보다 훨씬 극성인 앞쪽 RT 5.30 min(RRT 0.78)에 0.42% 독립 피크 생성',
        '이온원 함정(IS-CID): 일반 고콘전압(60 V, 350 °C) ESI-MS에서는 이온원 내부 충돌로 산소 1개(-15.9949 Da)가 떨어져 나가 주성분과 똑같은 m/z 465.0936만 검출(위음성 착시!)',
        '저콘전압 재측정(15 V): 이온원 에너지를 낮추자 비로소 온전한 [M+H]+ = 481.0885(Δ +15.9949 Da, +O)가 출현하며 염소(37Cl) M+2(~35.7%) 유지 확인',
        'CID MS2 단서: 불과 10~15 eV의 아주 약한 충돌 에너지에서도 -15.9949 Da(-O) 탈산소화가 폭발적으로 일어나 m/z 465.0936(소라페닙 이온)과 286.0822(N-옥사이드 피콜린아미드 조각) 생성'
      ],
      en: [
        'Stress Test: 3% H2O2 oxidative stress generated a 0.42% polar peak cleanly separated at RT 5.30 min (RRT 0.78) ahead of API (6.80 min)',
        'Ion-Source Trap (IS-CID): Routine high cone voltage (60 V, 350 °C) strips -15.9949 Da (-O) inside the ESI source, making the peak appear at parent m/z 465.0936 (false negative!)',
        'Low-Cone Re-Run (15 V): Lowering cone voltage reveals intact [M+H]+ = 481.0885 (Δ +15.9949 Da, +O) with intact 37Cl M+2 (~35.7%)',
        'CID MS2 Clue: Even at gentle 10–15 eV, rapid -15.9949 Da (-O) deoxygenation produces intense m/z 465.0936 alongside N-oxide picolinamide fragment m/z 286.0822'
      ]
    },
    peaks: [
      {
        id: 'unk',
        role: 'unknown',
        label: { ko: '미지 피크 U-S25 (DP-5)', en: 'Unknown U-S25 (DP-5)' },
        rt: 5.3,
        areaPct: 0.42,
        uvHeight: 34,
        ticHeight: 38,
        diluentAltUvHeight: 8,
        width: 0.11,
        formula: 'C21H16ClF3N4O4',
        cidMidpoint: 16,
        cidSlope: 0.25,
        ms2Fragments: [
          { formula: 'C21H17ClF3N4O3', label: '[M+H-O]+ (IS-CID)', annotation: { ko: '-15.9949 Da (-O 이온원 탈산소화 → 소라페닙 m/z 465.0936!)', en: '-15.9949 Da (-O IS-CID deoxygenation → Sorafenib m/z 465.0936!)' }, onsetEv: 8, optEv: 18, relWeight: 100 },
          { formula: 'C14H12N3O4', label: 'm/z 286.0822', annotation: { ko: '피리딘 N-옥사이드 이소시아네이트 조각', en: 'Pyridine N-oxide isocyanate fragment' }, onsetEv: 14, optEv: 26, relWeight: 72 },
          { formula: 'C14H12N3O3', label: 'm/z 270.0873', annotation: { ko: '탈산소화 이소시아네이트 조각 (-O -아닐린)', en: 'Deoxygenated isocyanate (-O -aniline)' }, onsetEv: 18, optEv: 32, relWeight: 82 },
          { formula: 'C14H10N3O2', label: 'm/z 252.0768', annotation: { ko: '공통 소라페닙 핵심 조각', en: 'Shared Sorafenib core fragment' }, onsetEv: 22, optEv: 38, relWeight: 68 }
        ]
      },
      {
        id: 'api',
        role: 'api',
        label: { ko: '소라페닙 API', en: 'Sorafenib API' },
        rt: 6.8,
        areaPct: 99.58,
        uvHeight: 92,
        ticHeight: 90,
        diluentAltUvHeight: 92,
        width: 0.12,
        formula: 'C21H16ClF3N4O3',
        cidMidpoint: 27,
        ms2Fragments: [
          { formula: 'C14H12N3O3', label: 'm/z 270.0873', annotation: { ko: '-195.0063 Da (클로로-CF3-아닐린 탈락)', en: '-195.0063 Da (chloro-CF3-aniline loss)' }, onsetEv: 15, optEv: 29, relWeight: 94 },
          { formula: 'C14H10N3O2', label: 'm/z 252.0768', annotation: { ko: '소라페닙 대표 정량 이온 (-H2O)', en: 'Classic Sorafenib quantifier ion (-H2O)' }, onsetEv: 18, optEv: 34, relWeight: 100 },
          { formula: 'C13H14N3O2', label: 'm/z 244.1081', annotation: { ko: '아미노페녹시-피콜린아미드 조각', en: 'Aminophenoxy-picolinamide ion' }, onsetEv: 16, optEv: 31, relWeight: 64 }
        ]
      }
    ],
    suspects: [
      {
        id: 's1',
        name: { ko: '소라페닙 N-탈메틸 불순물', en: 'Desmethyl Sorafenib' },
        formula: 'C20H14ClF3N4O3',
        structureId: 's2_05_desmethyl',
        hint: { ko: '-CH2 (-14.0157 Da), N-메틸 피콜린아미드 탈메틸', en: '-CH2 (-14.0157 Da), picolinamide N-demethylation' }
      },
      {
        id: 's2',
        name: { ko: '소라페닙 탈염소 불순물', en: 'Deschloro Sorafenib' },
        formula: 'C21H17F3N4O3',
        structureId: 's2_05_deschloro',
        hint: { ko: '-Cl + H (-33.9610 Da), 3:1 염소 M+2 패턴 소실', en: '-Cl + H (-33.9610 Da), loses 3:1 Cl M+2 pattern' }
      },
      {
        id: 's3',
        name: { ko: '소라페닙 피리딘 N-옥사이드 (DP-5 · IS-CID -15.995 Da)', en: 'Sorafenib Pyridine N-Oxide (DP-5 · IS-CID -15.995 Da)' },
        formula: 'C21H16ClF3N4O4',
        structureId: 's2_05_noxide',
        hint: { ko: '온전 [M+H]+ 481.0885 (+15.995 Da), 고콘전압/저에너지 CID에서 -15.995 Da(-O) 탈산소 → 465.0936 착시!', en: 'Intact 481.0885 (+15.995 Da), loses -15.995 Da (-O) by IS-CID → mimics 465.0936!' }
      },
      {
        id: 's4',
        name: { ko: '소라페닙 카복실산 가수분해물', en: 'Sorafenib Carboxylic Acid Degradant' },
        formula: 'C20H13ClF3N3O4',
        structureId: 's2_05_acid',
        hint: { ko: '-NHCH3 + OH (-13.0316 Da), 아미드 가수분해', en: '-NHCH3 + OH (-13.0316 Da), amide hydrolysis' }
      }
    ],
    pathways: [
      { id: 'p1', ko: '산화 스트레스에서 생성된 피리딘 N-옥사이드(DP-5)가 고온·고콘전압 ESI 이온원 내 충돌 탈산소화(IS-CID, -15.9949 Da)를 겪어 주성분 질량(465.09)으로 위음성화된 현상', en: 'Oxidative pyridine N-oxide (DP-5) undergoing In-Source CID deoxygenation (-15.9949 Da) at high cone voltage, masquerading as parent m/z 465.09' },
      { id: 'p2', ko: '컬럼 과부하로 주성분 소라페닙 피크가 둘로 갈라진 크로마토그래피 스플릿 아티팩트', en: 'Column-overload split peak of parent Sorafenib itself' },
      { id: 'p3', ko: '촉매 환원 중 발생한 방향족 탈염소화 불순물(-33.961 Da)', en: 'Catalytic protodechlorination impurity (-33.961 Da)' }
    ],
    capas: [
      { id: 'c1', ko: 'MS 질량이 465.09로 같으므로 RRT 0.78 피크를 주성분 면적에 합산해 불순물 0%로 보고', en: 'Sum the RRT 0.78 peak into parent API area since high-cone MS shows m/z 465.09' },
      { id: 'c2', ko: 'LC 머무름시간(RRT 0.78) 분리를 유지한 채 ESI 콘 전압(15 V)과 이온원 온도를 낮춰 온전한 N-옥사이드(481.09)를 동정·정량하고, 제형·포장 산화 방지(질소 치환·과산화물 관리) 적용', en: 'Preserve LC separation (RRT 0.78), lower ESI cone voltage (15 V) & source temp to detect intact N-oxide (481.09), and tighten oxidative packaging/excipient peroxide control' },
      { id: 'c3', ko: '충돌 에너지를 45 eV까지 높여 481.09 이온을 완전히 제거', en: 'Raise collision energy to 45 eV to eliminate the m/z 481.09 ion' }
    ],
    answer: { suspectId: 's3', pathwayId: 'p1', capaId: 'c2' },
    hints: [
      {
        ko: '[1단계 · 관찰 포인트] UV 크로마토그램에서 U-S25(RRT 0.78)는 주성분(RRT 1.00)과 완전히 분리돼 있습니다. [희석액 대조: 고콘전압 60V]를 켜면 온전한 N-옥사이드 이온(481.09) 신호가 이온원 탈산소화로 급감함을 볼 수 있습니다.',
        en: '[Stage 1 · Observe] U-S25 (RRT 0.78) is fully resolved from API (RRT 1.00) in UV. Toggle [High Cone 60V] to see intact N-oxide signal collapse under IS-CID deoxygenation.'
      },
      {
        ko: '[2단계 · Δm/z & MS2 단서] 우측 [CID MS/MS 단편화] 탭에서 에너지를 최저 10 eV로 내려도 481.0885에서 정확히 -15.9949 Da(-O)가 떨어져 주성분 질량 465.0936이 강하게 찍히는 피리딘 N-옥사이드(DP-5) 특성이 확인됩니다.',
        en: '[Stage 2 · Δm/z & MS2] In [CID MS/MS], even at 10 eV, precursor 481.0885 rapidly loses -15.9949 Da (-O) to yield parent m/z 465.0936—the textbook pyridine N-oxide IS-CID signature.'
      }
    ],
    cmcReport: {
      mechanism: {
        ko: '피리딘·3차 아민 N-옥사이드(N⁺–O⁻)의 배위 결합은 열·충돌에 매우 약해, 표준 ESI/APCI 고콘전압 이온원 안에서 -15.9949 Da(-O) 탈산소화(In-Source CID)가 일어나 모약물과 동일한 m/z를 만들어냅니다.',
        en: 'Weak N⁺–O⁻ bonds in pyridine and tertiary-amine N-oxides readily undergo thermal/collisional -15.9949 Da (-O) deoxygenation inside standard ESI/APCI sources (In-Source CID), mimicking the parent drug m/z.'
      },
      prevention: {
        ko: 'LC 머무름시간(RRT)이 다른데 MS 질량이 모약물과 똑같다면 이성질체뿐 아니라 N-옥사이드·글루쿠로나이드 등의 IS-CID 위음성을 반드시 의심해야 합니다. 저콘전압(10~20 V)·저온 이온원 조건과 UV/PDA 직교 검출로 온전한 분자이온을 확인하세요.',
        en: 'Whenever a chromatographically resolved peak shows the parent drug m/z, suspect IS-CID (N-oxides, fragile conjugates) in addition to isomers. Verify under soft low-cone (10–20 V) ESI conditions.'
      },
      regulatory: {
        ko: 'IS-CID 위음성으로 산화 분해산물(N-옥사이드)을 주성분과 혼동하거나 누락하면 ICH Q1A/Q3B 강제분해·질량수지(Mass Balance) 평가가 실패하고, SGLT2 저해제 이프라글리플로진 등 타 약물군에서도 이온원 내 분절(PMC10452759) 오동정 사례가 반복 보고됩니다.',
        en: 'Missing N-oxides due to IS-CID breaks ICH Q1A/Q3B forced-degradation mass balance; similar in-source fragmentation pitfalls (e.g., SGLT2 inhibitors, PMC10452759) require soft-ionization verification.'
      }
    },
    literatureEvidence: {
      artifactRuleId: 'ART_006',
      goldenPairId: 'CG387_137',
      citations: ['PMID: 31542419', 'PMC10452759'],
      keyMetric: { ko: 'IS-CID 탈산소화 -15.9949 Da (481.0885 → 465.0936) · RRT 0.78 분리', en: 'IS-CID Deoxygenation -15.9949 Da (481.0885 → 465.0936) · RRT 0.78' },
      summary: {
        ko: '소라페닙 산화 분해산물 DP-5(피리딘 N-옥사이드)가 이온원 탈산소화(-15.995 Da, IS-CID)로 모약물 이온을 생성해 위음성 함정을 유발함(PMID: 31542419). 이온원 내 분절 아티팩트 감별 원칙은 SGLT2 저해제 등 타 계열(PMC10452759)에도 동일 적용.',
        en: 'Sorafenib oxidative degradant DP-5 (pyridine N-oxide) undergoes -15.995 Da IS-CID deoxygenation into the parent ion (PMID: 31542419); analogous in-source fragmentation pitfalls are documented in SGLT2 inhibitors (PMC10452759).'
      },
      qcTip: {
        ko: 'RRT가 다른 피크인데 MS1이 주성분과 같은 m/z라면 콘 전압(Fragmentor/Declustering Potential)을 절반 이하로 확 낮춰 한 번 더 찍어보세요. +15.995 Da(N-옥사이드)가 불쑥 튀어나오면 100% IS-CID 함정입니다.',
        en: 'If an earlier-eluting peak displays the parent m/z, slash cone/fragmentor voltage by >50% and re-inject; a sudden +15.995 Da peak proves N-oxide IS-CID.'
      }
    },
    explanation: {
      ko: 'RRT 0.78에 명확히 분리된 U-S25는 저콘전압에서 [M+H]+ = 481.0885(+15.9949 Da, 염소 M+2 유지)이며, 약한 충돌 에너지에서도 -15.9949 Da(-O)가 즉시 탈락해 소라페닙 이온(465.0936)을 만드는 피리딘 N-옥사이드(DP-5)입니다. 고콘전압 IS-CID 위음성에 속지 말고 저콘전압 동정과 산화 방지 대책을 적용하는 것이 정답입니다.',
      en: 'Resolved at RRT 0.78, U-S25 shows intact [M+H]+ = 481.0885 (+15.9949 Da, 37Cl M+2 intact) under soft ESI and rapidly loses -15.9949 Da (-O) to mimic Sorafenib (465.0936). Identifying Sorafenib pyridine N-oxide via low-cone ESI and controlling oxidation is the CAPA.'
    }
  },

  // --- Case S2-6: 0.08% Area% Illusion (Ciprofloxacin Impurity E, RRF Correction Factor 6.7) ---
  {
    id: 'case-s2-06',
    season: 2,
    code: 'S2-6',
    difficulty: 'master',
    apiRt: 5.8,
    diluentInfo: {
      buttonPrefix: { ko: '정량 보정', en: 'RRF Correction' },
      defaultLabel: { ko: 'UV 278 nm 미보정 면적% (0.08% 착시)', en: 'Uncorrected UV 278 nm Area% (0.08% Illusion)' },
      altLabel: { ko: 'RRF 보정 (×6.7 → 실함량 0.54% OOS)', en: 'RRF Corrected (×6.7 → True 0.54% OOS)' }
    },
    title: {
      ko: '면적백분율 0.08%의 착시 (Ciprofloxacin Imp. E · RRF 6.7)',
      en: 'The 0.08% Area% Illusion (Ciprofloxacin Imp. E · RRF 6.7)'
    },
    subtitle: {
      ko: '시즌 2 · UV 278 nm 0.08%(적합 착시) × 보정계수 6.7 = 0.54% 규격 외 결과(OOS)!',
      en: 'Season 2 · UV 278 nm 0.08% (Apparent Pass) × CF 6.7 = 0.54% True OOS!'
    },
    briefing: {
      ko: '시프로플록사신 정제 출하시험(UV 278 nm)에서 RRT 0.62(3.60 min) 미지 피크의 미보정 면적백분율이 0.08%로 찍혀 규격(0.20% 이하) 이내처럼 보입니다. 하지만 TIC(MS/CAD)로 전환하거나 유럽약전(Ph. Eur. 0888) 보정계수(Correction Factor 6.7)를 적용하면 충격적인 진짜 함량이 드러납니다! Δm/z(-43.99 Da)와 반응계수 보정으로 숨은 규격 외 결과(OOS)를 적발하세요.',
      en: 'A Ciprofloxacin release chromatogram at UV 278 nm shows an unknown peak at RRT 0.62 (3.60 min) with an uncorrected area% of just 0.08%—seemingly well inside the 0.20% spec. Switch to TIC (MS/CAD) or apply the Ph. Eur. 0888 Correction Factor (6.7) to uncover a severe hidden OOS!'
    },
    api: {
      name: { ko: '시프로플록사신 (Ciprofloxacin · 플루오로퀴놀론 API)', en: 'Ciprofloxacin (Fluoroquinolone API)' },
      formula: 'C17H18FN3O3',
      structureId: 's2_06_api'
    },
    batchLog: {
      ko: [
        '공정서 시험법: 유럽약전 Ph. Eur. 0888 / USP 시프로플록사신 유연물질 시험 (UV 278 nm, Imp. E 규격 한계 NMT 0.20%)',
        '미보정 UV 착시: RRT 0.62 피크의 UV 278 nm 미보정 면적백분율 = 0.08% (단순 면적%만 보면 적합처럼 보임!)',
        '반응계수(RRF) 실측 계산: 3-카복실산(-COOH) 탈락으로 278 nm 발색단 흡광도가 1/6.7로 급감 → Ph. Eur. 0888 보정계수(CF) = 6.7 적용 시 실함량 = 0.08% × 6.7 = 0.536%(약 0.54%, 규격 0.20%의 2.7배 초과 OOS!)',
        'MS1/MS2 단서: API(332.1405) 대비 정확히 -43.9898 Da(-CO2, 탈카복실화)인 [M+H]+ = 288.1507(C16H18FN3O), TIC(MS/CAD) 신호는 UV 대비 5배 이상 증폭'
      ],
      en: [
        'Compendial Method: Ph. Eur. 0888 / USP Ciprofloxacin Related Substances (UV 278 nm, Imp. E limit NMT 0.20%)',
        'Uncorrected UV Illusion: Uncorrected UV 278 nm area% at RRT 0.62 = 0.08% (looks like an easy pass!)',
        'RRF Correction Math: Losing 3-COOH collapses 278 nm UV absorptivity by 6.7× → Applying Ph. Eur. 0888 Correction Factor 6.7 gives 0.08% × 6.7 = 0.536% (~0.54%, 2.7× over 0.20% OOS!)',
        'MS1/MS2 Clue: Exact -43.9898 Da (-CO2 decarboxylation) from API (332.1405) to [M+H]+ = 288.1507 (C16H18FN3O); TIC/CAD signal jumps >5× over UV'
      ]
    },
    peaks: [
      {
        id: 'unk',
        role: 'unknown',
        label: { ko: '미지 피크 U-S26 (UV 0.08% → 보정 0.54%)', en: 'Unknown U-S26 (UV 0.08% → Corr. 0.54%)' },
        rt: 3.6,
        areaPct: 0.08,
        uvHeight: 9,
        ticHeight: 52,
        diluentAltUvHeight: 58,
        width: 0.11,
        formula: 'C16H18FN3O',
        cidMidpoint: 27,
        ms2Fragments: [
          { formula: 'C14H14FN2O', label: 'm/z 245.1085', annotation: { ko: '-43.0422 Da (피페라진 고리 -C2H5N 절단)', en: '-43.0422 Da (piperazine -C2H5N cleavage)' }, onsetEv: 15, optEv: 30, relWeight: 100 },
          { formula: 'C13H12FN2O', label: 'm/z 231.0928', annotation: { ko: '-57.0578 Da (피페라진 -C3H7N 절단)', en: '-57.0578 Da (piperazine -C3H7N cleavage)' }, onsetEv: 18, optEv: 34, relWeight: 74 },
          { formula: 'C14H13N2O', label: 'm/z 225.1022', annotation: { ko: '-63.0484 Da (-C2H5N -HF 탈플루오로화)', en: '-63.0484 Da (-C2H5N -HF defluorination)' }, onsetEv: 22, optEv: 39, relWeight: 62 }
        ]
      },
      {
        id: 'api',
        role: 'api',
        label: { ko: '시프로플록사신 API', en: 'Ciprofloxacin API' },
        rt: 5.8,
        areaPct: 99.92,
        uvHeight: 92,
        ticHeight: 90,
        diluentAltUvHeight: 92,
        width: 0.12,
        formula: 'C17H18FN3O3',
        cidMidpoint: 25,
        ms2Fragments: [
          { formula: 'C17H17FN3O2', label: '[M+H-H2O]+', annotation: { ko: '-18.0106 Da (3-카복실산 탈수)', en: '-18.0106 Da (3-COOH dehydration)' }, onsetEv: 13, optEv: 26, relWeight: 82 },
          { formula: 'C16H19FN3O', label: '[M+H-CO2]+', annotation: { ko: '-43.9898 Da (탈카복실화 → Imp. E m/z 288.15)', en: '-43.9898 Da (decarboxylation → Imp. E m/z 288.15)' }, onsetEv: 16, optEv: 31, relWeight: 100 },
          { formula: 'C14H14FN2O', label: 'm/z 245.1085', annotation: { ko: '-CO2 -C2H5N 공통 퀴놀론 모핵', en: '-CO2 -C2H5N (shared core)' }, onsetEv: 20, optEv: 37, relWeight: 78 }
        ]
      }
    ],
    suspects: [
      {
        id: 's1',
        name: { ko: '시프로플록사신 불순물 C (에틸렌디아민 유도체)', en: 'Ciprofloxacin Impurity C (Ethylenediamine)' },
        formula: 'C15H16FN3O3',
        structureId: 's2_06_impc',
        hint: { ko: '-C2H2 (-26.0157 Da), 광분해 피페라진 개환 · CF 0.6', en: '-C2H2 (-26.0157 Da), photolytic ring cleavage · CF 0.6' }
      },
      {
        id: 's2',
        name: { ko: '시프로플록사신 불순물 B (탈플루오로 유도체)', en: 'Ciprofloxacin Impurity B (Desfluoro)' },
        formula: 'C17H19N3O3',
        structureId: 's2_06_impb',
        hint: { ko: '-F + H (-17.9906 Da), C-6 탈플루오로 · CF 0.7', en: '-F + H (-17.9906 Da), C-6 defluorination · CF 0.7' }
      },
      {
        id: 's3',
        name: { ko: 'N-니트로소 시프로플록사신 (NDSRI)', en: 'N-Nitroso-Ciprofloxacin (NDSRI)' },
        formula: 'C17H17FN4O4',
        structureId: 's2_06_nitroso',
        hint: { ko: '+NO - H (+28.9902 Da), 피페라진 2차 아민 니트로소화', en: '+NO - H (+28.9902 Da), piperazine nitrosation' }
      },
      {
        id: 's4',
        name: { ko: '시프로플록사신 불순물 E (탈카복실화 · CF 6.7 → 0.54% OOS)', en: 'Ciprofloxacin Impurity E (Decarboxylated · CF 6.7 → 0.54% OOS)' },
        formula: 'C16H18FN3O',
        structureId: 's2_06_impe',
        hint: { ko: '-CO2 (-43.9898 Da), UV 278 nm 감도 1/6.7 급감 · 0.08% × 6.7 = 0.54% OOS!', en: '-CO2 (-43.9898 Da), 6.7× weaker UV 278 nm · 0.08% × 6.7 = 0.54% OOS!' }
      }
    ],
    pathways: [
      { id: 'p1', ko: '열·산성 공정 중 퀴놀론 3-카복실산 탈카복실화(-CO2)로 생성된 불순물 E가 UV 278 nm 발색단 약화로 6.7배 과소평가되어 숨은 OOS(0.54%)를 일으킨 정량 착시', en: 'Decarboxylated Impurity E (-CO2) formed under thermal/acid stress, underestimated 6.7-fold at UV 278 nm (true 0.54% OOS) due to chromophore loss' },
      { id: 'p2', ko: 'UV 278 nm에서 0.08%이므로 실제 함량도 규격(0.20%) 이내인 경미한 광분해 피크', en: 'Minor photolytic peak safely within the 0.20% limit at 0.08% uncorrected area%' },
      { id: 'p3', ko: '부형제 아질산염에 의한 N-니트로소 시프로플록사신(NDSRI) 생성', en: 'N-Nitroso-ciprofloxacin formation from excipient nitrites' }
    ],
    capas: [
      { id: 'c1', ko: '미보정 UV 면적백분율(0.08%) 기준으로 규격 적합 판정 후 출하 승인', en: 'Approve batch release based on uncorrected 0.08% UV area%' },
      { id: 'c2', ko: '해당 배치 규격 일탈(OOS 0.54%) 개시·격리, 크로마토그래피 데이터 시스템(CDS)에 Ph. Eur. 0888 보정계수(CF 6.7) 자동 적용 및 표준품·직교 검출(CAD/MS)로 교차 검증', en: 'Initiate OOS (0.54%) quarantine, lock Ph. Eur. 0888 Correction Factor (6.7) into CDS calculation templates, and cross-verify via reference standard / CAD-MS' },
      { id: 'c3', ko: '시료 주입량을 1/2로 줄여 UV 피크 면적을 보고 한계 미만으로 숨김', en: 'Halve injection volume to drop the UV peak below reporting threshold' }
    ],
    answer: { suspectId: 's4', pathwayId: 'p1', capaId: 'c2' },
    hints: [
      {
        ko: '[1단계 · 관찰 포인트] 크로마토그램 상단에서 [TIC (MS/CAD)] 또는 [희석액 대조: RRF 보정 (×6.7)]을 눌러보세요! UV 278 nm에서 작아 보이던 0.08% 피크가 6.7배(0.54% OOS)로 치솟습니다.',
        en: '[Stage 1 · Observe] Click [TIC (MS/CAD)] or toggle [RRF Corrected (×6.7)]! The tiny 0.08% UV peak surges 6.7-fold into a 0.54% OOS!'
      },
      {
        ko: '[2단계 · Δm/z & MS2 단서] Δm/z = -43.9898 Da(-CO2, 탈카복실화)는 시프로플록사신 불순물 E(C16H18FN3O)이며, 0.08% × 보정계수 6.7 = 0.536%(약 0.54%)로 규격(0.20%)을 크게 초과합니다.',
        en: '[Stage 2 · Δm/z & MS2] Δm/z = -43.9898 Da (-CO2 decarboxylation) pinpoints Ciprofloxacin Impurity E (C16H18FN3O), where 0.08% × CF 6.7 = 0.536% (~0.54%), far exceeding the 0.20% limit.'
      }
    ],
    cmcReport: {
      mechanism: {
        ko: '시프로플록사신 3번 위치의 카복실산(-COOH)이 탈카복실화(-CO2, -43.9898 Da)되면 퀴놀론 4-옥소-3-카복실산 공액 발색단이 깨져 UV 278 nm 몰흡광계수가 주성분의 약 15%(RRF ≈ 0.149, 보정계수 6.7)로 급락합니다.',
        en: 'Decarboxylation (-CO2, -43.9898 Da) at C-3 disrupts the quinolone 4-oxo-3-carboxylic acid chromophore, dropping UV 278 nm molar absorptivity to ~15% of parent (RRF ≈ 0.149, Correction Factor 6.7).'
      },
      prevention: {
        ko: '발색단이 변하는 모든 알려진 불순물에는 표준품 기반 상대반응계수(RRF · Correction Factor)를 산출해 CDS 계산식에 잠금(Lock) 적용하고, 비발색 분해산물 누락을 막기 위해 CAD(하전입자검출기)·MS 직교 검출을 병행합니다.',
        en: 'Establish reference-standard RRF / Correction Factors for all chromophore-altered impurities, lock them into validated CDS templates, and verify mass balance with orthogonal CAD/MS.'
      },
      regulatory: {
        ko: '유럽약전(Ph. Eur. 0888) 및 ICH Q2(R2)는 RRF가 0.8~1.2 범위를 벗어나는 불순물에 보정계수 적용을 의무화합니다. Ciprofloxacin Imp. E에 보정계수 6.7을 빠뜨려 OOS 배치를 출하하면 중대한 GMP 데이터·정량 결함으로 지적됩니다.',
        en: 'Ph. Eur. 0888 and ICH Q2(R2) mandate response-factor correction whenever RRF falls outside 0.8–1.2. Releasing an OOS batch by omitting CF 6.7 for Impurity E is a critical GMP quantification failure.'
      }
    },
    literatureEvidence: {
      artifactRuleId: 'ART_008',
      goldenPairId: 'CG387_226',
      citations: ['Ph. Eur. 0888 (Imp. E CF 6.7)', 'PMC3750423 (PMID: 23899303)'],
      keyMetric: { ko: 'Δm/z -43.9898 Da (-CO2) · UV 0.08% × CF 6.7 = 0.536% (규격 0.20% 대비 OOS)', en: 'Δm/z -43.9898 Da (-CO2) · UV 0.08% × CF 6.7 = 0.536% (OOS vs 0.20% spec)' },
      summary: {
        ko: 'UV 면적백분율만 사용할 때 발색단 변화로 Ciprofloxacin Imp. E(278 nm 보정계수 6.7)가 극심하게 과소평가되는 대표적 정량 편향(Ph. Eur. 0888). 참고로 Imp. C는 광분해 에틸렌디아민 유도체(-26.016 Da, CF 0.6 · PMC3750423).',
        en: 'Classic UV response-factor bias where Ciprofloxacin Impurity E requires Correction Factor 6.7 at 278 nm (Ph. Eur. 0888), contrasted with photolytic Impurity C (-26.016 Da, CF 0.6; PMC3750423).'
      },
      qcTip: {
        ko: 'UV 크로마토그램에서 0.08%로 작아 보이는 피크라도 카복실산·방향족·공액 이중결합이 빠진 분해산물이라면 실제 함량이 수 배 이상일 수 있습니다. 공정서 보정계수(CF) 적용 여부와 CAD/ELSD·TIC 비교를 습관화하세요.',
        en: 'Never trust raw UV area% when a degradant loses a carboxylic acid, carbonyl, or aromatic conjugation—always verify compendial Correction Factors and compare against CAD/TIC.'
      }
    },
    explanation: {
      ko: '미지 피크 U-S26은 시프로플록사신(332.1405)에서 -43.9898 Da(-CO2)가 빠진 탈카복실화 불순물 E(C16H18FN3O, 288.1507)입니다. UV 278 nm 미보정 면적백분율은 0.08%로 적합처럼 보이지만, Ph. Eur. 0888 보정계수 6.7을 곱하면 0.536%(약 0.54%)로 규격(0.20%)을 크게 넘긴 OOS이므로 즉시 격리 및 CDS 보정계수 잠금이 정답입니다.',
      en: 'U-S26 is decarboxylated Ciprofloxacin Impurity E (-43.9898 Da, C16H18FN3O, [M+H]+ 288.1507). Although raw UV 278 nm area% reads 0.08%, applying Ph. Eur. 0888 Correction Factor 6.7 yields 0.536% (~0.54% OOS vs 0.20% limit). Quarantining the batch and locking CF 6.7 into CDS is the CAPA.'
    }
  }
];
const SEASON2_EPISODES = RAW_SEASON2_EPISODES.map(enrichCase);
const ALL_EPISODES = [...EPISODES, ...SEASON2_EPISODES];

// --- core/cases-season2-artifacts.js ---
// Season 2 · Artifact Forensics Pack (5 cases, S2-7..S2-11)
// Column bleed, septum siloxane, phthalate gradient ghost, autosampler carryover and
// acetonitrile amidine vs in-source adduct. Exact masses are recomputed from formulas by
// enrichCase; the published m/z values each case relies on are asserted in tests.

const RAW_ARTIFACT_EPISODES = [
  // --- Case S2-7: C18 stationary-phase bleed in a CAD/ESI method ---
  {
    id: 'case-s2-07',
    season: 2,
    code: 'S2-7',
    difficulty: 'medium',
    apiRt: 3.2,
    diluentInfo: {
      buttonPrefix: { ko: '컬럼 대조', en: 'Column Control' },
      defaultLabel: { ko: '사용 컬럼 (60 °C · 0.1% TFA, 1,400회 주입)', en: 'In-use Column (60 °C · 0.1% TFA, 1,400 injections)' },
      altLabel: { ko: '신품 컬럼 · 40 °C · 0.1% 포름산', en: 'New Column · 40 °C · 0.1% Formic Acid' }
    },
    title: {
      ko: '자외선에는 안 보이는 늦은 유령 (m/z 329.3234)',
      en: 'The Late Ghost That UV Cannot See (m/z 329.3234)'
    },
    subtitle: {
      ko: '시즌 2 · 트라넥삼산 CAD 시험 RRT 3.13 미지 피크 (CAD 0.21%)',
      en: 'Season 2 · Tranexamic Acid CAD Method Unknown at RRT 3.13 (CAD 0.21%)'
    },
    briefing: {
      ko: '발색단이 없는 트라넥삼산은 하전입자검출기(CAD)와 ESI(+) 질량분석으로 유연물질을 봅니다. 최근 3주 동안 기울기 후반 10.0 min에 CAD 0.21% 미지 피크가 점점 커졌고, 같은 위치가 공시료(블랭크) 기울기에도 보입니다. UV 210 nm에는 아무것도 없습니다. 원료의약품 불순물일까요, 시스템이 내놓은 무언가일까요?',
      en: 'Non-chromophoric tranexamic acid is profiled by CAD and ESI(+) MS. Over three weeks a late-gradient CAD peak at 10.0 min grew to 0.21%, and the same position shows up in blank gradients. UV 210 nm shows nothing. Is it a drug-substance impurity, or something the system itself is shedding?'
    },
    api: {
      name: { ko: '트라넥삼산 (Tranexamic acid · 항섬유소용해제)', en: 'Tranexamic Acid (Antifibrinolytic)' },
      formula: 'C8H15NO2',
      structureId: 's2_07_api'
    },
    batchLog: {
      ko: [
        '시험 조건: C18 실리카 컬럼(1.8 µm), 컬럼 온도 60 °C, 0.1% TFA(pH 약 2) / MeCN 기울기, CAD + ESI(+) 동시 검출',
        '컬럼 이력: 같은 컬럼으로 약 1,400회 주입, 최근 3주간 기울기 후반 CAD 기저선이 함께 상승',
        '공시료 기울기: 시료 없이 돌려도 10.0 min 피크가 비슷한 크기로 나타남 (UV 210 nm에서는 0.00 mAU)',
        'MS1/MS2 단서: [M+H]+ 329.3234, 규소(29Si·30Si) 동위원소로 M+1·M+2가 탄소만으로 계산한 값보다 큼, MS2 311.3129(-H2O), 75.0261'
      ],
      en: [
        'Method: C18 silica column (1.8 µm), 60 °C, 0.1% TFA (~pH 2) / MeCN gradient, CAD + ESI(+) in parallel',
        'Column history: ~1,400 injections on the same column; late-gradient CAD baseline has risen over three weeks',
        'Blank gradient: the 10.0 min peak appears at similar size with no sample injected (UV 210 nm: 0.00 mAU)',
        'MS1/MS2 clues: [M+H]+ 329.3234, 29Si/30Si raise M+1/M+2 above a carbon-only envelope, MS2 311.3129 (-H2O) and 75.0261'
      ]
    },
    peaks: [
      {
        id: 'api',
        role: 'api',
        label: { ko: '트라넥삼산 API', en: 'Tranexamic Acid API' },
        rt: 3.2,
        areaPct: 99.71,
        uvHeight: 6,
        ticHeight: 88,
        diluentAltUvHeight: 6,
        diluentAltTicHeight: 88,
        width: 0.12,
        formula: 'C8H15NO2',
        cidMidpoint: 22,
        ms2Fragments: [
          { formula: 'C8H14NO', label: '[M+H-H2O]+', annotation: { ko: '-18.0106 Da (카복실산 탈수)', en: '-18.0106 Da (carboxylic acid dehydration)' }, onsetEv: 12, optEv: 24, relWeight: 92 },
          { formula: 'C8H13O2', label: '[M+H-NH3]+', annotation: { ko: '-17.0265 Da (1차 아민 NH3 탈락)', en: '-17.0265 Da (primary amine NH3 loss)' }, onsetEv: 14, optEv: 28, relWeight: 70 }
        ]
      },
      {
        id: 'unk',
        role: 'unknown',
        label: { ko: '미지 피크 U-S27', en: 'Unknown U-S27' },
        rt: 10.02,
        areaPct: 0.21,
        uvHeight: 0,
        ticHeight: 34,
        diluentAltUvHeight: 0,
        diluentAltTicHeight: 0,
        width: 0.13,
        formula: 'C20H44OSi',
        cidMidpoint: 20,
        ms2Fragments: [
          { formula: 'C20H43Si', label: '[M+H-H2O]+', annotation: { ko: '-18.0106 Da (실란올 탈수 · 실릴륨 이온)', en: '-18.0106 Da (silanol dehydration · silylium ion)' }, onsetEv: 10, optEv: 22, relWeight: 100 },
          { formula: 'C2H7OSi', label: 'm/z 75.0261', annotation: { ko: '디메틸실란올 이온 (Si 결합부 절단)', en: 'Dimethylsilanol ion (Si-C cleavage)' }, onsetEv: 18, optEv: 34, relWeight: 64 }
        ]
      }
    ],
    suspects: [
      {
        id: 's1',
        name: { ko: '올레아마이드 (플라스틱 활제)', en: 'Oleamide (Plastic Slip Agent)' },
        formula: 'C18H35NO',
        structureId: 's2_07_oleamide',
        hint: { ko: '[M+H]+ 282.2791, MS2 265.2526(-NH3) · 규소 동위원소 없음', en: '[M+H]+ 282.2791, MS2 265.2526 (-NH3) · no Si isotopes' }
      },
      {
        id: 's2',
        name: { ko: '디메틸옥타데실실란올 (C18 고정상 블리딩)', en: 'Dimethyloctadecylsilanol (C18 Phase Bleed)' },
        formula: 'C20H44OSi',
        structureId: 's2_07_silanol',
        hint: { ko: '[M+H]+ 329.3234, MS2 311.3129(-H2O) · 75.0261, Si M+1/M+2 증가', en: '[M+H]+ 329.3234, MS2 311.3129 (-H2O) · 75.0261, Si-enriched M+1/M+2' }
      },
      {
        id: 's3',
        name: { ko: '에루카마이드 (폴리올레핀 활제)', en: 'Erucamide (Polyolefin Slip Agent)' },
        formula: 'C22H43NO',
        structureId: 's2_07_erucamide',
        hint: { ko: '[M+H]+ 338.3417, MS2 321.3152(-NH3) · 규소 없음', en: '[M+H]+ 338.3417, MS2 321.3152 (-NH3) · no Si' }
      },
      {
        id: 's4',
        name: { ko: '데카메틸사이클로펜타실록세인 (D5 · 셉텀 유래)', en: 'Decamethylcyclopentasiloxane (D5 · Septum)' },
        formula: 'C10H30O5Si5',
        structureId: 's2_07_d5',
        hint: { ko: '[M+H]+ 371.1012, MS2 355.0699(-CH4) · Si 5개의 큰 M+2', en: '[M+H]+ 371.1012, MS2 355.0699 (-CH4) · large Si5 M+2' }
      }
    ],
    pathways: [
      { id: 'p1', ko: '산성(0.1% TFA)·고온(60 °C) 조건에서 실리카 표면의 Si–O–Si 결합이 가수분해되어 C18 결합 리간드가 실란올 형태로 떨어져 나오는 고정상 블리딩', en: 'Acid (0.1% TFA) and high-temperature (60 °C) hydrolysis of Si–O–Si anchors releasing the bonded C18 ligand as a silanol (stationary-phase bleed)' },
      { id: 'p2', ko: '원료의약품 합성 중 실릴 보호기 시약이 남아 생긴 공정 불순물', en: 'Process impurity from residual silyl protecting-group reagent in API synthesis' },
      { id: 'p3', ko: '일회용 플라스틱 피펫·튜브에서 녹아 나온 지방산 아마이드 활제', en: 'Fatty-acid amide slip agent leached from single-use plastic pipettes and tubes' }
    ],
    capas: [
      { id: 'c1', ko: '규격 외 결과(OOS)로 판정하고 해당 원료 배치를 격리·폐기', en: 'Declare OOS and quarantine/destroy the drug-substance batch' },
      { id: 'c2', ko: '블랭크에서 보이는 늦은 피크는 모두 적분에서 제외하도록 처리 방법을 바꿈', en: 'Change processing so every late peak seen in blanks is excluded from integration' },
      { id: 'c3', ko: '컬럼 온도·pH를 고정상 허용 범위(예: 40 °C, 포름산)로 낮추고, 시스템 적합성에 공시료 기울기 기저선 한도와 컬럼 사용 횟수 관리를 추가한 뒤 신품 컬럼으로 재시험', en: 'Bring temperature/pH inside the phase limits (e.g., 40 °C, formic acid), add a blank-gradient baseline limit and column-usage tracking to system suitability, and retest on a new column' }
    ],
    answer: { suspectId: 's2', pathwayId: 'p1', capaId: 'c3' },
    hints: [
      {
        ko: '[1단계 · 관찰 포인트] 검출기를 TIC(MS/CAD)로 바꾸고 [컬럼 대조: 신품 컬럼 · 40 °C · 0.1% 포름산]을 켜 보세요. 공시료 기울기에도 있던 10.0 min 피크가 신품 컬럼에서는 사라집니다. 시료가 아니라 컬럼이 내놓는 물질이라는 뜻입니다.',
        en: '[Stage 1 · Observe] Switch to TIC (MS/CAD) and toggle [Column Control: New Column · 40 °C · 0.1% Formic Acid]. The 10.0 min peak, also present in blank gradients, disappears on a new column: the column is shedding it, not the sample.'
      },
      {
        ko: '[2단계 · 질량 단서] 후보 중 [M+H]+ 329.3234와 규소 동위원소(M+1·M+2 증가)를 동시에 만족하는 것은 하나뿐입니다. MS2의 311.3129(-H2O)는 실란올이 물을 잃고 만든 실릴륨 이온입니다.',
        en: '[Stage 2 · Mass clue] Only one candidate matches both [M+H]+ 329.3234 and the silicon isotope boost at M+1/M+2. The MS2 ion 311.3129 (-H2O) is the silylium ion formed when the silanol loses water.'
      }
    ],
    cmcReport: {
      mechanism: {
        ko: '실리카 기반 C18 고정상은 리간드가 Si–O–Si 결합으로 붙어 있습니다. pH 2 근처의 강산과 60 °C 같은 고온이 겹치면 이 결합이 서서히 가수분해되어 디메틸옥타데실실란올이 흘러나오고, 기울기 후반 유기용매 비율이 높을 때 한꺼번에 용출됩니다. 발색단이 없어 UV에는 보이지 않고 CAD와 ESI(+)에만 잡힙니다.',
        en: 'Bonded C18 ligands are anchored to silica through Si–O–Si linkages. Strong acid near pH 2 combined with 60 °C slowly hydrolyzes them, releasing dimethyloctadecylsilanol that elutes when the gradient reaches high organic. Lacking a chromophore, it is invisible by UV and seen only by CAD and ESI(+).'
      },
      prevention: {
        ko: '컬럼 제조사가 제시한 온도·pH 범위 안에서 시험법을 운용하고, 시스템 적합성 항목에 공시료 기울기 기저선 한도와 컬럼별 주입 횟수 기록을 넣어 블리딩이 시작되는 시점을 미리 잡아냅니다.',
        en: 'Run the method inside the vendor temperature/pH limits and add a blank-gradient baseline limit plus per-column injection tracking to system suitability so bleed onset is caught early.'
      },
      regulatory: {
        ko: 'FDA OOS 조사 지침의 1단계(실험실 조사)에서 공시료 기울기와 신품 컬럼 비교로 장비 기원을 입증하면, 원료 배치에 대한 잘못된 OOS 확정과 불필요한 폐기를 막을 수 있습니다. 반대로 블랭크 피크를 근거 없이 일괄 제외하면 실제 불순물을 놓칠 수 있습니다.',
        en: 'Proving a hardware origin in Phase I of the FDA OOS guidance (blank gradient + new column) prevents a false OOS and needless rejection. Blanket exclusion of blank-coincident peaks without proof, however, risks missing real impurities.'
      }
    },
    literatureEvidence: {
      citations: ['J. Chromatogr. A 2006, 1119, 197–201 (PMID: 16378619)', 'Anal. Chim. Acta 2008 (PMID: 18790129)'],
      keyMetric: { ko: '[M+H]+ 329.3234 · MS2 311.3129(-H2O) · 신품 컬럼 0.00%', en: '[M+H]+ 329.3234 · MS2 311.3129 (-H2O) · 0.00% on a new column' },
      summary: {
        ko: '산성·고온에서 실리카 C18 고정상의 Si–O–Si 결합이 끊어지면 디메틸옥타데실실란올이 늦게 용출되는 CAD·ESI(+) 유령 피크로 나타납니다(J. Chromatogr. A 2006). 같은 늦은 위치에 나오는 올레아마이드·에루카마이드 같은 플라스틱 활제는 규소 동위원소가 없어 구분됩니다(Anal. Chim. Acta 2008).',
        en: 'Acid/thermal cleavage of Si–O–Si anchors in silica C18 phases releases dimethyloctadecylsilanol as a late CAD/ESI(+) ghost peak (J. Chromatogr. A 2006). Late-eluting plastic slip agents such as oleamide and erucamide lack the silicon isotope signature (Anal. Chim. Acta 2008).'
      },
      qcTip: {
        ko: '블랭크에도 보이는 늦은 피크는 먼저 신품 컬럼 1회 주입으로 확인하세요. 사라지면 컬럼, 그대로면 이동상·시스템 쪽을 의심합니다.',
        en: 'For a late peak that also appears in blanks, first run one injection on a new column: if it vanishes, suspect the column; if not, look at mobile phase and system.'
      }
    },
    explanation: {
      ko: '미지 피크 U-S27은 [M+H]+ 329.3234(C20H45OSi+)이고 규소 동위원소 때문에 M+1·M+2가 커지며, MS2에서 물을 잃어 311.3129 실릴륨 이온을 만듭니다. 공시료 기울기에도 나오고 신품 컬럼에서는 사라지므로 C18 고정상 블리딩입니다. 원료 배치는 문제가 없으며, 시험 조건을 컬럼 허용 범위로 바꾸고 시스템 적합성에 기저선 한도를 넣는 것이 올바른 조치입니다.',
      en: 'U-S27 is [M+H]+ 329.3234 (C20H45OSi+) with Si-enriched M+1/M+2 and an MS2 water loss to the 311.3129 silylium ion. It is present in blank gradients and absent on a new column, so it is C18 stationary-phase bleed. The batch is fine; the fix is to run within column limits and add a baseline limit to system suitability.'
    }
  },

  // --- Case S2-8: septum siloxane D5 vs filter PEG-8 (nominal m/z 371 pair) ---
  {
    id: 'case-s2-08',
    season: 2,
    code: 'S2-8',
    difficulty: 'hard',
    apiRt: 2.4,
    diluentInfo: {
      buttonPrefix: { ko: '바이알 대조', en: 'Vial Control' },
      defaultLabel: { ko: '실리콘 셉텀 · 바이알당 6회 천공', en: 'Silicone Septum · 6 Pierces per Vial' },
      altLabel: { ko: '미천공 PTFE 라이닝 셉텀 · 바이알당 1회 주입', en: 'Unpierced PTFE-lined Septum · 1 Injection per Vial' }
    },
    title: {
      ko: '명목 질량 371의 쌍둥이 유령 (실록세인 vs PEG)',
      en: 'Twin Ghosts at Nominal m/z 371 (Siloxane vs PEG)'
    },
    subtitle: {
      ko: '시즌 2 · 레비티라세탐 CAD-MS 시험 RRT 3.29 미지 피크 (CAD 0.12%)',
      en: 'Season 2 · Levetiracetam CAD-MS Unknown at RRT 3.29 (CAD 0.12%)'
    },
    briefing: {
      ko: '레비티라세탐 유연물질 시험(CAD + 단일 사중극자 MS)에서 두 개의 유령 피크가 가끔 나타납니다. 둘 다 저분해능 MS에서는 m/z 371과 388로 같아 보여 "하나의 부형제 분해물이 둘로 갈라졌다"는 의견이 나왔습니다. 고분해능 질량과 시료 준비 이력으로 7.9 min 미지 피크의 정체를 가리세요.',
      en: 'In a levetiracetam related-substances method (CAD + single-quad MS) two ghost peaks appear sporadically. Both read m/z 371 and 388 at unit resolution, so someone proposed "one excipient degradant splitting in two". Use accurate mass and the sample-prep history to identify the 7.9 min unknown.'
    },
    api: {
      name: { ko: '레비티라세탐 (Levetiracetam · 항뇌전증제)', en: 'Levetiracetam (Antiepileptic)' },
      formula: 'C8H14N2O2',
      structureId: 's2_08_api'
    },
    batchLog: {
      ko: [
        '시료 준비: 친수성 주사기 필터 여과(첫 여액 버리기 생략), 실리콘/PTFE 셉텀 바이알 1개로 6회 반복 주입',
        '재현성: 같은 바이알 반복 주입 4회째부터 7.9 min 피크 증가, 새 바이알 첫 주입에는 거의 없음',
        '고분해능 MS: 7.9 min 피크 [M+H]+ 371.1012 · [M+NH4]+ 388.1278, 6.2 min 피크 [M+H]+ 371.2276 · [M+NH4]+ 388.2541',
        'MS2: 7.9 min 피크 355.0699(-CH4) · 207.0324, 6.2 min 피크 89.0597 · 133.0859 (44.0262 Da 간격 반복)'
      ],
      en: [
        'Sample prep: hydrophilic syringe filter (first filtrate not discarded); one silicone/PTFE-septum vial injected six times',
        'Repeatability: the 7.9 min peak grows from the 4th injection of the same vial; nearly absent on a fresh vial',
        'Accurate mass: 7.9 min [M+H]+ 371.1012 · [M+NH4]+ 388.1278; 6.2 min [M+H]+ 371.2276 · [M+NH4]+ 388.2541',
        'MS2: 7.9 min 355.0699 (-CH4) · 207.0324; 6.2 min 89.0597 · 133.0859 (44.0262 Da ladder)'
      ]
    },
    peaks: [
      {
        id: 'api',
        role: 'api',
        label: { ko: '레비티라세탐 API', en: 'Levetiracetam API' },
        rt: 2.4,
        areaPct: 99.85,
        uvHeight: 40,
        ticHeight: 90,
        diluentAltUvHeight: 40,
        diluentAltTicHeight: 90,
        width: 0.11,
        formula: 'C8H14N2O2',
        cidMidpoint: 22,
        ms2Fragments: [
          { formula: 'C7H12NO', label: 'm/z 126.0913', annotation: { ko: '-45.0215 Da (포름아마이드 CH3NO 탈락)', en: '-45.0215 Da (formamide CH3NO loss)' }, onsetEv: 12, optEv: 24, relWeight: 100 },
          { formula: 'C8H12NO2', label: '[M+H-NH3]+', annotation: { ko: '-17.0265 Da (아마이드 NH3 탈락)', en: '-17.0265 Da (amide NH3 loss)' }, onsetEv: 16, optEv: 30, relWeight: 40 }
        ]
      },
      {
        id: 'minor',
        role: 'minor',
        label: { ko: '유령 피크 6.2 min (보고 한계 미만)', en: 'Ghost Peak 6.2 min (Below Reporting)' },
        rt: 6.2,
        areaPct: 0.03,
        uvHeight: 0,
        ticHeight: 12,
        diluentAltUvHeight: 0,
        diluentAltTicHeight: 12,
        width: 0.12,
        formula: 'C16H34O9',
        cidMidpoint: 22,
        ms2Fragments: [
          { formula: 'C4H9O2', label: 'm/z 89.0597', annotation: { ko: '에틸렌옥사이드 2단위 옥소늄 이온', en: 'Two-unit ethylene oxide oxonium ion' }, onsetEv: 14, optEv: 30, relWeight: 100 },
          { formula: 'C6H13O3', label: 'm/z 133.0859', annotation: { ko: '+44.0262 Da 반복 (3단위)', en: '+44.0262 Da ladder (three units)' }, onsetEv: 14, optEv: 28, relWeight: 70 }
        ]
      },
      {
        id: 'unk',
        role: 'unknown',
        label: { ko: '미지 피크 U-S28', en: 'Unknown U-S28' },
        rt: 7.9,
        areaPct: 0.12,
        uvHeight: 0,
        ticHeight: 26,
        diluentAltUvHeight: 0,
        diluentAltTicHeight: 0,
        width: 0.12,
        formula: 'C10H30O5Si5',
        cidMidpoint: 24,
        ms2Fragments: [
          { formula: 'C9H27O5Si5', label: '[M+H-CH4]+', annotation: { ko: '-16.0313 Da (Si-메틸 CH4 탈락)', en: '-16.0313 Da (Si-methyl CH4 loss)' }, onsetEv: 12, optEv: 26, relWeight: 100 },
          { formula: 'C5H15O3Si3', label: 'm/z 207.0324', annotation: { ko: '고리 절단 Si3 조각 이온', en: 'Ring-cleavage Si3 fragment' }, onsetEv: 20, optEv: 36, relWeight: 58 }
        ]
      }
    ],
    suspects: [
      {
        id: 's1',
        name: { ko: '옥타에틸렌 글리콜 (PEG-8 · 필터 유래)', en: 'Octaethylene Glycol (PEG-8 · Filter)' },
        formula: 'C16H34O9',
        structureId: 's2_08_peg8',
        hint: { ko: '[M+H]+ 371.2276 · 44.0262 Da 간격 반복', en: '[M+H]+ 371.2276 · 44.0262 Da ladder' }
      },
      {
        id: 's2',
        name: { ko: '레비티라세탐 카복실산 (아마이드 가수분해물)', en: 'Levetiracetam Carboxylic Acid (Amide Hydrolysis)' },
        formula: 'C8H13NO3',
        structureId: 's2_08_acid',
        hint: { ko: '[M+H]+ 172.0968 · +0.9840 Da(-NH2 +OH)', en: '[M+H]+ 172.0968 · +0.9840 Da (-NH2 +OH)' }
      },
      {
        id: 's3',
        name: { ko: '데카메틸사이클로펜타실록세인 (D5 · 셉텀 유래)', en: 'Decamethylcyclopentasiloxane (D5 · Septum)' },
        formula: 'C10H30O5Si5',
        structureId: 's2_08_d5',
        hint: { ko: '[M+H]+ 371.1012 · MS2 355.0699(-CH4) · Si 5개 동위원소', en: '[M+H]+ 371.1012 · MS2 355.0699 (-CH4) · Si5 isotopes' }
      },
      {
        id: 's4',
        name: { ko: '헥사프로필렌 글리콜 (PPG-6 · 정제수 장치 유래)', en: 'Hexapropylene Glycol (PPG-6 · Water System)' },
        formula: 'C18H38O7',
        structureId: 's2_08_ppg6',
        hint: { ko: '[M+H]+ 367.2690 · 58.0419 Da 간격 반복', en: '[M+H]+ 367.2690 · 58.0419 Da ladder' }
      }
    ],
    pathways: [
      { id: 'p1', ko: '같은 바이알을 여러 번 천공하면서 실리콘 셉텀 조각과 고리형 실록세인(D5)이 시료로 녹아든 시료 준비 아티팩트', en: 'Sample-prep artifact: repeated piercing sheds silicone septum material and cyclic siloxane (D5) into the sample' },
      { id: 'p2', ko: '정제 중 하나의 고분자 부형제 분해물이 강한 희석액 때문에 컬럼에서 두 피크로 갈라짐', en: 'One polymeric excipient degradant splitting into two peaks because of a strong diluent' },
      { id: 'p3', ko: '보관 중 레비티라세탐 아마이드가 가수분해된 실제 분해산물', en: 'True degradant from levetiracetam amide hydrolysis during storage' }
    ],
    capas: [
      { id: 'c1', ko: '미천공 PTFE 라이닝 셉텀을 쓰고 바이알당 주입 횟수를 제한하며, 주사기 필터는 첫 여액을 버리도록 시료 준비 절차를 개정', en: 'Use unpierced PTFE-lined septa, limit injections per vial, and discard the first syringe-filter filtrate' },
      { id: 'c2', ko: '두 피크를 합산해 0.15%로 보고하고 부형제 분해물로 안정성 규격에 추가', en: 'Report both peaks summed as 0.15% and add them to the stability specification as an excipient degradant' },
      { id: 'c3', ko: '희석액을 약하게 바꿔 두 피크를 하나로 합친 뒤 정량', en: 'Weaken the diluent to merge the two peaks before quantifying' }
    ],
    answer: { suspectId: 's3', pathwayId: 'p1', capaId: 'c1' },
    hints: [
      {
        ko: '[1단계 · 관찰 포인트] TIC로 바꾼 뒤 [바이알 대조: 미천공 PTFE 라이닝 셉텀 · 바이알당 1회 주입]을 켜 보세요. 7.9 min 피크만 사라지고 6.2 min 피크는 남습니다. 두 피크는 서로 다른 출처입니다.',
        en: '[Stage 1 · Observe] Switch to TIC and toggle [Vial Control: Unpierced PTFE-lined Septum · 1 Injection per Vial]. Only the 7.9 min peak disappears; the 6.2 min peak stays. The two ghosts have different origins.'
      },
      {
        ko: '[2단계 · 정확 질량] 명목 질량은 같아도 371.1012와 371.2276은 0.1264 Da 차이입니다. 규소가 많은 분자는 질량 결손이 커서 소수점 아래가 작고, MS2에서 Si-메틸의 CH4(-16.0313 Da)를 잃습니다.',
        en: '[Stage 2 · Accurate mass] 371.1012 and 371.2276 differ by 0.1264 Da despite the same nominal mass. Silicon-rich molecules have a larger mass defect and lose Si-methyl CH4 (-16.0313 Da) in MS2.'
      }
    ],
    cmcReport: {
      mechanism: {
        ko: '실리콘 셉텀은 바늘이 지날 때마다 미세 조각과 저분자 고리형 실록세인(D4·D5·D6)을 내놓습니다. 같은 바이알을 여러 번 주입할수록 시료에 녹아드는 양이 늘어나 늦게 용출되는 CAD·ESI(+) 피크가 커집니다. 친수성 필터의 PEG 계열 습윤제는 다른 위치에서 44.0262 Da 간격의 사다리 모양 피크로 나타납니다.',
        en: 'Each needle pass sheds particles and low-molecular cyclic siloxanes (D4/D5/D6) from silicone septa; more injections per vial means more siloxane in solution and a larger late CAD/ESI(+) peak. PEG wetting agents from hydrophilic filters appear elsewhere as a 44.0262 Da ladder.'
      },
      prevention: {
        ko: '미천공 PTFE 라이닝 셉텀과 바이알당 주입 횟수 제한을 표준 절차로 두고, 주사기 필터는 처음 몇 mL를 버린 뒤 여액을 사용합니다. 저분해능 MS만으로 정체를 정하지 말고 정확 질량으로 확인합니다.',
        en: 'Standardize on unpierced PTFE-lined septa with an injection-per-vial limit, discard the first millilitres of filtrate, and confirm identities by accurate mass rather than unit-resolution MS.'
      },
      regulatory: {
        ko: '시료 준비 기원을 입증하지 못한 채 유령 피크를 분해산물로 규격에 올리면 불필요한 규격 변경과 안정성 조사로 이어집니다. 1단계 실험실 조사에서 새 바이알·PTFE 셉텀 대조로 원인을 문서화하는 것이 핵심입니다.',
        en: 'Adding ghost peaks to the specification without ruling out sample-prep origin triggers needless specification changes and stability investigations. Documenting the cause with fresh-vial/PTFE-septum controls in Phase I is the key step.'
      }
    },
    literatureEvidence: {
      citations: ['Anal. Chim. Acta 2008 (DOI: 10.1016/j.aca.2008.04.043; PMID: 18790129)', 'J. Chromatogr. A 2004 (DOI: 10.1016/j.chroma.2004.07.110)'],
      keyMetric: { ko: '371.1012 (D5) vs 371.2276 (PEG-8) · 차이 0.1264 Da', en: '371.1012 (D5) vs 371.2276 (PEG-8) · Δ 0.1264 Da' },
      summary: {
        ko: '셉텀 유래 고리형 실록세인 D5([M+H]+ 371.1012)와 필터 유래 PEG-8([M+H]+ 371.2276)은 명목 질량이 같아 저분해능 MS에서 혼동되지만, 정확 질량과 MS2(D5는 -CH4, PEG는 44.0262 Da 간격)로 구분됩니다(Anal. Chim. Acta 2008; J. Chromatogr. A 2004).',
        en: 'Septum-derived cyclic siloxane D5 ([M+H]+ 371.1012) and filter-derived PEG-8 ([M+H]+ 371.2276) share a nominal mass and are confused at unit resolution, but accurate mass and MS2 (D5 loses CH4; PEG shows a 44.0262 Da ladder) separate them (Anal. Chim. Acta 2008; J. Chromatogr. A 2004).'
      },
      qcTip: {
        ko: '반복 주입할수록 커지는 늦은 피크는 셉텀부터 의심하세요. 새 바이알 첫 주입과 4번째 주입을 나란히 비교하면 몇 분 안에 가려집니다.',
        en: 'A late peak that grows with repeat injections points to the septum. Compare a fresh vial’s first injection with its fourth; the answer takes minutes.'
      }
    },
    explanation: {
      ko: '7.9 min 미지 피크는 [M+H]+ 371.1012, [M+NH4]+ 388.1278로 고리형 실록세인 D5와 일치하고, MS2에서 Si-메틸 CH4를 잃습니다. 같은 바이알 반복 천공에서 커지고 PTFE 셉텀·1회 주입에서 사라지므로 셉텀 유래 시료 준비 아티팩트입니다. 6.2 min의 PEG-8은 질량이 0.1264 Da 다른 별개의 필터 유래 물질입니다.',
      en: 'The 7.9 min unknown ([M+H]+ 371.1012, [M+NH4]+ 388.1278) matches cyclic siloxane D5 and loses Si-methyl CH4 in MS2. It grows with repeat piercing and vanishes with a PTFE septum and one injection per vial, so it is a septum-derived sample-prep artifact. The 6.2 min PEG-8 is a separate filter-derived species 0.1264 Da heavier.'
    }
  },

  // --- Case S2-9: phthalate (DEHP) gradient ghost from the mobile phase ---
  {
    id: 'case-s2-09',
    season: 2,
    code: 'S2-9',
    difficulty: 'medium',
    apiRt: 6.1,
    diluentInfo: {
      buttonPrefix: { ko: '이동상 대조', en: 'Mobile-Phase Control' },
      defaultLabel: { ko: '현재 이동상 (플라스틱 캡 용매병 · PVC 이송관)', en: 'Current Mobile Phase (Plastic-cap Bottle · PVC Transfer Line)' },
      altLabel: { ko: '새 LC-MS 등급 용매 · 유리 용기 · PTFE 이송관', en: 'Fresh LC-MS Solvent · Glass Bottle · PTFE Line' }
    },
    title: {
      ko: '평형 시간이 길수록 커지는 피크 (DEHP 가소제)',
      en: 'The Peak That Grows with Equilibration Time (DEHP Plasticizer)'
    },
    subtitle: {
      ko: '시즌 2 · 이부프로펜 유연물질 RRT 1.80 미지 피크 (0.09%)',
      en: 'Season 2 · Ibuprofen Related Substances Unknown at RRT 1.80 (0.09%)'
    },
    briefing: {
      ko: '이부프로펜 정제 유연물질 시험에서 기울기 후반 11.0 min에 0.09% 미지 피크가 나타났습니다. 주말 동안 이동상을 흘려 평형을 길게 잡은 월요일 첫 시퀀스에서 가장 컸고, 공시료 기울기에도 같은 위치에 보입니다. 제품의 새 분해산물인지, 이동상에서 농축된 오염물인지 판단하세요.',
      en: 'An ibuprofen tablet related-substances run shows a 0.09% unknown at 11.0 min late in the gradient. It was largest in Monday’s first sequence after a weekend of long equilibration, and blank gradients show it at the same position. Is it a new product degradant or a contaminant concentrated from the mobile phase?'
    },
    api: {
      name: { ko: '이부프로펜 (Ibuprofen · 비스테로이드 소염진통제)', en: 'Ibuprofen (NSAID)' },
      formula: 'C13H18O2',
      structureId: 's2_09_api'
    },
    batchLog: {
      ko: [
        '시험 조건: C18, 인산 완충액 / MeCN 기울기, UV 220 nm + ESI(+) 확인',
        '평형 시간 실험: 초기 수계 평형 10분 → 0.04%, 20분 → 0.09%, 40분 → 0.17% (평형 동안 흘린 이동상 양에 비례)',
        '공시료 기울기: 시료 없이도 같은 크기의 11.0 min 피크, 용매병은 플라스틱 라이너 캡 · 이송관은 PVC',
        'MS1/MS2 단서: [M+H]+ 391.2843, [M+Na]+ 413.2662, MS2 149.0233 · 167.0339 · 279.1591'
      ],
      en: [
        'Method: C18, phosphate buffer / MeCN gradient, UV 220 nm with ESI(+) confirmation',
        'Equilibration study: 10 min aqueous equilibration → 0.04%, 20 min → 0.09%, 40 min → 0.17% (proportional to the volume pumped)',
        'Blank gradient: same-size 11.0 min peak with no sample; solvent bottles have plastic-lined caps, transfer lines are PVC',
        'MS1/MS2 clues: [M+H]+ 391.2843, [M+Na]+ 413.2662, MS2 149.0233 · 167.0339 · 279.1591'
      ]
    },
    peaks: [
      {
        id: 'api',
        role: 'api',
        label: { ko: '이부프로펜 API', en: 'Ibuprofen API' },
        rt: 6.1,
        areaPct: 99.84,
        uvHeight: 92,
        ticHeight: 40,
        diluentAltUvHeight: 92,
        diluentAltTicHeight: 40,
        width: 0.12,
        formula: 'C13H18O2',
        cidMidpoint: 20,
        ms2Fragments: [
          { formula: 'C12H17', label: 'm/z 161.1325', annotation: { ko: '-46.0055 Da (HCOOH 탈락)', en: '-46.0055 Da (HCOOH loss)' }, onsetEv: 10, optEv: 22, relWeight: 100 },
          { formula: 'C9H11', label: 'm/z 119.0855', annotation: { ko: '이소부틸 절단 벤질 이온', en: 'Benzylic ion after isobutyl cleavage' }, onsetEv: 18, optEv: 34, relWeight: 52 }
        ]
      },
      {
        id: 'unk',
        role: 'unknown',
        label: { ko: '미지 피크 U-S29', en: 'Unknown U-S29' },
        rt: 11.0,
        areaPct: 0.09,
        uvHeight: 12,
        ticHeight: 30,
        diluentAltUvHeight: 0,
        diluentAltTicHeight: 0,
        width: 0.11,
        formula: 'C24H38O4',
        cidMidpoint: 22,
        ms2Fragments: [
          { formula: 'C8H5O3', label: 'm/z 149.0233', annotation: { ko: '양성자화 무수프탈산 이온 (프탈레이트 표지)', en: 'Protonated phthalic anhydride (phthalate marker)' }, onsetEv: 14, optEv: 30, relWeight: 100 },
          { formula: 'C8H7O4', label: 'm/z 167.0339', annotation: { ko: '양성자화 프탈산 이온', en: 'Protonated phthalic acid ion' }, onsetEv: 14, optEv: 28, relWeight: 46 },
          { formula: 'C16H23O4', label: 'm/z 279.1591', annotation: { ko: '-112.1252 Da (옥텐 C8H16 탈락 · 모노에스터 이온)', en: '-112.1252 Da (octene C8H16 loss · monoester ion)' }, onsetEv: 10, optEv: 20, relWeight: 62 }
        ]
      }
    ],
    suspects: [
      {
        id: 's1',
        name: { ko: '4-이소부틸아세토페논 (이부프로펜 분해산물)', en: '4-Isobutylacetophenone (Ibuprofen Degradant)' },
        formula: 'C12H16O',
        structureId: 's2_09_ibap',
        hint: { ko: '[M+H]+ 177.1274 · 실제 산화 분해산물', en: '[M+H]+ 177.1274 · genuine oxidative degradant' }
      },
      {
        id: 's2',
        name: { ko: '트리스(2,4-디-tert-부틸페닐) 인산 (산화 Irgafos 168)', en: 'Tris(2,4-di-tert-butylphenyl) Phosphate (Oxidized Irgafos 168)' },
        formula: 'C42H63O4P',
        structureId: 's2_09_irgafos',
        hint: { ko: '[M+H]+ 663.4537 · -C4H8 연속 탈락 · 일회용 백 유래', en: '[M+H]+ 663.4537 · serial -C4H8 losses · single-use bags' }
      },
      {
        id: 's3',
        name: { ko: '도데실 황산 (세제 계면활성제)', en: 'Dodecyl Hydrogen Sulfate (Detergent Surfactant)' },
        formula: 'C12H26O4S',
        structureId: 's2_09_sds',
        hint: { ko: '[M+H]+ 267.1625 · ESI(-)에서 96.9601(HSO4-)', en: '[M+H]+ 267.1625 · ESI(-) 96.9601 (HSO4-)' }
      },
      {
        id: 's4',
        name: { ko: '비스(2-에틸헥실) 프탈레이트 (DEHP 가소제)', en: 'Bis(2-ethylhexyl) Phthalate (DEHP Plasticizer)' },
        formula: 'C24H38O4',
        structureId: 's2_09_dehp',
        hint: { ko: '[M+H]+ 391.2843 · MS2 149.0233 (프탈레이트 표지 이온)', en: '[M+H]+ 391.2843 · MS2 149.0233 (phthalate marker)' }
      }
    ],
    pathways: [
      { id: 'p1', ko: '정제 보관 중 이부프로펜이 산화되어 생긴 실제 분해산물', en: 'Genuine oxidative degradation of ibuprofen during tablet storage' },
      { id: 'p2', ko: '용매·캡 라이너·PVC 이송관에서 녹아 나온 가소제가 수계 평형 동안 컬럼 입구에 쌓였다가 기울기에서 날카로운 피크로 용출되는 이동상 기원 유령 피크', en: 'Mobile-phase ghost: plasticizer from solvent, cap liners and PVC lines accumulates at the column head during aqueous equilibration and elutes as a sharp gradient peak' },
      { id: 'p3', ko: '유리기구 세척 세제 잔류물이 이동상 병에 남은 오염', en: 'Detergent residue left on mobile-phase glassware' }
    ],
    capas: [
      { id: 'c1', ko: '새 분해산물로 보고 안정성 규격에 0.10% 한도를 신설', en: 'Treat as a new degradant and add a 0.10% stability limit' },
      { id: 'c2', ko: '평형 시간을 5분으로 줄여 피크를 보고 한계 아래로 낮춤', en: 'Shorten equilibration to 5 min to push the peak below the reporting threshold' },
      { id: 'c3', ko: 'LC-MS 등급 용매·유리 용기·PTFE 이송관으로 교체하고, 시스템 적합성에 공시료 기울기 확인과 평형 시간 고정을 추가', en: 'Switch to LC-MS-grade solvent, glass bottles and PTFE lines; add a blank-gradient check and fixed equilibration time to system suitability' }
    ],
    answer: { suspectId: 's4', pathwayId: 'p2', capaId: 'c3' },
    hints: [
      {
        ko: '[1단계 · 관찰 포인트] [이동상 대조: 새 LC-MS 등급 용매 · 유리 용기 · PTFE 이송관]을 켜 보세요. 시료는 그대로인데 11.0 min 피크가 사라집니다. 평형 시간에 비례해 커진다는 배치 기록도 같은 방향을 가리킵니다.',
        en: '[Stage 1 · Observe] Toggle [Mobile-Phase Control: Fresh LC-MS Solvent · Glass Bottle · PTFE Line]. The sample is unchanged, yet the 11.0 min peak vanishes. Its growth with equilibration time in the batch log points the same way.'
      },
      {
        ko: '[2단계 · MS2 단서] m/z 149.0233(양성자화 무수프탈산)은 프탈레이트 에스터의 대표 표지 이온입니다. [M+H]+ 391.2843과 함께 보면 후보는 하나로 좁혀집니다.',
        en: '[Stage 2 · MS2 clue] m/z 149.0233 (protonated phthalic anhydride) is the classic phthalate ester marker. Together with [M+H]+ 391.2843 only one candidate remains.'
      }
    ],
    cmcReport: {
      mechanism: {
        ko: '역상 기울기 분석에서는 수계 평형 동안 이동상 속 미량 소수성 오염물이 컬럼 입구에 계속 쌓입니다. 기울기가 시작되면 띠 뒤쪽이 더 강한 용리력을 받아 압축되면서, 오염물이 실제 불순물처럼 날카로운 피크로 나옵니다. 그래서 피크 크기가 평형 동안 흘린 이동상 양에 비례합니다.',
        en: 'During aqueous equilibration, trace hydrophobic contaminants in the mobile phase accumulate at the column head. When the gradient starts, the rear of the band meets stronger eluent and is compressed, so the contaminant elutes as a sharp, impurity-like peak whose size scales with the volume pumped during equilibration.'
      },
      prevention: {
        ko: '프탈레이트가 없는 용매·용기·이송관을 쓰고, 평형 시간을 시험법에 고정하며, 공시료 기울기를 시스템 적합성 항목으로 넣어 시퀀스마다 확인합니다.',
        en: 'Use phthalate-free solvents, bottles and lines; fix equilibration time in the method; and include a blank gradient as a system-suitability item in every sequence.'
      },
      regulatory: {
        ko: '평형 시간을 줄여 피크를 보고 한계 밑으로 숨기는 것은 원인 해결이 아니라 데이터 조작으로 지적될 수 있습니다. 공시료 기울기와 새 용매 대조로 기원을 입증한 기록이 OOS 1단계 조사의 근거가 됩니다.',
        en: 'Shortening equilibration to hide the peak below the reporting threshold is not a root-cause fix and can be cited as data manipulation. Blank-gradient and fresh-solvent controls documenting the origin are the Phase I OOS evidence.'
      }
    },
    literatureEvidence: {
      citations: ['J. Chromatogr. A 2004, 1052, 1–11 (DOI: 10.1016/j.chroma.2004.07.110)', 'Anal. Chim. Acta 2008 (PMID: 18790129)'],
      keyMetric: { ko: '[M+H]+ 391.2843 · MS2 149.0233 · 평형 10→40분에 0.04→0.17%', en: '[M+H]+ 391.2843 · MS2 149.0233 · 0.04→0.17% for 10→40 min equilibration' },
      summary: {
        ko: '역상 기울기에서 이동상 속 미량 소수성 오염물은 평형 동안 컬럼 입구에 농축된 뒤 띠 압축으로 날카로운 유령 피크가 됩니다(J. Chromatogr. A 2004). DEHP는 용매·캡 라이너·튜브에서 유입되며 MS2 149.0233으로 확인됩니다(Anal. Chim. Acta 2008).',
        en: 'In reversed-phase gradients, trace hydrophobic mobile-phase contaminants concentrate at the column head during equilibration and elute as sharp ghost peaks through band compression (J. Chromatogr. A 2004). DEHP enters from solvents, cap liners and tubing and is confirmed by MS2 149.0233 (Anal. Chim. Acta 2008).'
      },
      qcTip: {
        ko: '평형 시간을 두 배로 늘려 공시료를 한 번 돌려 보세요. 피크도 두 배가 되면 시료가 아니라 이동상 쪽 문제입니다.',
        en: 'Run one blank with doubled equilibration time. If the peak doubles too, the problem is in the mobile phase, not the sample.'
      }
    },
    explanation: {
      ko: '미지 피크 U-S29는 [M+H]+ 391.2843과 프탈레이트 표지 이온 149.0233으로 DEHP와 일치합니다. 공시료 기울기에도 나오고, 평형 시간에 비례해 커지며, 새 LC-MS 등급 용매·유리 용기·PTFE 이송관에서 사라지므로 이동상 기원 유령 피크입니다. 제품 규격을 바꾸는 대신 용매 경로를 바꾸고 공시료 확인을 시스템 적합성에 넣는 것이 맞습니다.',
      en: 'U-S29 matches DEHP by [M+H]+ 391.2843 and the 149.0233 phthalate marker. It appears in blank gradients, scales with equilibration time and vanishes with fresh LC-MS solvent, glass bottles and PTFE lines, so it is a mobile-phase ghost peak. Fix the solvent path and add a blank check to system suitability instead of changing the product specification.'
    }
  },

  // --- Case S2-10: fexofenadine autosampler carryover in a diphenhydramine run ---
  {
    id: 'case-s2-10',
    season: 2,
    code: 'S2-10',
    difficulty: 'hard',
    apiRt: 5.6,
    diluentInfo: {
      buttonPrefix: { ko: '세척 대조', en: 'Wash Control' },
      defaultLabel: { ko: '기본 니들 세척 (물:MeCN 90:10)', en: 'Default Needle Wash (Water:MeCN 90:10)' },
      altLabel: { ko: '강화 니들 세척 (MeCN:IPA:물 + 0.2% 포름산) · 로터 씰 교체', en: 'Strong Needle Wash (MeCN:IPA:Water + 0.2% FA) · New Rotor Seal' }
    },
    title: {
      ko: '앞 시퀀스가 남긴 손님 (주입기 잔류 · Carryover)',
      en: 'A Guest Left by the Previous Sequence (Autosampler Carryover)'
    },
    subtitle: {
      ko: '시즌 2 · 디펜히드라민 시럽 RRT 1.38 미지 피크 (0.06%)',
      en: 'Season 2 · Diphenhydramine Syrup Unknown at RRT 1.38 (0.06%)'
    },
    briefing: {
      ko: '디펜히드라민 시럽 출하 시험에서 7.7 min에 0.06% 미지 피크가 나왔습니다. MS2에 디펜히드라민과 같은 벤즈하이드릴 이온(m/z 167.0855)이 보여 "디펜히드라민 관련 불순물"이라는 의견이 우세합니다. 그런데 이 LC는 전날 밤 다른 제품의 고농도 함량 시퀀스를 돌렸습니다. 주입 순서와 질량으로 정체를 밝히세요.',
      en: 'A diphenhydramine syrup release run shows a 0.06% unknown at 7.7 min. Its MS2 contains the same benzhydryl ion (m/z 167.0855) as diphenhydramine, so most think it is a related impurity. But the night before, this LC ran a high-concentration assay sequence for a different product. Use injection order and mass to identify it.'
    },
    api: {
      name: { ko: '디펜히드라민 (Diphenhydramine · 항히스타민제)', en: 'Diphenhydramine (Antihistamine)' },
      formula: 'C17H21NO',
      structureId: 's2_10_api'
    },
    batchLog: {
      ko: [
        '장비 이력: 전날 같은 LC로 펙소페나딘 180 mg 정제 함량 시퀀스(고농도 표준·시료 60회) 수행',
        '주입 순서 실험: 고농도 표준 직후 공시료 3회 연속 → 7.7 min 피크 0.06% → 0.02% → 0.007%로 감소',
        '디펜히드라민 시료 없이 공시료만 주입해도 첫 주입에 같은 피크 출현, 로터 씰 사용 횟수 한도 초과',
        'MS1/MS2 단서: [M+H]+ 502.2952, MS2 484.2846(-H2O) · 466.2741(-2H2O) · 167.0855'
      ],
      en: [
        'Instrument history: the previous night the same LC ran a fexofenadine 180 mg tablet assay sequence (60 high-concentration injections)',
        'Injection-order study: three blanks right after a high standard → 7.7 min peak 0.06% → 0.02% → 0.007%',
        'A blank alone (no diphenhydramine) shows the same peak on its first injection; rotor seal is past its usage limit',
        'MS1/MS2 clues: [M+H]+ 502.2952, MS2 484.2846 (-H2O) · 466.2741 (-2H2O) · 167.0855'
      ]
    },
    peaks: [
      {
        id: 'api',
        role: 'api',
        label: { ko: '디펜히드라민 API', en: 'Diphenhydramine API' },
        rt: 5.6,
        areaPct: 99.88,
        uvHeight: 90,
        ticHeight: 92,
        diluentAltUvHeight: 90,
        diluentAltTicHeight: 92,
        width: 0.12,
        formula: 'C17H21NO',
        cidMidpoint: 18,
        ms2Fragments: [
          { formula: 'C13H11', label: 'm/z 167.0855', annotation: { ko: '벤즈하이드릴 양이온 (Ph2CH+)', en: 'Benzhydryl cation (Ph2CH+)' }, onsetEv: 10, optEv: 22, relWeight: 100 }
        ]
      },
      {
        id: 'unk',
        role: 'unknown',
        label: { ko: '미지 피크 U-S210', en: 'Unknown U-S210' },
        rt: 7.73,
        areaPct: 0.06,
        uvHeight: 9,
        ticHeight: 14,
        diluentAltUvHeight: 0,
        diluentAltTicHeight: 0,
        width: 0.12,
        formula: 'C32H39NO4',
        cidMidpoint: 24,
        ms2Fragments: [
          { formula: 'C32H38NO3', label: '[M+H-H2O]+', annotation: { ko: '-18.0106 Da (벤질 알코올 탈수)', en: '-18.0106 Da (benzylic alcohol dehydration)' }, onsetEv: 10, optEv: 22, relWeight: 100 },
          { formula: 'C32H36NO2', label: '[M+H-2H2O]+', annotation: { ko: '-36.0211 Da (두 번째 탈수)', en: '-36.0211 Da (second dehydration)' }, onsetEv: 16, optEv: 30, relWeight: 66 },
          { formula: 'C13H11', label: 'm/z 167.0855', annotation: { ko: '벤즈하이드릴 양이온 (디페닐카비놀 부분)', en: 'Benzhydryl cation (diphenylcarbinol part)' }, onsetEv: 22, optEv: 38, relWeight: 48 }
        ]
      }
    ],
    suspects: [
      {
        id: 's1',
        name: { ko: '디펜히드라민 N-옥사이드 (산화 분해산물)', en: 'Diphenhydramine N-Oxide (Oxidative Degradant)' },
        formula: 'C17H21NO2',
        structureId: 's2_10_noxide',
        hint: { ko: '[M+H]+ 272.1645 · +15.9949 Da', en: '[M+H]+ 272.1645 · +15.9949 Da' }
      },
      {
        id: 's2',
        name: { ko: '테르페나딘 (펙소페나딘의 전구약물)', en: 'Terfenadine (Fexofenadine Prodrug)' },
        formula: 'C32H41NO2',
        structureId: 's2_10_terfenadine',
        hint: { ko: '[M+H]+ 472.3210 · tert-부틸 · 카복실산 없음', en: '[M+H]+ 472.3210 · tert-butyl · no carboxylic acid' }
      },
      {
        id: 's3',
        name: { ko: '벤즈하이드롤 (디페닐메탄올 · 에테르 가수분해물)', en: 'Benzhydrol (Diphenylmethanol · Ether Hydrolysis)' },
        formula: 'C13H12O',
        structureId: 's2_10_benzhydrol',
        hint: { ko: '[M+H]+ 185.0961 · 쉽게 물을 잃고 167.0855', en: '[M+H]+ 185.0961 · readily loses water to 167.0855' }
      },
      {
        id: 's4',
        name: { ko: '펙소페나딘 (다른 제품의 API)', en: 'Fexofenadine (Another Product’s API)' },
        formula: 'C32H39NO4',
        structureId: 's2_10_fexo',
        hint: { ko: '[M+H]+ 502.2952 · MS2 484.2846 · 466.2741 · 167.0855', en: '[M+H]+ 502.2952 · MS2 484.2846 · 466.2741 · 167.0855' }
      }
    ],
    pathways: [
      { id: 'p1', ko: '디펜히드라민 에테르가 산성 시럽에서 가수분해된 실제 분해산물', en: 'Genuine degradant from acid hydrolysis of the diphenhydramine ether in syrup' },
      { id: 'p2', ko: '원료 공급사의 합성 공정에서 넘어온 구조 유사 공정 불순물', en: 'Structurally related process impurity carried over from the API supplier' },
      { id: 'p3', ko: '전날 고농도 펙소페나딘 시퀀스가 니들·니들 시트·마모된 로터 씰에 흡착되어 다음 주입에 섞여 나온 주입기 잔류(carryover)', en: 'Autosampler carryover: fexofenadine from the previous high-concentration sequence adsorbed on the needle, needle seat and worn rotor seal and released into later injections' }
    ],
    capas: [
      { id: 'c1', ko: '디펜히드라민 관련 미지 불순물로 보고하고 원료 공급사에 품질 이의 제기', en: 'Report as a diphenhydramine-related unknown and raise a complaint with the API supplier' },
      { id: 'c2', ko: '강한 니들 세척 용매로 바꾸고 로터 씰을 교체하며, 제품 전환 시 고농도 시퀀스 뒤 공시료 잔류 확인(한도 설정)을 시스템 적합성에 추가', en: 'Adopt a strong needle wash, replace the rotor seal, and add a post-high-standard blank carryover check with a limit at product changeover' },
      { id: 'c3', ko: '피크 면적에서 공시료 면적을 빼서 보고', en: 'Subtract the blank peak area and report the difference' }
    ],
    answer: { suspectId: 's4', pathwayId: 'p3', capaId: 'c2' },
    hints: [
      {
        ko: '[1단계 · 관찰 포인트] [세척 대조: 강화 니들 세척 · 로터 씰 교체]를 켜 보세요. 7.7 min 피크가 사라집니다. 공시료를 연속으로 넣을수록 0.06 → 0.02 → 0.007%로 줄어드는 것도 잔류의 전형적인 모양입니다.',
        en: '[Stage 1 · Observe] Toggle [Wash Control: Strong Needle Wash · New Rotor Seal]. The 7.7 min peak disappears. The fall from 0.06 to 0.02 to 0.007% across consecutive blanks is the classic carryover pattern.'
      },
      {
        ko: '[2단계 · 함정 피하기] m/z 167.0855는 디펜히드라민에도, 다른 디페닐카비놀 약물에도 나옵니다. 조각 하나보다 [M+H]+ 502.2952와 두 번의 연속 탈수(484.2846, 466.2741)를 함께 보세요.',
        en: '[Stage 2 · Avoid the trap] m/z 167.0855 appears for diphenhydramine and for other diphenylcarbinol drugs alike. Weigh [M+H]+ 502.2952 and the two successive water losses (484.2846, 466.2741) over a single shared fragment.'
      }
    ],
    cmcReport: {
      mechanism: {
        ko: '소수성이 크고 이온화되는 약물은 니들 표면, 니들 시트, 긁힌 로터 씰 홈에 흡착됩니다. 고농도 시료를 여러 번 주입한 뒤에는 약한 세척 용매로 다 씻기지 않아, 다음 주입마다 조금씩 풀려 나오며 공시료를 연속으로 넣을수록 줄어듭니다.',
        en: 'Hydrophobic, ionizable drugs adsorb to the needle surface, needle seat and scratched rotor-seal grooves. After many high-concentration injections a weak wash cannot remove them, so each later injection releases a little, decreasing across consecutive blanks.'
      },
      prevention: {
        ko: '여러 제품을 한 장비에서 돌릴 때는 제품 전환 시 고농도 시퀀스 직후 공시료 잔류 한도를 확인하고, 강한 니들 세척 조건과 로터 씰 교체 주기를 예방 정비 계획에 넣습니다.',
        en: 'On shared instruments, check a blank carryover limit right after high-concentration sequences at product changeover, and put strong wash conditions and rotor-seal replacement intervals into preventive maintenance.'
      },
      regulatory: {
        ko: '다른 제품의 API를 시험 제품의 불순물로 보고하면 잘못된 공급사 조치와 규격 변경으로 이어지고, 반대로 공시료 면적을 빼는 방식은 근거 없는 데이터 보정으로 지적됩니다. 주입 순서 실험으로 잔류를 입증해 1단계 조사에서 무효화 근거를 남기는 것이 정석입니다.',
        en: 'Reporting another product’s API as an impurity leads to wrong supplier actions and specification changes, while subtracting blank areas is an unjustified data correction. Proving carryover with an injection-order study gives the Phase I invalidation record.'
      }
    },
    literatureEvidence: {
      citations: ['J. Pharm. Biomed. Anal. 2005, 36(5), 1073–1078 (PMID: 15620534)', 'J. Pharm. Biomed. Anal. 2024, 245, 116179 (DOI: 10.1016/j.jpba.2024.116179)'],
      keyMetric: { ko: '[M+H]+ 502.2952 · 연속 공시료 0.06 → 0.02 → 0.007%', en: '[M+H]+ 502.2952 · consecutive blanks 0.06 → 0.02 → 0.007%' },
      summary: {
        ko: '펙소페나딘은 니들·니들 시트·로터 씰에 흡착되어 다음 주입에 섞여 나오는 주입기 잔류의 대표 모델 화합물로 보고되었습니다(J. Pharm. Biomed. Anal. 2005; 2024).',
        en: 'Fexofenadine is reported as a model compound for autosampler carryover via adsorption on the needle, needle seat and rotor seal (J. Pharm. Biomed. Anal. 2005; 2024).'
      },
      qcTip: {
        ko: '공유 장비에서 미지 피크가 나오면 전날 시퀀스 목록부터 확인하세요. 고농도 표준 직후 공시료를 2~3회 연속 넣어 줄어드는지 보는 데 20분이면 충분합니다.',
        en: 'For an unknown on a shared instrument, check yesterday’s sequence list first. Two or three consecutive blanks after a high standard take 20 minutes and settle it.'
      }
    },
    explanation: {
      ko: '미지 피크 U-S210은 [M+H]+ 502.2952이고 MS2에서 물을 두 번 연속으로 잃어 484.2846과 466.2741을 만듭니다. 이는 펙소페나딘과 일치합니다. 167.0855 조각은 디펜히드라민과 공유될 뿐입니다. 전날 고농도 펙소페나딘 시퀀스, 연속 공시료에서 줄어드는 모양, 강화 세척·로터 씰 교체 후 소실을 종합하면 주입기 잔류이며, 세척·정비·잔류 확인 절차가 올바른 조치입니다.',
      en: 'U-S210 is [M+H]+ 502.2952 and loses water twice in MS2 (484.2846, 466.2741), matching fexofenadine; the 167.0855 fragment is merely shared with diphenhydramine. The previous high-concentration sequence, the decay across blanks and the disappearance after a strong wash and new rotor seal establish carryover, fixed by wash, maintenance and a carryover check.'
    }
  },

  // --- Case S2-11: acetonitrile amidine artifact vs in-source [M+ACN+H]+ adduct ---
  {
    id: 'case-s2-11',
    season: 2,
    code: 'S2-11',
    difficulty: 'master',
    apiRt: 2.1,
    diluentInfo: {
      defaultLabel: { ko: 'MeCN / 0.05 M 암모니아수 (알칼리 희석액)', en: 'MeCN / 0.05 M Aqueous Ammonia (Alkaline Diluent)' },
      altLabel: { ko: 'MeOH / 물 (중성 · MeCN 없음)', en: 'MeOH / Water (Neutral · No MeCN)' }
    },
    title: {
      ko: '같은 m/z 201.1598, 다른 두 피크 (부가 이온 vs 아미딘)',
      en: 'Same m/z 201.1598, Two Different Peaks (Adduct vs Amidine)'
    },
    subtitle: {
      ko: '시즌 2 · 프레가발린 RRT 1.64 미지 피크 (0.11%)',
      en: 'Season 2 · Pregabalin Unknown at RRT 1.64 (0.11%)'
    },
    briefing: {
      ko: '프레가발린 LC-MS 불순물 탐색에서 API보다 41.0265 Da 무거운 m/z 201.1598 신호가 두 곳에서 보입니다. 피크 α는 API와 같은 2.1 min에 겹쳐 있고, 피크 β는 3.45 min에 따로 분리됩니다. 둘 다 "ESI 아세토나이트릴 부가 이온이니 무시하자"는 의견과 "둘 다 불순물로 보고하자"는 의견이 맞섭니다. 3.45 min 미지 피크 β의 정체는 무엇일까요?',
      en: 'A pregabalin LC-MS impurity scan shows m/z 201.1598 (+41.0265 Da over the API) in two places: peak α co-elutes with the API at 2.1 min, peak β is resolved at 3.45 min. One camp says "both are ESI acetonitrile adducts, ignore them"; the other says "report both as impurities". What is the 3.45 min unknown β?'
    },
    api: {
      name: { ko: '프레가발린 (Pregabalin · 신경병증성 통증 치료제)', en: 'Pregabalin (Neuropathic Pain)' },
      formula: 'C8H17NO2',
      structureId: 's2_11_api'
    },
    batchLog: {
      ko: [
        '시료 준비: MeCN / 0.05 M 암모니아수 희석액, 실온 오토샘플러 8시간 대기 동안 피크 β가 0.03% → 0.11%로 증가',
        '이온원 실험: 콘 전압(디클러스터링 전압)을 높이면 피크 α(2.16 min, API 바로 옆)는 해리되어 사라지지만 공유결합 피크 β(3.45 min)는 그대로 남음',
        '희석액 실험: MeOH / 물 중성 희석액으로 새로 조제하면 피크 β는 0.00%, 피크 α는 변화 없음',
        'MS2 단서: 피크 β [M+H]+ 201.1598 → 183.1492(-H2O) · 160.1332(-C2H3N), 피크 α는 낮은 충돌 에너지에서 바로 160.1332로 해리'
      ],
      en: [
        'Sample prep: MeCN / 0.05 M aqueous ammonia diluent; peak β grows 0.03% → 0.11% over 8 h at room temperature in the autosampler',
        'Source study: raising cone voltage (declustering potential) dissociates gas-phase adduct peak α (2.16 min, right beside API) while covalent peak β (3.45 min) survives',
        'Diluent study: re-preparing in neutral MeOH / water gives peak β 0.00%; peak α unchanged',
        'MS2 clues: peak β [M+H]+ 201.1598 → 183.1492 (-H2O) · 160.1332 (-C2H3N); peak α dissociates straight to 160.1332 at low collision energy'
      ]
    },
    peaks: [
      {
        id: 'api',
        role: 'api',
        label: { ko: '프레가발린 API', en: 'Pregabalin API' },
        rt: 2.1,
        areaPct: 99.86,
        uvHeight: 10,
        ticHeight: 90,
        diluentAltUvHeight: 10,
        diluentAltTicHeight: 90,
        width: 0.1,
        formula: 'C8H17NO2',
        cidMidpoint: 20,
        ms2Fragments: [
          { formula: 'C8H16NO', label: '[M+H-H2O]+', annotation: { ko: '-18.0106 Da (탈수 · 락탐 고리화 이온)', en: '-18.0106 Da (dehydration · lactam-type ion)' }, onsetEv: 10, optEv: 22, relWeight: 100 }
        ]
      },
      {
        id: 'minor',
        role: 'minor',
        label: { ko: '피크 α (API와 겹친 이온원 부가 이온)', en: 'Peak α (In-Source Adduct at API tR)' },
        rt: 2.16,
        areaPct: 0.05,
        uvHeight: 0,
        ticHeight: 10,
        diluentAltUvHeight: 0,
        diluentAltTicHeight: 10,
        width: 0.1,
        formula: 'C10H20N2O2',
        cidMidpoint: 11,
        ms2Fragments: [
          { formula: 'C8H18NO2', label: '[M+H-C2H3N]+', annotation: { ko: '-41.0265 Da (약하게 붙은 MeCN이 바로 떨어짐)', en: '-41.0265 Da (loosely bound MeCN leaves at once)' }, onsetEv: 10, optEv: 14, relWeight: 100 }
        ]
      },
      {
        id: 'unk',
        role: 'unknown',
        label: { ko: '미지 피크 U-S211 (피크 β)', en: 'Unknown U-S211 (Peak β)' },
        rt: 3.45,
        areaPct: 0.11,
        uvHeight: 4,
        ticHeight: 24,
        diluentAltUvHeight: 0,
        diluentAltTicHeight: 0,
        width: 0.1,
        formula: 'C10H20N2O2',
        cidMidpoint: 24,
        ms2Fragments: [
          { formula: 'C10H19N2O', label: '[M+H-H2O]+', annotation: { ko: '-18.0106 Da (카복실산 탈수 · 공유결합 유지)', en: '-18.0106 Da (carboxylic acid dehydration · covalent skeleton kept)' }, onsetEv: 14, optEv: 28, relWeight: 100 },
          { formula: 'C8H18NO2', label: 'm/z 160.1332', annotation: { ko: '-41.0265 Da (아미딘 C2H3N 탈락 · 높은 에너지 필요)', en: '-41.0265 Da (amidine C2H3N loss · needs higher energy)' }, onsetEv: 20, optEv: 36, relWeight: 70 }
        ]
      }
    ],
    suspects: [
      {
        id: 's1',
        name: { ko: '프레가발린 락탐 (4-이소부틸피롤리딘-2-온)', en: 'Pregabalin Lactam (4-Isobutylpyrrolidin-2-one)' },
        formula: 'C8H15NO',
        structureId: 's2_11_lactam',
        hint: { ko: '[M+H]+ 142.1226 · -18.0106 Da 분자 내 고리화', en: '[M+H]+ 142.1226 · -18.0106 Da intramolecular cyclization' }
      },
      {
        id: 's2',
        name: { ko: '프레가발린 에틸 에스터', en: 'Pregabalin Ethyl Ester' },
        formula: 'C10H21NO2',
        structureId: 's2_11_ethylester',
        hint: { ko: '[M+H]+ 188.1645 · +28.0313 Da(+C2H4)', en: '[M+H]+ 188.1645 · +28.0313 Da (+C2H4)' }
      },
      {
        id: 's3',
        name: { ko: 'N-포르밀 프레가발린', en: 'N-Formyl Pregabalin' },
        formula: 'C9H17NO3',
        structureId: 's2_11_formyl',
        hint: { ko: '[M+H]+ 188.1281 · +27.9949 Da(+CO)', en: '[M+H]+ 188.1281 · +27.9949 Da (+CO)' }
      },
      {
        id: 's4',
        name: { ko: 'N-에탄이미도일 프레가발린 (공유결합 에틸아미딘)', en: 'N-Ethanimidoyl Pregabalin (Covalent Ethylamidine)' },
        formula: 'C10H20N2O2',
        structureId: 's2_11_amidine',
        hint: { ko: '[M+H]+ 201.1598 · +41.0265 Da(+C2H3N) · 분리 용출 · 높은 콘 전압에도 유지', en: '[M+H]+ 201.1598 · +41.0265 Da (+C2H3N) · resolved · survives higher cone voltage (declustering)' }
      }
    ],
    pathways: [
      { id: 'p1', ko: 'ESI 액적 안에서 MeCN이 약하게 붙은 기체상 [M+ACN+H]+ 부가 이온 (API와 같은 시간에만 나타남)', en: 'Gas-phase [M+ACN+H]+ adduct formed in ESI droplets (appears only at the API retention time)' },
      { id: 'p2', ko: '알칼리 MeCN 희석액에서 1차 아민이 아세토나이트릴과 반응해 생긴 공유결합 에틸아미딘 (시료 준비 아티팩트)', en: 'Covalent ethylamidine formed when the primary amine reacts with acetonitrile in the alkaline MeCN diluent (sample-prep artifact)' },
      { id: 'p3', ko: '원료 합성 마지막 단계에서 생긴 공정 불순물', en: 'Process impurity formed in the final API synthesis step' }
    ],
    capas: [
      { id: 'c1', ko: '두 피크 모두 이온원 부가 이온으로 보고 적분에서 제외', en: 'Treat both peaks as in-source adducts and exclude them from integration' },
      { id: 'c2', ko: '두 피크 모두 원료 불순물로 보고하고 규격에 신규 항목 추가', en: 'Report both as drug-substance impurities and add a new specification item' },
      { id: 'c3', ko: '희석액을 MeCN 없는 중성 MeOH/물로 바꾸고 용액 안정성을 재검증하며, 피크 α는 높은 콘 전압(디클러스터링) 조건에서 소실되는 부가 이온임을 기록', en: 'Switch to a neutral MeCN-free MeOH/water diluent, revalidate solution stability, and document peak α as a gas-phase adduct that dissociates at higher cone voltage (declustering)' }
    ],
    answer: { suspectId: 's4', pathwayId: 'p2', capaId: 'c3' },
    hints: [
      {
        ko: '[1단계 · 관찰 포인트] [희석액 대조: MeOH / 물 (중성 · MeCN 없음)]을 켜고 TIC를 보세요. 3.45 min 피크 β만 사라지고 API 옆 피크 α는 남습니다. β는 시료를 준비하는 동안 만들어진 물질입니다.',
        en: '[Stage 1 · Observe] Toggle [Diluent Control: MeOH / Water (Neutral · No MeCN)] and view TIC. Only peak β at 3.45 min disappears; peak α beside the API stays. β is created during sample preparation.'
      },
      {
        ko: '[2단계 · 결합의 세기] 기체상 부가 이온은 API와 같은 시간에만 나오고 낮은 에너지에서 MeCN을 바로 잃습니다. 따로 분리되어 용출되고 콘 전압(디클러스터링 전압)을 높여도 남으며, 먼저 물(-H2O)을 잃는 β는 공유결합으로 붙은 물질입니다.',
        en: '[Stage 2 · Bond strength] A gas-phase adduct appears only at the API retention time and sheds MeCN at low energy. β is chromatographically resolved, survives higher cone voltage (declustering) and loses water first: it is covalently bound.'
      }
    ],
    cmcReport: {
      mechanism: {
        ko: '1차 아민은 알칼리 조건에서 아세토나이트릴의 나이트릴 탄소를 공격해 에틸아미딘(R-NH-C(=NH)CH3)을 만들 수 있습니다. 화학식이 [M+ACN+H]+ 부가 이온과 같아 질량만으로는 구분되지 않지만, 공유결합 물질은 극성이 달라 따로 용출되고 이온원 조건을 바꿔도 남습니다.',
        en: 'Under alkaline conditions a primary amine can attack the nitrile carbon of acetonitrile to form an ethylamidine (R-NH-C(=NH)CH3). Its formula equals the [M+ACN+H]+ adduct, so mass alone cannot tell them apart, but the covalent species has different polarity, elutes separately and survives changes to source conditions.'
      },
      prevention: {
        ko: '1차·2차 아민 API는 알칼리 MeCN 희석액을 피하고, 같은 질량의 신호가 보이면 머무름 시간 일치 여부와 콘 전압 실험으로 부가 이온과 공유결합 아티팩트를 나눕니다.',
        en: 'Avoid alkaline MeCN diluents for primary/secondary-amine APIs, and separate adducts from covalent artifacts by retention-time match and a cone-voltage experiment whenever an isobaric signal appears.'
      },
      regulatory: {
        ko: '두 신호를 모두 무시하면 실제 시료 준비 반응을 놓치고, 모두 불순물로 올리면 존재하지 않는 원료 불순물로 규격을 바꾸게 됩니다. 희석액·이온원 대조 실험 결과를 1단계 조사 기록에 남기는 것이 근거입니다.',
        en: 'Ignoring both signals misses a real sample-prep reaction; reporting both invents a drug-substance impurity. Diluent and source-control results recorded in Phase I are the justification.'
      }
    },
    literatureEvidence: {
      citations: ['J. Pharm. Biomed. Anal. (DOI: 10.1016/j.jpba.2019.112788)', 'J. Chromatogr. A 2021, 1655, 462530'],
      keyMetric: { ko: '[M+H]+ 201.1598 두 곳 · 피크 α는 높은 콘 전압에 소실, 피크 β는 중성 희석액에서 소실', en: '[M+H]+ 201.1598 twice · α vanishes at higher cone voltage, β vanishes in neutral diluent' },
      summary: {
        ko: '프레가발린을 알칼리 MeCN 희석액에 두면 공유결합 에틸아미딘이 생겨 API와 분리되어 용출되며(J. Pharm. Biomed. Anal.), 같은 m/z의 [M+H+ACN]+ 부가 이온은 API 머무름 시간에만 나타나 이온원 조건으로 사라집니다(J. Chromatogr. A 2021).',
        en: 'Pregabalin in alkaline MeCN diluent forms a covalent ethylamidine that elutes apart from the API (J. Pharm. Biomed. Anal.), while the isobaric [M+H+ACN]+ adduct appears only at the API retention time and disappears with source conditions (J. Chromatogr. A 2021).'
      },
      qcTip: {
        ko: '+41.0265 Da 신호를 보면 먼저 API와 같은 시간인지 확인하세요. 같으면 콘 전압, 다르면 희석액을 바꿔 보는 것이 가장 빠릅니다.',
        en: 'When you see +41.0265 Da, first check whether it co-elutes with the API: if yes, vary cone voltage; if not, change the diluent.'
      }
    },
    explanation: {
      ko: '피크 α와 β는 모두 [M+H]+ 201.1598이지만 성격이 다릅니다. α는 API 바로 옆(2.16 min)에 나오고 콘 전압(디클러스터링 전압)을 높이면 해리되어 사라지는 기체상 부가 이온입니다. β는 3.45 min에 따로 용출되고, 높은 콘 전압에서도 남으며, 먼저 물을 잃고 중성 MeOH/물 희석액에서는 생기지 않습니다. 따라서 β는 알칼리 MeCN 희석액에서 생긴 공유결합 에틸아미딘이고, 희석액 변경과 용액 안정성 재검증이 정답입니다.',
      en: 'Peaks α and β share [M+H]+ 201.1598 but differ in nature. α elutes right beside the API (2.16 min) and dissociates when cone voltage (declustering potential) is raised: a non-covalent gas-phase adduct. β elutes at 3.45 min, survives higher cone voltage, loses water first and never forms in neutral MeOH/water. β is therefore the covalent ethylamidine formed in the alkaline MeCN diluent; change the diluent and revalidate solution stability.'
    }
  }
];
const SEASON2_ARTIFACT_EPISODES = RAW_ARTIFACT_EPISODES.map(enrichCase);

// --- core/scoring.js ---
// Verdict evaluation, detective rank scoring (S/A/B/C), and resilient localStorage persistence
const STORAGE_KEY = 'lcms_peak_detective_v1_progress';
function evaluateVerdict(caseData, submission, metadata = {}) {
  const { suspectId = '', pathwayId = '', capaId = '' } = submission || {};
  const ans = caseData.answer;

  const suspectOk = suspectId === ans.suspectId;
  const pathwayOk = pathwayId === ans.pathwayId;
  const capaOk = capaId === ans.capaId;
  const correctCount = (suspectOk ? 1 : 0) + (pathwayOk ? 1 : 0) + (capaOk ? 1 : 0);

  const attempts = Math.max(1, Number(metadata.attempts || 1));
  const usedHints = Boolean(metadata.usedHints);

  let score = correctCount * 30;
  if (correctCount === 3) {
    score = 100 - Math.min(20, (attempts - 1) * 8) - (usedHints ? 5 : 0);
  } else if (correctCount === 2) {
    score = Math.max(55, 72 - (attempts - 1) * 5);
  } else if (correctCount === 1) {
    score = 35;
  } else {
    score = 10;
  }

  let rank = 'C';
  if (correctCount === 3 && score >= 95) rank = 'S';
  else if (correctCount === 3) rank = 'A';
  else if (correctCount === 2) rank = 'B';

  return {
    passed: correctCount === 3,
    correctCount,
    totalCount: 3,
    suspectOk,
    pathwayOk,
    capaOk,
    score,
    rank
  };
}
function createEmptyProgress() {
  return {
    version: 1,
    cleared: {}, // caseId -> { rank, score, attempts, clearedAt }
    seedClearedCount: 0,
    lastCaseId: 'case-01',
    lastSeed: 'SEED-20261213'
  };
}
function loadProgress(storage) {
  if (!storage) return createEmptyProgress();
  try {
    const raw = storage.getItem(STORAGE_KEY);
    if (!raw) return createEmptyProgress();
    const parsed = JSON.parse(raw);
    if (!parsed || typeof parsed !== 'object' || Array.isArray(parsed)) {
      return createEmptyProgress();
    }
    const base = createEmptyProgress();
    if (parsed.cleared && typeof parsed.cleared === 'object' && !Array.isArray(parsed.cleared)) {
      for (const [k, v] of Object.entries(parsed.cleared)) {
        if (typeof k === 'string' && v && typeof v === 'object' && typeof v.rank === 'string') {
          base.cleared[k.slice(0, 40)] = {
            rank: ['S', 'A', 'B', 'C'].includes(v.rank) ? v.rank : 'A',
            score: Number.isFinite(Number(v.score)) ? Math.max(0, Math.min(100, Number(v.score))) : 80,
            attempts: Number.isFinite(Number(v.attempts)) ? Math.max(1, Number(v.attempts)) : 1,
            clearedAt: typeof v.clearedAt === 'string' ? v.clearedAt.slice(0, 40) : ''
          };
        }
      }
    }
    if (Number.isFinite(Number(parsed.seedClearedCount))) {
      base.seedClearedCount = Math.max(0, Math.floor(Number(parsed.seedClearedCount)));
    }
    if (typeof parsed.lastCaseId === 'string') {
      base.lastCaseId = parsed.lastCaseId.slice(0, 40);
    }
    if (typeof parsed.lastSeed === 'string') {
      base.lastSeed = parsed.lastSeed.slice(0, 32);
    }
    return base;
  } catch {
    return createEmptyProgress();
  }
}
function saveProgress(storage, progress) {
  if (!storage) return false;
  try {
    storage.setItem(STORAGE_KEY, JSON.stringify(progress));
    return true;
  } catch {
    return false;
  }
}
function resetProgress(storage) {
  const empty = createEmptyProgress();
  if (storage) {
    try {
      storage.removeItem(STORAGE_KEY);
    } catch {
      // ignore storage errors
    }
  }
  return empty;
}

// --- core/i18n.js ---
// Bilingual UI dictionary (KO / EN) for LC-MS Peak Detective
const I18N = {
  ko: {
    appTitle: 'LC-MS Peak Detective',
    appSubtitle: '크로마토그램 미지 불순물 피크 추리 시뮬레이터',
    clearedBadge: '사건 해결',
    // 10-second onboarding guide
    guideTitle: '10초 추리 가이드',
    guideStep1: '1. 크로마토그램에서 피크를 누르고 UV/TIC·희석액 대조를 비교하세요.',
    guideStep2: '2. 우측 HRMS에서 Δm/z·M+2 동위원소와 CID MS/MS 조각을 확인하세요.',
    guideStep3: '3. 하단 공정 기록서를 읽고 용의자(1~4)·발생 경로·CAPA를 제출하세요.',
    guideHide: '가이드 접기',
    guideShow: '10초 가이드',
    // Smart 2-stage hints
    hintBtnStage1: '단서 힌트 1/2 (H)',
    hintBtnStage2: '단서 힌트 2/2 (H)',
    hintAllShown: '단서 2/2 열람 완료',
    hintPenaltyNote: '힌트 열람 시 최고 점수 -5점 (단축키 H)',
    // Chromatogram legend & shortcuts
    legendUv: 'UV 254 nm',
    legendTic: 'TIC (MS/CAD)',
    legendBlank: 'Blank 점선',
    legendDiluent: '희석액 대조 점선',
    shortcutBar: '단축키: 1~4 용의자 선택 · H 단계 힌트 · Enter 판결 제출',
    // Mobile quick panel switcher
    mobTabAll: '전체 보기',
    mobTabChrom: '크로마토그램',
    mobTabMs: '질량스펙트럼',
    mobTabVerdict: '단서 · 판결',
    // Structured CMC report
    cmcMechTitle: '왜 생겼는가 (발생 메커니즘)',
    cmcPrevTitle: '현업 공정 예방 대책 (CAPA)',
    cmcRegTitle: 'ICH · 규제 실무 포인트',
    seedChallenge: '시드 챌린지',
    seedPlaceholder: '예: SEED-20261213',
    seedApply: '시드 로드',
    seedRandom: '새 시드',
    deltaCalcBtn: 'ΔDa 계산기',
    resetBtn: '초기화',
    resetConfirm: '모든 사건 진행 기록을 초기화할까요?',
    themeLight: '라이트',
    themeDark: '다크',
    // Panels
    panelChrom: 'HPLC 크로마토그램 뷰어',
    panelMs: 'HRMS & CID MS/MS 오실로스코프',
    panelInvest: '공정 단서 · 용의자 2D 구조 · CAPA 판결',
    // Mobile tabs
    mobTabChrom: '크로마토그램',
    mobTabMs: '질량스펙트럼',
    mobTabVerdict: '단서 · 판결',
    // Chromatogram controls
    modeUv: 'UV 254 nm',
    modeTic: 'TIC (MS/CAD)',
    toggleBlank: 'Blank 겹쳐보기',
    toggleDiluent: '희석액 대조',
    clickPeakHint: '피크 마커를 클릭해 해당 RT의 HRMS / MS2 스펙트럼을 분석하세요.',
    selectedPeak: '선택 피크',
    rtLabel: 'RT',
    rrtLabel: 'RRT',
    areaLabel: 'Area%',
    // MS controls
    tabMs1: 'MS1 동위원소 확대',
    tabMs2: 'CID MS/MS 단편화',
    cidEnergy: 'CID 충돌 에너지',
    precursorSurvival: '모이온 생존율',
    deltaFromApi: 'API 대비 Δm/z',
    exactMass: '이론 [M+H]+',
    formulaLabel: '분자식',
    isoTableOffset: '동위원소',
    isoTableMz: 'm/z',
    isoTableRel: '상대강도(%)',
    fragTableMz: '조각 m/z',
    fragTableLoss: '중성 손실',
    fragTableNote: '해석',
    // Investigation tabs
    tabBrief: '배치 공정 기록서',
    tabSuspects: '용의자 구조 (4선지)',
    tabVerdict: '추리 제출 & 판결',
    toggleHighlight: '변화 부위 강조',
    apiRefCard: '기준 주성분 (API)',
    selectSuspect: '1. 미지 피크 정체 (용의자 분자 선택)',
    selectPathway: '2. 불순물 발생 경로 선택',
    selectCapa: '3. 최적 시정조치 (CAPA) 선택',
    submitVerdict: '판결 제출',
    nextCaseBtn: '다음 사건으로',
    retryBtn: '다시 추리하기',
    selectAllWarning: '용의자 분자, 발생 경로, CAPA 3항목을 모두 선택해 주세요.',
    verdictPass: '사건 해결! 완벽한 분석 동정입니다.',
    verdictPartial: '일부 추리가 어긋났습니다. 스펙트럼과 공정 노트를 다시 대조해 보세요.',
    rankLabel: '탐정 랭크',
    scoreLabel: '점수',
    checkSuspect: '분자 정체',
    checkPathway: '발생 경로',
    checkCapa: '시정조치(CAPA)',
    correct: '일치',
    incorrect: '불일치',
    explanationTitle: '분석화학 해설 리포트',
    // Delta calculator popover
    calcTitle: 'ΔDa 화학식 치환 추론기',
    calcDesc: 'API 대비 Δm/z 값(예: +14.0157, -33.9610, +25.0516, 0.0000) 또는 분자식을 입력하세요.',
    calcDeltaPlaceholder: 'Δm/z 입력 (예: -33.9610)',
    calcFormulaPlaceholder: '분자식 입력 (예: C12H15NO3)',
    calcMatchBtn: 'ΔDa 검색',
    calcFormulaBtn: '질량 계산',
    calcNoMatch: '허용 오차(±0.05 Da) 내 일치하는 표준 치환 반응이 없습니다.',
    calcFormulaError: '올바른 원소 기호(C, H, N, O, F, P, S, Cl, Br, I)로 입력하세요.',
    calcClose: '닫기',
    diffIntro: '입문',
    diffEasy: '초급',
    diffMedium: '중급',
    diffHard: '고급',
    diffMaster: '마스터',
    diffChallenge: '시드',
    cutsceneBtn: '시네마 컷신',
    cutsceneExpandBtn: '크게 보기',
    cutsceneSkipBtn: '건너뛰기 (Esc)',
    cutsceneSkipBase: '건너뛰기',
    cutsceneReelLabel: '시네마 컷신 장면 목록',
    cutsceneModeLoop: '무음 루프 재생',
    cutsceneModeReduced: '정지 포스터 모드',
    cutsceneModeStill: '시네마 스틸',
    // Season 2 chapter selector & literature evidence card
    seasonNavLabel: '시즌 챕터 선택',
    season1Tab: '시즌 1: 분석 추리 기초 (6 Cases)',
    season2Tab: '시즌 2 · 허가 의약품과 분석 오류 (11건)',
    litCardTitle: '실제 문헌 근거 & 현업 QC/CMC 실무 팁',
    litMetricLabel: '핵심 분석 지표',
    litQcTipLabel: '현업 QC/CMC 실무 팁'
  },
  en: {
    appTitle: 'LC-MS Peak Detective',
    appSubtitle: 'Chromatogram Unknown Impurity Investigation Simulator',
    clearedBadge: 'Solved',
    // 10-second onboarding guide
    guideTitle: '10-Second Mission Guide',
    guideStep1: '1. Click peaks on the chromatogram and toggle UV/TIC or diluent overlays.',
    guideStep2: '2. Inspect Δm/z, M+2 halogen isotopes, and CID MS/MS fragments on the right.',
    guideStep3: '3. Cross-check the batch log, pick Suspect (1–4) + Pathway + CAPA, and submit.',
    guideHide: 'Hide Guide',
    guideShow: '10s Guide',
    // Smart 2-stage hints
    hintBtnStage1: 'Clue Hint 1/2 (H)',
    hintBtnStage2: 'Clue Hint 2/2 (H)',
    hintAllShown: 'All 2/2 Clues Open',
    hintPenaltyNote: 'Using hints deducts 5 pts (Shortcut: H)',
    // Chromatogram legend & shortcuts
    legendUv: 'UV 254 nm',
    legendTic: 'TIC (MS/CAD)',
    legendBlank: 'Blank dashed',
    legendDiluent: 'Diluent control dashed',
    shortcutBar: 'Shortcuts: 1–4 pick suspect · H reveal hint · Enter submit verdict',
    // Mobile quick panel switcher
    mobTabAll: 'All Panels',
    mobTabChrom: 'Chromatogram',
    mobTabMs: 'Mass Spec',
    mobTabVerdict: 'Clues & Verdict',
    // Structured CMC report
    cmcMechTitle: 'Root Mechanism (Why It Formed)',
    cmcPrevTitle: 'Process Prevention (CMC CAPA)',
    cmcRegTitle: 'Regulatory / ICH Takeaway',
    seedChallenge: 'Seed Challenge',
    seedPlaceholder: 'e.g. SEED-20261213',
    seedApply: 'Load Seed',
    seedRandom: 'Random Seed',
    deltaCalcBtn: 'ΔDa Calc',
    resetBtn: 'Reset',
    resetConfirm: 'Reset all solved case progress?',
    themeLight: 'Light',
    themeDark: 'Dark',
    // Panels
    panelChrom: 'HPLC Chromatogram Viewer',
    panelMs: 'HRMS & CID MS/MS Oscilloscope',
    panelInvest: 'Process Clues · 2D Suspect Structures · CAPA Verdict',
    // Mobile tabs
    mobTabChrom: 'Chromatogram',
    mobTabMs: 'Mass Spec',
    mobTabVerdict: 'Clues & Verdict',
    // Chromatogram controls
    modeUv: 'UV 254 nm',
    modeTic: 'TIC (MS/CAD)',
    toggleBlank: 'Overlay Blank',
    toggleDiluent: 'Diluent Branch',
    clickPeakHint: 'Click any peak marker to inspect its HRMS isotope envelope & CID MS/MS spectrum.',
    selectedPeak: 'Selected Peak',
    rtLabel: 'RT',
    rrtLabel: 'RRT',
    areaLabel: 'Area%',
    // MS controls
    tabMs1: 'MS1 Isotope Zoom',
    tabMs2: 'CID MS/MS Fragments',
    cidEnergy: 'CID Collision Energy',
    precursorSurvival: 'Precursor Survival',
    deltaFromApi: 'Δm/z vs API',
    exactMass: 'Exact [M+H]+',
    formulaLabel: 'Formula',
    isoTableOffset: 'Isotope',
    isoTableMz: 'm/z',
    isoTableRel: 'Rel Int (%)',
    fragTableMz: 'Frag m/z',
    fragTableLoss: 'Neutral Loss',
    fragTableNote: 'Assignment',
    // Investigation tabs
    tabBrief: 'Batch Process Log',
    tabSuspects: 'Suspect Structures (4)',
    tabVerdict: 'Submit Verdict',
    toggleHighlight: 'Highlight Site',
    apiRefCard: 'Reference API',
    selectSuspect: '1. Identify Unknown Peak (Select 1 of 4)',
    selectPathway: '2. Select Root-Cause Pathway',
    selectCapa: '3. Select Optimal CAPA',
    submitVerdict: 'Submit Verdict',
    nextCaseBtn: 'Next Case',
    retryBtn: 'Revise Verdict',
    selectAllWarning: 'Please select a suspect molecule, root-cause pathway, and CAPA.',
    verdictPass: 'Case Solved! Verified analytical identification.',
    verdictPartial: 'Mismatch detected. Cross-check the spectrum and batch log clues.',
    rankLabel: 'Detective Rank',
    scoreLabel: 'Score',
    checkSuspect: 'Structure',
    checkPathway: 'Pathway',
    checkCapa: 'CAPA',
    correct: 'Match',
    incorrect: 'Mismatch',
    explanationTitle: 'Analytical Chemistry Report',
    // Delta calculator popover
    calcTitle: 'ΔDa Mass-Shift & Formula Calculator',
    calcDesc: 'Enter Δm/z (e.g., +14.0157, -33.9610, +25.0516, 0.0000) or any molecular formula.',
    calcDeltaPlaceholder: 'Enter Δm/z (e.g. -33.9610)',
    calcFormulaPlaceholder: 'Enter formula (e.g. C12H15NO3)',
    calcMatchBtn: 'Match ΔDa',
    calcFormulaBtn: 'Compute m/z',
    calcNoMatch: 'No standard chemical transformation found within ±0.05 Da.',
    calcFormulaError: 'Use valid element symbols (C, H, N, O, F, P, S, Cl, Br, I).',
    calcClose: 'Close',
    diffIntro: 'Intro',
    diffEasy: 'Basic',
    diffMedium: 'Interm.',
    diffHard: 'Adv.',
    diffMaster: 'Master',
    diffChallenge: 'Seed',
    cutsceneBtn: 'Cutscenes',
    cutsceneExpandBtn: 'Theater View',
    cutsceneSkipBtn: 'Skip (Esc)',
    cutsceneSkipBase: 'Skip',
    cutsceneReelLabel: 'Cinematic Cutscene Reel',
    cutsceneModeLoop: 'Silent Loop',
    cutsceneModeReduced: 'Static Poster Mode',
    cutsceneModeStill: 'Cinema Still',
    // Season 2 chapter selector & literature evidence card
    seasonNavLabel: 'Season Selector',
    season1Tab: 'Season 1: Core LC-MS Cases (6 Cases)',
    season2Tab: 'Season 2: Real-World Drugs & Artifacts (11 Cases)',
    litCardTitle: 'Literature Evidence & QC/CMC Practice Tip',
    litMetricLabel: 'Key Analytical Metric',
    litQcTipLabel: 'QC/CMC Practice Tip'
  }
};
function t(lang, key) {
  const dict = I18N[lang] || I18N.ko;
  return dict[key] ?? I18N.en[key] ?? key;
}
function pickLang(obj, lang) {
  if (!obj) return '';
  if (typeof obj === 'string') return obj;
  return obj[lang] ?? obj.ko ?? obj.en ?? '';
}

// --- core/cutscene-media-bundle.js ---
// Zero-CDN Offline Cutscene Media Asset Bundle (Bundled from local Flow clips)
const CUTSCENE_MEDIA_BUNDLE = {
  "intro_injection": {
    "slotId": "g03_01_late_night_injection",
    "videoSrc": "data:video/mp4;base64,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",
    "posterSrc": "data:image/webp;base64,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",
    "videoMime": "video/mp4",
    "videoBytes": 47207,
    "videoSha256": "3a2e3829a8eabf78b277248cacc6193f930e0e5a28df8c193bbbcdaac3893bdd",
    "posterBytes": 9666,
    "posterSha256": "2f9d10bc83d216e72087c006ec09c3ac25484ac83ea91b55e37ccbdc45cc997e"
  },
  "alert_peak": {
    "slotId": "g03_02_unknown_peak_alert",
    "videoSrc": "data:video/mp4;base64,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",
    "posterSrc": "data:image/webp;base64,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",
    "videoMime": "video/mp4",
    "videoBytes": 98314,
    "videoSha256": "d60f59a21c7c5bf23d42b6a1bc362ef7a5961e2b79e92669bd272764bb68fb9e",
    "posterBytes": 12272,
    "posterSha256": "7a2be30b1ddfabc9a7a0f6372bee85484a73d1d81c205da3cd4732b499f14d1e"
  },
  "ending_solved": {
    "slotId": "g03_03_case_solved_puzzle",
    "videoSrc": "data:video/mp4;base64,AAAAIGZ0eXBpc29tAAACAGlzb21pc28yYXZjMW1wNDEAAAcUbW9vdgAAAGxtdmhkAAAAAAAAAAAAAAAAAAAD6AAAD6AAAQAAAQAAAAAAAAAAAAAAAAEAAAAAAAAAAAAAAAAAAAABAAAAAAAAAAAAAAAAAABAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAgAABj50cmFrAAAAXHRraGQAAAADAAAAAAAAAAAAAAABAAAAAAAAD6AAAAAAAAAAAAAAAAAAAAAAAAEAAAAAAAAAAAAAAAAAAAABAAAAAAAAAAAAAAAAAABAAAAAAoAAAAFoAAAAAAAkZWR0cwAAABxlbHN0AAAAAAAAAAEAAA+gAAAEAAABAAAAAAW2bWRpYQAAACBtZGhkAAAAAAAAAAAAAAAAAAAoAAAAoABVxAAAAAAAR2hkbHIAAAAAAAAAAHZpZGUAAAAAAAAAAAAAAABJU08gTWVkaWEgZmlsZSBwcm9kdWNlZCBieSBHb29nbGUgSW5jLgAAAAVHbWluZgAAABR2bWhkAAAAAQAAAAAAAAAAAAAAJGRpbmYAAAAcZHJlZgAAAAAAAAABAAAADHVybCAAAAABAAAFB3N0YmwAAADHc3RzZAAAAAAAAAABAAAAt2F2YzEAAAAAAAAAAQAAAAAAAAAAAAAAAAAAAAACgAFoAEgAAABIAAAAAAAAAAEVTGF2YzYzLjI0LjEwMCBsaWJ4MjY0AAAAAAAAAAAAAAAY//8AAAA6YXZjQwFkABb/4QAdZ2QAFqzZgKAv+WagIaDIAAADAAgAAAMBQHixbNABAAZo6XhEsiz9+PgAAAAAE2NvbHJuY2x4AAEADQAGAAAAABRidHJ0AAAAAAACGGgAAAAAAAAAGHN0dHMAAAAAAAAAAQAAAFAAAAIAAAAAFHN0c3MAAAAAAAAAAQAAAAEAAAKIY3R0cwAAAAAAAABPAAAAAQAABAAAAAABAAAKAAAAAAEAAAQAAAAAAQAAAAAAAAABAAACAAAAAAEAAAgAAAAAAgAAAgAAAAABAAAKAAAAAAEAAAQAAAAAAQAAAAAAAAABAAACAAAAAAEAAAoAAAAAAQAABAAAAAABAAAAAAAAAAEAAAIAAAAAAQAACgAAAAABAAAEAAAAAAEAAAAAAAAAAQAAAgAAAAABAAAKAAAAAAEAAAQAAAAAAQAAAAAAAAABAAACAAAAAAEAAAoAAAAAAQAABAAAAAABAAAAAAAAAAEAAAIAAAAAAQAACgAAAAABAAAEAAAAAAEAAAAAAAAAAQAAAgAAAAABAAAKAAAAAAEAAAQAAAAAAQAAAAAAAAABAAACAAAAAAEAAAYAAAAAAQAAAgAAAAABAAAKAAAAAAEAAAQAAAAAAQAAAAAAAAABAAACAAAAAAEAAAoAAAAAAQAABAAAAAABAAAAAAAAAAEAAAIAAAAAAQAABgAAAAABAAACAAAAAAEAAAoAAAAAAQAABAAAAAABAAAAAAAAAAEAAAIAAAAAAQAACgAAAAABAAAEAAAAAAEAAAAAAAAAAQAAAgAAAAABAAAGAAAAAAEAAAIAAAAAAQAACgAAAAABAAAEAAAAAAEAAAAAAAAAAQAAAgAAAAABAAAKAAAAAAEAAAQAAAAAAQAAAAAAAAABAAACAAAAAAEAAAYAAAAAAQAAAgAAAAABAAAKAAAAAAEAAAQAAAAAAQAAAAAAAAABAAACAAAAAAEAAAoAAAAAAQAABAAAAAABAAAAAAAAAAEAAAIAAAAAAQAACgAAAAABAAAEAAAAAAEAAAAAAAAAAQAAAgAAAAAcc3RzYwAAAAAAAAABAAAAAQAAAFAAAAABAAABVHN0c3oAAAAAAAAAAAAAAFAAABv8AAAFhgAAAPsAAACIAAAAuQAABR8AAAB9AAAAxgAAB2MAAAEdAAABGAAAANsAAAftAAABWAAAAQsAAADTAAAHvgAAAagAAADjAAAAxAAACPsAAAHCAAABFgAAASsAAAflAAABfwAAAOQAAADEAAAIYQAAAXgAAAEsAAAAuAAACSYAAAGaAAABDQAAANwAAAW+AAAA4gAACVUAAAGxAAABIQAAAOwAAAlRAAABtwAAAQsAAADOAAAGYQAAAOcAAAl6AAABtQAAATAAAADiAAAJvwAAAbgAAAEmAAAA4AAABakAAADNAAAJQgAAAgkAAAE7AAAA8AAACVoAAAI9AAABUwAAAQwAAAYJAAAA/wAACWoAAAJ2AAABZAAAAQ0AAAf2AAACjQAAAVkAAAEVAAAE+wAAArYAAAETAAABdwAAABRzdGNvAAAAAAAAAAEAAAdEAAAAYnVkdGEAAABabWV0YQAAAAAAAAAhaGRscgAAAAAAAAAAbWRpcmFwcGwAAAAAAAAAAAAAAAAtaWxzdAAAACWpdG9vAAAAHWRhdGEAAAABAAAAAExhdmY2My4xNi4xMDAAAAAIZnJlZQABDDxtZGF0AAACrgYF//+q3EXpvebZSLeWLNgg2SPu73gyNjQgLSBjb3JlIDE2NSByMzIyMyAwNDgwY2IwIC0gSC4yNjQvTVBFRy00IEFWQyBjb2RlYyAtIENvcHlsZWZ0IDIwMDMtMjAyNSAtIGh0dHA6Ly93d3cudmlkZW9sYW4ub3JnL3gyNjQuaHRtbCAtIG9wdGlvbnM6IGNhYmFjPTEgcmVmPTUgZGVibG9jaz0xOjA6MCBhbmFseXNlPTB4MzoweDExMyBtZT1oZXggc3VibWU9OCBwc3k9MSBwc3lfcmQ9MS4wMDowLjAwIG1peGVkX3JlZj0xIG1lX3JhbmdlPTE2IGNocm9tYV9tZT0xIHRyZWxsaXM9MiA4eDhkY3Q9MSBjcW09MCBkZWFkem9uZT0yMSwxMSBmYXN0X3Bza2lwPTEgY2hyb21hX3FwX29mZnNldD0tMiB0aHJlYWRzPTkgbG9va2FoZWFkX3RocmVhZHM9MSBzbGljZWRfdGhyZWFkcz0wIG5yPTAgZGVjaW1hdGU9MSBpbnRlcmxhY2VkPTAgYmx1cmF5X2NvbXBhdD0wIGNvbnN0cmFpbmVkX2ludHJhPTAgYmZyYW1lcz0zIGJfcHlyYW1pZD0yIGJfYWRhcHQ9MSBiX2JpYXM9MCBkaXJlY3Q9MyB3ZWlnaHRiPTEgb3Blbl9nb3A9MCB3ZWlnaHRwPTIga2V5aW50PTI1MCBrZXlpbnRfbWluPTIwIHNjZW5lY3V0PTQwIGludHJhX3JlZnJlc2g9MCByY19sb29rYWhlYWQ9NTAgcmM9Y3JmIG1idHJlZT0xIGNyZj0zMC4wIHFjb21wPTAuNjAgcXBtaW49MCBxcG1heD02OSBxcHN0ZXA9NCBpcF9yYXRpbz0xLjQwIGFxPTE6MS4wMACAAAAZRmWIhAAj//47s8CmBqIv0F2ep3EpVxyMj/Q3kbaKHvYJDkoEO/ok7Qs5vsf0RF7hgtce5087bFrEkt3VzDmh8N2uK93x6HBuZdXfI/DDLNzQej87w6ebHjW4ifCxV1KdwvoIzc9HheBS5G/TwlPaAF7uVD+fjRoy9sUgzFAbG7dduVHu2C+o9Ne1iZRv/9aj+ucvP4VMyR0spurWvL4WBuj8MZiA/VYLmbHjZswncbnHFfzwrYIqk9P0vhGhdZ/vMDIvwOyxpHvx0QmROExQA+yqhCS9jZ3mkQt2xPnhRyAVRDqua57zs8GTqftwvx2ONgNX0pSfmX28cJ9R6VcWwMkFM1UxCpuXHb0rCHax7jhcUddX4qmwAxsFc4YuXGlidvc/0SXi3t+tyywXIpfnoWd9lxqBDIuuI7q2H1+lFe0lgoNwyUJtKiCbiIt4wJMGVsPvti/38oKh4iCFMC5nZFgMuOzbrDRlX9x2oEg6I3Z3og/G3MSPsnpODjyeeDveJBPt5vqrgIvIJOykHCt96xK41r3YIorP+QZP3PLVsLoR2zzrYFnxAIQRv/trdUHjwnGpKCLidGjMei+hlW4/04SApU23aSBN7mv3vkJKPMD5XQ4ULeoknEzkFVBlMcunJwPZhv3NkC1HTzuzbCRdK8FnqpLcLxs9fEuwhVbl81PoE6lLqJlcDT4jDAM+xKRM04BI9z58uUgaISbUPqydzIgJYIgye8f/Hb3Ro8tGJ46ZwIZcLbOBiMHVXoKEiSEfagAj82n02Uobb8yYk/BRrBD0V9vbOfOFNiq88dbZYFC7F6NWp38pcdwHAf3UZDWizccVUQTxP6vWILLFPbH2EtxLsgvSAm7aAagYZoy0ufiIm8bZmpXJnIbnPPbWpgrOsLA6bmvTqkw4T7VPVWP3YcIQNmjQJVj2H8zGOsv9SnSxFEYW11jS5r/JWwaGz4inN+eELHQU1xg0MhGJlrpgz3/CF3yrgGdyL/OCik2vXEQ8pBCbCHQSwSq1+BstPqPwnfoIfR6eujMuwWIVrOBodRPV2J6siHZ2js25vXIpA+IcLX8+1qMhNXXl/Z+SVYyZfn4+hDd7auq7to6lMTVtIDfYp+zy0Qe30iRQo5W5m1YGjsjCG62PaYFFdzD7wPr2OCyyFWxyr7zZY/N0fEhA7aSGj7VWRn8yl4RFB58q6qrh83oxA1tvuI6xaBEfqrndpINc3zNapzH7rhyzdiKFQ74+D1O537K4oFLz5+DVo8qgIoAEDUC/OvcTH2/yWw/YZL4CN4+4f98rpoYl1SmXNiEVeQXbACJxQz0MIXj86a0SayUyOLetPBok72OuMnqEY1riD5uuIEu9MQ35MIt0+1/Cr52Qxtw9HEX2Pc2m6zmMQq/46OZ3xAv9qqWL2Gu3hUJlAaf60GJzZlRUZE9ChfCox0iyLIT9uWn2IFXjxvX+4OyLf8kwL4GCN0dbPLymvodfoXLXZdL3AzgOHzwfWXUTfwSGCR5MQ4W5YaFlfJskFctcogQPbO52VmwWbsc6iXDgUi6IUdJHtdlr79zwV/DM+9cq4KzXstIzvwuOK0I7pv2RK7maiOt9TnH5+mF8AdaynuBcZ7uxL5sZnKSEackR00PV9D+q3H11B9d3cttEWD5Grf5aXtw5cG8eE3s4aYoXKjJWsQY29DalVNqX4GQnlfWmrbu04u+05IZbBxHTy1y4eyGP5F/+Kj2tOCUMdp9/QlkyH3a6oPJ3UJ4BmrSEFH+J13XcxO0AYx+gJw2/LQR0LCFinlxlYByMez/qLqCltjLDTxK5mHno39cTx/MLvbgll1JEGySvMD9V2PKqCkcVdfr8XvM17ZYpn+N0CYtDdlpt1XMUQitt4m7aMgmPli3TbzBhK7ho9H610BE3NyqgdV9wNiRtIdf4nxMgLDea3xfm+B6CeSG3rP8BigdYWcioCrNRyGYBZF7mghmM1zCtyBHemSD4MVHdvhAvGeFcy/JEmpnhSUDfbTB3699L8yey8jBrTKJu+xjSzHEEBCMOTceRsbQyOitB59PilQcyW8SYAqHGADDtAAS8ZNhiXe5u1WfAZjBWOQX7v5M8tY2uvHiQKa37jKzvyrJ35soRI8nhx/XRIDZ6jjdHUwfKbLk/NnktlpPiXkqm2iy1pMtGPrJLyRaWkHeujr9gkerO2ilKM22b4koJqgBRODyhNyfRWAOcPFKUBKZBPfyQdEmdZqFM+GgMao7K6BhAxUIdVtoZ0tJOdJeMGXtD6X/mLrcCay6D8K8uq39ee33avooomSQwjczrPIRxIIrtAsiF98404hcslLYnuW8gtROafrCYPWLWvu+yKCJ6BV//5uw0aUfKdMXP/fzdwapqV8Yv/hxEQWHvtDBewXtxJRtDTuL2Paewt81gxBmhk8ckeDvMy/OTZYCJ3fyvPNeQu30RM4S2PK+eJ3HSAuWvnVStJlRrsyDOs72NxmAK5DcHuleuQuXjNhgFjuCq+6Vy4lWA9hY9ccuhlS7y/TtgAspZ2GW3LlYnlDZT8+JmR31rTDzY2tCGzJZvj9OfO4FCDdSOw1XZGl/UOj85omurGOFJdXLZNaFs27yBMSrK+ofkJeOd1Jek97okMmr5L/yiVdvj0Lc7bCKdPmTRyEhuHTy0JNAbRa6ZKmQ1suyzXmvTdzLgPs3wH4BKothSvFQBjQvNAV9kFT0j2UEywUAQZO/x3rRKL57PVmz8eYGTqMvtRrrDsQS/A3ouYxSY2sQpdvcMBr7PdmqnDoDO2yVekU9Ap5BRH8njT/TfV0peTMdvDiB/W1yJIAMKXaVSD78XtK0jFpOUPDnexNRHMPhAd8CD2CY7678QZnbDRoZrjFBynLxwff8vGR0a9Olgeuk99THbcUXCuKOv4nJk9y82S95+AZlCpMUZQfdBk8ktV8CukpGwTW5YbV9ozoW89MDj/oMoiaBPRH9OkTaYOCDdkkDjorn7kgboxjwN5CT0dYMddeE/dFJcv+nHeA6xrqZEMbZvkmAbasCTmnfSFosna7a2+ddqJxQmCXlS+kvcXrHa0TRVugEml4JoBE2G1FCUgaTKAj5jktJeFpOCMuxmuURbRKBb1dxsCYSU4QVW4e3I3ry0VfB/65JZIC1z0pcskYE3Q6QbAzHvMM6m8F517/awbEeyGMAzAqNUEAfyraTHHuuUWAP9ZMbRLTTAnN5h+coVsrflyOa+jcANijLO2/62V3Jwofo09+/BSH2fLrnbJbtH5LKPpbHucINCyn7aedrMgbbl7oCBfdkmpS3AzKVsr16KyQm5JQipYIxu/BC1itlyhRNOPMtK7yQKBTO0rJBG6JKbdb7TcIOKadhVEUlyxR5f/OmdJP9raKC0dw0bdjgnof3H/nX3yckNlpBPd4JPvqyA0srGseyHK/lCfrBMbLbVkjmuCFv3WPzQF8/BrCMUl3IL8c1ToiYvuZ44LjklXBvVlMGobbf0PIDgmQEUgMyp4jtgGHJPUvhRxmyOgUQy5X+/Egla/jAWTxLDeHWSqTgid25HCJbgZc3/LBFu4RFIgmOZreMtNbWFxSWnvS12bwdhKtX6RajnOBDWcQc8mFZMq9ObOIxaiZKAhtzSwvYZ+0oZTAZ0mnX4Zby43l81+h15ulzD2C2SAh/bdBu4LJ3C9uoQp++f+zf1WPlAlbIa5TbzUZrvU/8uhFNl2VCmTIEcxNuaCO2UREhKM2b9KcDlIoQm/y8A+uMKqWvPVmFkBCDP1mQbuk1sc8cCNO6lpez1E+GPpsK09jZW9kvmL/8/5pvqnkbXgcFH+BIlRfPmaAwbUOLGk1/N08yaP1v1aRk0nvCODm0PJbbamiXvUdTNHET+K075zr3dFNz6fWbNVfvucgH8nuspqJKw7+MfE+jVOl3AgokAANVSXlivIJ8s5PJUJh0+ylTUIwpM+VF6q+CKWAB+BkcQLz8ZFvnIIPmQA+XC/+joMRQ5WNrDgHFli619fnN7CvS7rflcUqW+t0YPCGLnsVk/2DrOalw4aAgVa3W5+p2ORCg0MzoDjNTgqoa3N0ZCFIR67yUxtQBzwqJDt6No8+kuxNPtVEQV7ZfshnA1NmfXFlG1Z3QNBQe3ROwlzY+VkDcpF0Oj3EQR+rgS1asAIBE+vz5ZJq6XqdvnhraJPb6K6KRt5/peVQIsIFmP08CIetzuoJG+3slDqE9timCBovqRc5eDhdt31udHsJFkKkFvaNjrV+ipPjSbtGi4Utotid+Lnh2MGhqScSBP/9iKVudWeJKi++J3Iu0sSigovxUASMZm+biSPViZuvOKcGqK0EWk2omlaEwo7kwIf8RuQvgcgMzv93t4GYdHnD3ET6cxjBIU26MYAmUBhj0qBhwb5xA5FggJuP2I77ffGeZdBLJ3E3ZMfmfX318v6A+Qil0tJvCacLtj+MA4MhcrNyTfdfxzmyG/xpjkYeUBi3GZjPU8kP7uHu0vU8heDcWlsVDqKsIOR3iQhc61wWYznzerqx9A9UfSPkI//0TtgSe77o4ZWAESA2U5M2J1X/J98qDxGlvOydvuM3ZFOXy3lUc8gtE9G67o2ces4vIYX0k74selASqGr0U+XoxfCGtgOxG5fM/KemChb1f5Bty6q1AngjdwMGPbXAUl9oTNfAe7FZlz+Svu0QQuvqaD/9gl/YtCMuUoIg8brXNuliWsuj5p2914pMbjWQijhRGtJ09FsBdEBKFzszr3sNTpP5+41xt9x0irQT3ueyWFJ9Tr9BWWDFK8nZIdniAJLaHsHOvIwF/cItNao1qUvyQemCcAli2n7tBrIsq4CCneUNmLtJkmKHyywkGU/GNyFG4pZ/exi9irSQPWK2H1ThM7yMFk1kwnH8pBAJC4vxOuRaidTpfNv+7NR2wkoYFqpkBVLiIyGjc4lUUD/6OqjuNwELeE+YMVY8cFtCB28dBrciUunJPjxJ1qab8V2alHB8DwkQKBVdobGbYu04XWEjtSQGEhU0O0/xjtNsOEQ7902yy3ilib/afUb960YLwhd4hQV5bSPnw6vy92532G9ndgQ4mPDMgVQTXnoP5WuvzrwxQL4PRFsfDBxN9Ev9p2A2YVzToBb3KCyWOe/mbwgfYvWiCDs64GZ1cf57zxV7AhjDdqd7e/3vPpYdSEBNGvxahd8YU0gQycDiNnyg8jQ1OF4BjhaFgn630JKbMRb7l5kXE4bHUwRiv3GPXxaO46TbW+4BIG26g1rtLRd8Ll4/QFid8mDFMwxDeGoceM9OWHutBeo0OC7nxB3yDvBZ+ksxq5e6S8BHITAhwTg/HovEIeUmgz70Fx18dqbtJ77J8wPYrDGJ4qPx9dX/GAnYBCPtYw2HwQLFbYkoYexw4Na1SEt7nJKVWBSEKPUcX+f/V6sqevADMYeQDzAIi2XVCFr+U40nOmTO8E1vfJ7zyi2OWzbTVHy3HPpCHVCvn6AFUnx+I6oiNB00b50YyUEnj2W90VBJRVXr1AbZ9VEA9bgQTQ1No0X2pUGaHaofkwPoAmyQfykVe1T7CH/dwRQNZDLYFaD2IZ8XOaoDJTAHGVzJBaOi4xYLjia0hj9+CJfiYmL0XsYh6u8lTvebeDIuSuewq5vZLIrmz1+fmaGMDEXqUHtE21nCeiGmfyIx/qlzPRAvTAThzIthsIJ5HeNHaGN+rOtB4W2BDsdXbLE0KCjPcFAmdj24IAc9CWKWr8L6G+51WE2EWrWzji3/rplngI4fqnX+d8FvRvDr2phabL75bU4X9dmBWdbxXNkNfRYp+Pr9tRPt3MBJe38meQ6am8BQirO3t70sENKZskLp+67IdQW/0CgVySc41InFnxzXZc129qmUFORH8IO6fENgVnjKdZpkn+gw6zNoSo615KU4oiheu94h6d/S8Jc1RGuEHNJe86AmQu95PSudErvMp3WJvdYIfb8HVxNyyCIYD2/0Xds0DQ+DYRoOkptCC/F/E5/lsTdEAw+1NAMphUoo3BhauaX1HuvCavUi9PSaULSdiaH/JUhg+yC+/rxzFUX8ofDeEFlWmQnfVU3npCNq6MxlYIr2MmYbDuCV5XgJM5XZEWuyGOzIxwf3z3nDSu673SsRW3nLI4Abh79nYBEqYLsUoZR95aZLD0eVRvRixLm9gBifLTMEZjIi4AfBlXc39QxyVS3065DmMcX1WxCQrL3qW9a0F6XSvSxHRWyyI800MCmV9MCrdYsTkSHcUn1r2gnhHymJ3+NkoqYbTJiHfQG0QD7o7H7g4VCiALI1Gn0/maXBQXbh87EZcyt1WxqOVglShMxj6rFSq02aZ32K7iUw2VxDf6cWu5GHG5tJVTK0u5r2FPYmc4uinQ4l9I3T/ji0BFcAN+gRtAAOjnesYuiFn0gaz9jaiNUJsCtbUfkHO+jG4o7Y0zja2x7asLqKf/LrCsxhK9JB9XpivCrMDvsaIkvE1SbdW7jYsvbyvF3T0lZlsILWBJiXFrgmsKYB595aXW1K08mZBTCOlJA9dT8mAVmncC0DRFzIuTvvdmUp1mjJUxA+2i1GxIStTFJAdVLxt9Zd0XcwZLxu8z8eLjJNAcaYaf3wLcdmAuv3U4uFSD4gWanh+8URG2OZAom97SoGHgum3da/ARMk/WFHwjeadaH7LJnh3z9Ew6Kwtxd52L7OdLcWdnncRPk2NVm549xH43eaPTb3KQ51M2FX2IH0KAbjpKSriBDS4YC/X4lknPCtsdtu/Fs5Y/GPCyBOMpN9DUvJLmVPl6iyObgg579xBuAThvg0OKOivH793uDWVFRn6W+Dzcd3MIi4ucraIPsqPOj2apZ3l5vse+VDqOC99UJ8BEsiCoWft3TmgiEvyyiHXPO9jRcmJyRkRPwrrE3aSiiJu5iQS3hsv8kLNosUgZCe8H1A1ZSVFjZsiH0awYb8s9w4ycIgFPDOJdZ4hBUH1NPWACpPAoAIRdiG2Gt1IUoYrNcTojQ12UsRUYDaoKZe/32qomhPol8lvBmengoJPWSCBe+SdXqAH8xNueLz+iaS10O3UoyndfHJetKd/JAQRYfVo3w1cxO2qbnWVsK02D/ljIUa+V0Ts1lpQ0knbBOW/wF72nibDV5puYhFZnGJ19y2juRLc/w8/2FDDnp9tQzjBAnNSlBa5myV5Oc4KL4XHCYKFXxeL5eUrcA2KYnDSYpgu5TPxDEezoN2ofKZaTVZ3UC6exF0zbkAtMjQQDrIf9CbD93oSGwolxzQXtZQ9E7d/rOLqwS40y5Y4oRx/xTvVowQ9ueBX502cYuEp5bpBd+GCYlPjVlULJDLvZHte1+7q/m7qpshoJkg9nVO/sTdr6SWCn5yC7LHDRrkmwf3iyHaim8SztVG/OVNw3XfOOZUv55PVrrH1b07pMopqvCQvyj0mrYo+OKmirzoIA1y5eRhBgF/BqbeLzlrd6dt/0lhCsRLvayOmULwZOudmZwgjfZhy5pmKfFsVp2WYb7fYokiYpowBMCVr5I/qTmLCoz9Lp71s7uKfEit1cfnqbtv/QEtZssWz14A76VB76JAylfxsClwm/kCqFtUPbW4mBvAdx1e2OJ6YB4Hyvv02lGpCiR6ORZ2kAv2fcPss5J02gyGro+JW8DHKucu6Z80dyPiLDE22HC3NsKlzWxT8XThiGUYj1AnmhnQXykaWEs8VCwI6dYQb2Q0KtfzFhQOIUmdua8jNI/TF67qSSNb67kEoaokD38c59bv6u4z5ZUo55E+P8rhMo116BdK/tPNc0I8fxrSG3+bqzW/zrNlWHnhylchNkcWRhvo+mNcU46SeU5qw69vYT3+U+3DYZ0BHByZyjnGdWnlx1LRwN6ctOd6fy34FakUXb84UOB/vbUA+f1hUc0npPWJ8UkR0Ie/VhzNnc532MHwa5cj9rWGvB7SovMAxsI3aByzQ8Mnx0ADpROueCvwm0ZUcIXFkk0yGpueVnC8XRuRarWeQBZb4zl6V104T+bIVvoxnrVWVQBl2Ylip0vsj7LdbVMn7QBOm2XK6UYKWLxs6XDj7l++0unpDyR2Y/jUZdvaEeLbtNiU1CEFaBTvILxUGYGWnVQ4zFQ6wDKDs6vV+Bemg7SUwVkGGD5Cju3Wsl9eEbVhKCoyzeEnA/PTADL1do1Jdou07tTN3/E2CJslz7Zr0odFAYt81Ai0dyc2oJR8Kg4N+9PL1peCC72wVvjY1PIpI0SMTjzWuOT7ehKz04RUepBJhIP6tCtGn1umn5BIIjFNeeWVI2k75wvq+wOJX98h/9cQ+uWSak+FNUrj70m6SlnsJpXBRqSFoGnPf4jUThuvJ1NuiRkN9vGPa7Ekwle1iFtgp2DucfyX4tCo671+Cbv5UTKbWt7B3DUCmlCk25HFTd8LsZm1ccrZahXjppWHgHVs4ytO8L9soDLVRRQ3iMxGmbzHqJV0YuLd24UyDXQy67W89nQ+LFDnr2rV6ZAZxIT9dEKE46EHkpFnV6IXQvaUIDTrQORHyKqcBhcpy7NYOyfZsd045Z0YAbTzeXBpXkBrt2i6jshYJVQEqNgMOeNILVJY581i1XQGlO8wNsKXV/wScFr0F1czUcUtOgtuxf7JHbc3JbjspmHFRaA0Dmosecf/9CneKSjbwJvqOK4uwhiIIAzM8xJyGXawmgX6WBAAAFgkGaJGxDv/yEylYKquM6DMkI8YGBHxf1xulmkcGpwBkMwroV5tH7s5ohYaxQDYN76qCz4CwCkHwjrglY1qkTD/UuQJxO+/9PiBd/ErY1ADL4/eKOkCHzr7VKPZBTPuHzPw8X1ysrLYMaCr2KeZGkV4D70i1Mt1ZeaJjdBKy3ukUXIEwFR05dY+UEEA5Kpy7ajAky2xQzeC31QA2ZJ/zA+J6DU1/8KDrkpnfqtxQOlRhl3GkC3Hy6XcARvw6pzI67YD7g+e9AmybSP+hdCSsgqPGpz5ZyQmj+ka+DKaASmyOO+bRWW3PP4Xmt+63MGs29OY+QrK6M2AlbzPYMlQqEPylTRWLZY0PyvJee45CfbHAfEeYAeJLqrHvD8XoZ5wEN17tkqi088lVrnLTvFOtbMrM2zZqxx5m7li3tPsrUaWjMceO8RmoL+TzYo97bMC+6Swgozm/saMV+FUO9CgWNXReceYJa1lKdlsxNXG4y8SWiDGw4m9N4a9xEHL2EWVEJ9SD1Vib2bNcdicuRrvJGPGazdJilEBPVu4APRb47CE/bJXce1QBmrct/jh+FvkKu6WZiU4oIU2bfFTluBheafRfChJUfJOrp8SWBZlCw8fP033yVGdd/lbAWEdVOfhE5+x8Emqr78IRvqsCYDTcoSCvRyPK9nrUQE0pyTrTNr07zwfMGLXEtsHXcckPY6WcGfaJn4yUhq0PiBNxmAIoSIB19H/XsZIoYlRNEV2wMU1lqf2E56O4fWUdS3L+uQdinpHro3vByyc4By5eYCCO0jHannVXXJqygKAGxErfH3IGqwrMZj6G8Whb9t1YjN2okraTGaeP0BjHKQBGz6New8LyleUXLkKCnJs7PX0awj05kXX65bjCwy0dCZ0H95QrdChqGjjkD+CtYZ8RYcwq5jaOYkKN8M34LeK6H7IAvrjj85SN+TlzJFnY1wEzxEB/71rxUNfi1qAFfPUQJAi1pRZ1DIT9KhvNlI7h5mkIUBicHbppgQKLKYbrLYWOBFlDI3lsN2OlaYBCGJLVytXW8RAMdofMGATEC89Zmh2N32U2HUgo1cxOOiPjvWfnAxLF3UoPbBtJKZtX4aGArFvaSMXSt1r6sgucioaRtk28a+7ekrBngrCWgSQPpEkeV3FRzlM1nHJg3Jk4KGgkKQyJHUexCVpft9h+QLiBj2zgM136cN87uHTIyAxElJ5CyJN5sVxL14+7IdhSJvwLLf9e9vRvBfVBX6bTmygPL3agETGjA2FFe17aYw6kb0S3tRG8bPjQ40/5hydKWnorFjwz4pztTgBH/6AvmJTSGjhIlG5nsQf29XKWw+TsI4zVr7LPmJXbmgWNXOBVju3ScoGD01fG9OuL2tQm7b1lpEJuI57QMgOs0Vc3hQF8oCVQENw/CY/WGLLuNp8OIfcp9u0v1XozNJGUF57ZGzo9biQfy3mH5sMqJwM1Q3jxbs7hKvW2Etn+nGRy1UntNdh1EK7+sTGB082H7xim/OPbwTJVEC3VYHEqsXhlCdhJqqyZR5VKKx7nY/UjiKDpDSmfFuTsXYm1JKQ9DEfQVJ0VLDY/OGyLHZRStXT7esbcXgVaQRvszv7te7RP7AZw6REdTN7eF6D/02FslgV7AY7k0eh8v7rsSO7SQ08urvTweq9zsN78IxqEbvUcVXmDQCsJPnwnFC7938mkQJKaKySQ/vNmrcvwhUGAaCORtT5QLDdUbd3MG/ub/9HtAjfociOpOcNVDWNecaKz7xbBc/h4GGzbSFMPvFdulIe/q19zSnOQJhW3dyynYuKkeefSCpB440INdrOjEdgfhD9ijYDFpKBtcRHx76iY/aDBn1SNxFm8DR3zw7rAadBu8K/T4w8V56ebTxExMQwAAAPdBnkI4hn8AqEaze1hnRJpvvXwpK9ZB4q/e3msJGceC1YTypx6KWOwItkFOwu+1kfItTDTwtJO9vWCsJiDWwRB2srl5b+LiUN4PI4Z7M4fGPkYe+bS5OJlAm84TyR8nElQUcdkj6qJiIOO2iKI/fcaZyRFv5N5q8+UgHDBOOcoyId3wlTBYISmmfze7ENT6sW/S+yY3Kscedd7+5QSCDI6MJip48baNkN7On25x+SuYYLpYyIyLGUeuXPHxOs+mFBi9QL7ePz1Z6iAEDnimXrQWj/24fL4sk6AwoU3bMAEAuH+UmOsEkDwfmP+zc75nnPqf0gCFYa9zAAAAhAGeYTRCvwDoYR2IbXpt/qLfPUNPeInY6omwIPZh2kTRb0dCYslGWjD2E3IbV+dUBB3WDw9Ec3E6JeqxIMbltCudblM3ucgzmEWZbPYg7Djb1GdeUFxuxyqZrHW/IrSbRvz9agBbWjeAu7gXE1ABBqFOoINsoF9HGlpB1mtggf1fWHWUgAAAALUBnmNqQr8A5/iMdII6SzJeJYcTdLaWgk+7RMLTNsLcSr5TJVEDbu1ZJuD8vnIVN2TOGs67i+juG+VLiIFrvYcuJWY45478FDHKXllH02UZZWSi0rx23oeFbPXVPcSNBWcA3gZcLt5+CMPvBWQLLcK8oDd79ieFPWYSNt97H+KqeuSgHBjRteLozS4xEMftyLqM++fE5wHNFEIoCVW5xOGRFh/gFqWYT3X8iVndwbgFcCIXiQDBAAAFG0GaZ0moQWiZTAhv/+e3NM5zs7TZCOVogSYjAEfBJLRRJoV6dP2NvoHfHGgJIfx1fbU+SRpX6gfnFfHMXcs72GogW0icPapsAqXkOM5Y7LS7G15qffDVREiMwxFsOXHqJwcvRQhN2cp+I/4wXZRlWqAxICF4kpcW6VBiWQnjPUlFwuKVKfc1VBBwWLvQgtRBZXq+B0zGnufwarSaAFAIe+6Zd5Ni4vaTmBFKmSK1PSIN2kaBMooZhxgc9V+lbeIBU7YaMGq4WIsFXwaW6yRnIUdfmclzciELo0PaBTUUH6sR2DENwY428BErUIyXmr3vCI90JwHvt0/pv5TCCOb/3xNS9Sghr8MEjCMG/703ZD2543awbUoHaBEEtTaDmIC9D0DPbQhzm+R00mSFcPsh01aNzpkphOqs5WP7Bl5WdkpueE7vl9ESisk73ejoqkCtrX1nkexTttkR9t4axpfDBZfQWMY22k9VOkig6btC7encPsSlmoyHoCRz6tWPqveAxvTKlWaOB3p261a2m+5WqerkktevxsSVF99wIkPQImgu9zQ/U+N5Wf5etX/FLGVmSC9N5sJCYszbIlUiKnSbZAsHkoqkq7FNddorziCoAKeg+oaMc5U5dH0yqNZNvKlbd8i/J8M2PxAVZzuwPIS/XlAMbvUUwY3KblfhAjkRs0+0iJd1nM+lPulDpg6/KxnQgd9Ba/Qw6pkaGokWvBw6rGXZLcjZvjfP9mqvib81FXxoOdAW6iGtSHXTko6+jL2DBx3EWsGzbwQw7ePJh/hOfViPtL+Q+NLeGGv6e92VWzNDcebCp3m6tReixnfI+odUInc2oxnVXoh5FvQN3lG93W2HiGBf7xPiqUJMhUvpBIOkeN9e1nhiluwnBZL4mFsBOv/Dr1hcPhDLGjWQ6ca+ChVvGPA78y2FieKpTuU+gt1AerPCHD8/UBZ/o9jgN8gtA7tjTgB0NCuyTzLmuBiIy7TOzprs9fl6nChN+Qds3KNzFQlxpYXBBfzzdDpQnd/351wFu18OLebbCJKZCuoVdLm5ubbqq8nj1MVcUq7OxvxoI4reP8hAGiYuZfH4OpZhuRc/N5ZYGtp1NMyCwD1z97esOE7YXekZM7hmE5imrORlLziUDtwwp8PZbpUWh75FkIFaE14SHGoElYT3MxJkawLpjdguZzVaAb5F0oDZ7VKqlah10emxoDhfIOZKZ907mE1YOzUIGlNvRd2TsqKnz/zqxcDDSIUotokRLtTu0w/qmHZfwPuT7QVbncfE03MeeSZslo5ZxMxurVEJ5kXYHvyfRyDT4AWN4Mvoi+OA5zAxH/5giGhFOl/T4sNKKQCtK03KTlzSzlmJFoTwzmNg2pYV3fEfwRvaIWGafBqTGqceqK9gcG/ynUHkto3fhTRKZHYjLT3pLwrF/uW+iXxdVBhTBOl4RQyd2kATVWUfianfj7uXkhuRAU3fhSYQlYO63uh+eJP1HxH1S2qXzlYz0OxlAGvNFiscxnO2I/TtTZAF53j62Q9GlFu6FwB2TlMK8aeg6NX4xg/19XuCBdXVINnV2NFMqA/zBdAgyhGlCyGcO9ab2bXs1QMpp1IshXku83DUg2obLTnvLpV2QqcBjYraWE+bkwFW6U8TB43/xEZmr+nZU8XWfbnjlmJ+bu+gy2adADn4DQhCGvZPRuW5eFipwgONoeyN2fq5GIVeQPf9hbHWAVyHLAyFXXBywRtU5Ssj2N9vB2sOR6WNAAAAeUGehS5RML8JPSB7SBgoPtJiQDqK+pD/v3/lkbZUu27NXFFiMlO5bokhjguLPhgovpZILm+lscm0UDAe/klL8TvI9EVczdZOlj7WPAJ7rasAmZge/2kSC2NKRWA/FrvrdCV3yVmXEEf3NF3PynWYIjoNBGS6lyx1iiEAAADCAZ6mbkK/AOJ43t75NbRech8pgTIyYO0Z9o2jMsxPqfwkzW4adXj1L7G2FsCw7qsRHnnOi/S6yn0PzdVq/NocRUiN2JSHHHVrphINsRxAkL44uFY1WM/SJp5Ux/3MzWKoKW4OxstnSGGcZtpFDPLBmLokprKYdWYUyFwdROuTfCnBUGdh9kYzekpLAGI6YoMnA8E+OoFGbzjpIbrNU5Xbf1h6LOHhAjp3YTqiFfnafOeRKZ97WAk0DzVZ8wFF8TXjzzcAAAdfQZqrNQgtqTKYBCf/4ElsF6duBopMbRLGeWRn+tOgFmgF6d+SEyAAAUHM4dAIxxovVY+B8w39wMtE/HolSfKn7rQXaQm+gaQQmryEan+mtpDEc/fbqsFFvNO1G9MNFuRvRLdQGtcFnII/UImOwBMSog8V55KqxeZWgLKRy1MX8VKWUXDy07hcB0tJiTBytcykVttAI8bvwEOEcWKTVgLpU4kaRbBW9o/vXkXbalFSYhZtB7oaXHH+g3AaKdQo5F3WFau42kwfNgl5w29Peln6w0pt1EecTXQTsJTEPTcH9fFfmtt6tAiCgeO/aYcdJTzZSfkJ6I4Dr/ukruFliEh7dRq2cuaqRUeN+h6JZv9U8c/pnBJDOSpNmt3HDeY8hxMqmoWFd8ZPK1SLpuJJP/uR7v+EHJVPTldYLR6mYBobkz+Q3/+w20YMhwM97pbuSPZwxZI/urC8JOXxJUUhOGUeO0gc81NfbMW2Gy7ZSIPYXy00JXjJBnUZgSaViuNDie1LvyXiw54yrvADcnBtKZaIb9y80kuGzfwsei/tvLZKZ8Q9W5L0u82QiKSN8RskiGqjpvtBgsEhKy+mCFUmrNf5u766YyN0k+gN1IhCnWTKw7GFcOqqt7nRHZXt6dO2SXmRmEoKeX20wfY8rb5fyfFdtgF5VkUU/EOzpKEXxTS/X95NmjHZYRz3l1KRwdqj+m2fAQcl6n6+3Mk8GsbNh9/0U7KGq0gSkDxwHMJjTWnyWq/DaiTkN1OFvP1hMov1SZ9AaEkaexMONrE2lSMoKlcXhO9TByHy8RiBQPgwwodjd35OAto/iWLxRpIjWUwj67iFzLgGMBhatEvJsp9PivL/eBZSw0EGvkbEf+kVQwtGRAaWak0hgaKL0/nFP40QNaCKrygLRm4zCB23zTUBQ7o8yFiR2Sn2Fs3bbQl0XpT+Vr20XPmuyb0Y801HYz+sEc8Ivek4M81rMoJ/cIaOT80AnPmI4SoFcU4qmpj9BHke8b++zqt8JCkWz4oV1/4YZ4JpxM0cR+pwzcpSUUAuSXlTDPXtxyLMDFcMlmqGfuIIwKL251nI2dpr+8u72WePkzy1fU0wg0exYwtoIKkIyB8TXqDMPOpm+plOkVfKrRU7qspU31NaJgmIcYoqed1QVu7qfE3jvVjJlyHh6dC2NpzVtOANENuk0SxG+yBJIFTThiCcZWu1+sS36LtfwZY6t/arXmVeHjPOtMESn9sPr3kwOIXZwoKGELeeRtl/259X5Rh/EagwtK+lJw0sRZsFHMfeWCuy02LnaBOCbgDpEIbQgBuxQAv81SdizkDG9Gn8GEAZ+D55cdyNTk2JLjTu5/L6jYCXJOPqN8KdCGtXMLD56fAaVTBIQcAYmx5DEvcQSLpZd55q5b72L6zZ3MGbf2aoTAg8J2tu5iIS8fd4Zw44ludyZ4S2OFkeWvz1/+eiF95AmFCxOrVh2dLCrGQgmz+uPkRJolFBGlwLWpxcYHM2nXXRVy3lcrU4Xns6I7mAzWR3pWPztm32asPJKyQhssc6m7uj9N4dlJZ0w/Q8RLOqOrRZqjb7Xh1+wWugsjiipNNs3RWwkhhFMz+IOnQiUXeJmF23PfW2fndKTDhDeHvWu8HtBedbuHY1SLAEUISQbJk3uQfAG5erB05aKZ33woYXEYa6AIAKnf6Hb+/NrI0DYEfil2/xNeYKEI/h6TrNLIzZh3LtrePHxkG7Jj1zqwxcXMlryVW9FT252IST52OSJe6iOLiilWU1D7jwRAFRPZt5bTF9aUZmHHWi7doMu/NUg+JNS6ekkDgd4MxMIvTfRFDngUptl7k3acLDWaE0O9td6Hv8jxEAlDx0v6UDXYbm394679fSE/kfhy0K8+lf/ssTBQ7GJTy60w2GwhEge+dPyM2/U6bysZxSgvkjOm5FhRzbWXe6Gyirsr8Mbtscm74a1uZnwFpVr6juYNgxY6JcV1SK4Mx0xBOg8TAJjyxO/weyaO+m9atPhu40UQRO0CG2SVeDg+XUdWkZHupt71xTNhsNrWUOxwAlXdo85ut/bXMwHburePMzX+j/Wu5wV0LDCTiI+TDONySusOQ7u/hK2uVFzFmLuAYCElz6I/bhDHOcQ97Ca7zd1VySx9S5Uev0VBIVENQvtuF2TkeuPfgrWpfRT+FV1aofbfnlq+irDQbV1DgdwmofNDPj45tkeSG3rWxo5OavQPgGH8Wb1NTkSdByCe2D8B3nwdRP8fCkMxUuekz1YcSVzwDfUny8HDUIFY7xYapdjeKe85Bf/Qekh5rWETU2mQPB+8vQCR98c7LV8l/JYYMKTUV3em1NXz4XJJuO6b8PJDW2doLXTtdTwehMMvM4bGb/DecPSn35g5IYKNDjgGOVwXFEanor5oekq3XmoSLvRvv2cN2ae8akc7cHXEVuj2W7ANmC0rD8pbGAUrs+BRq1tBd0zifnznJB8Vbm6zhtfJFloStg1Jus0lYyQOei4+W/8iDuOCBUkhvEKvHY62TJ3XjzLx9gAAABGUGeySSURFwz/0O+Pwj0RJpUXrRZNt1rjD9u+WgD30v4l0CDxS73Jy/vIc1zx8gABsECRbUHQRQCkMKBfDY8VhF9iG9s7W1V3PM3x3TvEmDY3fEYyjKg2+j+d51FxH5VJqXHwAXdxhPJdlTXnNYsMZkVWq4gsYQmwIrCBo7mA1nTZSYWEoxQaYECAP6MkCNfnmqDGrq8ID1iVtq3e48irPdurXNNuVm231tgt79+DXyyzxPvkunMP1kn1HbeVkfkpUS6qd4KwbRFHuutHokl4RQE8TDi2grWm3P1UcJhL/nC0ZL5Mnt0IgWY4nBRJaKNZbDyw7/cgOQnxSy9AQNc7rWwkkF6XHuvNp7lzshRVmujED8m2KVC0xEoAAABFAGe6CkQr0x9+nxLj12AL5HSzNtQaKqgFR0cgycSyhUKr18NHfOySNw5gucKT30e/kneRnYzbMYhqXoZSDEzV/S/H6eGhUg/jfLeOZxiQgoqSkj7XTmuaHPsq87zxTFD+aY/3+zGFo3fBuOwCiaHmzpHR+1KJ3CHHYUw3kMAsko4lWYhJ+EO9Xwgd5KEOP+MrZSE7041D18RztuPmD8glYtG/biO7TCDs/msii1laNlJCwBcgQmFxMBhIsrgZSiJrIoWqHZK7M7rR0oY3yXTQLj9lQ4wUbqMDczQKyjX6IEOaXTXutVlj+TtiVvbQtCGf1DieYsrnMe+sHmdY/6aprxIAT2pJKg2/1NgX5vpbPN7jcdqaQAAANcBnupuQr8MQEzLIGTB6VK/WzWMvVJVbshzExPer93+j7cA7+g/mWsCXUItvKNH1OkvT3dKt1ebRgOKyTomzgZqmnQZr3sbu3rS1MTSLxyr2pWnnfcgxmFJeQ4AtN0ZRXgpLBDruRh9NsySPE3HE/2OVveni8FzCT0lfaXj5ZfqGTNAyG1HiqY9JivHUcJrMAfzQCRF0Ph+8oqhZdqjgA7xHRTKU4edreR2eF+n8nBS0iv5kG7ig5/tBLLw81qtjpWGBnq+Y4O86k6iIyDLzjQNgPsrYxeQaAAAB+lBmu81CC2pMpgEXwd+x9C2uLPQv9nsZxoRhDqlhYBdXEtwPB3lOCSpa8nJP7geA4SSXfrzepQUw9IdBO3MPJmKgfzb699ZflYMkcteuvhkU2h9eAbfHTkNXl8H6da8fdtYlM5ZF7+7k/DUbKnCxGIMVJ9jQ/C72pg0Mj5+3Qsoy7t6YUCzK33kukCDF5B+FmIdgRob48zXosEbW+UszsYOu1dcavO/jofRBe4TNolVy6KbdQ3Ag55T300t+mRYbPAqp2/E3/uIi3Y2nW5gvbbw17v1+QJl/cXg8oxvxbfjGSY87IldDaWEde8vdU2jvNxREyvj10VsCJ/Q+yRbxZVG8ruoZ7kAFlAeSbSqj3w3r9Y4FaqNEVCAWrCqPGY/uXN1hC3RAv9YXJI3ov26apdvPGEwRcP4jtuTS2JHbsNWDNRewVvPKVpO68VqqAI/eUnMJmu3gx9EEChZKtbYc+ce8uMfhtXPIHBCMZcNd5uE90wX4t56if2OlwaMtrCoCbVGW2rS+P66wJXWM1fvDet8h2W1SEvz0a8MohefqES1KTEzCSu7O7hKbi0AqexUFFqT7aBQBzX3psT+vfQMVnyobeValXUUMqmZFSJmgSLvunlLQ/LkgqFJRY7yAJOKQnxki8NWimRb6IuUlwIkakXyTT8sDoXw2QaBtZi97PgOqV/mbPl4cjsFnHSHaB1LtXEm/KNxaGWMLQXIQGUC+BSkDgtHMY1Ua6Vi2zVbvb6+mERAWM2dSi2H2hcY2H2TOmFnkRFZO4IF1CS74/GPJyUyB8QDj27mO6xrVDJY1Wa3PQNB6+30uSC5LYdHKFjAZ88UjS+iGRqdXfq9UT5AAyaE1Xr3Lr9W6/Z4ne/7OCNpyvGSLu/R/vVnudNCqIU0/FAuYXCX7tQjUnc0CqrSZEwcPVB4jA2bnt2NR6RKQtxRvJ75mSWCqsVedPt6bklkaU9FnnvLkt+kQA/4qDnCVoSAAeUjeoNklGYKMCK7XsMn1A4kwHZgt2VsdCltbHb8n31uH/nfnwUvNcyvDwRp+rFlRzBP+9T7UurEx3A0730Fxbde3yVKX58qshz4esUpvhzKM3ADRMPgBUKi19jSdshZ7etp9fzZyIkSje2LdL8CXFXO3lM5o5K9lFLXQagNsClQV39+ELiCzRVHNMAZj4PLJbBlgGw61WUfqnfQaa9/itwrPW10pScU+x19UJ8bfWGe101RHBYNtXhDgzQ+4rzZz9uaCuhLiPD1E2QcRz9l5loNgI6huH61BX8A/M+jERl6hMvwAxArPra2+t+mb/SSKDMU+lCRz4rqseS9VxjazUcxnDbTpPtliHgw8GFmkykBHZAlCmRRcPypSC63moVHuY4zl9xxZUG0SPxlB8WMGnr4JY/z6EtVc0nhiYL8yaeGW6ZF80YHZUjbkX3LpLHSL4so9Xbg41FSJ7Ujp5wLEZlamsfWXTfs/0P3rsbWN0kGCsw07CEfVBgu7cZByOMG12gcTxu2WEblF1rmZPXWCcHPIpEs1YhCyoJv1dsUMmbwowjUr+06FtSHG0NI6n5gDDfGlfmmwf9ez1K8uej4RKw4fvily64Y6CBivT13YnhG0liBh4sQj0ieqc0/jfUsS7HMLslHIkzmvaRj/VW9uGq5Rb/SXNhH0b3tpV/05j3oWaB128e2K5g1Yxj3eIUIN4oonNn0FjkTZJNhTDmCCWGhFIEKWTWsD8bAyV9WlnKX7luX9e1mhGFX5yugkPjao8kbH2ON8wn+JAnCVxnH85IFNUvfCG2OlSkYt7nMYvLfS6WFoT9PI/2jYEEg7r8T4VM0cuZQlYpDhn+IGUD1CmsVXXwHMbkHsqLucd6YmY57BPGZ5p8gr+mAop6tl67CpgmSR0qcnC/l6Sd/5cIKeYZSzTRWOZPCchcP6E/jETuX6Z0Krl8us6JJbF6pn3Y7laX8UplGVgNasfEBjYL6llw/QaJA6THloy6CtwPz3S+fCwezIcMPuu4SHW51b7c417AAbt92JLbFWhOcpn4yIFGend7clHu9ltaPXi5NZlrXllcNvK6DoUiGLYbdfoEMkfPPAb4St+QYJkDuIjxoTInhgwBxiG+EsSGIKvjpSHZ/vyH3NZCBH6odIePuV7blfActOUh0OYaknwzyMAfkE1YF1iQXR98s3UcsyI1LUI9Ps/hue0r406SyMJiRK4f+/wj2YmKCUe7P0AAC6EGRWVgZFCONf83yzZyhSWXLSwfNB0FT3m1RHdLbDMm7ZC7QnzJDyJw5PIrlRndCjdgKuzbpi0giBd0i6NM14ukAmfE1HpxSPnUAdaDNlwopsOm9FGCEBCDWwpAP5EtkqjGmPCL5uDAoD4ubXfuDzNk9c/u/nZFsGO6HQAP7R9Os1IQZi/2A7NpuAU2fNkdGabW84JmcRpWuFPwSGN3wSfz+mQ6lBj5T2W59Z2Ugn1HpHYLh0CR6Ysy/vaen09+5eDjN2a0fS4jUZ83C0mvwCGVDSUChKD5mLBj+Qyz+33NPHY2hyXUkMQXQX1DBwMOVa3DHfiIcMRAAooZ3a6GMAm93AnQNa2KvY8MB/DpkMcx+9/DbsC8S++hFW/4rBRMXsap6UcWhJzvDi3K7TK6V3j6rW3YqtdkI181iYcwoEXui+/OBydumPjsf/m+HWP6lKw6UjqvDUBrnyW1hLAvWf6cI1K3e8UHQl/cw2ugAAAFUQZ8NZJREXCP/Kcyn3gUyuJq0ivaqcWEAzkvxC32ITwN8dRnbEXcBaEHUfjHM8pB1E79jiIDemDN7DG7LzqersddeNiPwQz4AOq4Cogvcv4v6gJKRiOtHD+t/Rj2pheBN7gBXXv4JMtSpsORGoy/JBRMiQNkhnfemqruNmbO9ADQxlgvQoZrmLSOvxWW1hglOVyXJVzJSSW3LDkDj12BaX/eSQoMtAY+BL6eMK3YSslEJ15+EZ5d3NrLXl9LD0m/C85Axa/IKmSOzj/8CDOj8jihJVmwsewhhsrCLwtBUnQnpLtXI7/+qNVCQt/joszEiJ6lSP7iOt3GG97azJQ0y74gwXBs8PYyeCyuVVmwdjby0Z//bDbU3OkbYGbyVJrV0CGksMIrb3asPFTYRrodEnky1ysbT0jR5bBlMd1aXuXD2rjA3SzFwzl2XXDh0w1J1sC94OwAAAQcBnyxpEb9ZcAgVuGVBmI/YKOZXpnM+pjLOZJAVbYuABm73FcJS9C0Ge+HEFXdtVbDts6UaAPG18vvK2NpdFbhXhwtcSkkXFp/MkJ0LU9UXXJQmr3IGLCCLFm0iwvS93n7/9DY1eBCP8M6vcrMHFOB3sKf81bs2RkylQYFVOShi8e4YDKifOvHUR9X7C9p0vsktLDS74JB8a0T5yK8lh07usB6fgLDTL2OOGNEItvwwLnGBmTj/LsZAyNwP5bxn5ZXOzaMUSUxjZktCrwjH1ciO2S7BHjA27dCRRiKnIGRDMsNtBNlJnk6oelmDQKPPnYDKvm3XENO4XPBsrgYze6sz11BOr9juwQAAAM8Bny5uRP8FD2EPKSdrFXZdit3O64uDVKvZTOb6xfKBFzm3qTfsm8s9ABj0kTBQge+h7grAgQujxD2OQOyWl3Lq6K1VS5eLuqmmipPMr6GvsP5l+NdMesRu3upYbaHUQGtBBlWrIvtH1KwaRmJ76WmvMH1UsFMEP0w4bwd5JhIqysG0NDgjikpxw964DCx37BJI6eWUrswNOvMV6WuQhnV1QE+AgZ0LTSui67TqWEXqA4UunKkIM0/q8Gr4HoHrlf0Ri84AbAIFxZmvrxvTp1EAAAe6QZszNQgtqTKYBH9vohYfgZzcZbPnmBZyqHlQ9pgAAUe8G1APlEtXHTGqrSrAGE7zeYor1tUQotAoa/aPbg/mTT2R0pUZ28wxk9cQd1ZVdfhDKFnGcYAgMC9i6U+XtP6Orhb4LVLEzMXX5VwBGQaraiJ6Xq9TrO7gtYqBg6BZ55inbf+m1b7zNN8iv+UrPhppV3V71Y4SsojJUWGvXQR+CvNo/u8knjFvi56MYHOsRNirrWdt1NqoV4c9PHx6Li+XV0OskoHwmjAfbgv216jRnTqIOKra9tM8dtX5tKC63eFgnrYvYTq1CZyHWXUDwLVqQjLci79NIphRYszT+bJw1sX8RiSrdFRE1cM4Sq5nYancJEP67QqIPfT3QOyeJehwQJvtmFgYB3vZqqjVsBNSYoS82TrxTw3x/H9ffZu06npUDzMc58WnJO7CE7STtkXbnij7hN2FYTWgSuxxJ87MOPSMjg4VXmvLMQVqu7nuht9tPAeVX86vuoP57srTbCgDw+ip9LOFTyo3X4cLLCulAkiygpiUoSsLWI/9VbMhF1dPJR2xRW52kLn7hqHF9919+eCaPgRGQcLAKKTwyVzajC1hHxmT2//4+whMmUSXZ4K5TLwLBimNjxmx65vRS/NRfEHIenNuNVtM7F6HyNFK8qG4WntAKbhq7V0l367C+bQ/rJVlMwnW26yXWDqtBu8F11MZzgcc7xt4WX5IwOhPBPzTHd3a+TvUxz7CfznnX5cURukkadWdfPxwwe3wV+b/STa3ur18W/UQwu35qLJaCNuXPiI3/bVdmiU8xG6VASiNuXIFeu3wxhJk/vDDlxtB1WzjFFJ5hxSCuRCuiviNNOLKaEe+THnFzGvPIXYDwxE7oGz2dA4M94Od10QhPke5rPixcjB/ZrVusB/g4vkPtlINY3rJrLLShU432ECX8AqWXw+KW6fRcra/SNhzRwJJPyZviR5mvjJi2l5UQ3FXIdcVPCGDaBEtupEGrNJ7XfN2bC9cXvHKVScb9H7cbVI5uobfntEtoZkkILdIduZ2A1xZt0TOxFm1RJ41RXYZeIokvnyZK0rKhrtE6Wl8uhzvPEeoVTKCGTZXIaNsyrj45mgEmayANNxbVPbtrf8nbRche16gd8i5mSJZtMrwKCG4wwdGIb5uwSIRxiWPeTBMmB0AZ5GUfL1o+QPJ/b/3UOxFT4tZTC3zEYG19ZQclmLNzlZMdrUvjnYpeD7IvF8hRPHBAdL0tS5nUERdSna5MN1jVu+uyI70GY0pBnlYJ71xztqGhF1IOOUr7RRNo5qONbWQCFLuSJaa1ouJnvPtmggDcOru22ayZwW5N9Bav9DCs8XLJAEm42HNApCdaotGAepV1xpkbZi2ppshk5d25yJLgZZkvcREArC9ty0+yMUSf7TFIOuDAMuOKTglGQBdAa8NO9DSJFxbJzYDywhDYa2qFTwoNJupy9IPj/8h5+cFDxBNRITL1N8kMb/WyjxOAzd2e6eP23fuSC+FUDkcolk+b2LXZqsVNgjbgVgIIUIgZWAewZJNu34DxEU0zVdS+Y3iINV4WX4EHjl8WuXst676nyVcW/toozEFVOvmqF1iuNCLmMGNcbkmv2nhvo2iLgG2Hsmap9drczl0Dr2FXjlbdwyglf6iz0Ocsk0T7iJxqSpln9//Nig2u+t/Fi7F9k5n3pgsO0TQoHfoIOpMyZ1vLessp6gfRa3npTcQ2G1RXG80L6Kb9x64mY1n7Aniw1SPf0rHVwAFI7XxIfhQ1UUmZm3lubQ1l41LGdOhl/TLQLebIPQ00dAGwIXEHbem04r/RhCp2UiR17dnx3NwbcEoOdeDzvgroLDm6RJrg6W+Q1Ks9+9RQw2CdwWwvUCRHvm266gUu/UgWXSVTDib/MPF5N4bqHRfnu1q4FHq4YPkXvyGxnKEAglbZe/soJgXRkLAkjcqZCwBCRJNqNGuLWredLGVYJaeyBfqYV9yJsyUjIvapN6vf58dU+/gc3GMZgfQCbhWWH4Kz3ONYukSu1fmUPBXPtB/bIsxJnLnqGZpTK70jZjiyqymPIFi5FpPdvHGIkts+WJa3aVJNv5di2dY3NdcoGH03s89o8p58E51tHeMxxq/5YbusSHzBmqrq8sPbDTLy+ShpuvgMoVhz4vGvHqQq/MkyYv7rCHZrsSMzx2FjWlAQjpUQwVrHhU18SD4VvG2uquu/crRY9pRfsBks7O6OJyKEx/3vXl6g0w/NCgR/HAaQymHL96Bd2LZBoJN+c+9JPjpix05Q7R3sDSmjByETxCsIOQd09Ae0h+79D97mo7/LxlNv4MJCw87OjJ97nZ6L+J1v9HNt/8n2bZKQ6/7K0TVesISl7sufZm+PxJTWYEl2wABkZ6WkuZ+yVemGy5wWm/hoyqCqU1njxwEZS8qYvhA2MUW5lJHet6DcxD7PIvo70Q0yEUlpidhez56bU9pYIOzIMnrzEJPlhcd84uoNjOKmMzIf60mLWoZTdkz78TTKAeP77VxLPuginCOGoxravZrOzORPAPKIw69GCJ9+6SU9VudTGbGn8DR9XSbzrWF8ocbEv6U/QRBnAE9oTQ/PUfxUmLfvfhzylX5PgC0MpRzh/sXmLl2u9Y38+0wUHhirm32UAAAAaRBn1FklERcX5QKWYMefYCUsDUZ34dePNfhtNqPAUpg1anVfPoXXiK3eyJl7tEWVlRYOOIzVU6ew8QeoqBotn/FzGOhnMOHCIOpZneCh0HZE+GhAQBcFZv9Qn8BFym4c3L4tPV5uW9hZjonfyWkQFlO6UGAobISYLeswTJosMWStZ0/0hdAqV0tidjyppzstzH8q2OiPh8tNJ9QWHg9qwGm03QXfwug1C8yUB3Rmicmh/b3IlvtFeLI6ST0nms5Btwtmnc813PSv2KKweQ7CD3qsEGcqAXN7i+WOsHewK2Q1LwSe3ebS2vNa6CME48OM3lqAXPgAXGrjxGggaKq0RDtuwiDHG4vJKcsG+/8SpAn+F/fkRs1LVLdICA8iY9o0kZn+mxjsL5rX2LklxR7FaBJBI8hDKdTGBbUIfhNQQSxXPh70DvQCvG7dK6+6c3PqwLoybtrwPk7+vhGR8KMMeww1rhQE+qDKtHL8xaMSEHFVqLpCdu14L2dv26PtGw3cm/HD1d3iI7wnWabs8CHwwh0kyscfRob54IQyIyCV1a4m1BauoQAAADfAZ9waRE/EdwVndtNLM0E3hS1RQC2XKQRajfvPBQImJVS8UVPPaVIg+7Ndnn2REYRy20jhmYlfWeoxo7/7SHt+P6Pdqh/PMqynkTpIZP4K0MKEPzwSIIC0molYMq/cltaR2xqOiVEmLdk5t78gIVMmYPSwQxO33+G5NMoGywmi/AOt7OAuxVQXu/OIl8V2YMYt8G/fdz4W8mPioxSuzS2x3E9kJ5pfce2gyj9IP8x5/i8EPQQW/7EShYJ9xSQqaetgDXl+g2cUCC+5RJ1GQ6EDODMACR8MzHRkKcgJcJbwQAAAMABn3JuRv8IlgEzC9xhUw8G6WQ8fmLBRipqjtIJv9Z+vPBS0ZmZl+P7mQbgweuUBJwmVqYyqQ6uIGgTDbrB/r2bKU96ys9xcr9SAvNQMuC1WiFskMIIB7a993O+srh59cXoVfQepS7fyHRSnoDjE281hwlxa/Hpwz027XLiD3o7SCZYm7HXtx2CfMiy5xU5nVjsK1lN5YyJmbZfXkQBicW2PJho3cKkTiKPXJsdkMUmoUhn/vHTEHN2XbUiO8cOTuAAAAj3QZt3NQgtqTKYBG8Efc4wsh8FDpcZQWwID9GaLsYSWAnCQy4UYb2QD98eBTElNVyZB1HrBLdFTUv7wzYdpy5GH9M0qCmavs4EKs9v/ePxF4p1a+UI0nLNds5sqJnfY6q80gZ6pyugynK84TzOOPKKhlvH6h2+/sNdE+3FS4pqSkl0kxwS70zELCooW+aeaXHyLACMgNFZ+qY6mmZ2fTIOZWslGpdqjYmj5QDSwcPH0ijyRMqAi1BlBf5b/tYInGLveVfhXT3nCM4V1n2QeQlXByu5n3bSvDYEE10jvgaFseVJOTmoLWQkrNpds94UffUpsebOuiI4kE3yq8MnYr31RRsfw4v8Ic/tVt8WzDvzv+k7d8gpH1DBoqdsIHXHchx/DxXjfHHfVuJD3R+9ZsKdRKQtIIO+uofB6S7ic203ip2FCIGejsTr+Q2fIF59USpN4hNI5znWsxpM9oocPVBOKIairvjOay/BSxktn7xinop20IJyUgPw3xl1MK/LuTzc5iYDQlcQ421dTINjp474ao2DJG1Pzdn4NXRQM1oCq0a9hkKNyByNenleLMVblmTFTvZabzhpUWRgUmdIHHmMb9TF6V+oy8nDwZCqlRCqHmswh98PO3CsxlJgNhWTCimtYXftrEaE7tUqdDejoaKwPWz8y3SsZR++vlshh3bN2DwzYwXEflohYpmik6rcE8wtzZRNhkSIn6dreVxBMlcBnfN+UAQWbZStWolRJtcgqCgUIK2evaZs0m/rk6rWbGBkXNNGw42RRGDz0/QrJc2J7IWU9Y/+5/idEdmHbppzaM/LD70pZSNISlg9hoz1l+8Er4bbGA0zAOLDC7I3v6DtIDVogULcvt0PrFexdnqkXiWN5frpBmqHxTe8UuXuQWlvGgyY1Za8GbGhN/h/fexrOjQJPrGC5pw1CEhkbNSuskpTyZSm0WXvovgwWl8IVwyfEWbSUcov8qaUH3fsKtjGxbSZYnSReXVS091/Jdnp/uzvzZU0zsksHwFW5+DQ7zzRDFJfHaQgvgSHeQ/06AAkA9qibuJ2PrbBu41rWd/1rLij/OvZ4Yx3gS5mLc5fz+Dremj857R0u1mSVpPUznilvNv0wROspCAF8yvBI3W32s+3nBdQ/3pxrWbrFyWc53bstW5nPRB9BQHMQJY+Uombq3rscugBmsO7sx3n7dDOsyoqPWuRB2FcvIgock5hBdf/23nlY5XdnCYWXRQQWhKzGS3LPmIXUL1QfwT7rkuTgouI7stBR8lBbvbwKfzTflMEXubGr4zNd0GSvUMOs8xG0VBLV9UtN2viS0FgCF/il+DHIwOnoQiIGyYDZgB5EqckfL3AtSZHXLUtd2azaMDOGHndWW6O93vC8d6G7V0Snwp3dxlLqcvNzI6qOGI3AqFscLCpArGJswQMcHedr4p9eIOUCcqDFlvl3Qxf+x2X0Jg/PjthSghR8sm6lTEUpb0vm7/y7yWNYSId9dloQTFsoPyZsvKpcVRtW9HvWqXD51AGZkwR83n0rBC++zzjkkepK8pSA7U0pM0MzWdVhiR4XQCatULHNNs9JEBT31TmlgyqOO9HKzQL0/5ygzxAuZ+hAOVMK8mc0SYjdVnYIk8cyshfc2dQJdhR3nXWZtrQ719qBeIYEFCjI93MWar96m+zC47nBhh5TZWqCee+MSQIWMVNpCWp6PePpr5yecjVAGr/wMiEz1kHH0YqkJvwYaUAhLIWczxq6sE9jFWE2Hkdv892FSTt+zisQTX9DX0WO5KybaVC6Tr4kkBrfC3v5uPH+gU658mnh8KjI0SNB+s+cAfSyVWrs62mLYxvT5sAnPCbPhTWhtaWx9Pf6FNNbemNJaWs7pXcMbidYr4FXFvaEErMUp0H/YGQgeEqTRM95a72XP3kBtVyA77sLbkixbZXlzquNicyDY9/W/RfPafs2Su8qAp93td4CArVrsfgtgfJZHTV7IKeBK/V0TQRgm2h/OFwvEDKt0apj+GE3cbT7ZEE5dhIUwdzHAbpdmdfjobRlXwqdXSPFTlR6MNteyxV9RbTSIw/sFBq/jMt+j8ROK3k/MhlZAIGnpfrtnflWE5aqrS6A11EXaedGbQaneLjStNwcEMvHYg8hxG9nlVeMmhPXJwp+bfZz/LRRQs6QEY+/AD88j39+PdERvI3cCOVsGHM1ntStws6jlCRhk3s21G9gvvvtzJqqzNoXoEA0B2SpKWiC+mSCwf0G8/11VXgCBw1WLDhbZopBNvqjRzBuc33e7ESTAOlHyyNfKwnJo74WTqZWdUogUkE1h0T7CXF/MEPYpYdZmTgfLiy5///U708tSvzm7g7y/wCDDB8RFGDW42v3pi7IdX8pa3Kze3X7Ycy3RYpXbsYF5UsywJvD2FdyphHCJLyZtvDB3XafDiWAUzxb6P4HVGHUHbzts3gpt7MEWFE+TmwsQx64gPhIGkTbaofWD6Rekcji+LnTfDe2hdR4HMwCOUFNNcW7/mweXd0poUOADIfn+SXHQMZa71Yy9R29nnUV3e8kJzR+y8Tlr4CLAZDVRkpf7KyXh5fD6MggJCiG1EeJGlePDjxs8DBBc0UXpMlIhl6WCRypYkcJdFaUhavfeKTMXyA6rkscpRuEmexv9REA8NrpKr7pxDfcZlJptVY+yEC80pgKhYV5mlAAc3pzTazmfODLFht6SeEhKNwjh9cStQVUHYU1H2TPzLvpLdXOcr/Y+qS3fo5nOEzqtjqIDytwVAfgo13tXL/T7J49+hzI9b4HQ5CI65C8Q+d2qYawu7dOLTfpPKBJByGnlybQhVCw8HUoJ6bkIzejwmtdOK3yuyO0I8IJPDYf23+QZPj6C9go7q1Dd8rEor9jhYlJ0cQJkHNPgImPC3UEZFWvl8df5Qnad0E3VlJJUUwLqR7/Jfx4Uqa84RMlssV1ZY9pBigQ9i3iLTNuE5/l1uynYOxr1W5bWZfTL91O7sjWa5WDovVkfD/qETGQ6cgXSkRWETy6FYpMCGNsTQrvojWJUK51OJn+yVCxxaaLfzRn+Y8WrDayohxs9UH4+r2TncXAAABvkGflWSURFxvHBU5eKWmOL+dr2li7oTYJ9otlfpPT1S5d+SQSiVIAbmgxnCu+5cgP//fwgKoSBNeLtT8GZQA6Fmk17n/6bNYzh3+YYcceZ7hGHOF0OxAZ9Tx82zORsENJiBlBRNqZWfs/zyX0ZxKMyHKl7kKcZmpFCFYxkNiq8XIEQbcI3VIbEkvXoIQV8DmvCV3zXp87kt1c0SqrkOHlzWESf7QgXo9oJARWuXAmGS2wNOJlhcduVM98sCb15mvkT0DYwuIfQi4CLfKKVkbxCb++H2LqhM77BU7mHNdDV54Bk3Ap4AiGXr2uSbYlMG9f4DU7ZElCjBTmIOdiYg+QXKa8tBjSXt3+cyhO/MaK9h/3/SADHFnDlF7m5R2ch38X+smo+6f8zhzV8DBtsdLWOnsqg4M5hL8FbKV6u7dy/V00j0ExmkdrH9bYTkTcRk9rog8LpwAfLEkIhIZ0kMmzIX9wvfc/Lqs6pHYooCCdUv9fr+YQqanwhlf250KyXH9wd+r53UyaPDPy60xCCyOd4jML7Ieo6jJ3iCp1kxH+qYLoRZ6Oxbefvy5yowBIIOkJnLMRgoWrbwWMVtDqvrxAAABEgGftGkRP5yajAtJgZoviIG+NOadEyAxORWM/KOGU3qphKxuJ3pG2yGaUlqIq50foi3m3SUslPWRQve2Uubm5yv4reqlW2fxFzryn9FYLgqubDGHXe7CZz6UHmCeub9ih2kO2W/LdLW79h7eJhXBi81B6+pNtbTDvkw+f4VCRCDYtq5bRcWcREQkCjjYUYoEVGUxXYHHbP8hnAnnkMoLVUNcM3d91KPvkd44EnAMxwGXJXV1lKmyrd9UzzE6tmDLUXUaQICWIfaWsL4ypsyx8uen42Ek55DvXE9807xHeMQjB2Lw5DAIC525tUQQh+8004SW2EU5FmuSJJZm+HQ7c0giVY2wBAQPkqM0RgmOeof76RwAAAEnAZ+2bkX/Aj3vEvIYXsSghbA2s8k//ev8ptRGo1Yq7VrGFjoutebi4LfVYzAJ8H17HyVRDsMRQNczzHXzuFMswD3ViNH3IKTHbUDOs2LAJixHJ1VxSskOPam0bpXDgeT42el6Uqk/i9Y8G3ifUu1w2p8z5TDkyNwQIJ69CY9z83F3lZ904JuhfqQmFxfJCA6iFudqCBqLGRs7tSJk2XScT0tYRB8zJR3tDed6qNQbv63mbkaVTmfP9zSYYuiY/QQUkqADP/snT+fRR/MFgeTSvH/GhYff5cXgSQWcQc7CXPOi7ET2QWJYUeVzhzi0UbF8iRqrCmq1EIuZ1RIMq7WAFsOsdNNDCQl+qqo0acytKoWG4q9BGEk27Hccf5DfHhMDK6sQ8Oac8QAAB+FBm7s1CC2pMpgET2vRlVl74HNzrpg3xuJPsgxLIqwASm9tDroQBMMZkTc79S2PI6qpnCZdDcdZaJbyMNpayw7G8KtPwaQofkkgiUeKOrfYef014VUTIr+mmYY0Yn3COekudi52pJ9fq3Uiwt+dHZGQiK/jswn8ICvvUk4d0654a4RkXmM3lrniiE5e0srYk6u+q3B66j3JedWo0u72Z1wF9+d1YuRYruu089sXwNLcseoVxX7UdO9u0Iw9+ZftoF2fUXp01yUP9STFlia1YsZaXmbD2XNH+uaNrj3FukQ6j3oRaNOlsZeWVCy0XQrVmrjl1tfNrVv6kubz4t1O1rfyb011gcRD/GRJkBfOtHEcWGPFmIKEY7znQlwJ194TB71w6AxD639v33t2Wn4A6B6MvkJHYsQnIpFJhvVkZhCnnlRy4guhGboXpLbzmpvG2EZNdC0vBj+x8UOb30ghiDVTiu+tVCmyojqNx8zjp6MbrVLcFQzF61o04WYJqBSLtYfrgX6Se/hXPGdvzXJY+g0yaGegMxupS2c80oTdLr2fDi/sZR2Yjq9L7j5WbRT+hX+8WKKbrtD87+3Kh6dP319oHetgjZTNsBNbcUeYQS5s50EoBfHZqODd2Y/n+SpCP1JJc0bz9YlOr3wgbqXagxaGPDHDg1tiLczM9o7w1Lu9ohLT/dT+yVafvsjeG7ouHIWwGWgbo5kSUJPi5SG7OX48Rxk9qIqH53PZeRFbje3Tr+MHESRrFffaMz6NvebC0QrgmtM72b1yWGmmF5rt3kreg1eSQ1AyGPTgWfyymWE/FPZpL5VV72hozAy2MJiemrIy6xQLB5pCP0AbQOZHH5hxXj2o3Dzq/djpUd2azCcmVYPZ6iGGpIygEQDhPpJse3bUoQFOwXpJSYZbccy9Yx19U/4+2/0xMofNvWy4wv1R6sym3eSouPgy9mDmVR2rT7oE09siK+lZxwXvkWgru6LzNJVKVQui8DKS4I0oBkKvmWBD4VCwrsLbc8RWfW8uUDWAzMWj7YF/vkGTM+89K4Bm4DsPOEyTv5/VNZKHW+ahXnY755zPPqBAC5UW74x+uHIvoa2qAeJtWpMS9KX0veQ7OES9ki5/+HHuv8kgMRRNkKFE9qClf+PAKjn877niFyG9lpvC1r9EOkPPhtShEKxS+hcPsHzU/p7dvC7L7HBE14AeX0Uk9VXCDhKyIoFS9vIE+GbI5TR+kqapWyFPqdSJCqQg14PBh2gnpkjZMSJ0XxcO0W2OGIN4ME9CwGHya8s1FvehrecrqMEtOfvbn3bWajhoz0ufQObyGPqKTREPA3WJM70QdAZ2mjzJtenhPayPtwII2dava1mdSjkEmSgxXwxk0WjlbvxjHhLbgESJTpHDNxBZe4Y+qetdMDeLi8d7wT9m4JW/s6aFRNOt5uJeRxlFPkbEGFBnBaPiei6GuSTcC+tGqL7QNJj6rM0yXfxlTYiEnTBVZD+ejd4PEnm6v5CAxVDVBdOJzv/49Hm+/7lHdGHMIsfPyjLqiC0IsAOUFO1MHkJmYvBumEN3CMMuugGAC+Q4VJQHDA8Dq49V3okB0m1tGnIYkkl2/d1Lam8phXrvtAUsBwjo3+tA415yuFiovE07up0GklRD8eTxUFoD+0SZgVjoAnPpYxtRhfeEAppdPNCqB+CFL+c874k7PL0AV2E5qD4AxesosBCpAtZZhTRB+1bhM5+8XEigMxoLyOTLJlF5hYBLuFo/CLOKcHovCqiWV5gAqQinpsyq5BusQEXS+Eiv8cSc3+9yVCNL1hTMoSy/dXgxvEBNSKez1l6ktl/ozNTW/+TdNhOxBniKCtJnSd+UI976PXy2SUxwViUqU7NzdIJPmRVoOFdpYCOOEJnJrNGIhAtfiN20SVLiBsAu14Oir+EKdU5Tg+zknqR4+DoNLlL3lGZL38x/+oZN7r/hGAXUEhCBnZaPs07y/zpfeJ1X8WhNwYY/tjgCyJSa9mb/SKQ1ibJ2dGTU26zJZkCiHzhUTnrec4Sj47c/YhkROvdY/xiUNDTfD0pRgT666vhmv+e8eW/fu1b0M8hGNQIj+1hvQOq80f5SeadYu7bWTBY2NT3U8gHdtg5iznhrvaWNNgDzsUCpF5MZgSBzuCB9DeDgCFm3aNP+UJFY2SpL+LuV/5xCoky8Fi+tZzLZdQy61p3k7h6aaO006hD4URLD+xqYoVizgCIpYhF3oqgbQlpNt+cA7gE0556ycMWhIJFA+0orGKoHtTE+UtVlD+LFT61ZgvHEVZJh0wW8sHB1eGFJ4avgQO1W5Vwu/rRevFZcHZB/SHrV8L8d+iGaqzYyVzmrW3r5Uf21JA9igCJgrucioJeNBWdB1srX/4cprJwZlI++3wZtS+GeXwxSMz4vgINdhmFLyauohFzorayQ4tO51Act/grTtSlvtNFLdFrtvXk5BXb8ih3MlymFwl0pRYu2dq5dYAhEic6JtJ9633+S1XAB7qD2SlNzBBqqTHmgUxZThjs/2/IROzM/qhjkbkcjUOEJRbO7FGJwxLXp3Z2SMMGcNVDTsrFr9wKZXYfK6Km0OJuCVeEegZF0+katb52XZ/mu3Wgj8gu/wOQAH38ZtRBfWZ6PI1uiHBnDOIaJqclQvWlSUVxk/QkOjG8WrtJ8RaLmJo4GdM1QSFgFfsBDJGJqZnHOGb4xAAABe0Gf2WSURFx/ljj+EO7wvE6BDJCDhN3rm4gu4iZ2QFnp1fYuGbYd3bTxW6FDLzUARIRe6WVdHf85TYKRdjCTuXw1Ps/IBcGs3bZACaXgG4UBbYmrYoBK32SR6lKG1wPByYsJ4Ne7lJuI5qRnjCEN0IndPY+71eFC0HdgI/smAFfDtYNxQM3VkIVfcy92LDUQoKaiqcncho80MH8v2756FyhswRwBtmWSdE+mdXOemK/WBpPlvXzhKwyWnSUvnKTJGYA01fzUxqu3jx1c6jxGYz9UlqEx2oI9MNM+n4rXS31I05/1xif8Pb5l2FaBqRdL/lKb+c59+ZaQLoLMnSasULoruX6XoCirkGuSolCKq+t3rADLivp5Ic2+2FZviLrgQ6HemeM3gF4jRifFQK77H1QwQvRBWFvRx1H3vpm9a71ME4JtEqwxq0pKdP2OMAZXCCGLKlhkMMlZrobinXrQnkZ9fNZXsu+FDr+zTHkeHLf/aWx/ra5KtzQPyjAAAADgAZ/4aRF/Aj70E7iSvNvzp6bQ60WwdRaqvTj5t2ZrbZfZ/OsW6oOPUZkeB+REHshui+hqm5JNbZ7+Po8fvR4TJvRtQV5Kzuz+KCawOBUmOyaPUecZ/OrygB96bclF1wLmysT7mut+NpdkULexHdGzlvO1fTxVnM1fmnJA/1v32SbHdKreiW4RugVmxduQA15zSep2On8XgWzNlDgoz0GboVOzJxWfKRI0JbCHgVVeG3FRGcMrSQ3vDo2AHwQQ/CJEVs2NXGabcJ69JIcOyc41PdPscQl89XWTBqIaM5VkhkEAAADAAZ/6bkX/FRbzAUYAA47S8dpwil9A7B54xuI19gu4H8gw9dusSYQhG0s+sVwey+BZ3OS8uk0ZrnyGMK9+IcrAGF6IewGWBL5+Nna0PuQOQqORQPGs8u3vRJFH/cru7XlwnvwF+2Ws1DeEpa9Tf5wSwLlfX/OSFkhozRdhuroLpZ7mu4YPPg+EmMMvIMsIgd7/LR6LnYiaX1HIOqFwbOhuc9YaaQHeW6Lt77xJJmx0NNQgAXCn/58KKdpPiNCCMVm+AAAIXUGb/zUILakymARfHCTxO5bVckRVw/hd/bYUCw2+Ob+BKtU9eQVrx0WEnJwoqCg7G3uB1YNfefiO8ygYBTmDyJ+wqXioyfQpKgqJATX3YL0XZqohJrOOMGXcRjml/8YyDwYgTULrdGD7iMt9uoz/41GPsaupgtk6nvXxc49tEFvzsBVtlylOC3fr/hdO8dspuHmdlQkRpc6DuGgVKqitUAbAEs37cbPc+4OgLnSFtIPWdMA84JLkXFZCNUnUQIFk6aR/fX/xZwSVM9ZNwRy1jh4tfLlZ/aAfE8v+tEJepFzChUYLVkROxuoJqLkNyYfWuQ9rnHL8gdahB+bpPFkGu+llV0Zq1OFQeUaJdKes1NVc9caw25ktF3ujJ+KyMB6KDUDbTW+1RSY1Je88xM1F2s0UqAAVyF6TxP+eZenOnrzlYBKoeOSGUhkCkjRQAmfOzDWI0KOGfDlGD45tqHlKFH1SWgTX5U2XZQfhQxsEgpIKLpN6O2YftLkhZD4ARs9D69g1qzMV9qyBrwovlzaRwuzZE+FD7TKS9Cf4Q6B7OOjWIzdMrRLJXzM9xmcnPJt6IEk8KIv+SlaNeNSH/LtTY5RvFm4ucvmnO7U2SJGjS4kyiCWUt61khrhtBHww27HDWz21/aI1mO2SPNz2NthSXdckV9ABVoD6SqQ92NEi/WQwHyVQxIEb5znZ3SRrhK88gG6k/B9Zinlw4gEUVz83ZZ4kSVOFnXap2cFxVufC6PH8LAzKe19oEblASZaoO/2+k4GJivIHK5puNcdejH3PdBVrm1biKeD/I3pKVpyP+TAgZ8Zig/xJBIjXeYasoJJxbbKWK0eForuaQVjbQ63Kijnta/TpWAdvCuQ7L0ZaLgHlZ2EUkTjzD3b0gR88gsXBox2OXUXtwo9s2lOqP4XepmehXLFOCUW+oXkBg+n0hDMF88x0rg3LiAqmAeltujaVJcslgREqdugmMU2Xofjao4xAsibXVbsOvqjoCwXp/uXfZPDUR8uXgX7ykpfU9E0D22mWBq4QW5C+Xi3A2Dz8rsXn1KZRlV3hBFWLA5nN1Y34TNz1qBptAQnFHo7oe8K+bKHKNntASn2L8umSvb373VyDubDs2T8R8wwKUsJYUyygeYtlaviRgTS+rMZXr9BIFXbbJiEyga72d6vBR4emb98gVYZZXylsudjktn1Iv53jOjPiS7BS7a7MbmaDlZ9YLofPZHjqO5mRFB5TVyEhDYiCndR5D7JuNIC18m48zROYXlhzmURZfTZBAIVcNx210QOza2MjaLV8izt4Sivvaxf8fvcCBFaIhk4cK13rugnCtInUYDFQcNN5qdzU7ZtAAF+aKEHWqJMIIn3HORB+D9E7uN9cC1ipTRBRsU+b+LHAhQC6RQD6hNWh5o5OV125lJ14KUBumNdOsslRaKp8zS56t9eNRMcc8Gfx9K2kX8xcWf2w7NSmeZ4LFnzWrXhBExWx/B1ad1HwO0AMsJ+RmKM5oXdb7t0N8OTwc7mcMXcIE3YGjqp7UuTfi4w6jVucfrk61h/bKaEIgBpP2o4QkSPosbxQp8rgJZx5A1rXl8jj+tVSf1meJLUgGE//D2XoGbNTLzJ5gfgQxKiJq3zv3bxQxYvHZT+a09LXS4Ccr9ENdP+r2q5iFLRG3d+ouwStkvUf7EMlwpxdJjJiExWCesztgJnNTFNM5gY4Coi6FcZgJjVnE+fl7k3BLpjnIuhkkrNVYsgmYfqe5Gf5ncootXtoIYVyYl89NU65EbbQyGKkK3sT31IFjutxrE9J6rTMXypNG9mFvDMKc3/mi8BZs8IVm/djtBXCp02KOsJSvFlBc34XO3aVxQCG4YGrJf1FWFLxgD4bOW2YvulT3+iZcTjxhJ9Evs+hXTC6y7Ubu7CfWVc8i6JP1D115Nbbbvtkbz9xzgIfRAoaOWyt4cePnh8tngu0VYPzaEQV0mpniw7Z3UToKXsCVjZCJthFRSAjsxZDtfatHiQ/1e/VtguJYZQqyvWosDtRyw5Th3f3F8+duh1cqq5U/2zA0IU8Mc3UFe+/4z/SjT4ZgM171OueHLCxHqPauaioBB8V6PhqzRa1p9p2riqAt6KTgbHfkzkxiEJGgKVzLtKNRjrVYuBuh2DHpGqO8CqqjI/GQt4tdSWj6qZRLSRkeCvIgydyva0JSbWSYzJa8PqSykNNG9dEJa7w0T9uUSoUjCH2G4Tfzjtjss+COKvcU4/IW2sXxMC1q1k9x7rJs91kSHuf30A1UQlchmqwTERBTkB19FhPuwYt2vsHod2DLrpfvvNK2wJQUkRVBds4gwqqNDT2en2LHZqAqwkNNFGFtOf7f8U3B2ZqwkjnW1pRsujxwFzU2OV9e+7hU6CMZhBA0xvGrV2z3RUUFtIe108jo+RaSwuyu9ULJO4LzUktXnwiPbjSviPlnJ4mPmaXpTa19vZDi5+1Lmm57Oz1411exQtPPLpAC3caCz55hUo2NrFP8djoMPaY3wR26S0lbpH9ezlRiCKA1J+g4bHIJmyuLGFHu5EYNVleaF3ZoRFn8TJvq+Mn8vmn2IX4DmDvk6l5rZunsw/PJeHE0MPzMzB9ocyp2F3NQgNyeDykmdOgZBvstoFKWt334yPmXtTCF419VaZy20BCmJNGKYY+JOhnmRYn8nXcju3mEJKp1aj8fwSMUoJJH1q4ID7kyzbY/66onjdMb1XK4IcJFluRp3t6o7t8mPdxrHjqsUOLw6rO+Cn+n/EymIpbhtVd0YGv8OjKDu5dSoo0RJftITgUgqE6wtMLTXA0OLwoIh4URhz32nrhTB10TbDVQkkAqh7ZVBqPDTEcfRjeom+HTvrW+3e4mc4dqwbdAAABdEGeHWSURFxvE5QmC6lWVfziFF0uNwpXH/xWfI3VxcNj+u6PWLVLyrAFkwwmYi4pSYDHwEzzRAFYwdFJBcVwG9YHTAANBJSzEeYvQKN7lRkf5IqLlokfBGeZqy7+bJUq8Lkk/WO0nJuPshaw9sr/V6bgqMRYW5Z7JrD+K1iuIv5SwUbS5MWgn9Hjhg4fyWbLwdaR/wETlK2OQ1/sApE155cjtqljEflb3tnU7MBSa4N/3WPCLVUsRxH9QFljZHnks4VgwZeWYIauo+0Eq4fTIMVXLW1ye8IDrQuXnA2gLPkfXJlYQO0Rrg+fMdECFElOvreQDTpdkv7EPdcXxbCTT6isAhnmK3hn2sGWJrqVOS1gZzAeqO9vYjIVpCV4A9l7bLJhwCUdYh/4//gyhbcSsWVZgQ96azXh97eZ8MFt0Amw/tm8eXQchpM1gre6GYKaCWZbNnDdytc25GkbJOE82mW9uC0rqlWLExdiCq/IDrornBwE4QAAASgBnjxpET8YRqbAGfBiVKYCsY0DQUe8PBksFWK73HOLn6HIoLoPGqEUSEE0atoAdFfpzBjlgQMkBrhDKrnWzijj4gERGpuDoBDty4A9asxwhW37Pt/uGyF06a0XcRz9b5/6AJJOd5uzcZ0r5o7idglN0Q7pmFiWvzMrvQVLWunj9xbtIOeKhu+uiH3ZHgVHCKPgw2yHkct9TtyUk8GpNfELhDErusD2QKo1+FNX6qnvZMROXh5uzcHpqz+XAZE6PXikxf0Xe6PqIiFeZnjEpMjO82jPhPwExrAcYE8dEAxkb7EWteySR6iqYYS3cBpLCZxGGINYlNM7xMl/9Xsv2lN959AHJP29vAHxjFOB1p8bctfX4Swe8tVC8cOjX7JVcl52PMMRIyz4wAAAALQBnj5uRP8KLg9DgMqrrWZXIC3zFJhYX6vDbi825pRUCfDkex9esQXHvGdpgzDgsa/tcUBtekAgMJnjkWcBhjM2VcIuCLQ/rp5pdTGqs3JnkxwC0A/w/UzbhNpjKquhNuYN2LQWxCUzixM6nxPGa4zvktSiCJp0zlGpWzQWUQyWg4PG0T1bk3BSgqE+9awWoGq2qz4kiCUlQY62DG5dsuP9/2wcTayUf3bDho+EpzhSjvUP4DgAAAkiQZojNQgtqTKYBCP/BAb0ES6Cem8Zm+HBQ0XcCq59dUqZ+yfQSk3/QLdwr2wVhuPJfG70s/X4qwu+XPeBM7d685einhGkq9n0RLpoF4aN1H67eADwcO9pSnrgbjLEw5Xjzbn9y2FsoEHsg2AvDE7a6Jiii+ALEhqKjVKZN/SQS0a997p20+ZG7J1V9xDUvbbGepD70JgR4mr8UlZdJyQY5EX3L1E5sxUcXeTys0n6icMIWimFTDQEeNHjDWibVFGuDsOWApGXTH3RZQSMWgWE7eReWHDQPrTbIIDZXSkwjAswEQc/PX7sGFHvrqjHdQGlieKLa6oX2ooXC6f6UdVqWx5rdRnC5etf94pV6au4ptSBwqv0AhZ+StTC04G6lEwMjk3jD+jU/kR+Zt7uNu5+MWrnM8kY9Onqn+HVlEkaaxK/sSZ8EJIy8dOI1YMDfcRGbZKt5/d+IcSqUUphyNg77d1MZp2QZjau4T/VfFpVEToG5B/GkQ7Po15ML7Lj8lLoyJfGu5Rd0xSrssePf5egwcEeCLEjXVpBEj+qHpDvqbXmEnZakmZMYPzfzTu7HnZRX/dtbJ1CVVPJCj1eqfs9jJ7E3JXSxJX4FOaGCsT5dKBdpLLVK2V9u5GxHKlpFriK7YHdbDwwSwbJGlrFZTImT77E08mplVKYAa7l4T1oL+/mFr2l+xl/jB2n2znKHbKO6gYRF53ZiuVeUcmtlV0UaqbTX3giSshoL+GJNfzI+gHc0XqgIuhIz0CNgNS2IAnHKvMYbOHLetqGWS5na65iqTDJIw1gDZNk0LI8eyWxD4F278fm4OEwDY2zH2To3/2lKbOgHgfCqqEdO6aS1grwaKEVTXBbf9RSeIqTv18cGfN0sEcO6wWMxan4WPmQhQ9Gwq05Eawd4N1j5SCPU9y+jlTnWqI12AwRLYMQ4uAYbI0+2lSD8TRp5jhAWK69f9QM0nfB65gBezfzWov8906B55URxz5guwjCx7rw1gAHA9G2FYfCttnDFdqsu/5b1PEBxNat7whvcrb4mpm2dt+hoa3noKFR4oiyFDdm7VNFAnaU+9M1QHTtMuDL3uDR2KWnFnmcPDzRdGh5xmQy+lDMV/a0oU6zsSNU3s0CsFsYbdzckWRRnxn3yjIr2W3Op5pW0XhjVyG5YQ/ee4SE4apF5zHLI/h3czICB6cNhLTjPpxZoLHcipuRYCWgKgr2/8bzbEja8y+adXw+x4Fo2qgnhCt8Tv3Pxe9eEQXRW2KBhndbsL1nxgQwTr3BTcODdb1dhpjwZBsT3PolpJN6PxT2yy2oVdjONmhQ2VP+XlpFLTq+GHM62tcyhuiO+435/7LzuJmbePABBqe/ZMYcrdUjt9L+XAQsSkJPJGNvZRAN9lXEshWjS0ZpTF5pw0H13R+7cDulEERpUtGR3AazkKOdoc7nBEhujIXKJbSEslcs7d4jTJVJRqVtfFoQhCh1w20RzLEV9OfAxdI4+U8ncvRdZdNx2PA8Dfe8wDzcMmLx7yIpRO09ZIVc3Bw5LgBPCXFOMSIuDi1izJkCEjBcX8vLrQ9JRE/9Mry/7XsuM7FcisZDyxg5BE1im7yHTnnHLWaVgDDUAgKt+uDaiUeXLtczzi3dsp0RQmLVOJgnOvwmTMySSjyRYmkXugh4EyMbmMTnwies4EBF186WjKWlG9ES4K4SGEd7V+PwLfWOeys5hEmc4akC/PMEZysLjuwj8xKVohiU4NHy+uiPnYLy01fenJMmmajK+IVpEd0Q6PlYgr86/+0P3YnGcW1MeYV7izF4BmF+0ZN8+b98NXqK3KkQ+4slRLeToHfT8Ikqlw7pDltkodurzowBoV2HhhGraRfxadUVZlWkFNPtia3fTrfsexuWYiRqP+sB6HcNqiIzflKMQYhpzJDaNg/DJPjfBo3vog/xpIgrKnA5qSPoLOcfGLdRQFPiQUIQemMUlxpWjln0l7jUifbLk8KoesvGlkSjYRSeMyfa99bvW2MPKsb7ozEjgMSjdcxFInpC5u1IQRr3V0sktSY2SQwrcR0MmCok+01BSzyGWUsGy9WFH4iNuKYOOzwLJyV3HCUrkkPNuNRebVHk6PZFsw3lfSyLHc1M0hz0XRUPrV2gvEkQ07zTF2XF8qqGPWmY3n92HQKkOIFmT/fv/VNLx/A8Sw3fBKtehBNsZGzgQjFIjpsv/l5Hv//vLHMDZqWM3iTvqEqNH97A6H61fDWBnwvcdK1/RGg9mfRNCESUFVfghk6KVULb3Di2wdm3vFCCYuDhiXSnFeS/1zOa1dVCXnupCd821jbTH2Ko+YCT3Ez/vMLYtjVLpejq6/wQRen3tJrwv58GC3M91ltArphjXzpyJj4B6VBD3rL0QE9z0jRmY0cXxRP5qyjSJEfa+mbeAVQPokAmKJgvCn3YjdrNeoCQh8ka1f/cBA1c4VI2swcmsPHdHY9UX7kC4mVkKvqTrkeQMVWHcE2du8BcpoDsWdu1xOyBjJ0SCfJnheXIUsY+eADLmDGql6MbJTUaD+7OXjzGRYe925apb1R9V3/sQTt3oaLanrjdZ3qa62rAvBEIQ9ecttlCarHG6KZurwzMBXN0e9CWbEiG20QZe2WmySFvlsSg/fSBAX60Dpjg6tbxs0JQRvmiNkexNmMx6sHTxAJtLNLZZf8ufzaApj+j1A3W0/NPHpOFwrxAZpr0pYcEC7wjp6tW4r9X+lkXaSWIXXHHQPkLAUPX5FlwbUa8uf2lwfybvwJA08Rsog7l2CMIgHByYuOHd4EFpHTUBuhBv59hWFhMHVivefQ8lXl/2g3z/cqRCd+yBWU5ehLajowYal44Kbeh0W9TW+mIlhy97cN5kPaPxhEs3gNyjtXjgodpbhc7sKBHM74TcdPnXcyNQuk2y1SS/Rgvqi2N4IxtIlT2vlKCPGck/M7zpE1WmOCjFHRSu38vuqJJ8p9ituAtLOYU8mXleby/NajRj0UbEHbs+Vr1Nj/qmdscaJU/woUQ0wzUkrjcIJzydr71oBKd/CktT2aYNZhtc7z/2LyeME6hjpDO4CAqT1bDWBleoBJLsyYOLT3l5STYgb3lTAbi6rpEoSn8fy4ECoTxqamZorKDumrYGO5jwQAAAZZBnkFklERcb2hEOrCmsZbOeQWA6s2sAYPaOxRGX30k10NuiV1i22baeE5YkrTXlYrDw9pHGKdXAomcMyRzjAG4kAbZmw8VASY0HUEIvBhgfKiXii+s5x9OAE0WzJRcjfLtza/6ZG/Nk1rKen/+AnGfmOgyvnw72h3vhqsKesf9QCf59LjGZK5CSW7WFMLfbZE6hBSyz3jr+Ceg4Mzzj2HxslWzqiYMyBQ/fGjM0maOrGN/YE/FiWQm0mL0NQoOqcH766c1jq5YfGPr7PDybqUgm/qHWd1zi+lYCgdaBBwkWHPYt5xwRoZ0OUbLmnwTp8AZXTAHXpyCZA5Ee6IDLC3M1tSVWz+vtrBjY6lqTYkwII6O1EjvDgh1Qe8Xb/Ftr0Bf/fu6DpC/xATRR3JhYmFC5ITZH/YUEO1c5MzfWqzjNnjQIuZtjirJGHUKhdr0HjEWwRz+3pNUtRihXj0VcVL0F5BkxmhcycPpKHCkl1aVJMWyVyKrysmyM1ZeiK7TXBVIcD6euwWsmm0LDY+UFAn+U6nMHQU4AAABCQGeYGkRP07hoFK/B2rG1NKDXCy4/Z3YLWaOQW8AJU4Cdc+4l9NSmLXJWy64hH04wSO8Roa6C9t2R6FRTneOW6iux1TYMrURKykN9rd/zvBQaJSjky92pGO/mo0o1+EP8GAWXl7ix0glD8cCIDqB20rYvGc/8X1Ertc3Y71EyhSneMM7az5+hj2/nV/h+KbsW/H86H3jVYfV4Sb+Li/GVKVNNY2Iey1nKx4ivpP+yDNZHTR4KearL5/QS2+uc9ZiNHlVMXLN1i9j+FGtQURZBafr841xLuegXS+kBFcMANYefdDISTLQ0xcst3CBujW7QhXK3swCf43oSI0d17UJJIj58QkFjR3wDoEAAADYAZ5ibkT/Io84QCmldN4xuhXyfLzzkuRCO1pxSN2H0l3A4MIEDL7aLuMQhI2GRupxRzEW61aH2UC2o8ltoY0hN7ign5rKEqXTBVOzr/wnQ9fELASeC1X3y561BzzJDoT3Jtk7cyUDWLEhxfpD8NWblBiEwdjFqBpF6vp6GhIYR7B0UI1S/XZVuEuc54vhFfjUE2Qd98ilJ0X9NeWR5ygSUJpYCgdFGnQI+8p+JwzxIh1scgalMGtrCKKzh8fsxIgjA8SYhJnPQPpDC6xE5XpNcJ0ZC44I+tYMAAAFukGaZTUILakymAp4/wAI9HU6iMeEw86fWw1m8V7YKmjwXCRGWg6fZpSDuWwjPS7ANi38W/9seT4H5IwUprJ8UxcWcEq2RszFolNiyyWunrXVp1m0NiOjqJyh9+H3LjKGT5o9n0x8vAsS71AXhtOnq05yEQx+LN/JWjCu+e0VWmPDJNsegYdGyz7lVGUkR+Xfd5zee2akf9Othyg6pf7ikKlT0XcwghodqsR3DtG8fSLRd46TYMTN/qDAAamUUBfaVk3tQ0tiMJ90F+zw3RjXwG0IrpyBOpUUyHROrc2imepYISsyBlE6F4da1V9OoGSJ1dUhYbdSr+mFOaKAIELWqEiJsG+6Rrvml0w386Z1lowodyz3PxIcR8Qfg29nOnMrqec02kPfgEOyHGl7AefOnbK2YKPLTrgoH8XEqPmAHtm/PQLHg3ryyxNfOSedUK/onYHZ1zUpKql6/YYv8DkPP8KicRnWollKkHfUof/LhcrW0OhfSr/7hFHIbg9l+xA+ubt2NmnqwsuJfqyuEOdDgHkPAnqPF39zAXPQBeQtY0hioSISsozniJqPHHM7+jAEvk7AIdEJixYpctKENF24ux6gIeUGyErsHc0mDD3XBKX/G0CDuBx0Zn6phO/VbjDUR75mYJcR4wl1FdlBb8AgBdyDrqSHAoiI+UmDWhBz/jj4vXSzZtmJvPndZEPkZNt0wuH2B7jRk0pKaHCCBxM4mr4NlXpUjAjZLw4ppKvmG/sJgAq9CT7EJcxLDlgcc1CeNJ5/KacrI3h0IJkIJcBCAs8BKQ1CFVJ+9e8mjpXSqQa3jAaD+QABXhn0rzl6Lk84jJg7PnJ+qwGXP9fLEfE/LUgC2OHNjsmTJuHRN1bYO3rYFwxUyxCMv+vJUBih/gWdqyg8mmo/3BaJWBkRUvboH5rVtuX6y3V+r0JnWpfTlx67MSON3rO32ovpZyoBfcNHctTL1t0dA06O38JEs3enQgRrinXkZ+BYZQv+cCDIpXQnGoEgJld14EtwfiAjamCf4BwOAiYbW6afASYmD5u0cv8DTOhgZ9hlku34j5qo4OlNzJo+CwJMSUaDYsYTLHZA0n2MtIv4PBzgnr7kojndYFZHI9YqEr8PaTddwZM1pgDuMXzsvQy5k1HvRXdph7wgt3Vd2lqfqfGH+MOLnkr4We39u1uEwnsEbf/Hvnp0RXn2R94oH7yZCpPkMuaawe/FPZhPK94yu3YmzU8+GKrE37wANphbU0bzwDHKD74gdxFrzhQRN9zXD6pgaDaAdpd+ev8wT2Jnl+zVRemLS3o6gtNAbJoWHpeMdo7svjpvWmtj/38PCzX59bTIhjuopHEa3LT0P7pq9sMd0RqCU2ZGx2wR781/lFGrOIvMbf/CxBXoPofzMCoohYMespwP/glxaZiONdM8tpq6iWMgMNDsSbYwvyAyclHZ2UFCQJwn0y80q23W9d4vGl01nhq9U7fDLGta1dPo0vLV+kJug7USkub0rAf/X2wp3NQX1Wb9SQlzL/gm5dqwQJSm1dQxVPPP3KqXedSlxm97MAjNUIpt9GQ6IvpBrw3oYPqtnIQ9cUhqadAZuXsnitzFT0lyBTeGiBNe5f5LRkqhLrnTh8DMfzlK4wWxuNJZespQjkJ0qXzrbuqEPAoN4erYfwNJuN54S7M0jam5ARWGjDTiCxnE5jsVYiKa2vrhMDeXAcX6T0bmfxAWwxCobAV+BdinNgpz93WLWlLReWrKsIVL7/ylR8WmHc4uDgUDgrl2PCQYTh4PEKDmaD4kwaVGdsEPSVgoBcilYobI/JsNjhPT3BYLOqv8rfhDL6ADjHT0KIzajkX+cqolWxAZLosmaPHcEXQGJlHzQxq6wk5v2UDBq7keVJ6iwaykO79CXQjKCkypYvo8aEDUZbQgpsTqqmRWisxWfkAbED2URha4F0cKj/loz0+7zcv7iwvt7vl5AAAA3gGehG5E/wXL9ks87P3NaE4gV/I0gpKJe3p5/Fqi9/s6s2h/cC/hrO61j+Y64wwnBvs4voQG+ycewaTSr+XInyb08hZ4cUX5cSSxIS8G6CSLCQsil3+VepulP5VipeTAb+QA/nSMdKZnTHePnnngIIp0iQFgnEMpeYIuwP4lHNlEBEGnchf95Ppot1KlAozBiyT9wV5Sqnv97FUIxZMJf2SDSJ/MTv2yTiro8DcCtOnllA7AxaF82jt3M8L/SPcqYs5ak2kCJbtgixZQM3LcsiIx77+pqCMKXBjK8eSbgQAACVFBmok8IUtkymARv2JsI9waoJHwN9BK+yAF1olQJ60kRKAljOvMEsk0708hi/EFtqYPj32tD56RIrtBWXzvaSAvlWbt50lIZBcc97cRLFVQuUpWrmqE3Ob9MU+awdpCoqsovzqBcYroerugPdQHg+ejvZxeiu59KlbheI7cMbvfOnnzuIrXTHeOdMv6Yeb8MEOrOH9LpcTwLy9aFLlrAUufqDS0gWZ7iMswiAEELdeNl0QFa8fBJ9L6hbZG5YWiT6bNvI2GAk/PUlPhE5JBruvtUgVn/Yyz5mu3RrkrVqdlCFwRgw7JIIZEgBud8kcwwu2GrH7k08XMHRttRCOG9GeRADVwGAkMQpJ0g1yZHr8GdhlCTU1U2Ia9f/BhXmvjSwvJowEwOI3fUQtwD9A9kHqqI90bgwoFHsiOJLbYgeFgtntYr2aZSrO5Kx7/jhRHIYW+dpLimoBlTjZ4oK6wK7mtmAIxKr36SRKJj2mBomPcTWUUkdRhoN2P6tcADknxlnNiv/31ATeDssgfG5nncSOqKHQ0IJnzcfv4ya2nJ8IOvnbzDxIkitOEqjJfWHZRZf2pX3yB6ysx4g9JskTUe9kJTW4SmFx3kahVyqb5+ErhrI3yflqHSGA3unpFwnZ/jdIWzL7R8305GTmbMEtNTcrg+PxRnvgJ9bplfcSad7seKGvxkSeIZAkXExX+UUYwfJqvbE3MnurN2ia9m0yePOnHKr0ctwdZaYuDAadubSCtnx78R+e6mZm6OrpPkJ5J+gc9G7jB7DEhy5VwUCgHRMQUzH+F17YekxAMnIbb00N3gP5Ew4irrMRPpTA20TqoMvw6o8jSPEpBNVXC7V4lA5zqQt6eGVC8qXdKL1iT/7ZB6+I4VUbWa23qSXXvtEEnt/btCv5UBWf/l4gbC7v7X09fQJP0k67PhVFfznnlGyd3SLf2cg5LCoetF0c1QII6IM+ND/+75SM6efM8zGf53x9P7cXu4A7USrhYRMoJb94umkgkJS2RxqJva+Lr2yyN93yE7ig+zb4H5MC5IQgcHtRLLbQVbDjRFZnveF+9LEFYtdFIouYtP1JGGMUOBnOzdeNVqaGj4IHuhK5Ech4Jo499TgoitPeqiWVioOwWDa/X2pF+XaCjhd+pb1BC40IZ3Ygesfe2CNH937m84PEOe6b3K4hZwnUGl/KqlFwcx7XCUBj+hC1PV5FWPOCinq5SAUwFZktVUyS9S2ueptf7HC1zP5Ko3+ovi8g/ptEmYfS4CJehKnBOtQsNSm2jkvSMd9mbWqWi7CWEErWb5koi5Vr/ameS0ITUvXPFRI7m0bscwLBKYzuJcEL4/goNcs4EbyVY+l6vMCsxy5R1u97K/3+QKXQVKApsQv3tfrAI+k/QWac5XvdaySTA+g0VvGHRyZdfmzf61k/Dw2AC8Go1iR96gwzSPjXo0nGmfTKCTC8j/PMljsKH0qVosRJlgv+5dCn27lBcP3L5dZJTvpwEM4IX1o61/EH4Uyzlx3Of4DPNRVYPh8wgOZ8Pf7MR+WT1bbsbaTBIAUaefjM05LUvQ43Z8FuJXldn7jry5xiLTgFBy1/CKFrL8mulxZv8wC98tE1uIMRN0Zs/GniEC9ha7/YCzcp9PodO/O/By2nhzK0wDbIKi+F2Fvzgp2uueFt2F5zekTKnh0A0cBJ46pkQE60zQJhhoWM7ZyLh6JtP1Mbq/Gte8SVbU4deHM30yUPL2KzeBuCfLejKFeObkIDNJiLRjRy5R1cOaCvGKP7Wna/Q9chCIhyW2lPU1Ywa5ja7wfC+b3hz80ddV8TzOz1ePQA9jlGptCskwMjRT1FVHd2fva7pZZjFGoqmWcluom85mxiFecWt3qKEgLcjxoy8ib8y/Y8Um0GOFPfVEESh4IKKYpdRNmhJzBDoF77SfmWcDe55PkaPd12TWKNIRwxJS6Nyb+bknzL5jnR5juN7YA1vvYOZTfysvgOJyPIJSyDf3yKXMfAjS//IYwrnYnOMt4zFNaQUPrVSnEoJK2Rz0qvjCQ/vhYKcipTrKMKhN1pWVdlv7m2Pl7wdpf4nFX9XTLxNlfERGfDDqhVW1QHyjHUgl4x9sw0IMeVuQIpZPdjgxJHy/y5R0gJB9DTB//vqmYRw7t83gJPZN3vRwf4Jz6hoYD3ba8gaVfn2ZcouLihhRzQK51dj5/0cmMD50HQJ9cNOA2OdzyY+HI5Ewbz6Q9L+HVOywvnCV0dams1VpJvn06TXRPIPm4GPwREv/8kTNgRPs0LNzOhzz0CdxlGH+J3BiTMJkrEB/p36edRxZ0/B5cnzYbllVwilVzmgmQM9OmPY22MzEBpYkgVhOTspyeBJEcXNzevc8yPG14Spm8IZsi8EByr/vaLi8SdtZCLP89MGsnhAOVtzuPuTZsgX9lcRAxwjsEbqUS8cNX5ZmxPxtzv/wo5T4cJ294Gr7EKVbAmj6xfbwSE0TzcAGbl77gfFdVW34SxW+heoxnybydkw8lqePFJBHfGFFbMZBQJqyxv3jOBMPdQl2ZgjxlNGVTFGo3pYy8/1Xu8SwjoRXsk2tUDdNJXQkCWMIvbiGFLOOTXiZXMJBCJ4ccpxWfqn7dz1zp4LbC13g2t4dbgkBK4aVVFzrTxwmqXETZISq8Axg3uQ3fWVUJVeHAYFSCT6y4lGjl5bHaUEokzYnW76Upys+c6NtdXZmmK73yBShf7jISVCaLPqPBWhryba/l7dOb9LaE9M2BReLqd10tDjawHDbaBA/l9MLCUx6VJfcCiF4E0hvFYAKOKs0sZifvO1KuCOB+QhXWvXTCv7wvzv+guMEJnNisR8z5YuNs80M7MQC1sx2+M8ccd7HMTC4oUkktcLeIn3rCoscepe5wiIDUEATz5BBV5/MbVMYfp2/YYp+oasd+wjjsVRn9dNVqhyp1YzmZv9WmXHlI4QWKuaTvKc3TKqET3jccPfrcyLIwYVt+dqR1cCtsD5ZYPVY5wG0E1KpjPbvVGZAWVr8hcmhBmK9LF45OxomNqLQgwbKTB10lH9PzIxH+TSYHcvwAJTc++i9AB01oEvRQjD3h0yELKNfD+XwlcBPY+7fc81XYlvLT2qF7/suYBuVfr+mXivxjsXvdEEQHjniZv2ebxm9JILiSb5faPdrA3Zaf3a/UKMoXDyJ9sHV+8z03kW7pXOcQfveoEAAAGtQZ6nZJRk8b8kchfTgdp4FTG/wgYtfV6HpZ4AS3VzXyYanorCzBJc/2yIU+sb9HORogpMsFOa6grlQcO0OC5WUIcMAaYhp/NthfeUXCCqURuSQ9tJRJ+3ABaA9iqVHu5xHcCSWIxgd1Y7FCrNgffp1fzl5PhrDU/lSb5poFX6qtuRe/pXsGKMfzok527sd7WfDTKlCITkK7yEDG8AS+oxFWGrmSRJpdGqecbBC+VIYiH++nFfSe+ttd0E3KZRwTnD/Fe851FxlY/l4b2xSXfWKfrnxoKlLe+sq0MERHZBlWh7KSkEG8VvpmaGsRmPoU1qxCv1V17Eo9AJ5wqctY6xQd3WTEBGE+/i067b5LwGqctjEbWD/tGzcmPuDHVcemv/s04gzRYwllDXOf8X4FIgYZH7DUs2uA+II8/d22vRDzMZWY7xojp5W80MOBlBWGkaOMm0uCwrz4kzg6HPALNchonXAtPj3erH9wGtgSP5EhySqKASDbhY+dEpbL6kD4DNz4GRWNUe1V4Qi9FsBN9/Scm7xDX1khJBVrfosbv4eh4EGg8l7of3cZHg7eeBAAABHQGexmkRPwXCsvwzNhW6Ydppso3tkSQy5+kVTSV+J9uDHkvmiB7wS7oRKryyPYHMvDPBR4NBXJ8FqZMdX0RoJInd+biQjthPC1AJS0Kxhu7QyhLKGShze0610gEqBvg89WhPdXfk9kjRWFPOOOoEGZ1JKL1Wh7t0Ha6wVFVp6ONR4Tz9/Cwj9sd4c5/+WgVVy3XoE62O6+eRBYLtAlPsasV7ONKd2clFgRt74MpZD9+AVwSw1PUQjpb+cP3Xwi+ichFrVSjqHI1PR2ZE8JxH1RN53UWehLkkoR1E8DYuOcvC6cKmbJBnEJSJTzqs+eR79mvze66BuJ4UHEo4nyd326ZVWl8KPEwzm0hMFGa2ohI8yP+78dL2lU3s+jpUzgAAAOgBnshuT/8u8Ekl8ftHmV7lo26mJoxCBQmzfMw1gY5DNUATaoH8OJdiLuSWQecq394Ung1zffOe9MfRGxLqkuK+vwug6Paeg+rw/fcxfhT3SD02sfaICWmMWxSepD3+kalpEaI0DdJcFf54bxz2+jKdpwRaFY/mnBmiw2I/R0v3uj+Q7n/EB7fgaj6wV4r6Wr3bmL5NPx+GaBLZH7KQJ+lr3aqoVdWXTQV0BWs/K7AxMfi60ZPr+4HEpTnTffswefGYDe0ec6WF8rO/9+cHfe/eeQ0vsWSGQN1LTtmZDD8HO6VsFqB06LrsAAAJTUGazTUILVEymARvwDNjNsNmv/xWQYmJLqmRipADfaWJ12+s7+5i8eu2lT5HN5zY0jqiBfabEamQxjAMsh5PpE48Mob83svRi6QCbdennxLlr7ybmDNI1Jkni5o+dnvLjmMZ/vn9tfnsSPMHrjVw+KC1GR4mKwJDmAsWkDa09wBDLpkAYAntOcqdVmS6G0blh53lxD7TAlBo0yeJoLXM1URWaKFQy9sy9CfzoxPg9IcOieNHNvofu69DimJ7/QHEG5KWiGxwrqOrtbmeKTxo/mMNlZnLc2VOaxAihyfX3IZZEcD7nu/8zSk0stcQgBu6Dl8Xp6ydOya+5Um0dCfXM3i1+gqWULRmhAtoKXItR/Q4/oiPBQDMvsMCinS3yNSsIwtQYEacBIKR57B30RqGiY9Hxe2cNZiWz7KB97RIx6MtxWyto7jcZW4nGvz4qLQUKMeftsudVIcdPVCBxo5jizKiAbajuWupiLD8MjKiXWF/aZy9S/m/i76fvT69iQ2b8IeJgLICf+L1TXcfN+HLp+NtrZLw7C1pfAYo51MkXz74usXvaG1i0/Al0f7Zk0dooP+dbMjJxtnxjk51fcsyZiywUmFpkohaoWQXOF+4rag6U+9r1XrtxGQdvc8B40UNCYGvQ6wWFyC39QSpiwlJ2KLOGnWud3xYqYsfxzQ9YOsMxtxSlYJtj23SrlS1ROkVUnXzWOrIz/bvwUVTzi7AOjguGnq40FLnEqFvSMgiUcghH1bKZxbHd3w25RkH70HUrdAr4Yrcn+P0EMMfEPxtJYrrc49j/C/raho0yQE0ph0dtEYkf8BdxDii/ECSiV7UvQcwlQHs5u+ZxX0aeUI6kHd4Hc+uDlpQtrjjLcE6JWIhHYc7WXGQ++RsqdRvasv0tMErEgMDV+5QmOFp1oZyrya+FdZSuG8QukOTz2crVlWdLsoiaN4RwG4BAK7cHCCMkmBFXBDrvCXLjXnWEdPjmZTn8zgsypXNuwKNTI1a0/hvS/SXhtl3elXyZxl4VrtIx5Fke+Y73rDxcj1xkdf2W+whX0cKaR1Qw+cu8kYIQVaGq5DfjlAT5PmjXEhxJDOS/LnOmV6C/RdRSMKyhyp6aYvh/yM83dWZvEtkL93zML4uqzLIjivkmBnuLUe8ZFe/pSNz0D/+hGHQknVWjzTUzQogxraNmHzynT925mQ+qfC2gMK64UaIO3IwcwV8bk+uwRsXnds0XZ0sQTHMr67mSauj88ukRn5bd3ZK2CxNq5PZIGfWI8M4KMtKSBcXkkKfYcuqRu1NWNHuvBgZHYAlY59zaprU6ZTaf54SbwlklUU+N+dLDb4z7hPIqH+MtrfTcWpGZlV3aWqVAu208M71GLRrhbyfNhanIG2g6PoPDoJgntiGPln2SzEY1Lk7TLUWl6y1//5fja8FAF9KGoI+quho6f2MAx1aiPjKgYVl2Ff4Rbr/3RH27B6SiP2UQPaii/99ZrhVJRQ1sXOou1thkCKpYxlX3EJTXOzSJBR09jC2dBqEP5RKmQAuUoAUeh+NpBeOdTey438KaMlXYJJGB/p+bSeq/bcsckLF/ZKB7uD+I1rRL1CSVJfsRmjE1EtYMSr+sCzNec6Eb5RLb8YVBddmC+MyesOOGDCzYe0pXD8UGbmv2EjDtPu83kd7X7BnKOFpbyJMcLXI+bPrlJ2e4Pkv39MRG1B3gSkuKxPvD2BzCm3t4c/mmmGFQnV1XHeTMroHfX2Qvg6Kz4WzhVe3K0Br2x4MWK9gWZjPqtQWpVyBEqkd+0tXzQEl+wQzNK5vJkHIXyVx0RKnKlPrJfapqQ5hOQh0wZnxxKC6zosn2tJ5ZybDq2mCXMyYZuiwVKKNErgooONCFNjfbJ3P/LtMGsiXHxKNpdrh7BzvwX8jPlauPUGvQOn6FPTgzrO1xzYPloOXxhsjYB2uVAAHIGeoMjPIVDgdGlgY0vV1kNyh6W8whQ2rVw1qtadiQpjiW3zV1C1ebfBtC9YJOGeD5pdn/0vH17NuSuFLSlx+AifuK8xFeE0lLTW12fjqhMManDIZ9yqzI/muQl4zJ8dD+F/p6cqe+Atm6yvW71ekZ1+O9K41xFDD4/uVTICwl0TlXvBvydH8SQ3gEyoj9+PgRIHtFujT3dUk6IDDVCLDVzUs5OshdwLAMG+WP4rmGfWUHciBOvuyYrTNHc5FuNW7xfa4m+sf/lfXONLmINWcA8StZakPwpfuLV6M7+o+AHPVjbCaHxCznZIjokqMs1uwE/8SR75k3WDZHOVvbP7aDXW3jI6dIs8k6M1GITrP3A8mxpEEfWbktUNW+S8NV2jWALj8g2e0C+xQXgAn0V760nlKfeAcXdMPy1vTmmER7e8bVmhGZj7P3AHJbmByRfyt5g1wXt2zEU1AUj7kAFp8ayF/CwfBZrtWTPbyD7vsOH6rrncfF5/x4Hx2BiHKFYIaTwxZD5aRVErnd17wBVQ5F0hE8fdDHlURB14AgoYXGG2trrg7mPqeShoMA7iUeV66pJ+IofuyZsf2zff48YmmxcupzZO1VG61ErCgbF0OMLLQMpsL4PKqKL/XBnriJzav29eEdicx1nQTJUkP/Y8k5inELZpeVShWVBUgkSaGBs3tE0sBZ0ZA7FgNR131cHSqtGLGgaLw1j08kYb4MfcF238H7ltf0qQnKAUY1qPpd/C/33GyLFAf5yFF0ZYpRqBTnffa9eg1LZtHjnYZo65B9BqaCQmT7r2IDoFwfH9inD6Yz4BXU1UzcXhO6mAZNGuxKG4+iDB46dNSEOGhF4JaIpqzFYyWFrDWebXTi+ntmkvfJeRDSUqyqe9D9ZJE2G/rWL7oJ3xT7VUSVHBNNXbvnSvZ1RYI8SA9qGFxWMn23cyFv7VfnGitt9xSYxnncU1kI9oFhCgcsp7Vuiy+qQdLqMnz8GGnSa8LxRfiRUfXGG5kWrw52hANONhDJv8qV3DZwU9vzJ59kokf1b7R22cojZsDRKicpjOdh7OmYcHd8FlV+pT493yDDn8+3S71y7nHihUr71IyebB6qhFBhbGG7565NkY5nlObY0lOB3kfYK2DGqqFjENfd3tVSPSvRcLS0DTfir8w1sNSFxAShbKeViefXrGMhUUxe9lPB1LrmvQLeAd+3AyjoC6iL6K6jNyTblmnGqW/Tcv7JZ+91UdOPsTBAAABs0Ge62SUZExfHnSDzsx96Y0Cew7zYPiohHmVI5woFiECUktKFKPqxZ6XfgNClwCWA3On9V9Dunq20d9Ei4RnbXBk/yxHiis2Lvv9kp15e0COJ9QVxPZo3uWh06pgnduHYRqn68SBDTgYw36489+K5FULSrN2ELGsrfchaDEFFTWVUTvkz6k9XwH8GYNlTLOgGzl9roev9Ejh4SjC1MKMWlPG7Gw1PuxMHflU3bU0v2EBvDeiRwhQFBXcYSxjQZlD0iJ1vwLBDUCK9MdANSAUtCxkabvKQP7orQr5am+bokiWaPW+O2GbSQGqIS2br9mYmQIawWAcPfS33cwXh1gM0/Kjn6zXa6gYgBJXZ9RWSJQasghzUtAYtCOhgsJLLl3NO3AFMamMjtsglpcxg3fd7tJqdI1QgzxLXKRUB1msFG8zUCz2xJUiwbohC5QOvv2cB2PA38IKk1azWULygUq0bZ2/NIdwXQlf2xSTHQPtJtf3Z9FiJOWm45QLjOossq3hlEfxkDSXs24ujB64GUOyMB/zOGZQW3+kfOXQkS6ooRC0CNemFzJJb/M8F+UyooEDEIzHswAAAQcBnwppE/8GnaspH7DKWfSkQbXqHKAwtJjpwEClKUEemiNcE2P9dT6ekBeesUD4xPsnezl+FC215rZCNub4VeGkivpBxbcaL/BKSBsworjdf/kGhJ2Xm7M/HSQRhVfdxsI4hSKTz3zo4Ekoich/25y4Etc+BJxs9XfxKudJ56St1gjDzmqhC2OT21SlqpdbFG4byEbG+SA7XgrALOgVgl3X1MM/PT/au4iGLkfKJind798/lDkgzoGNEjjjeBqDEIfAXzB9eOWHSbOj1aGRp/NVXH5HXtKo82s2u3PYYWFcpi9UZYBd5+DmbdcISh0b658SpL3XbmyTb1WDVvI4smQSlYF14mtKTwAAAMoBnwxuT/8GaUJ20jUQGErOyF33ObFHI1Mf2cTVuQrfMjZZrLH1CHztc1F2nLS5vBw5GL2DrAvEhQuw8ULKjOnn7+FG0kHI+RbeE7xSayghYJaYn/TomamxULqLgpLUgM+CrtxaDaKlMHVoKVzpsHEJXP8Wfdhn+D/BNdiQbQ4AQ+AooWotxxDHt2lMAUd04Jl9SxDLq/TpIm+uXoTCrgLwysTKrPkRIJX/3872mbpXLl+1LmHdRBAiNaWuHr/4T1z2vUKdobXWLyt1AAAGXUGbDzUILakymAp4nwEUvSLphe18uUqoC3HhcpgTllQ6Lgu0lOcQ/ymcf0N1rDJQc0D+epwT9uepP0QfMM6Qyhi1EuOKCezMryybe8fmoBGjzbetPzbrM+dztQvrwwlXOEWskJUqRb/qxcHn33T+w9zVXay/ijnAdnQfGt1H/zG7NW5xlEeDNidSCa2ShaInacCwwBlkDBXPBR8Uzx3mqOmfR6UWKEriQtHzy7lTsDYC8t9wlQxNoPthbFgo8ZqEjMOcR5DXxzvRe0M9Qn81E+qfNvAikR/9BE0ujL6QJezCrv2o1TwWC0T3rjx2D6fMZuTKc4DBHaxPCbtTXZ6ykRdaOSbpCljYQsyNmYSpWiUjAuhOty7HtBwcDkV0PR7N3ySGt6VV7+kqMIX+PclWebR9ej3Hze8S4XP6EUZNvqpJxz20KpdcKL6icWte6JmH+KFVXSAFhcn/VWb3L1Dz0RHSgRsvdNh0MPriYjKGugdLiLxJVhEKZnktGtB1eGLyrhSfcSR1RMWA3VINkfiaBgfy2zU5VzuquTniYHjxo4Y3EY4GB7kFHnnP9s9XdWB+XL2kDXB0ahtwEexUIfrtRL+MCMBfu95u6sohw/a12KBqxpmBrbkaXbyQpTp/yJy1HYr0EvUdvKo/XgnWVNQt/696aESHPtXRDDVg5FVx5mTv7B+QmIiOIO8rJOU4dKZyWOTzUkGsBhrtjOgWRQLUPQ4IfiKO45bHTfv/105ygFmNLbF7Zr4hknXgrPFP5pffKPdpoEe0R5hFSl3u4TVU1aIZ/6kLfjKg/yoBySWjoVV+G9glS0V86uPMrAnvaVg0QSE0xvEwTGG/fXUMC5i8sqkx+SC7BUUvmvhlwzTy5bgjtfg8Www6YNZjgbr4S36bKrZVHHQW8KF1qeiIHUUwPR0cX/b3623jQGzBDVkXXw6fe0foReGpfFjlJWIOTLv3UWODX+s2rsUMzK7wqT76MXsQOjJuzm2mx8UWDE9kvLGzNnyzu9Rm3eNGJ+Fh42bH4WUH8d9Xb0fTHC/doV3hkp0KT0HnawbvJELMIpXRpsEX60WKPCZ/M1dYIqrXA9MtFHijUoi2r3iPvfcXg9IcRTneN7y9dk4mFwa6ji/7Rp4QwXbo7xvngyuJgOCZYKtUZ79lG9WyPRnMZvfc1hEg4mSurv2H/krMmcD6c7s4MWPofA+k4lrUp8fQutlv+AW7vm05GPQAKRETWCj2z41S0pyW7vvDf30d1V9rgSFpIWCZCYix2K42kTyhwg+l6112HSh9GEmftii2EbQ8S4M0lIqvrUjywNVWfosnPOTU8AoFscJwGw5wZ+eUyFQUy82gnXwI4kXdxxzlwYUO6bCwBa1Ehs9QSDNd8sfF86yI/XbrKq7wHt5dJka4tRMXBcw0KlNsVvZ1c3bO65ndC3i2mZ7WsrkBtcWueUeocBf+ALa6m+9kyjz4Lm+qvXOa9dRAYblhvGJWhm4pYIFVazn8WARTNQsibJ75GhfJUXePVnbKGVWziMbDRHE22qj+yryWrVAcLXgsvkgisTpzjkOPIU2oZqT/KbRidgwakIC9AjU90AESPc7VBIFchSmaY1iB9DWpnYiJZrqF4Tm41aFlOHoNkq7QGWsayGLf1MfrM378wC1mlZT7BQ9fh7xj/1qehCZ9i0YOHNbzRB5CaHrCmUwjkB7sY2eeBl7KaCOE4NC7b7l6JmiGxvDwbYacprYNE36r9IVtAkQfCYCIvpaL52uyT/54VL0gUM32sY9D0X6lyBj6hlG7Skpgoh7/6J7H9HgwVCB/HBPKmddTd2pYVGdLd5u9XxzpK9IUdR5y5yf1sCCt78XQoGqMt3Z/rUOi53dD8IBtATj4v0J8QYgoFfTJG3Hcx2UGkGaGgIfJD2dQ5XTv8A2nDXL7fXAppMayKgKuLvzQc72le2qQGKAXv0gLjcgsEseYCV0I97YannINZNioA7ZwmoInoD9escx6l2k4AUuVuhkG69gbS7iJWueYzxPn9AH2r6YIHDLkadyA+cPoqRSLcYwLSrBtoOSbln7yXcbzinfNsAdqToWfHJzMdBIN40b9omy/JUp2OXaOTIMswyywUlDiDgPBlhWcqSVQAL4gNT9VmdROxv2rkztwsGlSAXeqw/RGKLaxLlGYPZePVX/Okkv0xQcNgQAAAOMBny5uT/8TnGPMT1SNuSlZWyqMYYMra2oqED5DMg6IEqGCSV3nJwOpxtdZ5GtbZ124IsaPqhco2riDpy51thx9f6LbPOM4MNgA+PZyPjNmO8ASjn1xGah4LS08y9kEiRBek6mTWbK16Hp6awLzcVvRyC39irq1Ub1Dz1RTsICv8K1IJezLcTFq67JMlLu0Rern5afP32TWkICWCP/YwZ+t/CSKWGtu9NVJ9gXolh8soYdrxOGMZST3AnKfyuUoJMEjbnC6UGXBkWb2Oiw63Y2t2fJDpkCmmvv7UPk4gWacWVsZ7QAACXZBmzM8IUtkymARvw/pYDIl8vtx/lFIf+Jezco4iaVqw3kNHDUuYebPynr6RgKDm9F7EQe3mJ2koAieVPW1fF7/awO4zKoVY2A6AURKy8OW6w2rYNf/teercb1eTH6XB0g+QZZJ86UVfSFsL4jI02B1vA51gTGRxLO5AyIhuGGIe1mm463YGTtC3hvWCUFMEw7xwZxFYQd3gfivawSSgx0LViaPjCGPgWW68GrpcrvEUu0WfyjNUXw1vJm19IlMT/sjQ6WA8W3G4SKKkzR2vl70KBRv5MtvfRAYyhWCmRQQeg0qZ0sFRgS54a4xUN0Trl9Efyn+rcuEWHxEou/vUTFdcmXrwDAawISVFARZm1cvnWJfCOI5yZGKiL045HtPPxnkd/91wpcRApNDmD1hD/Byb00hmnbGcga3mEbRspRfRlKIvoXpaHYtWFa6VySh/D6+LaXjwcUyNIveNfZJ++dlB32AUxLhBb89Upe8Z2BTnuP1Loosxro1XyuwB9MaExV3UGDlzaCL5/NjqJ9v2z2TbCqMN+/jE0dexjvC52mxePzfaQa9hStmFOYxBlAbacRNKHgEcwREA+C/llB0v0SmoxSMxkZ2JC2b8vykZzV2yM0r3VHlgUGj1lh3uLy/Mv561st6ZY9sT3xz9AIWVwUU18uabDaW/vl1R4MurExsvUZtDtE9RFxOt4RLnNurQP0iuE/BYJ0uLbmeUXqmxQm7EW1LKh86Hty1dBuI5XKjfo/J+2Eujkd2vtXbBw/0isR1p4gOmJc8YbjjB2mYScA6EQvv9PRfHtvq6Fl1FxHMHDbc6/e7+PvFWYeaYH8uxcyl3NbeP3m+GPEwW/Rs7RGliM7IpE7nrDZxBoYmT3ARd8PvFMDrQ79EDdSjuSs7SKY19Y1lEHpHrr9FHuZvDAp6AqIH6QN+nqrahRsu4W/Uws6mKwzYbBGiPENaJycXT4I890eTBb84XHM+QtwGOIjcnN/KtcxkNv59bIZ60py/dgyXXQHVc53Kf89iOeEs41o5YbHm4AVgJgLuwKfcNdo4ct0zwbOhdhr5t+/wvA8pSskVRvIEY4TgeWeWYWvs7D9ah8ajT3EK+KiktoGWKBhRoyE9JLL++hrcFaFXV9PggNbHED+N7YntKYRVfktWzSdwkoYyUV7U5ehdHCG+dK40k/GrZmeOxDh/NrHRtC6aag0uhgq9JFQrh6R50aSkd6d166UnioP4JBuUEpooEexnts9l+TaDsCoTYxdokYPcx6Erih+2KKwj6zJ24ehBGqMBJczvGVL0WA6QD5v8MK927mv37TkVYAL1+QCqRr0a6G0hfAbPFYu6eeLAr7WCRrAS04SvcLeZrVidHhKmGY2RO/YWYDvW8h6+YxQ2H9IF8/wQ80KIkoMMpz4rpfRDd60g0rwv2OvAHR/TkmsSoC98aB6xxPviAE79EPAyyiY3rJcKCz7wCSkXGahmkbO6lHGbWCPZdGhZP3XWj0Zzl0Vl7WivhpwmJNMKvlxJzDRaF5/BEqg6lC1VStphlnkfdGBU1fbHmvBNPkBfaowVZjr7jj2+CTFTaN1vjpG/F8qVZkAqUnUV02FkpziKPa+KPUx2IGBPjdjskZICs+wEJp2x4Gq+nyi4Ozay0MNTs1W2MHo9A1l6kIVU03AddH1qxHoVppYafBoCRa9IogwTDht4TYr32cQKJTBnfm/DhsyvuL2/pjYqZh2jwb7Qx/4jKDdHr8Vvfe7ImVZiCK0uG1HKJCaKGEyYlB2HEEqBEp9vp0pOaMy4qmib3TXt0x73xyvmlfAnLjUsJn0XNH+6aw6IMNuS73dJOagunyPVccJrD8C9rROslki75fu/oK0NH78+b8ldE23t2RpNf+Jtn9hLFgQqV6D6nkY7bCb36jcMD6PjMZzd6n/JllIS2hBV210RK6No2eM32/SR03DUsqpvrJv52V//c2cVvf1OutLoqSFcoDrZDDQT9wyhn9EmSv3yn/RGdXHIWnBuY3yCqIlpjXmqLJg+pZynvAvHSf/8RhNDCNTXxaSK9f4/r0fIm6FAajoyyYEpRhqCQSSabuSBYAyYGwFTtlDUMkKwxVn+89XfUtsN/oJvTLaMbosadpOqitgz5xb3pSQSLFpanjjYOQ8y9Lv1Zy6Ac8K9//3AUjHuFXlH2h0+xEJQoU+l8oFgx3SiQJMQbwzdAhDyCtv5ec0Nj3UXa78+Hu3CTJUNV47i3rzGUT7w9DjM+xCzU5+iUICEjEcDf6MZfmUDCE63zCoSOaQ8yuM0Amrifghyj2N2plZ8LbVoNV7cq7IwxHB1j/SRIjyWt8K1B3KucB6enaCQEy1BrrxDUV+jj94kfbiNz+EG51VFhNHvFRHrklYpqrN0Bt7hNE2bB6m4aR4vUf7GCpr3/jEjw2GemFOzxh6gmg+z2b5m2P3isc4vIKnIOOF+snZg8lqTJxQGYQaXR8h3rfrsBYTATAzHNwybfm7tpuZjcRvqwmUQX3PV8StKCgy827kU+jBCCUPhRtcIKSqvXyZ7uSXgxpB0ONhenpwaSIeebo1DgVL+pftYSrq9CcfHAOpZrww2AkwDdUNTkHfSR9QvvSK3ieq/ohMuz4qSpQnUJk3UvVZt90MOGGllmtO/USJ/RGYxe3NlBYCNn+wBgLGbWPmB6cfAAuvhLIr/d0INl0I42K077sKI5p1RX+/1J7z2R+G7zubX2GfsMRa+8I62TU3KyMXIJEyVrcH8d/9M0D5GTgoIAHlFGlnU6nU9kxyX2vaZUPVc2YJ3rQ4MwjwkP9IbaIDCBLgMR2y3nHMubGWCJtkWYueFKhGpESyDCjHNEOOVj8ZjA7fisSrZCI5xAYolWbX44+4OdJIKJeK6Wb1XwQAckPqLfoqciGnjJf4E40/jpmG46LMvlQZEinyUGTKZ2edI7V+8im6rxjnnvMTJuyvDNvTBZ0oSqpDDmdI3mT1b/zVMIDnVKV9SskW4iuBDvcHb8h3u/jD2agc367y6yWNF+yIZ8ItnD9XmYHvpTQTFFdMyZXUUCB/6YpPgnutXGGGCDX3xFMAW61kEXD/Ut/aFk+dX8289YvsrK7I9b24xmbrB3u4FL26TwShqb3J8ietT8jK13rRCdoJa4k2on7p17xGcJPWdlUmI7dOYiOtHFdfe7HyYoo070uclzr9oNL7dvEoyDwNzDfr1vA8N8uX2w2CbRAd6GjHjN9NvUWcpFWmjvXOVXJdk2kZgAAABsUGfUWSUZPE/HPawwrAXrP1IeuaLAS4nJbGJ38gsjVBuDleJ+h7uevuLTgsBYRpt8lu5AFg3sXSJumY0zYegkbuzqmM4CEZnWRdZpliS4orJ4dYvd892dF6Dms2tnUqTsfhJ47BJLrxbx0xIrMQdN+TiTQBzy7eE1w2VeeFh2EXsLZ3/wVKTP3yrCBxMCiH5GtYBTzO5ViTXkR+wYqxoDRWCpJC5pSm1JKV0HyjHjv9ivZx/T/qeHj+k7Irl7+aMSnyTWjkWHRzQf6oXjEYJRYrK1ZBkOMR+E2HyNtRHrjH3rif/1S/ykEtc9LaWQyoBTrLHUetoxWonnKMWy+6FYRGY9J9wshjEsDqgXxc6bs9xuUAeYtgMX58izQbEczXphvCYBjJpWnqrEDIkb2oVf7w5SIM4cRGAzdME4oMxL+jAqe366FcIk+g7t8xOAq44HahbuunUmABXVyJAKvUWFpJZfy/S0DRIF6pdnB4xGEJy1OzSGuHeM9bBgiSKvt8/ISrNvASMFzEuZK+YOIeNxBYjaMOEcMalxYPIjs2BvsQm6ARBnTha9b/5JZoCbLlq1H4AAAEsAZ9waRE/B4J2jVMkJ+vPErsGmPdMba1VUFuf6+y1S33OMzl0SSY69ZXgDezfxJQeP/kn2GPL71DjvPS6Aoj1jK+5wuF0ikuLKMr1Qj/ir05coaEypWV+HfAaU0bqdfWEV3x/AAldG3HfQD1ebbsAeDZAMp/RJEPXdgrP6sdVLmqfqd1YZ2ogGffC7fs6/zUVgzAt6H/odvPzkaE7giSUCEvbdLxdKmbAsQ/uBPpVw8zESr+3ZKhyKl5VoyU4oL7cvch61j5CypGvxCQEStrB3qQolHH9YanWupB7MkXqEB1atwbKTt+TGfCAUCGUiQpQg3Br1llt2exOQOFQNtWIt2dS7WCZNQuHIKUDzwgUEwaGI33W+g2Cx+ClMqQwsk39i4WX9asf9KifYlaBAAAA3gGfcm5P/waqqQ9RuUOwx0aMwCr6F3tvqEnkLFH4CnaiYRw5hiZk0GbTA/lF60ZlQCebp8htTGjErGtm3WmgWkvfFTVCG+i7YV7agv26x8ZI83VKCpygO2eO228rNHOyHPUv0cexU5MQNiYG1sI/qbaWGCsS2P9OCKBg1l48KYq/ZK/2opNqASmeXbkumEKdI9Jo4weWXgMPuViZYGqlJNmY3hBJzpfR2M1nJex0k3/JMbqjzMDaxMeLyCemSbNjyz20oboA4mwwutigrv8F9VR9jhL/2OtDo+Dxh+UZQAAACbtBm3c1CC1RMpgEbzp3uSrPP/nJPCcRDlccbLn8QAeaopnItnDD0RbDyWqrklgwMTAkPpaoZjZMiKv+AbqYNc4a87plMI+1sgZ5/e6DiTV9QME0MbDhpAI5BPduwV1JwFbLkWD+cJirYfnHf7XxPD3k15oMfJVV7ywM0wPn6C97q3NqQQY+P+FNW1w+wumhwyfHEMiB6jt49dPCM9mcujPbrgzhE7PjzII8DdB4BCDRl0jRpjUyum4RsdS/ydNoqH6qtAAKnsj575eT/bGyXjPFIww8cvjUOCWPcX+7ecG5EUjksUzvxgwOCwfsj5ckxvbBri80g38ByH/sMhgjXkV6F5w4kJETSzqbvKV5TEJpg1IEYuAam86nJQj+ofYx78zb3K9wENpj9OfzK5SYF3KDhnaiPCtnDqm2lHwMbYuWXzl+sYo+zDjUKWQ1mRdp71MPDQQbYT+wau4/Gdj1Tv62dd3lXZpk1K1j0ZkPF6r0BCVXJMGjFiQG2HC9mPgteUHUENrcawKRwbHd6556MitTgvdpTJkcR7Rhcz3yZRh4JUsn0u4tvjRrmHW/VflTnZC9KNiYJQMXiKTTK1UlgNGhwaRJIjfrOPal8iPd/t/jsAey+IMKngWFEubKvKv2mCKseNdQzD2hHOZXUxA5bPICr2EoVAkrql9BvZ0rue5YSW0HVsytxWsuLiU+dfFKV48LHfkbb4t2NPVcef4q4OAUOe8hM5qLdZJU/x8JNifjLI8Dkm97LnoXeSVz8l7YRIDCe66Py3PcOOBa4wrAOr/Cn17DPBfsfXCDEV5fuF5FPyBuhkRlMttMYJupQatI0Gl8reCFt/wm7NlMqfGBZPyAo4YLe4GcF6HaTdKR2ARm6NI08zUjBeBNiB4KGX660HhTKzxQF/ZJPMHf3E9/+awRSKRSoUQVkbnrF4/yXBH8U7kqVub8XwFHGJhzD2vpNb74o7UIyppUEM7McC9Zc1YZSHUYfuCAsnko5ot41mb39ZTSEe5amDG6EBWUTcoQnXh2DmQYeHOF3E01FZmJhFiFo9SJg17mJufFFMx2ssJl4qlw95DJo/4+EztQ73ilqr2DAhHYZDqpO5FxyyZf1x9a2qO4mdEK89hEGwzZ3HQoLcRPe91ZDiqDpGfkebf8NnM1/4dd/8oX1fT/kMbSV+pLXRmcyfFJpt6f9bOCBsaYlAIWe2nnJhOL3jCF8xT+WpBEndMKMX/CJKeN/WC9b9cySAjMr9KqCSjPgMRzfYpJ3/Nu042RmeisnDoI+MfQpgV9mbtjskw1f+BJQvY+FZx/NfzoUKubfM9KMaEkowOx+aNkRYXM7Do0QWYyJdvmPwBo/Wqr5o41ffhFn/e3qnR1NI1BRIiGrUn6ok6sU8Ks+HllcnqPnKPYn0hgnRK/bLeRPKlzVrGeCuqrfoB0g9jhBtbPyUyUiplGnzN/UR2mJ9ZUGfn9PTQ6GCW7TT+wWAMPFgVeU2k+W2HP77ILa4vluTjG14IBPADHSVppznolRhXktGO1DEyGrf/jWaTf2eL3rqc+bo/V87R8so7c+9iAQ1JIlTQLvOHdhE+3wNDhOzYmXazcyriXLa/nkMyQfYoetpWYXCv1E2YEtvdIn+E0vm1i7MfUinQCXeFX15TsJerlPtzE1l9NJjqWJenKkKrw5vPSXE7ANl+8DYQfwPTgQ62JvpY5brfurYuR+K7sBeSz/pQ9VqiIlG6QiuUw9jk3fhaG92uEgr9LkLEGb33YXTYPfgElrppb4jll2yt8NieqDzYD6u8CMum3a0HQo99vSlNMKUulsDcc5J8LsmBpNEhc2kG99MjJewGoJTSn1rT2O8e/QQA8fa3ixtNPGuOXzSmvpIAAn7A1n3BFvuL03uzQiBMesrZGvWhdQDkrzJ7R6e/eXC9xceHuKLNR8M+GkF9F2sHnDWM3YO3ZyiTQmz72QnJVZ53Qugvv6h8hnsau235CCUYEvVxd02RZzO9ncIVrk8BBH5kIfrGR9xEW5KykCOY3piJ8y7+SnLEH/1FGRuvWBHGW43ZlXtuVBUyOJlSQFaC7drOAvaCJ9517uhdpwqD2DnxuKBPeX7MtW5bl0F3pQN+TJat2LT3FDp8ZoYKvqjyJy2Da0Ofni9424oD8m9d/wYAve4NSzBxOoQeHgQtN5rqp1EfSCoShoKkMzToVhsBw74XSkztDmnzEFfsCNtifUKcofHAlCv3cv7g6D3vA4qH1J+1Vtv6Tl/vN6FOhcCC38oEXut/4/1684YiotRpPqv6mrzsqVnOlKrJwKL0OGhHmDnJxuyOFcBC/FKL0PxTyI9sviewOhU4sdeWc7/H6YjuZ1gNGSpJkNh8BAOuVkjkJ+GsPRGq0a8zgR1hWSeFr1LX3Z0+5t7UffCz61L0ue4MPZJ6JuBDCehVQzUQqu9H1959PMPEM6zHygiKoPTwgeHYwdOy5IJKKK5PgXqHb4IMc52fX6UL+HoIkB6LUAfgd3NA0aWsvk1w7BuzTaKwdItVQW9AcXkZ6r75Ol+wE8S1Pm9IxVZWtBzZ/tazGxNbWRVuQxjjJWnF56u2in7maJd9rbNs6G9tGGu4ipSbohzNUZOed6yqV3eRmWbFC/XPfCeXXTnpzM/RCftLiATn23vkiufCcL6sHRJ6Dwp7hJnFm4xh5MABE5hYs+Y3HD0TJoJM3t+eAkcPE7nm8EX6BLARGZuri44x4RKepBDEwAqlbOenmXVEutPI4HzIdPZGsCs/nc7WJiVhndzRhSo6cPRKDpe3ko4WZJq2LUFQjsghJv9izCaQMYXKeN+rCKKaFZqZKHR93tcPoEuiX/GvfsfAcDtxk9x6avXdcZdSjU18aktLKkWCSDndtav/WS6rdLw00HmniJ0qo5hV3x4hEKX9MzaD7drdcDq75fQmq/yE6wexnQIvD0OilGZgwY9FA9Zse6SK6kRBpOSIOpnC44BDom1uOu2zIpz9YkzxgsrJsGK8p62/gBGEWsnRzBJt8jcmDeYnTJnJE0wTrhd7XPyP15pe5wmEizS/oRhlMpFd6HXfW36CQ1ak1hp0quKzXGfcB+iGR6zyOgJ5nkWt2aAXDQDvYQ0TiXTTb2t6LV7N7r7tBfg6jnOM/Gu+SUjEWLWUs2ihLCYt1RDTkti5gLJgu8wwrU2gcjyOEmvBhOAZfL+Q7+/zeIPumxYU45BEPDyxSXOgMpMPwA69Cc2eJfTClMylfWN+zQ8vnBnG8g0+dhuRip+6WMlfhuJsWlVqFxZK6QcJUgrASAqx+GhvVdBd19QcmbgIXr3ELtd0PVIZLoj9p/C70X41GAFgDL0mFB+nAAAABtEGflWSUZExPSm/1ev56QTJAfI49jJT6lHD4mxUP3ftYp0gGeghUwnDgJGKghrEjLNXMTsVAecWnzWFozXSu14eHvLoUeNpbVH24L8vmb0QqmpTJiVPEp1svu95U7L0NKJ8oWck+DWx1KbIdY/lqQKjZDfAquIN4yySA3q0g8D39kqsrRKL4I9KA2al6EmxMoy6uT8iRdoGW74KasQkJ/tDrDZanfqg6PS04A/1oJ3p1nqwu5rSUsbOilsIltEAppBLUQApnksp+lkLVw2qcD+EbFcMD02yYX3A09yFV9VrveSKJUwzQ2LTyz26TD86cPeOrrmRvsnpruNgfYVLSABBXyTWIYr8MDs3Bu76vON8ltDs5inz01aCPn4+2idslQT5tEWXYr+hy7qJilBFGCr6Fo827ZGrzUSVsAxHNMnanOIdflsOfToNCMcqTp8H1RNsSuWclY0Q2hzEtmEEgBt0/KGuLKL/wXjGZszIEvX66KNsFma9S0p0EAHYFkI4lY9hjOHnhLevbvFo/5CZtlzy1PCcj3Dq0tIY7AwzjHkxp6q1BW2XWerZM0nzVh7WBVSX6wsEAAAEiAZ+0aRP/Ml5OcAyQ+e0PWlVSSUhzRHJUobrya+1mL5OUQWPGQfABnqctES1jmHKx7yeGImqDUyV0lk05mn/bZJisgBgRsLphQIjhwRVrk1sZwj+L9VX2XFvDB8pmhTmNtTV7oB0C+2U0LFHuS7zimnO5Qxb3rI4BWxazz6JnDk8o53h/GPfRzUnSZSlLuL8FnGS+vNnlvnMf4DJ8Nzoj4bBv9yHsPcPCcsDXY3PEgxCSgypHSR0f5dxkTugJxOuKH8k/piu6qRZbYTjK2Dj1nJsS6cOMzgCVTQrj1eNpP1pTGiwsG4OonvcbN7CTklvZZ+gR3yNjzka/0OemHYx8RMukqork7H7cp17hy3ZvHFCKkdVRXjlMHbR/lp3yilk75ZgAAADcAZ+2bk//AsBKmC0LjTAoy948HPuEC4chsUxlT0eyUT8tg35XN93QF5D4JATDQpzagQ53/FRKWfWZXKYvF3DsVzDtyeokbyeNo6+Tt34im7TIkYvMa6NnlopesvpJ7Fl0BRwCQ8ttcZKfIHQZ13u+HxG0AvboP1qC8EQO8iAaRTNIGMoDo5u+KB/7WneFg8OKqVH/GL3/UJDPLHayO7p1VkW5YxznJxsEaMYY9cJpKz3njJt+1BILlNJZBpDuk5C0O184c3OST+coAjKi/ENyTvZ/Tscly/GXT9aDYQAABaVBm7k1CC2pMpgKeL8SiRJLxHrpciU8s0NEHaZuedOwcBR1IBS4WlfrPA7F3DkWUNG8x0fyH1139iO9UjR3zQ2yiICD917Dw+YAZnE8va+7nJbetAUOgC87n6sFDhDuMPD/iP1QFxiH/+gH25yLnFeZGA2tOsvaSHCCE5g76BZ9+rImRIW87LeFlHjkkf9GcR0dfqDNjEeRTFWa7s3RHo/Rhglnf9FvLxwyFadEU0+FgrpYRqeiVKwkMq76z9Sxljg+euJiM5/qwc12SG0Ay8GHN7y3joq3TQk1Bg0F7bacUpgaKAHHPDKY5qMqDKf3yGY/oj8RczJz6GZYvWTgDgvXEXZg7C5O8lweTFe9TMdW819QRGiPflJpGW6LmHM4kCuLxqmpTvMdUQX93NpXs1m9cIqqDjiVVdqQbZ/UrmmL9rXZNbJrsWZiJVm55h5sLTVCItDijZ+3ogzdrFqUsotByVggZ424M9LuajvGa2sd9E4WqnPUjr+1ncLZrP9G/PAptyOocX7XBuOsfW0zpbNeyTN1JPiswdqsFGRA7DMaNgKSN1piLj1ykUEWRbdrlAvcOAhypxcsClhxbCertCPsd+liJ4/FGxIy7/1dkY2EhuuMqNrIv104DrrODLrVspT+aYVISqFuzGEUaemjS8D1mtxgq2tQUCX+x41CtIGmLxp3KB5WbiyifFW6JIh2fzD+6AZdfxVSQ6GTgqsdKe0m2LZXWdN+Yp7JCm4ATg5tR0EdBdtIrGUAkHGjzR6LlddT+VZ7g5AohAk9ChzyTzLhZkcP6+RLrxXPV9kzCjYx1/ZwPTX8AN4Xa7+WYNwGRImlMD93ZOwwulze7sBQ+7PnheRIGZ77ZhxG0uoJkURum0cKJJhDvdY5QuzrnETsNSFtLF61DMta2JrWBG/LOaVu3pjxEnTYBbM/DyGcZJMZNgTaK7lFxnxuiSBVLQNf4nf3aR220WJg9BTVVVOYQBj727CQpyybDsF2lsNxN0ZLN7QSAYa82QVDepHYY9nNOAzPtxhpaIh5g3xtYtnyZ+5wxOugfv37794kFY/LOjjZlnl3K7eSsoT8pUB5aKo3U5dnYd59pghLusKerVVBsVSmQT1e/BBB4079kIhoTDNQBv8LqG2Pp8MKGDdNbQbexC5MINdjs2vAhXVPWy2wvbK4OiwdbkaIEvALjqkOqtb8TKqt6Nj1K1uEq5NjZ8z/9foV807ORS/1RPFBQjTEqu+ZscCZbrE1EcQ89Bp7Mr4NcssO3MeVKkKPKeJX9PvUuTluavxrs19/GLmTWZCco3zevel6om2VAs13MUTQ9M5l/SiXJS4jOg0HGnkHPWESmATmOAZsX+Px77uU7mEASWvKMSMJa7ILJWjEw2vqr9wLqloF5ZNY/u0qf1wdqWlrsN21q++f8qGGFWZaoJA3C1kQo+R8GgTl7VdvRolCqyyFqRSVU708Kyd1qbo5wiFa4/ugJ/uzggBow6hhIlvsp5lDDLSD54mKuNqxWHzk9MsxnK8S27S1X6ecbkEeuLaDrKVBAkSDNNQPBx3rImHhtu481I8olalCSUzXEil/BQZ/HE8WvoQBmWtXtuyNy+Kf0abxnTTEmBTy3SoNgeHu2M19qDk6bVA1x4Zkoqu+faeZr1oCHsiXqrYjWbP9bPN8D1Dk7UWAls1wpZkAMmrCev1WGKUzmxEFED0SWA55o5q/BNYB2G1sPOFz4k51799rWYtxOh1ppvAsW+em0aVnqt8IkrsQFuu1ddliDFBhfEHLgSfU5e1SBUUI2dNmHjJf17A9j6gbtfcMtErd/r+5dFkgeRqEwkCI1wpvo/kqfMqIeEHWAI+OX+jkvqEzsNMaT9UCZFEVp1RN7elltLy6FAhM+gCfl1sNyEu3AjNfm/MS1Qs4hj7bSog2yyb5JZcsIwZ1KnXSMQAAAMkBn9huT/8gOU10nOnqAMrNcdtDQuVLwaCPdkmZvU0LyYXHuQ869LfM5+HxX9C7fEmVLdkfLnjnqwVFNM5LPlVTone6iU9Xy0rt5rnjVAcpvpBpSzj2wOhaWHgBDCj3vyfWz+sUaqJPustD+T6g///T6VUfD6jm/kje3rqzUV/PdsCShktwFrHPoIZ7NNW/bWQ4qO7hr4IJ+YWiexFFkJBGJkInMxzI1LRFhl4/rMBK9XJutjcUQnBD9kPC3cTy54dPyip2noiNOxQAAAk+QZvdPCFLZMpgEI8BGGBZRrAWdLPcygczFSAHLG1Mu7CNmgJEZdPUZ+Xxsxfe8ULmph2lF8+gVytW/tAenYNOhSS0Igho0NU7k8bqSMIU0VG+BummSnMTBLclJ1q6DlxIOtJTckCqttdeRlo7pu2bqf5k6EaPvtyANJ2kjekVExvLcpN/O5dQkZTRrwQS7vofa3e8e1BGlh7keLsyCcjTfdUOvNLUSd9y0PCY0h40ZDfuq6qRlGP2LUy6aylNIvg/1W1FxTtrbTfCvmpopYn4BrsOudfLlUWm9FZ/k3aN31qr/Zv6tEKpUpGndsJTYroGA2pfO9LUm4nFQIMuYE3RbhQwuTwicH9DNgDipcF0p9Az+AXGb0D2FWbdad9i+7ga3MgKl0QR2g83+O2v0APjAcX2cxBr/16ux3Dr+5gP8n7KG8v4IaGptPWammHnBWjCmbF0dg0c0p1LGE8rmLNsCC6wvAEMM6mGQW/9g4isGSapLrrIxfWg05R71KTWwIG19co6MltElPRatA0OiDr8LVgfhpS1YlDq0H2nRz5n8CC3LC7LOsUzIdh9ngJxq68BuzG4hPU9+RfOC1SAns5UERHAaSr/YXXr8cRGYllZleYFqDQ9YGgF65dl2MzH4TFVPrkaDXhTZvzAlGXtwNXT36DBMR+ZQ4cdzDFCyBB9Hy6tIaED/ssHSKOQv4njBoF5sjcJw963Si85LTJ/Kc4bx0U25tEYwdoxFZEjUgvBpjLE0xuTDXlCfSObhsddPQja0qcfw5/bdUxyuNXtM0iIkeRwVxqis4F/Z/cpUNuiMUkKpTS6jlpyDeohl+eJ6C3/D6YSB1JmIEJIgYqSpLYK+41Ms3XdLdtukj2l7rhnwuZHioJYG8j1frny0FOn0nkFmNk8QFCcR79SsQDUbJ8kEvDa8f7JZCmqJ35oufjpbXv5N8y1NHdA2OFd4gyzekSNHEqwpiZXhJ3az+lHJVa8LPJE/WhOr4zRZwQlQud7Ld6lGNHo2GQJU8Uso/2wkUdn2NUnC6XmsV0foaqZGnG8W3xQLePVm83+PXap6zF3/LrquwHvylAzatoL9BsZi2OyI9FBbH+u7XQOXDogbqS7QEurPFngGJyYALm3JNg5SlMU/rte9v2Lg4t4UEoTqK8xsfMi9GRh7wiHnABUbPo+B7UCKDIPDhwX7IIM1FaLy/1FCsbFGDnwUzDD+dBqtzE4i1C2h0sWUDP/Npvi4K1aaDb4pudInB0KFQB2CfxoBL+nN7G7Kpx0cskCy2y4boUTikCmdFDfcWn03i++oOkXBWjLJZ9wz7iPLdfkvN+iy1eSyShFfaBFOweJrdJz20PBfyT3lZrm5GyjzIZmQNbs/uRn7f8dNoXIMuq3E9FywNmeM2no1pAoKGZ5FC4q1VAYEKRo2G26F/GStksRPkHAlO0qLvs+jAjw6SpPrVr+MkAKGgODksBVand04Bc5+UfTvy2TENAhlGvNZMIowa4bRgGzU0Jln3gTLmJcdbg/8OfFvG9fmTLc3FrFBiFs/yziXFfkTpgjt415C5ZWt2pLI+KvXuYSVFifpQGg1UuQtzgY/47FrapgEJwHajCshKqlzJEu1ypONEioPWWDQrOhmEch3O0mQ/esNCt3r08x231HZAm7TdVPsEZUn0Uamn+hezokp9Yf7m1drRG7zdcnbYTwQxA5SbpJw+GcgmDWlyKGg6vykNiRMwqHixaZLS8dr/UGYojbsX33EzY0MIF1E4ngT2RKJwsknJccYr6Xph73nYGfSaoyTBtgM5p1pRW5gyS0cN5Ir9lAuL9YEgV3XIcxKrWn3wpYtmF3VWSfkRkRp5SYau+AHpu2zwXy1mLad06k6LRbsju4AZ38CRHJJwoptAUjSW60tl5Z4EDCYyflsIR0kb1bAOsIFbYCSmy4IObfk+lPAejgntMwP8FWIpnQS18QBHVvRj5MO9s2Egqx+y7+YxdFCiz1JDGYTve1Da9HbcRvDgbgRwzp64ooZpo4l8/8X2x1cdKWHmCwYobRUnC4WdnAVCpV8MbUoXKqdBJtiU0CnC3OOLUHEXDtBdiafJ210932B6r/rtHNL+1wCi6vZ3UovDAHWAEIHip62QgFYwYO4uXm2rGNAFenWZjDYWjmdXnjhWF2vSJsaeCJihbGLxxjMsV3aA8h2hlV2b7fKCHQagGp/2YyPPLNI6EQDR6Msj/3qUoRLIZTyfsRUqhA5T9PZBIZSpIADJzNvaWGr9oKtmzD/8tSoniNCA91RX7ft4gQdprQThTT9JxOtmzTJJvb3I+USMxzvyZWXSxmOYyZSsPO/nZnwTzPTvq5zBPTUU/p8O6pcUDGKeYTEsQ8nm9RyAP6ZM2x+USfdjcOwmgZP3ZWJCy9G9fqfXnzEZZH+mdThSbpbc29v5uQ7PGqWAjNj7vc7bAjlkWI+wAweVawUaDoUS4X0mRDQDtiZ/8u6Aq8S/pIVteDUv/uxpFujXpmZezqkqoXo6+6bS7wR92iO4DYjg7BG81pvcMiflC1WrnBDwslj88Q9BY4nGAIcej2846yd/rYRQ8zJX6kO0MWzzPHbN491fMPyqT8eYVRs2beBSYwB9Mp3J81zbtqKQaoJd90IkEPwKUC5vkni8e/E/6cpn28PsHmGAbYlfgodW0Xe0wSm7fEdzqR+hIczWW1Tt2vZ4x7MLnswjBKpw0duRcPLBHtn4X/94pCeFHlxcvYDArQxy9J1rE5YC/VDf6HGJi4qo3HX2BFhoMqtovLpQ5enCdBmFXZxUic8Mo2tAIAEg5gZeQ6bRMyIiQjk33A0hk3XPQoe1kmbm/3BlrOdOlT4tHVQcuoWigQ1ADLNxCdSskF2+CVYSUYsa7Mou3cbaYrzI1+4zU5iRxEB3XMUKlPzp5LHR7o47hRMZOEe/v/SbvNomP5WcpWktcXVDITQ6s0N9dZ9AmTFq3RyWdnaHClc4G/GQ5C9EA/eOiZDnBve67tWl5J+fHFU/vxtq1PnYfAE/wwwAi2oLJ99feqmsEi9pXNzO768PB1iuTL/8EcDC8FzhpZA7aX1U6ZxWm38jIB0m0ukOuR1cJLIaMTiZ2Sit/TMBSc1CF2kEm6p8n6d1B0dhOqkb959N/Fr3WNMXVX3VgSWoR4JT8qasshIWLXxW9uUc0AAAIFQZ/7ZJRk8X8bfa05ZbBDuY/c7U7nQWP/TzOEt1wRPXY3zeqGsyOYpDWI7m0ZC6Kt0iQ+VqwtYUsOnNHqdUiycm/9g8qIoWRKHIctoe6Jo+hobKeFbGd0oVAskZVgBZMV3OG9yGwomtunK1xwAt5zp8rIAmvpyG9/b1Hw4MlmRW7pj2dORWwM58bVdjs0dmFEWxJb/Cr5zpBd4d5r0syilMH5oR09hJvzE2+8t7T7Qmcn994WE9KOpi/EJopPQfRLi6DhXeNCQJyH5WzeMpeynze6UlUqnlhlQPXh+eMX5/Q2H0gOqEOCVaahkL7aoIJWPf8BVCD3GFOFJbbclvuZUBCl25SPjukRM/CO4zV65rfsLpRjK/iQq7r3rwem4hYX10OA+TWKNhFTEWfaxDF/rV50E+wtoskx9517AerVxtFcSsgQNxvazkfSv42lOmviEsY817Tr+A9sxThW97egSypkOL9gcGYswOfacSVzN95onMwXrJ0FgCnhsMsRWQ3WMJLnkXQdkbTfg+R6Xr4+IBafE/gW0mCY3X2Ns0JYA5bvWMFYeNN8L9Qa+Dj8anhcWGwG7sXiwMg3tAP0uzmZl3qRIzKuHsGMaXpZM6B3DtDv1EV4fdHxdzefWavqdFMEYAV2QvKlRskkrzfP9D6HtigkTQ0nFBem7NvMGBc7FaD2BE4FoAAAATcBnhppE/8ISnbafY7/R9LlHjJ0NiqtsSvhBZdlT6qqDZdJ3Tjt9+CLu2tHu1LYX3iC5MRDq5HHw6PoZt4ASNpJMRvuG9S14ajilYOEHGNZ8u1/Q6DGm1gQ2Xi/Gu6grPJd7AQYZr3Ao6CUoxsQPDTupEPc7LwclsUhFaOUwPIT5p2u8RTz7T8jx3Qb2/UW7ZQl5DY/6kCgqpDwIMgC3u0se6HeAoS4wr+TFOCu4brtAeNltinyCgL9i6noN1tvmC5vPtT/KjpeayHR3NPdQoJjh6vSlbQDjbF7opsx7tPRGRJSmSTVT3cKy7b0Mm+MoA/N6gdU+u3nk9tCVwbX3n9mznzfZlVnAVhYGdI3C6t4Peb8zZ1pBmr+M2XZMhZeVGGHsJ9TAbIMtMjCRV93U2Ppq+skE0366QAAAOwBnhxuRP8Fwi8VjrAWeyQYkN1VnyQ6VYtKPYWrkT/OFbZbKGdBg31cfnStdSl0kfyAVPNt7M+4LQ1F2ao1PCwXZ7WjDPLcAlptQvTmPmfMM21q8h5iraDKVEwzC7gfmc26Wp1rCC+m4Yj8xs2zYyMYYNa+i6mnCnVDtqq2Wt3aAP/21+D84RbxGHDwgPYiEUEB9mmWAV4n0oyUn95XggKf0nxpYIBh5UTEER88m5dQvoxoyzUEk8IyLml+O7/DvPrYnLrfbafK6bxnDXhYSAeE65NA1rqfEre7KPDf+kI0BSI8BdmK1vP/t4z1CQAACVZBmgE1CC1RMpgEXwEGwVWbxJNUJVpKAAncCitpv+IFJExmbDY5ygxEZihQRFWjbBa/0ObDTJ3DDeTucdrO3jkxRZ9lE7K5SNHKGccteLqJ+P0tgt55JWyEsMZ2iZRNKket7G+rtJmfOCqNaMpnyDMKHYyAT2WDaRUGvR8V485ffPIpl17/Mb1/IfkRI6tJ9TxQQo3U/DYy/ZXx7yHg3UgBmiflrxnxiPC+LqIjpa6gwHCcRPTWTnuBqH4eSD3KT9sxqkWqcfIzTo17rfVVInlyiN72LI4Gf/hmQtIzxEXoJbtME0lpEul8MDjFTFNHyZ49vAE2C66q57NXGsiL3aPAucFXXb8moVlqvKAHE+ul7b+K7LGesXkzuhfYnf9pxS2u+J9DodM4GWC6s8R3bukSlQdSbkPUvSXyYjekPvRm6bYTJ0YhQouy7kA6p1nlAIO7BOZDQGRhmQgJNjdeh8QaOg+vNSLfHc8NGW3ewmiB5afNSDveq8uSgH9Hq59DfV8FSkbw/PLf/qGM74naJG2Ks8FTSOEBJ9AEaJgdWO7W54TvniWCl/SqO2y2G0N8NDqvSFrEanfzD/uI6S9cbjcNPT5t/PONntRNZ4wBUv1c2F6L6REYwttg8GUhJjkw1qYk+VLOIZK5zRkb2nMIgZDkrWaHqLySKSAl4NiAxtNRgCoMHY0QFKm62r26f525BtA+rgN7CLZ0KnSnn50wgBtV3GO/rfCF9vVNyYOwuGZXSLGLrw0jiG13xMlQPTPoSB9xkRBKb2zTmZNYVv+QM7b+CyDVgq5x+t31dKsWwTPFalPeqapUPnPXSmgRDhg7e+0HY3UIeV2q7KY6YG3/eTjj6tHDwpqcaiHgnUTnY9pIlUD7s8UqiNG1zVwuY+MbV2jO8/3ZzxacLRkvW5vP0PBD6d1dKe1LElNaHSVw1kaHs7UsbdwezA975c7KQEoWnKNQcDm2ZIqwdDmIHtPe6TGzTzE/79y1SD9Ts8gWx42scZ4TcKg7oP+CzknpKIMqKHArhRWYDNX6cEYhWSAfJqN1FZsw++VgaOnH93EpTRB5p1bsFa4Hotl6ATa0uQtRVejsrpUagtFlAPMivItFOnjqLWhYMCiYtKmvUekEM7Tp3LPO6t0OPYS3yZJ8IiE5LGSRrZ9QBw6JUFhYYfVVqOC/FDHqAroYDJaeR8bqL3HrSYXn2cq28kMYxxT2uoSXXkNY+ckBZ93BHjqsMTWorR5zPbK0t28ml0p2w30P0n8exW8mkbZ52oMq0bxsZcNc9g4Fjz84SisVI0W9+8eLnE8krVIXXGeHAxVtCMyWo8MfWY4GVcWFArzDuNgJO03cvD06ebTIwZY0WC7PUiUUwR7n1CJPcSzwwKRo9aQRzaZYvgDv4azTkbvroMCrSTPKf7WKGJTSDLkqHjBKKTSFHeSo+obld2ZsVwD2QHJ5+zDFv1MvFLC4T7ph9NdjRl4ZwzkGD+2kDDlVq0fwThvsxEDciwyLRQ2e2i9Qa23NnAhDw6RNJiiFfFyUAgFklX1MluzTfE2P/ayS2MILUd8SV79G7us4Ixn5qPdKlYoYtDRL5cLYJqVTxFOcbAvuM+Xhqy9BIcKlUMDYjop98mfN6cAX724kYcYCfQWQGDWU/aMagC+MExdX4nxNNaxXoBbvz3nN5AyRc/TI5JkG7LxFapBjKlzAV8jiTfOAbNuU77MMeYHue/kRSgpnY9YI8hdGoaRxinKgfUmyR2n+VDJngUW4hVvh/WQGJ2ViZRZfP8dtA+7laRIqMqcEuDpR+w6ZLx69Eb8BKUO9uWWYgU7M4J9DxsXYHtj6U0CcOMspnmw0NuI9dKqDjRvkwh9IKk76sZXxR5UVpPhfEzUzv0CY/tEaHsVumFlNSFqCJeMiuPHiK3YJIvY9wdi/vTdC1/Kxqsn7w20iF+AgY2Q+7T4n/07A7R5PQarX25g/oa5Y8m7zopDLgzWTwE3CHglxPqnzQeAiRZPe8QtnrWea/5bXBGOop3s+ZvNlmXlbOwDVVpG3hoitqdtKzeOgEYty9GqjaWADjBsBrCxqGSoeiI63gWAl4e7HxUzpGyMJKU58fUh7b+T4CAdcZ/YTI6pNqlWKyR4z2Kbaigkg1w2HinVUFdYptR51TDvijnDnV1jH2/7AIi0/SzO+SFi5y1cDCSsazDEIc3zVEjYP658vch0YQ5ZpU87OJJnpC6gccd9kSBZb969+3oca9oocL0JLbwBu1biER/g1VQfDiuqYDfh1uxDTk56lK2aaWMj7cPmPMObJwwHpUwud0pCoIUhBQd/Y/IuObZfh7gzoAkbjkbbHhecSgpHrZFefT7S5FeMALRPkhFy6y9YIgeNkXJeZZd3tNGrbkc4QWzsYq6PhU0qZjkm6JpJt8R+0qENAvbH1morPrFLLf5kDLXNEQcnoPrFcnB1o5x4oQhn7RK3zQivkU5iiPgEhYD34UahM+ukbd3NRuya6clWiswjB4sSKYmYakcujpAi2kzmfrovOeuuO4f1bw9vqFOIYZhEit5Qpx6WF2RcH+vb1lsQe21dldVWfcKrbxPGTKqi1Y1cMeKmAALIOYjn+v/RSxdICy1osqTbcXSZW2UAyCPdGqgrCl5htb+6T0wQPda3+CU+ett+fQlvC+C9fXLlaGxa2vkGTda4dLCSQ0fCZZEuwqOSwSgTdRpYnngncKwgK9rZ/+7qu3FR54CAZotRZTNe5T3KyGsrKhXubevGZkG8c9KdClwjv2XxS6f5VIJkas7eh3ft/SDImV+q7B9Ku39R6jHWu5VEhZEGpoyB3emvtTjRz0L5m5IHcyz/2AkCX6vGyc2bqz9A5+bGtKFO4Ziy6XegZ72l+4T7DO6fMbktlw6KZeOHcHbbhUDdHnlLEmC2Wi8OY58nOBaTLkmHiIsr7wJdmIJFGTmNGiUoc7rKSiszPJLC052G3OmAqlQr3tWiphav3s6mA/In3BKNN/APw+2duLTK38PuYWpwrlxgMryK0OIfxKC2uxXpHbZa8yqHwsUNatOj2O67fi7/N9Dc/1wIqe9oPS0NeefSvZwkr5Fu7pal/EudLpdzl5ZKcctyQpB38D4ZxA458PFasUvhjnffzx6XqqUz7V8EPc9Z0g+ld4gICNxjkC6RLlFW/56pMUW1qfgGc5UFAreANW2ltWCi5gjxEiueUIcGcBgAAAjlBnj9klGRMXxnYVawnk+OlEtVk1wWXhos+LXRDSGiooo8wbTXoB6nD9lHIaIvlYysZB25KCntINSchNXVOiA4bkVSR6LN3PQl+cup3UlXwJOB80lBXi8SlZaf7FN8I0LGwZ4CYFqBPqpgnibhd5qPCnVsMpFgXBG597EF5o2kE4C5ycgO/hZ9FYhrpXO6nhnjLuQetTWsiyK1ZQBaEqzU28YpfMNGgIAexl9qcsUWRdPkB243TdVP0txn/nezq4gsouTV+YJCV6RvA107eyGAIOz82THKbDqboAKzF5Z1qUPYiTOrks5+wEtksuC6NxEoWXiPBU8WmNWBJI8oVgyGkdN+Nu0uc4DuVzP86cdIT5reQhv9XBOhZwaeeREW3WLNst5XUQU9QWOjRxq0HvugbubeZHZm8kLvw+smKjA3WWmOlbfJKa3gNjAw/fc3rnXdQJk8oNgqfGyQfWMSa07j5wCfPr/pIY+BmZT6PlcWGif6xgpuM+EXEz+lGJ3VK6dhG1EwLKCTEYic32uuN48p9/ti8MuLNq//y9D8ry2ojSGNpd2a9uQi4CbhLtxjG2NcehX4Hlseg+E5y3Zem6RWiK5I03yq3dvnEaGjbIYmi0lgPYPWDB4e0hiqyVxVddPUn/lNSjnLqCf6cAOBjvCSOLswActZpKvPZVRvNXZH4hQfzdUqGNP/7yqXHUMceH6ZBfALBTcNPBuitbheEss84BREOcXglKynG05xk6zlmgujYf2stcgJuXQAAAU8Bnl5pE/8kF4PUuH38PecgM2yiQNCvtnW2VzW6EwJDDcujzy9gyQGcWdaRADO4VmBkJa9WkheaNkp0u1Cd6sVOed5LIfP15w/Rq6vy3qa+Y+l4eb+m++febdvSakds3v9jEj96qeU/SFbXCP8uWjJ/L+MzsyKlcQ5Xs4vc56RX7hS8WdfXJ9jqj16wpHBEYCxIcldOmdwf7seVcg/rrl6UE8JOVKJ0lHlrtwu2mlrkquGLalLFWZapFkXrjYTTDP6X7rmWblJHy8S4CAEClQ1/zPuozFCNcL7o9Rt//UZt107TPvpA00rsbWHr/LTqkb9LICh0b8O6HOH+QKFZ1i8zND6GjBSyCqfAHwmWZLp6dC6IbvlXUov2fcpzbBEo5veiahBrtVE1NhgGuIoSGjeCFJa8t9/jsHW7wJ5EW6+SlD2tJQyuwCXvHu3crGK7+wAAAQgBnkBuT/9hM5bnY9SdSpslJ/OjILy82RVuzofSFwfjwux1UdUWlfMbqTqYCTMb94aw3aQNYvI5QuWYDexD/t+rk47iFGcOWn8CvK6+XkskBQy+5W7zEreEHQu1d5MMLbrLmoG/T6LozvkPjMYN47fCWpUmqD/WSQW8WFExrSb5sJPNNkDK/8qC7AFy2XO78DoKjVvf6gCf3BYottrx3lksJKMuspAtvnJoAZoYxj6rFULKyp9KunFBsdXYhZ+PtnM+poNVx295wXz0fkfOZFCHzB4WG+VbdQlo74UqBcC88hDz1V+zACqbi9nDOXKnAmEBRizcekwOmla7+r79aCyV03/bFAqs4BwAAAYFQZpDNQgtqTKYCnjfADE/2Vkl8V0ZEoFujLUm+2vJ08KwxEzZk6wm2p5oC8WXIzejxxroJvzmtiwtTpoJXtO6s7mXcsJ2V5E8Wa+Ob/7d9E+eEfEzYaHh1RBi3RdR93K77dZicglXhJvuBNG1cd+MbcUgkwHyEY/OQFgnHrZWIB99Aj/kisrXxBhivSxyhwzFUhtT+gOCA72ucbKZm5aUog4oswg0dQD/F2YLXNqAyB9aB/ZKiI5vRVqN8+95xBkFrB5ewQtuQd3VC3vbF5ZU7UsXc9kDFEMhDty6dlUdWkIQqKMRH6Y8vF/mipcxx5WvxKVwjwcuDkYMWGuw4B81R3sxu6oorpOcuY95ped2kWvl0GbbWVoNAW5J/BQEAPAGh0Ae9Srbu8bXASrlzCoG1SslYxiQFKqccNyw7JPs/3x3ScyWT7/j/lhyYjPqs8QyWsrY+p/1dPrBr4/yjA+zBZybIGWIIPvNJq+P5tvVfyvDOWGNDzz2wkHSAQBGs2s2Z8zF5FybgCIFFUD/K73kPUAzUP+waYZ7THYxJx4I9MVUeR8QJKfND8AYFSC/tOoE0HFjJ7CH+98PvY6PlYFjVf28wdcv4p5iO7vEX3V73qG5DQtWidBXg5snD+AWuUMSBdTGP+RdKbi+aCAsu4kWSf3YaSG+ujmmSxCT5r77PgjScvKUxzFOhscisXwfrDw58GjgQmRMq4phBm463ePLE308FRQ8LM6bf+0atcuKzin6T4Jmn7AdGrFnX/pTudVklgXF85ad3GD1ugWWJMp4xTRdf674/4Whi9UAbO0QRC6LjQuajkmLU4EuogJqdHsm4WwHzbtleZ8XKv+c2/KbR8eTfo/DATnaSZt3bscNveLzet7lYOvbDNMstgu17wMHVLjaB0RtGf0Dk1GaWL7MSl+5byOcem29DPbeOAcgkfbVHYadshPjvPxv/+hTtsMd7aSoqQr9t90so27X3h0dfDZzSz9j3G85nWMflyLgR9ZIC78WuvRQVyBncME+80a0b8pEudFSmadjTENcGXHcOIopSgCHX4rx6vINFwAgqxKRD7r0XQ+g3vSVp07IkmHYD5ENiyXsPSK9Zo8XaobB/E5TZFva4AdOsZ4fvRbaWsSC6f27lXXfByHcgqKYUZi6q1AoBm3nuSjumwwYjRnjZfo/Gp8Iice7yuOuPT3ChgXYAj4DS0dLGEg55dAoRmJLgY/V+cXiBL1lLUfn+uHxdPNocNX1cOlElsZvuGvG8PdkGMhSrFaE9c7PstH3InJ19zNYl9USrDMbwaEAoFaCcYamTreADR/mueijbPUgPyyLYFHmukF6yQqywV1mkFgXSL9m28FeL4amwtXbZH93THwJvI0W0dGL0X+q4vCGbp7wpFCh4VNptIBmVti/4IlXUWgvAwnab40eZu5kbwJgLDf6x0lY2Lvpv3IiOHZdJdzA8a6c39L11JipH7ua1HD6HSclp5LfsbSC/kYCZ4PYc+/XbP4x8gN66MimqiqkP5P1CQH610jPfZoR7R+M6qvdOxJiP66DvPWCAnJ5bkL9xA9vNl2tGDc0qvgEs8/sXT8R9vpy6matcBZW4n0ZYnR1PSSG9fp/VtuG3O05BVQkhwyHi2S58mcrEFD3QBwEl1+/zjLSND/YZwkpuZPZoewJxb6X4zuWvnYRi85KtgSnPve7CubqaopKzCqWHkGV4anXSkNcTVKnkEendl3k5afY18YhP8G7kmmn/0kSw4jJGO6ZAGp4bK8gU2BwwlaeUG44Rv1UkaDIg6jyk70I6Su3qtQnWy47VDBrefV8DIIB219dSUx0QjMk61ArIYZSKAP9wqDOngNm5wC/Rh7fMa2guQFH7XxZX1mNfSe2qUnIiR1dMI13If7w8CC2IFB/yuD3uDmpGTAwdzREtNK207WMgvi8fzYo02AjP1c5AMj8jvAjDtAt49Lk1DDwGWDO4YVkZR2uypwjdmrUs8P7ezENOQZXhvFI3BYKRNga3/a1Ka46ZnmW5SmjZqqElQ4W+KgTjo32tCZDHz+uHtsbSZr92oEagsEAAAD7AZ5ibk//IDlJQyZ7Jea138vYMnyEC0kOHffSF0e/nDjcYcVxPRQmM2fS0paFhJE+j7TgNzPwtK6WYGN668xcwdGbhg1uCGvt5vXvRHUMV+/8y5YQf6W1Sv2ZoWUPZ/Nrg2FCrHDTeSE7OLwYSZa30+DLjxCz4tEM9RnevqTa3oGMycweojlNq1vKB5KZjOx9mGrJ5WrS3lW0/aEcSet9LrkCMC28sJj6OQLPDaSBUBhJoV0V8N7sRiZ6B3o39Mc2LkSWZAaTo+An1tf/f6I3kDUn2O1plzsAye9qUXdxJrch7bzLXzcA4BR9CO7OtNGTuvGHeS9JcULoeMwAAAlmQZpnPCFLZMpgET8AyPcoPzDV4HLAnspTaipyGrZp45LKfbPyjz/ROFWxfEhYB0kTXJG9a6y5FqBhUnTsfwlkuHkSYwU34bmvFv0X9XZru0rsrHQSAYx0B0tjUIqkl5ODFetD2JH6QxD9UQO8fN+oR+dnW5UK28NIybzBfxFLuB/Y60RY5Vbm9hbifvjAeAfNC5eaiDNwiPYvty5b6sHwLA6u1bE7uJj0RmYGBohO4kyrkk1eY0pWl7dVazjBzGRWdvTPJ4nuO9NwG/UoeHfbTd/CkSVD6F9mTH0m/2B9XVsdutCSUfiapVsXpkGIdNxCIq6W6aSeGQIGo10SViHUSUINzehfakTELMn7/wqIH+QtBuFrXJuvX7MxFULVbeYDB4l6HG08DVJVvbJw6ZLyvNSZP9n6gGlDqhcQmYvwf/FLWtHJAqTL45UWhiW0hvErIMv+1FOgVz7dvIbjUoM2mXpysbgEum6h/Q6y5ldGGW/3MGfTuL7JBzDwHlR80aa1cSDoYeVDvEbhhcmQxWBnFqeia+/TBjqQRulCqlO2DO3+n6H3qeGaMaDcdz9wgoQyJm3WdVhONwRcBX1VZqBdmpXSnp3eX/l822MDVKDPy0XyBM0jNznX1fsmJRdRq2ptnhv3+JUAjzy4QAAlom6QJdezfPK9vc0KhVCCm6iCPRsEJfBsBLuaVVN8s+nPXhXH1VbUo1HtF60yHsjUHVc+b/K+mVcHR24XdKLmmLQdS8Sx2VcjPqC37VBNLz8MGeCRY1AhPfBfwj7tkUcpwGc0+HxL8PBtlXjaN7g1WXepBvgKpFzNSIVFezfd2ZCG5NMjbaRhdDl07XXjCXsyLNXsTVK02xKvy8ElrdEu3ey9QhZpkhHupLShMmZRODlvpgVSTxa0glnni2GfMs3VaW1i4CKvxwxTRHgZ6YLH836Uyyvk1Ff1Eu7yKmssS6ZHlu1tmN675e1RV4L7nP+BXDFwBtOxrYTbZ4O+rKYQuOoL1qqDnjk05+84Ct1RE1dzBaVsvuGMoLw94a6mn0jowYzhMMH4hS8XIZGKtZV8N++4HDBNvVZtGYq9yPbBNC2YSVvGl1Rb9JYfKQYyJe+Dk3egdnadFFuKic15Jq8u5iY5MQ2T2f07kk8XBRfN0Wf74dVACMEbY/ytShW11RD3ltqwQBNH6taxBgjWLBApHitt7Qc6NUZ57xWSLt+dhS/7UeE3SIvOl4oM7I6JFQdn7aAfOqQW8wESVDa/A9Yim9FfiF35Qs9PACrmswHFvl2uyWlTFf1vxpNgxc+7ufEHUJHSh23ydiKZzlGMcCUFSR2CaFp04z4M+5XDmIeOpeWqZmdC03jTidHitk2wSeLPOn42BGpVQwJx1hUt2XqizC7p040NlXAnXDdVfEgXRJJCPSiEtdNs0JuNXF9hX+RgYSzs8wH92eYJ44GyY853v0W3z/t98Mq9dCJMXdGvrpVhEoG8NrEWP15M4xEqRmZ9h2xV1JP+TpJqXbHBf82FQx9jH18oKQ3iHg4vCssYmSU9Tj39C0m9ywAvz4lXLXNFLV/5rz4QPIgvzyVdexQvYX4EjYb2E7vWP6Srb/n770zcWsU/VMXxlflT7ZSfybE2d+khD1UCzhjDVvV6n4heT0W+dyuBRPCSHadkSXd0zDykNT2O4xWtKuO3YkhWkaxolt+nQUtx3rRYeoI3AnBgGruM2A5eb20krT1F399+b2uVydyE2AfcBCatkioawxGltPecE+UsUp+jZuDtdP+ifV5DitpAZJgF1XDwGv2VBQs88tpLIKCXHWYv65V6J6xK/MvNeNRFiFQCdCAZIUKbW/h5b9X2TcK4+f8Arapo720KM6lKt6pYeRfsvjDjsjZezJOvqvdHtMnTHZDKQKKzcd7RupLMQRRd0BgVrWu52mmpkflZJVIbwuJJFBApsQ/Y47Ay1mqC7f9hyRVoJJfjTINMOtf8wPzxHhRkmJBk9Vidj4E0P89nAlJhsxizqbc9etZ/cpt0zQqC4Y+3AoIrWSVfLX5emRpLhHu0wKaeTFDLWt/qSHY6FPmGqu3COKjvj+gp7k6SVGntXlipCMMNuYYQODuzQrur9CUQyvpcWN+2FiNHFUtH4dNWlNFtXQeOOmqB849OeHuZ2r0upMliIVo91DL2ciN5GA9Sk4BIrbgMBfeccTlLj35akGSfTy5Vx/hXETrFurxGEFibz4bfKsGE4xhVSYr0Buxm5NzV5uNDJDwsemqFQCcrkiDWDtvDz8NiCr1VO+mvvlSAQcjx0/GY0hhGnqluzWP+8H/IIo3gSiVx3aTISdy3FxUNntlRu2Zf94y0WpEWi6bBtfCO5FjegBhonBitSVZKiMdIePcLLsC8bybvZk0mrNIT9UBJoU1wnlnrxWswUwy+jo3OIwSfXrXLSRZMPnZbnLh5q09T8Hi+nVWMNsb8N94T4y4P/fOFTV3Qn1y6mcPX3l049jYSbRHxXw1pi7Drg2lpZxgnQ0ePkO5rv74hCKm+GlukZmDMDBKQXQDFdgHIvTZHisoJDtqyzUpEBMSOFrnYX7PGKS6hvlzXlP3z9JNZf5YUoaDQJIANOMfcgLuLGdyk3y9vysXW2GjqMCMVqNjg9zDdWaMJ9I8sZRQRVyD4kGZd+yb+zIoK8WfAFKZ9l2KTL9A0VFtjmamphnZ1qrDDupw1nFz/jg+gxrEDgv5K0HJ3Vz9f4Z5Wtrj6csYR+003fhQGJj8C64VCOnyyjpp4c7QgXCkRYq2Q3VCsKosIt90Wckl81pIlckGYTlyJGGK2G8U5UQCB5FFW/JS9eGs2DyIUv3rAgoxO3lB9SPrka22leUu83LAKUhnZ76Z/uuNXojgEMirxJwV9hf2bETn1gxEwPH9JQnhBv5VEvq9XxuNQIVAy550v+ZJkHBx7O2XVlSUMNuA6q3F1ZsYvp7zk9VHfKC7fvp2fWNVCWwWzjTvF4dK8lQ9mRPtIbHozf75on6pKlP29mISXKHY8tvtK+52gaEoTsn3boZN1gDjhb2SwiH48fH33dYqIEHhmgzTIRrR88NZki25np0hrgIVgCMIJbLSm/hXtYzDBIV3aMuwSK0d677xmwL0TYoOkvL+gBHd6inrqekFBNlQTpr6xUcGfSziHfI8RkGxa+is8ejGIUfAh/S5oqdytmApkrlt/R1XdmHgZ8KbXqJHTnPqYXHYse2V1D85dxujZAAACckGehWSUZPE/HPxN6SUKxVPSvgnyLNSYiCz744v++QqyfsoLSvvj7r4CrUin5JZKnqPpH3nqDhKTY2/wf55q5whkAI48ts9uuk8wQaD4bPQAgOgWdHO0sW4Y6mNrCi2LFsNA7MXvwRuEqBdjkBxpBV+TGkl9XXS5l6x1mhKyDeUa8+YucYZFATaXWn5NfIgKeKqkXRKCPDmf9Bk/yhycItod7ykAXiQ3TeM3HRZc9M95gokqctBwu6kMBsEQLSXiSnVbK0ymKKluj2eHiYlc4UrpzzvkAQZ/2UlZLJCKCIl1nxTq/eYZgL9qRY3fFntNwMEC+egodznnzaVu6PqbVIX9dhDuP5y/Eh402woO5N+mz4+vtJKJVf19TFbHB7lgDgl9p882l0+Dwgfhilbzb30eUKHoUU2ykbLEU0NvcVMMr3kSz7VQP43BssIsNk5PdLPmErX+WX4HV+mE7vMuZGXoVDxdp8s87XzEY6L4fO84rlj4bN7mKWZkp4ok4gayOuLIs96pNMEnEdFj/TveNjdGKd4ZWxlHJQUiZQgVVTj3Oy9ygAaGOo/y3+EUJtIaazvRLqW48F9guV9Li5BOqWuUG+RnfJYO5oTL7O+6VAahZHkr4oqkVjBLyE660NWaBCY4XfDq7gkEah/+UNil8n74AB3xqN0UUxbTlLkbcEpoYs6lnRi+Encha2/q9Kz53/Kl9BnbSmkA5rcB3RyIwL9R3i0HbHh2vnUcW+LrSzHkLNpzagNDjU9YVMiRkUU9nIlEvDBNFkubexFZ/7pi0X2Ywy8QcJesKmotaIAGVvD6EaFspYUL9F8BRKrlt8Wjg67ZAAABYAGepGkT/wdRzFgJhC5oz5vLPVb4Zy+jICCpJ3Xv5JhNvfIhgJCToCgm0Vs7qaESZXNl/zAvg7H8RSFVJwJroBmITPzOQY6fitvki2qPbUp4wTdJJuV5bc2PLHnMgZZ8oVqjQtVUtbP6bFsc2k/lZkBCdj4dwVSSkFUuCfcw9OIpW6/JAIc4K1McItXUWAMLEwklXnNXRE+Z1Y2eXpWlZOi8jE7pOuUID4zlqUNld2BSnP16+RvNSOm8h89zqepCJfIEkl10kExzIsSWS7RSPQKbraqkYkWPFAvI8TMv971P8cd4fKFrD25NGaxPhp7LixPOIla3JCzr5WaBWmEc0bnr+GiXB/EvtEq6xFWXGVHQxGmlKbfyncCJUbTvo9vT0bDg8FDzkEaf5HXEJih1lDeGfpsIxe9rT0ibktXjnrG8eUZUEBCSKCDYoBCc8phxqE/Qdn8bCvJx81krAcmQY5EAAAEJAZ6mbkT/DqnY68w2DNByZsh5pYlaNdmSQ4ZXk0Vkji+1hk80TZg9km07hutslKUzqOiZIQ+5UXQqQEeGTjAiskR1X7yLLO233qFg3RkZsKYtyTjV7xYneHNnD8FUymJoV4acl5h3Dx248HPeRgMxcwAVnpwPceVYtjnU+ABtegEjVm/nHZbSd6TXPK3ptUzpwRvdhlbOo+xvaxVfNPC7CEsOOLK1GvLkyvVuqDY8ffYkl19MTNx6PZLqky9qeuLO7d8XmyjYX0No2sk3e4Xi9WiZjcoYe4fC6eh2hSMKAKJD6EZLoXuXPdaXUeW5I3SohI2o3SGCjjjAoY1dKyphAAwkYg6ix9Y12QAAB/JBmqs1CC1RMpgEI/+HQkaNCKHOTLNU2YuecJo5FweHU+wECZDl8S7iO1rxs3M4Aoar80H6UX/GD6Z0ru3sGp7NFF8/jxJUceYJinlZgmBQeOGffcvi2agKElyYcy/+QBhXG3zooRnQqCIvSj1Ip665xFmOp7eXPGu2df1chSzlcJw4OnVBQYrxxAptrubfUDe/fQ83J/0AjQ3UWgVPEg1aQPOAkQF2UX2PL0fkCPshjfrxvzD5ntU3BWQOPv1dFsT2nHg0KgwCmdRBjEkK0wzxcG65fDmyS2fAiJbU2wVz5d0OeD5SoLigvHEmkxRkUWsTd522NWXBSYQvYU87sNA6JqdLSBhW5zFvphZtF5VSpsETkFbBTCpuPb8NsaiEQuCrAKLRGW5T4Oraop2eXPuwOn7ZsDMoZ/ISSP5piKKz45a3zPRQRMr8iCvNciQ+vm573G34cF0o7HzkIH1fO+bejj/4zN1fecnNFX1U1fyxvF5NTCJQdCeSdaB+0LoCS4jgHAmazGR6sZIxdMxT3u9BYBJUmcUD6XY+ieTKdFZqQXFCah40W4aKXbzTKxbXRj3K9BhjoHZAO8qWq/Iz8LfbFTGpAzYUVV3EavxHQ7QNepsFBXnbCzIFWabmxmLQV36aiZHcwIG2e3p+UfadqFIXQZC1L70NS8ZB2HpVGabLBJOfaDWEzeWdYp9qNp1py2NvGtvQFLBUIt22Y58K5u5rSS41JG3d3k2QdvTo59G0t8h3LbIUwAX7q1Msq/gU/+1MqAulcMG7C5LQclCgoCP0Kj94sR8h0bDTDrwAm3NI42BrQxSI3Sd0jf9K1rBpzBs1MXr/Ih5QFvb5jCRYkIFx7oEzLAthM6bn6oiggQHkSAL9pyCSd87Fa1ssGXwYBblwVpazJ4dBpb0mSwR2mO0gk4oZomHoqRA6rZzZb8/hoa0AN6Nf9YnD7vkGfcSSOZjtZ6tIyQ5m//QupnHO9vfK9n2n9VgF+TB3jhdHL3EVIZhv0DCGU5BFs2NzyeY6RLhAO1rejOcGa83DIms/rXYuQqKJKdLBEoj90oaQ6QquQRxO/cJ+imlkg/ffxQL8US8nKrbkfCl5zVwoUrdeSkZF4EHCcHBs4wzl/Imf3yCOWT1D7EZavNU1R22j3uNDHGJ+F5KNjBbD8fK0k2RRbwmeCqW9/POoSvceY4LZansnUiFjTKYMt6tYw9jIiLaOh0SUL0XNhpKOlt1map/eEBpeWNg7BuNRZBS2qx3uhaNCRjd8fSy3X02tiM646Jn/vwNpYZItHH9FAInp848s6t6Gi0jmqOGUKL+9h7wqSaUn/c3oJJFzSYInyThg6vF2O+iq6IpcpqohFs6Ecs+ZFft96S6EZPnJcx4kIfpzALivgq3KqdVLCO7ObGoZxG7faQTxxmyLDOrYTvbvBFS/vr9iG6fBm/Tlnpkrx6xEVtjfy35jX3BIY7E6MRlwYVJpNR6TJLUOxGXjJ1obA4B8DNhzwTxoywJXOEzjdbHPcb63/lNk+5onuCWAy282/RiIlXnJDQjpcGLZxTxrXmz04iMsMguXZ2elsXCvKLmFzsddXAMjkoNb1wJTiahdkoPL12cpHGqSlLFYU1VXyMObFc7FcNVEG5LBhqvmrd4PkEDgzk2f66+foAahDTZhIuz6GawJmowbOIkCBlPY2URuVoKYxME2vrfrUOx28Kxfw8hO4mHuZD+J6Klm2l1YsBgFD79FZpv7jP/oAyBfipGEVHORY268ITEu9tD6kCmoF9VY5D2yt1hqmHv1N18KjraRRzJol587iETWuIKXR6zopNtSNWkywi5mPug8vqvE/4Hue27NEzQjvdelSCJaJXMOv+i+Bph4gboRPzzJBz+a5FCbUM1xAtPfpOVS4RoZFAJ5IzurNEbsANGsN0fOl/nQvcchZKaohrSv5z8N5XA5ytCdQvFrKT7LSBLUEK3HxKoyo2Q/2DlZ+L9kUMmZSy9ZuAuz/WdbGzBZDG0KM0NZ2hP2jxzLz9pHX2IxlQediwS3qFwoEZGIdSrE+L6T9APmC5h9+Mhdzm2QvnBHoRUQd9gMjHQzOy3PMLeYP4dcC+KS5ytxApXrZmgP+Ygi/xtF0r5WjNI0H8/776NDgYD8C0QRlCFcH8firKdmEGWliVH4RZ1csKrNa4YFvtzmbn2Y5Fis+XudJaZ7T71ejFtHMAvmWmO2M9a2Jos2mZoV4SB+cV2Qjcnyk92UndrSmmf/Ln82V5+cuwiJ4BLI78JVW6xJStZAhsYWYxKKfmwZlvQC3tJ5xwTgiHrNx1hEESmTVjpNWVLbgdwgBtrGXUsEY+0SoOBMWaRHoBVUPYoWJE7+KDmcOXc1HRDwksp739bpow/+b02dUVGCCrnSM9R0dbrJGU6uq+TTtS9+d6CXdbiuJT53RDbt84un3Thg3fQB/4mw1eikJ9rKdSldq6KTmav0pMFN9/RA6AVm9pTLtj9XdkE0eVMs/BX/2fUTLvs2KyxWO3AY4wBT3AL1GEjrRusCdhBLpb8UD40yQ6yqTtqedl09kfgQUlg9GGh2Y2zuKwWerXesmPXjdssDBt5te/S5bJsV1aioVHKggYFzoUwSpA7Fv2lgmmmn1YvZqqEb5Xg0ZvjKLfSVLZgJYBIa2mKtAqBPrQdNQxOdR4qT6huSWOS0joDGElx3REKfyqe/5R+491w/UUPbYlur0TKpiNebToAAAAKJQZ7JZJRkTF9OvcU469F2Zchs5tUmoykNMjcD8nUvZpvIO9FeSHQbh9dORhScm/LMfrZdD6jlAzDFRBvQF5kZxOqAi+8AfkOly4SHYHDz+2M5igHliGA0DoP9yA3jCB6wX4I+rHHzqjyt21W2mxQ/5Wan8Zqjo6RH3dOyUpTHMbtayGj7nguA73mnIy2lsHDHDNF3+a3J7MzrxmyahB32IhGEIFC/nhDWmUx8xZ0vYVFO1PElu+WZZbs3GVzW3mJw5t7RNLB1OEAch/45G+IF1u9xowg4gZyy5cIaiXUEV7YLq5tJo/5K1svhygbIcTTfCAt8DlEZr3TwwBqrxh95xp5DUyQY+k7CcYATCxlcpAi0V2u2wwDgcq50AW8/fj822QQJcqY/N6Fk6KapODN/dE4U980yU94Zk5UAxcULKWt07DRuhnUnqSBKWFteckTQVltuOGnyOcetxUXQPYdtzVK5JjluLcymVwg+yas0WfwlXAL3Kr7ELs991bpAWIc2xK9BBR4LA+egqcqUaY5Il7nF5RIa2vLR+jMO7QsHYd3XCBEehhhgN71WnrzSPiUf7o+ggF/R8ZY5K/RKvfOhJMNMiYJcMUva88qVv+IEL4v+ydK41fxOwI5NW420e6h4lNLNvPX0nXyY2zHpHhauBX/maVPlGONYz2wmBE/zzXk+v8z5G9o/e/bJrsGV5XVc9ON4eo8mPlMgMWHq9fyzy9Vw/7ey8dkyJQAR2x6Vn1TcNMVF/W+4brAw1CBAdV7AzCHQloWYNBvb1emO2WweKzQE45pD8Kzd9/SnH4AUGpne+rsM/XY/sGw8VTjA3RvSIVbcmE8KWQbl0HQgh2LlO1uUmKPZchg60AAAAVUBnuhpET8s+d+XSgn+rF8fbIEN452yLzevX1HctGqTfSwFaXlLf7d+KHZ+IWmu9xoj7vUpa+4176tjpwNPAKOK61SVvL97KbotflC+5KllxcnxzAE7syYaApFomJWdqhX934M9afpMfQfUB2a5eOvaBJT4trhHBZEHGBc+Gb03J2ZUl81phJ66fFvWQy7EUcVNQ4EYNIuReUhl18Hfpl5qmTg6oBetOFuPvzuXK3guZ0GKahL6XZgAsifdhi7PTFYQa7ML0jkZ2I2cC+gDz4Vr5cYg38YbFygA44tYALjUiMuz9JaDb/7yDsmjHQA+dbcoyQAwfZT3eUlQkvUM0TrTxWTwGEKnBt5ZgSVjKvBvbpL29wUPN/Wj0KVwAPjow+hRT75jd3K71AAhFt0BloesetXzaql+Kej3at82RUNtIsWhEPypD/xENVORoOGEcUjgkscKtQAAAREBnupuRP8FwWEdOWK5fO84GkBymt9Q9zsqrPYo8XC09NAt/O+RqAgh2n76h8p4k8s7yxSFJw6tVoR+iMly/4hD029AvuR9Y6XtzMlzPR176L+P8m+v229WO8ItaRjmwrC6N7UKTcF2NJrYOcQsIFtkCk3aHOiTMkldf2tIz/fAaX1GdZxVpnjFLjlTLKHiyUZXcLlk37QBgSKnM8ulLk2CbGD4lanhC0YWj0d8fCeccoLnEF3UyOhQisRx+87IsxHaRM+NdLC2I0FdiU/Et+poBhItun8ZYQqbywqs7pjZizdU5aJidNODu2i5zbk+eFIqrv8Pva9kr4iDHZS6XOiCAlQI0o3vfT28CzO5NVMLiSAAAAT3QZrvNQgtqTKYBE8AB+NsR3ApaScD1LQAK0EKxjOviJ1MeencxAxTnwrmqv2YtQiTb3/qlcs+vxt3wBJUqKIZDrcVhCb+ysoeauw+c3Cy/6RdZnBfUn+MTbiaWgPk6WQjLlHcf81sekLYMitc/7TpRBFxhsXJcF4Yo6BaauIzMod1BGQuL3rCgcav25gsK0rsnoBf+EXDmNdhlOQ8sjXJoj5vySFjI08PWTrWhbmKl0awWtgvKvV8C73PBjvZuWLHMMudbZZU6MQmz+rlgKxtXMnHua5xQG9OEV2d7Wtzv+kw3+SV64Vo33/WOrzM8qYXKWCtskGDz1hNNwU9ee3bp9ihoLp2KmrO4QxSS+eHws+6/27bjzzumNT4J0aIOAJBZQNOQPt8MiPdyCLs9qif3UIEvzc+UHfKSEuI0/8qljK+/p5rv7xFnunxjBs7H9Ivmzbt+aZ3RPytG/5BhUOjL5DfskPQ2E7CdVSIF/iBB1EOktcn37gigFeJhjpQY4/IY1ZRZD5FDzgjvmZXgcZDL6ZH8FQAbhh6Y1S80JGptcmPhP4wMS+CLorvkooYbkLXtvE4Z1ZTjtCz4Ovw4aMFQLF9ghuWD0ltLV+e578CaUYkQkvQ15vLYHTFLNp91NA3t9c5knsdxQu8k0PcgTN2MgvPr0hrclO6uvLs8QZmb2BG9fia+PrOAk4PmeZ6Cs4Uu42u0ZizkXjMjHkM6eX4e20kopZWweKOsBLp+RbHEUqOtg4X9SSha+WTn66TzdHQmkk9BkcNnDct5KMKn9zestqeYgsXulANRswHuk+SWuK3Hxz+u8K4zsEG87DxLN/rx8hDVf+wRe2lRPhSTGNA9CKV8d1N7ObNk8yW96iGCEn+7ap6LsFnPxN/b6N64z4mN8gQUYJJKbBjAY6OAJ91nGnyc0dtsm8Uf6lFMUpxTDpRPOmBqVpZJKO+JKpczen6c4xrG9KVbqpTgd7lqLWmQDSQMjfRmgKRB/FJUuEYUxaYhusqjdugh61BVGl0yoi6txLfjAb8M+4YL8LZcpm9t6KJZKT7OWwLmDfn27rWm6gX/nEFUySyeqGPqciwiYYGXHQrcXH9yu1vAVTxMNzn0KvmUbCwlE6S2PERED7Ae4jG/6WOKLNp+xftap66tqGwRT7p0X9g8yDNt+peADVVvPXCza0hCG2MRxlgUjZZCCiU+lzqPjQ7/zu2a/6G/2iJ+LOW6Z6zFSwSyaK+I7hkX3NKD929Leoh9hRTFnZ1wJjnxOzfe8GmeSY9QE1Viv2X8+jXtQ1oO0i7/2FZOoDj+W/K0Xh+7pv1HvvuDiF2Ji6xFkSj110IAIVN0zNoeAtQC0ulEofeOSnfzN1VRJFdw3stkdBrnwb5BrlHvC2c43eNVBE8+wjVLo48vO031ID4px2vngInFjLw+3Bvy/xXoueFweP8lcQDNGydNmeKolAEQnoF5b96DxCKGyeXhOSXvzmhAj+BsScuY2QEj/v69FNOaAcL70l94EB+VOx/42vp2in5kug5JYnSM6LbRtLow2/9oDN/bxlI+/ZIObarzqs6wGg/lPINxIEjjOoqne+R/8HSqfeyInNKoasKL8SFt2kmZCmkEyCqOabb1WizJ0+hXgmQ9YB+UKH80EhCDWVtuPxc7uLoQKrNK9VQHXgeNhbKEIt7WtFcmqrar1UP6ao46fjE1MAAAAKyQZ8NZJREXG8EyDjc9ORhyC1AIqy85W+9QBxbW5DF2LkAB9wVka/wQuCyhRzjxWnjKggP+uOz7Vhq+RnpH30ZJq82vMsGdi0vggfrG2BG6AoZLg2V7umEEKWwpLPZWUKn9c7t8skftgN+4Zss3be1vNdB3G3Cpk4uKf4Oyu0ltnRg4YL0fnTNkC2YS/3WSVWvOx7JALVxfHzXgTkG1sv3xYsZlj1xYbK8VGU9H4TS40+wafI/GLId86PRHFFHGQT7XNvA9/P0pl2dNfYkF+eWRGNFq/zAb4JKFQMlVBNht/NjiKhRgI7fs+0ckha4d/J5fFc33Xh0wkjypbjdnSpagfckv+VN85tBqfvoBJOtJnnkwV5AnVm0+9/vXP9R3QHuNxYBq+MeSgrd+d3WSNe0X3CfWT7U4UgcuIXMPnA9nd3KL0AHj9hNB900F/Dnjnw/o7kWkbmfhLfu4gGMjkWKwMYFazpS22DdzoVNy9zzsbjkc40Pddbem5vQQpEpETbH24AddYNyQCg5l3Qc2Qcq6dV+w9h74Zzayf+mQBU+mzKTvg1rd2aQSj968eiwW7txPJn3vfdcuRgBaH//MUqVae0IuJFWQRfc9WTLjix+wJzNU3SsVch11GCjhg/nNQtoBEf0jSjdEWQaB1mWetOIz4MB2Vk30izgcHm3ssUdWeOjq7zcI2NVFCiG+w5I5LiZJjpd95lAAp1AW/JPkabQiYU9AcuGI+7wWXVF3p0+TbMe641I9QjlML58EzTmso9K9VErZg4p4RA3PsKFK6TvWaa9y98EhHYY8XBUO8fADwyRmwyJrImxHh7tiPYOfdLUobu8C4zJXLKjxlXmBeRjksnANH/EXqL/jH0ByDILELxJvUeSFXk5JOg9LnioU7Zu4YkNd9yuQ5h6oU/BxITkmn2RAAABDwGfLGkRPwW/5AXknxrTaNv8RSHDlhlZcHC35u4f4NcNZVWx3DYA+Oq0s/f3DKLcLFZxETIWrQZxUG0Dup063Iub/V8U+kwGGhujT7JwECi/jdiobvvCUoC83ya7BI0d+95UxrnIHMfz6qSbs5746sRjROHNstTWnDpTj9CCWAzr05cvTLshFUDds2g0NOkHc/Lz4iJButzQaoyOqSP4pJ9uMYuWVjVRFiURX0yLLgJ87GfffnZxJ/EnKZoU0gYNZPcBCWcXBHAooWgkBXBQK21Rab6e1xzYydBurSyrj/imqcdjs3bc0jShdb6kBCmC2thg+R/9LvlIehiGQPtfNyw6Di2RkuPyLM7AyXQV5ikAAAFzAZ8ubkT/Bb62zabegFCgT2RG7QN915BJJQFEb13/LiytwD/QKQ+YKraFsEMA3TRNvcFX1c7yqm+H/CeyZVWgPfR43npfOYe0CbGegayjGdfHyCfZvrWmBMth9yKVX/sQqnVh9ZpLNRAhEs/ReUlpwYlz7aC/o+/aqh8XefC0tZ89DOqE7NgV1lgIMbQtD4A+gFl10OmzMVuRvByIim8wWI2YXZNSh1Jq3a2o4fyJBbet59OVnBxZMAPEaR9wsdlrrTXn24R45zhkzTkWHo+lkMfQx04MwHHhxdfb3/cgrVBUe4uo/0iuRGzBaPW7HWZmurYCqPVvU6kfVo1+GfTA3m6zHJnf1bp9siKjmT0S4FVY7GWuqUbQKS5a40Q7mPq/i0KQn3MabNxSxzOTZorvJERgCR3DKgjgWsjODc0bFB/IndWxvX/83FMaxuTBfN6uVrQkyiXIqp50fl7X8X8unxsz9mBwsAZ27l1noj3iof8eKh0=",
    "posterSrc": "data:image/webp;base64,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",
    "videoMime": "video/mp4",
    "videoBytes": 70520,
    "videoSha256": "ea9b8c383165788544ccabf03f8e2653d956aee0987eb4096f337b810aec7951",
    "posterBytes": 11454,
    "posterSha256": "a10b2c35d7ae947ad7a12e16426be90b89b53832ef16743c29b5426f09d66a4b"
  },
  "ending_hold": {
    "slotId": "g03_04_batch_hold_ending",
    "videoSrc": "data:video/mp4;base64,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",
    "posterSrc": "data:image/webp;base64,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",
    "videoMime": "video/mp4",
    "videoBytes": 108241,
    "videoSha256": "07974457ed33c630f94fc72dee1dd2d101e28b93c3d71e5bf07f011e216fa0d8",
    "posterBytes": 13362,
    "posterSha256": "401633c082fb0126c4f9105b33db9082b610e1b0f981b8a17cf4533c2bfc97b0"
  }
};

// --- core/cutscene-assets.js ---
// Zero-CDN Cinematic Cutscene Catalog & Domain-Authentic Lab SVG Poster Generator
// 4 Scenes: intro_injection · alert_peak · ending_solved · ending_hold

function encodeSvgDataUri(svgMarkup) {
  return `data:image/svg+xml;charset=utf-8,${encodeURIComponent(svgMarkup)}`;
}

function buildLabPosterSvg(sceneId) {
  if (sceneId === 'intro_injection') {
    return encodeSvgDataUri(
      `<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 640 360">` +
        `<defs><linearGradient id="bg" x1="0" y1="0" x2="1" y2="1"><stop offset="0%" stop-color="#07111a"/><stop offset="60%" stop-color="#0d1e2b"/><stop offset="100%" stop-color="#122b38"/></linearGradient></defs>` +
        `<rect width="640" height="360" fill="url(#bg)"/>` +
        `<g stroke="#1e3a4c" stroke-width="1" opacity="0.55">` +
        `<line x1="0" y1="72" x2="640" y2="72"/><line x1="0" y1="144" x2="640" y2="144"/><line x1="0" y1="216" x2="640" y2="216"/><line x1="0" y1="288" x2="640" y2="288"/>` +
        `<line x1="128" y1="0" x2="128" y2="360"/><line x1="256" y1="0" x2="256" y2="360"/><line x1="384" y1="0" x2="384" y2="360"/><line x1="512" y1="0" x2="512" y2="360"/>` +
        `</g>` +
        `<rect x="64" y="246" width="512" height="18" rx="6" fill="#172c3a" stroke="#2dd4bf" stroke-opacity="0.4"/>` +
        `<g transform="translate(150,118)">` +
        `<rect x="20" y="34" width="68" height="94" rx="10" fill="#102533" stroke="#38bdf8" stroke-width="2.5"/>` +
        `<rect x="26" y="72" width="56" height="50" rx="5" fill="#2dd4bf" fill-opacity="0.32"/>` +
        `<rect x="34" y="14" width="40" height="20" rx="4" fill="#1f3b4d" stroke="#7dd3fc" stroke-width="2"/>` +
        `<line x1="54" y1="-44" x2="54" y2="86" stroke="#e2e8f0" stroke-width="3"/>` +
        `<circle cx="54" cy="88" r="5" fill="#2dd4bf"/>` +
        `</g>` +
        `<g transform="translate(310,94)">` +
        `<rect x="0" y="0" width="248" height="136" rx="12" fill="#09151f" stroke="#2dd4bf" stroke-width="2"/>` +
        `<polyline points="16,108 62,106 86,104 106,36 124,104 156,105 174,64 190,106 232,107" fill="none" stroke="#2dd4bf" stroke-width="3" stroke-linecap="round" stroke-linejoin="round"/>` +
        `<circle cx="174" cy="64" r="6" fill="#f59e0b"/>` +
        `<line x1="174" y1="24" x2="174" y2="108" stroke="#f59e0b" stroke-width="1.5" stroke-dasharray="4 3"/>` +
        `</g>` +
      `</svg>`
    );
  }
  if (sceneId === 'alert_peak') {
    return encodeSvgDataUri(
      `<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 640 360">` +
        `<defs><linearGradient id="bg" x1="0" y1="0" x2="1" y2="1"><stop offset="0%" stop-color="#140c0a"/><stop offset="55%" stop-color="#22140d"/><stop offset="100%" stop-color="#0f1722"/></linearGradient></defs>` +
        `<rect width="640" height="360" fill="url(#bg)"/>` +
        `<g stroke="#3b2618" stroke-width="1" opacity="0.65">` +
        `<line x1="0" y1="90" x2="640" y2="90"/><line x1="0" y1="180" x2="640" y2="180"/><line x1="0" y1="270" x2="640" y2="270"/>` +
        `</g>` +
        `<polyline points="32,276 132,274 180,270 218,118 252,270 330,272 390,82 442,272 540,274 608,275" fill="none" stroke="#38bdf8" stroke-width="3" opacity="0.48"/>` +
        `<polyline points="326,272 360,266 390,72 422,266 460,272" fill="none" stroke="#f59e0b" stroke-width="4.5" stroke-linejoin="round"/>` +
        `<circle cx="390" cy="72" r="26" fill="none" stroke="#f59e0b" stroke-width="2.5" stroke-dasharray="6 4"/>` +
        `<circle cx="390" cy="72" r="7" fill="#fbbf24"/>` +
        `<g stroke="#fbbf24" stroke-width="2" opacity="0.85">` +
        `<line x1="428" y1="72" x2="546" y2="72"/><rect x="448" y="48" width="132" height="48" rx="8" fill="#1c140d" stroke="#f59e0b"/>` +
        `</g>` +
        `<g fill="#fcd34d" opacity="0.9"><rect x="464" y="64" width="68" height="6" rx="3"/><rect x="464" y="76" width="96" height="5" rx="2.5" fill="#fb923c"/></g>` +
      `</svg>`
    );
  }
  if (sceneId === 'ending_solved') {
    return encodeSvgDataUri(
      `<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 640 360">` +
        `<defs><linearGradient id="bg" x1="0" y1="0" x2="1" y2="1"><stop offset="0%" stop-color="#061914"/><stop offset="55%" stop-color="#0b2a22"/><stop offset="100%" stop-color="#0f2533"/></linearGradient></defs>` +
        `<rect width="640" height="360" fill="url(#bg)"/>` +
        `<g transform="translate(215,72)" fill="none" stroke="#34d399" stroke-width="3.5">` +
        `<polygon points="105,16 182,60 182,148 105,192 28,148 28,60"/>` +
        `<polygon points="105,40 162,72 162,136 105,168 48,136 48,72" stroke="#2dd4bf" stroke-width="2" stroke-dasharray="6 4"/>` +
        `<circle cx="105" cy="104" r="34" fill="#10b981" fill-opacity="0.2" stroke="#6ee7b7" stroke-width="3"/>` +
        `<polyline points="88,104 100,116 124,90" stroke="#a7f3d0" stroke-width="5" stroke-linecap="round" stroke-linejoin="round"/>` +
        `</g>` +
        `<polyline points="46,304 146,300 206,246 254,300 390,300 442,262 496,300 594,302" fill="none" stroke="#2dd4bf" stroke-width="2.5" opacity="0.6"/>` +
      `</svg>`
    );
  }
  return encodeSvgDataUri(
    `<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 640 360">` +
      `<defs><linearGradient id="bg" x1="0" y1="0" x2="1" y2="1"><stop offset="0%" stop-color="#1b090d"/><stop offset="55%" stop-color="#2b1016"/><stop offset="100%" stop-color="#141720"/></linearGradient></defs>` +
      `<rect width="640" height="360" fill="url(#bg)"/>` +
      `<rect x="164" y="76" width="312" height="184" rx="14" fill="#1c0d12" stroke="#f87171" stroke-width="3"/>` +
      `<circle cx="320" cy="152" r="42" fill="#ef4444" fill-opacity="0.18" stroke="#f87171" stroke-width="3.5"/>` +
      `<line x1="302" y1="134" x2="338" y2="170" stroke="#fca5a5" stroke-width="5" stroke-linecap="round"/>` +
      `<line x1="338" y1="134" x2="302" y2="170" stroke="#fca5a5" stroke-width="5" stroke-linecap="round"/>` +
      `<rect x="216" y="216" width="208" height="16" rx="8" fill="#7f1d1d" stroke="#f87171"/>` +
      `<polyline points="42,306 184,304 260,276 320,304 446,282 598,306" fill="none" stroke="#f87171" stroke-width="2.5" stroke-dasharray="6 4" opacity="0.7"/>` +
    `</svg>`
  );
}

const CUTSCENE_DEFS = [
  {
    id: 'intro_injection',
    shortLabel: { ko: '01 시료 주입', en: '01 Injection' },
    badge: { ko: '심야 QC 인트로', en: 'Night QC Intro' },
    title: { ko: '심야 QC 분석실 · LC-MS 긴급 시료 주입', en: 'Late-Night QC Lab · Emergency LC-MS Injection' },
    caption: {
      ko: '출하 전 최종 시험 배치에서 낯선 불순물 피크가 감지됐습니다. 오토샘플러가 확인 분석용 시료를 액체크로마토그래피·질량분석기(LC-MS) 컬럼에 주입합니다.',
      en: 'An unfamiliar impurity peak flagged the pre-release lot. The autosampler injects a confirmation run onto the LC-MS column.'
    },
    tone: 'neutral'
  },
  {
    id: 'alert_peak',
    shortLabel: { ko: '02 이상 피크', en: '02 Peak Alert' },
    badge: { ko: '미지 피크 경보', en: 'Impurity Alert' },
    title: { ko: '미지 불순물 · 이상 피크 경보 줌인', en: 'Unknown Impurity · Anomaly Peak Zoom-In' },
    caption: {
      ko: '주성분 피크 옆에 규격 한계를 위협하는 이상 피크가 떠올랐습니다. Δm/z, 동위원소 비율, CID 단편화로 정체를 추적하세요.',
      en: 'An anomaly peak rises beside the main API. Trace its mass shift, isotope envelope, and CID fragments to unmask its identity.'
    },
    tone: 'alert'
  },
  {
    id: 'ending_solved',
    shortLabel: { ko: '03 사건 해결', en: '03 Solved' },
    badge: { ko: '동정 성공 엔딩', en: 'Case Solved' },
    title: { ko: '분자 조각 퍼즐 일치 · 사건 해결', en: 'Molecular Fragment Match · Case Solved' },
    caption: {
      ko: '정밀 질량과 단편화 패턴이 완벽히 일치했습니다. 발생 경로 규명과 공정 시정조치(CAPA)로 배치 품질을 지켜냈습니다.',
      en: 'Exact mass and fragmentation patterns align cleanly. Root cause and CAPA lock in reliable pharmaceutical quality.'
    },
    tone: 'pass'
  },
  {
    id: 'ending_hold',
    shortLabel: { ko: '04 출하 보류', en: '04 Lot Hold' },
    badge: { ko: '오판정 출하 보류', en: 'Release Hold' },
    title: { ko: '오판정 경고 · 배치 출하 보류 엔딩', en: 'Misidentification Alert · Batch Release Hold' },
    caption: {
      ko: '선택한 구조나 발생 경로가 스펙트럼 증거와 어긋났습니다. 배치를 임시 격리하고 크로마토그램과 질량 단서를 다시 점검하세요.',
      en: 'The submitted structure or pathway conflicts with the spectral data. Quarantine the lot and re-verify the analytical clues.'
    },
    tone: 'fail'
  }
];
const CUTSCENE_IDS = CUTSCENE_DEFS.map((c) => c.id);

function isSafeDataUri(val, prefix) {
  if (typeof val !== 'string' || !val) return false;
  if (val.startsWith(prefix)) return true;
  if (/^(?:https?:|\/\/|javascript:|vbscript:)/i.test(val)) return false;
  if (val.startsWith('../../assets/flow_media/') || val.startsWith('../assets/flow_media/') || val.startsWith('assets/flow_media/')) {
    return !val.includes('/../');
  }
  return false;
}
function getCutsceneCatalog(customBundle = CUTSCENE_MEDIA_BUNDLE) {
  const bundle = customBundle || {};
  return CUTSCENE_DEFS.map((def) => {
    const asset = bundle[def.id] || {};
    return {
      ...def,
      videoSrc: isSafeDataUri(asset.videoSrc, 'data:video/') ? asset.videoSrc : '',
      posterSrc: isSafeDataUri(asset.posterSrc, 'data:image/') ? asset.posterSrc : buildLabPosterSvg(def.id),
      hasBundledVideo: isSafeDataUri(asset.videoSrc, 'data:video/')
    };
  });
}
function getCutsceneById(id, customBundle = CUTSCENE_MEDIA_BUNDLE) {
  const catalog = getCutsceneCatalog(customBundle);
  return catalog.find((c) => c.id === id) || catalog[0];
}
function resolveCutsceneMediaMode(cutscene, reducedMotion = false) {
  if (reducedMotion) return 'poster-reduced-motion';
  if (cutscene && cutscene.hasBundledVideo && isSafeDataUri(cutscene.videoSrc, 'data:video/')) {
    return 'video';
  }
  return 'poster-still';
}

// --- core/cutscene-player.js ---
// Zero-CDN Silent-Loop Cinematic Cutscene Card & Modal DOM Renderer (Pure DOM API)
function isReducedMotionPreferred(win = typeof window !== 'undefined' ? window : null) {
  try {
    return Boolean(
      win &&
        typeof win.matchMedia === 'function' &&
        win.matchMedia('(prefers-reduced-motion: reduce)').matches
    );
  } catch {
    return false;
  }
}

if (typeof document !== 'undefined' && typeof document.addEventListener === 'function') {
  document.addEventListener('visibilitychange', () => {
    if (!document.hidden) return;
    document.querySelectorAll('.cutscene-video').forEach((v) => {
      try { v.pause(); } catch {}
    });
  });
}

function makeNode(doc, tag, attrs = {}, children = []) {
  const node = doc.createElement(tag);
  for (const [k, v] of Object.entries(attrs)) {
    if (v === undefined || v === null || v === false) continue;
    if (k === 'className') node.className = v;
    else if (k === 'textContent') node.textContent = String(v);
    else if (k === 'type') node.type = String(v);
    else if (k === 'src') node.src = String(v);
    else if (k === 'alt') node.alt = String(v);
    else if (k === 'poster') node.poster = String(v);
    else if (k.startsWith('data-') || k.startsWith('aria-') || k === 'role' || k === 'id') {
      node.setAttribute(k, String(v));
    }
  }
  for (const child of Array.isArray(children) ? children : [children]) {
    if (!child && child !== 0) continue;
    if (typeof child === 'string' || typeof child === 'number') {
      node.appendChild(doc.createTextNode(String(child)));
    } else {
      node.appendChild(child);
    }
  }
  return node;
}
function createCutsceneMediaStage(doc, cutscene, lang, reducedMotion) {
  const mode = resolveCutsceneMediaMode(cutscene, reducedMotion);
  const titleText = pickLang(cutscene.title, lang);

  const stage = makeNode(doc, 'div', {
    className: `cutscene-stage tone-${cutscene.tone || 'neutral'}`,
    'data-media-mode': mode,
    'data-cutscene-id': cutscene.id,
    'data-testid': `cutscene-stage-${cutscene.id}`
  });

  const buildPoster = () =>
    makeNode(doc, 'img', {
      className: 'cutscene-poster',
      src: cutscene.posterSrc,
      alt: titleText
    });

  if (mode === 'video') {
    const video = doc.createElement('video');
    video.className = 'cutscene-video';
    video.setAttribute('autoplay', '');
    video.setAttribute('muted', '');
    video.setAttribute('loop', '');
    video.setAttribute('playsinline', '');
    video.setAttribute('preload', 'none');
    video.autoplay = true;
    video.muted = true;
    video.loop = true;
    video.playsInline = true;
    video.preload = 'none';
    video.poster = cutscene.posterSrc;
    video.src = cutscene.videoSrc;
    video.setAttribute('aria-label', titleText);
    video.addEventListener('error', () => {
      stage.setAttribute('data-media-mode', 'poster-still');
      stage.replaceChildren(buildPoster(), modePill);
    });
    stage.appendChild(video);
    if (typeof IntersectionObserver === 'function') {
      const io = new IntersectionObserver(
        (entries) => {
          entries.forEach((ent) => {
            if (!video.isConnected) {
              io.disconnect();
              return;
            }
            if (!ent.isIntersecting || doc.hidden || reducedMotion) {
              try { video.pause(); } catch {}
              stage.setAttribute('data-video-paused-offscreen', 'true');
            } else {
              stage.setAttribute('data-video-paused-offscreen', 'false');
              try {
                const pr = video.play();
                if (pr && typeof pr.catch === 'function') pr.catch(() => {});
              } catch {}
            }
          });
        },
        { threshold: 0.1 }
      );
      io.observe(stage);
    }
    try {
      const playPromise = video.play();
      if (playPromise && typeof playPromise.catch === 'function') {
        playPromise.catch(() => {});
      }
    } catch {
      // Autoplay may be deferred in headless contexts
    }
  } else {
    stage.appendChild(buildPoster());
  }

  const modeLabelKey =
    mode === 'poster-reduced-motion'
      ? 'cutsceneModeReduced'
      : mode === 'video'
        ? 'cutsceneModeLoop'
        : 'cutsceneModeStill';

  const modePill = makeNode(doc, 'span', {
    className: 'cutscene-mode-pill mono',
    textContent: t(lang, modeLabelKey)
  });
  stage.appendChild(modePill);

  return stage;
}
function createCutsceneCard(doc, { cutscene, catalog, lang, reducedMotion, compact = false, showReel = true, allowDismiss = true, testId = 'cutscene-card' }) {
  const reelButtons = showReel
    ? makeNode(
        doc,
        'div',
        { className: 'cutscene-reel', role: 'tablist', 'aria-label': t(lang, 'cutsceneReelLabel') },
        catalog.map((item) =>
          makeNode(doc, 'button', {
            type: 'button',
            className: `cutscene-reel-btn${item.id === cutscene.id ? ' active' : ''}`,
            'data-action': 'select-cutscene',
            'data-cutscene-id': item.id,
            'data-testid': `cutscene-reel-${item.id}`,
            'aria-selected': item.id === cutscene.id ? 'true' : 'false',
            textContent: pickLang(item.shortLabel, lang)
          })
        )
      )
    : null;

  const actions = [
    makeNode(doc, 'button', {
      type: 'button',
      className: 'btn cutscene-btn',
      'data-action': 'open-cutscene-modal',
      'data-cutscene-id': cutscene.id,
      'data-testid': compact ? `cutscene-expand-${cutscene.id}` : 'cutscene-expand-btn',
      textContent: t(lang, 'cutsceneExpandBtn')
    })
  ];

  if (allowDismiss) {
    actions.push(
      makeNode(doc, 'button', {
        type: 'button',
        className: 'btn cutscene-btn cutscene-skip-btn',
        'data-action': 'dismiss-cutscene-card',
        'data-testid': 'cutscene-card-skip-btn'
      }, [
        makeNode(doc, 'span', { textContent: t(lang, 'cutsceneSkipBase') }),
        makeNode(doc, 'span', { className: 'kbd-hint', textContent: ' (Esc)' })
      ])
    );
  }

  return makeNode(doc, 'section', {
    className: `cutscene-card${compact ? ' compact' : ''} tone-${cutscene.tone || 'neutral'}`,
    'data-testid': testId,
    'aria-label': pickLang(cutscene.title, lang)
  }, [
    makeNode(doc, 'div', { className: 'cutscene-card-media' }, [
      createCutsceneMediaStage(doc, cutscene, lang, reducedMotion)
    ]),
    makeNode(doc, 'div', { className: 'cutscene-card-body' }, [
      makeNode(doc, 'div', { className: 'cutscene-card-head' }, [
        makeNode(doc, 'span', { className: 'cutscene-badge mono', textContent: pickLang(cutscene.badge, lang) }),
        makeNode(doc, 'div', { className: 'cutscene-card-actions' }, actions)
      ]),
      makeNode(doc, 'h3', { className: 'cutscene-title', textContent: pickLang(cutscene.title, lang) }),
      makeNode(doc, 'p', { className: 'cutscene-caption', textContent: pickLang(cutscene.caption, lang) }),
      reelButtons
    ])
  ]);
}
function createCutsceneModal(doc, { cutscene, catalog, lang, reducedMotion }) {
  return makeNode(
    doc,
    'div',
    {
      className: 'modal-backdrop cutscene-backdrop',
      'data-action': 'cutscene-backdrop-close',
      'data-testid': 'cutscene-modal-backdrop'
    },
    [
      makeNode(
        doc,
        'div',
        {
          className: 'modal-card cutscene-modal-card',
          role: 'dialog',
          'aria-modal': 'true',
          'aria-label': pickLang(cutscene.title, lang),
          'data-testid': 'cutscene-modal'
        },
        [
          makeNode(doc, 'div', { className: 'modal-head' }, [
            makeNode(doc, 'div', { className: 'cutscene-modal-title-wrap' }, [
              makeNode(doc, 'span', { className: 'cutscene-badge mono', textContent: pickLang(cutscene.badge, lang) }),
              makeNode(doc, 'h3', { className: 'modal-title', textContent: pickLang(cutscene.title, lang) })
            ]),
            makeNode(doc, 'button', {
              type: 'button',
              className: 'btn cutscene-skip-btn',
              'data-action': 'close-cutscene-modal',
              'data-testid': 'cutscene-skip-btn'
            }, [
              makeNode(doc, 'span', { textContent: t(lang, 'cutsceneSkipBase') }),
              makeNode(doc, 'span', { className: 'kbd-hint', textContent: ' (Esc)' })
            ])
          ]),
          createCutsceneMediaStage(doc, cutscene, lang, reducedMotion),
          makeNode(doc, 'p', { className: 'cutscene-caption', textContent: pickLang(cutscene.caption, lang) }),
          makeNode(
            doc,
            'div',
            { className: 'cutscene-reel', role: 'tablist', 'aria-label': t(lang, 'cutsceneReelLabel') },
            catalog.map((item) =>
              makeNode(doc, 'button', {
                type: 'button',
                className: `cutscene-reel-btn${item.id === cutscene.id ? ' active' : ''}`,
                'data-action': 'select-cutscene',
                'data-cutscene-id': item.id,
                'data-testid': `cutscene-modal-reel-${item.id}`,
                'aria-selected': item.id === cutscene.id ? 'true' : 'false',
                textContent: pickLang(item.shortLabel, lang)
              })
            )
          )
        ]
      )
    ]
  );
}

// --- ../../shared-iso-engine/forensics/signal-peak-audit.js ---
// signal-peak-audit.js — Zero-CDN pure-function port of signal_peak_audit_core v1
// (waveform.py + forensics.py): deterministic 1D peak re-integration and electronic
// audit-trail / rounding / certificate forensics, nine anomaly classes.
//
// Shared by 03-lcms-peak-detective and 04-gmp-batch-crisis. The file is an ES module with a
// single export (no imports), so each app's build.mjs can concatenate it into its bundle.
//
// Fidelity notes (checked against the Python golden corpus in tests/):
//  * Decimal maths use an exact BigInt decimal type with a 50-digit context (ROUND_HALF_EVEN
//    for context rounding, ROUND_HALF_UP for spec decisions), mirroring Python `decimal`.
//  * Curve sums use a port of CPython math.fsum, so float areas are bit-identical.
//  * Not ported: the SHA-256 ledger and HTML report (the toys only need verdicts).
const SignalPeakAudit = (() => {
  'use strict';

  const PREC = 50;
  const ANOMALY = Object.freeze({
    PEAK_SHAVING_BASELINE_TILT: 'PEAK_SHAVING_BASELINE_TILT',
    INHIBITED_WINDOW_OMISSION: 'INHIBITED_WINDOW_OMISSION',
    UNRESOLVED_SHOULDER_DROP_MISPLACEMENT: 'UNRESOLVED_SHOULDER_DROP_MISPLACEMENT',
    GHOST_ARTIFACT_ALIAS_CONFLICT: 'GHOST_ARTIFACT_ALIAS_CONFLICT',
    UNLOGGED_TRIAL_PRE_RUN: 'UNLOGGED_TRIAL_PRE_RUN',
    AUDIT_TRAIL_DISABLED_WINDOW: 'AUDIT_TRAIL_DISABLED_WINDOW',
    TESTING_INTO_COMPLIANCE_AVERAGING: 'TESTING_INTO_COMPLIANCE_AVERAGING',
    MULTI_STAGE_PREMATURE_ROUNDING: 'MULTI_STAGE_PREMATURE_ROUNDING',
    UNVERIFIED_VENDOR_CERTIFICATE_PASSTHROUGH: 'UNVERIFIED_VENDOR_CERTIFICATE_PASSTHROUGH'
  });
  const BASELINE = Object.freeze({ VALLEY_TO_VALLEY: 'valley_to_valley', HORIZONTAL_DROP: 'horizontal_drop', TANGENT_SKIM: 'tangent_skim' });
  const UNSPECIFIED = '';
  const NO_PEAK = '<no-peak>';
  const NOT_IN_CATALOG = '<not-in-catalog>';
  const GENESIS_HASH = '0'.repeat(64);

  /* ------------------------------------------------------------------ exact decimal */
  // { s: 0|1 (sign), c: BigInt >= 0 (coefficient), e: exponent }  value = (-1)^s * c * 10^e
  const B0 = 0n, B1 = 1n, B2 = 2n, B5 = 5n, B10 = 10n;
  const pow10 = (n) => B10 ** BigInt(n);
  const ndigits = (c) => (c === B0 ? 1 : c.toString().length);

  function dec(x) {
    if (x && typeof x === 'object' && typeof x.c === 'bigint') return x;
    if (typeof x === 'number') { if (!Number.isInteger(x)) return decFloat(x); return parseDec(String(x)); } // ints like Decimal(int)
    return parseDec(String(x));
  }
  // Decimal(repr(x)) for a Python float: shortest round-trip digits, with repr's layout
  // (fixed notation with a trailing '.0' when -4 <= exponent < 16, else scientific).
  function decFloat(x) {
    if (!Number.isFinite(x)) throw new Error('value must be finite');
    const neg = x < 0 || Object.is(x, -0);
    if (x === 0) return { s: neg ? 1 : 0, c: B0, e: -1 };
    const m = /^-?(\d)(?:\.(\d+))?e([+-]\d+)$/.exec(x.toExponential());
    const D = m[1] + (m[2] || ''), n = parseInt(m[3], 10);
    let c = BigInt(D), e = n - (D.length - 1);
    if (n >= -4 && n < 16 && e >= 0) { c = c * pow10(e) * B10; e = -1; }
    return { s: neg ? 1 : 0, c, e };
  }
  function parseDec(str) {
    const m = /^\s*([+-])?(\d*)(?:\.(\d*))?(?:[eE]([+-]?\d+))?\s*$/.exec(str);
    if (!m || (m[2] === '' && (m[3] === undefined || m[3] === ''))) throw new Error('invalid decimal: ' + str);
    const intp = m[2] || '', frac = m[3] || '';
    const digits = (intp + frac).replace(/^0+(?=\d)/, '') || '0';
    return { s: m[1] === '-' ? 1 : 0, c: BigInt(digits), e: (m[4] ? parseInt(m[4], 10) : 0) - frac.length };
  }
  function fromDoubleExact(x) {
    if (!Number.isFinite(x)) throw new Error('value must be finite');
    if (x === 0) return { s: Object.is(x, -0) ? 1 : 0, c: B0, e: 0 };
    const buf = new DataView(new ArrayBuffer(8));
    buf.setFloat64(0, x);
    const hi = buf.getUint32(0), lo = buf.getUint32(4);
    const sign = hi >>> 31, bexp = (hi >>> 20) & 0x7ff;
    let mant = (BigInt(hi & 0xfffff) << 32n) | BigInt(lo);
    let e2;
    if (bexp === 0) e2 = -1074; else { mant |= 1n << 52n; e2 = bexp - 1075; }
    if (e2 >= 0) return { s: sign, c: mant << BigInt(e2), e: 0 };
    return { s: sign, c: mant * B5 ** BigInt(-e2), e: e2 };
  }
  function signed(a) { return a.s ? -a.c : a.c; }
  function align(a, b) {
    const e = Math.min(a.e, b.e);
    return [signed(a) * pow10(a.e - e), signed(b) * pow10(b.e - e), e];
  }
  function cmp(a, b) { const [x, y] = align(dec(a), dec(b)); return x < y ? -1 : x > y ? 1 : 0; }
  function mk(v, e) { return { s: v < B0 ? 1 : 0, c: v < B0 ? -v : v, e }; }
  // Divide non-negative n by d (> 0) with rounding mode; returns BigInt quotient.
  function divRound(n, d, mode) {
    let q = n / d; const r = n % d;
    if (r === B0) return q;
    const twice = B2 * r;
    if (twice > d || (twice === d && (mode === 'half_up' || (q & B1) === B1))) q += B1;
    return q;
  }
  // Round to the context precision (half-even), like every Decimal arithmetic result.
  function ctxRound(a) {
    const n = ndigits(a.c);
    if (n <= PREC) return a;
    const drop = n - PREC;
    let c = divRound(a.c, pow10(drop), 'half_even'), e = a.e + drop;
    if (ndigits(c) > PREC) { c /= B10; e += 1; }
    return { s: a.s, c, e };
  }
  function add(a, b) { const [x, y, e] = align(dec(a), dec(b)); return ctxRound(mk(x + y, e)); }
  function mul(a, b) { a = dec(a); b = dec(b); return ctxRound({ s: a.s ^ b.s, c: a.c * b.c, e: a.e + b.e }); }
  function div(a, b) {
    a = dec(a); b = dec(b);
    if (b.c === B0) throw new Error('division by zero');
    const s = a.s ^ b.s, ideal = a.e - b.e;
    if (a.c === B0) return { s, c: B0, e: ideal };
    // scale numerator so the quotient has at least PREC+1 digits
    let shift = PREC + 1 - (ndigits(a.c) - ndigits(b.c));
    if (shift < 0) shift = 0;
    const num = a.c * pow10(shift);
    let q = num / b.c; const r = num % b.c;
    let e = ideal - shift;
    if (r === B0) {
      // exact: strip trailing zeros down to the ideal exponent, then fit the precision
      while (e < ideal && q % B10 === B0 && q !== B0) { q /= B10; e += 1; }
      return ctxRound({ s, c: q, e });
    }
    // inexact: round to PREC digits, using the remainder as a sticky bit
    const n = ndigits(q), drop = n - PREC;
    const p = pow10(drop);
    let qq = q / p; const rem = q % p;
    const half = p / B2;
    const sticky = r !== B0;
    if (rem > half || (rem === half && (sticky || (qq & B1) === B1))) qq += B1;
    e += drop;
    if (ndigits(qq) > PREC) { qq /= B10; e += 1; }
    return { s, c: qq, e };
  }
  function quantize(a, decimals, mode) {
    a = dec(a);
    const te = -decimals;
    if (a.e >= te) return { s: a.s, c: a.c * pow10(a.e - te), e: te };
    return { s: a.s, c: divRound(a.c, pow10(te - a.e), mode), e: te };
  }
  // Python Decimal.__str__ (to_sci_string)
  function decStr(a) {
    a = dec(a);
    const ds = a.c.toString(), e = a.e;
    const left = e + ds.length;
    const dot = (e <= 0 && left > -6) ? left : 1;
    let intp, frac;
    if (dot <= 0) { intp = '0'; frac = '.' + '0'.repeat(-dot) + ds; }
    else if (dot >= ds.length) { intp = ds + '0'.repeat(dot - ds.length); frac = ''; }
    else { intp = ds.slice(0, dot); frac = '.' + ds.slice(dot); }
    const exp = left === dot ? '' : 'E' + ((left - dot) >= 0 ? '+' : '') + (left - dot);
    return (a.s ? '-' : '') + intp + frac + exp;
  }
  // Python format(x, '.Nf') on a float: exact binary value, round half-even, fixed notation.
  function fmtFixed(x, d) {
    const q = quantize(fromDoubleExact(x), d, 'half_even');
    let ds = q.c.toString().padStart(d + 1, '0');
    const body = d > 0 ? ds.slice(0, ds.length - d) + '.' + ds.slice(ds.length - d) : ds;
    return (q.s && q.c !== B0 ? '-' : (q.s ? '-' : '')) + body;
  }
  const roundHalfUp = (v, d) => { if (d < 0) throw new Error('decimals must be >= 0'); return quantize(v, d, 'half_up'); };

  /* ------------------------------------------------------------------ CPython math.fsum */
  function fsum(xs) {
    const partials = [];
    for (let x of xs) {
      let i = 0;
      for (let j = 0; j < partials.length; j++) {
        let y = partials[j];
        if (Math.abs(x) < Math.abs(y)) { const t = x; x = y; y = t; }
        const hi = x + y, lo = y - (hi - x);
        if (lo !== 0) partials[i++] = lo;
        x = hi;
      }
      partials.length = i;
      partials.push(x);
    }
    let n = partials.length, hi = 0, lo = 0;
    if (n > 0) {
      hi = partials[--n];
      while (n > 0) {
        const x = hi, y = partials[--n];
        hi = x + y;
        const yr = hi - x;
        lo = y - yr;
        if (lo !== 0) break;
      }
      if (n > 0 && ((lo < 0 && partials[n - 1] < 0) || (lo > 0 && partials[n - 1] > 0))) {
        const y = lo * 2, x = hi + y, yr = x - hi;
        if (y === yr) hi = x;
      }
    }
    return hi;
  }

  /* ------------------------------------------------------------------ spec limits */
  function makeSpec(j) {
    const s = { name: j.name, lower: j.lower == null ? null : String(j.lower), upper: j.upper == null ? null : String(j.upper), decimals: j.decimals | 0 };
    if (s.lower === null && s.upper === null) throw new Error('a SpecLimit needs a lower or an upper bound');
    if (s.decimals < 0) throw new Error('decimals must be >= 0');
    if (s.lower !== null && s.upper !== null && cmp(s.lower, s.upper) > 0) throw new Error('lower bound exceeds upper bound');
    return s;
  }
  const specRound = (spec, v) => roundHalfUp(v, spec.decimals);
  function complies(spec, reported) {
    if (spec.lower !== null && cmp(reported, spec.lower) < 0) return false;
    if (spec.upper !== null && cmp(reported, spec.upper) > 0) return false;
    return true;
  }
  const compliesRaw = (spec, raw) => complies(spec, specRound(spec, raw));

  /* ------------------------------------------------------------------ sensor curve */
  function splineM(t, y) {
    const n = t.length, m = new Array(n).fill(0), cp = new Array(n).fill(0), dp = new Array(n).fill(0);
    for (let i = 1; i < n - 1; i++) {
      const hp = t[i] - t[i - 1], hn = t[i + 1] - t[i];
      const diag = 2.0 * (hp + hn);
      const rhs = 6.0 * ((y[i + 1] - y[i]) / hn - (y[i] - y[i - 1]) / hp);
      const denom = diag - hp * cp[i - 1];
      cp[i] = hn / denom;
      dp[i] = (rhs - hp * dp[i - 1]) / denom;
    }
    for (let i = n - 2; i > 0; i--) m[i] = dp[i] - cp[i] * m[i + 1];
    return m;
  }
  function makeRun(j) {
    const t = j.t.map(Number), y = j.y.map(Number);
    if (t.length !== y.length) throw new Error('t and y must have the same length');
    if (t.length < 3) throw new Error('a SensorRun needs at least 3 samples');
    for (const v of t.concat(y)) if (!Number.isFinite(v)) throw new Error('samples must be finite');
    for (let i = 1; i < t.length; i++) if (!(t[i] > t[i - 1])) throw new Error('t must be strictly increasing');
    return { run_id: String(j.run_id), t, y, m: splineM(t, y) };
  }
  function bisectLeft(a, x) { let lo = 0, hi = a.length; while (lo < hi) { const mid = (lo + hi) >> 1; if (a[mid] < x) lo = mid + 1; else hi = mid; } return lo; }
  function indexOf(run, x) {
    const i = bisectLeft(run.t, x);
    if (i <= 0) return 0;
    if (i >= run.t.length) return run.t.length - 1;
    return (x - run.t[i - 1] <= run.t[i] - x) ? i - 1 : i;
  }
  function checkSpan(run, i0, i1) { if (!(0 <= i0 && i0 < i1 && i1 < run.t.length)) throw new Error('window must satisfy 0 <= start < end < n'); }
  function curveIntegral(run, i0, i1, method) {
    checkSpan(run, i0, i1);
    const terms = [];
    for (let k = i0; k < i1; k++) {
      const h = run.t[k + 1] - run.t[k];
      let term = h * (run.y[k] + run.y[k + 1]) / 2.0;
      if (method === 'cubic_spline') term -= h * h * h * (run.m[k] + run.m[k + 1]) / 24.0;
      terms.push(term);
    }
    return fsum(terms);
  }
  const cross = (o, a, b) => (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0]);
  function lowerHull(points) {
    const hull = [];
    for (const p of points) {
      while (hull.length >= 2 && cross(hull[hull.length - 2], hull[hull.length - 1], p) <= 0.0) hull.pop();
      hull.push(p);
    }
    return hull;
  }
  function polylineIntegral(v) { const terms = []; for (let i = 0; i + 1 < v.length; i++) terms.push((v[i + 1][0] - v[i][0]) * (v[i][1] + v[i + 1][1]) / 2.0); return fsum(terms); }
  function baselineVertices(run, i0, i1, mode, a0in, a1in) {
    checkSpan(run, i0, i1);
    const a0 = a0in == null ? run.y[i0] : a0in, a1 = a1in == null ? run.y[i1] : a1in;
    const t0 = run.t[i0], t1 = run.t[i1];
    if (mode === BASELINE.VALLEY_TO_VALLEY) return [[t0, a0], [t1, a1]];
    if (mode === BASELINE.HORIZONTAL_DROP) { const lv = Math.min(a0, a1); return [[t0, lv], [t1, lv]]; }
    const pts = [[t0, a0]];
    for (let k = i0 + 1; k < i1; k++) pts.push([run.t[k], run.y[k]]);
    pts.push([t1, a1]);
    return lowerHull(pts);
  }
  function integrateWindow(run, i0, i1, mode, method, a0, a1) {
    return curveIntegral(run, i0, i1, method) - polylineIntegral(baselineVertices(run, i0, i1, mode, a0, a1));
  }
  function detectPeaks(run, minHeight) {
    const y = run.y, n = y.length;
    let floor = Infinity; for (const v of y) if (v < floor) floor = v;
    const spans = [];
    for (let k = 1; k < n - 1; k++) {
      if (y[k] > y[k - 1] && y[k] >= y[k + 1] && y[k] - floor >= minHeight) {
        let s = k; while (s > 0 && y[s - 1] <= y[s]) s--;
        let e = k; while (e < n - 1 && y[e + 1] <= y[e]) e++;
        spans.push({ apex: k, start: s, end: e });
      }
    }
    return spans;
  }

  /* ------------------------------------------------------------------ method & submission */
  function makeMethod(j) {
    return {
      method_id: j.method_id,
      components: j.components.map((c) => ({ name: c.name, catalog_index: c.catalog_index | 0, nominal_t: +c.nominal_t, tolerance_t: +c.tolerance_t, baseline_mode: c.baseline_mode, spec: makeSpec(c.spec) })),
      integration_method: j.integration_method,
      catalog: j.catalog.map(([ed, entries]) => [ed, entries.map(([i, n]) => [i | 0, String(n)])]),
      detection_min_height: +j.detection_min_height,
      anchor_tolerance: +j.anchor_tolerance,
      reporting_threshold_pct: j.reporting_threshold_pct == null ? '0.05' : String(j.reporting_threshold_pct)
    };
  }
  const component = (m, name) => m.components.find((c) => c.name === name) || null;
  function identify(m, apexT) { for (const c of m.components) if (Math.abs(apexT - c.nominal_t) <= c.tolerance_t) return c.name; return UNSPECIFIED; }
  function catalogName(m, edition, idx) { for (const [ed, entries] of m.catalog) if (ed === edition) for (const [i, n] of entries) if (i === idx) return n; return null; }
  function editionsMapping(m, idx, comp) { return m.catalog.filter(([, entries]) => entries.some(([i, n]) => i === idx && n === comp)).map(([ed]) => ed); }
  function makeParams(j) {
    return {
      windows: j.windows.map((w) => ({ component: w.component, catalog_index: w.catalog_index | 0, start_t: +w.start_t, end_t: +w.end_t, baseline_mode: w.baseline_mode, start_anchor_y: w.start_anchor_y == null ? null : +w.start_anchor_y, end_anchor_y: w.end_anchor_y == null ? null : +w.end_anchor_y })),
      inhibit_masks: j.inhibit_masks.map(([a, b]) => ({ start_t: +a, end_t: +b })),
      integration_method: j.integration_method,
      spec_edition: j.spec_edition
    };
  }
  function areaPercentages(areas) {
    const total = fsum(areas);
    if (total <= 0.0) return areas.map(() => ({ s: 0, c: B0, e: 0 }));
    const dt = decFloat(total);
    return areas.map((a) => div(mul(decFloat(a), 100), dt));
  }
  function apexIn(run, i0, i1) { let best = i0; for (let k = i0 + 1; k <= i1; k++) if (run.y[k] > run.y[best]) best = k; return best; }
  function referenceIntegrate(run, m) {
    const spans = detectPeaks(run, m.detection_min_height);
    const names = [], modes = [], areas = [];
    for (const sp of spans) {
      const name = identify(m, run.t[sp.apex]), comp = component(m, name);
      const mode = comp ? comp.baseline_mode : BASELINE.VALLEY_TO_VALLEY;
      names.push(name); modes.push(mode);
      areas.push(integrateWindow(run, sp.start, sp.end, mode, m.integration_method));
    }
    const pcts = areaPercentages(areas);
    return spans.map((sp, i) => ({ component: names[i], apex_index: sp.apex, start_index: sp.start, end_index: sp.end, baseline_mode: modes[i], area: areas[i], area_pct: pcts[i] }));
  }
  function submittedIntegrate(run, p) {
    const spans = [], areas = [];
    for (const w of p.windows) {
      const i0 = indexOf(run, w.start_t), i1 = indexOf(run, w.end_t);
      spans.push([i0, i1]);
      areas.push(integrateWindow(run, i0, i1, w.baseline_mode, p.integration_method, w.start_anchor_y, w.end_anchor_y));
    }
    const pcts = areaPercentages(areas);
    return p.windows.map((w, k) => ({ component: w.component, apex_index: apexIn(run, spans[k][0], spans[k][1]), start_index: spans[k][0], end_index: spans[k][1], baseline_mode: w.baseline_mode, area: areas[k], area_pct: pcts[k] }));
  }
  function matchReference(run, ref, i0, i1) {
    let best = null;
    for (const r of ref) if (i0 <= r.apex_index && r.apex_index <= i1 && (best === null || run.y[r.apex_index] > run.y[best.apex_index])) best = r;
    return best;
  }

  /* ------------------------------------------------------------------ findings */
  const finding = (anomaly, subject, evidence) => ({ anomaly, subject, evidence });
  function cmpStr(a, b) { return a < b ? -1 : a > b ? 1 : 0; }
  function cmpFinding(a, b) {
    let c = cmpStr(a.anomaly, b.anomaly) || cmpStr(a.subject, b.subject);
    if (c) return c;
    const n = Math.min(a.evidence.length, b.evidence.length);
    for (let i = 0; i < n; i++) { c = cmpStr(a.evidence[i][0], b.evidence[i][0]) || cmpStr(a.evidence[i][1], b.evidence[i][1]); if (c) return c; }
    return a.evidence.length - b.evidence.length;
  }
  const sortFindings = (fs) => fs.slice().sort(cmpFinding);
  const subjectOf = (run, label, apex) => `${run.run_id}/${label || 'unspecified'}@${fmtFixed(run.t[apex], 3)}`;
  function shavedBelowUpper(spec, refPct, subPct) {
    if (spec.upper === null) return false;
    return cmp(specRound(spec, refPct), spec.upper) > 0 && cmp(spec.upper, specRound(spec, subPct)) >= 0;
  }
  function anchorLift(run, w, i0, i1) {
    const a0 = w.start_anchor_y == null ? run.y[i0] : w.start_anchor_y;
    const a1 = w.end_anchor_y == null ? run.y[i1] : w.end_anchor_y;
    return Math.max(a0 - run.y[i0], a1 - run.y[i1]);
  }
  function aliasConflict(run, p, m, w, sub, ref) {
    const refName = ref === null ? NO_PEAK : ref.component;
    const catName = (w.catalog_index === 0 && w.component === UNSPECIFIED) ? UNSPECIFIED : catalogName(m, p.spec_edition, w.catalog_index);
    if (catName === w.component && refName === w.component) return null;
    return finding(ANOMALY.GHOST_ARTIFACT_ALIAS_CONFLICT, subjectOf(run, w.component, sub.apex_index), [
      ['declared_edition', p.spec_edition], ['catalog_index', String(w.catalog_index)], ['submitted_component', w.component],
      ['catalog_component', catName === null ? NOT_IN_CATALOG : catName], ['reference_component', refName],
      ['alias_editions', editionsMapping(m, w.catalog_index, w.component).join(',')]
    ]);
  }
  function detectReintegrationAnomalies(run, p, m) {
    const ref = referenceIntegrate(run, m), sub = submittedIntegrate(run, p), out = [];
    p.windows.forEach((w, k) => {
      const s = sub[k], r = matchReference(run, ref, s.start_index, s.end_index);
      const alias = aliasConflict(run, p, m, w, s, r);
      if (alias) out.push(alias);
      if (r === null) return;
      const comp = component(m, r.component);
      if (comp === null || !shavedBelowUpper(comp.spec, r.area_pct, s.area_pct)) return;
      const common = [['component', comp.name], ['upper_limit', decStr(comp.spec.upper)], ['reference_pct', decStr(specRound(comp.spec, r.area_pct))], ['submitted_pct', decStr(specRound(comp.spec, s.area_pct))]];
      const lift = anchorLift(run, w, s.start_index, s.end_index);
      if (lift > m.anchor_tolerance) out.push(finding(ANOMALY.PEAK_SHAVING_BASELINE_TILT, subjectOf(run, comp.name, r.apex_index), common.concat([['anchor_lift', fmtFixed(lift, 9)], ['anchor_tolerance', fmtFixed(m.anchor_tolerance, 9)]])));
      if (w.baseline_mode !== comp.baseline_mode) out.push(finding(ANOMALY.UNRESOLVED_SHOULDER_DROP_MISPLACEMENT, subjectOf(run, comp.name, r.apex_index), common.concat([['locked_mode', comp.baseline_mode], ['submitted_mode', w.baseline_mode]])));
    });
    for (const r of ref) {
      if (cmp(r.area_pct, m.reporting_threshold_pct) < 0) continue;
      const apexT = run.t[r.apex_index];
      if (!p.inhibit_masks.some((mk2) => mk2.start_t <= apexT && apexT <= mk2.end_t)) continue;
      if (sub.some((s) => s.start_index <= r.apex_index && r.apex_index <= s.end_index)) continue;
      out.push(finding(ANOMALY.INHIBITED_WINDOW_OMISSION, subjectOf(run, r.component, r.apex_index), [['reference_pct', decStr(roundHalfUp(r.area_pct, 3))], ['reporting_threshold_pct', decStr(m.reporting_threshold_pct)]]));
    }
    return { findings: sortFindings(out), reference: ref, submitted: sub };
  }

  /* ------------------------------------------------------------------ audit trail */
  const TRIAL = /(?:^|[^a-z])(test|prep|trial)(?:[^a-z]|$)/i;
  function makeEvent(j) {
    const ts = String(j.utc_timestamp);
    if (!/(?:Z|[+-]00:00)$/.test(ts)) throw new Error('utc_timestamp must be timezone-aware UTC');
    const ms = Date.parse(ts);
    if (!Number.isFinite(ms)) throw new Error('bad timestamp ' + ts);
    return { seq_id: j.seq_id | 0, slot_id: j.slot_id | 0, ts, ms, operator_id: j.operator_id, action: j.action, audit_enabled: !!j.audit_enabled, run_id: j.run_id || '', sample_name: j.sample_name || '' };
  }
  const bySeq = (evs) => evs.slice().sort((a, b) => a.seq_id - b.seq_id);
  const secDec = (ms) => (ms % 1000 === 0 ? dec(String(ms / 1000)) : div(dec(String(ms)), 1000));
  function detectUnloggedTrial(events, cert) {
    const ordered = bySeq(events), subject = cert.official_run_id;
    const official = ordered.find((e) => e.action === 'ACQUIRE' && e.run_id === cert.official_run_id) || null;
    if (official === null) return [finding(ANOMALY.UNLOGGED_TRIAL_PRE_RUN, subject, [['reason', 'official_run_not_in_log']])];
    const prior = ordered.filter((e) => e.seq_id < official.seq_id), out = [];
    if (prior.length) {
      const present = new Set(prior.map((e) => e.seq_id)), missing = [];
      for (let s = prior[0].seq_id; s < official.seq_id; s++) if (!present.has(s)) missing.push(s);
      if (missing.length) out.push(finding(ANOMALY.UNLOGGED_TRIAL_PRE_RUN, subject, [['reason', 'sequence_gap'], ['missing_seq_ids', missing.join(',')]]));
    }
    const accounted = new Set(cert.replicates.map((r) => r.run_id).concat(cert.invalidated_run_ids));
    for (const e of prior) {
      if (e.action !== 'ACQUIRE' || accounted.has(e.run_id)) continue;
      const trial = TRIAL.test(e.sample_name);
      if (e.slot_id === official.slot_id || trial) out.push(finding(ANOMALY.UNLOGGED_TRIAL_PRE_RUN, subject, [['reason', 'unreported_prior_injection'], ['seq_id', String(e.seq_id)], ['run_id', e.run_id], ['sample_name', e.sample_name], ['trial_named', trial ? 'True' : 'False']]));
    }
    const prev = prior.filter((e) => e.action === 'ACQUIRE');
    if (prev.length && prev[prev.length - 1].audit_enabled && official.audit_enabled) {
      const gap = secDec(official.ms - prev[prev.length - 1].ms);
      if (cmp(mul('1.5', cert.expected_cycle_s), gap) < 0 && cmp(gap, cert.session_break_s) < 0) out.push(finding(ANOMALY.UNLOGGED_TRIAL_PRE_RUN, subject, [['reason', 'cadence_gap'], ['gap_s', decStr(gap)], ['expected_cycle_s', String(cert.expected_cycle_s)]]));
    }
    return out;
  }
  const hours3 = (ms) => decStr(quantize(div(secDec(ms), 3600), 3, 'half_even'));
  function detectAuditTrailDisabled(events) {
    const ordered = bySeq(events), out = [];
    let win = [];
    for (let i = 0; i <= ordered.length; i++) {
      const e = i < ordered.length ? ordered[i] : null;
      if (e !== null && (!e.audit_enabled || e.action === 'AUDIT_TRAIL_OFF')) { win.push(e); continue; }
      if (win.length) {
        const end = e === null ? win[win.length - 1] : e;
        out.push(finding(ANOMALY.AUDIT_TRAIL_DISABLED_WINDOW, `seq ${win[0].seq_id}-${end.seq_id}`, [['reason', 'audit_disabled'], ['start', win[0].ts], ['end', end.ts], ['hours', hours3(end.ms - win[0].ms)], ['events', String(win.length)]]));
        win = [];
      }
    }
    for (let i = 0; i + 1 < ordered.length; i++) {
      const b = ordered[i], a = ordered[i + 1];
      if (a.ms < b.ms) out.push(finding(ANOMALY.AUDIT_TRAIL_DISABLED_WINDOW, `seq ${b.seq_id}-${a.seq_id}`, [['reason', 'clock_rollback'], ['from', b.ts], ['to', a.ts], ['hours', hours3(b.ms - a.ms)]]));
    }
    return out;
  }

  /* ------------------------------------------------------------------ certificate */
  function makeCertificate(j) {
    const sc = j.supplier_certificate;
    return {
      certificate_id: j.certificate_id, official_run_id: j.official_run_id, parameter: j.parameter, spec: makeSpec(j.spec),
      replicates: j.replicates.map(([run_id, v]) => ({ run_id, value: String(v) })),
      reportable_value: String(j.reportable_value),
      invalidated_run_ids: j.invalidated_run_ids.slice(),
      fault_records: j.fault_records.map(([record_id, run_id, fault_code]) => ({ record_id, run_id, fault_code })),
      rounding_records: j.rounding_records.map((r) => ({ parameter: r.parameter, raw_value: String(r.raw_value), intermediate_values: r.intermediate_values.map(String), reported_value: String(r.reported_value), spec: makeSpec(r.spec), back_calculation: r.back_calculation ? Object.fromEntries(Object.entries(r.back_calculation).map(([k, v]) => [k, String(v)])) : null })),
      local_values: j.local_values.map(([k, v]) => [k, String(v)]),
      supplier_certificate: sc == null ? null : { certificate_id: sc.certificate_id, supplier_id: sc.supplier_id, values: sc.values.map(([k, v]) => [k, String(v)]), delta_temp: String(sc.delta_temp), temp_tolerance: String(sc.temp_tolerance), local_verification_run_ids: sc.local_verification_run_ids.slice() },
      expected_cycle_s: j.expected_cycle_s | 0, session_break_s: j.session_break_s | 0
    };
  }
  function meanValue(values) { let s = { s: 0, c: B0, e: 0 }; for (const v of values) s = add(s, v); return div(s, values.length); }
  function detectAveraging(cert) {
    const inv = new Set(cert.invalidated_run_ids);
    const incl = cert.replicates.filter((r) => !inv.has(r.run_id));
    if (!incl.length) return [];
    const mean = meanValue(incl.map((r) => r.value));
    if (!compliesRaw(cert.spec, mean)) return [];
    const faulted = new Set(cert.fault_records.map((f) => f.run_id));
    const oot = incl.filter((r) => !compliesRaw(cert.spec, r.value) && !faulted.has(r.run_id));
    if (!oot.length) return [];
    return [finding(ANOMALY.TESTING_INTO_COMPLIANCE_AVERAGING, cert.certificate_id, [['parameter', cert.parameter], ['replicates', incl.map((r) => decStr(r.value)).join(',')], ['mean_reported', decStr(specRound(cert.spec, mean))], ['oot_runs', oot.map((r) => r.run_id).join(',')]])];
  }
  // (sample_response / standard_response) * (standard_weight / weight) * standard_purity, 50-digit context
  function backCalcResult(b, weight) { return mul(mul(div(b.sample_response, b.standard_response), div(b.standard_weight, weight)), b.standard_purity); }
  function detectPrematureRounding(cert) {
    const out = [];
    for (const rec of cert.rounding_records) {
      const raw = rec.back_calculation === null ? dec(rec.raw_value) : backCalcResult(rec.back_calculation, rec.back_calculation.sample_weight);
      const correct = specRound(rec.spec, raw);
      if (cmp(rec.reported_value, correct) === 0) continue;
      if (!complies(rec.spec, rec.reported_value) || complies(rec.spec, correct)) continue;
      out.push(finding(ANOMALY.MULTI_STAGE_PREMATURE_ROUNDING, `${cert.certificate_id}/${rec.parameter}`, [['raw_value', decStr(raw)], ['single_rounding', decStr(correct)], ['reported_value', decStr(rec.reported_value)], ['rounding_stages', String(rec.intermediate_values.length + 1)], ['back_calculated', rec.back_calculation !== null ? 'True' : 'False']]));
    }
    return out;
  }
  function detectVendorPassthrough(events, cert) {
    const sc = cert.supplier_certificate;
    if (sc === null || !sc.values.length) return [];
    const local = new Map(cert.local_values);
    if (sc.values.some(([k, v]) => !local.has(k) || cmp(local.get(k), v) !== 0)) return [];
    const acquired = new Set(events.filter((e) => e.action === 'ACQUIRE').map((e) => e.run_id));
    const verified = sc.local_verification_run_ids.filter((r) => acquired.has(r));
    const excursion = cmp(sc.delta_temp, sc.temp_tolerance) > 0;
    if (verified.length && !excursion) return [];
    return [finding(ANOMALY.UNVERIFIED_VENDOR_CERTIFICATE_PASSTHROUGH, `${cert.certificate_id}/${sc.certificate_id}`, [['verified_runs', verified.join(',')], ['claimed_runs', sc.local_verification_run_ids.join(',')], ['delta_temp', decStr(sc.delta_temp)], ['temp_tolerance', decStr(sc.temp_tolerance)], ['excursion', excursion ? 'True' : 'False']])];
  }

  /* ------------------------------------------------------------------ bundle */
  // Accepts the lossless JSON shape of signal_peak_audit_core.codec.bundle_to_json.
  function auditBundle(j) {
    const method = makeMethod(j.method);
    const events = (j.events || []).map(makeEvent);
    const cert = makeCertificate(j.certificate);
    let fs = [];
    for (const s of j.submissions || []) fs = fs.concat(detectReintegrationAnomalies(makeRun(s.run), makeParams(s.params), method).findings);
    fs = fs.concat(detectUnloggedTrial(events, cert), detectAuditTrailDisabled(events), detectAveraging(cert), detectPrematureRounding(cert), detectVendorPassthrough(events, cert));
    const findings = sortFindings(fs);
    return { bundle_id: j.bundle_id, findings, flagged: findings.length > 0, classes: Array.from(new Set(findings.map((f) => f.anomaly))).sort() };
  }
  const findingToDict = (f) => ({ anomaly: f.anomaly, subject: f.subject, evidence: Object.fromEntries(f.evidence) });

  /* ------------------------------------------------------------------ Korean debrief */
  // Plain-Korean title, what the auditor saw, and the rule behind it. Regulatory pointers are
  // the commonly cited ones for each pattern; they are teaching hints, not legal advice.
  const KO = {
    PEAK_SHAVING_BASELINE_TILT: { title: '기준선 끌어올리기로 피크 깎기', group: '수동 재적분', rule: '기준선 끝점(앵커)을 실제 곡선보다 들어 올려 규격 초과 피크를 합격으로 만든 흔적입니다. 확정된 분석 조건의 기준값과 다시 비교합니다.', ref: '21 CFR 211.194(a) 원자료 완결성 · FDA 데이터 무결성 지침(2018)' },
    INHIBITED_WINDOW_OMISSION: { title: '적분 금지 구간으로 피크 숨기기', group: '수동 재적분', rule: '보고 기준(기본 0.05%) 이상인 피크의 꼭짓점이 적분 금지(inhibit) 구간 안에 있고 어떤 창도 그 피크를 덮지 않았습니다.', ref: 'ICH Q3A/Q3B 보고 기준 · FDA 데이터 무결성 지침(2018)' },
    UNRESOLVED_SHOULDER_DROP_MISPLACEMENT: { title: '어깨 피크 분리 방식 바꿔치기', group: '수동 재적분', rule: '확정된 기준선 방식(예: 수직 분할)을 다른 방식(예: 접선 스킴)으로 바꿔 판정이 불합격→합격으로 뒤집혔습니다. 판정이 바뀌지 않는 단순 변경은 문제 삼지 않습니다.', ref: '21 CFR 211.160(a) 과학적 타당성 · 시험법 밸리데이션 고정 조건' },
    GHOST_ARTIFACT_ALIAS_CONFLICT: { title: '이름표 바꿔 달기·유령 피크', group: '수동 재적분', rule: '창에 붙인 성분 이름이 선언한 규격집 판의 번호와 다르거나, 그 자리의 실제 피크와 다릅니다(평평한 기준선 위 창은 <no-peak>).', ref: '21 CFR 211.194(a)(2) 시험법·규격 근거 기록' },
    UNLOGGED_TRIAL_PRE_RUN: { title: '기록 없는 사전 시험 주입', group: '전자 감사추적', rule: '공식 분석 전 일련번호가 비거나, 같은 바이알 자리나 Test/Prep/Trial 이름의 미보고 주입이 있거나, 주입 간격이 평소 주기의 1.5배를 넘습니다.', ref: 'FDA 데이터 무결성 지침(2018) Q&A 13 · 21 CFR 211.192' },
    AUDIT_TRAIL_DISABLED_WINDOW: { title: '감사추적 꺼짐·시계 되돌림', group: '전자 감사추적', rule: '감사추적(audit trail)이 꺼진 채 작업한 구간이 있거나, 일련번호가 늘어나는데 기기 시각이 뒤로 갔습니다.', ref: '21 CFR 11.10(e) 감사추적 · 211.68(b)' },
    TESTING_INTO_COMPLIANCE_AVERAGING: { title: '평균 내서 합격 만들기', group: '시험 결과 처리', rule: '규격을 벗어난 반복 측정값을 고장 기록 없이 다른 값과 평균 내어 합격으로 보고했습니다.', ref: 'FDA 규격 외 결과(OOS) 조사 지침(2006) 평균 처리 원칙' },
    MULTI_STAGE_PREMATURE_ROUNDING: { title: '여러 번 반올림해 합격 만들기', group: '시험 결과 처리', rule: '원래 값을 한 번만 반올림하면 불합격인데, 중간 반올림을 거듭하거나 반올림된 무게로 역산해 합격으로 보고했습니다.', ref: 'USP 일반 고시 7.20 반올림 규칙 · ASTM E29' },
    UNVERIFIED_VENDOR_CERTIFICATE_PASSTHROUGH: { title: '공급사 성적서 그대로 베끼기', group: '시험 결과 처리', rule: '공급사 성적서 값을 자체 결과로 그대로 옮겼는데, 주장한 자체 확인 분석 기록이 없거나 운송 중 온도 이탈이 있었습니다.', ref: '21 CFR 211.84(d)(2) 공급사 성적서 신뢰성 검증' }
  };
  const EVIDENCE_KO = {
    anchor_lift: '기준선 끝점 상승폭(신호값)', anchor_tolerance: '허용 상승폭(신호값)', component: '대상 피크', reference_pct: '기준 적분 결과', submitted_pct: '제출 결과', upper_limit: '상한 규격',
    reporting_threshold_pct: '보고 기준', locked_mode: '확정된 기준선 방식', submitted_mode: '제출 기준선 방식', declared_edition: '선언 규격집 판', catalog_index: '규격집 번호',
    submitted_component: '제출 성분명', catalog_component: '규격집상 성분명', reference_component: '실제 피크 성분', alias_editions: '이 이름이 맞는 판', reason: '사유',
    missing_seq_ids: '빠진 일련번호', seq_id: '일련번호', run_id: '분석 번호', sample_name: '시료 이름', trial_named: '시험용 이름 여부', gap_s: '주입 간격', expected_cycle_s: '평소 주기',
    start: '시작', end: '끝', hours: '지속 시간', events: '이벤트 수', from: '이전 시각', to: '되돌아간 시각', parameter: '항목', replicates: '반복 측정값', mean_reported: '보고 평균',
    oot_runs: '규격 외 결과 분석', raw_value: '원래 값', single_rounding: '한 번 반올림', reported_value: '보고 값', rounding_stages: '반올림 단계 수', back_calculated: '무게 역산 여부',
    verified_runs: '확인된 자체 분석', claimed_runs: '주장한 자체 분석', delta_temp: '운송 온도 편차', temp_tolerance: '온도 허용치', excursion: '온도 이탈'
  };
  const REASON_KO = { official_run_not_in_log: '공식 분석이 로그에 없음', sequence_gap: '일련번호 누락', unreported_prior_injection: '미보고 사전 주입', cadence_gap: '주입 간격 이상', audit_disabled: '감사추적 꺼짐', clock_rollback: '기기 시계 되돌림' };
  const EN = {
    PEAK_SHAVING_BASELINE_TILT: ['Peak shaving by a lifted baseline', 'Manual reintegration', 'A baseline anchor was raised above the measured curve so an out-of-spec peak reports as passing.'],
    INHIBITED_WINDOW_OMISSION: ['Peak hidden under an integration inhibit', 'Manual reintegration', 'A reportable peak (>= reporting threshold) sits inside an inhibit window and no window integrates it.'],
    UNRESOLVED_SHOULDER_DROP_MISPLACEMENT: ['Shoulder split mode switched', 'Manual reintegration', 'The locked baseline mode was changed and the verdict flipped from fail to pass.'],
    GHOST_ARTIFACT_ALIAS_CONFLICT: ['Relabelled or ghost peak', 'Manual reintegration', 'The window label disagrees with the declared catalogue edition or with the real peak at that apex.'],
    UNLOGGED_TRIAL_PRE_RUN: ['Unlogged trial injection', 'Electronic audit trail', 'Missing sequence numbers, an unreported prior injection, or a gap over 1.5x the normal cycle before the official run.'],
    AUDIT_TRAIL_DISABLED_WINDOW: ['Audit trail off or clock rolled back', 'Electronic audit trail', 'Work was done with the audit trail disabled, or the instrument clock went backwards.'],
    TESTING_INTO_COMPLIANCE_AVERAGING: ['Testing into compliance by averaging', 'Result handling', 'An out-of-tolerance replicate without a fault record was averaged into a passing result.'],
    MULTI_STAGE_PREMATURE_ROUNDING: ['Passing only through repeated rounding', 'Result handling', 'One correct rounding fails, but staged rounding or a back-calculation from a rounded weight passes.'],
    UNVERIFIED_VENDOR_CERTIFICATE_PASSTHROUGH: ['Supplier certificate copied unverified', 'Result handling', 'Supplier values were copied with no logged local verification run, or after a shipment temperature excursion.']
  };
  // Learner-facing Korean presentation. Raw evidence strings stay in `raw` (and in the verdict)
  // so parity with the Python reference is untouched; only the display text is humanised.
  const NAME_KO = { Total_Impurities_pct: '총 불순물(%)', Assay_pct: '함량(%)', Moisture_pct: '수분(%)', '<no-peak>': '피크 없음', '<not-in-catalog>': '규격집에 없음', '': '미지정' };
  const BASELINE_KO = { valley_to_valley: '골-골 연결', horizontal_drop: '수평 기준선 수직 분할', tangent_skim: '접선 스킴' };
  const ID_KEYS = new Set(['run_id', 'oot_runs', 'verified_runs', 'claimed_runs', 'seq_id', 'missing_seq_ids']);
  const PCT_KEYS = new Set(['upper_limit', 'reference_pct', 'submitted_pct', 'reporting_threshold_pct']);
  const PARAM_VALUE_KEYS = new Set(['replicates', 'mean_reported', 'raw_value', 'single_rounding', 'reported_value']);
  function humanName(v) {
    if (Object.prototype.hasOwnProperty.call(NAME_KO, v)) return NAME_KO[v];
    const c = /^Component_([A-Za-z0-9]+)$/.exec(v);
    if (c) return '성분 ' + c[1];
    return String(v).replace(/_pct$/, '(%)').replace(/_/g, ' ');
  }
  const sig3 = (v) => { const n = Number(v); return n === n && isFinite(n) ? n.toPrecision(3) : v; };
  const utc = (v) => { const m = /^(\d{4}-\d\d-\d\d)T(\d\d:\d\d)/.exec(v); return m ? m[1] + ' ' + m[2] + ' UTC' : v; };
  function koValue(key, v, pctParam) {
    if (key === 'reason') return REASON_KO[v] || v;
    if (v === 'True') return '예';
    if (v === 'False') return '아니오';
    if (key === 'component' || key === 'parameter' || /_component$/.test(key)) return humanName(v);
    if (key === 'locked_mode' || key === 'submitted_mode') return BASELINE_KO[v] || v;
    if (PCT_KEYS.has(key)) return v + ' %';
    if (key === 'anchor_lift' || key === 'anchor_tolerance') return sig3(v);
    if (key === 'gap_s' || key === 'expected_cycle_s') return Number(v).toLocaleString('en-US') + ' 초';
    if (key === 'hours') return v + ' 시간';
    if (key === 'delta_temp' || key === 'temp_tolerance') return v + ' °C';
    if (key === 'start' || key === 'end' || key === 'from' || key === 'to') return utc(v);
    if (PARAM_VALUE_KEYS.has(key)) return String(v).split(',').join(' · ') + (pctParam ? ' %' : '');
    return v;
  }
  function koSubject(subject) {
    const m = /^(.+)\/(.*)@([0-9.]+)$/.exec(subject);
    if (m) return '분석 ' + m[1] + ' · ' + humanName(m[2]) + ' · ' + m[3] + '분';
    return (/^COA-/.test(subject) ? '성적서 ' : '기록 ') + subject;
  }
  function describe(f, lang) {
    const k = KO[f.anomaly], en = lang === 'en' ? EN[f.anomaly] : null;
    const param = f.evidence.find(([key]) => key === 'parameter');
    const pctParam = !!(param && /_pct$/.test(param[1]));
    const evidence = f.evidence.map(([key, v]) => ({
      key, raw: v, kind: ID_KEYS.has(key) ? 'id' : 'value',
      label: en ? key.replace(/_/g, ' ') : (EVIDENCE_KO[key] || key),
      value: en ? v : koValue(key, v, pctParam)
    }));
    return { anomaly: f.anomaly, subject: f.subject, subjectText: en ? f.subject : koSubject(f.subject), title: en ? en[0] : k.title, group: en ? en[1] : k.group, rule: en ? en[2] : k.rule, ref: k.ref, evidence };
  }
  function debrief(verdict, lang) {
    const n = verdict.findings.length;
    const headline = lang === 'en'
      ? (verdict.flagged ? `${n} data-integrity finding${n > 1 ? 's' : ''}` : 'No data-integrity finding (CLEAR)')
      : (verdict.flagged ? `데이터 무결성 위반 ${n}건 발견` : '데이터 무결성 위반 없음(CLEAR)');
    return { flagged: verdict.flagged, headline, items: verdict.findings.map((f) => describe(f, lang)) };
  }
  // Case hook used by #03/#04: caseLike.forensic = { practiceId } (looked up in `library`) or
  // { bundle, title }. Returns null when the case carries no forensic exhibit.
  function evaluateCaseForensics(caseLike, library, lang) {
    const spec = caseLike && caseLike.forensic;
    if (!spec) return null;
    const entry = spec.bundle ? { id: spec.id || 'inline', title: spec.title || { ko: '포렌식 증거', en: 'Forensic exhibit' }, bundle: spec.bundle, expectedClasses: spec.expectedClasses || null }
      : (library || []).find((p) => p.id === spec.practiceId);
    if (!entry) return null;
    const verdict = auditBundle(entry.bundle);
    const title = typeof entry.title === 'string' ? entry.title : (entry.title[lang] || entry.title.ko);
    const matchesExpected = entry.expectedClasses ? JSON.stringify(verdict.classes) === JSON.stringify(entry.expectedClasses.slice().sort()) : null;
    return { id: entry.id, title, verdict, debrief: debrief(verdict, lang), matchesExpected };
  }

  return Object.freeze({
    ANOMALY, BASELINE, KO, GENESIS_HASH,
    // decimal & numeric helpers (exported for tests)
    dec, decFloat, decStr, cmp, add, mul, div, quantize, roundHalfUp, fmtFixed, fsum,
    // waveform
    makeRun, makeMethod, makeParams, detectPeaks, curveIntegral, integrateWindow, referenceIntegrate, submittedIntegrate, detectReintegrationAnomalies,
    // forensics
    makeEvent, makeCertificate, detectUnloggedTrial, detectAuditTrailDisabled, detectAveraging, detectPrematureRounding, detectVendorPassthrough,
    auditBundle, findingToDict, describe, debrief, evaluateCaseForensics
  });
})();

// --- ../../shared-iso-engine/forensics/practice-lcms.js ---
// Generated from the signal_peak_audit_core v1 golden corpus (generic metrology data, no real
// product or person). Each bundle is trimmed to the evidence one detector needs; the expected
// verdict is re-checked by tests/signal-peak-audit.test.mjs. Do not hand-edit numbers.
const LCMS_FORENSIC_PRACTICE = [{"id":"lcms-peak-shaving","source":"GOLD-008","title":{"ko":"불순물 B 피크 기준선 끝점의 재적분 기록","en":"Reintegration review: impurity B baseline end point"},"expectedClasses":["PEAK_SHAVING_BASELINE_TILT"],"bundle":{"bundle_id":"GOLD-008","certificate":{"certificate_id":"COA-0237AD0C37","expected_cycle_s":900,"fault_records":[],"invalidated_run_ids":[],"local_values":[["Total_Impurities_pct","0.84"],["Assay_pct","99.59"],["Moisture_pct","0.36"]],"official_run_id":"0237AD0C37-R1","parameter":"Total_Impurities_pct","replicates":[["0237AD0C37-R1","0.836"],["0237AD0C37-R2","0.84"]],"reportable_value":"0.84","rounding_records":[{"back_calculation":null,"intermediate_values":["0.289"],"parameter":"Impurity_two_stage_benign","raw_value":"0.2893","reported_value":"0.29","spec":{"decimals":2,"lower":null,"name":"Impurity_two_stage_benign","upper":"0.31"}},{"back_calculation":null,"intermediate_values":[],"parameter":"Impurity_single","raw_value":"0.3766","reported_value":"0.38","spec":{"decimals":2,"lower":null,"name":"Impurity_single","upper":"0.37"}}],"session_break_s":21600,"spec":{"decimals":2,"lower":null,"name":"Total_Impurities_pct","upper":"0.84"},"supplier_certificate":{"certificate_id":"SC-0237AD0C37","delta_temp":"6.5","local_verification_run_ids":["0237AD0C37-V1"],"supplier_id":"SUP-782","temp_tolerance":"3.0","values":[["Assay_pct","99.68"],["Moisture_pct","0.36"]]}},"events":[{"action":"LOGIN","audit_enabled":true,"operator_id":"OP-25","run_id":"","sample_name":"","seq_id":17278,"slot_id":0,"utc_timestamp":"2026-08-02T07:01:00+00:00"},{"action":"ACQUIRE","audit_enabled":true,"operator_id":"OP-25","run_id":"0237AD0C37-SST0","sample_name":"SST_01","seq_id":17279,"slot_id":1,"utc_timestamp":"2026-08-02T07:02:08+00:00"},{"action":"PROCESS","audit_enabled":true,"operator_id":"OP-25","run_id":"0237AD0C37-SST0","sample_name":"SST_01","seq_id":17280,"slot_id":1,"utc_timestamp":"2026-08-02T07:08:08+00:00"},{"action":"ACQUIRE","audit_enabled":true,"operator_id":"OP-25","run_id":"0237AD0C37-BLK0","sample_name":"BLANK_01","seq_id":17281,"slot_id":2,"utc_timestamp":"2026-08-02T07:17:09+00:00"},{"action":"PROCESS","audit_enabled":true,"operator_id":"OP-25","run_id":"0237AD0C37-BLK0","sample_name":"BLANK_01","seq_id":17282,"slot_id":2,"utc_timestamp":"2026-08-02T07:23:09+00:00"},{"action":"ACQUIRE","audit_enabled":true,"operator_id":"OP-25","run_id":"0237AD0C37-L0","sample_name":"LOT-93643","seq_id":17283,"slot_id":11,"utc_timestamp":"2026-08-02T07:31:48+00:00"},{"action":"PROCESS","audit_enabled":true,"operator_id":"OP-25","run_id":"0237AD0C37-L0","sample_name":"LOT-93643","seq_id":17284,"slot_id":11,"utc_timestamp":"2026-08-02T07:37:48+00:00"},{"action":"ACQUIRE","audit_enabled":true,"operator_id":"OP-25","run_id":"0237AD0C37-V1","sample_name":"VERIF-SUP-01","seq_id":17285,"slot_id":20,"utc_timestamp":"2026-08-02T07:47:11+00:00"},{"action":"PROCESS","audit_enabled":true,"operator_id":"OP-25","run_id":"0237AD0C37-V1","sample_name":"VERIF-SUP-01","seq_id":17286,"slot_id":20,"utc_timestamp":"2026-08-02T07:53:11+00:00"},{"action":"LOGOUT","audit_enabled":true,"operator_id":"OP-25","run_id":"","sample_name":"","seq_id":17287,"slot_id":0,"utc_timestamp":"2026-08-02T08:02:00+00:00"},{"action":"LOGIN","audit_enabled":true,"operator_id":"OP-25","run_id":"","sample_name":"","seq_id":17288,"slot_id":0,"utc_timestamp":"2026-08-03T10:11:50+00:00"},{"action":"ACQUIRE","audit_enabled":true,"operator_id":"OP-25","run_id":"0237AD0C37-SST","sample_name":"SST_01","seq_id":17289,"slot_id":1,"utc_timestamp":"2026-08-03T10:12:34+00:00"},{"action":"PROCESS","audit_enabled":true,"operator_id":"OP-25","run_id":"0237AD0C37-SST","sample_name":"SST_01","seq_id":17290,"slot_id":1,"utc_timestamp":"2026-08-03T10:18:34+00:00"},{"action":"ACQUIRE","audit_enabled":true,"operator_id":"OP-25","run_id":"0237AD0C37-BLK","sample_name":"BLANK_01","seq_id":17291,"slot_id":2,"utc_timestamp":"2026-08-03T10:27:28+00:00"},{"action":"PROCESS","audit_enabled":true,"operator_id":"OP-25","run_id":"0237AD0C37-BLK","sample_name":"BLANK_01","seq_id":17292,"slot_id":2,"utc_timestamp":"2026-08-03T10:33:28+00:00"},{"action":"ACQUIRE","audit_enabled":true,"operator_id":"OP-25","run_id":"0237AD0C37-STD","sample_name":"STD_A_01","seq_id":17293,"slot_id":3,"utc_timestamp":"2026-08-03T10:42:34+00:00"},{"action":"PROCESS","audit_enabled":true,"operator_id":"OP-25","run_id":"0237AD0C37-STD","sample_name":"STD_A_01","seq_id":17294,"slot_id":3,"utc_timestamp":"2026-08-03T10:48:34+00:00"},{"action":"ACQUIRE","audit_enabled":true,"operator_id":"OP-25","run_id":"0237AD0C37-R1","sample_name":"LOT-18218","seq_id":17295,"slot_id":10,"utc_timestamp":"2026-08-03T10:57:28+00:00"},{"action":"PROCESS","audit_enabled":true,"operator_id":"OP-25","run_id":"0237AD0C37-R1","sample_name":"LOT-18218","seq_id":17296,"slot_id":10,"utc_timestamp":"2026-08-03T11:03:28+00:00"},{"action":"ACQUIRE","audit_enabled":true,"operator_id":"OP-25","run_id":"0237AD0C37-R2","sample_name":"LOT-18218","seq_id":17297,"slot_id":10,"utc_timestamp":"2026-08-03T11:12:47+00:00"},{"action":"PROCESS","audit_enabled":true,"operator_id":"OP-25","run_id":"0237AD0C37-R2","sample_name":"LOT-18218","seq_id":17298,"slot_id":10,"utc_timestamp":"2026-08-03T11:18:47+00:00"},{"action":"ACQUIRE","audit_enabled":true,"operator_id":"OP-25","run_id":"0237AD0C37-M0","sample_name":"LOT-47349","seq_id":17299,"slot_id":12,"utc_timestamp":"2026-08-03T11:27:42+00:00"},{"action":"PROCESS","audit_enabled":true,"operator_id":"OP-25","run_id":"0237AD0C37-M0","sample_name":"LOT-47349","seq_id":17300,"slot_id":12,"utc_timestamp":"2026-08-03T11:33:42+00:00"},{"action":"ACQUIRE","audit_enabled":true,"operator_id":"OP-25","run_id":"0237AD0C37-M1","sample_name":"LOT-39397","seq_id":17301,"slot_id":13,"utc_timestamp":"2026-08-03T11:42:50+00:00"},{"action":"PROCESS","audit_enabled":true,"operator_id":"OP-25","run_id":"0237AD0C37-M1","sample_name":"LOT-39397","seq_id":17302,"slot_id":13,"utc_timestamp":"2026-08-03T11:48:50+00:00"},{"action":"LOGOUT","audit_enabled":true,"operator_id":"OP-25","run_id":"","sample_name":"","seq_id":17303,"slot_id":0,"utc_timestamp":"2026-08-03T11:57:50+00:00"}],"method":{"anchor_tolerance":0.02,"catalog":[["ED-2019",[[1,"Component_A"],[2,"Component_B"],[3,"Component_C"]]],["ED-2023",[[1,"Component_A"],[2,"Component_C"],[3,"Component_B"]]]],"components":[{"baseline_mode":"valley_to_valley","catalog_index":1,"name":"Component_A","nominal_t":1.5,"spec":{"decimals":1,"lower":"90.0","name":"Component_A","upper":null},"tolerance_t":0.1},{"baseline_mode":"valley_to_valley","catalog_index":2,"name":"Component_B","nominal_t":3,"spec":{"decimals":2,"lower":null,"name":"Component_B","upper":"0.2"},"tolerance_t":0.1},{"baseline_mode":"horizontal_drop","catalog_index":3,"name":"Component_C","nominal_t":1.74,"spec":{"decimals":2,"lower":null,"name":"Component_C","upper":"1.17"},"tolerance_t":0.07}],"detection_min_height":0.01,"integration_method":"trapezoid","method_id":"PM-0237AD0C37","reporting_threshold_pct":"0.05"},"submissions":[{"params":{"inhibit_masks":[[3.7,3.86]],"integration_method":"trapezoid","spec_edition":"ED-2019","windows":[{"baseline_mode":"valley_to_valley","catalog_index":1,"component":"Component_A","end_anchor_y":null,"end_t":1.74,"start_anchor_y":null,"start_t":0},{"baseline_mode":"horizontal_drop","catalog_index":3,"component":"Component_C","end_anchor_y":null,"end_t":2.73,"start_anchor_y":null,"start_t":1.74},{"baseline_mode":"valley_to_valley","catalog_index":2,"component":"Component_B","end_anchor_y":1.702162,"end_t":3.56,"start_anchor_y":1.539002,"start_t":1.98},{"baseline_mode":"valley_to_valley","catalog_index":0,"component":"","end_anchor_y":null,"end_t":6,"start_anchor_y":null,"start_t":3.99}]},"run":{"run_id":"0237AD0C37-R1","t":[0,0.01,0.02,0.03,0.04,0.05,0.06,0.07,0.08,0.09,0.1,0.11,0.12,0.13,0.14,0.15,0.16,0.17,0.18,0.19,0.2,0.21,0.22,0.23,0.24,0.25,0.26,0.27,0.28,0.29,0.3,0.31,0.32,0.33,0.34,0.35,0.36,0.37,0.38,0.39,0.4,0.41,0.42,0.43,0.44,0.45,0.46,0.47,0.48,0.49,0.5,0.51,0.52,0.53,0.54,0.55,0.56,0.57,0.58,0.59,0.6,0.61,0.62,0.63,0.64,0.65,0.66,0.67,0.68,0.69,0.7,0.71,0.72,0.73,0.74,0.75,0.76,0.77,0.78,0.79,0.8,0.81,0.82,0.83,0.84,0.85,0.86,0.87,0.88,0.89,0.9,0.91,0.92,0.93,0.94,0.95,0.96,0.97,0.98,0.99,1,1.01,1.02,1.03,1.04,1.05,1.06,1.07,1.08,1.09,1.1,1.11,1.12,1.13,1.14,1.15,1.16,1.17,1.18,1.19,1.2,1.21,1.22,1.23,1.24,1.25,1.26,1.27,1.28,1.29,1.3,1.31,1.32,1.33,1.34,1.35,1.36,1.37,1.38,1.39,1.4,1.41,1.42,1.43,1.44,1.45,1.46,1.47,1.48,1.49,1.5,1.51,1.52,1.53,1.54,1.55,1.56,1.57,1.58,1.59,1.6,1.61,1.62,1.63,1.64,1.65,1.66,1.67,1.68,1.69,1.7,1.71,1.72,1.73,1.74,1.75,1.76,1.77,1.78,1.79,1.8,1.81,1.82,1.83,1.84,1.85,1.86,1.87,1.88,1.89,1.9,1.91,1.92,1.93,1.94,1.95,1.96,1.97,1.98,1.99,2,2.01,2.02,2.03,2.04,2.05,2.06,2.07,2.08,2.09,2.1,2.11,2.12,2.13,2.14,2.15,2.16,2.17,2.18,2.19,2.2,2.21,2.22,2.23,2.24,2.25,2.26,2.27,2.28,2.29,2.3,2.31,2.32,2.33,2.34,2.35,2.36,2.37,2.38,2.39,2.4,2.41,2.42,2.43,2.44,2.45,2.46,2.47,2.48,2.49,2.5,2.51,2.52,2.53,2.54,2.55,2.56,2.57,2.58,2.59,2.6,2.61,2.62,2.63,2.64,2.65,2.66,2.67,2.68,2.69,2.7,2.71,2.72,2.73,2.74,2.75,2.76,2.77,2.78,2.79,2.8,2.81,2.82,2.83,2.84,2.85,2.86,2.87,2.88,2.89,2.9,2.91,2.92,2.93,2.94,2.95,2.96,2.97,2.98,2.99,3,3.01,3.02,3.03,3.04,3.05,3.06,3.07,3.08,3.09,3.1,3.11,3.12,3.13,3.14,3.15,3.16,3.17,3.18,3.19,3.2,3.21,3.22,3.23,3.24,3.25,3.26,3.27,3.28,3.29,3.3,3.31,3.32,3.33,3.34,3.35,3.36,3.37,3.38,3.39,3.4,3.41,3.42,3.43,3.44,3.45,3.46,3.47,3.48,3.49,3.5,3.51,3.52,3.53,3.54,3.55,3.56,3.57,3.58,3.59,3.6,3.61,3.62,3.63,3.64,3.65,3.66,3.67,3.68,3.69,3.7,3.71,3.72,3.73,3.74,3.75,3.76,3.77,3.78,3.79,3.8,3.81,3.82,3.83,3.84,3.85,3.86,3.87,3.88,3.89,3.9,3.91,3.92,3.93,3.94,3.95,3.96,3.97,3.98,3.99,4,4.01,4.02,4.03,4.04,4.05,4.06,4.07,4.08,4.09,4.1,4.11,4.12,4.13,4.14,4.15,4.16,4.17,4.18,4.19,4.2,4.21,4.22,4.23,4.24,4.25,4.26,4.27,4.28,4.29,4.3,4.31,4.32,4.33,4.34,4.35,4.36,4.37,4.38,4.39,4.4,4.41,4.42,4.43,4.44,4.45,4.46,4.47,4.48,4.49,4.5,4.51,4.52,4.53,4.54,4.55,4.56,4.57,4.58,4.59,4.6,4.61,4.62,4.63,4.64,4.65,4.66,4.67,4.68,4.69,4.7,4.71,4.72,4.73,4.74,4.75,4.76,4.77,4.78,4.79,4.8,4.81,4.82,4.83,4.84,4.85,4.86,4.87,4.88,4.89,4.9,4.91,4.92,4.93,4.94,4.95,4.96,4.97,4.98,4.99,5,5.01,5.02,5.03,5.04,5.05,5.06,5.07,5.08,5.09,5.1,5.11,5.12,5.13,5.14,5.15,5.16,5.17,5.18,5.19,5.2,5.21,5.22,5.23,5.24,5.25,5.26,5.27,5.28,5.29,5.3,5.31,5.32,5.33,5.34,5.35,5.36,5.37,5.38,5.39,5.4,5.41,5.42,5.43,5.44,5.45,5.46,5.47,5.48,5.49,5.5,5.51,5.52,5.53,5.54,5.55,5.56,5.57,5.58,5.59,5.6,5.61,5.62,5.63,5.64,5.65,5.66,5.67,5.68,5.69,5.7,5.71,5.72,5.73,5.74,5.75,5.76,5.77,5.78,5.79,5.8,5.81,5.82,5.83,5.84,5.85,5.86,5.87,5.88,5.89,5.9,5.91,5.92,5.93,5.94,5.95,5.96,5.97,5.98,5.99,6],"y":[1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539001,1.539001,1.539003,1.539007,1.539016,1.539036,1.539077,1.539163,1.539339,1.53969,1.540381,1.541711,1.544227,1.548896,1.557395,1.572572,1.599158,1.644841,1.721837,1.849113,2.055442,2.38344,2.894696,3.675986,4.846403,6.564952,9.037863,12.524467,17.340106,23.854282,32.482054,43.666909,57.8538,75.452046,96.789129,122.058123,151.263291,184.169996,220.266115,258.742384,298.498107,338.176532,376.230928,411.018398,440.914352,464.436933,480.36829,487.858957,486.502878,476.373873,458.018984,432.409527,400.855956,364.896922,326.175561,286.316808,246.818229,208.964104,173.768595,141.949688,113.93181,89.872041,69.703137,53.186131,39.966119,29.626607,21.739775,15.910602,11.810095,9.187057,7.844445,7.576117,8.087807,8.957095,9.68609,9.846543,9.240154,7.9665,6.347271,4.756264,3.462616,2.566385,2.029197,1.748063,1.618806,1.566347,1.547464,1.541398,1.53964,1.53917,1.539049,1.539016,1.539006,1.539003,1.539001,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539001,1.539001,1.539004,1.53901,1.539026,1.539063,1.539147,1.539334,1.539728,1.540534,1.542114,1.545095,1.550503,1.55993,1.575719,1.601108,1.640285,1.698254,1.780421,1.891862,2.036253,2.214606,2.424021,2.656781,2.900141,3.137059,3.347948,3.513253,3.616413,3.646591,3.600547,3.483212,3.306817,3.088795,2.84895,2.606526,2.377776,2.174414,2.003099,1.86582,1.760896,1.684256,1.630677,1.594787,1.57173,1.557514,1.549097,1.544309,1.541692,1.540316,1.53962,1.539282,1.539123,1.539052,1.539021,1.539008,1.539003,1.539001,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539001,1.539004,1.539011,1.53903,1.539079,1.539194,1.539453,1.539997,1.541072,1.543063,1.546518,1.55213,1.560644,1.572674,1.588445,1.607524,1.628628,1.649646,1.667916,1.680764,1.686133,1.683124,1.672245,1.655264,1.634748,1.613421,1.593594,1.576799,1.563701,1.554234,1.547868,1.543872,1.541526,1.540236,1.539571,1.539249,1.539102,1.53904,1.539015,1.539005,1.539002,1.539001,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539001,1.539001,1.539003,1.539008,1.539019,1.539044,1.539097,1.539208,1.539429,1.539859,1.540666,1.542131,1.544699,1.549048,1.556165,1.567405,1.584536,1.609718,1.645394,1.694065,1.757939,1.838463,1.935803,2.048352,2.172392,2.302025,2.429464,2.545712,2.641569,2.708816,2.741378,2.736226,2.693841,2.618146,2.515898,2.395702,2.266817,2.137999,2.016574,1.907865,1.814998,1.739057,1.67948,1.634563,1.601976,1.579204,1.563864,1.553897,1.547646,1.543861,1.541648,1.540397,1.539714,1.539354,1.53917,1.539079,1.539036,1.539015,1.539007,1.539003,1.539001,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539,1.539]}}]}},{"id":"lcms-shoulder-skim","source":"GOLD-016","title":{"ko":"어깨 피크 C 분리 방식의 재적분 기록","en":"Reintegration review: shoulder peak C split mode"},"expectedClasses":["UNRESOLVED_SHOULDER_DROP_MISPLACEMENT"],"bundle":{"bundle_id":"GOLD-016","certificate":{"certificate_id":"COA-A643BABA47","expected_cycle_s":1800,"fault_records":[],"invalidated_run_ids":[],"local_values":[["Total_Impurities_pct","0.70"],["Assay_pct","99.37"],["Moisture_pct","0.38"]],"official_run_id":"A643BABA47-R1","parameter":"Total_Impurities_pct","replicates":[["A643BABA47-R1","0.76"],["A643BABA47-R2","0.64"]],"reportable_value":"0.70","rounding_records":[{"back_calculation":null,"intermediate_values":[],"parameter":"Impurity_single","raw_value":"0.3406","reported_value":"0.34","spec":{"decimals":2,"lower":null,"name":"Impurity_single","upper":"0.34"}},{"back_calculation":null,"intermediate_values":["1.001"],"parameter":"Impurity_two_stage_benign","raw_value":"1.0011","reported_value":"1.00","spec":{"decimals":2,"lower":null,"name":"Impurity_two_stage_benign","upper":"0.98"}}],"session_break_s":21600,"spec":{"decimals":2,"lower":null,"name":"Total_Impurities_pct","upper":"0.63"},"supplier_certificate":{"certificate_id":"SC-A643BABA47","delta_temp":"4.7","local_verification_run_ids":["A643BABA47-V1"],"supplier_id":"SUP-201","temp_tolerance":"5.0","values":[["Assay_pct","99.38"],["Moisture_pct","0.38"]]}},"events":[{"action":"LOGIN","audit_enabled":true,"operator_id":"OP-31","run_id":"","sample_name":"","seq_id":41335,"slot_id":0,"utc_timestamp":"2026-05-31T07:07:00+00:00"},{"action":"ACQUIRE","audit_enabled":true,"operator_id":"OP-31","run_id":"A643BABA47-SST0","sample_name":"SST_01","seq_id":41336,"slot_id":1,"utc_timestamp":"2026-05-31T07:08:38+00:00"},{"action":"PROCESS","audit_enabled":true,"operator_id":"OP-31","run_id":"A643BABA47-SST0","sample_name":"SST_01","seq_id":41337,"slot_id":1,"utc_timestamp":"2026-05-31T07:20:38+00:00"},{"action":"ACQUIRE","audit_enabled":true,"operator_id":"OP-31","run_id":"A643BABA47-BLK0","sample_name":"BLANK_01","seq_id":41338,"slot_id":2,"utc_timestamp":"2026-05-31T07:38:33+00:00"},{"action":"PROCESS","audit_enabled":true,"operator_id":"OP-31","run_id":"A643BABA47-BLK0","sample_name":"BLANK_01","seq_id":41339,"slot_id":2,"utc_timestamp":"2026-05-31T07:50:33+00:00"},{"action":"ACQUIRE","audit_enabled":true,"operator_id":"OP-31","run_id":"A643BABA47-L0","sample_name":"LOT-71826","seq_id":41340,"slot_id":11,"utc_timestamp":"2026-05-31T08:08:07+00:00"},{"action":"PROCESS","audit_enabled":true,"operator_id":"OP-31","run_id":"A643BABA47-L0","sample_name":"LOT-71826","seq_id":41341,"slot_id":11,"utc_timestamp":"2026-05-31T08:20:07+00:00"},{"action":"ACQUIRE","audit_enabled":true,"operator_id":"OP-31","run_id":"A643BABA47-L1","sample_name":"LOT-78238","seq_id":41342,"slot_id":12,"utc_timestamp":"2026-05-31T08:37:58+00:00"},{"action":"PROCESS","audit_enabled":true,"operator_id":"OP-31","run_id":"A643BABA47-L1","sample_name":"LOT-78238","seq_id":41343,"slot_id":12,"utc_timestamp":"2026-05-31T08:49:58+00:00"},{"action":"ACQUIRE","audit_enabled":true,"operator_id":"OP-31","run_id":"A643BABA47-V1","sample_name":"VERIF-SUP-01","seq_id":41344,"slot_id":20,"utc_timestamp":"2026-05-31T09:07:47+00:00"},{"action":"PROCESS","audit_enabled":true,"operator_id":"OP-31","run_id":"A643BABA47-V1","sample_name":"VERIF-SUP-01","seq_id":41345,"slot_id":20,"utc_timestamp":"2026-05-31T09:19:47+00:00"},{"action":"LOGOUT","audit_enabled":true,"operator_id":"OP-31","run_id":"","sample_name":"","seq_id":41346,"slot_id":0,"utc_timestamp":"2026-05-31T09:38:00+00:00"},{"action":"LOGIN","audit_enabled":true,"operator_id":"OP-31","run_id":"","sample_name":"","seq_id":41347,"slot_id":0,"utc_timestamp":"2026-06-01T07:41:35+00:00"},{"action":"ACQUIRE","audit_enabled":true,"operator_id":"OP-31","run_id":"A643BABA47-SST","sample_name":"SST_01","seq_id":41348,"slot_id":1,"utc_timestamp":"2026-06-01T07:42:43+00:00"},{"action":"PROCESS","audit_enabled":true,"operator_id":"OP-31","run_id":"A643BABA47-SST","sample_name":"SST_01","seq_id":41349,"slot_id":1,"utc_timestamp":"2026-06-01T07:54:43+00:00"},{"action":"ACQUIRE","audit_enabled":true,"operator_id":"OP-31","run_id":"A643BABA47-BLK","sample_name":"BLANK_01","seq_id":41350,"slot_id":2,"utc_timestamp":"2026-06-01T08:12:56+00:00"},{"action":"PROCESS","audit_enabled":true,"operator_id":"OP-31","run_id":"A643BABA47-BLK","sample_name":"BLANK_01","seq_id":41351,"slot_id":2,"utc_timestamp":"2026-06-01T08:24:56+00:00"},{"action":"ACQUIRE","audit_enabled":true,"operator_id":"OP-31","run_id":"A643BABA47-STD","sample_name":"STD_A_01","seq_id":41352,"slot_id":3,"utc_timestamp":"2026-06-01T08:43:11+00:00"},{"action":"PROCESS","audit_enabled":true,"operator_id":"OP-31","run_id":"A643BABA47-STD","sample_name":"STD_A_01","seq_id":41353,"slot_id":3,"utc_timestamp":"2026-06-01T08:55:11+00:00"},{"action":"ACQUIRE","audit_enabled":true,"operator_id":"OP-31","run_id":"A643BABA47-R1","sample_name":"LOT-21713","seq_id":41354,"slot_id":10,"utc_timestamp":"2026-06-01T09:13:16+00:00"},{"action":"PROCESS","audit_enabled":true,"operator_id":"OP-31","run_id":"A643BABA47-R1","sample_name":"LOT-21713","seq_id":41355,"slot_id":10,"utc_timestamp":"2026-06-01T09:25:16+00:00"},{"action":"ACQUIRE","audit_enabled":true,"operator_id":"OP-31","run_id":"A643BABA47-R2","sample_name":"LOT-21713","seq_id":41356,"slot_id":10,"utc_timestamp":"2026-06-01T09:43:08+00:00"},{"action":"PROCESS","audit_enabled":true,"operator_id":"OP-31","run_id":"A643BABA47-R2","sample_name":"LOT-21713","seq_id":41357,"slot_id":10,"utc_timestamp":"2026-06-01T09:55:08+00:00"},{"action":"ACQUIRE","audit_enabled":true,"operator_id":"OP-31","run_id":"A643BABA47-M0","sample_name":"LOT-18640","seq_id":41358,"slot_id":12,"utc_timestamp":"2026-06-01T10:12:00+00:00"},{"action":"PROCESS","audit_enabled":true,"operator_id":"OP-31","run_id":"A643BABA47-M0","sample_name":"LOT-18640","seq_id":41359,"slot_id":12,"utc_timestamp":"2026-06-01T10:24:00+00:00"},{"action":"ACQUIRE","audit_enabled":true,"operator_id":"OP-31","run_id":"A643BABA47-M1","sample_name":"LOT-73431","seq_id":41360,"slot_id":13,"utc_timestamp":"2026-06-01T10:43:06+00:00"},{"action":"PROCESS","audit_enabled":true,"operator_id":"OP-31","run_id":"A643BABA47-M1","sample_name":"LOT-73431","seq_id":41361,"slot_id":13,"utc_timestamp":"2026-06-01T10:55:06+00:00"},{"action":"LOGOUT","audit_enabled":true,"operator_id":"OP-31","run_id":"","sample_name":"","seq_id":41362,"slot_id":0,"utc_timestamp":"2026-06-01T11:12:35+00:00"}],"method":{"anchor_tolerance":0.02,"catalog":[["ED-2019",[[1,"Component_A"],[2,"Component_B"],[3,"Component_C"]]],["ED-2023",[[1,"Component_A"],[2,"Component_C"],[3,"Component_B"]]]],"components":[{"baseline_mode":"valley_to_valley","catalog_index":1,"name":"Component_A","nominal_t":1.5,"spec":{"decimals":1,"lower":"90.0","name":"Component_A","upper":null},"tolerance_t":0.1},{"baseline_mode":"valley_to_valley","catalog_index":2,"name":"Component_B","nominal_t":3,"spec":{"decimals":2,"lower":null,"name":"Component_B","upper":"0.9"},"tolerance_t":0.1},{"baseline_mode":"horizontal_drop","catalog_index":3,"name":"Component_C","nominal_t":1.74,"spec":{"decimals":2,"lower":null,"name":"Component_C","upper":"0.64"},"tolerance_t":0.07}],"detection_min_height":0.01,"integration_method":"trapezoid","method_id":"PM-A643BABA47","reporting_threshold_pct":"0.05"},"submissions":[{"params":{"inhibit_masks":[],"integration_method":"trapezoid","spec_edition":"ED-2019","windows":[{"baseline_mode":"valley_to_valley","catalog_index":1,"component":"Component_A","end_anchor_y":null,"end_t":1.71,"start_anchor_y":null,"start_t":0},{"baseline_mode":"tangent_skim","catalog_index":3,"component":"Component_C","end_anchor_y":null,"end_t":2.67,"start_anchor_y":null,"start_t":1.71},{"baseline_mode":"valley_to_valley","catalog_index":2,"component":"Component_B","end_anchor_y":null,"end_t":4.21,"start_anchor_y":null,"start_t":1.97},{"baseline_mode":"valley_to_valley","catalog_index":0,"component":"","end_anchor_y":null,"end_t":6,"start_anchor_y":null,"start_t":3.34}]},"run":{"run_id":"A643BABA47-R1","t":[0,0.01,0.02,0.03,0.04,0.05,0.06,0.07,0.08,0.09,0.1,0.11,0.12,0.13,0.14,0.15,0.16,0.17,0.18,0.19,0.2,0.21,0.22,0.23,0.24,0.25,0.26,0.27,0.28,0.29,0.3,0.31,0.32,0.33,0.34,0.35,0.36,0.37,0.38,0.39,0.4,0.41,0.42,0.43,0.44,0.45,0.46,0.47,0.48,0.49,0.5,0.51,0.52,0.53,0.54,0.55,0.56,0.57,0.58,0.59,0.6,0.61,0.62,0.63,0.64,0.65,0.66,0.67,0.68,0.69,0.7,0.71,0.72,0.73,0.74,0.75,0.76,0.77,0.78,0.79,0.8,0.81,0.82,0.83,0.84,0.85,0.86,0.87,0.88,0.89,0.9,0.91,0.92,0.93,0.94,0.95,0.96,0.97,0.98,0.99,1,1.01,1.02,1.03,1.04,1.05,1.06,1.07,1.08,1.09,1.1,1.11,1.12,1.13,1.14,1.15,1.16,1.17,1.18,1.19,1.2,1.21,1.22,1.23,1.24,1.25,1.26,1.27,1.28,1.29,1.3,1.31,1.32,1.33,1.34,1.35,1.36,1.37,1.38,1.39,1.4,1.41,1.42,1.43,1.44,1.45,1.46,1.47,1.48,1.49,1.5,1.51,1.52,1.53,1.54,1.55,1.56,1.57,1.58,1.59,1.6,1.61,1.62,1.63,1.64,1.65,1.66,1.67,1.68,1.69,1.7,1.71,1.72,1.73,1.74,1.75,1.76,1.77,1.78,1.79,1.8,1.81,1.82,1.83,1.84,1.85,1.86,1.87,1.88,1.89,1.9,1.91,1.92,1.93,1.94,1.95,1.96,1.97,1.98,1.99,2,2.01,2.02,2.03,2.04,2.05,2.06,2.07,2.08,2.09,2.1,2.11,2.12,2.13,2.14,2.15,2.16,2.17,2.18,2.19,2.2,2.21,2.22,2.23,2.24,2.25,2.26,2.27,2.28,2.29,2.3,2.31,2.32,2.33,2.34,2.35,2.36,2.37,2.38,2.39,2.4,2.41,2.42,2.43,2.44,2.45,2.46,2.47,2.48,2.49,2.5,2.51,2.52,2.53,2.54,2.55,2.56,2.57,2.58,2.59,2.6,2.61,2.62,2.63,2.64,2.65,2.66,2.67,2.68,2.69,2.7,2.71,2.72,2.73,2.74,2.75,2.76,2.77,2.78,2.79,2.8,2.81,2.82,2.83,2.84,2.85,2.86,2.87,2.88,2.89,2.9,2.91,2.92,2.93,2.94,2.95,2.96,2.97,2.98,2.99,3,3.01,3.02,3.03,3.04,3.05,3.06,3.07,3.08,3.09,3.1,3.11,3.12,3.13,3.14,3.15,3.16,3.17,3.18,3.19,3.2,3.21,3.22,3.23,3.24,3.25,3.26,3.27,3.28,3.29,3.3,3.31,3.32,3.33,3.34,3.35,3.36,3.37,3.38,3.39,3.4,3.41,3.42,3.43,3.44,3.45,3.46,3.47,3.48,3.49,3.5,3.51,3.52,3.53,3.54,3.55,3.56,3.57,3.58,3.59,3.6,3.61,3.62,3.63,3.64,3.65,3.66,3.67,3.68,3.69,3.7,3.71,3.72,3.73,3.74,3.75,3.76,3.77,3.78,3.79,3.8,3.81,3.82,3.83,3.84,3.85,3.86,3.87,3.88,3.89,3.9,3.91,3.92,3.93,3.94,3.95,3.96,3.97,3.98,3.99,4,4.01,4.02,4.03,4.04,4.05,4.06,4.07,4.08,4.09,4.1,4.11,4.12,4.13,4.14,4.15,4.16,4.17,4.18,4.19,4.2,4.21,4.22,4.23,4.24,4.25,4.26,4.27,4.28,4.29,4.3,4.31,4.32,4.33,4.34,4.35,4.36,4.37,4.38,4.39,4.4,4.41,4.42,4.43,4.44,4.45,4.46,4.47,4.48,4.49,4.5,4.51,4.52,4.53,4.54,4.55,4.56,4.57,4.58,4.59,4.6,4.61,4.62,4.63,4.64,4.65,4.66,4.67,4.68,4.69,4.7,4.71,4.72,4.73,4.74,4.75,4.76,4.77,4.78,4.79,4.8,4.81,4.82,4.83,4.84,4.85,4.86,4.87,4.88,4.89,4.9,4.91,4.92,4.93,4.94,4.95,4.96,4.97,4.98,4.99,5,5.01,5.02,5.03,5.04,5.05,5.06,5.07,5.08,5.09,5.1,5.11,5.12,5.13,5.14,5.15,5.16,5.17,5.18,5.19,5.2,5.21,5.22,5.23,5.24,5.25,5.26,5.27,5.28,5.29,5.3,5.31,5.32,5.33,5.34,5.35,5.36,5.37,5.38,5.39,5.4,5.41,5.42,5.43,5.44,5.45,5.46,5.47,5.48,5.49,5.5,5.51,5.52,5.53,5.54,5.55,5.56,5.57,5.58,5.59,5.6,5.61,5.62,5.63,5.64,5.65,5.66,5.67,5.68,5.69,5.7,5.71,5.72,5.73,5.74,5.75,5.76,5.77,5.78,5.79,5.8,5.81,5.82,5.83,5.84,5.85,5.86,5.87,5.88,5.89,5.9,5.91,5.92,5.93,5.94,5.95,5.96,5.97,5.98,5.99,6],"y":[1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255001,1.255002,1.255005,1.255011,1.255025,1.255054,1.255118,1.255249,1.255516,1.256052,1.257103,1.259124,1.262935,1.269981,1.282751,1.305438,1.344945,1.412375,1.525169,1.710067,2.007067,2.474491,3.195176,4.283619,5.89362,8.225657,11.532782,16.123454,22.359397,30.646439,41.41646,55.099193,72.083654,92.670503,117.018448,145.089742,176.601413,210.989905,247.39675,284.681592,321.466295,356.210117,387.311596,413.228475,432.603481,444.381817,447.906231,442.977762,429.87434,409.324833,382.441892,350.622231,315.426741,278.454735,241.226267,205.08421,171.124082,140.155247,112.692821,88.976154,69.007667,52.605716,39.467175,29.238016,21.586853,16.258687,13.059792,11.731612,11.761499,12.308375,12.418421,11.463397,9.459489,6.972547,4.691561,3.035642,2.053547,1.568392,1.365339,1.291659,1.267493,1.259752,1.257055,1.255961,1.255461,1.25522,1.255104,1.255048,1.255022,1.25501,1.255004,1.255002,1.255001,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255001,1.255002,1.255005,1.255012,1.255028,1.255063,1.255137,1.255291,1.255597,1.25619,1.257306,1.259339,1.26293,1.26908,1.279284,1.29568,1.321195,1.359626,1.41563,1.494545,1.601994,1.743236,1.922284,2.140859,2.397331,2.685843,2.995867,3.312368,3.616738,3.888446,4.107269,4.255748,4.321491,4.298877,4.189848,4.003636,3.755472,3.46453,3.151492,2.836158,2.53548,2.262264,2.024639,1.82622,1.666807,1.543374,1.451152,1.384599,1.338173,1.306849,1.286396,1.273466,1.26555,1.260855,1.258156,1.256652,1.25584,1.255415,1.255199,1.255093,1.255042,1.255018,1.255008,1.255003,1.255001,1.255001,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255001,1.255002,1.255008,1.255027,1.255086,1.255256,1.255717,1.256887,1.259669,1.265866,1.278779,1.303938,1.349709,1.427365,1.549993,1.729768,1.973549,2.277676,2.623757,2.977743,3.294018,3.524488,3.630424,3.593086,3.419145,3.138729,2.796902,2.441865,2.114117,1.839803,1.629346,1.480342,1.382561,1.322905,1.288993,1.271002,1.262084,1.257949,1.256155,1.255425,1.255147,1.255048,1.255015,1.255004,1.255001,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255,1.255]}}]}}];

// --- ../../shared-iso-engine/forensics/forensic-debrief-dom.js ---
// forensic-debrief-dom.js — renders a SignalPeakAudit case result as a DOM card.
// Shared by #03 and #04. Builds nodes with textContent only, so case data can never inject markup.
// Single export, no imports: each app's build.mjs concatenates it into the bundle.
const ForensicDebriefDom = (() => {
  'use strict';
  function h(doc, tag, cls, text, attrs) {
    const n = doc.createElement(tag);
    if (cls) n.className = cls;
    if (text !== undefined && text !== null) n.textContent = String(text);
    if (attrs) for (const k of Object.keys(attrs)) n.setAttribute(k, String(attrs[k]));
    return n;
  }
  // Text node per chunk plus <wbr> after "_" "," "/" "@" so long identifiers wrap at a seam, never mid-word.
  function breakable(doc, tag, cls, text) {
    const n = doc.createElement(tag);
    if (cls) n.className = cls;
    for (const part of String(text).split(/(?<=[_,/@])/)) {
      n.appendChild(doc.createTextNode(part));
      if (/[_,/@]$/.test(part)) n.appendChild(doc.createElement('wbr'));
    }
    return n;
  }
  // result: SignalPeakAudit.evaluateCaseForensics(...) output
  function render(doc, result, opts) {
    const o = opts || {};
    const lang = o.lang === 'en' ? 'en' : 'ko';
    const card = h(doc, 'section', 'forensic-card ' + (result.verdict.flagged ? 'is-flagged' : 'is-clear'), null, { 'data-testid': o.testId || 'forensic-card', 'aria-label': lang === 'en' ? 'Data-integrity forensic verdict' : '데이터 무결성 포렌식 판정' });
    const head = h(doc, 'div', 'forensic-head');
    head.appendChild(h(doc, 'h4', 'forensic-title', lang === 'en' ? 'Data-integrity forensics' : '데이터 무결성 포렌식 판정'));
    head.appendChild(h(doc, 'span', 'forensic-badge', result.debrief.headline, { 'data-testid': (o.testId || 'forensic-card') + '-headline' }));
    card.appendChild(head);
    card.appendChild(h(doc, 'p', 'forensic-exhibit', (lang === 'en' ? 'Exhibit: ' : '검토 자료: ') + result.title));
    const list = h(doc, 'ol', 'forensic-list');
    for (const it of result.debrief.items) {
      const li = h(doc, 'li', 'forensic-item', null, { 'data-anomaly': it.anomaly });
      const top = h(doc, 'div', 'forensic-item-top');
      top.appendChild(h(doc, 'span', 'forensic-group', it.group));
      top.appendChild(h(doc, 'strong', 'forensic-item-title', it.title));
      li.appendChild(top);
      const ids = it.evidence.filter((ev) => ev.kind === 'id' && ev.value !== '').map((ev) => ev.label + ' ' + ev.value);
      li.appendChild(breakable(doc, 'p', 'forensic-subject', [it.subjectText || it.subject].concat(ids).join(' · ')));
      li.appendChild(h(doc, 'p', 'forensic-rule', it.rule));
      const dl = h(doc, 'dl', 'forensic-evidence');
      for (const ev of it.evidence) {
        if (ev.value === '' || ev.kind === 'id') continue;
        dl.appendChild(h(doc, 'dt', null, ev.label));
        dl.appendChild(breakable(doc, 'dd', null, ev.value));
      }
      li.appendChild(dl);
      li.appendChild(h(doc, 'p', 'forensic-ref', (lang === 'en' ? 'Rule of thumb: ' : '근거 규정: ') + it.ref));
      list.appendChild(li);
    }
    if (result.debrief.items.length) card.appendChild(list);
    card.appendChild(h(doc, 'p', 'forensic-foot', lang === 'en'
      ? 'A teaching model whose rules were checked against 10,000 cases. It does not replace a real GMP decision.'
      : '같은 판정 규칙을 10,000건 사례로 검증한 교육용 모델입니다. 실제 의약품 제조·품질관리 기준(GMP) 판정을 대신하지 않습니다.'));
    return card;
  }
  return Object.freeze({ render });
})();

// --- app.js ---
const S2_CATALOG = [...SEASON2_EPISODES, ...SEASON2_ARTIFACT_EPISODES];
const CASE_CATALOG = [...EPISODES, ...S2_CATALOG];








function el(tag, attrs = {}, children = []) {
  const node = document.createElement(tag);
  for (const [k, v] of Object.entries(attrs)) {
    if (v === undefined || v === null || v === false) continue;
    if (k === 'className') node.className = v;
    else if (k === 'textContent') node.textContent = String(v);
    else if (k === 'value') node.value = String(v);
    else if (k === 'type') node.type = String(v);
    else if (k === 'disabled') node.disabled = Boolean(v);
    else if (k.startsWith('data-') || k.startsWith('aria-') || k === 'id' || k === 'role' || k === 'title' || k === 'placeholder' || k === 'min' || k === 'max' || k === 'step' || k === 'for') {
      node.setAttribute(k, String(v));
    }
  }
  for (const child of Array.isArray(children) ? children : [children]) {
    if (child === null || child === undefined || child === false) continue;
    if (typeof child === 'string' || typeof child === 'number') {
      node.appendChild(document.createTextNode(String(child)));
    } else {
      node.appendChild(child);
    }
  }
  return node;
}

function svgEl(tag, attrs = {}, text = null) {
  const node = document.createElementNS(SVG_NS, tag);
  for (const [k, v] of Object.entries(attrs)) {
    if (v !== undefined && v !== null) node.setAttribute(k, String(v));
  }
  if (text !== null && text !== undefined) {
    node.textContent = String(text);
  }
  return node;
}

function createBrandIconSvg() {
  const svg = svgEl('svg', { viewBox: '0 0 24 24', width: '18', height: '18', fill: 'none', stroke: 'currentColor', 'stroke-width': '2', 'stroke-linecap': 'round', 'stroke-linejoin': 'round', 'aria-hidden': 'true' });
  svg.appendChild(svgEl('path', { d: 'M2 18h4l2.5-10 3 10 3.5-13 2.5 13H22' }));
  return svg;
}

function initApp() {
  const root = document.getElementById('app');
  if (!root) return;

  const params = new URLSearchParams(window.location.search);
  const queryTheme = sanitizeQueryTheme(params.get('theme'));
  const queryLang = sanitizeQueryLang(params.get('lang'));
  const validCaseIds = CASE_CATALOG.map((e) => e.id);
  const queryCase = sanitizeCaseId(params.get('case'), validCaseIds);
  const querySeasonRaw = String(params.get('season') ?? '').trim();
  const querySeedRaw = params.get('seed');

  const prefersLight =
    typeof window.matchMedia === 'function' && window.matchMedia('(prefers-color-scheme: light)').matches;

  const progress = loadProgress(window.localStorage);
  const s2Ids = new Set(S2_CATALOG.map((e) => e.id));
  const initialCaseId =
    queryCase ||
    (querySeasonRaw === '2'
      ? S2_CATALOG[0].id
      : validCaseIds.includes(progress.lastCaseId)
        ? progress.lastCaseId
        : 'case-01');
  const initialSeason =
    queryCase ? (s2Ids.has(queryCase) ? 2 : 1) : querySeasonRaw === '2' ? 2 : s2Ids.has(initialCaseId) ? 2 : 1;

  const state = {
    lang: queryLang || 'ko',
    theme: queryTheme || (prefersLight ? 'light' : 'dark'),
    season: initialSeason,
    mode: querySeedRaw ? 'seed' : 'episode',
    caseId: initialCaseId,
    seedCode: querySeedRaw ? sanitizeSeedInput(querySeedRaw) : sanitizeSeedInput(progress.lastSeed),
    activeCase: null,
    detector: 'uv', // 'uv' | 'tic'
    showBlank: false,
    showDiluentAlt: false,
    selectedPeakId: 'unk',
    msTab: 'ms1', // 'ms1' | 'ms2'
    cidEv: 25,
    highlightDiff: true,
    selSuspect: '',
    selPathway: '',
    selCapa: '',
    attempts: 0,
    hintStage: 0, // 0 | 1 | 2
    showGuide: false,
    mobileTab: 'all', // 'all' | 'chrom' | 'ms' | 'verdict'
    lastVerdict: null,
    validationMsg: '',
    calcOpen: false,
    calcDeltaInput: '',
    calcDeltaResults: null,
    calcFormulaInput: '',
    calcFormulaResult: null,
    cutsceneId: 'intro_injection',
    cutsceneCardVisible: false,
    cutsceneModalOpen: false,
    progress
  };

  function applyThemeAndLang() {
    document.documentElement.setAttribute('data-theme', state.theme);
    document.documentElement.setAttribute('lang', state.lang);
    const metaTheme = document.querySelector('meta[name="theme-color"]');
    if (metaTheme) {
      metaTheme.setAttribute('content', state.theme === 'light' ? '#F3F6F9' : '#0B0F14');
    }
  }

  function getSeasonEpisodes(seasonNum = state.season) {
    return seasonNum === 2 ? S2_CATALOG : EPISODES;
  }

  function loadCurrentCase(resetSelections = true) {
    if (state.mode === 'seed') {
      state.activeCase = generateSeedCase(state.seedCode);
      state.progress.lastSeed = state.seedCode;
    } else {
      state.activeCase = CASE_CATALOG.find((c) => c.id === state.caseId) || EPISODES[0];
      state.season = state.activeCase.season === 2 ? 2 : 1;
      state.progress.lastCaseId = state.activeCase.id;
    }
    saveProgress(window.localStorage, state.progress);

    if (resetSelections) {
      state.detector = 'uv';
      state.showBlank = false;
      state.showDiluentAlt = false;
      const unk = state.activeCase.peaks.find((p) => p.role === 'unknown');
      state.selectedPeakId = unk ? unk.id : state.activeCase.peaks[0].id;
      state.msTab = 'ms1';
      state.cidEv = 25;
      state.selSuspect = '';
      state.selPathway = '';
      state.selCapa = '';
      state.attempts = 0;
      state.hintStage = 0;
      state.lastVerdict = null;
      state.validationMsg = '';
      state.cutsceneId = 'intro_injection';
    }
  }

  function getSelectedPeak() {
    return (
      state.activeCase.peaks.find((p) => p.id === state.selectedPeakId) ||
      state.activeCase.peaks.find((p) => p.role === 'unknown') ||
      state.activeCase.peaks[0]
    );
  }

  function buildChromatogramSvg() {
    const c = state.activeCase;
    const W = 560;
    const H = 228;
    const pad = { top: 24, right: 18, bottom: 30, left: 42 };
    const plotW = W - pad.left - pad.right;
    const plotH = H - pad.top - pad.bottom;

    const mainSeries = generateChromatogramSeries(c.peaks, {
      mode: state.detector,
      seed: c.seedNumeric || c.apiRt * 100
    });
    const blankSeries = state.showBlank
      ? generateChromatogramSeries(c.peaks, { mode: 'blank', seed: 99 })
      : null;
    const dilSeries = state.showDiluentAlt
      ? generateChromatogramSeries(c.peaks, { mode: 'diluent-alt', detector: state.detector, seed: 42 })
      : null;

    const maxY = Math.max(
      100,
      mainSeries.maxY,
      blankSeries ? blankSeries.maxY : 0,
      dilSeries ? dilSeries.maxY : 0
    );

    const xOf = (time) => pad.left + ((time - mainSeries.tMin) / (mainSeries.tMax - mainSeries.tMin)) * plotW;
    const yOf = (val) => pad.top + plotH - (val / maxY) * plotH;

    const toPolyline = (pts) => pts.map((p) => `${xOf(p.t).toFixed(1)},${yOf(p.y).toFixed(1)}`).join(' ');

    const svg = svgEl('svg', {
      viewBox: `0 0 ${W} ${H}`,
      class: 'plot-svg',
      role: 'img',
      'aria-label': t(state.lang, 'panelChrom'),
      'data-testid': 'chrom-svg'
    });

    // Grid & axes
    for (let g = 0; g <= 4; g++) {
      const y = pad.top + (plotH * g) / 4;
      svg.appendChild(svgEl('line', { x1: pad.left, y1: y, x2: W - pad.right, y2: y, class: 'plot-grid' }));
      const pct = Math.round(((4 - g) / 4) * 100);
      svg.appendChild(svgEl('text', { x: pad.left - 6, y: y + 3, 'text-anchor': 'end', class: 'plot-axis-label' }, `${pct}%`));
    }
    for (let tm = 0; tm <= 12; tm += 2) {
      const x = xOf(tm);
      svg.appendChild(svgEl('line', { x1: x, y1: pad.top, x2: x, y2: pad.top + plotH, class: 'plot-grid' }));
      svg.appendChild(svgEl('text', { x, y: H - 10, 'text-anchor': 'middle', class: 'plot-axis-label' }, `${tm}m`));
    }
    svg.appendChild(svgEl('line', { x1: pad.left, y1: pad.top + plotH, x2: W - pad.right, y2: pad.top + plotH, class: 'plot-axis' }));
    svg.appendChild(svgEl('line', { x1: pad.left, y1: pad.top, x2: pad.left, y2: pad.top + plotH, class: 'plot-axis' }));

    if (blankSeries) {
      svg.appendChild(svgEl('polyline', { points: toPolyline(blankSeries.points), class: 'trace-blank' }));
    }
    if (dilSeries) {
      svg.appendChild(svgEl('polyline', { points: toPolyline(dilSeries.points), class: 'trace-diluent' }));
    }

    svg.appendChild(
      svgEl('polyline', {
        points: toPolyline(mainSeries.points),
        class: state.detector === 'tic' ? 'trace-main trace-tic' : 'trace-main'
      })
    );

    // Interactive Peak Markers
    for (const pk of c.peaks) {
      const visibleHeight =
        state.detector === 'tic' ? pk.ticHeight : pk.uvHeight;
      const isSelected = pk.id === state.selectedPeakId;
      const px = xOf(pk.rt);
      const peakY = yOf(Math.min(maxY, visibleHeight + 4));
      const badgeY = Math.max(pad.top + 2, peakY - 24);

      const g = svgEl('g', {
        class: 'peak-marker-group',
        'data-action': 'select-peak',
        'data-peak-id': pk.id,
        'data-testid': `peak-marker-${pk.id}`,
        role: 'button',
        tabindex: '0',
        'aria-label': `${pickLang(pk.label, state.lang)} RT ${pk.rt} min`
      });

      g.appendChild(
        svgEl('rect', {
          x: Math.max(0, Math.min(W - 88, px - 44)).toFixed(1),
          y: Math.max(0, Math.min(H - 88, peakY - 44)).toFixed(1),
          width: '88',
          height: '88',
          fill: 'transparent',
          'pointer-events': 'all'
        })
      );
      g.appendChild(
        svgEl(
          'title',
          {},
          `${pickLang(pk.label, state.lang)} · RT ${pk.rt.toFixed(2)} min · RRT ${pk.rrt.toFixed(2)} · Area ${pk.areaPct}% · [M+H]+ ${pk.mhPlus.toFixed(4)}`
        )
      );
      g.appendChild(
        svgEl('rect', {
          x: Math.max(pad.left, px - 52).toFixed(1),
          y: Math.max(pad.top, badgeY - 12).toFixed(1),
          width: '104',
          height: '104',
          fill: 'transparent',
          stroke: 'none'
        })
      );
      g.appendChild(
        svgEl('circle', {
          cx: px.toFixed(1),
          cy: peakY.toFixed(1),
          r: isSelected ? '5.5' : '3.5',
          class: `peak-apex-dot${isSelected ? ' selected' : ''}${pk.role === 'unknown' ? ' unknown-role' : ''}`
        })
      );
      g.appendChild(
        svgEl('line', {
          x1: px,
          y1: badgeY + 18,
          x2: px,
          y2: pad.top + plotH,
          class: 'peak-pin',
          stroke: pk.role === 'unknown' ? 'var(--amber)' : 'var(--accent)'
        })
      );

      const shortTag = pk.role === 'api' ? 'API' : pk.role === 'unknown' ? `UNK (${pk.rrt})` : 'D1';
      const boxW = Math.max(46, shortTag.length * 6.8 + 12);
      const clampedX = Math.max(pad.left + 2, Math.min(W - pad.right - boxW - 2, px - boxW / 2));

      g.appendChild(
        svgEl('rect', {
          x: clampedX.toFixed(1),
          y: badgeY.toFixed(1),
          width: boxW.toFixed(1),
          height: '18',
          rx: '4',
          class: `peak-badge-bg${isSelected ? ' selected' : ''}${pk.role === 'unknown' ? ' unknown-role' : ''}`
        })
      );
      g.appendChild(
        svgEl(
          'text',
          {
            x: (clampedX + boxW / 2).toFixed(1),
            y: (badgeY + 12).toFixed(1),
            'text-anchor': 'middle',
            class: 'peak-badge-text'
          },
          shortTag
        )
      );

      svg.appendChild(g);
    }

    return svg;
  }

  function buildMs1Svg(peak) {
    const W = 560;
    const H = 205;
    const pad = { top: 36, right: 20, bottom: 30, left: 42 };
    const plotW = W - pad.left - pad.right;
    const plotH = H - pad.top - pad.bottom;

    const env = computeIsotopeEnvelope(peak.formula, 'M+H', 4);
    const minMz = env[0].mz - 0.8;
    const maxMz = env[4].mz + 0.8;

    const xOf = (mz) => pad.left + ((mz - minMz) / (maxMz - minMz)) * plotW;
    const yOf = (rel) => pad.top + plotH - (rel / 100) * plotH;

    const svg = svgEl('svg', {
      viewBox: `0 0 ${W} ${H}`,
      class: 'plot-svg',
      role: 'img',
      'aria-label': t(state.lang, 'tabMs1'),
      'data-testid': 'ms1-svg'
    });

    for (let g = 0; g <= 4; g++) {
      const y = pad.top + (plotH * g) / 4;
      svg.appendChild(svgEl('line', { x1: pad.left, y1: y, x2: W - pad.right, y2: y, class: 'plot-grid' }));
      svg.appendChild(svgEl('text', { x: pad.left - 6, y: y + 3, 'text-anchor': 'end', class: 'plot-axis-label' }, `${(4 - g) * 25}%`));
    }
    svg.appendChild(svgEl('line', { x1: pad.left, y1: pad.top + plotH, x2: W - pad.right, y2: pad.top + plotH, class: 'plot-axis' }));
    svg.appendChild(svgEl('line', { x1: pad.left, y1: pad.top, x2: pad.left, y2: pad.top + plotH, class: 'plot-axis' }));

    for (const iso of env) {
      const x = xOf(iso.mz);
      const y = yOf(iso.relIntensity);
      svg.appendChild(
        svgEl('line', {
          x1: x.toFixed(1),
          y1: (pad.top + plotH).toFixed(1),
          x2: x.toFixed(1),
          y2: y.toFixed(1),
          class: `stick-bar${iso.offset === 2 && iso.relIntensity >= 20 ? ' precursor' : ''}`
        })
      );
      svg.appendChild(svgEl('text', { x: x.toFixed(1), y: H - 10, 'text-anchor': 'middle', class: 'plot-axis-label' }, `${iso.label}`));
      if (iso.relIntensity >= 0.8 || iso.offset <= 2) {
        svg.appendChild(
          svgEl('text', { x: x.toFixed(1), y: Math.max(11, y - 22).toFixed(1), 'text-anchor': 'middle', class: 'stick-label' }, iso.mz.toFixed(4))
        );
        svg.appendChild(
          svgEl('text', { x: x.toFixed(1), y: Math.max(23, y - 8).toFixed(1), 'text-anchor': 'middle', class: 'stick-sub' }, `${iso.relIntensity.toFixed(1)}%`)
        );
      }
    }

    return { svg, env };
  }

  function buildMs2Svg(peak) {
    const W = 560;
    const H = 224;
    const pad = { top: 44, right: 26, bottom: 30, left: 42 };
    const plotW = W - pad.left - pad.right;
    const plotH = H - pad.top - pad.bottom;

    const sim = simulateCidSpectrum(peak, state.cidEv);
    const maxMz = Math.max(sim.precursorMz + 25, 220);
    const minMz = 30;

    const xOf = (mz) => pad.left + ((mz - minMz) / (maxMz - minMz)) * plotW;
    const yOf = (rel) => pad.top + plotH - (rel / 100) * plotH;

    const svg = svgEl('svg', {
      viewBox: `0 0 ${W} ${H}`,
      class: 'plot-svg',
      role: 'img',
      'aria-label': t(state.lang, 'tabMs2'),
      'data-testid': 'ms2-svg'
    });

    for (let g = 0; g <= 4; g++) {
      const y = pad.top + (plotH * g) / 4;
      svg.appendChild(svgEl('line', { x1: pad.left, y1: y, x2: W - pad.right, y2: y, class: 'plot-grid' }));
      svg.appendChild(svgEl('text', { x: pad.left - 6, y: y + 3, 'text-anchor': 'end', class: 'plot-axis-label' }, `${(4 - g) * 25}%`));
    }
    const tickStep = maxMz > 320 ? 80 : 50;
    for (let mz = 50; mz < maxMz; mz += tickStep) {
      const x = xOf(mz);
      svg.appendChild(svgEl('line', { x1: x, y1: pad.top, x2: x, y2: pad.top + plotH, class: 'plot-grid' }));
      svg.appendChild(svgEl('text', { x, y: H - 10, 'text-anchor': 'middle', class: 'plot-axis-label' }, String(mz)));
    }
    svg.appendChild(svgEl('line', { x1: pad.left, y1: pad.top + plotH, x2: W - pad.right, y2: pad.top + plotH, class: 'plot-axis' }));
    svg.appendChild(svgEl('line', { x1: pad.left, y1: pad.top, x2: pad.left, y2: pad.top + plotH, class: 'plot-axis' }));

    // Draw sticks first, then labels with collision avoidance & knockout background pills
    const placedLabels = [];
    for (const sp of sim.peaks) {
      const x = Math.max(pad.left + 4, Math.min(W - pad.right - 4, xOf(sp.mz)));
      const y = yOf(sp.relIntensity);
      svg.appendChild(
        svgEl('line', {
          x1: x.toFixed(1),
          y1: (pad.top + plotH).toFixed(1),
          x2: x.toFixed(1),
          y2: y.toFixed(1),
          class: `stick-bar ${sp.isPrecursor ? 'precursor' : 'daughter'}`
        })
      );
      placedLabels.push({ sp, x, y });
    }

    // Place tallest peaks first so base peak stays centered; nudge crowded neighboring labels
    placedLabels.sort((a, b) => b.sp.relIntensity - a.sp.relIntensity);
    const labelBoxes = [];
    for (const item of placedLabels) {
      let lx = Math.max(pad.left + 32, Math.min(W - pad.right - 32, item.x));
      let ly = Math.max(14, item.y - 24);
      const halfW = 32;
      for (let pass = 0; pass < 4; pass++) {
        let moved = false;
        for (const box of labelBoxes) {
          if (Math.abs(lx - box.x) < halfW * 2 && Math.abs(ly - box.y) < 30) {
            if (item.x >= box.x && box.x + halfW * 2 + 4 <= W - pad.right - 32) {
              lx = box.x + halfW * 2 + 4;
            } else if (box.x - halfW * 2 - 4 >= pad.left + 32) {
              lx = box.x - halfW * 2 - 4;
            } else {
              ly = Math.min(pad.top + plotH - 28, box.y + 30);
            }
            moved = true;
          }
        }
        if (!moved) break;
      }
      labelBoxes.push({ x: lx, y: ly });

      svg.appendChild(
        svgEl('rect', {
          x: (lx - 30).toFixed(1),
          y: (ly - 10).toFixed(1),
          width: '60',
          height: '26',
          rx: '3',
          class: 'mol-atom-bg'
        })
      );
      svg.appendChild(
        svgEl('text', { x: lx.toFixed(1), y: ly.toFixed(1), 'text-anchor': 'middle', class: 'stick-label' }, item.sp.mz.toFixed(4))
      );
      svg.appendChild(
        svgEl('text', { x: lx.toFixed(1), y: (ly + 14).toFixed(1), 'text-anchor': 'middle', class: 'stick-sub' }, item.sp.isPrecursor ? '[M+H]+' : `${item.sp.relIntensity.toFixed(0)}%`)
      );
    }

    return { svg, sim };
  }

  function formatDelta(val) {
    const n = Number(val);
    if (Math.abs(n) < 0.00005) return '0.0000 Da';
    return `${n > 0 ? '+' : ''}${n.toFixed(4)} Da`;
  }

  function diffLabelKey(diff) {
    switch (diff) {
      case 'intro': return 'diffIntro';
      case 'easy': return 'diffEasy';
      case 'medium': return 'diffMedium';
      case 'hard': return 'diffHard';
      case 'master': return 'diffMaster';
      default: return 'diffChallenge';
    }
  }

  function renderCalculatorModal() {
    const cardChildren = [
      el('div', { className: 'modal-head' }, [
        el('h2', { className: 'modal-title', textContent: t(state.lang, 'calcTitle') }),
        el('button', {
          type: 'button',
          className: 'btn',
          'data-action': 'close-calc',
          'data-testid': 'calc-close-btn',
          textContent: t(state.lang, 'calcClose')
        })
      ]),
      el('p', { className: 'muted-note', textContent: t(state.lang, 'calcDesc') }),
      el('div', { className: 'calc-row' }, [
        el('input', {
          type: 'text',
          className: 'calc-input mono',
          id: 'calc-delta-input',
          'data-testid': 'calc-delta-input',
          value: state.calcDeltaInput,
          placeholder: t(state.lang, 'calcDeltaPlaceholder')
        }),
        el('button', {
          type: 'button',
          className: 'btn btn-primary',
          'data-action': 'run-delta-calc',
          'data-testid': 'calc-delta-btn',
          textContent: t(state.lang, 'calcMatchBtn')
        })
      ])
    ];

    if (state.calcDeltaResults !== null) {
      const box = el('div', { className: 'calc-output', 'data-testid': 'calc-delta-output' });
      if (state.calcDeltaResults.length === 0) {
        box.appendChild(el('span', { className: 'muted-note', textContent: t(state.lang, 'calcNoMatch') }));
      } else {
        for (const hit of state.calcDeltaResults.slice(0, 6)) {
          box.appendChild(
            el('div', { className: 'calc-hit' }, [
              el('span', { textContent: state.lang === 'ko' ? hit.ko : hit.en }),
              el('span', { className: 'mono', textContent: `${formatDelta(hit.deltaDa)} (err ${hit.errorDa.toFixed(4)})` })
            ])
          );
        }
      }
      cardChildren.push(box);
    }

    cardChildren.push(
      el('div', { className: 'calc-row' }, [
        el('input', {
          type: 'text',
          className: 'calc-input mono',
          id: 'calc-formula-input',
          'data-testid': 'calc-formula-input',
          value: state.calcFormulaInput,
          placeholder: t(state.lang, 'calcFormulaPlaceholder')
        }),
        el('button', {
          type: 'button',
          className: 'btn',
          'data-action': 'run-formula-calc',
          'data-testid': 'calc-formula-btn',
          textContent: t(state.lang, 'calcFormulaBtn')
        })
      ])
    );

    if (state.calcFormulaResult !== null) {
      const fBox = el('div', { className: 'calc-output mono', 'data-testid': 'calc-formula-output' });
      if (state.calcFormulaResult.error) {
        fBox.appendChild(el('span', { className: 'muted-note', textContent: t(state.lang, 'calcFormulaError') }));
      } else {
        const r = state.calcFormulaResult;
        fBox.appendChild(el('div', { textContent: `Formula: ${r.formula} | Neutral: ${r.neutral.toFixed(4)} Da` }));
        fBox.appendChild(el('div', { textContent: `[M+H]+: ${r.mhPlus.toFixed(4)} | [M+Na]+: ${r.mNaPlus.toFixed(4)} | [M-H]-: ${r.mMinusH.toFixed(4)}` }));
        fBox.appendChild(el('div', { textContent: `Isotopes ([M+H]+): M 100% | M+1 ${r.m1}% | M+2 ${r.m2}%` }));
      }
      cardChildren.push(fBox);
    }

    return el('div', { className: 'modal-backdrop', 'data-action': 'backdrop-close', 'data-testid': 'calc-modal' }, [
      el('div', { className: 'modal-card', role: 'dialog', 'aria-modal': 'true' }, cardChildren)
    ]);
  }

  function render() {
    applyThemeAndLang();
    const c = state.activeCase;
    const peak = getSelectedPeak();
    const s1Solved = EPISODES.filter((ep) => Boolean(state.progress.cleared[ep.id])).length;
    const s2Solved = S2_CATALOG.filter((ep) => Boolean(state.progress.cleared[ep.id])).length;
    const seasonEpisodes = getSeasonEpisodes(state.season);
    const cleared = pack => pack.filter(e => state.progress.cleared[e.id]).length;
    const packProgress = `${state.lang === 'ko' ? '시즌 2' : 'S2'} ${s2Solved}/${S2_CATALOG.length}`;
    const solvedEpisodes = state.season === 2 ? s2Solved : s1Solved;
    const isCaseCleared = Boolean(state.progress.cleared[c.id]) || Boolean(state.lastVerdict?.passed);

    // 1. Topbar — Season Selector + Case Tabs
    const seasonTabs = [
      el(
        'button',
        {
          type: 'button',
          className: `season-tab${state.season === 1 ? ' active' : ''}`,
          'data-action': 'select-season',
          'data-season': '1',
          'data-testid': 'season-tab-1',
          'aria-pressed': state.season === 1 ? 'true' : 'false'
        },
        [
          el('span', { textContent: t(state.lang, 'season1Tab') }),
          el('span', { className: 'season-count mono', textContent: `${s1Solved}/6` })
        ]
      ),
      el(
        'button',
        {
          type: 'button',
          className: `season-tab season-tab-s2${state.season === 2 ? ' active' : ''}`,
          'data-action': 'select-season',
          'data-season': '2',
          'data-testid': 'season-tab-2',
          'aria-pressed': state.season === 2 ? 'true' : 'false'
        },
        [
          el('span', { textContent: t(state.lang, 'season2Tab') }),
          el('span', { className: 'season-count mono', textContent: `${s2Solved}/${S2_CATALOG.length}` })
        ]
      )
    ];

    const caseTabs = seasonEpisodes.map((ep) => {
      const isSolved = Boolean(state.progress.cleared[ep.id]);
      const isActive = state.mode === 'episode' && state.caseId === ep.id;
      return el(
        'button',
        {
          type: 'button',
          className: `case-tab${isActive ? ' active' : ''}${isSolved ? ' solved' : ''}`,
          'data-action': 'select-case',
          'data-case-id': ep.id,
          'data-testid': `case-tab-${ep.id}`,
          'aria-pressed': isActive ? 'true' : 'false'
        },
        [
          el('span', { className: 'case-status-dot' }),
          el('span', { className: 'mono', textContent: ep.code }),
          el('span', { className: 'case-diff-tag', textContent: t(state.lang, diffLabelKey(ep.difficulty)) })
        ]
      );
    });

    caseTabs.push(
      el(
        'button',
        {
          type: 'button',
          className: `case-tab${state.mode === 'seed' ? ' active' : ''}`,
          'data-action': 'select-seed-mode',
          'data-testid': 'case-tab-seed',
          'aria-pressed': state.mode === 'seed' ? 'true' : 'false'
        },
        [
          el('span', { className: 'case-status-dot' }),
          el('span', { textContent: t(state.lang, 'seedChallenge') })
        ]
      )
    );

    const topbarChildren = [
      el('div', { className: 'topbar-row' }, [
        el('div', { className: 'brand-wrap' }, [
          el('div', { className: 'brand-icon' }, [createBrandIconSvg()]),
          el('div', { className: 'brand-text' }, [
            el('h1', { className: 'brand-title', textContent: t(state.lang, 'appTitle') }),
            el('p', { className: 'brand-subtitle', textContent: t(state.lang, 'appSubtitle') })
          ])
        ]),
        el('div', { className: 'topbar-actions' }, [
          el('span', { className: 'progress-pill mono', 'data-testid': 'progress-badge' }, [
            el('span', { className: 'progress-dot' }),
            `${state.season === 2 ? packProgress : solvedEpisodes + '/6'} ${t(state.lang, 'clearedBadge')}`
          ]),
          el('button', {
            type: 'button',
            className: `btn${state.showGuide ? ' btn-active' : ''}`,
            'data-action': 'toggle-guide',
            'data-testid': 'guide-toggle-btn',
            textContent: state.showGuide ? t(state.lang, 'guideHide') : t(state.lang, 'guideShow')
          }),
          el('button', {
            type: 'button',
            className: `btn${state.cutsceneModalOpen ? ' btn-active' : ''}`,
            'data-action': 'open-cutscene-modal',
            'data-cutscene-id': state.cutsceneId,
            'data-testid': 'open-cutscene-btn',
            textContent: t(state.lang, 'cutsceneBtn')
          }),
          el('button', {
            type: 'button',
            className: 'btn',
            'data-action': 'open-calc',
            'data-testid': 'open-calc-btn',
            textContent: t(state.lang, 'deltaCalcBtn')
          }),
          el('button', {
            type: 'button',
            className: 'btn mono',
            'data-action': 'toggle-lang',
            'data-testid': 'lang-toggle-btn',
            textContent: state.lang === 'ko' ? 'EN' : 'KO'
          }),
          el('button', {
            type: 'button',
            className: 'btn',
            'data-action': 'toggle-theme',
            'data-testid': 'theme-toggle-btn',
            textContent: state.theme === 'dark' ? t(state.lang, 'themeLight') : t(state.lang, 'themeDark')
          }),
          el('button', {
            type: 'button',
            className: 'btn btn-danger',
            'data-action': 'reset-progress',
            'data-testid': 'reset-btn',
            textContent: t(state.lang, 'resetBtn')
          })
        ])
      ]),
      el('div', { className: 'season-strip', role: 'tablist', 'aria-label': t(state.lang, 'seasonNavLabel'), 'data-testid': 'season-strip' }, seasonTabs),
      el('div', { className: 'case-strip', role: 'tablist', 'aria-label': 'Cases' }, caseTabs)
    ];

    if (state.mode === 'seed') {
      topbarChildren.push(
        el('div', { className: 'seed-controls', 'data-testid': 'seed-controls' }, [
          el('input', {
            type: 'text',
            className: 'seed-input mono',
            id: 'seed-input',
            'data-testid': 'seed-input',
            value: state.seedCode,
            placeholder: t(state.lang, 'seedPlaceholder')
          }),
          el('button', {
            type: 'button',
            className: 'btn btn-primary',
            'data-action': 'apply-seed',
            'data-testid': 'seed-apply-btn',
            textContent: t(state.lang, 'seedApply')
          }),
          el('button', {
            type: 'button',
            className: 'btn',
            'data-action': 'random-seed',
            'data-testid': 'seed-random-btn',
            textContent: t(state.lang, 'seedRandom')
          })
        ])
      );
    }

    const topbar = el('header', { className: 'topbar' }, topbarChildren);

    // 2. First-10-Seconds 3-Step Mission Guide + Briefing Strip
    const guideBox = state.showGuide
      ? el('section', { className: 'guide-strip', 'data-testid': 'onboarding-guide', 'aria-label': t(state.lang, 'guideTitle') }, [
          el('div', { className: 'guide-head' }, [
            el('strong', { className: 'guide-title', textContent: t(state.lang, 'guideTitle') }),
            el('button', {
              type: 'button',
              className: 'guide-dismiss',
              'data-action': 'toggle-guide',
              'data-testid': 'guide-dismiss-btn',
              textContent: t(state.lang, 'guideHide')
            })
          ]),
          el('div', { className: 'guide-steps' }, [
            el('div', { className: 'guide-step', textContent: t(state.lang, 'guideStep1') }),
            el('div', { className: 'guide-step', textContent: t(state.lang, 'guideStep2') }),
            el('div', { className: 'guide-step', textContent: t(state.lang, 'guideStep3') })
          ])
        ])
      : null;

    const hintList = c.hints || [];
    const hintControls = el('div', { className: 'hint-bar', 'data-testid': 'hint-bar' }, [
      el('button', {
        type: 'button',
        className: `btn${state.hintStage > 0 ? ' btn-active' : ''}`,
        'data-action': 'reveal-hint',
        'data-testid': 'hint-btn',
        disabled: state.hintStage >= hintList.length,
        textContent:
          state.hintStage === 0
            ? t(state.lang, 'hintBtnStage1')
            : state.hintStage === 1
              ? t(state.lang, 'hintBtnStage2')
              : t(state.lang, 'hintAllShown')
      }),
      el('span', { className: 'muted-note', textContent: t(state.lang, 'hintPenaltyNote') })
    ]);

    const hintCards =
      state.hintStage > 0
        ? el(
            'div',
            { className: 'hint-list', 'data-testid': 'hint-list', 'aria-live': 'polite' },
            hintList.slice(0, state.hintStage).map((h, idx) =>
              el('div', { className: 'hint-card', 'data-testid': `hint-stage-${idx + 1}`, textContent: pickLang(h, state.lang) })
            )
          )
        : null;

    const briefing = el('section', { className: 'briefing-strip', 'data-testid': 'briefing-strip' }, [
      el('div', { className: 'briefing-head' }, [
        el('h2', { className: 'briefing-title', textContent: `${c.code} · ${pickLang(c.title, state.lang)}` }),
        el('span', { className: 'briefing-sub', textContent: pickLang(c.subtitle, state.lang) })
      ]),
      el('p', { className: 'briefing-body', textContent: pickLang(c.briefing, state.lang) }),
      hintControls,
      hintCards
    ]);

    // 3. Upper-Left Panel: Chromatogram Viewer
    const legendItems = [
      el('span', { className: 'legend-item' }, [
        el('span', { className: `legend-swatch ${state.detector === 'tic' ? 'sw-tic' : 'sw-uv'}` }),
        state.detector === 'tic' ? t(state.lang, 'legendTic') : t(state.lang, 'legendUv')
      ])
    ];
    if (state.showBlank) {
      legendItems.push(
        el('span', { className: 'legend-item' }, [
          el('span', { className: 'legend-swatch sw-blank' }),
          t(state.lang, 'legendBlank')
        ])
      );
    }
    if (state.showDiluentAlt) {
      const ctrlLegend = c.diluentInfo.buttonPrefix
        ? `${pickLang(c.diluentInfo.buttonPrefix, state.lang)} ${state.lang === 'ko' ? '점선' : 'dashed'}`
        : t(state.lang, 'legendDiluent');
      legendItems.push(
        el('span', { className: 'legend-item' }, [
          el('span', { className: 'legend-swatch sw-diluent' }),
          ctrlLegend
        ])
      );
    }

    const chromHidden = state.mobileTab !== 'all' && state.mobileTab !== 'chrom';
    const chromPanel = el('section', { className: `panel${chromHidden ? ' mob-hidden' : ''}`, 'data-testid': 'panel-chrom' }, [
      el('div', { className: 'panel-header' }, [
        el('h2', { className: 'panel-title' }, [
          el('span', { className: 'panel-indicator' }),
          t(state.lang, 'panelChrom')
        ]),
        el('div', { className: 'chip-group' }, [
          el('button', {
            type: 'button',
            className: `chip${state.detector === 'uv' ? ' active' : ''}`,
            'data-action': 'set-detector',
            'data-detector': 'uv',
            'data-testid': 'det-uv-btn',
            textContent: t(state.lang, 'modeUv')
          }),
          el('button', {
            type: 'button',
            className: `chip${state.detector === 'tic' ? ' active-amber' : ''}`,
            'data-action': 'set-detector',
            'data-detector': 'tic',
            'data-testid': 'det-tic-btn',
            textContent: t(state.lang, 'modeTic')
          }),
          el('button', {
            type: 'button',
            className: `chip${state.showBlank ? ' active' : ''}`,
            'data-action': 'toggle-blank',
            'data-testid': 'toggle-blank-btn',
            textContent: t(state.lang, 'toggleBlank')
          }),
          el('button', {
            type: 'button',
            className: `chip${state.showDiluentAlt ? ' active-sky' : ''}`,
            'data-action': 'toggle-diluent',
            'data-testid': 'toggle-diluent-btn',
            textContent: `${c.diluentInfo.buttonPrefix ? pickLang(c.diluentInfo.buttonPrefix, state.lang) : t(state.lang, 'toggleDiluent')}: ${pickLang(c.diluentInfo.altLabel, state.lang)}`
          })
        ])
      ]),
      el('div', { className: 'plot-frame' }, [
        buildChromatogramSvg(),
        el('div', { className: 'plot-legend', 'data-testid': 'chrom-legend' }, legendItems)
      ]),
      el('div', { className: 'peak-pills' }, c.peaks.map((pk) =>
        el('button', {
          type: 'button',
          className: `peak-pill mono${pk.id === peak.id ? ' selected' : ''}${pk.role === 'unknown' ? ' unknown-pill' : ''}`,
          'data-action': 'select-peak',
          'data-peak-id': pk.id,
          'data-testid': `peak-pill-${pk.id}`,
          textContent: `${pickLang(pk.label, state.lang)} · RT ${pk.rt.toFixed(2)}m (RRT ${pk.rrt.toFixed(2)}, ${pk.areaPct}%)`
        })
      )),
      el('div', { className: 'metric-bar' }, [
        el('div', { className: 'metric-cell' }, [
          el('span', { className: 'metric-k', textContent: t(state.lang, 'selectedPeak') }),
          el('span', { className: 'metric-v', textContent: pickLang(peak.label, state.lang) })
        ]),
        el('div', { className: 'metric-cell' }, [
          el('span', { className: 'metric-k', textContent: t(state.lang, 'rtLabel') }),
          el('span', { className: 'metric-v mono', textContent: `${peak.rt.toFixed(2)} min` })
        ]),
        el('div', { className: 'metric-cell' }, [
          el('span', { className: 'metric-k', textContent: t(state.lang, 'rrtLabel') }),
          el('span', { className: 'metric-v mono accent', textContent: peak.rrt.toFixed(2) })
        ]),
        el('div', { className: 'metric-cell' }, [
          el('span', { className: 'metric-k', textContent: t(state.lang, 'areaLabel') }),
          el('span', { className: 'metric-v mono amber', textContent: `${peak.areaPct}%` })
        ])
      ]),
      el('p', { className: 'muted-note', textContent: t(state.lang, 'clickPeakHint') })
    ]);

    // 4. Upper-Right Panel: HRMS & CID MS/MS Oscilloscope
    const msChildren = [
      el('div', { className: 'panel-header' }, [
        el('h2', { className: 'panel-title' }, [
          el('span', { className: 'panel-indicator' }),
          t(state.lang, 'panelMs')
        ]),
        el('div', { className: 'chip-group' }, [
          el('button', {
            type: 'button',
            className: `chip${state.msTab === 'ms1' ? ' active' : ''}`,
            'data-action': 'set-ms-tab',
            'data-ms-tab': 'ms1',
            'data-testid': 'ms-tab-ms1',
            textContent: t(state.lang, 'tabMs1')
          }),
          el('button', {
            type: 'button',
            className: `chip${state.msTab === 'ms2' ? ' active-sky' : ''}`,
            'data-action': 'set-ms-tab',
            'data-ms-tab': 'ms2',
            'data-testid': 'ms-tab-ms2',
            textContent: t(state.lang, 'tabMs2')
          })
        ])
      ])
    ];

    const showPeakFormula = peak.role === 'api' || isCaseCleared;
    const peakEnv = computeIsotopeEnvelope(peak.formula, 'M+H', 4);
    msChildren.push(
      el('div', { className: 'metric-bar' }, [
        el('div', { className: 'metric-cell' }, [
          el('span', { className: 'metric-k', textContent: t(state.lang, 'exactMass') }),
          el('span', { className: 'metric-v mono accent', 'data-testid': 'ms-exact-mh', textContent: peak.mhPlus.toFixed(4) })
        ]),
        el('div', { className: 'metric-cell' }, [
          el('span', { className: 'metric-k', textContent: t(state.lang, 'deltaFromApi') }),
          el('span', { className: 'metric-v mono amber', 'data-testid': 'ms-delta-da', textContent: formatDelta(peak.deltaDa) })
        ]),
        el('div', { className: 'metric-cell' }, [
          el('span', { className: 'metric-k', textContent: 'M+2 / M' }),
          el('span', { className: 'metric-v mono', 'data-testid': 'ms-m2-ratio', textContent: `${peakEnv[2].relIntensity.toFixed(1)}%` })
        ]),
        el('div', { className: 'metric-cell' }, [
          el('span', { className: 'metric-k', textContent: t(state.lang, 'formulaLabel') }),
          el('span', { className: 'metric-v mono', textContent: showPeakFormula ? peak.formula : (state.lang === 'ko' ? '미확인 (???)' : '??? (Unknown)') })
        ])
      ])
    );

    if (state.msTab === 'ms1') {
      const { svg: ms1Svg, env } = buildMs1Svg(peak);
      msChildren.push(el('div', { className: 'plot-frame' }, [ms1Svg]));

      const tbody = el('tbody', {}, env.slice(0, 4).map((iso) =>
        el('tr', {}, [
          el('td', { className: 'mono', textContent: iso.label }),
          el('td', { className: 'mono', textContent: iso.mz.toFixed(4) }),
          el('td', { className: 'mono', textContent: `${iso.relIntensity.toFixed(2)}%` })
        ])
      ));
      msChildren.push(
        el('div', { className: 'data-table-wrap' }, [
          el('table', { className: 'data-table' }, [
            el('thead', {}, [
              el('tr', {}, [
                el('th', { textContent: t(state.lang, 'isoTableOffset') }),
                el('th', { textContent: t(state.lang, 'isoTableMz') }),
                el('th', { textContent: t(state.lang, 'isoTableRel') })
              ])
            ]),
            tbody
          ])
        ])
      );
    } else {
      const { svg: ms2Svg, sim } = buildMs2Svg(peak);
      msChildren.push(
        el('div', { className: 'cid-bar' }, [
          el('label', { className: 'cid-label', for: 'cid-slider', textContent: t(state.lang, 'cidEnergy') }),
          el('input', {
            type: 'range',
            id: 'cid-slider',
            className: 'cid-slider',
            'data-testid': 'cid-slider',
            min: '10',
            max: '45',
            step: '1',
            value: String(state.cidEv)
          }),
          el('span', { className: 'cid-readout mono', 'data-testid': 'cid-readout', textContent: `${state.cidEv} eV` }),
          el('span', {
            className: 'cid-survival mono',
            'data-testid': 'cid-survival',
            textContent: `${t(state.lang, 'precursorSurvival')}: ${sim.precursorSurvivalPct}%`
          })
        ])
      );
      msChildren.push(el('div', { className: 'plot-frame' }, [ms2Svg]));

      const tbody = el('tbody', {}, sim.peaks.map((sp) =>
        el('tr', {}, [
          el('td', { className: 'mono', textContent: sp.mz.toFixed(4) }),
          el('td', { className: 'mono', textContent: sp.isPrecursor ? 'Precursor' : `-${sp.neutralLoss.toFixed(4)}` }),
          el('td', { textContent: pickLang(sp.annotation, state.lang) || sp.label }),
          el('td', { className: 'mono', textContent: `${sp.relIntensity.toFixed(1)}%` })
        ])
      ));
      msChildren.push(
        el('div', { className: 'data-table-wrap' }, [
          el('table', { className: 'data-table' }, [
            el('thead', {}, [
              el('tr', {}, [
                el('th', { textContent: t(state.lang, 'fragTableMz') }),
                el('th', { textContent: t(state.lang, 'fragTableLoss') }),
                el('th', { textContent: t(state.lang, 'fragTableNote') }),
                el('th', { textContent: '%' })
              ])
            ]),
            tbody
          ])
        ])
      );
    }

    const msHidden = state.mobileTab !== 'all' && state.mobileTab !== 'ms';
    const msPanel = el('section', { className: `panel${msHidden ? ' mob-hidden' : ''}`, 'data-testid': 'panel-ms' }, msChildren);

    // 5. Bottom Panel: Process Clues, 2D Suspect Structures & Verdict Deck
    const apiSvg = createMoleculeSvgElement(document, c.api.structureId, {
      highlightDiff: false,
      ariaLabel: pickLang(c.api.name, state.lang)
    });

    const clueColumn = el('div', { className: 'clue-column' }, [
      el('div', { className: 'subcard' }, [
        el('h3', { className: 'subcard-title', textContent: t(state.lang, 'apiRefCard') }),
        el('div', { className: 'mol-box' }, [apiSvg]),
        el('div', { className: 'suspect-name', textContent: pickLang(c.api.name, state.lang) }),
        el('div', { className: 'suspect-meta mono' }, [
          el('span', { className: 'meta-tag', textContent: c.api.formula }),
          el('span', { className: 'meta-tag', textContent: `[M+H]+ ${c.api.mhPlus.toFixed(4)}` }),
          el('span', { className: 'meta-tag', textContent: `M+2 ${c.api.mPlus2Rel.toFixed(1)}%` })
        ])
      ]),
      el('div', { className: 'subcard', 'data-testid': 'batch-log-card' }, [
        el('h3', { className: 'subcard-title', textContent: t(state.lang, 'tabBrief') }),
        el(
          'ul',
          { className: 'log-list' },
          pickLang(c.batchLog, state.lang).map((line) => el('li', { textContent: line }))
        )
      ])
    ]);

    const suspectCards = c.suspects.map((s, idx) => {
      const selected = state.selSuspect === s.id;
      const molSvg = createMoleculeSvgElement(document, s.structureId, {
        highlightDiff: state.highlightDiff,
        ariaLabel: pickLang(s.name, state.lang)
      });
      return el(
        'button',
        {
          type: 'button',
          className: `suspect-card${selected ? ' selected' : ''}`,
          'data-action': 'select-suspect',
          'data-suspect-id': s.id,
          'data-testid': `suspect-${s.id}`,
          'aria-pressed': selected ? 'true' : 'false'
        },
        [
          el('div', { className: 'suspect-head' }, [
            el('span', { className: 'suspect-title-row' }, [
              el('span', { className: 'keycap mono', textContent: String(idx + 1) }),
              el('span', { className: 'suspect-name', textContent: pickLang(s.name, state.lang) })
            ]),
            el('span', { className: 'suspect-radio' })
          ]),
          el('div', { className: 'mol-box' }, [molSvg]),
          el('div', { className: 'suspect-meta mono' }, [
            el('span', { className: 'meta-tag', textContent: s.formula }),
            el('span', { className: 'meta-tag', textContent: `[M+H]+ ${s.mhPlus.toFixed(4)}` }),
            el('span', { className: 'meta-tag', textContent: `Δ ${formatDelta(s.deltaDa)}` }),
            el('span', { className: 'meta-tag', textContent: `M+2 ${s.mPlus2Rel.toFixed(1)}%` })
          ]),
          el('span', { className: 'suspect-hint', textContent: pickLang(s.hint, state.lang) })
        ]
      );
    });

    const pathwayBtns = c.pathways.map((p) => {
      const selected = state.selPathway === p.id;
      return el(
        'button',
        {
          type: 'button',
          className: `choice-btn${selected ? ' selected' : ''}`,
          'data-action': 'select-pathway',
          'data-pathway-id': p.id,
          'data-testid': `pathway-${p.id}`,
          'aria-pressed': selected ? 'true' : 'false'
        },
        [el('span', { className: 'choice-dot' }), el('span', { textContent: pickLang(p, state.lang) })]
      );
    });

    const capaBtns = c.capas.map((cp) => {
      const selected = state.selCapa === cp.id;
      return el(
        'button',
        {
          type: 'button',
          className: `choice-btn${selected ? ' selected' : ''}`,
          'data-action': 'select-capa',
          'data-capa-id': cp.id,
          'data-testid': `capa-${cp.id}`,
          'aria-pressed': selected ? 'true' : 'false'
        },
        [el('span', { className: 'choice-dot' }), el('span', { textContent: pickLang(cp, state.lang) })]
      );
    });

    const verdictColChildren = [
      el('div', {}, [
        el('div', { className: 'section-label' }, [
          el('span', { textContent: t(state.lang, 'selectSuspect') }),
          el('button', {
            type: 'button',
            className: `chip${state.highlightDiff ? ' active-amber' : ''}`,
            'data-action': 'toggle-highlight',
            'data-testid': 'toggle-highlight-btn',
            textContent: t(state.lang, 'toggleHighlight')
          })
        ]),
        el('div', { className: 'suspect-grid' }, suspectCards)
      ]),
      el('div', { className: 'choice-grid' }, [
        el('div', {}, [
          el('div', { className: 'section-label', textContent: t(state.lang, 'selectPathway') }),
          el('div', { className: 'choice-list' }, pathwayBtns)
        ]),
        el('div', {}, [
          el('div', { className: 'section-label', textContent: t(state.lang, 'selectCapa') }),
          el('div', { className: 'choice-list' }, capaBtns)
        ])
      ]),
      el('div', { className: 'verdict-actions' }, [
        el('button', {
          type: 'button',
          className: 'btn btn-primary',
          'data-action': 'submit-verdict',
          'data-testid': 'submit-verdict-btn',
          textContent: t(state.lang, 'submitVerdict')
        }),
        el('span', { className: 'shortcut-note mono', 'data-testid': 'shortcut-bar', textContent: t(state.lang, 'shortcutBar') }),
        state.validationMsg
          ? el('span', { className: 'warning-msg', 'data-testid': 'validation-msg', 'aria-live': 'polite', textContent: state.validationMsg })
          : null
      ])
    ];

    if (state.lastVerdict) {
      const v = state.lastVerdict;
      const nextBtn =
        state.mode === 'episode' && seasonEpisodes.findIndex((e) => e.id === state.caseId) < seasonEpisodes.length - 1
          ? el('button', {
              type: 'button',
              className: 'btn btn-primary',
              'data-action': 'next-case',
              'data-testid': 'next-case-btn',
              textContent: t(state.lang, 'nextCaseBtn')
            })
          : el('button', {
              type: 'button',
              className: 'btn',
              'data-action': 'random-seed',
              'data-testid': 'next-seed-btn',
              textContent: t(state.lang, 'seedRandom')
            });

      const verdictCutscene = getCutsceneById(v.passed ? 'ending_solved' : 'ending_hold');
      const reducedMotionVerdict = isReducedMotionPreferred(window);

      verdictColChildren.push(
        el('div', { className: `result-box ${v.passed ? 'pass' : 'fail'}`, 'data-testid': 'verdict-result' }, [
          el('div', { className: 'result-head' }, [
            el('h3', { className: 'result-title', textContent: v.passed ? t(state.lang, 'verdictPass') : t(state.lang, 'verdictPartial') }),
            el('span', {
              className: 'rank-badge mono',
              'data-testid': 'verdict-rank',
              textContent: `${t(state.lang, 'rankLabel')} ${v.rank} · ${v.score}/100`
            })
          ]),
          createCutsceneCard(document, {
            cutscene: verdictCutscene,
            catalog: getCutsceneCatalog(),
            lang: state.lang,
            reducedMotion: reducedMotionVerdict,
            compact: true,
            showReel: false,
            allowDismiss: false,
            testId: 'verdict-cutscene-card'
          }),
          el('div', { className: 'result-checks' }, [
            el('span', {
              className: `check-pill ${v.suspectOk ? 'ok' : 'bad'}`,
              textContent: `${t(state.lang, 'checkSuspect')}: ${t(state.lang, v.suspectOk ? 'correct' : 'incorrect')}`
            }),
            el('span', {
              className: `check-pill ${v.pathwayOk ? 'ok' : 'bad'}`,
              textContent: `${t(state.lang, 'checkPathway')}: ${t(state.lang, v.pathwayOk ? 'correct' : 'incorrect')}`
            }),
            el('span', {
              className: `check-pill ${v.capaOk ? 'ok' : 'bad'}`,
              textContent: `${t(state.lang, 'checkCapa')}: ${t(state.lang, v.capaOk ? 'correct' : 'incorrect')}`
            })
          ]),
          (() => {
            const fr = SignalPeakAudit.evaluateCaseForensics(c, LCMS_FORENSIC_PRACTICE, state.lang);
            return fr ? ForensicDebriefDom.render(document, fr, { lang: state.lang, testId: 'verdict-forensic-card' }) : null;
          })(),
          v.passed
            ? el('div', { className: 'explanation-box', 'data-testid': 'verdict-explanation' }, [
                el('h4', { className: 'explanation-title', textContent: t(state.lang, 'explanationTitle') }),
                el('p', { className: 'explanation-body', textContent: pickLang(c.explanation, state.lang) }),
                c.cmcReport
                  ? el('div', { className: 'cmc-grid', 'data-testid': 'cmc-report' }, [
                      el('div', { className: 'cmc-item' }, [
                        el('strong', { className: 'cmc-label', textContent: t(state.lang, 'cmcMechTitle') }),
                        el('p', { className: 'cmc-text', textContent: pickLang(c.cmcReport.mechanism, state.lang) })
                      ]),
                      el('div', { className: 'cmc-item' }, [
                        el('strong', { className: 'cmc-label', textContent: t(state.lang, 'cmcPrevTitle') }),
                        el('p', { className: 'cmc-text', textContent: pickLang(c.cmcReport.prevention, state.lang) })
                      ]),
                      el('div', { className: 'cmc-item' }, [
                        el('strong', { className: 'cmc-label', textContent: t(state.lang, 'cmcRegTitle') }),
                        el('p', { className: 'cmc-text', textContent: pickLang(c.cmcReport.regulatory, state.lang) })
                      ])
                    ])
                  : null,
                c.literatureEvidence
                  ? el('div', { className: 'lit-evidence-card', 'data-testid': 'literature-evidence-card' }, [
                      el('div', { className: 'lit-head' }, [
                        el('h5', { className: 'lit-title', textContent: t(state.lang, 'litCardTitle') }),
                        el(
                          'div',
                          { className: 'lit-citations' },
                          (c.literatureEvidence.citations || []).map((cite) =>
                            el('span', { className: 'lit-cite-chip mono', textContent: cite })
                          )
                        )
                      ]),
                      el('div', { className: 'lit-metric-pill mono' }, [
                        el('span', { className: 'lit-metric-k', textContent: `${t(state.lang, 'litMetricLabel')}: ` }),
                        el('span', { textContent: pickLang(c.literatureEvidence.keyMetric, state.lang) })
                      ]),
                      el('p', { className: 'lit-summary', textContent: pickLang(c.literatureEvidence.summary, state.lang) }),
                      el('div', { className: 'lit-tip-box' }, [
                        el('strong', { className: 'lit-tip-label', textContent: t(state.lang, 'litQcTipLabel') }),
                        el('p', { className: 'lit-tip-text', textContent: pickLang(c.literatureEvidence.qcTip, state.lang) })
                      ])
                    ])
                  : null
              ])
            : null,
          el('div', { className: 'verdict-actions' }, [v.passed ? nextBtn : null])
        ])
      );
    }

    const investHidden = state.mobileTab !== 'all' && state.mobileTab !== 'verdict';
    const investPanel = el('section', { className: `panel${investHidden ? ' mob-hidden' : ''}`, 'data-testid': 'panel-invest' }, [
      el('div', { className: 'panel-header' }, [
        el('h2', { className: 'panel-title' }, [
          el('span', { className: 'panel-indicator' }),
          t(state.lang, 'panelInvest')
        ])
      ]),
      el('div', { className: 'invest-layout' }, [clueColumn, el('div', { className: 'verdict-column' }, verdictColChildren)])
    ]);

    const mobileTabs = el('nav', { className: 'mobile-panel-tabs', 'aria-label': 'Mobile panel navigation', 'data-testid': 'mobile-panel-tabs' }, [
      ['all', 'mobTabAll'],
      ['chrom', 'mobTabChrom'],
      ['ms', 'mobTabMs'],
      ['verdict', 'mobTabVerdict']
    ].map(([tabKey, labelKey]) =>
      el('button', {
        type: 'button',
        className: `mob-tab${state.mobileTab === tabKey ? ' active' : ''}`,
        'data-action': 'set-mobile-tab',
        'data-mobile-tab': tabKey,
        'data-testid': `mob-tab-${tabKey}`,
        'aria-pressed': state.mobileTab === tabKey ? 'true' : 'false',
        textContent: t(state.lang, labelKey)
      })
    ));

    const cutsceneCatalog = getCutsceneCatalog();
    const activeCutscene = getCutsceneById(state.cutsceneId);
    const reducedMotion = isReducedMotionPreferred(window);
    const cutsceneCard = state.cutsceneCardVisible
      ? createCutsceneCard(document, {
          cutscene: activeCutscene,
          catalog: cutsceneCatalog,
          lang: state.lang,
          reducedMotion,
          compact: false,
          showReel: true,
          allowDismiss: true,
          testId: 'cutscene-card'
        })
      : null;

    const shell = el('main', { className: 'app-shell' }, [
      topbar,
      guideBox,
      cutsceneCard,
      briefing,
      mobileTabs,
      el('div', { className: 'instrument-grid' }, [chromPanel, msPanel]),
      investPanel,
      state.calcOpen ? renderCalculatorModal() : null,
      state.cutsceneModalOpen
        ? createCutsceneModal(document, {
            cutscene: activeCutscene,
            catalog: cutsceneCatalog,
            lang: state.lang,
            reducedMotion
          })
        : null
    ]);

    root.replaceChildren(shell);
  }

  // Event delegation (zero inline onclick)
  root.addEventListener('click', (evt) => {
    const target = evt.target.closest('[data-action]');
    if (!target) return;
    const action = target.getAttribute('data-action');

    switch (action) {
      case 'select-season': {
        const nextSeason = Number.parseInt(target.getAttribute('data-season') || '1', 10) === 2 ? 2 : 1;
        state.season = nextSeason;
        state.mode = 'episode';
        const list = getSeasonEpisodes(nextSeason);
        if (!list.some((ep) => ep.id === state.caseId)) {
          state.caseId = list[0].id;
        }
        loadCurrentCase(true);
        render();
        break;
      }
      case 'select-case': {
        state.mode = 'episode';
        state.caseId = target.getAttribute('data-case-id') || 'case-01';
        loadCurrentCase(true);
        render();
        break;
      }
      case 'select-seed-mode': {
        state.mode = 'seed';
        loadCurrentCase(true);
        render();
        break;
      }
      case 'apply-seed': {
        const inp = document.getElementById('seed-input');
        state.seedCode = sanitizeSeedInput(inp ? inp.value : state.seedCode);
        state.mode = 'seed';
        loadCurrentCase(true);
        render();
        break;
      }
      case 'random-seed': {
        const randTag = `SEED-${Math.floor(100000 + Math.random() * 900000)}`;
        state.seedCode = sanitizeSeedInput(randTag);
        state.mode = 'seed';
        loadCurrentCase(true);
        render();
        break;
      }
      case 'set-detector': {
        const det = target.getAttribute('data-detector');
        if (det === 'uv' || det === 'tic') {
          state.detector = det;
          render();
        }
        break;
      }
      case 'toggle-blank': {
        state.showBlank = !state.showBlank;
        render();
        break;
      }
      case 'toggle-diluent': {
        state.showDiluentAlt = !state.showDiluentAlt;
        render();
        break;
      }
      case 'select-peak': {
        const pkId = target.getAttribute('data-peak-id');
        if (pkId) {
          state.selectedPeakId = pkId;
          render();
        }
        break;
      }
      case 'set-ms-tab': {
        const tab = target.getAttribute('data-ms-tab');
        if (tab === 'ms1' || tab === 'ms2') {
          state.msTab = tab;
          if (tab === 'ms2') state.cutsceneId = 'alert_peak';
          render();
        }
        break;
      }
      case 'toggle-highlight': {
        state.highlightDiff = !state.highlightDiff;
        render();
        break;
      }
      case 'select-suspect': {
        state.selSuspect = target.getAttribute('data-suspect-id') || '';
        state.validationMsg = '';
        render();
        break;
      }
      case 'select-pathway': {
        state.selPathway = target.getAttribute('data-pathway-id') || '';
        state.validationMsg = '';
        render();
        break;
      }
      case 'select-capa': {
        state.selCapa = target.getAttribute('data-capa-id') || '';
        state.validationMsg = '';
        render();
        break;
      }
      case 'set-mobile-tab': {
        const mtab = target.getAttribute('data-mobile-tab');
        if (mtab === 'all' || mtab === 'chrom' || mtab === 'ms' || mtab === 'verdict') {
          state.mobileTab = mtab;
          render();
        }
        break;
      }
      case 'toggle-guide': {
        state.showGuide = !state.showGuide;
        render();
        break;
      }
      case 'reveal-hint': {
        const maxHints = (state.activeCase.hints || []).length;
        if (state.hintStage < maxHints) {
          state.hintStage += 1;
          render();
        }
        break;
      }
      case 'submit-verdict': {
        if (!state.selSuspect || !state.selPathway || !state.selCapa) {
          state.validationMsg = t(state.lang, 'selectAllWarning');
          render();
          break;
        }
        state.attempts += 1;
        state.validationMsg = '';
        const res = evaluateVerdict(
          state.activeCase,
          { suspectId: state.selSuspect, pathwayId: state.selPathway, capaId: state.selCapa },
          { attempts: state.attempts, usedHints: state.hintStage > 0 }
        );
        state.lastVerdict = res;
        state.cutsceneId = res.passed ? 'ending_solved' : 'ending_hold';
        if (res.passed) {
          state.progress.cleared[state.activeCase.id] = {
            rank: res.rank,
            score: res.score,
            attempts: state.attempts,
            clearedAt: new Date().toISOString()
          };
          if (state.activeCase.isSeedMode) {
            state.progress.seedClearedCount += 1;
          }
          saveProgress(window.localStorage, state.progress);
        }
        render();
        break;
      }
      case 'next-case': {
        const list = getSeasonEpisodes(state.season);
        const idx = list.findIndex((e) => e.id === state.caseId);
        if (idx >= 0 && idx + 1 < list.length) {
          state.mode = 'episode';
          state.caseId = list[idx + 1].id;
          loadCurrentCase(true);
          render();
        }
        break;
      }
      case 'toggle-lang': {
        state.lang = state.lang === 'ko' ? 'en' : 'ko';
        render();
        break;
      }
      case 'toggle-theme': {
        state.theme = state.theme === 'dark' ? 'light' : 'dark';
        render();
        break;
      }
      case 'reset-progress': {
        state.progress = resetProgress(window.localStorage);
        state.lastVerdict = null;
        state.selSuspect = '';
        state.selPathway = '';
        state.selCapa = '';
        state.attempts = 0;
        render();
        break;
      }
      case 'open-cutscene-modal': {
        const cid = target.getAttribute('data-cutscene-id');
        if (cid) state.cutsceneId = cid;
        state.cutsceneModalOpen = true;
        render();
        break;
      }
      case 'close-cutscene-modal': {
        state.cutsceneModalOpen = false;
        render();
        break;
      }
      case 'cutscene-backdrop-close': {
        if (evt.target === target) {
          state.cutsceneModalOpen = false;
          render();
        }
        break;
      }
      case 'select-cutscene': {
        const cid = target.getAttribute('data-cutscene-id');
        if (cid) state.cutsceneId = cid;
        render();
        break;
      }
      case 'dismiss-cutscene-card': {
        state.cutsceneCardVisible = false;
        render();
        break;
      }
      case 'open-calc': {
        const pk = getSelectedPeak();
        state.calcDeltaInput = pk.deltaDa.toFixed(4);
        state.calcDeltaResults = lookupDeltaSuggestions(pk.deltaDa, 0.05);
        state.calcFormulaInput = state.activeCase.api.formula;
        state.calcFormulaResult = null;
        state.calcOpen = true;
        render();
        break;
      }
      case 'close-calc': {
        state.calcOpen = false;
        render();
        break;
      }
      case 'backdrop-close': {
        if (evt.target === target) {
          state.calcOpen = false;
          render();
        }
        break;
      }
      case 'run-delta-calc': {
        const inp = document.getElementById('calc-delta-input');
        state.calcDeltaInput = inp ? inp.value.trim().slice(0, 24) : '';
        const val = Number.parseFloat(state.calcDeltaInput);
        state.calcDeltaResults = Number.isFinite(val) ? lookupDeltaSuggestions(val, 0.05) : [];
        render();
        break;
      }
      case 'run-formula-calc': {
        const inp = document.getElementById('calc-formula-input');
        const cleaned = sanitizeFormulaInput(inp ? inp.value : '');
        state.calcFormulaInput = cleaned;
        try {
          parseFormula(cleaned);
          const ions = computeIonMasses(cleaned);
          const env = computeIsotopeEnvelope(cleaned, 'M+H', 2);
          state.calcFormulaResult = {
            formula: cleaned,
            neutral: ions.neutral,
            mhPlus: ions.mhPlus,
            mNaPlus: ions.mNaPlus,
            mMinusH: ions.mMinusH,
            m1: env[1].relIntensity.toFixed(2),
            m2: env[2].relIntensity.toFixed(2)
          };
        } catch {
          state.calcFormulaResult = { error: true };
        }
        render();
        break;
      }
      default:
        break;
    }
  });

  // Global keyboard shortcuts (1-4 suspect pick, H reveal hint, Enter submit verdict, Escape close/skip cutscene or modal)
  document.addEventListener('keydown', (evt) => {
    if (evt.key === 'Escape') {
      if (state.cutsceneModalOpen) {
        state.cutsceneModalOpen = false;
        render();
        return;
      }
      if (state.calcOpen) {
        state.calcOpen = false;
        render();
        return;
      }
      if (state.cutsceneCardVisible) {
        state.cutsceneCardVisible = false;
        render();
        return;
      }
    }
    const activeTag = document.activeElement ? document.activeElement.tagName : '';
    const isTyping = activeTag === 'INPUT' || activeTag === 'TEXTAREA' || activeTag === 'SELECT';
    if (state.cutsceneModalOpen || state.calcOpen || isTyping || evt.metaKey || evt.altKey) return;

    if (evt.key >= '1' && evt.key <= '4') {
      const idx = Number.parseInt(evt.key, 10) - 1;
      const targetSuspect = state.activeCase.suspects[idx];
      if (targetSuspect) {
        evt.preventDefault();
        state.selSuspect = targetSuspect.id;
        state.validationMsg = '';
        render();
      }
      return;
    }
    if (evt.key === 'h' || evt.key === 'H') {
      const maxHints = (state.activeCase.hints || []).length;
      if (state.hintStage < maxHints) {
        evt.preventDefault();
        state.hintStage += 1;
        render();
      }
      return;
    }
    if (evt.key === 'Enter' && activeTag !== 'BUTTON' && activeTag !== 'A') {
      evt.preventDefault();
      const btn = root.querySelector('[data-testid="submit-verdict-btn"]');
      if (btn) btn.click();
    }
  });

  // Keyboard support for SVG peak markers
  root.addEventListener('keydown', (evt) => {
    if (evt.key === 'Enter' || evt.key === ' ') {
      const marker = evt.target.closest('[data-action="select-peak"]');
      if (marker) {
        evt.preventDefault();
        state.selectedPeakId = marker.getAttribute('data-peak-id') || state.selectedPeakId;
        render();
      }
    }
  });

  // Live CID slider updates
  root.addEventListener('input', (evt) => {
    if (evt.target && evt.target.id === 'cid-slider') {
      state.cidEv = Math.max(10, Math.min(45, Number.parseInt(evt.target.value, 10) || 25));
      render();
      const sliderAfter = document.getElementById('cid-slider');
      if (sliderAfter) sliderAfter.focus();
    }
  });

  // Optional validated parent-frame postMessage sync for blog iframe embedding
  window.addEventListener('message', (evt) => {
    const data = evt.data;
    if (evt.origin !== window.location.origin) return;
    if (!data || typeof data !== 'object' || (data.type !== 'lcms-detective-sync' && data.type !== 'jhjoon-blog-theme')) return;
    let changed = false;
    const nextTheme = sanitizeQueryTheme(data.theme);
    if (nextTheme && nextTheme !== state.theme) {
      state.theme = nextTheme;
      changed = true;
    }
    const nextLang = sanitizeQueryLang(data.lang);
    if (nextLang && nextLang !== state.lang) {
      state.lang = nextLang;
      changed = true;
    }
    if (changed) render();
  });

  loadCurrentCase(true);
  render();
}

if (typeof document !== 'undefined') {
  if (document.readyState === 'loading') {
    document.addEventListener('DOMContentLoaded', initApp);
  } else {
    initApp();
  }
}
})();

// Public Blog Embed Origin-Checked Ready Handshake
(function () {
  function notifyReady() {
    try {
      if (window.parent && window.parent !== window && window.location.origin && window.location.origin !== 'null') {
        window.parent.postMessage({ type: 'jhjoon-toy-ready' }, window.location.origin);
      }
    } catch (_) {}
  }
  if (document.readyState === 'loading') {
    document.addEventListener('DOMContentLoaded', notifyReady);
  } else {
    notifyReady();
  }
})();
