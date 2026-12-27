/* ==========================================================================
   JHJ Bot Town v3 — Cat Office Tycoon Edition (60fps Canvas Sprite Game)
   100% Nano Banana 3 Illustrated Sprites via window.JHJ_SPRITE_ATLAS (Zero-Taint)
   12 Cat Breeds × 2 Poses · 14 Illustrated Furniture Props · 4 Decor/UI Sprites
   Honey-Oak & Pastel Sunbeam Interior · WASD Direct Control · Churu Treats
   ========================================================================== */

(function () {
  "use strict";

  var ENGINE = window.JHJ_ISO_ENGINE;
  var SNAPSHOT = window.JHJ_OFFICE_SNAPSHOT || {};
  var ATLAS_DATA = window.JHJ_SPRITE_ATLAS || {};
  var STORAGE_KEY = "jhj_bot_town_v3_cat_office_furniture";
  var COIN_STORAGE_KEY = "jhj_bot_town_v3_paw_coins";

  var COLS = 22;
  var ROWS = 16;
  var PROJ_OPTS = {
    tileW: 54,
    tileH: 27,
    zScale: 24,
    planScale: 42,
    originX: 620,
    originY: 96
  };

  /* ------------------------------------------------------------------------
     1. Sprite Atlas Image Cache (data:image/webp;base64 -> zero file:// taint)
     ------------------------------------------------------------------------ */
  var SPRITE_IMAGES = {};
  var SPRITE_READY_COUNT = 0;

  function preloadSprites() {
    var keys = Object.keys(ATLAS_DATA);
    keys.forEach(function (key) {
      var entry = ATLAS_DATA[key];
      if (!entry || !entry.src) return;
      var img = new Image();
      img.onload = function () {
        SPRITE_READY_COUNT += 1;
        if (SPRITE_READY_COUNT === keys.length && state.cutscene) {
          state.cutscene.render();
        }
      };
      img.src = entry.src;
      SPRITE_IMAGES[key] = img;
    });
  }

  function getSprite(key) {
    var img = SPRITE_IMAGES[key];
    if (img && img.complete && img.naturalWidth > 0) return img;
    return null;
  }

  function getSpriteMeta(key) {
    return ATLAS_DATA[key] || null;
  }

  function computeWalkFrame(phase, frameCount) {
    var count = Math.max(1, frameCount || 8);
    var tau = Math.PI * 2;
    var norm = ((phase % tau) + tau) % tau;
    return Math.floor((norm / tau) * count) % count;
  }

  var reducedMotionMq = window.matchMedia ? window.matchMedia("(prefers-reduced-motion: reduce)") : null;

  function isReducedMotionPreferred() {
    return Boolean(reducedMotionMq && reducedMotionMq.matches);
  }

  /* ------------------------------------------------------------------------
     2. Bright Cozy Pastel & Honey-Oak 22x16 Office Floorplan
     ------------------------------------------------------------------------ */
  var ROOMS = [
    { id: "command", name: "관제실", x: 0, y: 0, w: 7, h: 6, floor: "sky" },
    { id: "atelier", name: "토이 아틀리에", x: 7, y: 0, w: 8, h: 6, floor: "butter" },
    { id: "verify", name: "감사 게이트", x: 15, y: 0, w: 7, h: 6, floor: "sakura" },
    { id: "lounge", name: "중앙 캣카페 라운지", x: 0, y: 6, w: 22, h: 4, floor: "honey_wood" },
    { id: "studio", name: "미디어 스튜디오", x: 0, y: 10, w: 6, h: 6, floor: "lavender" },
    { id: "biolab", name: "바이오 연구실", x: 6, y: 10, w: 5, h: 6, floor: "mint" },
    { id: "quant", name: "퀀트 딜링룸", x: 11, y: 10, w: 5, h: 6, floor: "champagne" },
    { id: "infra", name: "인프라 기관실", x: 16, y: 10, w: 6, h: 6, floor: "ice_blue" }
  ];

  var TOP_DOORS = { 3: true, 4: true, 10: true, 11: true, 17: true, 18: true };
  var BOT_DOORS = { 2: true, 3: true, 8: true, 9: true, 13: true, 14: true, 18: true, 19: true };

  function isDoorwayTile(tx, ty) {
    if ((ty === 5 || ty === 6) && TOP_DOORS[tx]) return true;
    if ((ty === 9 || ty === 10) && BOT_DOORS[tx]) return true;
    return false;
  }

  function canCrossEdge(x1, y1, x2, y2) {
    if (x2 < 0 || y2 < 0 || x2 >= COLS || y2 >= ROWS) return false;
    var dx = x2 - x1;
    var dy = y2 - y1;
    if ((y1 === 5 && y2 === 6) || (y1 === 6 && y2 === 5)) return Boolean(TOP_DOORS[x1]);
    if ((y1 === 9 && y2 === 10) || (y1 === 10 && y2 === 9)) return Boolean(BOT_DOORS[x1]);
    if (y1 <= 5 && y2 <= 5 && dy === 0) {
      if ((x1 === 6 && x2 === 7) || (x1 === 7 && x2 === 6)) return false;
      if ((x1 === 14 && x2 === 15) || (x1 === 15 && x2 === 14)) return false;
    }
    if (y1 >= 10 && y2 >= 10 && dy === 0) {
      if ((x1 === 5 && x2 === 6) || (x1 === 6 && x2 === 5)) return false;
      if ((x1 === 10 && x2 === 11) || (x1 === 11 && x2 === 10)) return false;
      if ((x1 === 15 && x2 === 16) || (x1 === 16 && x2 === 15)) return false;
    }
    return Math.abs(dx) + Math.abs(dy) === 1;
  }

  function getRoomAt(tx, ty) {
    for (var i = 0; i < ROOMS.length; i += 1) {
      var r = ROOMS[i];
      if (tx >= r.x && tx < r.x + r.w && ty >= r.y && ty < r.y + r.h) return r;
    }
    return ROOMS[3];
  }

  /* ------------------------------------------------------------------------
     3. 14 Cat Office Furniture Catalog (All Nano Banana 3 Illustrated Props)
     ------------------------------------------------------------------------ */
  var CATALOG = [
    { type: "desk", sprite: "prop_desk", name: "냥맥 데스크", category: "work", comfort: 8, scale: 1.28, yOff: 12, glow: "#93c5fd", desc: "고양이귀 듀얼 모니터와 발바닥 머그컵이 세팅된 원목 책상입니다." },
    { type: "rtx_rack", sprite: "prop_rtx_rack", name: "냥비디아 타워", category: "work", comfort: 10, scale: 1.28, yOff: 12, glow: "#67e8f9", desc: "고양이발 네온 쿨링팬이 시원하게 돌아가는 고성능 렌더 타워입니다." },
    { type: "bio_bench", sprite: "prop_bio_bench", name: "캣닢 실험대", category: "work", comfort: 10, scale: 1.28, yOff: 12, glow: "#6ee7b7", desc: "에메랄드 플라스크에서 기포가 보글거리는 화사한 연구대입니다." },
    { type: "stamp_desk", sprite: "prop_stamp_desk", name: "발도장 감사대", category: "verify", comfort: 9, scale: 1.28, yOff: 12, glow: "#fde68a", desc: "꼼꼼한 품질 심사와 황금 발도장 결재가 이뤄지는 원목 데스크입니다." },
    { type: "cat_tower", sprite: "prop_cat_tower", name: "3단 캣타워", category: "cat_fav", comfort: 22, scale: 1.48, yOff: 14, glow: "#fed7aa", desc: "해먹과 숨숨집, 스크래처가 달린 고양이 사원 인기 1위 캣타워입니다!" },
    { type: "cardboard_box", sprite: "prop_cardboard_box", name: "꿀잠 택배상자", category: "cat_fav", comfort: 18, scale: 1.05, yOff: 10, glow: "#fbcfe8", desc: "분홍 방석과 생선 인형이 들어 있어 고양이들이 자석처럼 끌리는 상자입니다." },
    { type: "espresso", sprite: "prop_espresso", name: "캣푸치노 바", category: "rest", comfort: 16, scale: 1.3, yOff: 12, glow: "#fcd34d", desc: "고양이 라떼아트와 바삭한 크루아상이 준비된 사내 카페 바입니다." },
    { type: "pierogi_table", sprite: "prop_pierogi_table", name: "피에로기 식탁", category: "rest", comfort: 15, scale: 1.26, yOff: 12, glow: "#fde047", desc: "따끈한 피에로기와 생선 쿠키를 나눠 먹는 포근한 원목 테이블입니다." },
    { type: "sofa", sprite: "prop_sofa", name: "식빵 소파", category: "rest", comfort: 16, scale: 1.28, yOff: 12, glow: "#fdba74", desc: "고양이 얼굴 쿠션에 기대어 식빵 굽기 딱 좋은 2인용 소파입니다." },
    { type: "arcade", sprite: "prop_arcade", name: "냥케이드 오락기", category: "rest", comfort: 18, scale: 1.32, yOff: 13, glow: "#c4b5fd", desc: "고양이귀 간판이 반짝이는 휴식 시간 최애 레트로 게임기입니다." },
    { type: "plant", sprite: "prop_plant", name: "고양이 화분", category: "decor", comfort: 12, scale: 1.12, yOff: 10, glow: null, desc: "미소 짓는 고양이 도자기 화분에 담긴 싱그러운 몬스테라입니다." },
    { type: "whiteboard", sprite: "prop_whiteboard", name: "발바닥 보드", category: "decor", comfort: 9, scale: 1.2, yOff: 12, glow: null, desc: "발바닥 자석과 파스텔 포스트잇으로 아이디어를 모으는 보드입니다." },
    { type: "quant_board", sprite: "prop_quant_board", name: "츄르스닥 전광판", category: "work", comfort: 12, scale: 1.28, yOff: 12, glow: "#86efac", desc: "생선 배지와 상승 캔들이 반짝이는 화사한 시세 전광판입니다." },
    { type: "trophy", sprite: "prop_trophy", name: "황금 냥트로피", category: "decor", comfort: 20, scale: 1.18, yOff: 12, glow: "#fef08a", desc: "반짝이는 황금 고양이 사옥 모형이 전시된 명예의 진열장입니다." }
  ];

  var CATALOG_MAP = {};
  CATALOG.forEach(function (c) { CATALOG_MAP[c.type] = c; });

  function createDefaultFurniture() {
    var list = [
      // 관제실 (0..6, 0..5)
      { type: "desk", tx: 2, ty: 2, rot: 0 },
      { type: "whiteboard", tx: 5, ty: 1, rot: 0 },
      { type: "plant", tx: 0, ty: 1, rot: 0 },
      // 토이 아틀리에 (7..14, 0..5)
      { type: "desk", tx: 8, ty: 2, rot: 0 },
      { type: "desk", tx: 11, ty: 2, rot: 0 },
      { type: "cardboard_box", tx: 13, ty: 3, rot: 0 },
      { type: "trophy", tx: 13, ty: 1, rot: 0 },
      // 감사 게이트 (15..21, 0..5)
      { type: "stamp_desk", tx: 17, ty: 2, rot: 0 },
      { type: "plant", tx: 20, ty: 1, rot: 0 },
      // 중앙 캣카페 라운지 (0..21, 6..9)
      { type: "espresso", tx: 7, ty: 7, rot: 0 },
      { type: "pierogi_table", tx: 10, ty: 7, rot: 0 },
      { type: "sofa", tx: 12, ty: 8, rot: 0 },
      { type: "arcade", tx: 15, ty: 7, rot: 0 },
      { type: "cat_tower", tx: 19, ty: 7, rot: 0 },
      { type: "cardboard_box", tx: 5, ty: 8, rot: 0 },
      { type: "plant", tx: 1, ty: 7, rot: 0 },
      // 미디어 스튜디오 (0..5, 10..15)
      { type: "rtx_rack", tx: 1, ty: 12, rot: 0 },
      { type: "desk", tx: 3, ty: 13, rot: 0 },
      { type: "desk", tx: 4, ty: 11, rot: 0 },
      // 바이오 연구실 (6..10, 10..15)
      { type: "bio_bench", tx: 8, ty: 12, rot: 0 },
      { type: "plant", tx: 6, ty: 14, rot: 0 },
      // 퀀트 딜링룸 (11..15, 10..15)
      { type: "quant_board", tx: 12, ty: 12, rot: 0 },
      { type: "desk", tx: 14, ty: 13, rot: 0 },
      // 인프라 기관실 (16..21, 10..15)
      { type: "rtx_rack", tx: 17, ty: 12, rot: 0 },
      { type: "desk", tx: 19, ty: 12, rot: 0 }
    ];
    return list.map(function (item, idx) {
      return { id: "f-" + (idx + 1), type: item.type, tx: item.tx, ty: item.ty, rot: item.rot };
    });
  }

  /* ------------------------------------------------------------------------
     4. 12 Real Agents Reborn as Cute Cat Office Employees (Breed + Quirk)
     ------------------------------------------------------------------------ */
  var AGENT_DEFS = [
    { id: "ServerBot", key: "serverbot", breed: "턱시도 부장냥", quirk: "나비넥타이가 삐뚤어지면 못 참음", role: "사옥 총괄 지휘 담당", roomId: "command", homeTx: 2, homeTy: 3, accent: "#2563eb", lines: ["오늘도 우리 냥이 사원들 컨디션 최고네요!", "라운지 캣푸치노 향기가 관제실까지 솔솔~"] },
    { id: "IdeaBot", key: "ideabot", breed: "삼색이 기획냥", quirk: "기발한 아이디어가 뜨면 꼬리가 번쩍!", role: "새 아이디어·기획 담당", roomId: "atelier", homeTx: 8, homeTy: 3, accent: "#ea580c", lines: ["2호 장난감 청사진을 막 그려봤어요!", "화이트보드에 발바닥 메모를 잔뜩 붙였냥!"] },
    { id: "ToyBot", key: "toybot", breed: "치즈태비 공방냥", quirk: "택배 상자만 보면 일단 들어가고 봄", role: "미니어처 장난감 제작 담당", roomId: "atelier", homeTx: 11, homeTy: 3, accent: "#0d9488", lines: ["새 가구를 놓아 주시면 냥이들이 바로 써봐요!", "WASD로 사옥을 직접 뛰어다녀 보라냥!"] },
    { id: "VerifyBot", key: "verifybot", breed: "페르시안 감사관냥", quirk: "오타 냄새를 10m 밖에서 귀신같이 맡음", role: "꼼꼼한 품질 발도장 감사관", roomId: "verify", homeTx: 17, homeTy: 3, accent: "#be185d", lines: ["꼼꼼히 품질 발도장 준비 중입니다냥.", "완벽하면 황금 발도장을 쾅! 찍어드려요."] },
    { id: "ScoutBot", key: "scoutbot", breed: "샴 정찰냥", quirk: "쌍안경으로 재밌는 간식과 트렌드 포착", role: "최신 트렌드 정찰 담당", roomId: "studio", homeTx: 1, homeTy: 11, accent: "#8b5cf6", lines: ["재밌는 새 소식을 제일 먼저 찾아왔냥!", "스튜디오에 신상 주제를 배달 가는 길이에요!"] },
    { id: "ContentBot", key: "contentbot", breed: "스코티시폴드 크리에이터냥", quirk: "고양이귀 헤드폰을 쓰면 텐션 200%", role: "쇼츠 영상·사운드 제작 담당", roomId: "studio", homeTx: 2, homeTy: 14, accent: "#7c3aed", lines: ["목소리 톤을 보들보들하게 다듬고 있어요!", "편집 끝나면 캣타워 해먹에서 낮잠 잘 거냥~"] },
    { id: "BlogBot", key: "linkedinbot", breed: "러시안블루 편집장냥", quirk: "만년필로 칼럼 쓸 때 가장 우아함", role: "주간 칼럼·에디토리얼 담당", roomId: "studio", homeTx: 4, homeTy: 13, accent: "#0369a1", lines: ["차분히 Bio와 AI 이야기를 적는 시간이 좋아요.", "원고 마감 후 캣푸치노 한 잔이 낙이랍니다."] },
    { id: "MedBot", key: "medbot", breed: "브리티시숏헤어 박사냥", quirk: "에메랄드 캣닢 포션 연구의 1인자", role: "바이오·연구 문서 담당", roomId: "biolab", homeTx: 8, homeTy: 14, accent: "#15803d", lines: ["플라스크 기포가 아주 싱그럽게 올라오네요!", "연구 보고서 정리도 깔끔하게 끝냈습니다냥."] },
    { id: "TradeBot", key: "tradebot", breed: "뱅갈 트레이더냥", quirk: "상승 캔들이 번쩍이면 동공이 확장됨", role: "차트 분석·모의 전략 담당", roomId: "quant", homeTx: 12, homeTy: 14, accent: "#b45309", lines: ["안전 잠금 켜 두고 츄르스닥 차트 관찰 중!", "초록 캔들 볼 때마다 기분이 째진다냥!"] },
    { id: "TrdMgrBot", key: "trdmgrbot", breed: "고등어태비 전략냥", quirk: "체크 조끼를 입고 느긋하게 균형 점검", role: "전략 균형·리스크 점검 담당", roomId: "quant", homeTx: 14, homeTy: 14, accent: "#ca8a04", lines: ["서두르지 않고 탄탄히 챙기는 게 비결이죠.", "잠깐 냥케이드 오락기 한 판 하고 올까요?"] },
    { id: "SettingBot", key: "settingbot", breed: "봄베이 엔지니어냥", quirk: "황금 눈빛으로 냉각 팬 소리를 감별함", role: "사옥 설비·안전 관리 담당", roomId: "infra", homeTx: 17, homeTy: 14, accent: "#0284c7", lines: ["사옥 전력과 쿨링팬 모두 쾌적합니다냥!", "문턱 안전 점검 완료, 걱정 마세요!"] },
    { id: "RoutineBot", key: "routinebot", breed: "크림 먼치킨 순찰냥", quirk: "짧은 다리로 사옥을 가장 부지런히 순찰", role: "매일 아침 사옥 순찰 담당", roomId: "infra", homeTx: 20, homeTy: 14, accent: "#0e7490", lines: ["아침 순찰 끝! 모든 방이 반짝반짝해요!", "오늘 라운지 피에로기가 유독 맛있어 보여요!"] }
  ];

  /* ------------------------------------------------------------------------
     5. Application State
     ------------------------------------------------------------------------ */
  var state = {
    mode: "isometric",
    theme: "day",
    speed: 1,
    camera: ENGINE.createCameraController({ minZoom: 0.25, maxZoom: 2.1 }),
    audio: ENGINE.createRetroDioramaAudio(),
    furniture: [],
    nextFurnId: 100,
    occupiedMap: {},
    agents: [],
    particles: [],
    pawDust: [],
    time: 0,
    pawCoins: 120,
    churuGivenCount: 0,

    // Gather.town Player Mode
    playerMode: false,
    playerAgentId: "ToyBot",
    keysDown: {},
    nearbyTarget: null,

    // Tycoon Build Mode
    buildMode: false,
    buildTool: "place",
    selectedCatalogType: "cat_tower",
    buildRot: 0,
    movingItem: null,
    hoverTile: null,

    // Selection & UI
    selectedEntity: null,
    lastTagBoxes: [],
    toastTimer: null,
    cutscene: null
  };

  var dom = {};
  var ctx = null;

  /* ------------------------------------------------------------------------
     6. Persistence & Walkability Grid
     ------------------------------------------------------------------------ */
  function loadState() {
    try {
      var savedCoins = window.localStorage.getItem(COIN_STORAGE_KEY);
      if (savedCoins && Number.isFinite(Number(savedCoins))) {
        state.pawCoins = Math.max(0, Math.floor(Number(savedCoins)));
      }
      var raw = window.localStorage.getItem(STORAGE_KEY);
      if (raw) {
        var parsed = JSON.parse(raw);
        if (Array.isArray(parsed) && parsed.length > 0) {
          state.furniture = parsed.filter(function (f) {
            return f && CATALOG_MAP[f.type] && Number.isInteger(f.tx) && Number.isInteger(f.ty);
          });
          if (state.furniture.length > 0) {
            rebuildOccupiedMap();
            return;
          }
        }
      }
    } catch (_err) {
      // Fallback safely on corrupted storage
    }
    state.furniture = createDefaultFurniture();
    rebuildOccupiedMap();
  }

  function saveFurniture() {
    try {
      window.localStorage.setItem(STORAGE_KEY, JSON.stringify(state.furniture));
    } catch (_err) {}
  }

  function addPawCoins(amount) {
    state.pawCoins += amount;
    if (dom.hudCoinsText) {
      dom.hudCoinsText.textContent = "🐾 " + state.pawCoins + " 냥코인";
    }
    try {
      window.localStorage.setItem(COIN_STORAGE_KEY, String(state.pawCoins));
    } catch (_err) {}
  }

  function rebuildOccupiedMap() {
    var map = {};
    state.furniture.forEach(function (f) {
      map[f.tx + "," + f.ty] = f;
    });
    state.occupiedMap = map;
    updateComfortHud();
  }

  function isWalkable(tx, ty) {
    if (tx < 0 || ty < 0 || tx >= COLS || ty >= ROWS) return false;
    return !state.occupiedMap[tx + "," + ty];
  }

  function canPlaceAt(tx, ty, ignoreItemId) {
    if (tx < 0 || ty < 0 || tx >= COLS || ty >= ROWS) return false;
    if (isDoorwayTile(tx, ty)) return false;
    var existing = state.occupiedMap[tx + "," + ty];
    if (existing && existing.id !== ignoreItemId) return false;
    return true;
  }

  function computeComfortScore() {
    var total = 0;
    state.furniture.forEach(function (f) {
      var c = CATALOG_MAP[f.type];
      if (c) total += c.comfort;
    });
    return total;
  }

  function updateComfortHud() {
    if (!dom.hudComfort) return;
    dom.hudComfort.textContent = "🏡 행복도 " + computeComfortScore() + "점";
  }

  function initAgents() {
    state.agents = AGENT_DEFS.map(function (def, i) {
      return {
        id: def.id,
        key: def.key,
        breed: def.breed,
        quirk: def.quirk,
        role: def.role,
        roomId: def.roomId,
        homeTx: def.homeTx,
        homeTy: def.homeTy,
        gx: def.homeTx + 0.5,
        gy: def.homeTy + 0.5,
        facing: "SE",
        faceLeft: false,
        accent: def.accent,
        lines: def.lines,
        aiState: "WORK",
        path: [],
        walkPhase: i * 0.7,
        walkFrame: 0,
        lastFootStep: -1,
        usingWalkSheet: false,
        lastRenderTilt: 0,
        workProgress: (i * 23) % 72,
        energy: 68 + (i * 7) % 30,
        boostTimer: 0,
        stateTimer: 1.8 + (i % 4) * 0.9,
        bubble: null,
        bubbleTimer: 0,
        targetFurnId: null,
        dustTimer: 0
      };
    });
  }

  function findAgentById(id) {
    for (var i = 0; i < state.agents.length; i += 1) {
      if (state.agents[i].id === id) return state.agents[i];
    }
    return null;
  }

  function showBubble(agent, text, duration) {
    agent.bubble = text;
    agent.bubbleTimer = typeof duration === "number" ? duration : 2.6;
  }

  function spawnParticle(gx, gy, gz, text, color) {
    state.particles.push({
      gx: gx,
      gy: gy,
      gz: gz,
      text: text,
      color: color || "#0f766e",
      life: 1.6,
      maxLife: 1.6
    });
  }

  function spawnPawDust(gx, gy) {
    if (isReducedMotionPreferred()) return;
    state.pawDust.push({ gx: gx, gy: gy, life: 0.55, maxLife: 0.55 });
  }

  function showToast(msg) {
    if (!dom.toastBanner) return;
    dom.toastBanner.textContent = msg;
    dom.toastBanner.classList.remove("hidden");
    if (state.toastTimer) clearTimeout(state.toastTimer);
    state.toastTimer = setTimeout(function () {
      dom.toastBanner.classList.add("hidden");
    }, 2400);
  }

  function giveChuruTreat(agent) {
    if (!agent) return false;
    agent.energy = 100;
    agent.boostTimer = 10;
    state.churuGivenCount += 1;
    addPawCoins(10);
    showBubble(agent, "🐟 츄르 최고다냥!! 💗", 2.8);
    spawnParticle(agent.gx - 0.15, agent.gy, 1.35, "💗 골골~", "#e11d48");
    spawnParticle(agent.gx + 0.18, agent.gy, 1.55, "+10 🐾", "#d97706");
    state.audio.play("stamp_ok");
    showToast("🐟 " + agent.id + "에게 츄르를 줬어요! 기분 100% & 업무 부스트!");
    if (state.selectedEntity && state.selectedEntity.kind === "agent" && state.selectedEntity.id === agent.id) {
      openAgentCard(agent);
    }
    return true;
  }

  /* ------------------------------------------------------------------------
     7. Autonomous Cat Office AI & Gather.town WASD Control
     ------------------------------------------------------------------------ */
  function assignPath(agent, targetTx, targetTy, nextState) {
    var start = { tx: Math.floor(agent.gx), ty: Math.floor(agent.gy) };
    var path = ENGINE.findPathAStar(
      COLS,
      ROWS,
      isWalkable,
      start,
      { tx: targetTx, ty: targetTy },
      { canStep: canCrossEdge }
    );
    if (path.length > 0) {
      agent.path = path;
      agent.aiState = nextState;
      return true;
    }
    return false;
  }

  function findRestFurniturePrioritized() {
    var catFavs = state.furniture.filter(function (f) {
      var c = CATALOG_MAP[f.type];
      return c && c.category === "cat_fav";
    });
    var regularRest = state.furniture.filter(function (f) {
      var c = CATALOG_MAP[f.type];
      return c && c.category === "rest";
    });
    // Cats love cat towers and cardboard boxes first (65% preference when available!)
    if (catFavs.length > 0 && (regularRest.length === 0 || Math.random() < 0.65)) {
      return catFavs;
    }
    return regularRest.concat(catFavs);
  }

  function sendAgentToRest(agent) {
    var pool = findRestFurniturePrioritized();
    if (pool.length === 0) {
      assignPath(agent, 10, 7, "WALK_REST");
      return;
    }
    var pick = pool[Math.floor(Math.random() * pool.length)];
    agent.targetFurnId = pick.id;
    if (!assignPath(agent, pick.tx, pick.ty, "WALK_REST")) {
      agent.aiState = "REST";
      agent.stateTimer = 2.5;
    }
  }

  function updateAgentFacing(agent, dgx, dgy) {
    if (Math.abs(dgx) > Math.abs(dgy)) {
      agent.facing = dgx > 0 ? "SE" : "NW";
    } else if (Math.abs(dgy) > 0.0001) {
      agent.facing = dgy > 0 ? "SW" : "NE";
    }
    var screenDx = state.mode === "plan2d" ? dgx : (dgx - dgy);
    if (Math.abs(screenDx) > 0.0005) {
      agent.faceLeft = screenDx < 0;
    }
  }

  function advanceWalkCycle(agent, movedDist, dgx, dgy) {
    updateAgentFacing(agent, dgx, dgy);
    var strideRad = Math.max(0.02, movedDist * 5.6);
    agent.walkPhase += strideRad;
    var stepHalf = Math.floor(agent.walkPhase / Math.PI);
    if (stepHalf !== agent.lastFootStep) {
      agent.lastFootStep = stepHalf;
      spawnPawDust(agent.gx, agent.gy);
    }
    agent.walkFrame = computeWalkFrame(agent.walkPhase, 8);
  }

  function updateAgentAI(agent, dt) {
    if (agent.bubbleTimer > 0) {
      agent.bubbleTimer -= dt;
      if (agent.bubbleTimer <= 0) agent.bubble = null;
    }
    if (agent.boostTimer > 0) {
      agent.boostTimer = Math.max(0, agent.boostTimer - dt);
    }

    var isPlayer = state.playerMode && agent.id === state.playerAgentId;

    if (agent.path.length > 0) {
      var next = agent.path[0];
      var tx = next.tx + 0.5;
      var ty = next.ty + 0.5;
      var dx = tx - agent.gx;
      var dy = ty - agent.gy;
      var dist = Math.hypot(dx, dy);
      var boostMult = agent.boostTimer > 0 ? 1.35 : 1.0;
      var moveSpeed = (isPlayer ? 3.9 : 2.4) * boostMult;
      var step = moveSpeed * dt;
      var actualStep = Math.min(dist, step);

      if (dist <= step) {
        agent.gx = tx;
        agent.gy = ty;
        agent.path.shift();
      } else {
        agent.gx += (dx / dist) * step;
        agent.gy += (dy / dist) * step;
      }
      advanceWalkCycle(agent, actualStep, dx, dy);
      return;
    }

    if (isPlayer) return;

    if (agent.aiState === "WALK_VERIFY") {
      agent.aiState = "STAMP";
      agent.stateTimer = 1.5;
      showBubble(agent, "🐾 발도장 부탁해요!", 1.8);
      return;
    }

    if (agent.aiState === "STAMP") {
      agent.stateTimer -= dt;
      if (agent.stateTimer <= 0) {
        var passed = Math.random() < 0.85;
        var vb = findAgentById("VerifyBot");
        if (passed) {
          addPawCoins(15);
          showBubble(agent, "🐾 황금 발도장 합격!", 2.2);
          spawnParticle(agent.gx, agent.gy, 1.45, "+15 🐾 합격!", "#0f766e");
          if (vb) showBubble(vb, "🐾 발도장 쾅!", 1.8);
          state.audio.play("stamp_ok");
        } else {
          showBubble(agent, "💦 조금만 다듬을게냥!", 2.2);
          spawnParticle(agent.gx, agent.gy, 1.4, "💦 보완냥!", "#ea580c");
          if (vb) showBubble(vb, "🔍 한 번 더 보자냥!", 2.0);
          state.audio.play("stamp_fail");
        }
        agent.energy = Math.max(15, agent.energy - 26);
        if (agent.energy < 42) {
          sendAgentToRest(agent);
        } else if (!assignPath(agent, agent.homeTx, agent.homeTy, "WALK_HOME")) {
          agent.aiState = "WORK";
        }
      }
      return;
    }

    if (agent.aiState === "WALK_REST") {
      agent.aiState = "REST";
      agent.stateTimer = 3.2;
      var f = state.furniture.find(function (x) { return x.id === agent.targetFurnId; });
      if (f && f.type === "cat_tower") {
        showBubble(agent, "🗼 캣타워 해먹 골골~", 2.5);
        spawnParticle(agent.gx, agent.gy, 1.45, "💤 골골~", "#db2777");
      } else if (f && f.type === "cardboard_box") {
        showBubble(agent, "📦 택배상자 식빵 굽기~", 2.5);
        spawnParticle(agent.gx, agent.gy, 1.45, "💗 포근냥", "#e11d48");
      } else if (f && f.type === "arcade") {
        showBubble(agent, "🕹️ 냥케이드 신기록!", 2.4);
      } else if (f && f.type === "pierogi_table") {
        showBubble(agent, "🥟 연어 피에로기 꿀맛!", 2.4);
      } else if (f && f.type === "sofa") {
        showBubble(agent, "🛋️ 식빵 소파 꿀휴식~", 2.4);
      } else {
        showBubble(agent, "☕ 캣푸치노 한 잔~", 2.4);
      }
      for (var j = 0; j < state.agents.length; j += 1) {
        var peer = state.agents[j];
        if (peer.id !== agent.id && Math.hypot(peer.gx - agent.gx, peer.gy - agent.gy) < 2.2) {
          showBubble(peer, "🐾 안녕냥!", 2.0);
          break;
        }
      }
      return;
    }

    if (agent.aiState === "REST") {
      agent.stateTimer -= dt;
      agent.energy = Math.min(100, agent.energy + dt * 24);
      if (agent.stateTimer <= 0) {
        if (!assignPath(agent, agent.homeTx, agent.homeTy, "WALK_HOME")) {
          agent.aiState = "WORK";
        }
      }
      return;
    }

    if (agent.aiState === "WALK_HOME" || agent.aiState === "WALK_CMD") {
      agent.aiState = "WORK";
      agent.stateTimer = 2.0;
      return;
    }

    var rate = agent.boostTimer > 0 ? 28 : 16;
    agent.workProgress += dt * rate;
    agent.energy = Math.max(12, agent.energy - dt * 2.6);
    if (agent.workProgress >= 100) {
      agent.workProgress = 0;
      addPawCoins(15);
      spawnParticle(agent.gx, agent.gy, 1.35, "+15 🐾", "#d97706");
      if (agent.id === "VerifyBot") {
        if (agent.energy < 50) sendAgentToRest(agent);
        else showBubble(agent, "🐾 품질 발도장 대기!", 2.0);
      } else if (agent.energy < 40) {
        showBubble(agent, "🥱 캣타워 다녀올게냥", 2.0);
        sendAgentToRest(agent);
      } else {
        var stamps = state.furniture.filter(function (f) { return f.type === "stamp_desk"; });
        var target = stamps.length > 0 ? stamps[0] : { tx: 17, ty: 2 };
        showBubble(agent, "📄 서류 배달 간다냥!", 2.2);
        if (!assignPath(agent, target.tx, target.ty, "WALK_VERIFY")) {
          sendAgentToRest(agent);
        }
      }
    }
  }

  function updatePlayerControl(dt) {
    if (!state.playerMode) {
      dom.interactHint.classList.add("hidden");
      return;
    }
    var player = findAgentById(state.playerAgentId);
    if (!player) return;

    var inX = 0;
    var inY = 0;
    if (state.keysDown.w || state.keysDown.arrowup) inY -= 1;
    if (state.keysDown.s || state.keysDown.arrowdown) inY += 1;
    if (state.keysDown.a || state.keysDown.arrowleft) inX -= 1;
    if (state.keysDown.d || state.keysDown.arrowright) inX += 1;

    if (inX !== 0 || inY !== 0) {
      player.path = [];
      var dgx = state.mode === "plan2d" ? inX : inX + inY;
      var dgy = state.mode === "plan2d" ? inY : inY - inX;
      var len = Math.hypot(dgx, dgy) || 1;
      movePlayerStep(player, (dgx / len) * 4.1 * dt, (dgy / len) * 4.1 * dt);
    }

    var nearest = findNearestInteractable(player);
    state.nearbyTarget = nearest;
    if (nearest) {
      dom.interactText.textContent = "Space / E · " + nearest.label;
      dom.interactHint.classList.remove("hidden");
    } else {
      dom.interactHint.classList.add("hidden");
    }
  }

  function movePlayerStep(player, dgx, dgy) {
    var prevGx = player.gx;
    var prevGy = player.gy;
    var curTx = Math.floor(player.gx);
    var curTy = Math.floor(player.gy);
    var nextGx = Math.max(0.25, Math.min(COLS - 0.25, player.gx + dgx));
    var nextGy = Math.max(0.25, Math.min(ROWS - 0.25, player.gy + dgy));

    var tryTx = Math.floor(nextGx);
    if (tryTx === curTx || (isWalkable(tryTx, curTy) && canCrossEdge(curTx, curTy, tryTx, curTy))) {
      player.gx = nextGx;
      curTx = tryTx;
    }
    var tryTy = Math.floor(nextGy);
    if (tryTy === curTy || (isWalkable(curTx, tryTy) && canCrossEdge(curTx, curTy, curTx, tryTy))) {
      player.gy = nextGy;
    }

    var moved = Math.hypot(player.gx - prevGx, player.gy - prevGy);
    advanceWalkCycle(player, moved > 0.0001 ? moved : Math.hypot(dgx, dgy) * 0.45, dgx, dgy);
  }

  function findNearestInteractable(player) {
    var best = null;
    var bestDist = 1.8;
    state.agents.forEach(function (a) {
      if (a.id === player.id) return;
      var d = Math.hypot(a.gx - player.gx, a.gy - player.gy);
      if (d < bestDist) { bestDist = d; best = { kind: "agent", item: a, label: a.id + "와 인사하기" }; }
    });
    state.furniture.forEach(function (f) {
      var d = Math.hypot(f.tx + 0.5 - player.gx, f.ty + 0.5 - player.gy);
      if (d < bestDist) {
        bestDist = d;
        var cat = CATALOG_MAP[f.type];
        best = { kind: "furniture", item: f, label: (cat ? cat.name : "가구") + " 사용하기" };
      }
    });
    return best;
  }

  function triggerPlayerInteract() {
    var player = findAgentById(state.playerAgentId);
    if (!player) return false;
    var target = findNearestInteractable(player);
    if (!target) return false;
    state.audio.play("stamp_ok");
    if (target.kind === "agent") {
      var peer = target.item;
      var line = peer.lines[Math.floor(Math.random() * peer.lines.length)];
      showBubble(peer, "💬 " + line, 3.2);
      showBubble(player, "🐾 반갑다냥!", 2.0);
      openAgentCard(peer);
      return true;
    }
    var f = target.item;
    var cat = CATALOG_MAP[f.type];
    showBubble(player, "✨ " + (cat ? cat.name : "가구") + " 최고다냥!", 2.4);
    spawnParticle(player.gx, player.gy, 1.4, "💗", "#e11d48");
    return true;
  }

  function triggerOfficeEvent(eventId) {
    state.audio.play("alert_siren");
    if (eventId === "snack-time") {
      showToast("🐟 전 사원 간식 타임! 12마리 냥이가 중앙 캣카페 라운지로 우르르 모입니다!");
      var restPool = findRestFurniturePrioritized();
      state.agents.forEach(function (a, idx) {
        if (state.playerMode && a.id === state.playerAgentId) return;
        var pick = restPool.length > 0 ? restPool[idx % restPool.length] : { tx: 8 + (idx % 6), ty: 7 + (idx % 2), id: null };
        a.targetFurnId = pick.id || null;
        if (idx % 2 === 0) showBubble(a, "🐟 츄르 간식이다냥!", 2.2);
        assignPath(a, pick.tx, pick.ty, "WALK_REST");
      });
      if (state.cutscene && !state.buildMode) state.cutscene.cueDock("churu_break");
    } else if (eventId === "shorts-rush") {
      showToast("🔥 쇼츠 긴급 마감! 크리에이터 냥이들이 스튜디오로 출동합니다!");
      ["IdeaBot", "ScoutBot", "ContentBot", "VerifyBot", "ToyBot"].forEach(function (id, idx) {
        var a = findAgentById(id);
        if (!a || (state.playerMode && a.id === state.playerAgentId)) return;
        showBubble(a, "🔥 쇼츠 마감 출동냥!", 2.4);
        assignPath(a, 2 + (idx % 3), 12 + (idx % 2), "WALK_CMD");
      });
      if (state.cutscene && !state.buildMode) state.cutscene.cueDock("sprint_finale");
    } else if (eventId === "bug-hunt") {
      showToast("🚨 버그 수색 작전! 감사관냥과 설비팀이 점검을 시작합니다!");
      ["SettingBot", "VerifyBot", "ServerBot", "RoutineBot", "MedBot"].forEach(function (id, idx) {
        var a = findAgentById(id);
        if (!a || (state.playerMode && a.id === state.playerAgentId)) return;
        showBubble(a, "🚨 현장 점검 중이다냥!", 2.4);
        assignPath(a, 17 + (idx % 3), 12 + (idx % 2), "WALK_CMD");
      });
      if (state.cutscene && !state.buildMode) state.cutscene.cueDock("sprint_finale");
    }
  }

  function stepSimulation(dtMs) {
    var dt = Math.min(0.1, Math.max(0, dtMs / 1000));
    state.time += dt;
    updatePlayerControl(dt);
    var simDt = dt * state.speed;
    if (simDt > 0) {
      for (var i = 0; i < state.agents.length; i += 1) {
        updateAgentAI(state.agents[i], simDt);
      }
    }
    for (var p = state.particles.length - 1; p >= 0; p -= 1) {
      state.particles[p].life -= dt;
      state.particles[p].gz += dt * 0.6;
      if (state.particles[p].life <= 0) state.particles.splice(p, 1);
    }
    for (var d = state.pawDust.length - 1; d >= 0; d -= 1) {
      state.pawDust[d].life -= dt;
      if (state.pawDust[d].life <= 0) state.pawDust.splice(d, 1);
    }
  }

  /* ------------------------------------------------------------------------
     8. Cozy Cat Office Pastel Interior, Cream Biscuit Walls & Golden Sunbeams
     ------------------------------------------------------------------------ */
  function getFloorColors(floorType, isAlt, isNight) {
    if (isNight) {
      var nightMap = {
        honey_wood: isAlt ? "#5e4633" : "#684e39",
        sky: isAlt ? "#283854" : "#2e405e",
        butter: isAlt ? "#473c2d" : "#514534",
        sakura: isAlt ? "#4a3040" : "#543648",
        lavender: isAlt ? "#382f52" : "#40365e",
        mint: isAlt ? "#23423c" : "#294c45",
        champagne: isAlt ? "#473e30" : "#514737",
        ice_blue: isAlt ? "#25394f" : "#2b425b"
      };
      return nightMap[floorType] || "#2e3a52";
    }
    var dayMap = {
      honey_wood: isAlt ? "#ecc591" : "#e3b67e",
      sky: isAlt ? "#dceeff" : "#cfe6fe",
      butter: isAlt ? "#fff2d2" : "#f9e7be",
      sakura: isAlt ? "#ffe4ec" : "#fad6e2",
      lavender: isAlt ? "#ede3ff" : "#e3d5fe",
      mint: isAlt ? "#dcf8ec" : "#ccf2e2",
      champagne: isAlt ? "#faf0d7" : "#f2e4c2",
      ice_blue: isAlt ? "#e1f0fa" : "#d3e8f8"
    };
    return dayMap[floorType] || "#f6ead6";
  }

  function drawFloorAndWalls() {
    var isNight = state.theme === "night";
    var mode = state.mode;

    // 1. Thick Warm Biscuit Building Slab Plinth
    if (mode === "isometric") {
      ENGINE.drawIsoBox(ctx, 0, 0, -0.48, COLS, ROWS, 0.48, {
        top: isNight ? "#29334d" : "#e9d8c0",
        left: isNight ? "#222b42" : "#d8be9e",
        right: isNight ? "#171e30" : "#c0a17d",
        stroke: isNight ? "#475569" : "#5c4332",
        lineWidth: 1.8
      }, mode, PROJ_OPTS);
    }

    // 2. Bright Pastel & Honey-Oak Tiles
    for (var ty = 0; ty < ROWS; ty += 1) {
      for (var tx = 0; tx < COLS; tx += 1) {
        var room = getRoomAt(tx, ty);
        var isAlt = (tx + ty) % 2 === 0;
        var col = getFloorColors(room.floor, isAlt, isNight);
        var stroke = state.buildMode
          ? (isDoorwayTile(tx, ty) ? "rgba(225,29,72,0.55)" : "rgba(15,118,110,0.32)")
          : (isNight ? "rgba(15,23,42,0.18)" : "rgba(92,67,50,0.09)");
        ENGINE.drawIsoBox(ctx, tx, ty, 0, 1, 1, 0, {
          top: col,
          stroke: stroke,
          lineWidth: state.buildMode ? 1.1 : 0.6
        }, mode, PROJ_OPTS);
      }
    }

    // 3. Lounge Giant Pastel Cat-Paw Floor Rug (Nano Banana Decor Sprite)
    var rugImg = getSprite("decor_paw_rug");
    if (rugImg) {
      var rugPt = ENGINE.project(10.5, 8.0, 0.01, mode, PROJ_OPTS);
      var rw = mode === "plan2d" ? 130 : 175;
      var rh = rw * (rugImg.naturalHeight / Math.max(1, rugImg.naturalWidth));
      ctx.save();
      ctx.globalAlpha = isNight ? 0.72 : 0.94;
      ctx.drawImage(rugImg, rugPt.x - rw / 2, rugPt.y - rh / 2, rw, rh);
      ctx.restore();
    }

    // 4. Exterior Warm Cream-Biscuit Walls (North & West) + Windows + Sunbeams
    var wallTop = isNight ? "#3f4b6e" : "#fffdf8";
    var wallLeft = isNight ? "#303b59" : "#f5e6d0";
    var wallRight = isNight ? "#242d45" : "#e8d4b8";
    var wallStroke = isNight ? "#64748b" : "#5c4332";

    ENGINE.drawIsoBox(ctx, 0, -0.24, 0, COLS, 0.24, 1.75, {
      top: wallTop, left: wallLeft, right: wallRight, stroke: wallStroke, lineWidth: 1.5
    }, mode, PROJ_OPTS);
    ENGINE.drawIsoBox(ctx, -0.24, 0, 0, 0.24, ROWS, 1.75, {
      top: wallTop, left: wallLeft, right: wallRight, stroke: wallStroke, lineWidth: 1.5
    }, mode, PROJ_OPTS);

    if (mode === "isometric") {
      var winFill = isNight ? "#fde68a" : "#cceeff";
      var winFrame = isNight ? "#d97706" : "#8c6b54";
      [2, 5, 9, 12, 17, 20].forEach(function (wx) {
        drawWindowNorthWithSunbeam(wx, winFill, winFrame, isNight);
      });
      [2, 7.5, 13].forEach(function (wy) {
        drawWindowWestWithSunbeam(wy, winFill, winFrame, isNight);
      });

      // Wall parody posters mounted cleanly between north windows (Atelier & Verify Gate)
      var posterImg = getSprite("decor_wall_posters");
      if (posterImg) {
        [10.5, 18.5].forEach(function (px) {
          var wp = ENGINE.project(px, 0.06, 0.96, "isometric", PROJ_OPTS);
          ctx.drawImage(posterImg, wp.x - 28, wp.y - 22, 56, 44);
        });
      }
    }

    // 5. Cutaway Cream Biscuit Interior Partition Walls with 2-Tile Doorway Gaps
    drawInteriorPartitions(isNight, mode);
  }

  function drawWindowNorthWithSunbeam(wx, fill, frame, isNight) {
    var p1 = ENGINE.project(wx - 0.65, 0, 0.48, "isometric", PROJ_OPTS);
    var p2 = ENGINE.project(wx + 0.65, 0, 0.48, "isometric", PROJ_OPTS);
    var p3 = ENGINE.project(wx + 0.65, 0, 1.38, "isometric", PROJ_OPTS);
    var p4 = ENGINE.project(wx - 0.65, 0, 1.38, "isometric", PROJ_OPTS);

    ctx.beginPath();
    ctx.moveTo(p1.x, p1.y); ctx.lineTo(p2.x, p2.y); ctx.lineTo(p3.x, p3.y); ctx.lineTo(p4.x, p4.y);
    ctx.closePath();
    ctx.fillStyle = fill;
    ctx.fill();
    ctx.strokeStyle = frame;
    ctx.lineWidth = 2;
    ctx.stroke();

    // Diagonal Warm Golden Daylight Sunbeam on the office floor!
    if (!isNight) {
      var f1 = ENGINE.project(wx - 0.55, 0.05, 0.01, "isometric", PROJ_OPTS);
      var f2 = ENGINE.project(wx + 0.55, 0.05, 0.01, "isometric", PROJ_OPTS);
      var f3 = ENGINE.project(wx + 1.15, 2.3, 0.01, "isometric", PROJ_OPTS);
      var f4 = ENGINE.project(wx + 0.05, 2.3, 0.01, "isometric", PROJ_OPTS);
      ctx.save();
      ctx.beginPath();
      ctx.moveTo(f1.x, f1.y); ctx.lineTo(f2.x, f2.y); ctx.lineTo(f3.x, f3.y); ctx.lineTo(f4.x, f4.y);
      ctx.closePath();
      ctx.fillStyle = "rgba(255, 244, 196, 0.28)";
      ctx.fill();
      ctx.restore();
    }
  }

  function drawWindowWestWithSunbeam(wy, fill, frame, isNight) {
    var p1 = ENGINE.project(0, wy - 0.65, 0.48, "isometric", PROJ_OPTS);
    var p2 = ENGINE.project(0, wy + 0.65, 0.48, "isometric", PROJ_OPTS);
    var p3 = ENGINE.project(0, wy + 0.65, 1.38, "isometric", PROJ_OPTS);
    var p4 = ENGINE.project(0, wy - 0.65, 1.38, "isometric", PROJ_OPTS);

    ctx.beginPath();
    ctx.moveTo(p1.x, p1.y); ctx.lineTo(p2.x, p2.y); ctx.lineTo(p3.x, p3.y); ctx.lineTo(p4.x, p4.y);
    ctx.closePath();
    ctx.fillStyle = fill;
    ctx.fill();
    ctx.strokeStyle = frame;
    ctx.lineWidth = 2;
    ctx.stroke();

    if (!isNight) {
      var f1 = ENGINE.project(0.05, wy - 0.55, 0.01, "isometric", PROJ_OPTS);
      var f2 = ENGINE.project(0.05, wy + 0.55, 0.01, "isometric", PROJ_OPTS);
      var f3 = ENGINE.project(2.2, wy + 1.0, 0.01, "isometric", PROJ_OPTS);
      var f4 = ENGINE.project(2.2, wy - 0.1, 0.01, "isometric", PROJ_OPTS);
      ctx.save();
      ctx.beginPath();
      ctx.moveTo(f1.x, f1.y); ctx.lineTo(f2.x, f2.y); ctx.lineTo(f3.x, f3.y); ctx.lineTo(f4.x, f4.y);
      ctx.closePath();
      ctx.fillStyle = "rgba(255, 244, 196, 0.24)";
      ctx.fill();
      ctx.restore();
    }
  }

  function drawInteriorPartitions(isNight, mode) {
    var pStyle = {
      top: isNight ? "#475569" : "#fffaf0",
      left: isNight ? "#334155" : "#f0dfca",
      right: isNight ? "#1e293b" : "#dec7aa",
      stroke: isNight ? "#64748b" : "#5c4332",
      lineWidth: 1.2
    };
    var glassStyle = {
      top: isNight ? "rgba(147,197,253,0.42)" : "rgba(186,230,253,0.68)",
      left: isNight ? "rgba(96,165,250,0.3)" : "rgba(125,211,252,0.48)",
      right: isNight ? "rgba(59,130,246,0.25)" : "rgba(56,189,248,0.4)",
      stroke: isNight ? "#60a5fa" : "#7c6555",
      lineWidth: 0.9
    };

    function wallSeg(gx, gy, dx, dy) {
      ENGINE.drawIsoBox(ctx, gx, gy, 0, dx, dy, 0.42, pStyle, mode, PROJ_OPTS);
      ENGINE.drawIsoBox(ctx, gx, gy, 0.42, dx, dy, 0.15, glassStyle, mode, PROJ_OPTS);
    }

    wallSeg(6.92, 0, 0.16, 6);
    wallSeg(14.92, 0, 0.16, 6);
    wallSeg(5.92, 10, 0.16, 6);
    wallSeg(10.92, 10, 0.16, 6);
    wallSeg(15.92, 10, 0.16, 6);
    [[0, 3], [5, 5], [12, 5], [19, 3]].forEach(function (seg) { wallSeg(seg[0], 5.92, seg[1], 0.16); });
    [[0, 2], [4, 4], [10, 3], [15, 3], [20, 2]].forEach(function (seg) { wallSeg(seg[0], 9.92, seg[1], 0.16); });
  }

  /* ------------------------------------------------------------------------
     9. Nano Banana Sprite Drawers for Furniture, Decor & 12 Cat Employees
     ------------------------------------------------------------------------ */
  function drawSpriteCentered(img, cx, cy, targetW, flipX, tiltRad, squashY, alpha) {
    var aspect = img.naturalHeight / Math.max(1, img.naturalWidth);
    var drawW = targetW;
    var drawH = drawW * aspect;
    ctx.save();
    if (typeof alpha === "number" && alpha < 1) ctx.globalAlpha = alpha;
    ctx.translate(cx, cy);
    if (tiltRad) ctx.rotate(tiltRad);
    ctx.scale(flipX ? -1 : 1, squashY || 1);
    ctx.drawImage(img, -drawW / 2, -drawH, drawW, drawH);
    ctx.restore();
  }

  function drawSpriteFrame(img, frameIdx, frameCount, cx, cy, targetW, flipX, tiltRad, squashY, alpha) {
    var count = Math.max(1, frameCount || 1);
    var idx = ((frameIdx % count) + count) % count;
    var frameW = img.naturalWidth / count;
    var frameH = img.naturalHeight;
    var aspect = frameH / Math.max(1, frameW);
    var drawW = targetW;
    var drawH = drawW * aspect;
    ctx.save();
    if (typeof alpha === "number" && alpha < 1) ctx.globalAlpha = alpha;
    ctx.translate(cx, cy);
    if (tiltRad) ctx.rotate(tiltRad);
    ctx.scale(flipX ? -1 : 1, squashY || 1);
    ctx.drawImage(img, idx * frameW, 0, frameW, frameH, -drawW / 2, -drawH, drawW, drawH);
    ctx.restore();
  }

  function drawFurnitureSprite(item, alphaOverride) {
    var cat = CATALOG_MAP[item.type] || { sprite: "prop_desk", scale: 1.2, yOff: 12, glow: null };
    var pt = ENGINE.project(item.tx + 0.5, item.ty + 0.5, 0, state.mode, PROJ_OPTS);
    var a = typeof alphaOverride === "number" ? alphaOverride : 1;
    var isNight = state.theme === "night";

    // Soft cozy contact shadow on floor
    ctx.save();
    ctx.fillStyle = isNight ? "rgba(8, 12, 26, 0.36)" : "rgba(92, 67, 50, 0.17)";
    ctx.beginPath();
    ctx.ellipse(pt.x, pt.y + 3, 21, 10, 0, 0, Math.PI * 2);
    ctx.fill();

    // Warm Amber Mood-Lamp Halo in Night Mode!
    if (isNight && cat.glow && a > 0.8) {
      var grad = ctx.createRadialGradient(pt.x, pt.y - 16, 4, pt.x, pt.y - 16, 44);
      grad.addColorStop(0, "rgba(255, 223, 148, 0.34)");
      grad.addColorStop(1, "rgba(255, 223, 148, 0)");
      ctx.fillStyle = grad;
      ctx.beginPath();
      ctx.arc(pt.x, pt.y - 16, 44, 0, Math.PI * 2);
      ctx.fill();
    }
    ctx.restore();

    var img = getSprite(cat.sprite);
    if (img) {
      var baseW = (state.mode === "plan2d" ? 42 : 52) * (cat.scale || 1.2);
      var flipX = (item.rot || 0) % 2 === 1;
      drawSpriteCentered(img, pt.x, pt.y + (cat.yOff || 12), baseW, flipX, 0, 1, a);
    }

    // Subtle live ambient micro-particles (steam on espresso, bubbles on bio_bench, glint on trophy)
    if (a > 0.9 && item.type === "espresso") {
      var sOff = (state.time * 12) % 14;
      ctx.fillStyle = "rgba(255, 255, 255, " + (0.65 - sOff / 24).toFixed(2) + ")";
      ctx.beginPath();
      ctx.arc(pt.x + 6, pt.y - 34 - sOff, 3.2, 0, Math.PI * 2);
      ctx.fill();
    } else if (a > 0.9 && item.type === "bio_bench") {
      var bOff = (state.time * 14) % 14;
      ctx.fillStyle = "rgba(52, 211, 153, " + (0.8 - bOff / 20).toFixed(2) + ")";
      ctx.beginPath();
      ctx.arc(pt.x - 4, pt.y - 30 - bOff, 2.8, 0, Math.PI * 2);
      ctx.fill();
    }
  }

  function drawWaterCoolerProp() {
    var img = getSprite("decor_water_cooler");
    if (!img) return;
    var pt = ENGINE.project(5.6, 6.45, 0, state.mode, PROJ_OPTS);
    ctx.fillStyle = "rgba(92, 67, 50, 0.16)";
    ctx.beginPath();
    ctx.ellipse(pt.x, pt.y + 2, 13, 6, 0, 0, Math.PI * 2);
    ctx.fill();
    drawSpriteCentered(img, pt.x, pt.y + 8, state.mode === "plan2d" ? 36 : 44, false, 0, 1, 1);
  }

  function drawCatAgent(agent) {
    var isPlayer = state.playerMode && agent.id === state.playerAgentId;
    var isSelected = state.selectedEntity && state.selectedEntity.kind === "agent" && state.selectedEntity.id === agent.id;
    var isMoving = agent.path.length > 0 || (isPlayer && (state.keysDown.w || state.keysDown.a || state.keysDown.s || state.keysDown.d || state.keysDown.arrowup || state.keysDown.arrowdown || state.keysDown.arrowleft || state.keysDown.arrowright));

    var pt = ENGINE.project(agent.gx, agent.gy, 0, state.mode, PROJ_OPTS);
    var x = pt.x;
    var y = pt.y;

    var sheetKey = "cat_" + agent.key + "_walk_sheet";
    var sheetImg = isMoving ? getSprite(sheetKey) : null;
    var sheetMeta = isMoving ? getSpriteMeta(sheetKey) : null;
    var useWalkSheet = Boolean(isMoving && sheetImg && sheetMeta && sheetMeta.frames > 1);
    var frameCount = useWalkSheet ? sheetMeta.frames : 1;
    var frameIdx = useWalkSheet ? computeWalkFrame(agent.walkPhase, frameCount) : 0;
    if (useWalkSheet && isReducedMotionPreferred()) {
      frameIdx = Math.floor(frameIdx / 2) * 2;
    }
    var isAirPhase = useWalkSheet && (frameIdx === 2 || frameIdx === 3 || frameIdx === 6 || frameIdx === 7);

    // Soft contact shadow (breathes subtly with stride weight)
    ctx.save();
    ctx.fillStyle = isAirPhase ? "rgba(74, 51, 36, 0.18)" : "rgba(74, 51, 36, 0.23)";
    ctx.beginPath();
    ctx.ellipse(x, y + 3, isAirPhase ? 12.6 : 14.5, isAirPhase ? 6.2 : 7.2, 0, 0, Math.PI * 2);
    ctx.fill();

    // Player or Selection Halo Ring
    if (isPlayer || isSelected) {
      ctx.strokeStyle = isPlayer ? "#0f766e" : "#f59e0b";
      ctx.lineWidth = 2.6;
      ctx.beginPath();
      ctx.ellipse(x, y + 3, 18, 9.5, 0, 0, Math.PI * 2);
      ctx.stroke();
    }

    var flipX = typeof agent.faceLeft === "boolean"
      ? agent.faceLeft
      : (agent.facing === "SW" || agent.facing === "NW");
    var baseCatW = state.mode === "plan2d" ? 42 : 52;

    if (useWalkSheet) {
      var baseWalkMeta = getSpriteMeta("cat_" + agent.key + "_walk");
      var widthScale = (baseWalkMeta && baseWalkMeta.w > 0 && sheetMeta.frameW > 0)
        ? (sheetMeta.frameW / baseWalkMeta.w)
        : 1.18;
      agent.walkFrame = frameIdx;
      agent.usingWalkSheet = true;
      agent.lastRenderTilt = 0;
      drawSpriteFrame(sheetImg, frameIdx, frameCount, x, y + 10, baseCatW * widthScale, flipX, 0, 1, 1);
    } else {
      var spriteKey = "cat_" + agent.key + (isMoving ? "_walk" : "_work");
      var img = getSprite(spriteKey) || getSprite("cat_" + agent.key + "_walk");
      var breatheSquash = (isMoving || isReducedMotionPreferred())
        ? 1
        : 1 + Math.sin(state.time * 3.4 + agent.homeTx) * 0.025;
      agent.walkFrame = 0;
      agent.usingWalkSheet = false;
      agent.lastRenderTilt = 0;
      if (img) {
        drawSpriteCentered(img, x, y + 7, baseCatW, flipX, 0, breatheSquash, 1);
      }
    }

    // Tiny soft progress bar during WORK state
    if (agent.aiState === "WORK" && !isPlayer && agent.workProgress > 12) {
      ctx.fillStyle = "rgba(92, 67, 50, 0.65)";
      roundRect(ctx, x - 13, y - 52, 26, 5, 3);
      ctx.fill();
      ctx.fillStyle = "#34d399";
      roundRect(ctx, x - 12, y - 51, Math.max(3, Math.round(24 * agent.workProgress / 100)), 3, 2);
      ctx.fill();
    }

    // PLAYER Indicator above head
    if (isPlayer) {
      var py = y - 58 - Math.sin(state.time * 5) * 3;
      ctx.fillStyle = "#0f766e";
      ctx.font = "800 10.5px Pretendard, sans-serif";
      ctx.textAlign = "center";
      ctx.fillText("▼ PLAYER", x, py);
    }
    ctx.restore();
  }

  function roundRect(c, x, y, w, h, r) {
    c.beginPath();
    c.moveTo(x + r, y);
    c.lineTo(x + w - r, y);
    c.quadraticCurveTo(x + w, y, x + w, y + r);
    c.lineTo(x + w, y + h - r);
    c.quadraticCurveTo(x + w, y + h, x + w - r, y + h);
    c.lineTo(x + r, y + h);
    c.quadraticCurveTo(x, y + h, x, y + h - r);
    c.lineTo(x, y + r);
    c.quadraticCurveTo(x, y, x + r, y);
    c.closePath();
  }

  function drawBuildGhost() {
    if (!state.buildMode || !state.hoverTile) return;
    var tx = state.hoverTile.tx;
    var ty = state.hoverTile.ty;
    if (tx < 0 || ty < 0 || tx >= COLS || ty >= ROWS) return;

    if (state.buildTool === "remove") {
      var target = state.occupiedMap[tx + "," + ty];
      ENGINE.drawIsoBox(ctx, tx, ty, 0.02, 1, 1, 0, {
        top: target ? "rgba(225,29,72,0.45)" : "rgba(148,163,184,0.22)",
        stroke: target ? "#e11d48" : "#94a3b8",
        lineWidth: 2.2
      }, state.mode, PROJ_OPTS);
      return;
    }

    var ghostType = state.buildTool === "move"
      ? (state.movingItem ? state.movingItem.type : null)
      : state.selectedCatalogType;
    if (!ghostType) return;

    var ignoreId = state.movingItem ? state.movingItem.id : null;
    var valid = canPlaceAt(tx, ty, ignoreId);
    ENGINE.drawIsoBox(ctx, tx, ty, 0.02, 1, 1, 0, {
      top: valid ? "rgba(52,211,153,0.45)" : "rgba(244,63,94,0.48)",
      stroke: valid ? "#059669" : "#e11d48",
      lineWidth: 2.4
    }, state.mode, PROJ_OPTS);

    drawFurnitureSprite({ type: ghostType, tx: tx, ty: ty, rot: state.buildRot }, valid ? 0.72 : 0.45);
  }

  /* ------------------------------------------------------------------------
     10. Screen-Space Collision-Free Room Plaques, Name Capsules & Bubbles
     ------------------------------------------------------------------------ */
  function worldToScreen(gx, gy, gz) {
    var pt = ENGINE.project(gx, gy, gz || 0, state.mode, PROJ_OPTS);
    var cam = state.camera.getState();
    return { x: cam.x + pt.x * cam.zoom, y: cam.y + pt.y * cam.zoom };
  }

  function rectsOverlap(a, b) {
    return a.x < b.x + b.w + 2 && a.x + a.w + 2 > b.x && a.y < b.y + b.h + 1 && a.y + a.h + 1 > b.y;
  }

  var ROOM_LABEL_ANCHORS = {
    command: { gx: 3.4, gy: 4.9 },
    atelier: { gx: 10.6, gy: 4.9 },
    verify: { gx: 18.4, gy: 4.9 },
    lounge: { gx: 2.5, gy: 8.2 },
    studio: { gx: 2.8, gy: 15.3 },
    biolab: { gx: 8.5, gy: 15.3 },
    quant: { gx: 13.5, gy: 15.3 },
    infra: { gx: 19.0, gy: 15.3 }
  };

  function drawScreenSpaceLabels(vw, vh) {
    var isNight = state.theme === "night";
    var isMobile = vw <= 520;
    var cam = state.camera.getState();
    var allBoxes = [];

    ctx.save();
    ctx.font = (isMobile ? "800 8.5px" : "800 11px") + " Pretendard, 'Malgun Gothic', sans-serif";
    ctx.textAlign = "center";

    // 1. Cozy Cream Room Plaques (drawn after walls & furniture -> never occluded)
    ROOMS.forEach(function (r) {
      var anc = ROOM_LABEL_ANCHORS[r.id] || { gx: r.x + r.w / 2, gy: r.y + r.h - 0.6 };
      var sp = worldToScreen(anc.gx, anc.gy, 0.02);
      var labelText = isMobile ? r.name.replace("중앙 캣카페 라운지", "캣카페 라운지") : r.name;
      var tw = ctx.measureText(labelText).width;
      var pw = tw + (isMobile ? 8 : 12);
      var ph = isMobile ? 13 : 18;
      var rx = Math.max(3, Math.min(vw - pw - 3, sp.x - pw / 2));
      var ry = Math.max(3, Math.min(vh - ph - 3, sp.y - ph / 2));

      var rBox = { x: rx, y: ry, w: pw, h: ph };
      var tries = 0;
      while (tries < 4) {
        var hit = false;
        for (var k = 0; k < allBoxes.length; k += 1) {
          if (rectsOverlap(rBox, allBoxes[k])) { hit = true; break; }
        }
        if (!hit) break;
        tries += 1;
        rBox.y = ry + (tries % 2 === 1 ? Math.ceil(tries / 2) * (ph + 2) : -Math.ceil(tries / 2) * (ph + 2));
      }
      rBox.y = Math.max(3, Math.min(vh - ph - 3, rBox.y));
      allBoxes.push(rBox);

      ctx.fillStyle = isNight ? "rgba(38, 48, 77, 0.9)" : "rgba(255, 253, 247, 0.92)";
      ctx.strokeStyle = isNight ? "#f3d5a5" : "#5c4332";
      ctx.lineWidth = 1.3;
      roundRect(ctx, rBox.x, rBox.y, rBox.w, rBox.h, 8);
      ctx.fill();
      ctx.stroke();
      ctx.fillStyle = isNight ? "#fff7e6" : "#4a3324";
      ctx.fillText(labelText, rBox.x + rBox.w / 2, rBox.y + rBox.h - (isMobile ? 3.2 : 5));
    });

    // 2. Soft Cream Capsule Cat Name Tags (collision-avoidant)
    var showAllTags = !isMobile || cam.zoom >= 0.55;
    ctx.font = (isMobile ? "800 8.5px" : "800 10.5px") + " Pretendard, 'Malgun Gothic', sans-serif";
    var tagBoxes = [];
    var sortedAgents = state.agents.slice().sort(function (a, b) {
      return (a.gx + a.gy) - (b.gx + b.gy);
    });

    sortedAgents.forEach(function (agent) {
      var isFocus = (state.playerMode && agent.id === state.playerAgentId) ||
        (state.selectedEntity && state.selectedEntity.kind === "agent" && state.selectedEntity.id === agent.id) ||
        Boolean(agent.bubble) || agent.id === "ToyBot";
      if (!showAllTags && !isFocus) return;

      var sp = worldToScreen(agent.gx, agent.gy, 0);
      var tw = ctx.measureText(agent.id).width;
      var nw = tw + 10;
      var nh = isMobile ? 13 : 16;
      var baseX = Math.max(2, Math.min(vw - nw - 2, sp.x - nw / 2));
      var baseY = sp.y + Math.max(7, 8 * cam.zoom);

      var box = { x: baseX, y: baseY, w: nw, h: nh, id: agent.id };
      var tries = 0;
      while (tries < 8) {
        var hit = false;
        for (var i = 0; i < allBoxes.length; i += 1) {
          if (rectsOverlap(box, allBoxes[i])) { hit = true; break; }
        }
        if (!hit) break;
        tries += 1;
        box.y = baseY + (tries % 2 === 1 ? Math.ceil(tries / 2) * (nh + 2) : -Math.ceil(tries / 2) * (nh + 2));
      }
      box.y = Math.max(2, Math.min(vh - nh - 2, box.y));
      allBoxes.push(box);
      tagBoxes.push(box);

      ctx.fillStyle = isNight ? "rgba(38, 48, 77, 0.92)" : "#fffdf7";
      ctx.strokeStyle = isNight ? "#f3d5a5" : "#5c4332";
      ctx.lineWidth = 1.4;
      roundRect(ctx, box.x, box.y, box.w, box.h, 8);
      ctx.fill();
      ctx.stroke();
      ctx.fillStyle = isNight ? "#fff7e6" : "#4a3324";
      ctx.fillText(agent.id, box.x + box.w / 2, box.y + box.h - 4);
    });
    state.lastTagBoxes = tagBoxes;

    // 3. Cute Short Speech Bubbles (compact & throttled on narrow mobile screens)
    var compactBubble = vw < 560;
    ctx.font = (compactBubble ? "800 9px" : (isMobile ? "800 10px" : "800 11px")) + " Pretendard, 'Malgun Gothic', sans-serif";
    var bubbleAgents = sortedAgents.filter(function (a) { return Boolean(a.bubble); });
    if (compactBubble && bubbleAgents.length > 1) {
      var selId = state.selectedEntity && state.selectedEntity.kind === "agent" ? state.selectedEntity.id : null;
      var chosen = bubbleAgents.find(function (a) { return a.id === selId; }) || bubbleAgents[0];
      bubbleAgents = [chosen];
    }
    bubbleAgents.forEach(function (agent) {
      var sp = worldToScreen(agent.gx, agent.gy, 0);
      var labelTxt = compactBubble && agent.bubble.length > 11 ? agent.bubble.slice(0, 10) + "…" : agent.bubble;
      var bw = Math.min(compactBubble ? 124 : 190, ctx.measureText(labelTxt).width + (compactBubble ? 12 : 16));
      var bh = compactBubble ? 17 : 22;
      var bx = Math.max(4, Math.min(vw - bw - 4, sp.x - bw / 2));
      var by = Math.max(4, sp.y - Math.max(compactBubble ? 32 : 44, (compactBubble ? 46 : 62) * cam.zoom));
      ctx.save();
      if (compactBubble) ctx.globalAlpha = 0.9;
      ctx.fillStyle = isNight ? "#26304d" : "#fffdf7";
      ctx.strokeStyle = "#5c4332";
      ctx.lineWidth = compactBubble ? 1.2 : 1.6;
      roundRect(ctx, bx, by, bw, bh, compactBubble ? 8 : 10);
      ctx.fill();
      ctx.stroke();
      ctx.fillStyle = isNight ? "#fff7e6" : "#4a3324";
      ctx.fillText(labelTxt, bx + bw / 2, by + (compactBubble ? 11.5 : 14.5));
      ctx.restore();
    });

    ctx.restore();
  }

  // Stage size is cached (ResizeObserver / resize) so the 60fps loop never
  // forces a synchronous layout by reading clientWidth/clientHeight per frame.
  var stageSize = { w: 0, h: 0 };
  function readStageSize() {
    if (!dom.canvasStage) return;
    stageSize.w = dom.canvasStage.clientWidth || 1280;
    stageSize.h = dom.canvasStage.clientHeight || 720;
  }

  function renderFrame() {
    if (!ctx) return;
    var dpr = window.devicePixelRatio || 1;
    if (!stageSize.w) readStageSize();
    var vw = stageSize.w;
    var vh = stageSize.h;
    if (dom.canvas.width !== Math.round(vw * dpr) || dom.canvas.height !== Math.round(vh * dpr)) {
      dom.canvas.width = Math.round(vw * dpr);
      dom.canvas.height = Math.round(vh * dpr);
    }

    ctx.save();
    ctx.scale(dpr, dpr);
    ctx.fillStyle = state.theme === "night" ? "#1c233b" : "#fff8ec";
    ctx.fillRect(0, 0, vw, vh);

    var cam = state.camera.getState();
    ctx.translate(cam.x, cam.y);
    ctx.scale(cam.zoom, cam.zoom);

    // 1. Pastel & Honey-Oak Office Floor + Cream Walls + Sunbeams + Paw Rug
    drawFloorAndWalls();

    // 2. Soft White Paw Dust Puffs behind walking cats
    state.pawDust.forEach(function (d) {
      var dp = ENGINE.project(d.gx, d.gy, 0.02, state.mode, PROJ_OPTS);
      var ratio = Math.max(0, d.life / d.maxLife);
      ctx.fillStyle = "rgba(255, 255, 255, " + (ratio * 0.7).toFixed(2) + ")";
      ctx.beginPath();
      ctx.arc(dp.x, dp.y + 3, 2.5 + (1 - ratio) * 4, 0, Math.PI * 2);
      ctx.fill();
    });

    // 3. Painter's Algorithm Depth-Sorted Sprites (Water Cooler + 14 Furniture Types + 12 Cat Employees)
    var drawables = [{ kind: "cooler", depth: 13.0 }];
    state.furniture.forEach(function (f) {
      drawables.push({ kind: "furn", depth: (f.tx + 0.5) + (f.ty + 0.5), item: f });
    });
    state.agents.forEach(function (a) {
      drawables.push({ kind: "agent", depth: a.gx + a.gy + 0.08, item: a });
    });
    drawables.sort(function (a, b) { return a.depth - b.depth; });

    for (var i = 0; i < drawables.length; i += 1) {
      var d = drawables[i];
      if (d.kind === "cooler") drawWaterCoolerProp();
      else if (d.kind === "furn") drawFurnitureSprite(d.item, 1);
      else drawCatAgent(d.item);
    }

    // 4. Build Mode Real Sprite Ghost Preview
    drawBuildGhost();

    // 5. Floating Coin / Heart / Purr Particles
    ctx.font = "800 12px Pretendard, 'Malgun Gothic', sans-serif";
    ctx.textAlign = "center";
    state.particles.forEach(function (p) {
      var pt = ENGINE.project(p.gx, p.gy, p.gz, state.mode, PROJ_OPTS);
      ctx.save();
      ctx.globalAlpha = Math.max(0, p.life / p.maxLife);
      ctx.fillStyle = p.color;
      ctx.fillText(p.text, pt.x, pt.y);
      ctx.restore();
    });

    ctx.restore();

    // 6. Screen-Space Room Plaques, Collision-Free Name Capsules & Bubbles
    ctx.save();
    ctx.scale(dpr, dpr);
    drawScreenSpaceLabels(vw, vh);
    ctx.restore();
  }

  /* ------------------------------------------------------------------------
     11. Tycoon Shop Build Actions & Cat Employee ID Card
     ------------------------------------------------------------------------ */
  function placeFurniture(type, tx, ty, rot) {
    if (!CATALOG_MAP[type]) return { ok: false, reason: "unknown_type" };
    if (!canPlaceAt(tx, ty, null)) return { ok: false, reason: "blocked" };
    var item = { id: "f-" + (state.nextFurnId++), type: type, tx: tx, ty: ty, rot: (rot || 0) % 4 };
    state.furniture.push(item);
    rebuildOccupiedMap();
    saveFurniture();
    state.audio.play("place_item");
    var c = CATALOG_MAP[type];
    showToast("✨ " + c.name + " 배치 완료! (행복도 +" + c.comfort + ")");
    return { ok: true, item: item };
  }

  function removeFurnitureAt(tx, ty) {
    var existing = state.occupiedMap[tx + "," + ty];
    if (!existing) return { ok: false, reason: "empty" };
    state.furniture = state.furniture.filter(function (f) { return f.id !== existing.id; });
    rebuildOccupiedMap();
    saveFurniture();
    state.audio.play("remove_item");
    showToast("가구를 정리했습니다.");
    return { ok: true, removedId: existing.id };
  }

  function resetFurnitureLayout() {
    state.furniture = createDefaultFurniture();
    state.movingItem = null;
    rebuildOccupiedMap();
    saveFurniture();
    state.audio.play("click_tile");
    showToast("초기 고양이 사옥 배치로 복원했습니다!");
  }

  function openAgentCard(agent) {
    state.selectedEntity = { kind: "agent", id: agent.id };
    var room = getRoomAt(Math.floor(agent.gx), Math.floor(agent.gy));
    var portraitEntry = ATLAS_DATA["cat_" + agent.key + "_walk"];
    var portraitSrc = portraitEntry ? portraitEntry.src : "";
    var mood = Math.round(agent.energy);

    dom.cardKind.textContent = "🐾 냥이 사원증";
    dom.cardTitle.textContent = agent.id;
    dom.cardBody.innerHTML =
      '<div class="portrait-row">' +
        '<div class="portrait-frame">' +
          (portraitSrc ? '<img src="' + portraitSrc + '" alt="' + agent.breed + '">' : '<span>🐱</span>') +
        '</div>' +
        '<div class="portrait-meta">' +
          '<span class="breed-tag">' + agent.breed + '</span>' +
          '<p class="mini-desc">' + agent.quirk + '</p>' +
        '</div>' +
      '</div>' +
      '<div class="mood-bar-wrap"><span>기분</span><div class="mood-track"><div class="mood-fill" style="width:' + mood + '%"></div></div><span>' + mood + '%</span></div>' +
      '<div class="mini-kv"><span>담당 역할</span><b>' + agent.role + '</b></div>' +
      '<div class="mini-kv"><span>현재 위치</span><b>' + room.name + '</b></div>' +
      '<div class="mini-actions">' +
        '<button type="button" class="hud-btn btn-churu" id="btnGiveChuru">🐟 츄르 간식 주기</button>' +
        '<button type="button" class="hud-btn btn-mint" id="btnControlThisBot">🎮 직접 조종</button>' +
        '<button type="button" class="hud-btn btn-warm" id="btnSendCatTower">🗼 캣타워 쉬러 보내기</button>' +
      '</div>';
    dom.infoCard.classList.remove("hidden");

    document.getElementById("btnGiveChuru").onclick = function () { giveChuruTreat(agent); };
    document.getElementById("btnControlThisBot").onclick = function () {
      state.playerMode = true;
      state.playerAgentId = agent.id;
      syncPlayerHud();
      showToast("🎮 이제 " + agent.id + " (" + agent.breed + ")을 WASD로 조종합니다!");
    };
    document.getElementById("btnSendCatTower").onclick = function () {
      sendAgentToRest(agent);
      showBubble(agent, "🗼 캣타워로 달려간다냥!", 2.2);
    };
  }

  function openFurnitureCard(item) {
    state.selectedEntity = { kind: "furniture", id: item.id };
    var cat = CATALOG_MAP[item.type] || { name: "가구", comfort: 5, desc: "", sprite: "prop_desk" };
    var entry = ATLAS_DATA[cat.sprite];
    dom.cardKind.textContent = "🛋️ 사옥 인테리어 가구";
    dom.cardTitle.textContent = cat.name;
    dom.cardBody.innerHTML =
      '<div class="portrait-row">' +
        '<div class="portrait-frame">' +
          (entry ? '<img src="' + entry.src + '" alt="' + cat.name + '">' : '<span>🪑</span>') +
        '</div>' +
        '<div class="portrait-meta"><p class="mini-desc">' + cat.desc + '</p></div>' +
      '</div>' +
      '<div class="mini-kv"><span>행복도 보너스</span><b>+' + cat.comfort + '점</b></div>' +
      '<div class="mini-kv"><span>배치 위치</span><b>(' + item.tx + ', ' + item.ty + ')</b></div>';
    dom.infoCard.classList.remove("hidden");
  }

  function closeInfoCard() {
    state.selectedEntity = null;
    dom.infoCard.classList.add("hidden");
  }

  function renderCatalogStrip() {
    dom.catalogStrip.innerHTML = "";
    CATALOG.forEach(function (c) {
      var btn = document.createElement("button");
      btn.type = "button";
      btn.className = "cat-item" + (state.selectedCatalogType === c.type ? " is-selected" : "");
      btn.setAttribute("role", "option");
      btn.setAttribute("data-cat", c.type);
      var entry = ATLAS_DATA[c.sprite];
      var thumbHtml = entry ? '<img class="cat-thumb" src="' + entry.src + '" alt="' + c.name + '">' : '<span>🪑</span>';
      btn.innerHTML = thumbHtml + '<span class="cat-name">' + c.name + '</span><span class="cat-pts">+🏡 ' + c.comfort + '</span>';
      btn.onclick = function () {
        state.selectedCatalogType = c.type;
        state.buildTool = "place";
        state.movingItem = null;
        syncBuildToolbar();
        renderCatalogStrip();
      };
      dom.catalogStrip.appendChild(btn);
    });
  }

  function syncBuildToolbar() {
    dom.buildDock.classList.toggle("hidden", !state.buildMode);
    dom.btnBuildMode.classList.toggle("is-active", state.buildMode);
    dom.btnBuildMode.setAttribute("aria-pressed", state.buildMode ? "true" : "false");
    dom.canvas.classList.toggle("is-building", state.buildMode);
    ["toolPlace", "toolMove", "toolRemove"].forEach(function (id) {
      var el = dom[id];
      el.classList.toggle("is-active", el.getAttribute("data-tool") === state.buildTool);
    });
  }

  function syncPlayerHud() {
    dom.btnPlayerMode.classList.toggle("is-active", state.playerMode);
    dom.btnPlayerMode.setAttribute("aria-pressed", state.playerMode ? "true" : "false");
    dom.hudPlayerTag.classList.toggle("hidden", !state.playerMode);
    dom.hudPlayerTag.textContent = "🎮 조종 중: " + state.playerAgentId;
  }

  function fitCamera() {
    var vw = dom.canvasStage.clientWidth || 1280;
    var vh = dom.canvasStage.clientHeight || 720;
    var bounds = ENGINE.computeStageBounds([
      { x: -0.6, y: -0.6, w: COLS + 1.2, h: ROWS + 1.2, wallHeight: 1.9 }
    ], state.mode, PROJ_OPTS);
    bounds.maxY += 18;
    bounds.height = Math.max(1, bounds.maxY - bounds.minY);
    state.camera.fitToBounds(bounds, vw, vh, vw <= 768 ? 14 : 36);
  }

  /* ------------------------------------------------------------------------
     12. Input Wiring, Boot & Verification Bridge (window.JHJ_GAME)
     ------------------------------------------------------------------------ */
  function bindEvents() {
    var dragging = false;
    var moved = false;
    var lastX = 0;
    var lastY = 0;

    dom.canvas.addEventListener("pointerdown", function (e) {
      if (e.button !== undefined && e.button !== 0) return;
      dragging = true;
      moved = false;
      lastX = e.clientX;
      lastY = e.clientY;
    });

    window.addEventListener("pointermove", function (e) {
      var rect = dom.canvas.getBoundingClientRect();
      var pick = ENGINE.screenToGridTile(e.clientX, e.clientY, rect, state.camera.getState(), state.mode, PROJ_OPTS);
      state.hoverTile = { tx: pick.tx, ty: pick.ty };

      if (!dragging) return;
      var dx = e.clientX - lastX;
      var dy = e.clientY - lastY;
      if (Math.abs(dx) > 4 || Math.abs(dy) > 4) {
        moved = true;
        dom.canvas.classList.add("is-panning");
      }
      if (moved) {
        lastX = e.clientX;
        lastY = e.clientY;
        state.camera.panBy(dx, dy);
      }
    });

    window.addEventListener("pointerup", function (e) {
      if (!dragging) return;
      dragging = false;
      dom.canvas.classList.remove("is-panning");
      if (moved) return;

      var rect = dom.canvas.getBoundingClientRect();
      if (e.clientX < rect.left || e.clientX > rect.right || e.clientY < rect.top || e.clientY > rect.bottom) return;
      var pick = ENGINE.screenToGridTile(e.clientX, e.clientY, rect, state.camera.getState(), state.mode, PROJ_OPTS);

      if (state.buildMode) {
        if (state.buildTool === "place") {
          var res = placeFurniture(state.selectedCatalogType, pick.tx, pick.ty, state.buildRot);
          if (!res.ok) {
            state.audio.play("stamp_fail");
            showToast("벽이나 출입구, 다른 가구 위에는 놓을 수 없어요!");
          }
        } else if (state.buildTool === "remove") {
          removeFurnitureAt(pick.tx, pick.ty);
        } else if (state.buildTool === "move") {
          if (!state.movingItem) {
            var existing = state.occupiedMap[pick.tx + "," + pick.ty];
            if (existing) {
              state.movingItem = existing;
              state.buildRot = existing.rot || 0;
              showToast("옮길 빈 타일을 클릭하세요 (R: 회전)");
            }
          } else if (canPlaceAt(pick.tx, pick.ty, state.movingItem.id)) {
            state.movingItem.tx = pick.tx;
            state.movingItem.ty = pick.ty;
            state.movingItem.rot = state.buildRot;
            state.movingItem = null;
            rebuildOccupiedMap();
            saveFurniture();
            state.audio.play("place_item");
            showToast("가구를 새 자리로 옮겼습니다!");
          } else {
            state.audio.play("stamp_fail");
            showToast("그 자리에는 옮길 수 없어요!");
          }
        }
        return;
      }

      var hitAgent = null;
      var bestD = 0.85;
      state.agents.forEach(function (a) {
        var d = Math.hypot(a.gx - pick.gx, a.gy - pick.gy);
        if (d < bestD) { bestD = d; hitAgent = a; }
      });
      if (hitAgent) {
        state.audio.play("click_tile");
        openAgentCard(hitAgent);
        return;
      }

      var hitFurn = state.occupiedMap[pick.tx + "," + pick.ty];
      if (hitFurn) {
        state.audio.play("click_tile");
        openFurnitureCard(hitFurn);
        return;
      }

      if (isWalkable(pick.tx, pick.ty)) {
        var mover = findAgentById(state.playerAgentId);
        if (mover) {
          assignPath(mover, pick.tx, pick.ty, "WALK_CMD");
          state.audio.play("click_tile");
        }
      }
    });

    dom.canvas.addEventListener("wheel", function (e) {
      e.preventDefault();
      var rect = dom.canvas.getBoundingClientRect();
      state.camera.zoomBy(e.deltaY < 0 ? 1.1 : 0.9, e.clientX - rect.left, e.clientY - rect.top);
    }, { passive: false });

    dom.btnViewIso.onclick = function () {
      state.mode = "isometric";
      dom.btnViewIso.classList.add("is-active"); dom.btnViewIso.setAttribute("aria-pressed", "true");
      dom.btnViewPlan.classList.remove("is-active"); dom.btnViewPlan.setAttribute("aria-pressed", "false");
      fitCamera();
    };
    dom.btnViewPlan.onclick = function () {
      state.mode = "plan2d";
      dom.btnViewPlan.classList.add("is-active"); dom.btnViewPlan.setAttribute("aria-pressed", "true");
      dom.btnViewIso.classList.remove("is-active"); dom.btnViewIso.setAttribute("aria-pressed", "false");
      fitCamera();
    };
    function applyPublicTheme(nextTheme) {
      var normalized = (nextTheme === "night" || nextTheme === "dark") ? "night" : "day";
      state.theme = normalized;
      document.documentElement.setAttribute("data-theme", state.theme);
      dom.btnTheme.textContent = state.theme === "day" ? "☀️ 낮" : "🌙 밤";
      dom.btnTheme.setAttribute("aria-pressed", state.theme === "night" ? "true" : "false");
      renderFrame();
    }
    dom.btnTheme.onclick = function () {
      applyPublicTheme(state.theme === "day" ? "night" : "day");
    };
    window.addEventListener("message", function (event) {
      if (event.origin !== window.location.origin) return;
      var data = event.data;
      if (!data || data.type !== "jhjoon-blog-theme") return;
      if (data.theme === "dark" || data.theme === "night" || data.theme === "light" || data.theme === "day") {
        applyPublicTheme(data.theme);
      }
    });
    try {
      if (window.parent && window.parent !== window && window.location.origin && window.location.origin !== "null") {
        window.parent.postMessage({ type: "jhjoon-toy-ready" }, window.location.origin);
      }
    } catch (_) {
      // Ignore cross-frame notification errors in standalone mode
    }

    document.querySelectorAll("[data-speed]").forEach(function (btn) {
      btn.onclick = function () {
        state.speed = Number(btn.getAttribute("data-speed"));
        document.querySelectorAll("[data-speed]").forEach(function (b) {
          var on = b === btn;
          b.classList.toggle("is-active", on);
          b.setAttribute("aria-pressed", on ? "true" : "false");
        });
      };
    });

    dom.btnPlayerMode.onclick = function () {
      state.playerMode = !state.playerMode;
      if (state.playerMode) {
        state.buildMode = false;
        syncBuildToolbar();
        showToast("🎮 WASD / 방향키로 " + state.playerAgentId + "을 직접 걸어 다니게 해보세요!");
      }
      syncPlayerHud();
    };
    dom.btnBuildMode.onclick = function () {
      state.buildMode = !state.buildMode;
      if (state.buildMode) {
        state.playerMode = false;
        syncPlayerHud();
        closeInfoCard();
        if (state.cutscene) state.cutscene.hideDockForOverlay();
      }
      else state.movingItem = null;
      syncBuildToolbar();
    };
    dom.btnBuildDone.onclick = function () { state.buildMode = false; state.movingItem = null; syncBuildToolbar(); };
    ["toolPlace", "toolMove", "toolRemove"].forEach(function (id) {
      dom[id].onclick = function () { state.buildTool = dom[id].getAttribute("data-tool"); state.movingItem = null; syncBuildToolbar(); };
    });
    dom.toolRotate.onclick = function () { state.buildRot = (state.buildRot + 1) % 4; state.audio.play("click_tile"); };
    dom.btnResetLayout.onclick = resetFurnitureLayout;

    document.querySelectorAll("[data-event]").forEach(function (btn) {
      btn.onclick = function () { triggerOfficeEvent(btn.getAttribute("data-event")); };
    });

    if (dom.btnCinema) {
      dom.btnCinema.onclick = function () {
        if (state.cutscene) state.cutscene.openModal();
      };
    }
    dom.btnFit.onclick = fitCamera;
    dom.btnSound.onclick = function () {
      var muted = state.audio.toggleMute();
      dom.btnSound.textContent = muted ? "🔇" : "🔊";
      dom.btnSound.setAttribute("aria-pressed", muted ? "false" : "true");
    };
    dom.btnCloseCard.onclick = closeInfoCard;

    window.addEventListener("keydown", function (e) {
      var k = e.key.toLowerCase();
      if (k === "w" || k === "a" || k === "s" || k === "d" || k.indexOf("arrow") === 0) {
        if (!state.playerMode && !state.buildMode) { state.playerMode = true; syncPlayerHud(); }
        state.keysDown[k] = true;
      } else if (k === " " || k === "e") {
        if (state.playerMode) { e.preventDefault(); triggerPlayerInteract(); }
      } else if (k === "r" && state.buildMode) {
        state.buildRot = (state.buildRot + 1) % 4; state.audio.play("click_tile");
      } else if (k === "escape") {
        if (state.cutscene && state.cutscene.dismissAll()) return;
        closeInfoCard();
        if (state.buildMode) { state.buildMode = false; state.movingItem = null; syncBuildToolbar(); }
      }
    });
    window.addEventListener("keyup", function (e) { state.keysDown[e.key.toLowerCase()] = false; });
    window.addEventListener("resize", fitCamera);
  }

  function cacheDom() {
    dom.canvasStage = document.getElementById("canvasStage");
    dom.canvas = document.getElementById("officeCanvas");
    dom.coinIconImg = document.getElementById("coinIconImg");
    dom.hudCoinsText = document.getElementById("hudCoinsText");
    dom.hudComfort = document.getElementById("hudComfort");
    dom.hudGpu = document.getElementById("hudGpu");
    dom.hudPlayerTag = document.getElementById("hudPlayerTag");
    dom.btnViewIso = document.getElementById("btnViewIso");
    dom.btnViewPlan = document.getElementById("btnViewPlan");
    dom.btnTheme = document.getElementById("btnTheme");
    dom.btnPlayerMode = document.getElementById("btnPlayerMode");
    dom.btnBuildMode = document.getElementById("btnBuildMode");
    dom.btnCinema = document.getElementById("btnCinema");
    dom.btnFit = document.getElementById("btnFit");
    dom.btnSound = document.getElementById("btnSound");
    dom.toastBanner = document.getElementById("toastBanner");
    dom.interactHint = document.getElementById("interactHint");
    dom.interactText = document.getElementById("interactText");
    dom.infoCard = document.getElementById("infoCard");
    dom.cardKind = document.getElementById("cardKind");
    dom.cardTitle = document.getElementById("cardTitle");
    dom.cardBody = document.getElementById("cardBody");
    dom.btnCloseCard = document.getElementById("btnCloseCard");
    dom.buildDock = document.getElementById("buildDock");
    dom.catalogStrip = document.getElementById("catalogStrip");
    dom.toolPlace = document.getElementById("toolPlace");
    dom.toolMove = document.getElementById("toolMove");
    dom.toolRotate = document.getElementById("toolRotate");
    dom.toolRemove = document.getElementById("toolRemove");
    dom.btnResetLayout = document.getElementById("btnResetLayout");
    dom.btnBuildDone = document.getElementById("btnBuildDone");
  }

  function applyCleanHardwareChip() {
    var gpu = SNAPSHOT && SNAPSHOT.gpu;
    if (gpu && typeof gpu.temp_c === "number") {
      var mood = gpu.temp_c < 55 ? "쾌적" : (gpu.temp_c < 75 ? "열일 중" : "풀가동");
      dom.hudGpu.textContent = "🖥️ 그래픽카드 " + gpu.temp_c + "°C " + mood;
    } else {
      dom.hudGpu.textContent = "🖥️ 그래픽카드 쾌적";
    }
    if (ATLAS_DATA.ui_paw_coin && ATLAS_DATA.ui_paw_coin.src) {
      dom.coinIconImg.src = ATLAS_DATA.ui_paw_coin.src;
      dom.coinIconImg.classList.remove("hidden");
    }
    dom.hudCoinsText.textContent = "🐾 " + state.pawCoins + " 냥코인";
  }

  function exposeGameBridge() {
    window.JHJ_GAME = {
      version: "3.0.0-office-cat",
      getState: function () {
        return {
          mode: state.mode,
          theme: state.theme,
          speed: state.speed,
          playerMode: state.playerMode,
          playerAgentId: state.playerAgentId,
          buildMode: state.buildMode,
          buildRot: state.buildRot,
          comfortScore: computeComfortScore(),
          pawCoins: state.pawCoins,
          churuGivenCount: state.churuGivenCount,
          furnitureCount: state.furniture.length,
          catalogCount: CATALOG.length,
          agentCount: state.agents.length,
          roomCount: ROOMS.length,
          pawDustCount: state.pawDust.length,
          loopRunning: Boolean(loop.rafId)
        };
      },
      getSpriteAudit: function () {
        var keys = Object.keys(SPRITE_IMAGES);
        var loaded = 0;
        var minW = Infinity;
        var walkSheetKeys = [];
        keys.forEach(function (k) {
          var im = SPRITE_IMAGES[k];
          if (im && im.complete && im.naturalWidth > 0) {
            loaded += 1;
            if (im.naturalWidth < minW) minW = im.naturalWidth;
            var meta = ATLAS_DATA[k];
            if (meta && meta.frames > 1) walkSheetKeys.push(k);
          }
        });
        return {
          total: keys.length,
          loaded: loaded,
          minNaturalWidth: isFinite(minW) ? minW : 0,
          walkSheetCount: walkSheetKeys.length,
          walkSheetKeys: walkSheetKeys,
          keys: keys
        };
      },
      getAgents: function () {
        return state.agents.map(function (a) {
          return {
            id: a.id, breed: a.breed, gx: a.gx, gy: a.gy,
            tx: Math.floor(a.gx), ty: Math.floor(a.gy),
            facing: a.facing, faceLeft: Boolean(a.faceLeft),
            walkPhase: a.walkPhase, walkFrame: a.walkFrame || 0,
            usingWalkSheet: Boolean(a.usingWalkSheet),
            lastRenderTilt: a.lastRenderTilt || 0,
            aiState: a.aiState, energy: a.energy, pathLen: a.path.length, bubble: a.bubble
          };
        });
      },
      getFurniture: function () {
        return state.furniture.map(function (f) { return Object.assign({}, f); });
      },
      openAgentCardById: function (id) {
        var a = findAgentById(id);
        if (!a) return false;
        openAgentCard(a);
        return true;
      },
      focusAgent: function (id, zoom) {
        var a = findAgentById(id);
        if (!a) return false;
        var pt = ENGINE.project(a.gx, a.gy, 0, state.mode, PROJ_OPTS);
        var vw = dom.canvasStage.clientWidth || 1280;
        var vh = dom.canvasStage.clientHeight || 720;
        state.camera.focusPoint(pt.x, pt.y, vw, vh, zoom || 1.45);
        renderFrame();
        return true;
      },
      giveChuruById: function (id) { return giveChuruTreat(findAgentById(id)); },
      placeFurniture: placeFurniture,
      removeFurnitureAt: removeFurnitureAt,
      resetFurniture: resetFurnitureLayout,
      canPlaceAt: canPlaceAt,
      isWalkable: isWalkable,
      canCrossEdge: canCrossEdge,
      triggerEvent: triggerOfficeEvent,
      interactPlayer: triggerPlayerInteract,
      openCutscene: function (id, mode) {
        if (!state.cutscene) return false;
        if (mode === "dock") state.cutscene.cueDock(id);
        else state.cutscene.openModal(id);
        return true;
      },
      closeCutscene: function () {
        return state.cutscene ? state.cutscene.dismissAll() : false;
      },
      getCutsceneState: function () {
        return state.cutscene ? state.cutscene.getState() : null;
      },
      stepSimulation: function (totalMs) {
        var remaining = Math.max(0, totalMs || 0);
        while (remaining > 0) {
          var chunk = Math.min(50, remaining);
          stepSimulation(chunk);
          remaining -= chunk;
        }
        renderFrame();
      },
      setHoverTile: function (tx, ty) {
        state.hoverTile = { tx: tx, ty: ty };
        renderFrame();
      },
      getLayoutMetrics: function () {
        var vw = dom.canvasStage.clientWidth || 1280;
        var vh = dom.canvasStage.clientHeight || 720;
        var corners = [
          worldToScreen(-0.24, -0.24, 1.75),
          worldToScreen(COLS, 0, 0),
          worldToScreen(0, ROWS, 0),
          worldToScreen(COLS, ROWS, -0.48)
        ];
        var minX = Math.min.apply(null, corners.map(function (c) { return c.x; }));
        var maxX = Math.max.apply(null, corners.map(function (c) { return c.x; }));
        var tags = state.lastTagBoxes || [];
        var overlaps = 0;
        for (var i = 0; i < tags.length; i += 1) {
          for (var j = i + 1; j < tags.length; j += 1) {
            if (rectsOverlap(tags[i], tags[j])) overlaps += 1;
          }
        }
        return { vw: vw, vh: vh, minX: minX, maxX: maxX, tagOverlaps: overlaps, tagCount: tags.length };
      }
    };
  }

  var lastTs = 0;
  // The loop only runs while the canvas is on screen and the tab is visible:
  // IntersectionObserver (implicit root = top-level viewport, so it also works
  // when the toy is embedded in a blog post iframe) + visibilitychange.
  var loop = { rafId: 0, onScreen: true, pageVisible: !document.hidden };
  function loopShouldRun() {
    return loop.onScreen && loop.pageVisible;
  }
  function animationLoop(ts) {
    loop.rafId = 0;
    if (!loopShouldRun()) {
      lastTs = 0;
      return;
    }
    if (!lastTs) lastTs = ts;
    var dtMs = Math.min(60, ts - lastTs);
    lastTs = ts;
    stepSimulation(dtMs);
    renderFrame();
    loop.rafId = window.requestAnimationFrame(animationLoop);
  }
  function resumeLoop() {
    if (loopShouldRun() && !loop.rafId) {
      lastTs = 0;
      loop.rafId = window.requestAnimationFrame(animationLoop);
    }
  }
  function bindLoopVisibility() {
    if ("IntersectionObserver" in window) {
      var io = new IntersectionObserver(function (entries) {
        entries.forEach(function (entry) {
          loop.onScreen = entry.isIntersecting;
        });
        resumeLoop();
      }, { threshold: 0 });
      io.observe(dom.canvas);
    }
    document.addEventListener("visibilitychange", function () {
      loop.pageVisible = !document.hidden;
      resumeLoop();
    });
    if ("ResizeObserver" in window) {
      var ro = new ResizeObserver(function () {
        readStageSize();
        fitCamera();
        if (!loop.rafId) renderFrame();
      });
      ro.observe(dom.canvasStage);
    } else {
      window.addEventListener("resize", readStageSize);
    }
  }

  function boot() {
    preloadSprites();
    cacheDom();
    ctx = dom.canvas.getContext("2d");
    loadState();
    initAgents();
    applyCleanHardwareChip();
    renderCatalogStrip();
    syncBuildToolbar();
    syncPlayerHud();
    if (window.JHJ_CUTSCENE_PLAYER) {
      state.cutscene = window.JHJ_CUTSCENE_PLAYER.createController({
        getSprite: getSprite
      });
    }
    bindEvents();
    exposeGameBridge();
    fitCamera();
    if (state.cutscene) {
      state.cutscene.cueDock("opening_morning");
    }
    var scout = findAgentById("ScoutBot");
    if (scout) assignPath(scout, 10, 7, "WALK_REST");
    var idea = findAgentById("IdeaBot");
    if (idea) assignPath(idea, 17, 2, "WALK_VERIFY");
    readStageSize();
    renderFrame();
    bindLoopVisibility();
    resumeLoop();
  }

  if (document.readyState === "loading") {
    document.addEventListener("DOMContentLoaded", boot);
  } else {
    boot();
  }
})();
