/* Zero-CDN interactive perspective tabs and repository column filter for Cloud VM Audit Matrix (v3) */
(function () {
  "use strict";

  function initVmAuditMatrix() {
    var root = document.getElementById("vmAuditMatrix");
    if (!root) {
      return;
    }

    var tabs = Array.prototype.slice.call(root.querySelectorAll('[role="tab"][data-audit-tab]'));
    var panels = Array.prototype.slice.call(root.querySelectorAll('[role="tabpanel"][data-audit-panel]'));
    var repoButtons = Array.prototype.slice.call(root.querySelectorAll("[data-repo-filter]"));
    var repoColumns = Array.prototype.slice.call(root.querySelectorAll("[data-repo-col]"));
    var liveStatus = document.getElementById("auditLiveStatus");

    function announce(msg) {
      if (liveStatus) {
        liveStatus.textContent = msg;
      }
    }

    function activateTab(tabId, shouldFocus) {
      tabs.forEach(function (tab) {
        var active = tab.getAttribute("data-audit-tab") === tabId;
        tab.setAttribute("aria-selected", active ? "true" : "false");
        tab.setAttribute("tabindex", active ? "0" : "-1");
        if (active && shouldFocus) {
          tab.focus();
        }
      });

      panels.forEach(function (panel) {
        var active = panel.getAttribute("data-audit-panel") === tabId;
        if (active) {
          panel.classList.remove("hidden");
          panel.removeAttribute("hidden");
        } else {
          panel.classList.add("hidden");
          panel.setAttribute("hidden", "");
        }
      });

      var activeTab = tabs.find(function (t) {
        return t.getAttribute("data-audit-tab") === tabId;
      });
      if (activeTab) {
        announce((activeTab.textContent || "").trim() + " 탭이 선택되었습니다.");
      }
    }

    function applyRepoFilter(repoKey) {
      repoButtons.forEach(function (btn) {
        var active = btn.getAttribute("data-repo-filter") === repoKey;
        btn.setAttribute("aria-pressed", active ? "true" : "false");
      });

      repoColumns.forEach(function (el) {
        var colKey = el.getAttribute("data-repo-col");
        var visible = repoKey === "all" || colKey === repoKey;
        el.classList.toggle("is-col-hidden", !visible);
      });

      root.setAttribute("data-active-repo", repoKey);
      announce(repoKey === "all" ? "전체 3개 저장소를 표시합니다." : repoKey + " 저장소만 집중 표시합니다.");
    }

    tabs.forEach(function (tab, idx) {
      tab.addEventListener("click", function () {
        activateTab(tab.getAttribute("data-audit-tab") || "overview", false);
      });

      tab.addEventListener("keydown", function (evt) {
        var nextIdx = null;
        if (evt.key === "ArrowRight") {
          nextIdx = (idx + 1) % tabs.length;
        } else if (evt.key === "ArrowLeft") {
          nextIdx = (idx - 1 + tabs.length) % tabs.length;
        } else if (evt.key === "Home") {
          nextIdx = 0;
        } else if (evt.key === "End") {
          nextIdx = tabs.length - 1;
        }
        if (nextIdx !== null) {
          evt.preventDefault();
          var targetId = tabs[nextIdx].getAttribute("data-audit-tab") || "overview";
          activateTab(targetId, true);
        }
      });
    });

    repoButtons.forEach(function (btn) {
      btn.addEventListener("click", function () {
        applyRepoFilter(btn.getAttribute("data-repo-filter") || "all");
      });
    });
  }

  document.addEventListener("DOMContentLoaded", initVmAuditMatrix);
})();
