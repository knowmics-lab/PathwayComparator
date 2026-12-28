(function () {
  "use strict";

  var CONTAINER_ID = "searchWizard";
  var MAX_RENDERED_OPTIONS = 200;

  var state = {
    step: 1,
    searchMode: "Pathway",
    outputType: "neighbors",
    maxHops: 1,
    backwardPaths: true,
    forwardPaths: true,
    onlyPerturbed: true,
    allNodes: [],
    allPathways: [],
    selections: {},
    dynamicChoices: null,
    loadingDynamic: false,
    requestSeq: 0,
    searchText: {}
  };

  function getStepPlan(searchMode) {
    if (searchMode === "Pathway") {
      return [
        { key: "pathway", label: "Pathway", source: "staticPathways" },
        { key: "gene", label: "Node", source: "dynamicNodes" }
      ];
    }
    return [
      { key: "gene", label: "Node", source: "staticNodes" },
      { key: "pathway", label: "Pathway", source: "dynamicPathways" }
    ];
  }

  function currentPlan() {
    return getStepPlan(state.searchMode);
  }

  function isSelectionComplete(value) {
    return Array.isArray(value) && value.length > 0;
  }

  function el(tag, attrs, children) {
    var e = document.createElement(tag);
    attrs = attrs || {};
    Object.keys(attrs).forEach(function (k) {
      if (k === "class") e.className = attrs[k];
      else if (k === "text") e.textContent = attrs[k];
      else if (k.indexOf("data-") === 0) e.setAttribute(k, attrs[k]);
      else e[k] = attrs[k];
    });
    (children || []).forEach(function (c) { if (c) e.appendChild(c); });
    return e;
  }

  function labelMapOf(choices) {
    var m = new Map();
    (choices || []).forEach(function (c) { m.set(c.value, c.label); });
    return m;
  }

  var SUMMARY_MAX_ITEMS = 3;
  function summaryLabel(value, choiceList) {
    var labels = labelMapOf(choiceList);
    var labelFor = function (v) { return labels.has(v) ? labels.get(v) : v; };
    var vals = value || [];
    if (vals.length > SUMMARY_MAX_ITEMS) {
      if ((choiceList || []).length > 0 && vals.length === choiceList.length) return "all " + vals.length;
      return vals.slice(0, SUMMARY_MAX_ITEMS).map(labelFor).join(", ") + " \u2026 (+" + (vals.length - SUMMARY_MAX_ITEMS) + " more)";
    }
    return vals.map(labelFor).join(", ");
  }

  var MAX_RENDERED_TAGS = 30;
  function renderListPicker(key, choices, selected, onChange, placeholder) {
    var wrap = el("div", { class: "wiz-list-picker-inner" });
    var searchTxt = state.searchText[key] || "";
    var labels = labelMapOf(choices);
    var selectedSet = new Set(selected);

    var tagsRow = el("div", { class: "wiz-selected-tags" });
    selected.slice(0, MAX_RENDERED_TAGS).forEach(function (v) {
      var label = labels.has(v) ? labels.get(v) : v;
      var removeBtn = el("button", { class: "wiz-tag-remove", type: "button", text: "\u00d7" });
      removeBtn.addEventListener("click", function (ev) {
        ev.stopPropagation();
        onChange(selected.filter(function (x) { return x !== v; }));
      });
      tagsRow.appendChild(el("span", { class: "wiz-tag" }, [
        el("span", { class: "wiz-tag-text", text: label }),
        removeBtn
      ]));
    });
    if (selected.length > MAX_RENDERED_TAGS) {
      tagsRow.appendChild(el("span", {
        class: "wiz-tag wiz-tag-more",
        text: "+" + (selected.length - MAX_RENDERED_TAGS) + " more"
      }));
    }
    if (selected.length > 0) wrap.appendChild(tagsRow);

    var searchInput = el("input", {
      class: "wiz-search-input", type: "text",
      placeholder: placeholder || "Search...", value: searchTxt
    });
    searchInput.addEventListener("input", function (ev) {
      state.searchText[key] = ev.target.value;
      render();
      var refreshed = document.querySelector('[data-search-key="' + key + '"]');
      if (refreshed) {
        refreshed.focus();
        var pos = refreshed.value.length;
        refreshed.setSelectionRange(pos, pos);
      }
    });
    searchInput.setAttribute("data-search-key", key);
    wrap.appendChild(searchInput);

    var needle = searchTxt.toLowerCase();
    var filtered = choices.filter(function (c) {
      return !needle || c.label.toLowerCase().indexOf(needle) !== -1;
    });
    var shown = filtered.slice(0, MAX_RENDERED_OPTIONS);

    var listEl = el("div", { class: "wiz-option-list" });
    if (shown.length === 0) {
      listEl.appendChild(el("div", { class: "wiz-option-empty", text: "No matching options" }));
    } else {
      shown.forEach(function (c) {
        var isSel = selectedSet.has(c.value);
        var checkbox = el("input", { type: "checkbox" });
        checkbox.checked = isSel;
        var row = el("div", { class: "wiz-option-row" + (isSel ? " wiz-option-selected" : "") }, [
          checkbox,
          el("span", { class: "wiz-option-text", text: c.label })
        ]);
        row.addEventListener("click", function () {
          if (isSel) onChange(selected.filter(function (x) { return x !== c.value; }));
          else onChange(selected.concat([c.value]));
        });
        listEl.appendChild(row);
      });
      if (filtered.length > MAX_RENDERED_OPTIONS) {
        listEl.appendChild(el("div", {
          class: "wiz-option-more",
          text: "+" + (filtered.length - MAX_RENDERED_OPTIONS) + " more \u2014 keep typing to narrow down"
        }));
      }
    }
    wrap.appendChild(listEl);

    var actions = el("div", { class: "wiz-list-actions" }, [
      el("span", { class: "wiz-list-count", text: selected.length + " selected" })
    ]);
    var links = el("span", { class: "wiz-list-links" });
    var pending = filtered.filter(function (c) { return !selectedSet.has(c.value); });
    if (pending.length > 0) {
      var selectAllBtn = el("button", {
        class: "wiz-select-all-link", type: "button",
        text: (searchTxt ? "Select all matching (" : "Select all (") + filtered.length + ")"
      });
      selectAllBtn.addEventListener("click", function () {
        onChange(selected.concat(pending.map(function (c) { return c.value; })));
      });
      links.appendChild(selectAllBtn);
    }
    if (selected.length > 0) {
      var clearBtn = el("button", { class: "wiz-clear-link", type: "button", text: "Clear" });
      clearBtn.addEventListener("click", function () { onChange([]); });
      links.appendChild(clearBtn);
    }
    actions.appendChild(links);
    wrap.appendChild(actions);

    return wrap;
  }

  function renderModeToggle() {
    function toggleGroup(label, options, currentValue, onSelect) {
      var btns = options.map(function (opt) {
        var btn = el("button", {
          class: "wiz-toggle-btn" + (opt.value === currentValue ? " selected" : ""),
          type: "button", text: opt.label
        });
        btn.addEventListener("click", function () { onSelect(opt.value); });
        return btn;
      });
      return el("div", { class: "wiz-toggle-group" }, [
        el("span", { class: "wiz-toggle-group-label", text: label }),
        el("div", { class: "wiz-toggle-btns" }, btns)
      ]);
    }

    var searchByGroup = toggleGroup("Search by", [
      { value: "Pathway", label: "Pathway" }, { value: "Node", label: "Node" }
    ], state.searchMode, function (v) {
      if (v === state.searchMode) return;
      state.searchMode = v;
      if (state.step === 1) { state.selections = {}; state.dynamicChoices = null; state.loadingDynamic = false; }
      else resetFromStep(2);
      render();
    });

    var outputTypeGroup = toggleGroup("Output type", [
      { value: "neighbors", label: "Ego-network" }, { value: "paths", label: "All paths" }
    ], state.outputType, function (v) {
      if (v === state.outputType) return;
      state.outputType = v;
      render();
    });

    return el("div", { class: "wiz-toggle-row" }, [searchByGroup, outputTypeGroup]);
  }

  function settingCheckbox(label, hint, checked, disabled, onToggle) {
    var cb = el("input", { type: "checkbox" });
    cb.checked = checked;
    cb.disabled = disabled;
    cb.addEventListener("change", function (ev) { onToggle(ev.target.checked); });
    return el("div", { class: "wiz-toggle-group", title: hint }, [
      el("label", { style: "display:flex; align-items:center; gap:6px; cursor:" + (disabled ? "default" : "pointer") + ";" }, [
        cb, el("span", { text: label })
      ])
    ]);
  }

  function renderSettingsRow() {
    var row = el("div", { class: "wiz-toggle-row", style: "margin-top:6px;" });

    var hopsInput = el("input", { type: "number", min: "1", max: "20", step: "1", value: state.maxHops });
    hopsInput.style.width = "60px";
    hopsInput.addEventListener("change", function (ev) {
      var v = parseInt(ev.target.value, 10);
      state.maxHops = (isNaN(v) || v < 1) ? 1 : v;
      maybeEmitSelection();
    });
    row.appendChild(el("div", {
      class: "wiz-toggle-group",
      title: "Maximum distance (number of edges) from the selected nodes"
    }, [
      el("span", { class: "wiz-toggle-group-label", text: "Max hops" }),
      hopsInput
    ]));

    if (state.outputType === "paths") {
      row.appendChild(settingCheckbox("Backward paths",
        "Paths whose edges point towards the selected nodes",
        state.backwardPaths, state.backwardPaths && !state.forwardPaths, function (checked) {
          state.backwardPaths = checked;
          render();
          maybeEmitSelection();
        }));
      row.appendChild(settingCheckbox("Forward paths",
        "Paths whose edges leave the selected nodes",
        state.forwardPaths, state.forwardPaths && !state.backwardPaths, function (checked) {
          state.forwardPaths = checked;
          render();
          maybeEmitSelection();
        }));
      row.appendChild(settingCheckbox("Show only perturbed nodes",
        "Show only paths whose nodes are all perturbed (besides the selected nodes)",
        state.onlyPerturbed, false, function (checked) {
          state.onlyPerturbed = checked;
          maybeEmitSelection();
        }));
    }
    return row;
  }

  function requestDynamicChoices(plan, firstStepValue) {
    state.loadingDynamic = true;
    state.dynamicChoices = null;
    state.requestSeq += 1;
    var seq = state.requestSeq;
    window.__wizardLastSeq = seq;
    Shiny.setInputValue("wizard_request_step2", {
      searchMode: state.searchMode,
      role: plan[1].source === "dynamicNodes" ? "nodesForPathway" : "pathwaysForNodes",
      value: firstStepValue,
      seq: seq
    }, { priority: "event" });
  }

  function resetFromStep(fromStep, preserveOwnValue) {
    if (preserveOwnValue) {
      var plan = currentPlan();
      var planIdx = fromStep - 2;
      var key = (planIdx >= 0 && plan[planIdx]) ? plan[planIdx].key : null;
      var preserved = key ? state.selections[key] : null;
      state.selections = {};
      if (key) state.selections[key] = preserved;
    } else if (fromStep <= 2) {
      state.selections = {};
    }
    state.dynamicChoices = null;
    state.loadingDynamic = false;
    state.step = fromStep;
  }

  function onStepValueChange(stepIndex, planEntry, newValue) {
    state.selections[planEntry.key] = newValue;
    render();
    var plan = currentPlan();
    if (stepIndex === plan.length - 1) maybeEmitSelection();
  }

  function goToNextStep(stepIndex, planEntry) {
    var plan = currentPlan();
    var value = state.selections[planEntry.key];
    var nextEntry = plan[stepIndex + 1];
    if (nextEntry && (nextEntry.source === "dynamicNodes" || nextEntry.source === "dynamicPathways")) {
      requestDynamicChoices(plan, value);
    }
    state.step = stepIndex + 3;
    render();
  }

  function maybeEmitSelection() {
    var plan = currentPlan();
    var allDone = plan.every(function (p) { return isSelectionComplete(state.selections[p.key]); });
    if (!allDone) {
      Shiny.setInputValue("wizardSelection", null);
      return;
    }
    var payload = {
      searchMode: state.searchMode,
      outputType: state.outputType,
      pathway: state.selections.pathway || null,
      gene: state.selections.gene || null,
      maxHops: state.maxHops,
      backward: state.backwardPaths,
      forward: state.forwardPaths,
      onlyPerturbed: state.onlyPerturbed
    };
    Shiny.setInputValue("wizardSelection", payload, { priority: "event" });
  }

  function renderSingleStep(stepIndex, planEntry, choices) {
    var current = state.selections[planEntry.key] || [];
    return renderListPicker(planEntry.key, choices, current, function (newSel) {
      onStepValueChange(stepIndex, planEntry, newSel);
    }, "Search " + planEntry.label.toLowerCase() + "...");
  }

  function choicesForSource(source) {
    if (source === "staticNodes") return state.allNodes;
    if (source === "staticPathways") return state.allPathways;
    return state.dynamicChoices || [];
  }

  function renderSelectionStep(stepIndex, planEntry) {
    var isDynamic = planEntry.source === "dynamicNodes" || planEntry.source === "dynamicPathways";
    if (isDynamic && state.loadingDynamic) {
      return el("div", { class: "wiz-loading", text: "Loading " + planEntry.label.toLowerCase() + "..." });
    }
    var choices = choicesForSource(planEntry.source);
    var wrap = el("div", {});
    wrap.appendChild(el("div", { class: "wiz-list-picker" }, [renderSingleStep(stepIndex, planEntry, choices)]));

    var plan = currentPlan();
    if (stepIndex < plan.length - 1) {
      var value = state.selections[planEntry.key];
      var complete = isSelectionComplete(value);
      var nextBtn = el("button", {
        class: "wiz-toggle-btn" + (complete ? " selected" : ""),
        type: "button", text: "Next", style: "margin-top:10px;"
      });
      if (!complete) { nextBtn.disabled = true; nextBtn.style.opacity = "0.5"; nextBtn.style.cursor = "default"; }
      else nextBtn.addEventListener("click", function () { goToNextStep(stepIndex, planEntry); });
      wrap.appendChild(nextBtn);
    }
    return wrap;
  }

  function renderCompletedSummary(stepIndex, planEntry) {
    var choices = choicesForSource(planEntry.source);
    var value = state.selections[planEntry.key];
    var text = summaryLabel(value, choices);
    var row = el("div", { class: "wiz-completed-summary" }, [
      el("div", { class: "wiz-summary-chip" }, [
        el("span", { class: "wiz-chip-text", text: planEntry.label + ": " + text })
      ]),
      el("span", { class: "wiz-edit-hint", text: "change" })
    ]);
    row.addEventListener("click", function () {
      resetFromStep(stepIndex + 2, true);
      render();
    });
    return row;
  }

  function renderProgress(plan) {
    var totalSteps = 1 + plan.length;
    var labels = ["Mode"].concat(plan.map(function (p) { return p.label; }));
    var bar = el("div", { class: "wiz-progress" });
    for (var i = 1; i <= totalSteps; i++) {
      var cls = "wiz-progress-step";
      if (i < state.step) cls += " completed";
      else if (i === state.step) cls += " active";
      var circleText = i < state.step ? "\u2713" : String(i);
      var stepDiv = el("div", { class: cls }, [
        el("div", { class: "wiz-progress-circle", text: circleText }),
        el("div", { class: "wiz-progress-label", text: labels[i - 1] })
      ]);
      if (i < state.step) {
        stepDiv.style.cursor = "pointer";
        stepDiv.addEventListener("click", function (clickedStep) {
          return function () { resetFromStep(clickedStep, clickedStep > 1); render(); };
        }(i));
      }
      bar.appendChild(stepDiv);
      if (i < totalSteps) bar.appendChild(el("div", { class: "wiz-progress-line" }));
    }
    return bar;
  }

  function render() {
    var container = document.getElementById(CONTAINER_ID);
    if (!container) return;
    var plan = currentPlan();

    var totalSteps = 1 + plan.length;
    if (state.step > totalSteps) state.step = totalSteps;

    var root = el("div", { class: "search-wizard" });
    root.appendChild(renderProgress(plan));

    var body = el("div", { class: "wiz-step-body" });

    if (state.step === 1) {
      body.appendChild(renderModeToggle());
      body.appendChild(renderSettingsRow());
      var nextBtn = el("button", {
        class: "wiz-toggle-btn selected", type: "button", text: "Next",
        style: "margin-top:12px;"
      });
      nextBtn.addEventListener("click", function () { state.step = 2; render(); });
      body.appendChild(nextBtn);
    } else {
      var modeRow = el("div", { class: "wiz-completed-summary" }, [
        el("div", { class: "wiz-summary-chip" }, [
          el("span", {
            class: "wiz-chip-text",
            text: "Search by " + state.searchMode + " \u2014 " +
              (state.outputType === "neighbors" ? "Ego-network" : "All paths")
          })
        ]),
        el("span", { class: "wiz-edit-hint", text: "change" })
      ]);
      modeRow.addEventListener("click", function () { resetFromStep(1); render(); });
      body.appendChild(modeRow);
      body.appendChild(renderSettingsRow());

      for (var i = 0; i < plan.length; i++) {
        var stepNum = i + 2;
        if (stepNum < state.step) {
          body.appendChild(renderCompletedSummary(i, plan[i]));
        } else if (stepNum === state.step) {
          body.appendChild(el("div", { class: "wiz-step-title", text: plan[i].label }));
          body.appendChild(renderSelectionStep(i, plan[i]));
        }
      }
    }

    root.appendChild(body);

    var resetBtn = el("button", { class: "wiz-reset-link", type: "button", text: "Start over" });
    resetBtn.addEventListener("click", function () {
      state.step = 1;
      state.selections = {};
      state.dynamicChoices = null;
      state.loadingDynamic = false;
      state.searchText = {};
      render();
      Shiny.setInputValue("wizardSelection", null);
    });
    root.appendChild(resetBtn);

    container.innerHTML = "";
    container.appendChild(root);
  }

  document.addEventListener("DOMContentLoaded", function () {
    if (typeof Shiny === "undefined") return;

    Shiny.addCustomMessageHandler("wizard_init", function (msg) {
      state.allNodes = msg.allNodes || [];
      state.allPathways = msg.allPathways || [];
      state.step = 1;
      state.selections = {};
      state.dynamicChoices = null;
      state.loadingDynamic = false;
      state.searchText = {};
      render();
    });

    Shiny.addCustomMessageHandler("wizard_step2_choices", function (msg) {
      if (msg.seq !== window.__wizardLastSeq) return; // risposta superata
      state.dynamicChoices = msg.choices || [];
      state.loadingDynamic = false;
      render();
    });

    var prepareTimer = null;
    function sendPrepare() {
      if (prepareTimer) { clearTimeout(prepareTimer); prepareTimer = null; }
      Shiny.setInputValue("wizardPrepare", Date.now(), { priority: "event" });
    }
    Shiny.addCustomMessageHandler("schedule_wizard_prepare", function (msg) {
      if (prepareTimer) clearTimeout(prepareTimer);
      prepareTimer = setTimeout(sendPrepare, 8000);
    });
    if (window.jQuery) {
      window.jQuery(document).on("shiny:value", function (e) {
        if (e.name === "nodeComparisonTable" && prepareTimer) setTimeout(function () { if (prepareTimer) sendPrepare(); }, 300);
      });
      window.jQuery(document).on("shown.bs.tab", "a[data-toggle='tab']", function () {
        if (prepareTimer) sendPrepare();
      });
    }

    render();
  });
})();
