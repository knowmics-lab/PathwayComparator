(function () {
  "use strict";

  var MAX_RENDERED_OPTIONS = 200;
  var MAX_RENDERED_TAGS = 30;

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

  function createListFilter(cfg) {
    var CONTAINER_ID = cfg.containerId;
    var state = { choices: [], selected: [], searchText: "" };

    function onChange(newSelected) {
      state.selected = newSelected;
      render();
      Shiny.setInputValue(cfg.inputId, state.selected, { priority: "event" });
    }
    function render() {
      var container = document.getElementById(CONTAINER_ID);
      if (!container) return;

      var wrap = el("div", { class: "wiz-list-picker-inner" });
      var labels = new Map();
      state.choices.forEach(function (c) { labels.set(c.value, c.label); });
      var selectedSet = new Set(state.selected);

      var tagsRow = el("div", { class: "wiz-selected-tags" });
      state.selected.slice(0, MAX_RENDERED_TAGS).forEach(function (v) {
        var label = labels.has(v) ? labels.get(v) : v;
        var removeBtn = el("button", { class: "wiz-tag-remove", type: "button", text: "\u00d7" });
        removeBtn.addEventListener("click", function (ev) {
          ev.stopPropagation();
          onChange(state.selected.filter(function (x) { return x !== v; }));
        });
        tagsRow.appendChild(el("span", { class: "wiz-tag" }, [
          el("span", { class: "wiz-tag-text", text: label }),
          removeBtn
        ]));
      });
      if (state.selected.length > MAX_RENDERED_TAGS) {
        tagsRow.appendChild(el("span", {
          class: "wiz-tag wiz-tag-more",
          text: "+" + (state.selected.length - MAX_RENDERED_TAGS) + " more"
        }));
      }
      if (state.selected.length > 0) wrap.appendChild(tagsRow);

      var searchInput = el("input", {
        class: "wiz-search-input", type: "text",
        placeholder: "Search " + cfg.noun + "...", value: state.searchText
      });
      searchInput.addEventListener("input", function (ev) {
        state.searchText = ev.target.value;
        render();
        var refreshed = document.querySelector("#" + CONTAINER_ID + " .wiz-search-input");
        if (refreshed) {
          refreshed.focus();
          var pos = refreshed.value.length;
          refreshed.setSelectionRange(pos, pos);
        }
      });
      wrap.appendChild(searchInput);

      var filtered = state.choices.filter(function (c) {
        return !state.searchText || c.label.toLowerCase().indexOf(state.searchText.toLowerCase()) !== -1;
      });
      var shown = filtered.slice(0, MAX_RENDERED_OPTIONS);

      var listEl = el("div", { class: "wiz-option-list" });
      if (shown.length === 0) {
        listEl.appendChild(el("div", { class: "wiz-option-empty", text: "No matching " + cfg.noun + "s" }));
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
            if (isSel) onChange(state.selected.filter(function (x) { return x !== c.value; }));
            else onChange(state.selected.concat([c.value]));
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
        el("span", { class: "wiz-list-count", text: state.selected.length + " selected" })
      ]);
      var links = el("span", { class: "wiz-list-links" });
      var pending = filtered.filter(function (c) { return !selectedSet.has(c.value); });
      if (pending.length > 0) {
        var selectAllBtn = el("button", {
          class: "wiz-select-all-link", type: "button",
          text: (state.searchText ? "Select all matching (" : "Select all (") + filtered.length + ")"
        });
        selectAllBtn.addEventListener("click", function () {
          onChange(state.selected.concat(pending.map(function (c) { return c.value; })));
        });
        links.appendChild(selectAllBtn);
      }
      if (state.selected.length > 0) {
        var clearBtn = el("button", { class: "wiz-clear-link", type: "button", text: "Clear" });
        clearBtn.addEventListener("click", function () { onChange([]); });
        links.appendChild(clearBtn);
      }
      actions.appendChild(links);
      wrap.appendChild(actions);

      var outer = el("div", { class: "wiz-list-picker" }, [wrap]);
      container.innerHTML = "";
      container.appendChild(outer);
    }

    function init() {
      if (typeof Shiny === "undefined") return;
      Shiny.addCustomMessageHandler(cfg.initMessage, function (msg) {
        state.choices = msg.choices || [];
        var validValues = new Set(state.choices.map(function (c) { return c.value; }));
        var stillValid = state.selected.filter(function (v) { return validValues.has(v); });
        if (stillValid.length !== state.selected.length) {
          state.selected = stillValid;
          Shiny.setInputValue(cfg.inputId, state.selected, { priority: "event" });
        }
        render();
      });
      render();
    }

    return { init: init };
  }

  var filters = [
    createListFilter({ containerId: "pathwayFilterWidget", inputId: "nodeComparisonPathwayFilter",
                       initMessage: "pathway_filter_init", noun: "pathway" }),
    createListFilter({ containerId: "pathwayNodeFilterWidget", inputId: "pathwayComparisonNodeFilter",
                       initMessage: "pathway_node_filter_init", noun: "node" })
  ];

  document.addEventListener("DOMContentLoaded", function () {
    filters.forEach(function (f) { f.init(); });
  });
})();
