(() => {
  const win = window;
  const doc = win.document;
  const previous = win.__dnaFormControls;
  if (previous) previous.dispose();
  const keys = Object.keys(config.committed);
  const fieldSelector = keys.map(key => `.st-key-${key}`).join(",");
  const calculateKeys = ["calculate_header", "calculate_scenario", "calculate_panel"];
  const root = key => doc.querySelector(`.st-key-${key}`);
  const input = key => root(key)?.querySelector("input");
  const read = (key, widget = root(key)) => {
    const field = widget?.querySelector("input");
    if (!field) return undefined;
    if (field.type === "radio") {
      const checked = widget.querySelector("input:checked");
      return checked?.closest("label").querySelector("p")?.textContent.trim();
    }
    if (field.type === "checkbox") return field.checked;
    if (field.type === "number") return field.value === "" ? NaN : Number(field.value);
    return field.value;
  };
  root("scenario-error")?.removeAttribute("hidden");
  let frame = 0;
  let pending = 0;
  let actionValues = {};
  let queue = Promise.resolve();
  let disposed = false;
  let statusTimer;
  const showStatus = message => {
    const status = doc.querySelector(".copy-status");
    if (!status || disposed) return;
    win.clearTimeout(statusTimer);
    status.textContent = message;
    statusTimer = win.setTimeout(() => { status.textContent = ""; }, 3000);
  };
  const copyLink = async () => {
    // The address bar follows the last calculation, including after a reset
    // or preset change that hasn't yet been applied.
    const url = win.location.href;
    const dirty = doc.documentElement.classList.contains("inputs-pending");
    try {
      await win.navigator.clipboard.writeText(url);
    } catch {
      // Some browsers restrict Clipboard API access on plain HTTP.
      const focused = doc.activeElement;
      const field = doc.createElement("input");
      field.value = url;
      field.readOnly = true;
      field.style.cssText = "position:fixed;opacity:0";
      doc.body.appendChild(field);
      field.select();
      let copied = false;
      try { copied = doc.execCommand("copy"); } catch { /* Clipboard blocked. */ }
      field.remove();
      focused?.focus({preventScroll: true});
      if (!copied) return showStatus("Copy failed. Copy the URL from the address bar.");
    }
    showStatus(dirty ? "Link copied without pending edits" : "Link copied");
  };
  const downloadImage = async ({chartKey, filename}, format) => {
    // Resolve the live chart on every click, including after a fragment rerun.
    const graph = root(chartKey)?.querySelector(".js-plotly-plot");
    if (!graph || !win.Plotly?.downloadImage) return showStatus("Chart loading. Try again shortly.");
    const bounds = graph.getBoundingClientRect();
    try {
      await win.Plotly.downloadImage(graph, {
        format, filename, scale: format === "png" ? 2 : 1,
        width: Math.max(320, Math.round(bounds.width || graph._fullLayout?.width || 1200)),
        height: Math.max(240, Math.round(bounds.height || graph._fullLayout?.height || 500)),
      });
    } catch {
      showStatus("Could not download the chart. Please try again.");
    }
  };

  // The checked model radio controls the drawer. Keep the form mounted so
  // closing, switching models and reopening preserve edits without a rerun.
  const {models} = config;
  const fieldModels = new Map();
  for (const model of models) {
    for (const key of Object.keys(config.actions[`reset_${model}`].values)) fieldModels.set(key, model);
  }
  const editorOpen = () => Boolean(root("cost_model_radio")?.querySelector('input:checked:not([value="0"])'));
  let editorOpener;
  const focusOpener = () => {
    const target = editorOpener?.closest('[data-testid="stSidebar"][aria-expanded="false"]')
      ? doc.querySelector('[data-testid="stExpandSidebarButton"]')
      : editorOpener;
    target?.focus({preventScroll: true});
  };
  let pointerStartedInside = false;
  const pointerdown = event => {
    pointerStartedInside = Boolean(event.target.closest(".st-key-cost-panel"));
  };
  const selectModel = (index, focus = true) => {
    // Defer the radio activation until the original click has completed.
    win.setTimeout(() => {
      if (disposed) return;
      const radio = root("cost_model_radio")?.querySelector(`input[value="${index}"]`);
      if (!radio) return;
      if (!radio.checked) radio.click();
      if (focus && index) radio.focus({preventScroll: true});
      if (focus && !index) focusOpener();
      schedule();
    }, 0);
  };
  const labelEditorControls = () => {
    root("cost_model_radio")?.querySelector('input[value="0"]')?.setAttribute("aria-label", "Close cost editor");
    const selected = root("cost_model_radio")?.querySelector("input:checked");
    const active = models[Number(selected?.value) - 1];
    for (const button of doc.querySelectorAll(".edit-costs")) {
      button.setAttribute("aria-expanded", String(button.dataset.model === active));
    }
  };
  const labelSidebarControls = () => {
    const open = doc.querySelector('[data-testid="stExpandSidebarButton"]');
    const close = doc.querySelector('[data-testid="stSidebarCollapseButton"] button');
    if (open) open.setAttribute("aria-label", "Open inputs");
    root("copy_scenario_link")?.querySelector("button")?.setAttribute("aria-label", "Copy link");
    root("global_reset")?.querySelector("button")?.setAttribute("aria-label", "Reset all inputs");
    const themeLabel = doc.querySelector(".theme-dark") ? "Switch to light mode" : "Switch to dark mode";
    root("theme_toggle")?.querySelector("button")?.setAttribute("aria-label", themeLabel);
    if (close) {
      close.setAttribute("aria-label", "Close inputs");
      const icon = close.querySelector('[data-testid="stIconMaterial"]');
      if (icon && icon.textContent !== "close") icon.textContent = "close";
    }
  };
  const refresh = () => {
    frame = 0;
    labelSidebarControls();
    labelEditorControls();
    let dirty = false;
    const modified = new Set();
    for (const key of keys) {
      const widget = root(key);
      const value = read(key, widget);
      const changed = value !== undefined && value !== config.committed[key] && value !== config.displayed[key];
      widget?.classList.toggle("input-changed", changed);
      dirty ||= changed;
      const model = fieldModels.get(key);
      if (!model) continue;
      // Use the full saved precision until the user actually edits a field.
      const baseline = config.actions[`reset_${model}`].values[key];
      if (changed ? value !== baseline && value !== config.defaultDisplayed[key] : config.committed[key] !== baseline) {
        modified.add(model);
      }
    }
    for (const model of models) {
      const badge = root(`technology-${model}`)?.querySelector(".modified-badge");
      if (badge) badge.hidden = !modified.has(model);
    }
    doc.documentElement.classList.toggle("inputs-pending", dirty);
    for (const key of calculateKeys) {
      const button = root(key)?.querySelector("button");
      const label = button?.querySelector("p");
      const text = dirty ? "Update charts" : "Calculate";
      if (label && label.textContent !== text) label.textContent = text;
      if (button) button.setAttribute("aria-label", dirty ? "Update charts. Inputs changed since the last calculation." : "Calculate");
    }
    const notice = doc.querySelector(".pending-notice");
    const message = dirty ? "Recalculate to update charts." : "Charts up to date";
    if (notice && notice.textContent !== message) notice.textContent = message;
  };
  const schedule = () => {
    if (!frame && !disposed) frame = win.requestAnimationFrame(refresh);
  };
  const settle = () => new Promise(resolve => win.requestAnimationFrame(() => win.setTimeout(resolve, 0)));
  const setValue = async (key, value) => {
    const field = input(key);
    if (read(key) === value) return;
    if (field.type === "radio") {
      const label = Array.from(root(key).querySelectorAll('[data-testid="stRadioOption"]'))
        .find(option => option.querySelector("p")?.textContent.trim() === value);
      label.click();
    } else if (field.type === "checkbox") {
      field.click();
    } else {
      // Use native input events so React and Streamlit's pending form state
      // both receive the edit, including for a currently hidden cost panel.
      Object.getOwnPropertyDescriptor(win.HTMLInputElement.prototype, "value").set.call(field, String(value));
      field.dispatchEvent(new win.Event("input", {bubbles: true}));
      await settle();
      field.dispatchEvent(new win.FocusEvent("focusout", {bubbles: true}));
    }
    await settle();
  };
  const actionFor = target => {
    if (!target.closest("button")) return null;
    return Object.entries(config.actions).find(([key]) => root(key)?.contains(target));
  };
  const click = event => {
    if (disposed) return;
    // Keep a real URL for copying or opening in a new tab. An ordinary
    // activation keeps the current calculation and pending form mounted.
    const noticeLink = event.target.closest('.site-footer a[aria-controls]');
    const dialog = event.target.closest('dialog.legal-notice');
    const plainClick = !(event.ctrlKey || event.metaKey || event.shiftKey || event.altKey);
    if (noticeLink && plainClick) {
      const notice = doc.getElementById(noticeLink.getAttribute("aria-controls"));
      if (!notice?.showModal) return;
      event.preventDefault();
      notice.showModal();
      notice.querySelector(".legal-body").scrollTop = 0;
      notice.querySelector("h2").focus({preventScroll: true});
      return;
    }
    if (dialog) {
      const language = event.target.closest(".legal-language a");
      if (language && plainClick) {
        event.preventDefault();
        dialog.lang = language.hreflang;
        dialog.querySelector(".legal-close").setAttribute("aria-label", dialog.lang === "de" ? "Schließen" : "Close");
        for (const link of dialog.querySelectorAll(".legal-language a")) {
          link.setAttribute("aria-current", String(link === language));
        }
        dialog.querySelector(".legal-body").scrollTop = 0;
      } else if (event.target.closest(".legal-close") || event.target === dialog) {
        dialog.close();
      }
      return;
    }
    const submit = event.target.closest("button");
    if (submit?.matches(".dismiss-error")) {
      event.preventDefault();
      event.stopImmediatePropagation();
      root("scenario-error")?.setAttribute("hidden", "");
      return;
    }
    if (submit?.matches(".edit-costs, .close-costs")) {
      event.preventDefault();
      event.stopImmediatePropagation();
      if (submit.matches(".close-costs")) {
        selectModel(0);
      } else {
        editorOpener = submit;
        if (submit.closest('[data-testid="stSidebar"]')) closeMobileSidebar();
        selectModel(models.indexOf(submit.dataset.model) + 1);
      }
      return;
    }
    // Keyboard activation (detail 0) has no preceding pointerdown.
    const draggedFromPanel = pointerStartedInside && event.detail > 0;
    if (!draggedFromPanel && !event.target.closest(".st-key-cost-panel") && editorOpen()) {
      selectModel(0, false);
    }
    if (submit?.closest(".st-key-copy_scenario_link")) {
      event.preventDefault();
      event.stopImmediatePropagation();
      copyLink();
      return;
    }
    const wrapper = submit?.closest('[class*="st-key-download_"]');
    const download = wrapper?.className.match(/\bst-key-download_(\w+)_(png|svg)\b/);
    if (download && config.exports?.[download[1]]) {
      event.preventDefault();
      event.stopImmediatePropagation();
      downloadImage(config.exports[download[1]], download[2]);
      return;
    }
    if (pending && submit && [...calculateKeys, "theme_toggle"].some(key => root(key)?.contains(submit))) {
      event.preventDefault();
      event.stopImmediatePropagation();
      queue.then(() => submit.click());
      return;
    }
    const action = actionFor(event.target);
    if (!action) return;
    const [, operation] = action;
    const values = operation.values || {[operation.scale]: read(operation.scale) * operation.factor};
    if (Object.entries(values).some(([key, value]) => !input(key) || (typeof value === "number" && !Number.isFinite(value)))) return;
    event.preventDefault();
    event.stopImmediatePropagation();
    if (!pending) actionValues = {};
    pending += 1;
    queue = queue.then(async () => {
      try {
        const updates = operation.values || {
          [operation.scale]: (actionValues[operation.scale] ?? read(operation.scale)) * operation.factor,
        };
        Object.assign(actionValues, updates);
        await Promise.all(Object.entries(updates).map(([key, value]) => setValue(key, value)));
      } finally {
        pending -= 1;
        schedule();
      }
    });
  };
  const changed = event => {
    if (disposed) return;
    if (event.target.closest(".st-key-cost_model_radio")) {
      if (event.type === "change") {
        if (event.target.value !== "0") {
          root("cost-panel").scrollTop = 0;
        } else if (doc.activeElement === event.target) {
          focusOpener();
        }
        schedule();
      }
      return;
    }
    if (event.target.closest(fieldSelector)) {
      root("scenario-error")?.setAttribute("hidden", "");
      schedule();
    }
  };
  const closeMobileSidebar = () => {
    if (!win.matchMedia("(max-width: 760px)").matches) return;
    doc.querySelector('[data-testid="stSidebar"][aria-expanded="true"] [data-testid="stSidebarCollapseButton"] button')?.click();
  };
  const keydown = event => {
    if (event.key !== "Escape" || doc.querySelector("dialog.legal-notice[open]")) return;
    if (editorOpen()) {
      event.preventDefault();
      event.stopPropagation();
      selectModel(0);
      return;
    }
    closeMobileSidebar();
  };
  // Delegation survives Streamlit reconciling widgets after Calculate or a
  // theme change. Only one observer/listener set is retained per document.
  doc.addEventListener("pointerdown", pointerdown, true);
  doc.addEventListener("click", click, true);
  doc.addEventListener("input", changed, true);
  doc.addEventListener("change", changed, true);
  doc.addEventListener("keydown", keydown, true);
  const observer = new win.MutationObserver(records => {
    if (frame) return;
    // Plotly changes hundreds of SVG elements on hover, zoom and resize.
    // Only form reconciliation and controls outside the charts need a refresh.
    if (records.some(({target, type, oldValue, attributeName}) => {
      if (!(target instanceof win.HTMLElement)) return false;
      if (type === "childList") return !target.closest('[data-testid="stPlotlyChart"], .js-plotly-plot');
      // React Aria switches can settle after their input event. Their label
      // changes data-selected when the controlled value is finally applied.
      return target.matches("input, label") && oldValue !== target.getAttribute(attributeName);
    })) schedule();
  });
  observer.observe(doc.body, {
    childList: true, subtree: true, attributes: true,
    attributeFilter: ["value", "checked", "data-selected"], attributeOldValue: true,
  });
  win.__dnaFormControls = {
    dispose() {
      disposed = true;
      observer.disconnect();
      win.cancelAnimationFrame(frame);
      win.clearTimeout(statusTimer);
      const status = doc.querySelector(".copy-status");
      if (status) status.textContent = "";
      doc.removeEventListener("pointerdown", pointerdown, true);
      doc.removeEventListener("click", click, true);
      doc.removeEventListener("input", changed, true);
      doc.removeEventListener("change", changed, true);
      doc.removeEventListener("keydown", keydown, true);
    },
  };
  if (config.closeEditors) {
    if (editorOpen()) selectModel(0);
    closeMobileSidebar();
  }
  schedule();
})();
