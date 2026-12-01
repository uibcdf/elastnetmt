"""Shared Studio panel controls and artifact delivery."""

from base64 import b64decode, b64encode
from pathlib import Path
from tempfile import TemporaryDirectory

from molsysviewer import AddonPanelWidget

from elastnetmt._private.arguments import invalid

from ..runtime import ensure_runtime
from ..studio import dispatch

_FILE_LIMIT = 32 * 1024 * 1024

_RENDER = """
export function render({ model, el }) {
  el.innerHTML = __TEMPLATE__;
  const panel = el.firstElementChild;
  const form = panel.querySelector("form");
  const status = panel.querySelector("[role=status]");
  const summary = panel.querySelector("[data-summary]");
  const tableArea = panel.querySelector("[data-table]");
  const table = tableArea?.querySelector("table");
  const viewport = panel.querySelector("[data-open-result]");
  const inspector = panel.querySelector("[data-inspector]");
  const parking = inspector?.parentElement;
  const controller = new AbortController();
  const options = { signal: controller.signal };
  let state = {};
  let presentation, file, tableAction;
  const field = name => form.elements.namedItem(name);

  function send(id, payload = {}) {
    model.send({ type: "action", id, payload });
  }

  function conditionsMatch(expression) {
    return expression.split(";").every(condition => {
      const [key, allowed] = condition.split("=");
      const input = field(key);
      const value = (input?.type === "checkbox" ? input.checked : input?.value) ?? state[key];
      return allowed.split(" ").includes(String(value));
    });
  }

  function updateControls() {
    for (const item of panel.querySelectorAll("[data-when]")) {
      item.hidden = !conditionsMatch(item.dataset.when);
    }
    const busy = ["computing", "exporting", "rendering"].includes(state.status);
    for (const input of form.querySelectorAll("input,textarea,select")) {
      input.disabled = Boolean(input.closest("[hidden]"));
    }
    for (const button of panel.querySelectorAll("button")) {
      button.disabled = (!button.hasAttribute("data-local") && busy)
        || Boolean(button.closest("[hidden]"))
        || (button.dataset.enable !== undefined && !conditionsMatch(button.dataset.enable));
    }
    for (const label of panel.querySelectorAll("button[data-label-when]")) {
      const [expression, active, inactive] = label.dataset.labelWhen.split("|");
      label.textContent = conditionsMatch(expression) ? active : inactive;
    }
  }

  function fields() {
    const data = Object.fromEntries(new FormData(form));
    for (const input of form.querySelectorAll("input[type=checkbox]:enabled")) {
      data[input.name] = input.checked;
    }
    for (const select of form.querySelectorAll("select[data-submit-as]")) {
      if (!select.disabled && select.value !== "custom") data[select.dataset.submitAs] = select.value;
    }
    return data;
  }

  function setFields(values) {
    for (const [name, value] of Object.entries(values ?? {})) {
      const input = field(name);
      if (!input || input === input.ownerDocument.activeElement) continue;
      if (input.type === "checkbox") input.checked = value;
      else input.value = value ?? "";
    }
  }

  function setOptions(lists) {
    for (const [name, entries] of Object.entries(lists ?? {})) {
      const select = field(name);
      if (!select) continue;
      const previous = select.value;
      for (const option of Array.from(select.options)) {
        if (option.dataset.dynamic !== undefined) option.remove();
      }
      for (const entry of entries) {
        const option = document.createElement("option");
        option.value = entry.value;
        option.textContent = entry.label;
        option.dataset.dynamic = "";
        select.append(option);
      }
      if (Array.from(select.options).some(option => option.value === previous)) select.value = previous;
    }
  }

  form.addEventListener("change", event => {
    updateControls();
    if (event.target.matches("[data-change-action]")) send(event.target.dataset.changeAction, fields());
  }, options);
  form.addEventListener("submit", event => {
    event.preventDefault();
    const button = event.submitter;
    const action = button?.value || form.dataset.action;
    send(action === "design" ? field("design").selectedOptions[0].dataset.action || "sample" : action, fields());
  }, options);
  panel.addEventListener("click", async event => {
    const choice = event.target.closest("[data-choose]");
    if (choice && tableAction) send(tableAction, { ...fields(), key: choice.dataset.choose });
    const rowAction = event.target.closest("[data-row-action]");
    if (rowAction) send(rowAction.dataset.rowAction, {key: rowAction.dataset.rowKey});
    const open = event.target.closest("[data-destination]");
    if (open && presentation) {
      const id = presentation;
      try {
        const notice = await model.present_view(id, open.dataset.destination);
        if (id !== presentation) return;
        status.textContent = notice || "Result opened.";
        status.dataset.tone = "done";
        if (viewport.dataset.openAction) send(viewport.dataset.openAction, {id});
      } catch (error) {
        if (id !== presentation) return;
        status.textContent = String(error);
        status.dataset.tone = "error";
      }
    }
  }, options);
  const fileInput = panel.querySelector("input[type=file]");
  fileInput?.addEventListener("change", () => { file = fileInput.files[0]; }, options);
  const openFile = panel.querySelector("[data-load-file]");
  openFile?.addEventListener("click", () => {
    if (!file || file.size > 33554432) {
      status.textContent = file ? "Use Python to open files larger than 32 MiB." : "Choose an ElastNetMT result.";
      status.dataset.tone = "error";
      return;
    }
    const reader = new FileReader();
    reader.onerror = () => {
      status.textContent = "The file could not be read.";
      status.dataset.tone = "error";
    };
    reader.onload = () => {
      if (!controller.signal.aborted) send("load", {name: file.name, data: reader.result.split(",")[1]});
    };
    reader.readAsDataURL(file);
  }, options);

  function definitions(target, entries) {
    if (!target || entries === undefined) return;
    target.replaceChildren();
    for (const [label, value] of Object.entries(entries)) {
      if (value == null) continue;
      const term = document.createElement("dt");
      const description = document.createElement("dd");
      term.textContent = label;
      description.textContent = String(value);
      target.append(term, description);
    }
  }

  function scientificDetails(update) {
    definitions(panel.querySelector("[data-parameters]"), update.parameters);
    const references = panel.querySelector("[data-references]");
    if (references && update.references !== undefined) {
      references.replaceChildren();
      for (const citation of update.references) {
        const row = document.createElement("li");
        if (citation.doi) {
          const link = document.createElement("a");
          link.href = "https://doi.org/" + encodeURI(citation.doi);
          link.target = "_blank";
          link.rel = "noopener";
          link.textContent = citation.title;
          row.append(link);
        } else row.textContent = citation.title;
        if (citation.version) row.append(" · " + citation.version);
        references.append(row);
      }
    }
  }

  function renderRows() {
    if (!table || !Array.isArray(state.rows)) return;
    const focused = table.ownerDocument.activeElement;
    const focusKey = table.contains(focused) ? focused.dataset.choose : undefined;
    const focusAction = table.contains(focused) ? focused.dataset.rowKey : undefined;
    const expandedKey = Object.hasOwn(state, "expanded_key") ? state.expanded_key : state.selected_key;
    if (inspector) parking.append(inspector);
    table.replaceChildren();
    tableArea.hidden = !state.rows.length;
    tableAction = state.table_action;
    if (!state.rows.length) return;
    const header = table.createTHead().insertRow();
    for (const label of state.columns) {
      const th = document.createElement("th");
      th.scope = "col";
      th.textContent = label;
      header.append(th);
    }
    const body = table.createTBody();
    for (const item of state.rows) {
      const row = body.insertRow();
      const selected = item.key !== undefined && state.selected_key != null
        && String(item.key) === String(state.selected_key);
      const expanded = item.key !== undefined && expandedKey != null && String(item.key) === String(expandedKey);
      row.classList.toggle("enm-selected", inspector ? expanded : selected);
      item.cells.forEach((value, index) => {
        const cell = row.insertCell();
        if (index === 0 && item.key !== undefined && tableAction) {
          const button = document.createElement("button");
          button.type = "button";
          button.className = "enm-row-action";
          button.dataset.choose = item.key;
          button.textContent = String(value);
          if (item.visible !== undefined) {
            const indicator = document.createElement("span");
            indicator.dataset.shown = String(item.visible);
            indicator.setAttribute("aria-hidden", "true");
            button.prepend(indicator);
            button.setAttribute("aria-label", `Mode ${value}, ${item.visible ? "shown" : "hidden"}`);
          }
          if (inspector) button.setAttribute("aria-expanded", String(expanded));
          else if (selected) button.setAttribute("aria-current", "true");
          if (item.action) {
            const actions = document.createElement("div");
            actions.className = "enm-row-controls";
            const command = document.createElement("button");
            command.type = "button";
            command.dataset.rowAction = item.action.id;
            command.dataset.rowKey = item.key;
            command.textContent = item.action.label;
            command.setAttribute("aria-label", item.action.name);
            command.setAttribute("aria-pressed", String(item.action.active));
            actions.append(button, command);
            cell.append(actions);
          } else cell.append(button);
        } else cell.textContent = value == null ? "—" : String(value);
      });
      if (expanded && inspector) {
        const detail = body.insertRow();
        detail.className = "enm-detail-row";
        const cell = detail.insertCell();
        cell.colSpan = item.cells.length;
        cell.append(inspector);
      }
    }
    if (focusAction !== undefined) {
      Array.from(body.querySelectorAll("[data-row-action]"))
        .find(button => button.dataset.rowKey === focusAction)?.focus({preventScroll: true});
    } else if (focusKey !== undefined) {
      const key = String(state.focus_key ?? focusKey);
      Array.from(body.querySelectorAll("[data-choose]"))
        .find(button => button.dataset.choose === key)?.focus({preventScroll: true});
    } else if (inspector?.contains(focused) && table.contains(inspector)) focused.focus({preventScroll: true});
  }

  function renderPresentation(update) {
    if (!viewport || !Object.hasOwn(update, "presentation")) return;
    presentation = update.presentation;
    viewport.replaceChildren();
    if (!presentation) return;
    for (const destination of update.destinations) {
      const button = document.createElement("button");
      button.type = "button";
      button.dataset.destination = destination;
      button.classList.toggle("enm-primary", destination !== "notebook");
      button.textContent = destination === "notebook" ? "Open below notebook" : "Open in window";
      viewport.append(button);
    }
  }

  function revealModeDetails(force = false) {
    const detail = tableArea.querySelector(".enm-detail-row");
    if (!detail) return;
    const row = detail.getBoundingClientRect();
    const area = tableArea.getBoundingClientRect();
    if (force || (row.top < area.bottom && row.bottom > area.top)) {
      tableArea.scrollTop += Math.max(0, row.bottom - area.bottom);
    }
  }

  const modesPanel = panel.classList.contains("enm-modes");
  const resize = modesPanel && typeof ResizeObserver !== "undefined"
    ? new ResizeObserver(() => revealModeDetails()) : null;
  resize?.observe(tableArea);
  resize?.observe(inspector);

  function message(msg) {
    if (msg?.type === "state") {
      const update = msg.state;
      const revealDetails = update.expanded_key != null && update.expanded_key !== state.expanded_key;
      state = { ...state, ...update };
      status.textContent = update.error || update.message || "";
      status.dataset.tone = update.status || "idle";
      setOptions(update.options);
      setFields(update.fields);
      for (const button of form.querySelectorAll("button[data-toggle]")) {
        const active = update.toggles?.[button.dataset.toggle];
        if (active !== undefined) {
          button.setAttribute("aria-pressed", String(active));
          button.textContent = active ? button.dataset.onLabel : button.dataset.offLabel;
        }
      }
      definitions(summary, update.summary);
      scientificDetails(update);
      if (update.rows !== undefined || update.selected_key !== undefined) renderRows();
      for (const label of panel.querySelectorAll("[data-state-text]")) {
        label.textContent = state[label.dataset.stateText] ?? "";
      }
      renderPresentation(update);
      updateControls();
      if (modesPanel && revealDetails) revealModeDetails(true);
    } else if (msg?.type === "presentation_closed" && viewport?.dataset.closeAction) {
      send(viewport.dataset.closeAction, {id: msg.id});
    } else if (msg?.type === "download") {
      const raw = Uint8Array.from(atob(msg.data), c => c.charCodeAt(0));
      const url = URL.createObjectURL(new Blob([raw], { type: msg.mime }));
      const link = document.createElement("a");
      link.href = url;
      link.download = msg.name;
      link.click();
      setTimeout(() => URL.revokeObjectURL(url), 30000);
    }
  }
  model.on("msg:custom", message);
  updateControls();
  send("refresh");
  return () => {
    controller.abort();
    resize?.disconnect();
    model.off("msg:custom", message);
  };
}
"""

_CSS = """
.enm-studio {
  --enm-text: #f4f4f5;
  --enm-muted: rgba(244,244,245,.74);
  --enm-border: rgba(255,255,255,.12);
  --enm-accent: #a5b4fc;
  color: var(--enm-text);
  color-scheme: dark;
  display: grid;
  gap: 10px;
  min-width: 0;
  padding: 2px 4px 8px 0;
  font: inherit;
  font-size: 12px;
  line-height: 1.4;
}
.enm-studio *, .enm-studio *::before { box-sizing: border-box; }
.enm-studio :is(form,.enm-card,.enm-section,.enm-inspector) {
  display: grid; gap: 8px; min-width: 0; margin: 0;
}
.enm-studio .enm-card {
  padding: 10px; border: 1px solid var(--enm-border); border-radius: 8px;
  background: rgba(255,255,255,.03);
}
.enm-studio .enm-section { border-top: 1px solid var(--enm-border); padding-top: 8px; }
.enm-studio :is(h3,h4,p,dl,dd,ul) { margin: 0; }
.enm-studio h3 { font-size: 13px; font-weight: 700; }
.enm-studio h4 { font-size: 12px; font-weight: 600; }
.enm-studio label { display: grid; gap: 4px; min-width: 0; }
.enm-studio .enm-check { display: inline-flex; align-items: center; gap: 6px; }
.enm-studio .enm-fields {
  display: grid; grid-template-columns: repeat(auto-fit, minmax(min(100%, 126px), 1fr));
  gap: 6px 8px; align-items: end;
}
.enm-studio :is(.enm-actions,.enm-toolbar,[data-open-result]) {
  display: flex; align-items: center; flex-wrap: wrap; gap: 6px; min-width: 0;
}
.enm-studio .enm-toolbar > :first-child { margin-right: auto; }
.enm-studio .enm-toolbar > details[open] { flex-basis: 100%; }
.enm-studio :is(small,.enm-note,[role=status],dt) {
  color: var(--enm-muted); font-size: 11px; overflow-wrap: anywhere;
}
.enm-studio [role=status][data-tone=error] { color: #fca5a5; }
.enm-studio [role=status][data-tone=computing],
.enm-studio [role=status][data-tone=exporting] { color: var(--enm-accent); }
.enm-studio [data-state-text]:empty, .enm-studio [role=status]:empty,
.enm-studio dl:empty, .enm-studio ul:empty, .enm-studio [data-open-result]:empty { display: none; }
.enm-studio :is(input,select,textarea,button) { font: inherit; color: inherit; min-width: 0; }
.enm-studio :is(input:not([type=checkbox]):not([type=hidden]),select,textarea) {
  width: 100%; border: 1px solid var(--enm-border); border-radius: 6px;
  background: rgba(0,0,0,.28); padding: 4px 6px; min-height: 26px;
}
.enm-studio textarea { resize: vertical; }
.enm-studio input[type=checkbox] { accent-color: var(--enm-accent); margin: 0; }
.enm-studio button {
  border: 1px solid var(--enm-border); border-radius: 6px; padding: 4px 8px;
  background: rgba(255,255,255,.06); font-size: 11px; font-weight: 600;
  cursor: pointer; min-height: 26px; max-width: 100%;
}
.enm-studio button:is([data-primary],.enm-primary,[aria-pressed=true]) {
  border-color: rgba(165,180,252,.42); background: rgba(129,140,248,.18);
}
.enm-studio button:not(:disabled):hover { background: rgba(255,255,255,.13); }
.enm-studio button:disabled { opacity: .48; cursor: not-allowed; }
.enm-studio :focus-visible { outline: 2px solid var(--enm-accent); outline-offset: 1px; }
.enm-studio details { min-width: 0; }
.enm-studio details > summary { cursor: pointer; color: var(--enm-muted); font-size: 11px; }
.enm-studio details[open] > summary { margin-bottom: 6px; }
.enm-studio details > :not(summary) + :not(summary) { margin-top: 6px; }
.enm-studio dl {
  display: grid; grid-template-columns: minmax(0, max-content) minmax(0, 1fr);
  gap: 3px 9px; overflow-wrap: anywhere; font-variant-numeric: tabular-nums;
}
.enm-studio [data-table] { min-width: 0; max-height: 15rem; overflow: auto; padding: 2px; }
.enm-studio table { border-spacing: 0; width: 100%; font-size: 11px; font-variant-numeric: tabular-nums; }
.enm-studio :is(th,td) {
  padding: 4px 6px; border-bottom: 1px solid rgba(255,255,255,.07);
  text-align: right; overflow-wrap: anywhere;
}
.enm-studio th { color: var(--enm-muted); font-weight: 600; }
.enm-studio :is(th,td):first-child, .enm-studio .enm-detail-row > td { text-align: left; }
.enm-studio button.enm-row-action { width: 100%; border-color: transparent; background: transparent; text-align: left; }
.enm-studio .enm-row-action[aria-expanded]::after {
  content: ""; display: inline-block; margin-left: 8px;
  border: solid var(--enm-muted); border-width: 0 1px 1px 0;
  width: 5px; height: 5px; vertical-align: 2px; transform: rotate(45deg);
}
.enm-studio .enm-row-action[aria-expanded=true]::after { transform: rotate(225deg); }
.enm-studio tr.enm-selected { background: rgba(165,180,252,.10); }
.enm-studio tr.enm-selected > td:first-child { box-shadow: inset 2px 0 var(--enm-accent); }
.enm-studio .enm-detail-row > td { padding: 8px; }
.enm-studio a { color: var(--enm-accent); }
.enm-studio [hidden] { display: none !important; }
"""


def panel_script(form, *, panel_class=""):
    import json

    elements = {
        "{{status}}": '<p role="status" aria-live="polite"></p>',
        "{{summary}}": "<dl data-summary></dl>",
        "{{table}}": '<div data-table tabindex="0" hidden><table></table></div>',
    }
    for marker, element in elements.items():
        form = form.replace(marker, element)
    classes = f"enm-studio {panel_class}".strip()
    return _RENDER.replace(
        "__TEMPLATE__", json.dumps(f'<section class="{classes}">{form}</section>')
    )


class StudioPanel(AddonPanelWidget):
    _css = _CSS
    _mounted = False
    _detached = False

    def on_mount(self, view):
        self._mounted = True
        self._detached = False

    def on_unmount(self, view):
        self._mounted = False
        self._detached = True

    def report(self, **state):
        if not self._detached:
            self.push_state({"status": "done", **state})

    def handle_action(self, view, action_id, payload):
        try:
            self.act(view, action_id, payload)
        except Exception as error:
            self.report(status="error", error=str(error))

    def work(self, view, operation, receive):
        if ensure_runtime(view)._job is not None:
            invalid("calculation", "waiting for the current ElastNetMT calculation")
        self.report(status="computing", message="Calculating…")
        mounted = self._mounted

        def failed(error):
            if not mounted or self._mounted:
                self.report(status="error", error=str(error))

        dispatch(view, operation, receive, failed)

    def download(self, name, content, mime="application/octet-stream"):
        if not content or len(content) > _FILE_LIMIT:
            invalid("file", "a nonempty download of at most 32 MiB")
        self.send(
            {
                "type": "download",
                "name": name,
                "mime": mime,
                "data": b64encode(content).decode("ascii"),
            }
        )

    def download_result(self, result, name):
        with TemporaryDirectory(prefix="elastnetmt-") as scratch:
            path = Path(scratch, name)
            result.save(path)
            if path.stat().st_size > _FILE_LIMIT:
                invalid("file", "a download of at most 32 MiB")
            self.download(name, path.read_bytes())


def uploaded_bytes(payload):
    encoded = payload.get("data", "")
    if not isinstance(encoded, str) or len(encoded) > ((_FILE_LIMIT + 2) // 3) * 4:
        invalid("file", "a file of at most 32 MiB")
    content = b64decode(encoded, validate=True)
    if not content or len(content) > _FILE_LIMIT:
        invalid("file", "a nonempty file of at most 32 MiB")
    return content
