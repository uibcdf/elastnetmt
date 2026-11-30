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
  const summary = panel.querySelector("dl");
  const table = panel.querySelector("table");
  const viewport = panel.querySelector("[data-open-result]");
  let presentation, file, tableAction;
  const controller = new AbortController();
  const options = { signal: controller.signal };
  const kind = form.elements.namedItem("kind");

  function showModelOptions() {
    for (const item of form.querySelectorAll("[data-model]")) {
      const visible = item.dataset.model.split(" ").includes(kind?.value);
      item.hidden = !visible;
      for (const field of item.querySelectorAll("input,textarea,select")) field.disabled = !visible;
    }
  }
  kind?.addEventListener("change", showModelOptions, options);
  showModelOptions();

  function send(id, payload = {}) {
    model.send({ type: "action", id, payload });
  }
  function fields() {
    const data = Object.fromEntries(new FormData(form));
    for (const field of form.querySelectorAll("input[type=checkbox]")) data[field.name] = field.checked;
    return data;
  }
  function request(action, skipValidation) {
    if (!skipValidation && !form.reportValidity()) return;
    send(action, fields());
  }
  form.addEventListener("submit", (event) => {
    event.preventDefault();
    request(event.submitter?.value || form.dataset.action, event.submitter?.formNoValidate);
  }, options);
  panel.addEventListener("click", async (event) => {
    const choice = event.target.closest("[data-choose]");
    if (choice) send(tableAction, { key: choice.dataset.choose, ...fields() });
    const open = event.target.closest("[data-destination]");
    if (open && presentation) {
      try {
        const notice = await model.present_view(presentation, open.dataset.destination);
        status.textContent = notice || "Result opened";
      } catch (error) {
        status.textContent = String(error);
      }
    }
  }, options);
  const fileInput = panel.querySelector("input[type=file]");
  if (fileInput) fileInput.addEventListener("change", () => { file = fileInput.files[0]; }, options);
  const openFile = panel.querySelector("[data-load-file]");
  if (openFile) openFile.addEventListener("click", async () => {
    if (!file) { status.textContent = "Choose an ElastNetMT result first."; return; }
    if (file.size > 33554432) { status.textContent = "Use Python to open files larger than 32 MiB."; return; }
    const reader = new FileReader();
    reader.onerror = () => { status.textContent = "The file could not be read."; };
    reader.onload = () => {
      if (!controller.signal.aborted) send("load", {name: file.name, data: reader.result.split(",")[1]});
    };
    reader.readAsDataURL(file);
  }, options);
  function message(msg) {
    if (msg?.type === "state") {
      const state = msg.state;
      status.textContent = state.error || state.message || "";
      for (const [name, value] of Object.entries(state.fields ?? {})) {
        const field = form.elements.namedItem(name);
        if (!field || field === document.activeElement) continue;
        if (field.type === "checkbox") field.checked = value;
        else field.value = value;
      }
      showModelOptions();
      for (const button of form.querySelectorAll("button[data-toggle]")) {
        const active = state.toggles?.[button.dataset.toggle];
        if (active !== undefined) button.setAttribute("aria-pressed", String(active));
      }
      if (state.summary) {
        summary.replaceChildren();
        for (const [label, value] of Object.entries(state.summary)) {
          const term = document.createElement("dt");
          const description = document.createElement("dd");
          term.textContent = label;
          description.textContent = value == null ? "—" : String(value);
          summary.append(term, description);
        }
      }
      if (state.rows) {
        table.replaceChildren();
        tableAction = state.table_action;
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
          item.cells.forEach((value, i) => {
            const cell = row.insertCell();
            if (i === 0 && item.key !== undefined && tableAction) {
              const trigger = document.createElement("button");
              trigger.type = "button";
              trigger.dataset.choose = item.key;
              trigger.textContent = String(value);
              cell.append(trigger);
            } else cell.textContent = value == null ? "—" : String(value);
          });
        }
        // Keep keyboard focus on the same scientific key after redraw.
        if (state.focus_key != null) {
          [...body.querySelectorAll("button")].find(b => b.dataset.choose === String(state.focus_key))?.focus();
        }
      }
      if (state.presentation && viewport) {
        presentation = state.presentation;
        viewport.replaceChildren();
        for (const destination of state.destinations) {
          const button = document.createElement("button");
          button.type = "button";
          button.dataset.destination = destination;
          button.textContent = destination === "notebook" ? "Open below" : "Open in window";
          viewport.append(button);
        }
      }
      const busy = ["computing", "exporting"].includes(state.status);
      panel.querySelectorAll("button").forEach(button => { button.disabled = busy; });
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
  send("refresh");
  return () => {
    controller.abort();
    model.off("msg:custom", message);
  };
}
"""

_CSS = """
.enm-studio { display:grid; gap: .75rem; padding: .75rem; font-size: 13px; }
.enm-studio form, .enm-studio details { display:grid; gap: .55rem; }
.enm-studio label { display:grid; gap: .2rem; }
.enm-studio input, .enm-studio select, .enm-studio textarea, .enm-studio button {
  box-sizing:border-box; max-width:100%; color:inherit; background:transparent;
  border:1px solid var(--molsysviewer-border, #71717a); border-radius:4px; padding:.35rem .5rem;
}
.enm-studio select option { color:CanvasText; background:Canvas; }
.enm-studio button { cursor:pointer; }
.enm-studio button:disabled { opacity:.55; cursor:wait; }
.enm-studio button[data-primary] { color:white; background:#244c9c; border-color:#779ded; }
.enm-studio button[aria-pressed="true"] { border-color:#779ded; background:#244c9c; color:white; }
.enm-studio summary { cursor:pointer; }
.enm-studio dl { display:grid; grid-template-columns:auto minmax(0,1fr); gap:.25rem .7rem; margin:0; }
.enm-studio dd { margin:0; overflow-wrap:anywhere; }
.enm-studio table { border-collapse:collapse; width:100%; }
.enm-studio th, .enm-studio td { padding:.25rem; text-align:left; border-bottom:1px solid #71717a; }
.enm-studio [data-table] { max-height:18rem; overflow:auto; }
.enm-studio [role=status] { margin:0; overflow-wrap:anywhere; }
.enm-studio p:empty, .enm-studio dl:empty, .enm-studio [data-open-result]:empty { display:none; }
.enm-studio [hidden] { display:none; }
"""


def panel_script(form, *, tail=""):
    import json

    html = (
        f'<section class="enm-studio">{form}'
        '<p role="status" aria-live="polite"></p><dl></dl>'
        "<div data-table><table></table></div>"
        f"{tail}</section>"
    )
    return _RENDER.replace("__TEMPLATE__", json.dumps(html))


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
