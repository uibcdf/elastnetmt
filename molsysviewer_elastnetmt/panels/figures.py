"""Export a real figure from the current scene or an ElastNetMT preset."""

from pathlib import Path
from tempfile import TemporaryDirectory

from molsysviewer import MolSysView

from elastnetmt._private.arguments import invalid

from ..runtime import ensure_runtime, record_event
from .studio import StudioPanel, panel_script

_PRESETS = {
    "scene": None,
    "structure_network": ("contacts",),
    "structure_mode": ("mode-vectors", "draw", "mode-colors"),
    "structure_anisotropy": ("anisotropy-ellipsoids", "ellipsoids"),
}


class ElastNetMTFiguresPanel(StudioPanel):
    _esm = panel_script("""
<form data-action="export">
  <section class="enm-card">
  <label>Layers in the HTML view
    <select name="preset">
      <option value="scene">Current scene</option>
      <option value="structure_network">Contact network</option>
      <option value="structure_mode">Mode displacements</option>
      <option value="structure_anisotropy">Anisotropy</option>
    </select>
  </label>
  <input type="hidden" name="format" value="html">
  <div class="enm-actions">
    <button type="submit" data-primary data-enable="has_scene=true">Download HTML</button>
    {{status}}
  </div>
  </section>
  <small>For a PNG of the live canvas, use Studio → Export → Download PNG Image.
  For scientific data and model recipes, use Results.</small>
</form>
""")
    _active_preset = "structure_network"
    _active_format = "png"

    def on_mount(self, view):
        super().on_mount(view)
        self.refresh(view)

    def refresh(self, view):
        self.report(
            status="idle",
            active_preset=self._active_preset,
            format=self._active_format,
            overlays=list(ensure_runtime(view).visible_overlays),
            has_scene=view.molsys is not None,
        )

    def act(self, view, action_id, payload):
        if action_id == "set_preset" and payload.get("preset") in _PRESETS:
            self._active_preset = payload["preset"]
        if action_id == "set_format" and payload.get("format") in ("png", "html"):
            self._active_format = payload["format"]
        if action_id in ("set_preset", "set_format", "refresh"):
            self.refresh(view)
        if action_id != "export":
            return
        preset = payload.get("preset", self._active_preset)
        fmt = payload.get("format", self._active_format)
        if preset not in _PRESETS or fmt not in ("html", "png"):
            invalid("figure", "a supported preset and an HTML or PNG format")
        self.report(status="exporting", message="Preparing figure…")
        content, n_overlays = self.export(view, preset, fmt)
        self.download(
            f"ElastNetMT.{fmt}", content, "text/html" if fmt == "html" else "image/png"
        )
        record_event(
            view,
            "panel_export_figure",
            preset=preset,
            format=fmt,
            n_overlays=n_overlays,
            n_bytes=len(content),
        )
        self.report(
            message=f"Figure ready for download ({fmt.upper()}, {len(content):,} bytes)."
        )

    @staticmethod
    def export(view, preset, fmt):
        runtime = ensure_runtime(view)
        kinds = _PRESETS[preset]
        published = {
            tag: (view.shapes.get(tag), view.regions.get(tag))
            for tag in dict.fromkeys(
                (*runtime.overlay_parameters, *runtime.visible_overlays)
            )
        }
        visible = [
            tag
            for tag, (shape, region) in published.items()
            if (
                (shape is not None and shape.info()["visible"])
                or (region is not None and region.visible)
            )
            and (
                kinds is None
                or runtime.overlay_parameters.get(tag, {}).get("kind") in kinds
            )
        ]
        if kinds is not None and not visible:
            invalid("preset", "an overlay already drawn in Modes or on the canvas")

        figure = view
        try:
            if kinds is not None:
                figure = MolSysView()
                figure.load(view.molsys)
                figure.import_state(view.export_state())
                structure_index = runtime.overlay_parameters[visible[-1]].get(
                    "structure_index", 0
                )
                figure.set_structure(structure_index)
                camera = view.get_camera_snapshot()
                if camera:
                    figure.set_camera_snapshot(camera)
                for tag in set(published) - set(visible):
                    shape = figure.shapes.get(tag)
                    if shape is not None:
                        shape.hide()
                    region = figure.regions.get(tag)
                    if region is not None:
                        region.disable()
            with TemporaryDirectory(prefix="elastnetmt-figure-") as scratch:
                path = Path(scratch, f"figure.{fmt}")
                if fmt == "html":
                    figure.export.html(str(path), title="ElastNetMT")
                else:
                    figure.export.figure(str(path))
                return path.read_bytes(), len(visible)
        finally:
            if figure is not view:
                figure.close()
