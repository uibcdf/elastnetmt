"""Play and retire a mode preview on its source canvas."""

from dataclasses import dataclass
from uuid import uuid4

import molsysmt as msm
import numpy as np
from molsysviewer.viewer.movie import MovieManager

from elastnetmt._private.arguments import invalid

from ..runtime import ensure_runtime


def _apply(view, target, structure_map, *, keep_model):
    runtime = ensure_runtime(view)
    if keep_model:
        runtime._swing_transition = target
    try:
        view.apply_system_edit(
            target, structure_index_map=structure_map, interactions_policy="preserve"
        )
    except Exception:
        if runtime._swing_transition is target:
            runtime._swing_transition = None
        raise


@dataclass
class CanvasSwing:
    original: object
    preview: object
    structure_ids: frozenset
    original_index: int
    was_playing: bool
    revision: int
    movie: MovieManager

    @classmethod
    def start(cls, view, samples, structure_index, fps):
        source = view.molsys
        atom_count, start = msm.get(source, n_atoms=True, n_structures=True)
        if not np.array_equal(samples.atom_indices, np.arange(atom_count)):
            invalid("swing", "a sampled atom axis matching the whole canvas")
        count = msm.get(samples.molecular_system, n_structures=True)
        prefix = source
        if msm.get(source, structure_id=True) is None:
            prefix = msm.copy(source)
            msm.set(prefix, structure_id=np.arange(start))
        token = uuid4().hex
        generated = [f"elastnetmt-swing-{token}-{i}" for i in range(count)]
        motion = msm.extract(prefix, structure_indices=[structure_index] * count)
        msm.set(
            motion,
            structure_id=generated,
            coordinates=msm.get(samples.molecular_system, coordinates=True),
        )
        preview = msm.append_structures(
            prefix,
            motion,
            in_place=False,
            attribute_policy="strict",
        )
        preview_ids = msm.get(preview, structure_id=True)
        if preview_ids is None or not np.array_equal(preview_ids[start:], generated):
            invalid("swing", "temporary structures with stable IDs for removal")
        movie = MovieManager(view)
        preview_state = cls(
            source,
            preview,
            frozenset(generated),
            view.player.index,
            view.player.is_playing,
            ensure_runtime(view).revision,
            movie,
        )
        view.pause()
        try:
            _apply(view, preview, [*range(start), *([None] * count)], keep_model=True)
            view.set_structure(start)
            movie.add_structure_sweep(
                from_index=start,
                to_index=start + count - 1,
                duration_ms=1000 * (count - 1) / fps,
            )
            movie.add_keyframe(1000 * count / fps, structure_index=start)
            movie.play(loop=True)
        except Exception:
            if view.molsys is source:
                if preview_state.was_playing:
                    view.play()
            else:
                preview_state.stop(view)
            raise
        return preview_state

    def stop(self, view):
        if view.closed:
            return
        self.movie.stop()
        current = view.molsys
        if current is None:
            return
        ids = msm.get(current, structure_id=True)
        if ids is None:
            return
        remove = [i for i, value in enumerate(ids) if value in self.structure_ids]
        if not remove:
            return
        keep = [i for i, value in enumerate(ids) if value not in self.structure_ids]
        unchanged = (
            current is self.preview and ensure_runtime(view).revision == self.revision
        )
        target = (
            self.original
            if unchanged
            else msm.remove(current, structure_indices=remove, in_place=False)
        )
        _apply(view, target, keep, keep_model=unchanged)
        if keep:
            view.set_structure(min(self.original_index, len(keep) - 1))
            if self.was_playing:
                view.play()
