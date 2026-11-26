"""Observation states.

VIROMOSAIC never collapses "not measured" into "zero". Every cell of every
modality carries a state code alongside its value. Cells with state
``OBSERVED`` hold a real measurement, which may legitimately be zero (an
*observed zero*). Every other state means the stored value is meaningless.
"""
from __future__ import annotations

from enum import IntEnum


class ObsState(IntEnum):
    OBSERVED = 0          #: a value was recorded (positive or observed zero)
    MISSING = 1           #: NA, measurement unavailable
    BELOW_DETECTION = 2   #: measured, but below the detection threshold
    NOT_ASSAYED = 3       #: sample was never evaluated for this modality
    FILTERED = 4          #: excluded by a defined analytical criterion

    @property
    def label(self) -> str:
        return _LABELS[self]


_LABELS = {
    ObsState.OBSERVED: "Observed",
    ObsState.MISSING: "Missing (NA)",
    ObsState.BELOW_DETECTION: "Below detection",
    ObsState.NOT_ASSAYED: "Not assayed",
    ObsState.FILTERED: "Filtered",
}

#: Tokens recognised in input tables (case-insensitive, whitespace-stripped).
DEFAULT_STATE_TOKENS = {
    "": ObsState.MISSING,
    "na": ObsState.MISSING,
    "n/a": ObsState.MISSING,
    "nan": ObsState.MISSING,
    "null": ObsState.MISSING,
    "none": ObsState.MISSING,
    "<lod": ObsState.BELOW_DETECTION,
    "<dl": ObsState.BELOW_DETECTION,
    "bdl": ObsState.BELOW_DETECTION,
    "below_detection": ObsState.BELOW_DETECTION,
    "not_assayed": ObsState.NOT_ASSAYED,
    "notassayed": ObsState.NOT_ASSAYED,
    "filtered": ObsState.FILTERED,
}


def state_legend() -> list[dict]:
    """State codes and labels, as serialised into figure payloads."""
    return [{"code": int(s), "name": s.name, "label": s.label} for s in ObsState]
