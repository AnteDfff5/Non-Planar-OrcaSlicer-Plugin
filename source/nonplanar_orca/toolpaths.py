"""Toolpaths the plugin prints itself (curved shells, curved bottoms, re-sliced support, columns)."""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np


@dataclass
class ShellPath:
    points: np.ndarray  # (N, 3) mm, object frame (z without the raft and z offset)
    flow: np.ndarray  # (N-1,) flow multiplier per segment (1 = nominal)
    role: str = "fill"  # "perimeter" | "fill"
    closed: bool = False
    speed: float | None = None  # mm/s of this path alone (None: its shell's)


@dataclass
class Shell:
    """One layer of inserted toolpaths, printed after the object's last label
    block of the layer it is filed under."""

    component: int  # connected region it belongs to (-1: none)
    index: int  # curved tops: 1 = the visible top shell, 0 = ironing; printed highest index first
    insert_after_layer: int  # the planar layer it goes after
    width: float
    thickness: float
    mm3_per_mm: float
    paths: list[ShellPath] = field(default_factory=list)
    role: str = "Top surface"  # Orca's feature name, written as ;TYPE:
    speed: float | None = None  # mm/s; None: the role's default
    kind: str = ""  # what it is, written as a comment
    tool: int | None = None  # the filament Orca printed it with (None: whatever is loaded at the end of the layer)
    in_order: bool = False  # printed only after what comes before it (a curved bottom on its interface)
    inside: bool = False  # inside the part, nothing to mark: line to line straight across, as Orca does in a layer
    fan: int = -1  # the part fan (%) while it prints (-1: as Orca has it)
    travel_speed: float = 0.0  # mm/s of the travels between its paths (0: Orca's travel speed)
    flow: float = 1.0  # Orca's own flow ratios for such a line (set at the export: gcode.settings.flow_ratios)

    @property
    def max_z(self) -> float:
        return max((float(p.points[:, 2].max()) for p in self.paths if len(p.points)), default=0.0)

    @property
    def is_support(self) -> bool:
        return self.role.startswith("Support")

    @property
    def is_overhang(self) -> bool:
        """Arcs or waves of the Overhangs mode (flat, in their own layer), or its curved layers' lines (in the
        band of the layer after): no layer tag of their own."""
        return self.kind.startswith(("arc overhang", "wave overhang", "curved overhang"))

    @property
    def is_curved_overhang(self) -> bool:
        return self.kind.startswith("curved overhang")
