"""Opt-in, single-insert Continuous Solid Spiral. AGPL-3.0-or-later.

The geometric planner is independent of Orca. The first export dialect is
deliberately limited to the Bambu X1 Carbon and ordinary relative extrusion.
"""


def selected(settings: dict) -> bool:
    return (
        settings.get("mode") == "curved_tops"
        and settings.get("curved_tops", {}).get("top_pattern") == "solid_spiral"
    )
