"""The print head of each printer in Orca: what the Print head tab shows until the user enters their own.

The numbers are :func:`.head.head_from_clearance`'s. Each angle is the lowest line from the nozzle tip that still
passes under everything on that side of the head (the lowest box, atan(height / reach)), rounded down to half a degree
and never over 15: a head taken from drawings can miss a cable or a screw. Nobody measured these on the user's own
printer, and the window says so. A printer that isn't listed gets an estimate from its Orca profile: how far the head
reaches, how long the nozzle is, how high the gantry, with sides as low as three quarters of the known heads' are.

A head that users measured themselves (:data:`MEASURED`) goes before all of these.

Where they come from (facts about the heads, worked out anew; December 2026):

* the maker's CAD: Prusa's collision models in PrusaSlicer 2.9.4, Creality's Ender-3 (github.com/Creality3DPrinting),
  Voron's, Rat Rig's and Sovol's published head files (the last three as gathered by PancakeSlicer);
* users' CAD of the head, or photos with the maker's clearances: the head list PancakeSlicer gathered, which names its
  sources one by one (github.com/ZimengXiong/PancakeSlicer, AGPL-3.0).
"""

from __future__ import annotations

import copy
import re
from dataclasses import dataclass

from . import lang
from .head import CLEARANCE_DEFAULTS

SIDES = ("angle_xpos", "angle_xneg", "angle_ypos", "angle_yneg")
KEYS = SIDES + ("nozzle_height", "envelope_radius", "gantry_height")

#: where a head's numbers come from, as the window says it
MADE_FROM = {
    "measured": "measured by users",
    "stock": "a stock head with its part fan",
    "maker": "from the maker's CAD of the head",
    "users": "from users' CAD of the head",
    "photos": "from photos of the head and the maker's clearances",
    "guess": "an estimate from Orca's printer profile (this head's shape isn't published)",
}
_A1 = tuple(CLEARANCE_DEFAULTS[k] for k in KEYS)

#: (right, left, back, front in deg, nozzle, envelope radius, gantry in mm), made from, Orca's printer models
KNOWN = (
    (_A1, "stock", ("Bambu Lab A1", "Bambu Lab A1 mini", "Bambu Lab A2L")),
    ((11.5, 11.5, 15.0, 15.0, 4.0, 60.0, 34.0), "photos", ("Bambu Lab P1S", "Bambu Lab P1P")),
    ((8.0, 8.0, 7.0, 8.0, 4.0, 65.0, 34.0), "photos", ("Bambu Lab X1 Carbon", "Bambu Lab X1", "Bambu Lab X1E")),
    ((12.0, 12.0, 15.0, 15.0, 4.2, 60.0, 32.5), "photos", ("Bambu Lab P2S",)),
    ((9.5, 9.5, 15.0, 15.0, 4.0, 65.0, 33.0), "photos", ("Bambu Lab H2S",)),
    ((4.5, 4.5, 15.0, 15.0, 4.0, 85.0, 47.0), "photos", ("Bambu Lab H2D", "Bambu Lab H2D Pro", "Bambu Lab H2C")),
    ((7.0, 7.0, 15.0, 15.0, 4.0, 60.0, 32.5), "photos", ("Bambu Lab X2D",)),
    ((9.0, 9.0, 11.5, 3.5, 2.9, 75.0, 26.0), "photos", ("Snapmaker U1",)),
    # Prusa (the lower of its own model and PancakeSlicer's, for each side)
    ((12.0, 12.0, 11.5, 12.0, 5.0, 90.0, 13.5), "maker", ("Prusa MK4", "Prusa MK4 MMU3", "Prusa MK4 MMU3 HF")),
    ((6.5, 6.5, 10.0, 7.5, 2.5, 90.0, 13.5), "maker", ("Prusa MK4S", "Prusa MK4S HF", "Prusa MK4S MMU3", "Prusa MK4S MMU3 HF")),
    ((2.0, 6.5, 6.5, 5.0, 1.0, 85.0, 20.0), "maker", ("Prusa MK3S", "Prusa MK3.5")),
    ((15.0, 1.0, 8.0, 7.0, 0.8, 85.0, 23.5), "maker", ("Prusa MINI", "Prusa MINI IS")),
    ((4.5, 6.0, 4.0, 7.5, 2.0, 100.0, 35.0), "maker", ("Prusa CORE One", "Prusa CORE One HF", "Prusa CORE One MMU3")),
    ((4.5, 4.5, 3.5, 6.5, 1.8, 100.0, 35.0), "maker", ("Prusa CORE One L", "Prusa CORE One L HF")),
    ((7.0, 9.0, 7.0, 4.0, 3.4, 90.0, 21.0), "maker", ("Prusa XL", "Prusa XL 5T")),
    # Creality (the Ender-3's head without a probe; the printers with one get the estimate)
    ((14.0, 12.0, 12.5, 10.0, 5.2, 75.0, 16.5), "maker", ("Creality Ender-3", "Creality Ender-3 Pro", "Creality Ender-3 V2",
                                                           "Creality Ender-5", "Creality Ender-5 Pro (2019)", "Creality CR-10")),
    ((8.0, 8.0, 11.0, 12.5, 3.5, 60.0, 30.0), "users", ("Creality Ender-3 V3", "Creality Ender-3 V3 Plus")),
    ((15.0, 15.0, 4.5, 9.0, 2.3, 60.0, 52.0), "users", ("Creality Ender-3 V3 KE",)),
    ((15.0, 15.0, 15.0, 11.0, 4.9, 60.0, 45.0), "users", ("Creality K1", "Creality K1_CFS-C", "Creality K1C", "Creality K1C_CFS-C",
                                                          "Creality K1 SE", "Creality K1 SE_CFS-C")),
    ((15.0, 8.0, 15.0, 9.5, 4.9, 60.0, 45.0), "users", ("Creality K1 Max", "Creality K1 Max_CFS-C")),
    ((9.5, 9.5, 4.0, 15.0, 4.0, 70.0, 25.0), "users", ("Creality K2", "Creality K2 Plus", "Creality K2 Pro")),
    ((7.0, 7.0, 8.0, 6.5, 4.8, 50.0, 35.0), "users", ("Anycubic Kobra 2", "Anycubic Kobra 2 Max", "Anycubic Kobra 2 Neo",
                                                      "Anycubic Kobra 2 Plus", "Anycubic Kobra 2 Pro")),
    ((5.5, 5.5, 15.0, 5.5, 3.5, 50.0, 35.0), "users", ("Anycubic Kobra 3", "Anycubic Kobra 3 Max", "Anycubic Kobra 3 V2",
                                                       "Anycubic Kobra 3 Max V2")),
    ((8.0, 10.5, 14.0, 6.5, 3.5, 70.0, 32.0), "users", ("Elegoo Centauri Carbon", "Elegoo Centauri")),
    ((2.0, 2.0, 2.5, 4.0, 1.2, 65.0, 7.5), "users", ("Elegoo Neptune 4", "Elegoo Neptune 4 Pro", "Elegoo Neptune 4 Plus",
                                                     "Elegoo Neptune 4 Max")),
    ((8.0, 8.0, 12.5, 5.0, 3.0, 50.0, 26.5), "users", ("Flashforge Adventurer 5M", "Flashforge Adventurer 5M Pro")),
    ((2.5, 6.0, 6.0, 5.0, 1.5, 70.0, 39.5), "users", ("Qidi X-Plus 3", "Qidi X-Max 3", "Qidi X-Smart 3", "Qidi Q1 Pro")),
    ((3.5, 3.5, 15.0, 4.5, 1.7, 70.0, 24.5), "maker", ("Sovol SV06", "Sovol SV06 Plus")),
    ((15.0, 12.5, 10.5, 9.0, 5.8, 70.0, 21.0), "maker", ("Sovol SV06 ACE", "Sovol SV06 Plus ACE")),
    ((4.0, 3.5, 4.0, 3.5, 1.8, 60.0, 37.0), "maker", ("Sovol SV08",)),
    ((6.5, 6.5, 13.0, 4.0, 2.2, 55.0, 0.0), "maker", ("Voron 2.4 250", "Voron 2.4 300", "Voron 2.4 350", "Voron Trident 250",
                                                      "Voron Trident 300", "Voron Trident 350", "Voron Switchwire 250")),
    ((5.0, 5.0, 8.5, 5.5, 1.8, 80.0, 33.0), "maker", ("Voron 0.1",)),
    ((12.5, 4.0, 7.5, 4.5, 2.0, 100.0, 60.0), "maker", tuple(f"RatRig V-Core 3 {n}" for n in (200, 300, 400, 500))),
    ((7.5, 7.5, 3.5, 15.0, 2.0, 100.0, 60.0), "maker", tuple(f"RatRig V-Core 4 {k}{n}{m}" for n in (300, 400, 500) for k, m in (
        ("", ""), ("HYBRID ", ""), ("IDEX ", ""), ("IDEX ", " COPY MODE"), ("IDEX ", " MIRROR MODE")))),
)
#: Heads measured by users on their printers: numbers as in KNOWN, who measured (the window names them), the printer models.
#: Each angle is checked against the two distances behind it (how far out and how high the first thing in the way is), and
#: isn't cut off at 15. Where two people measured one printer, the lower number of each side counts, and both are named.
#: (The idea and these rules: Augustuluss, issue 4 of the public repo.)
MEASURED: tuple = ()


def _by_model(known=KNOWN, measured=MEASURED) -> dict:
    return {**{name.lower(): (numbers, made, "") for numbers, made, names in known for name in names},
            **{name.lower(): (numbers, "measured", who) for numbers, who, names in measured for name in names}}


_BY_MODEL = _by_model()
GUESS_ANGLE = 6.0  # deg: of the 33 known heads' 132 sides three in four clear at least this


@dataclass
class Head:
    """A printer's head as the plugin knows it."""

    model: str  # Orca's printer model ("": not known, a stock A1's numbers)
    clearance: dict
    made: str = "stock"  # MADE_FROM
    by: str = ""  # who measured it

    def for_page(self) -> dict:
        return {"model": self.model, "clearance": self.clearance, "from": self.source(lang.say)}

    def source(self, say=str) -> str:
        return say(MADE_FROM[self.made]) + (f" ({self.by})" if self.by else "")


def _number(v, default: float = 0.0) -> float:
    m = re.match(r"\s*[\[\"']*(-?\d+(?:\.\d+)?)", str(v if v is not None else ""))
    return float(m.group(1)) if m else default


def of_printer(get) -> Head:
    """The head of the printer Orca has selected; ``get(key)``: Orca's setting of that name."""
    def ask(key):
        try:
            return get(key)
        except Exception:
            return None

    model = str(ask("printer_model") or "").strip().strip('"').strip()
    if not model:
        return Head("", dict(CLEARANCE_DEFAULTS))
    rod = _number(ask("extruder_clearance_height_to_rod"))
    if model.lower() in _BY_MODEL:
        numbers, made, by = _BY_MODEL[model.lower()]
        c = dict(zip(KEYS, numbers))
        c["gantry_height"] = c["gantry_height"] or min(rod, 60.0) or 25.0
        return Head(model, c, made, by)
    reach = max(_number(ask("extruder_clearance_max_radius")), _number(ask("extruder_clearance_radius"))) or 65.0
    return Head(model, {**{k: GUESS_ANGLE for k in SIDES}, "nozzle_height": min(max(_number(ask("nozzle_height")) or 2.5, 1.0), 6.0),
                        "envelope_radius": min(max(reach, 45.0), 100.0), "gantry_height": min(rod, 60.0) or 25.0}, "guess")


def _same(a, b) -> bool:
    return all(abs(_number(a.get(k), -1.0) - _number(b.get(k), -1.0)) < 1e-6 for k in KEYS)


def tidy(heads) -> dict:
    """``cfg["heads"]`` as it may be stored: printer model -> its own numbers."""
    out = {}
    for model, own in (heads.items() if isinstance(heads, dict) else ()):
        if isinstance(own, dict):
            out[str(model)] = {k: v for k, v in own.items() if k in KEYS and isinstance(v, (int, float)) and not isinstance(v, bool)}
    return out


def _mine(cfg: dict, head: Head) -> dict | None:
    """The numbers the user gave for this printer, else for any printer (before each printer had its own), else None."""
    own = (cfg.get("heads") or {}).get(head.model)
    if own is not None:
        return own
    any_printer = cfg.get("clearance") or {}
    return None if _same({**CLEARANCE_DEFAULTS, **any_printer}, CLEARANCE_DEFAULTS) else any_printer


def resolve(cfg: dict, head: Head, note: bool = False) -> dict:
    """The settings with ``clearance`` as it is for this printer: the user's numbers, else the printer's. ``note``: with
    what the messages call the head."""
    if not head.model:
        return cfg
    mine = _mine(cfg, head)
    out = {**cfg, "clearance": {**head.clearance, **(mine or {})}}
    if note and not mine and head.made != "stock":
        out["clearance"]["_name"] = f"{head.model}: {head.source()}, not measured{' on yours' if head.made == 'measured' else ''}: enter yours on the Print head tab"
    return out


def store(new: dict, was: dict, head: Head) -> dict:
    """``new`` (settings with this printer's ``clearance``, as the window has them) as it is stored: numbers the user
    changed are this printer's own. ``was``: what is stored now."""
    if not head.model:
        return new
    out = {**new, "clearance": copy.deepcopy(was.get("clearance") or dict(CLEARANCE_DEFAULTS)), "heads": tidy(new.get("heads"))}
    now = {**head.clearance, **(new.get("clearance") or {})}
    if _same(now, resolve(was, head)["clearance"]):
        return out
    own = {k: now[k] for k in KEYS if abs(_number(now[k], -1.0) - _number(head.clearance[k], -1.0)) > 1e-6}
    if own or _mine({"clearance": out["clearance"]}, head):  # ({}: the printer's numbers, whatever is there for any printer)
        out["heads"][head.model] = own
    else:
        out["heads"].pop(head.model, None)
    return out
