"""Continuous Solid Spiral for OrcaSlicer 2.5.4 X1C adapter. AGPL-3.0-or-later."""

import hashlib
import json
import math
import re
from dataclasses import dataclass
from io import StringIO

import numpy as np

from . import selected
from .headguard import Measurements
from .planning import plan
from .profile import Profile, require

_LAYER = "; CHANGE_LAYER\n"
_PAUSE = "; filament end gcode"
_FIL = math.pi * 1.75**2 / 4


@dataclass(frozen=True)
class Insert:
    profile: Profile
    head: Measurements


def validate_options(eff):
    require(selected(eff), "Select Continuous Solid Spiral in Curved tops.")
    require(
        not eff.get("curved_tops", {}).get("ironing")
        and not eff.get("curved_bottoms", {}).get("shells")
        and not eff.get("bridges", {}).get("enabled")
        and eff.get("waves", {}).get("mode", "off") == "off",
        "Turn off ironing, curved bottoms, waves and bridges before using this pattern.",
    )
    return Measurements.read(eff)


def prepare(mesh, st, named, eff, layers):
    """Validate one host object before planning. Never modify Orca's base layers."""
    require(
        len(named) == 1 and len(st.world_xy) == 1 and (st.plate_models is None or len(st.plate_models) == 1),
        "Use one object, one instance and one volume. Remove modifiers and other parts.",
    )
    require(st.name and not re.search(r"[\r\n;]", st.name), "Use a simple object name.")
    world = np.asarray(st.world_xy[0], dtype=float)
    require(world.shape == (2,) and np.isfinite(world).all(), "Unknown object placement.")
    head = validate_options(eff)
    heights = np.asarray(st.layer_print_z, dtype=float)
    step = float(st.layer_heights[-1])
    require(
        abs(st.raft) < 0.0001
        and 5 <= len(heights) == len(layers) <= 151
        and 0.07999 <= step <= 0.20001
        and np.allclose(heights, 0.2 + np.arange(len(heights)) * step, atol=0.0001, rtol=0)
        and np.allclose(st.layer_heights, np.diff(heights, prepend=0.0), atol=0.0001, rtol=0),
        "Use a 0.20 mm first layer and constant 0.08–0.20 mm layers without a raft.",
    )
    pr = Profile(mesh, heights)
    require(abs(pr.top - heights[-1]) <= step + 0.001, "The layer stack differs from the mesh height.")
    return Insert(pr, head)


def _check_bed(header, settings):
    """Match the actual start commands to one complete, reviewed Textured PEI setup."""
    temp = settings.get("textured_plate_temp")
    require(
        temp in ("44", "55") and settings.get("textured_plate_temp_initial_layer") == temp,
        "Use the same Textured PEI temperature for the first layer and subsequent layers. "
        "Choose 44 C with compatible glue or 55 C with ventilation.",
    )
    require(
        settings.get("temperature_vitrification") == "45"
        and settings.get("chamber_temperature") == "0"
        and settings.get("activate_chamber_temp_control") == "0",
        "Use the original PLA Basic softening threshold and leave chamber heating off.",
    )
    require(
        _heater_commands(header) == [["M140", "S" + temp], ["M190", "S" + temp]],
        "Bed commands differ from the selected Textured PEI temperatures. Check the start G-code.",
    )


def _heater_commands(section):
    """Ignore comments, including the escaped machine script in the config block."""
    return [
        line.partition(";")[0].split()
        for line in section.splitlines()
        if line.lstrip().upper().startswith(("M140", "M190", "M141", "M191"))
    ]


def _placement(header, st, pr):
    """Match the actual exported machine and process, not just their display names."""
    fields = re.findall(r"^; ([a-z0-9_]+) = ([^\n]*)$", header, re.M)
    settings = dict(fields)
    _check_bed(header, settings)
    required = {
        "printer_model": "Bambu Lab X1 Carbon",
        "printer_settings_id": "Bambu Lab X1 Carbon 0.4 nozzle",
        "curr_bed_type": "Textured PEI Plate",
        "printable_area": "0x0,256x0,256x256,0x256",
        "nozzle_diameter": "0.4",
        "filament_diameter": "1.75",
        "filament_type": "PLA",
        "filament_density": "1.26",
        "filament_settings_id": '"Bambu PLA Basic @BBL X1C"',
        "ironing_type": "no ironing",
        "wipe": "1",
        "enable_support": "0",
        "enable_prime_tower": "0",
        "use_relative_e_distances": "1",
        "filament_flow_ratio": "0.98",
        "z_offset": "0",
        "print_sequence": "by layer",
        "initial_layer_print_height": "0.2",
        "outer_wall_line_width": "0.42",
        "xy_contour_compensation": "0",
        "filament_shrink": "100%",
        "filament_shrinkage_compensation_z": "100%",
        "spiral_mode": "0",
        "retraction_length": "0.8",
        "retraction_speed": "30",
        "retract_restart_extra": "0",
        "slicing_pipeline_plugin": "Non-planar",
        "post_process": "",
        "gcode_flavor": "marlin",
        "gcode_label_objects": "1",
        "extruder_offset": "0x2",
    }
    for name, expected in required.items():
        require(settings.get(name) == expected, "Use an X1 Carbon 0.4 mm PLA Basic profile. Check " + name + ".")
    require(
        abs(float(settings["layer_height"]) - st.layer_heights[-1]) < 0.0001, "Layer height changed since slicing."
    )
    require(
        205 <= float(settings["nozzle_temperature"]) <= 220
        and 205 <= float(settings["nozzle_temperature_initial_layer"]) <= 220,
        "Use PLA Basic between 205 and 220 degrees C.",
    )
    require(
        int(settings["bottom_shell_layers"]) >= pr.base_index + 1,
        "Set Bottom shell layers to at least %d for this insert." % (pr.base_index + 1),
    )
    require(5 <= float(settings["filament_max_volumetric_speed"]) <= 50, "Check the PLA Basic volumetric limit.")
    head = st.solid_spiral.head
    limit = float(settings["printable_height"])
    require(
        0 < limit <= 250 and pr.top + max(1.3, head.lift) + 0.1 <= min(limit, head.height_limit or limit),
        "The clearance lift exceeds the print height limit.",
    )
    # Hash only the supplied machine macros. A customized startup/shutdown or
    # filament/layer script needs an independent review before it can be used.
    macros = (
        "machine_start_gcode",
        "machine_end_gcode",
        "layer_change_gcode",
        "filament_start_gcode",
        "filament_end_gcode",
        "time_lapse_gcode",
        "change_filament_gcode",
    )
    seq = sorted((k, s.replace("\\r", "")) for k, s in fields if k in macros)
    require(
        hashlib.sha256(repr(seq).encode()).hexdigest()
        == "450539e38d825e13696a70200bc64440cb30b330497faf25388a25de4afd3bfe",
        "Use the original Orca 2.5.4 X1C and PLA Basic machine scripts.",
    )
    require("; generated by OrcaSlicer 2.5.4 " in header, "OrcaSlicer 2.5.4 is required.")
    for pair in (("G90", "G91"), ("M83", "M82"), ("G21", "G20")):
        modes = re.findall(r"^[ \t]*(" + "|".join(pair) + r")\b", header, re.M)
        require(modes and modes[-1] == pair[0], "Expected G90, M83 and G21 before the print.")
    offset = np.array([float(s) for s in settings["extruder_offset"].split("x")])
    # Round the translation only once. This preserves relative positions of
    # the pre-screened four-decimal XY points even for fractional placements.
    xy = (np.asarray(st.world_xy[0], dtype=float) - offset).round(4)
    bounds = pr.foot + np.tile(xy, 2)
    require(
        np.all(bounds[:2] > 30) and np.all(bounds[2:] < 226),
        "Center the insert on plate 1, away from the exclusion and purge areas.",
    )
    return xy, settings


def _outer_bounds(layer):
    """Recover XY bounds including interior extrema of Orca's fitted G2/G3 arcs."""
    x = y = None
    points = []
    active = False
    for line in layer.splitlines():
        if line.startswith("; FEATURE: "):
            if active:
                break
            active = line == "; FEATURE: Outer wall"
        if not line.startswith(("G1 ", "G2 ", "G3 ")):
            continue
        args = {k: float(v) for k, v in re.findall(r"\b([XYIJE])(-?[.\d]+)", line.partition(";")[0])}
        xx, yy = args.get("X", x), args.get("Y", y)
        if active and args.get("E", 0) > 0 and ("X" in args or "Y" in args):
            require(x is not None and y is not None, "Missing wall starting point.")
            points.extend([(x, y), (xx, yy)])
            if line[:2] in ("G2", "G3"):
                cx, cy = x + args.get("I", 0.0), y + args.get("J", 0.0)
                r = math.hypot(cx - x, cy - y)
                sign = -1 if line[:2] == "G2" else 1
                a = math.atan2(y - cy, x - cx)
                sweep = (sign * (math.atan2(yy - cy, xx - cx) - a)) % math.tau
                for theta in (0.0, math.pi / 2, math.pi, 3 * math.pi / 2):
                    if (sign * (theta - a)) % math.tau <= sweep:
                        points.append((cx + r * math.cos(theta), cy + r * math.sin(theta)))
        x, y = xx, yy
    require(len(points) >= 6, "Could not verify the base outer perimeter.")
    return np.r_[np.min(points, axis=0), np.max(points, axis=0)]


# Only the commands emitted inside Orca's labeled X1C model are expected.
# Check the entire replaced span as well, so a pause or tool change cannot
# silently disappear. Startup and shutdown use the checked stock macros.
_MODEL_COMMANDS = frozenset(
    (
        "G1",
        "G2",
        "G3",
        "G17",
        "M73",
        "M104",
        "M106",
        "M109",
        "M204",
        "M400",
        "M622",
        "M622.1",
        "M623",
        "M624",
        "M625",
        "M971",
        "M976",
        "M981",
        "M991",
        "M1002",
        "M1004",
    )
)


def _check_commands(body, settings, retained):
    expected = float(settings["nozzle_temperature"])
    for raw in body.splitlines():
        code = raw.partition(";")[0].strip()
        if not code:
            continue
        op = code.split(None, 1)[0]
        require(op in _MODEL_COMMANDS, "Unsupported model command. Check custom G-code or tool changes.")
        if op in ("M104", "M109"):
            command = re.fullmatch(r"M10[49]\s+S([0-9]+(?:\.[0-9]+)?)", code)
            require(command and float(command[1]) == expected, "Unexpected temperature change inside the model.")
        if op == "M400":
            require(re.fullmatch(r"M400(?:\s+P[0-9]+)?", code), "Unsupported pause inside the model.")
    require(
        expected == float(settings["nozzle_temperature_initial_layer"])
        or re.search(r"^[ \t]*M10[49]\s+S", retained, re.M),
        "Missing temperature transition before the spiral.",
    )


def _check_base(text, st, pr):
    parts = text.split(_LAYER)
    count = len(st.layer_print_z)
    n = pr.base_index + 1
    require(len(parts) == count + 1 and 1 < n < count, "Planar layer count mismatch.")
    xy, settings = _placement(parts[0], st, pr)
    body, sep, tail = text.partition(_LAYER)[2].partition(_PAUSE)
    require(sep and tail and body.endswith("; FEATURE: Custom\n"), "Missing stock end section.")
    require(_heater_commands(tail) == [["M140", "S0"]], "Expected only bed shutdown after the model.")
    _check_commands(body, settings, _LAYER.join(parts[1 : n + 1]))
    require(
        not re.search(r"^; FEATURE: (?:Support|Prime tower|Skirt|Brim|Ironing)", body, re.M),
        "Disable support, skirts, brims, ironing and prime towers.",
    )
    require(
        not re.search(r"^; FEATURE: (?:Sparse infill|Internal [Bb]ridge|Bridge)", "".join(parts[1 : n + 1]), re.M),
        "The retained base must be solid. Increase Bottom shell layers to at least %d." % n,
    )
    label = st.name + " id:0 copy 0"
    require(
        re.findall(r"^; printing object (.+)$", body, re.M) == [label] * count
        and re.findall(r"^; stop printing object (.+)$", body, re.M) == [label] * count,
        "Expected the same single labeled object on every layer.",
    )
    ids = re.findall(r"^; start printing object, unique label id: (\d+)$", body, re.M)
    require(
        len(ids) == count
        and len(set(ids)) == 1
        and re.findall(r"^; stop printing object, unique label id: (\d+)$", body, re.M) == ids
        and body.count("\nM624 AQAAAAAAAAA=\n") == count
        and body.count("\nM625\n") == count,
        "Unexpected object cancellation labels.",
    )
    for i, z in enumerate(st.layer_print_z, 1):
        q = re.match(r"; Z_HEIGHT: ([\d.]+)\n; LAYER_HEIGHT: ([\d.]+)\n", parts[i])
        require(
            q
            and abs(float(q[1]) - z) < 0.0001
            and abs(float(q[2]) - st.layer_heights[i - 1]) < 0.0001
            and ("; layer num/total_layer_count: %d/%d\n" % (i, count)) in parts[i],
            "Incorrect Orca layer marker at layer %d." % i,
        )
    expected = pr.foot + np.tile(xy, 2)
    for i, inset, tol in ((1, 0.40, 0.21), (n, 0.21, 0.16)):
        actual = _outer_bounds(parts[i])
        require(
            np.max(np.abs(actual - expected - [inset, inset, -inset, -inset])) < tol,
            "Unexpected machine XY or a changed perimeter on layer %d. Recenter and slice again." % i,
        )
    for level, layer in enumerate(parts[1 : n + 1], 1):
        require(
            any(
                "; FEATURE: " + kind + "\n" in layer
                for kind in ("Internal solid infill", "Bottom surface", "Top surface")
            ),
            "Missing solid fill on base layer %d." % level,
        )
    base = _LAYER.join(parts[: n + 1])
    prefix = parts[n + 1].partition("; layer num/total_layer_count: ")[0]
    wipe = prefix.split("\n", 2)[-1]
    require(
        base.endswith("; stop printing object " + label + "\n")
        and wipe.endswith("; stop printing object, unique label id: " + ids[0] + "\nM625\n")
        and wipe.count("; WIPE_START\n") == wipe.count("; WIPE_END\n") == 1,
        "Unknown base wipe transition.",
    )
    # Only retain a horizontal Orca wipe at the completed base. No Z motion
    # is allowed until the head has been lifted clear of the part.
    amounts = []
    for line in wipe.splitlines():
        if line.startswith(";") or line == "M625" or re.fullmatch(r"M73 P\d+ R\d+", line):
            continue
        require(re.fullmatch(r"G1(?: [XYEF]-?[.\d]+)+", line), "Unexpected command during the base wipe.")
        p = {s[0]: float(s[1:]) for s in line.split()[1:]}
        for k, j in [("X", 0), ("Y", 1)]:
            require(k not in p or expected[j] - 1 <= p[k] <= expected[j + 2] + 1, "Wipe leaves the insert.")
        amounts.append(p.get("E", 0))
    require(amounts and max(amounts) <= 0 and abs(sum(amounts) + 0.8) < 0.0002, "Expected a 0.8 mm base retract.")
    shutdown = text.rsplit("\nM625\n", 1)[1]
    require(shutdown.startswith("M106 S0\n") and _PAUSE in shutdown, "Unexpected X1C shutdown.")
    return xy, base, wipe, label, ids[0], shutdown


def _estimates(text, base, rows):
    """Use Orca's startup estimate, last retained base progress and actual segment feeds."""
    timing = re.search(r"^; model printing time: (.*?); total estimated time: (.+)$", base, re.M)

    def seconds(s):
        return sum(
            int(n) * {"s": 1, "m": 60, "h": 3600, "d": 86400}[unit] for n, unit in re.findall(r"(\d+)([smhd])", s)
        )

    progress = re.findall(r"^M73 P(\d+) R\d+$", base, re.M)
    require(timing and progress, "Missing stock time and progress fields.")
    old = seconds(timing[2])
    startup = old - seconds(timing[1])
    initial = max(startup + 1, old * (int(progress[-1]) + 0.5) / 100)
    duration = sum(r[3] for r in rows)
    total = round(initial + duration + 42)

    def percent(t):
        return "M73 P%d R%d" % (min(99, int(100 * t / total)), max(0, int((total - t) / 60)))

    base = re.sub(r"^M73 P(\d+) R\d+$", lambda m: percent(int(m[1]) * old / 100), base, flags=re.M)
    base = base.replace(
        timing[0],
        "; model printing time: %dm %ds; total estimated time: %dm %ds"
        % (*divmod(total - startup, 60), *divmod(total, 60)),
    )
    return base, initial, percent


def _finish(text, shutdown, z, extra):
    """Raise before XY parking. Keep the original off-part X1C shutdown."""
    shutdown, changes = re.subn(
        r"^G1 Z[\d.]+ F900 ; lower z a little$",
        "G1 Z%.5f F900 ; maintain clearance until off insert" % z,
        shutdown,
        count=1,
        flags=re.M,
    )
    require(changes == 1 and "G1 X65 Y245 F12000" in shutdown, "Unexpected shutdown clearance move.")
    # Orca has already included machine priming. Replace just the removed
    # model deposits. Wipe, retraction and unretraction are not deposits.
    old = re.search(r"^; filament used \[mm\] = ([\d.]+)$", shutdown, re.M)
    require(old, "Missing material estimate.")
    length = float(old[1]) + extra
    cc = length * _FIL / 1000
    require(0 < length < 17000, "Unreasonable material estimate.")
    for unit, value in [("mm", length), ("cm3", cc), ("g", cc * 1.26)]:
        shutdown, n = re.subn(
            r"^; filament used \[" + unit + r"\] = [\d.]+$",
            "; filament used [%s] = %.2f" % (unit, value),
            shutdown,
            flags=re.M,
        )
        require(n == 1, "Missing material estimate for " + unit + ".")
    cost = re.search(r"^; filament_cost = ([\d.]+)$", text, re.M)
    if cost:
        shutdown = re.sub(
            r"^; filament cost = [\d.]+$",
            "; filament cost = %.2f" % (cc * 1.26 * float(cost[1]) / 1000),
            shutdown,
            flags=re.M,
        )
    return shutdown


def export(text, marker, st, eff):
    require(st.solid_spiral is not None and marker not in text[:4096], "Unexpected or already processed slice.")
    head = validate_options(eff)
    require(head == st.solid_spiral.head, "Head settings changed. Slice the insert again.")
    pr = st.solid_spiral.profile
    xy, base, wipe, label, uid, shutdown = _check_base(text, st, pr)
    start, raw = plan(pr, head)
    require(np.all(np.isfinite(start)) and pr.base < start[2] < pr.base + 0.201, "Bad spiral entrance.")
    n = pr.base_index + 1
    count = n + len(raw)
    pos = start
    rows = []
    added = 0.0
    turns = 0
    level = pr.base
    for turn, z, groups in raw:
        sec = 0.0
        if turn:
            turns += 1
            require(turn == turns, "Discontinuous turn numbering.")
        require(z > level and z <= pr.top + 0.0001, "Unexpected spiral layer height.")
        level = z
        for role, p, width in groups:
            require(
                p.ndim == 2
                and p.shape[1] == 5
                and len(p) > 0
                and np.isfinite(p).all()
                and p[:, 3].min() > 0
                and 0.2 <= width <= 0.55,
                "Invalid spiral extrusion.",
            )
            require(
                p[:, 4].min() >= 180
                and p[:, 4].max() <= 2400
                and np.all(p[:, 4] == p[:, 4].round())
                and np.all(p[:, :2] + xy >= 29.0)
                and np.all(p[:, :2] + xy <= 227.0)
                and p[:, 2].min() >= pr.base - 0.00001
                and p[:, 2].max() <= pr.top + 0.0001,
                "Spiral outside the tested coordinates or speed limits.",
            )
            d = np.linalg.norm(np.diff(p[:, :3], axis=0, prepend=pos[None, :]), axis=1)
            pos = p[-1, :3]
            sec += float(np.sum(60 * d / p[:, 4]))
            added += float(p[:, 3].sum())
        # Allow a small nominal acceleration overhead. All times are estimates.
        rows.append((turn, z, groups, sec * 1.037))
    require(
        abs(pos[2] - pr.top) < 0.0001 and turns == pr.info["wall_turns"] + 1 and rows[-1][2][-1][0] == "skin",
        "Unexpected crown ending.",
    )
    replacement = text[len(base) :].partition(_PAUSE)[0]
    removed = sum(float(e) for e in re.findall(r"^G[123] [XY][^;\n]*? E([.\d]+)", replacement, re.M))
    require(removed > 0, "Expected model paths above the base.")
    base, elapsed, progress = _estimates(text, base, rows)
    base = re.sub(r"(; layer num/total_layer_count: \d+/)\d+", lambda m: m[1] + str(count), base)
    base = re.sub(r"^; total layer number: .+$", "; total layer number: " + str(count), base, flags=re.M)
    base = re.sub(r"^; max_z_height: .+$", "; max_z_height: %.5f" % pr.top, base, flags=re.M)
    names = {
        "wall": "; FEATURE: Outer wall",
        "inward": "; INWARD ARM\n; FEATURE: Internal solid infill",
        "outward": "; THROUGH CENTER TO OUTWARD ARM",
        "rim": "; RIM CONNECTION",
        "terrace": "; INWARD ARM / support spiral\n; FEATURE: Internal solid infill",
        "ramp": "; RIM CONNECTION\n; graded connector",
        "skin": "; FEATURE: Top surface",
    }
    output = StringIO()

    def line(s):
        output.write(s + "\n")

    line(marker)
    line("; Continuous Solid Spiral / X1 Carbon 0.4 / experimental / supervised trial")
    line("; Solid spiral profile " + json.dumps(pr.info, allow_nan=False, separators=(",", ":"), default=float))
    line("; Estimated time includes a nominal motion allowance. Inspect the export before printing.")
    output.write(base)
    line("; non-planar: continuous solid spiral above Z%.5f" % pr.base)
    prev = pr.base
    feed = 0
    sx, sy = start[:2] + xy
    for i, (turn, z, groups, seconds) in enumerate(rows, n + 1):
        line("; CHANGE_LAYER")
        line("; Z_HEIGHT: %.5f" % z)
        line("; LAYER_HEIGHT: %.5f" % (z - prev))
        prev = z
        if i == n + 1:
            output.write(re.sub(r"^M73 P\d+ R\d+\n", "", wipe, flags=re.M))
        line("; layer num/total_layer_count: %d/%d" % (i, count))
        line("M73 L%d" % i)
        line("M991 S0 P%d ;notify layer change" % (i - 1))
        line(progress(elapsed))
        if i == n + 1:
            # Retain the temperature and fan settings established by the planar base.
            line("; printing object " + label)
            line("; start printing object, unique label id: " + uid)
            line("M624 AQAAAAAAAAA=")
            line("M204 S1500\nG1 Z%.5f F720" % (pr.base + head.lift))
            line("G1 X%.4f Y%.4f F9000" % (sx, sy))
            line("G1 Z%.5f F720\nG1 E0.8 F1800\nM204 S700" % start[2])
            line("; BEGIN RISING SPIRAL")
        if turn and turn == max(1, turns - 4):
            line("M204 S500")
        if turn:
            suffix = " CONTINUOUS INWARD FINISH" if turn == turns else " OUTER RISE"
            line("; TURN %d" % turn + suffix)
        for role, p, width in groups:
            line(names[role])
            line("; LINE_WIDTH: %.4f" % width)
            for x, y, h, e, v in p:
                move = "G1 X%.4f Y%.4f Z%.5f E%.7f" % (x + xy[0], y + xy[1], h, e)
                if feed != v:
                    move += " F%d" % v
                    feed = v
                line(move)
        elapsed += seconds
    line("; END RISING SPIRAL")
    line("; non-planar: end of curved top shells")
    line("; stop printing object " + label)
    line("G1 E-0.8 F1800")
    line("; stop printing object, unique label id: " + uid)
    lift = math.ceil((pr.top + max(1.30, head.lift)) * 10) / 10
    line("M625\nG1 Z%.5f F720\nM400" % lift)
    output.write(_finish(text, shutdown, lift, added - removed))
    summary = (
        "Experimental Continuous Solid Spiral. %d rising walls and %d finish revolutions. "
        "Predicted fresh trail contact %.3f mm. Review the exported path and supervise the trial."
        % (pr.info["wall_turns"], pr.info["crown_turns"], pr.info["clearance"]["fresh_overlap_mm"])
    )
    if "\n; textured_plate_temp = 44\n" in base:
        summary += " Textured PEI 44 C. Use compatible plate glue and check adhesion."
    else:
        summary += " Textured PEI 55 C. Vent the enclosure for PLA and observe the Orca advisory."
    return output.getvalue(), summary
