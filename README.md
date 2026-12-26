# Non-planar OrcaSlicer plugin

Non-planar printing for **stock OrcaSlicer 2.5+**, as a slicing-pipeline plugin: no forked slicer.

<p align="center">
<img src="images/printing.gif" width="720" alt="Animation: a print head laying curved top layers on a wavy plate">
</p>

<p align="center">
<a href="https://cloud.orcaslicer.com/app/plugins/plugin-hub/303b49b9-6419-4c2e-87d3-ff3f7a895732"><b>Plugin hub</b></a> ·
<a href="#install"><b>Install</b></a> ·
<a href="#quick-start"><b>Quick start</b></a> ·
<a href="A1-GUIDE.txt"><b>A1 guide</b></a> ·
<a href="test-kit/"><b>Test models</b></a> ·
<a href="CHANGELOG.md"><b>Changelog</b></a>
</p>

## Same part, sliced twice

Both pictures are OrcaSlicer's own preview of the same wavy plate.

| Flat layers | Curved tops |
|:---:|:---:|
| <img src="images/flat-in-orca.jpg" alt="Orca preview of the flat slice: the top is made of small steps"> | <img src="images/curved-in-orca.jpg" alt="Orca preview with Curved tops: the lines follow the surface"> |
| Steps on every slope | The last layers follow the surface |

## The modes

Real slices, played back with the layer slider of OrcaSlicer's preview.

<table>
<tr>
<td width="50%" valign="top"><img src="images/curved-tops.gif" alt="Orca preview: flat layers, then curved shells following the wavy top"><br><b>Curved tops</b><br>The last layers follow slopes and domes instead of leaving steps.</td>
<td width="50%" valign="top"><img src="images/tilted-layers.gif" alt="Orca preview: an upside-down L growing in tilted layers"><br><b>Tilted layers</b><br>Everything above a cut plane prints in layers that lean with the overhang.</td>
</tr>
<tr>
<td width="50%" valign="top"><img src="images/conical.gif" alt="Orca preview: a mushroom growing in cone-shaped layers"><br><b>Conical</b><br>Cone-shaped layers for mushrooms and flared rims.</td>
<td width="50%" valign="top"><img src="images/spherical.gif" alt="Orca preview: a bell growing in bowl-shaped layers"><br><b>Spherical</b><br>Dome- or bowl-shaped layers for bells and lamp shades.</td>
</tr>
<tr>
<td width="50%" valign="top"><img src="images/conformal.gif" alt="Orca preview: 3DBenchy growing in bent layers"><br><b>Conformal</b><br>Layers slowly bend into the shape of the top.</td>
<td width="50%" valign="top"><img src="images/helical.gif" alt="Orca preview: a vase growing as one spiral"><br><b>Helical</b><br>Walls that spiral up without a seam, single or woven.</td>
</tr>
<tr>
<td width="50%" valign="top"><img src="images/overhangs.gif" alt="Orca preview: arcs growing outward from a post into a round cap"><br><b>Overhangs</b><br>Wide overhangs without support, as arcs, waves or curved layers.</td>
<td width="50%" valign="top"><img src="images/flat-extras.gif" alt="Orca preview: a block growing in wavy layers"><br><b>Flat + extras</b><br>Waves, curved bottoms and catenary bridges in a flat print.</td>
</tr>
</table>

The plugin's layers can also be **Z contoured**, and Orca's own Z contouring works in them.
These parts were sliced for an A1 **without** its part fan, ducts and silicone sock (about 44° of clearance). A stock A1
clears about 9°: gentle curved tops and the extras. See [Measuring your print head](#measuring-your-print-head).

## What changes in the G-code

A normal slicer moves Z once per layer. Here Z moves along with every line of the curved shells (lines from the two
files above):

<table>
<tr><th>Flat layers, all at Z 9.6</th><th>Curved tops</th></tr>
<tr><td>

```gcode
G1 X151.007 Y127.608 E.0152
G1 X152.333 Y127.005 E.04476
G1 X152.764 Y126.877 E.01379
G1 X152.783 Y127.392 E.01583
```

</td><td>

```gcode
G1 X128.61 Y127.078 Z8.002 E0.00709
G1 X128.776 Y127.217 Z8.049 E0.00703
G1 X128.977 Y127.592 Z7.942 E0.01385
G1 X129.026 Y127.794 Z8.006 E0.00676
```

</td></tr>
</table>

The [G-code viewer](viewer/gcode-viewer.html) in this repository shows which moves leave their layer (orange). In the
flat file none do, in the curved one 19,970:

<img src="images/gcode-viewer.jpg" width="720" alt="The G-code viewer with the curved plate: 19,970 moves leave their layer, 29.9 percent">

## Get it

**Get it on OrcaSlicer's plugin hub: [Non-planar](https://cloud.orcaslicer.com/app/plugins/plugin-hub/303b49b9-6419-4c2e-87d3-ff3f7a895732)**, or install the file from this repository (below).

Bambu Lab A1 owners: start with the **[A1 guide](A1-GUIDE.txt)** (set-up, head clearance with and without the part
fan, settings per mode). Twenty-six **[test models](test-kit/)** come with the settings to try.

> [!CAUTION]
> Non-planar G-code moves the nozzle where a flat slicer never goes. This is experimental software: check
> the G-code in a viewer (see [Checking the result](#checking-the-result)) and watch the first prints.

## Install

**From OrcaSlicer's plugin hub:** open the [Non-planar plugin page](https://cloud.orcaslicer.com/app/plugins/plugin-hub/303b49b9-6419-4c2e-87d3-ff3f7a895732) and add it to your OrcaSlicer, then
go on at step 4. **Or by hand:**

1. OrcaSlicer **2.5.0 or newer**, in **Advanced** mode.
2. Download [`nonplanar_orca_plugin.py`](nonplanar_orca_plugin.py) (on GitHub: *Download raw file*).
3. **Plugins → Install local plugin**, pick the file. Orca installs `numpy` and `shapely` for it and asks
   once whether the plugin may start threads (for its notifications): answer Yes.
4. Orca runs the plugin only when it is selected under **Process → Others → Slicing pipeline plugin** (shown
   in **Advanced** mode). Saving in the plugin's windows selects it for you; when it isn't selected, both
   windows show a red banner with a **Select it** button.
5. Press **Space** and run **Non-planar settings**: the settings dock beside the plate, on four tabs:
   **Layers** (the mode; the extras show under *Flat + extras*), **Print head**, **Cut planes** (the Cut planes
   tool itself, with an explanation of cut planes and `np:` modifiers above it) and **Advanced**.

**Updating** (the same on Windows, macOS and Linux):

1. Download the new `nonplanar_orca_plugin.py` (on GitHub: *Download raw file*, not *Save link as*).
2. **Plugins → Install plugin ▾ → Install local plugin**, pick the file.
3. Orca asks *Plugin "Non-planar" is already installed*: click **Overwrite** (Cancel is the default button,
   so pressing Enter keeps the old one).
4. **Orca switches the plugin off after overwriting**: tick **Activate** in the Plugins list again, and answer
   **Yes** when it asks whether the plugin may create a thread (No stops it loading).
5. Open *Non-planar settings*: the title shows the build (e.g. `0.1.0 · build b5fe535`), so you can see that the
   new one is running.

## Quick start

1. **Measure your print head** (below) and enter it on the *Print head* tab, then press **Save**: the settings go
   into the process preset (and with the project); to keep them for new projects, save the preset in Orca.
   Until you do, the plugin assumes a **stock Bambu Lab A1** head (10° right, left and front, 8° back), which
   allows only gentle curved tops.
2. Pick a mode on the *Layers* tab. The default is **Off** (the plugin changes nothing, and says so once when
   you slice); a mode's settings show once you pick it.

| Mode | Use it for | What it does · settings to know |
|---|---|---|
| **Off** (default) | — | Changes nothing. |
| **Curved tops** | sloped or domed tops (A1: up to 5.5–9° stock, 31–44° without the part fan) | The top shells follow the surface instead of stepping. *Curved top shells* sets how many; the rest of Orca's top skin stays solid under them. |
| **Tilted layers** | overhangs, arms, leaning branches (needs a head that clears the tilt) | Layers above each cut plane tilt with it. Place planes with the *Cut planes* tool; with none, the whole part tilts by *Layer slope without planes*. |
| **Conical** | mushrooms, flared rims (*Outward*), domes over a cavity (inward) | Cone-shaped layers. *Layer slope* 0 = what your head clears; they ramp in from *Layers start at*. |
| **Spherical** | bells, lamp shades, domed tops (*Outward*); domes over a cavity (inward) | Dome- or bowl-shaped layers, no point in the middle. *Sphere radius* 0 fits the part; past *Steepest layer slope* they continue as a cone. |
| **Conformal** | wavy or domed tops on a tall part | Layers morph into the top, flat tops stay flat. *Finish with curved top shells* gives one continuous top surface. |
| **Helical** | vases, cups, round parts | No seam step. *Single wall* (default): Orca's Spiral vase, done by the plugin. Off: **woven walls**, every wall a spiral, the nozzle weaving in and out (*lane change*, *scarf seam*). Print the object alone (or By object). |
| **Overhangs** | shelves, flanges, caps over air, **no support** | *Arcs* grow from start points on the supported edge; *Waves* follow the edge; *Curved* bends the layers under a shallow underside. Lines print at 2 mm/s, Round flow; the layers above print slower and 20 °C cooler. Turn Support off. |
| **Flat + extras** | flat prints with extras | *Waves* (top or infill), *Curved bottoms* (need support; one curved piece on a curved interface layer), *Catenary bridges*, *Helical walls*. Also work with Curved tops. |

3. **Slice plate**. Warnings show in Orca's notification area: read them, they say what to change.

For one solid insert with a shallow dome, see the experimental [Continuous Solid Spiral](SOLID-SPIRAL.md)
pattern under *Curved tops*. It replaces all paths above a solid base, including the walls and fill.
The first export target is OrcaSlicer 2.5.4 with an X1 Carbon, 0.4 mm nozzle and PLA Basic.

**Overhangs, compared:** the same cap with tree supports and in the Overhangs mode.

<img src="images/overhang-vs-supports.jpg" width="560" alt="With supports 4.3 g, 1.9 g of it support; Overhangs mode 2.7 g, no support">

**Z contouring** (tilted, conical, spherical, conformal): *Contour these layers* moves top points to the real top
within their layer; *Nozzle tip check* keeps the flat tip out of the line beside it (set *Nozzle tip diameter*,
about 1 mm on Bambu nozzles). Orca's own Z contouring works in every mode.

## Measuring your print head

<img src="images/print-head.gif" width="520" alt="Animation: the clearance cone of a stock A1 head, 9 degrees, and without part fan and ducts, 44 degrees">

A stock A1 head, then the same head without its part fan, ducts and silicone sock.

With the nozzle touching the bed, hold a straight edge against the nozzle tip and, on each side (+X right,
−X left, +Y back, −Y front), find the steepest line that still clears the heater block, sock, fan duct or
anything else. Read its angle from the bed.

| Setting | Meaning |
|---|---|
| Clearance angle | One angle for every side (open *One angle per side* for four). 90° = flush with the nozzle. |
| Envelope radius | Nothing on the head is further than this from the tip. `0` turns the head check off. |
| Gantry height | From the tip to the gantry above it. `0` = not measured. |
| Nozzle length | How far the nozzle sticks out below the heater block. |
| Head check | **Warn** (slice as set and say where the head may touch), **Avoid** (curved tops and bottoms stay flat there; conformal layers rise no faster than the head clears: near the nozzle as steep as *Steepest layer slope*, further out only as the heater block and fan duct allow) or **Off**. |

**Bambu Lab A1**, measured (use your own numbers if they are smaller). The two heads are very different:

| A1 head | Right (+X) | Left (−X) | Back (+Y) | Front (−Y) | What the head check then allows |
|---|---|---|---|---|---|
| **Stock** (part fan, ducts and silicone sock fitted) | 10° | 10° | 8° | 10° | about 9° to the sides and front, 7° to the back, 5.5° on the diagonals: gentle curved tops and the extras only; no tilted, conical or conformal layers |
| **Part fan, ducts and silicone sock removed** | 45° | 45° | 38° | 45° | about 44° to the sides and front, 37° to the back, 31° on the diagonals |

Both: envelope radius 60 mm, nozzle length 4.8 mm, gantry height 25 mm. See the [A1 guide](A1-GUIDE.txt).

The head is a four-sided pyramid from the tip, clipped at the envelope radius. Its only safety allowance is
1° on each angle; the panel shows what the check uses (about 1.5° under each angle, less on the diagonals).

## Cut planes tool

| The tool | The sliced part in Orca |
|:---:|:---:|
| <img src="images/cut-planes-tool.jpg" width="400" alt="The Cut planes tool with three planes on an upside-down L"> | <img src="images/cut-planes-colors.gif" width="400" alt="Orca preview: the same part growing in four filaments, each section at its own angle"> |

Three planes, four filaments, three filament changes.

Open the **Cut planes** tab of *Non-planar settings*, or press **Space** and run **Cut planes** (same tool, same Save).

- **Place a plane**: *Add plane*, then move it with **X / Y / Z** and tilt it with **φ** (left/right) and **θ**
  (towards/away); or drag the arrows and rings in the 3D view; or double-click a face (*Select face*) to lay it there.
- **What it does**: everything above the plane prints in tilted layers, after the part below, up to the top or the
  next plane. Planes stop where they meet (*Intersectable* lets one pass through).
- **Shape** (under *More*): Standard cuts the whole object; a rectangle or circle cuts only inside it.
- **Parts above a plane**: each has its own build direction (the plane's, its own lean, or custom). Untick it to keep
  it flat; it then waits so the head never hits a taller neighbour.
- **Filament per part** (2+ filaments): pick one in the part's list and add a modifier in that filament inside the
  part (Orca prints a filament only where the object has a region of it). Fewest changes: one plane through
  the whole object.
- **Save** stores the planes in the process preset and project, by object name; with the mode Off it switches to
  Tilted layers. Planes follow a turn about Z; a resized, tipped or mirrored object prints without them (warned).

## Per-object settings

**In the plugin window**: switch **Global / Object** at the top to **Object**, pick the object, change its mode or
settings and press **Save**. Only what you change becomes its own; the rest follows Global (the print head and
limits are always global). **Reset to global** clears it. Settings are kept by object name.

**With `np:` modifiers** (they win over the window's settings): add a modifier to the object (right click →
*Add modifier*) and rename it:

| Name | Effect |
|---|---|
| `np:off` | no non-planar processing |
| `np:curved_tops shells=4 max_angle=30` | curved tops, with overrides |
| `np:tilted angle=20 dir=90` | tilted layers |
| `np:conical angle=15 inward` | conical layers |
| `np:conformal max_angle=20` | conformal layers |
| `np:cut` | a cut plane: a thin box whose thinnest axis is the plane's normal; its shadow bounds the cut |
| `np:block` / `np:enforce` | no curved tops inside / curved tops only inside the modifier's shadow |

## Supports

- With tilted layers Orca plans supports on the part's **real shape**, not on the tilted layers drawn flat.
- With cut planes the supports print **flat**, at Orca's heights, each piece just before the tilted layers
  reach it, at Orca's speed for it.
- The plugin leaves out support that would land inside the part, under the bed, on a cut plane's gap, or
  hold nothing up.
- **Tree supports** with cut planes are planned like ordinary trees. They print flat under the planes and in
  the tilted layers above them, a whole branch section at a time.
- Any support that would still start in the air gets a column under it, and the plugin says how much is
  left in the air.
- Orca runs no plugin step when only support settings change: slice the object again after changing them.

### Several filaments and nozzles

<details>
<summary>Which filament and nozzle each feature prints with</summary>

- **The plugin's own layers print in the filament Orca would use there**: curved top shells in the *Top surface*
  filament, and a top in two colours (a part, a modifier or painted) in both, cut where the colours meet. Curved
  bottoms, bridges, arcs and waves print in their part's own.
- **Nozzle sizes** (0.4 + 0.6 mm on one printer): line widths, layer checks, retraction, lift, speed and flow limits
  are those of the nozzle that prints the feature.
- Where Orca loads no such filament in time, the plugin prints with the one loaded and says so.

</details>

### Support interface in another filament

<details>
<summary>How the plugin adds filament changes, per printer type</summary>

- Each support piece prints in the filament Orca planned it in (for example a PETG interface under PLA).
- When Orca's section of that filament comes too late for the tilted layers, the plugin adds **its own
  filament change**: a copy of Orca's change (cut, load, purge), Orca's purge and priming on the **prime
  tower**, the interface, and the change back. Orca's own change that now prints nothing is left out, so
  there is one change, not two.
- If the prime tower can't be used (Orca builds it on after that layer, or something tall stands near it),
  the change purges everything into the chute instead (Orca's purge plus its tower share, 20 % more).
- **Toolchangers** (Snapmaker U1, Prusa XL, IDEX): the same, with a copy of Orca's tool change: over everything
  printed, the waiting nozzle heated first, its filament pushed back at its first line (on the prime tower, or a
  thin wipe on it, when there is one). Not where the printer's change G-code drives into the dock itself.
- **H2D (two nozzles):** the plugin adds no filament changes of its own (Orca heats the other nozzle around
  its own changes). A piece Orca has no section of its filament for in time prints with the filament loaded,
  and the plugin says so.
- **Other printers with one nozzle and several filaments** (Prusa MMU...): pieces go in Orca's own sections of their
  filament; the plugin adds no filament changes there.

</details>

## Printers

<details>
<summary>Checked printers, nozzles and what to know on each</summary>

- **Checked in OrcaSlicer 2.5.1** (G-code, on a part with cut planes, supports and an interface in another
  filament): Bambu Lab A1, A1 mini, P1S, X1 Carbon, H2S, P2S, H2D, and a generic Klipper printer. Printed:
  the A1.
- **Checked in OrcaSlicer 2.5.3** (A1): the same G-code as 2.5.1 for waves, curved bottoms, catenary bridges, a
  cut plane and the interface in another filament. Prusa MK4S, Voron 2.4 350 and Creality K1C with their stock
  profiles (a cut plane, top waves, curved tops, a catenary bridge; exported G-code): every part reshaped, no
  move into printed plastic, Klipper's `PRINT_START` / `EXCLUDE_OBJECT` and Prusa's `M486` kept.
- **Several nozzles** (stock profiles in OrcaSlicer 2.5.3; the G-code is checked, not yet printed on these; enter your
  print head on the *Print head* tab, the standard one is the A1's):

  | Printer | Checked |
  |---|---|
  | **Snapmaker U1** (0.4 and 0.4 + 0.6 mm) | Conical, tilted with the support interface in filament 2 (with and without a prime tower), two-colour curved tops and conformal, curved bottoms, arcs and waves |
  | **Prusa XL** (5 tools) | Tilted with the support interface in filament 2, without a prime tower |
  | **RatRig V-Core 4 IDEX 300** | Tilted with the support interface in filament 2 (with and without a prime tower) |
  | **Bambu Lab H2D** | Tilted, two-colour curved tops, arcs |

  On each: no move into printed plastic, every change over the print, each nozzle at its own temperature, no filament
  lost or missing on any tool.
- **Nozzles** (OrcaSlicer 2.5.3, A1 with the 0.2, 0.4, 0.6 and 0.8 mm nozzles and Bambu's standard process for
  each): the whole test kit slices on every one, with no move into printed plastic. On the 0.2 mm nozzle the
  thicker tilted layers often reach the filament's flow limit and the plugin slows those moves (it says how many).
  With supports on the 0.8 mm nozzle Orca stops at "Organic support tree tip diameter must not be smaller than
  support material extrusion width": set *Support → Tip diameter* to 1 mm (Orca's own check).
- Orca's own checks you may meet on P1, X1 and H2 printers (not the plugin's):
  - PLA with PETG: turn on *Preferences → high/low temperature mixed printing*.
  - "Prime tower is too close to an exclusion area": drag the tower to a free spot on the plate.
  - PETG on the Cool Plate is refused: choose another plate.
- **Other printers:** your printer's own macros and pauses (Klipper's timelapse, `PAUSE`, `M600`...) move
  the nozzle by paths the plugin can't see, so it lifts over everything printed before them. A macro that
  doesn't bring the nozzle back to where it was isn't safe with non-planar layers.
- **Linux:** OrcaSlicer 2.5.3 can close while exporting (seen twice here, before the plugin's step had started): for
  post-processing it writes its settings into environment variables while its window reads them. Export again.
  If it closes on Windows, please open an issue with Orca's log (*Help → Show Configuration Folder*, `log`).

</details>

## Checking the result

- **Bambu Lab printer profiles**: Orca's own preview shows the non-planar result (its statistics and filament
  change count are those of the flat plan).
- **Other printers**: Orca's preview shows the flat plan; open the exported file in
  [`viewer/gcode-viewer.html`](viewer/gcode-viewer.html) (download it and open it in a browser; works offline).
- [`test-kit/`](test-kit/): twenty-six small test parts, from safest to boldest, with the settings to use and
  what to look for.

## Limits

- 3-axis printers only.
- Stock Orca makes layers only up to the part's real height, so tilted layers come out thicker (up to 4x).
  The plugin tells you which layer height gives tilted layers of the height you want.
- *Label objects* must be on (Others → G-code output).
- Objects that share a name are told apart by size and place; if that fails the export stops and asks you to
  rename them.
- Tilted, conical and conformal layers keep parts, modifiers and painted colours to about 0.3 mm.
  Interlocking beams are not rebuilt.
- Time estimates are those of the flat plan.
- No part fan? Thick tilted layers sag on overhangs: print them slower.
- Strength: curved layers improve the surface and save support, not strength (a 2025 study found planar domes
  16–24 % stiffer).
- Nozzle tip: a sharper tip (0.6 mm flat instead of 1 mm) cut surface defects most in a 2024 Cambridge study; set
  *Nozzle tip diameter* to yours.

## Source

The plugin file is the package in [`source/`](source/) bundled into one file, with every module kept as readable
text inside it. To build it yourself (Python 3.12+, nothing else needed):

```
cd source
python3 build_plugin.py        # writes source/dist/nonplanar_orca_plugin.py
```

The result is the same file, byte for byte, as `nonplanar_orca_plugin.py` here.

## Reporting a problem

Open an issue with: the exported G-code, screenshots of the plugin's message and of the Preview, photos of the
print with light from the side, the plugin's settings (a screenshot of each tab) and Orca's log (*Help → Show
Configuration Folder → log*, the newest `python_*.log`).

## Credits

Ideas from [PancakeSlicer](https://github.com/ZimengXiong/PancakeSlicer) (curved bottom shells, curved
bridges, wave overhangs), Steven McCulloch's arc overhangs, Janis A. Andersons' wave overhangs and [Unlayered Slicer](https://github.com/Unlayered3D/Unlayered-Slicer) (tilted layers above cut planes,
the print head measured as one clearance angle per side), both AGPL-3.0. The code here is our own; a line-by-line
comparison with both found no copied code. The settings page and the Cut planes tool use OrcaSlicer's own section
icons and colours (AGPL-3.0), so they look like Orca's panels.

## Authors

**AnteDfff5**, with Claude as co-author.

## License

GNU Affero General Public License v3.0 or later (see [LICENSE](LICENSE)).
