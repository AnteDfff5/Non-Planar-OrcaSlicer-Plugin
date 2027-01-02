# Non-planar OrcaSlicer plugin

Non-planar printing for **stock OrcaSlicer 2.5.1 or newer**, as a slicing-pipeline plugin: no forked slicer.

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
<td width="50%" valign="top"><img src="images/flat-extras.gif" alt="Orca preview: a bridge with an arched underside growing on support, with one curved interface layer between them"><br><b>Flat + extras</b><br>A flat print with a curved underside, on support with a curved interface layer. Also waves and catenary bridges.</td>
</tr>
</table>

**By group** (prototype) prints a plate group after group (by color, by shape or your own groups), so several colours need
only a few filament changes: see [By group](#by-group-prototype). [How it differs from Orca's *By object*](#by-group-or-orcas-by-object).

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

1. OrcaSlicer **2.5.1 or newer**, in **Advanced** mode.
2. Download [`nonplanar_orca_plugin.py`](nonplanar_orca_plugin.py) (on GitHub: *Download raw file*).
3. **Plugins → Install local plugin**, pick the file. Orca installs `numpy` and `shapely` for it and asks
   once whether the plugin may start threads (for its notifications) and read Orca's own folder of sliced files (for the
   *Non-planar preview* tab; it only reads there): answer Yes. No stops the plugin from loading.
4. Orca runs the plugin only when it is selected under **Process → Others → Slicing pipeline plugin** (shown
   in **Advanced** mode). Saving in the plugin's windows selects it for you; when it isn't selected, both
   windows show a red banner with a **Select it** button.
5. Press **Space** and run **Non-planar settings**: the settings dock beside the plate, on five tabs:
   **Layers** (the mode; the extras show under *Flat + extras*), **Cut planes** (the Cut planes tool itself, with an
   explanation of cut planes and `np:` modifiers above it), **By group**, **Print head** and **Advanced**.

**Updating** (the same on Windows, macOS and Linux):

1. Download the new `nonplanar_orca_plugin.py` (on GitHub: *Download raw file*, not *Save link as*).
2. **Plugins → Install plugin ▾ → Install local plugin**, pick the file.
3. Orca asks *Plugin "Non-planar" is already installed*: click **Overwrite** (Cancel is the default button,
   so pressing Enter keeps the old one).
4. **Orca switches the plugin off after overwriting**: tick **Activate** in the Plugins list again, and answer
   **Yes** when it asks for the plugin's permissions (threads, and reading Orca's sliced files; No stops it loading).
5. Open *Non-planar settings*: the end of the *Advanced* tab shows the build (e.g. `Version 0.1.6 · build b5fe535`), so you
   can see that the new one is running.

## Quick start

<img src="images/settings-window.jpg" width="720" alt="The Non-planar settings window docked in OrcaSlicer, Curved tops picked for a wavy plate">

1. **Measure your print head** (below) and enter it on the *Print head* tab, then press **Save**: the settings go
   into the process preset (and with the project); to keep them for new projects, save the preset in Orca.
   Until you do, the plugin uses the [numbers it has for your printer](#the-printer-you-picked-in-orca), which
   allow only gentle curved tops.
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
| **Helical** | vases, cups, round parts | No seam step. *Single wall* (default): Orca's Spiral vase, done by the plugin; where a rim splits into points (scallops, a crown) the spiral ends and every point still prints. Off: **woven walls**, every wall a spiral, the nozzle weaving in and out (*lane change*, *scarf seam*). Print the object alone (or By object). |
| **Overhangs** | shelves, flanges, caps over air, **no support** | *Arcs* grow from start points on the supported edge; *Waves* follow the edge; *Curved* bends the layers under a shallow underside. Lines print at 2 mm/s, Round flow; the layers above print slower and 20 °C cooler. Turn Support off. |
| **Flat + extras** | flat prints with extras | *Waves* (top or infill), *Curved bottoms* (need support; one curved piece on a curved interface layer), *Catenary bridges*, *Helical walls*. Also work with Curved tops. |

3. **Slice plate**. Warnings show in Orca's notification area: read them, they say what to change.
4. Look at the bent layers. On Bambu printers Orca's own *Preview* shows them; on every printer the
   **Non-planar preview** tab does, in Orca's top bar.

**Overhangs, compared:** the same cap with tree supports and in the Overhangs mode.

<img src="images/overhang-vs-supports.jpg" width="560" alt="With supports 4.3 g, 1.9 g of it support; Overhangs mode 2.7 g, no support">

**Z contouring** (tilted, conical, spherical, conformal): *Contour these layers* moves top points to the real top
within their layer; *Nozzle tip check* keeps the flat tip out of the line beside it (set *Nozzle tip diameter*,
about 1 mm on Bambu nozzles). Orca's own Z contouring works in every mode.

## Measuring your print head

<img src="images/print-head.gif" width="520" alt="Animation: the clearance cone of a stock A1 head, 9 degrees, and without part fan and ducts, 44 degrees">

A stock A1 head, then the same head without its part fan, ducts and silicone sock.

<img src="images/print-head-tab.jpg" width="400" alt="The Print head tab with the numbers for a Bambu Lab A1">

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

### The printer you picked in Orca

The *Print head* tab starts with numbers for the printer picked in Orca and says where they come from. Numbers you change
are kept for that printer only; pick another printer and its own come up. Nobody measured them on your printer: measure.

| Where the numbers come from | Printers |
|---|---|
| Measured by users on their printers; the window names who | none yet: [how to send yours](https://github.com/AnteDfff5/non-planar-orca-slicer-plugin/issues/4) |
| Stock A1 head, measured | Bambu Lab A1, A1 mini, A2L (the last two: the A1's numbers, not measured) |
| The maker's CAD of the head | Prusa MK3S, MK3.5, MK4, MK4S, MINI, CORE One, CORE One L, XL; Creality Ender-3, Ender-3 Pro, Ender-3 V2, Ender-5, CR-10; Sovol SV06, SV06 ACE, SV08; Voron 2.4, 0.1; RatRig V-Core 3, 4 |
| Users' CAD of the head | Creality Ender-3 V3, V3 KE, K1, K1 Max, K2; Anycubic Kobra 2, Kobra 3; Elegoo Centauri, Neptune 4; Flashforge Adventurer 5M; Qidi 3 series |
| Photos and the maker's clearances | Bambu Lab P1P, P1S, P2S, X1, X1 Carbon, X1E, H2S, H2D, H2C, X2D; Snapmaker U1 |
| An estimate from Orca's printer profile | every other printer |

Measured by users: each angle is measured twice and the lower one sent, with how far out and how high the first thing in the way
is; where two people measured one printer, the lower number of each side counts. (Rules by Augustuluss.)

Angles from drawings and photos are rounded down to half a degree and never over 15°. Most heads clear less than the A1's, so on other printers the
same part may now get a head warning it didn't get before. Much of the data was gathered by
[PancakeSlicer](https://github.com/ZimengXiong/PancakeSlicer), which names its sources one by one.

## Non-planar preview

<img src="images/non-planar-preview.jpg" width="720" alt="The Non-planar preview tab in OrcaSlicer: a bridge on curved support, colored by line type, with print time and notes">

A tab in Orca's top bar with the layers as they will print, on every printer. Orca's own *Preview* shows them only on Bambu
printers; on the others it stays flat until you export.

- Open it once, before or after slicing; from then on each slice shows there a few seconds after Orca is done. It shows
  the last slice of the plate you're on: after a change, slice again.
- Layer slider, *3D / Front / Side / Top*, colors by line type or by filament, the plugin's time, its warnings.
- It only looks: it changes neither the plate nor the exported file.
- Orca versions without tabs for plugins don't show it; everything else works.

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
- **Save** stores the planes in the process preset and project, for each object; with the mode Off it switches to
  Tilted layers. Planes follow a turn about Z; a resized, tipped or mirrored object prints without them (warned).

## Per-object settings

**In the plugin window**: switch **Global / Object** at the top to **Object**, pick the object, change its mode or
settings and press **Save**. Only what you change becomes its own; the rest follows Global (the print head and
limits are always global). **Reset to global** clears it.

- Objects that share a name have settings and cut planes each: "clip #1", "clip #2", with their X and Y. A new copy starts
  with what the others have, if they agree.
- Orca slices **exact copies** (copy, paste) once, so they print alike, and the plugin says so. To print one its own way,
  turn it a little in Orca: select it, **R**, 0.1° about Z.
- A part you delete and import again is a new part and follows Global. **Use them** brings the old settings back (its
  cut planes: in the Cut planes tool). Undo, copies and saved projects keep theirs.
- A part imported again from a **3MF** still gets them: Orca shows it to the plugin exactly like a reopened project.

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

## By group (prototype)

| The parts, in the order they print | The *By group* tab |
|:---:|:---:|
| <img src="images/by-group.gif" width="480" alt="Orca preview: eight parts in three colors, all teal parts printed first, then the orange ones, then the blue ones"> | <img src="images/by-group-tab.jpg" width="320" alt="The By group tab: Color, Shape or Manual, the plate in 3D and what prints when"> |

Two teal, three orange and three blue parts on one plate: Orca changes filament in every layer. *By group* prints
the teal ones first, then the orange ones, then the blue ones. It works with every mode, and with the mode Off.

- **Turn it on**: *By group* tab → *Print by group*, pick how to group, **Save**, **Slice plate**.
- **Pause after each group** (right under it): the printer stops when a group is finished, to take its parts off, look at them or
  change the spool, and goes on when you press Resume on it. It writes what Orca's *Add Pause* writes (the printer's own
  *Pause G-code*), with the filament pulled back and the nozzle above everything printed. No pause after the last group. Groups
  that take turns pause once all of a group is printed. Orca's layer slider doesn't mark these pauses: it only marks those added by
  hand. The message after slicing says how many there are.
- **Print all first layers first** (off): the first layer of every part goes on the bed before the first group goes on, group
  after group in the order of the list. You see at once whether everything sticks. With groups of different colors that is one more
  filament change for each group.
- **By object (Orca's own)**: Orca's *Print sequence*, switched here too, so it is there to compare. It prints one part after the other;
  everything else on the tab is gray then. On an A1 Orca asks about timelapse first: that question is Orca's.
- **Color**: parts of one filament. **Shape**: copies of one part, in whatever mode. **Manual**: click parts on the plate (drag a box with
  *Shift* held, double-click for every part of that name), then *Make group*.
- **The plate in 3D**, as in the *Cut planes* tool: drag to turn it, scroll to zoom, *3D / Front / Side / Top*.
- **Order**: the list prints from the top. The plugin puts the **best order** there by itself: the fewest filament changes and
  turns, light colors before dark ones, tall thin parts last. Every slice looks for it again, so a part you moved counts without
  another *Save*. The arrows set an order of your own, which stays until you press *Best order* or pick a way to group.
- **The first filament** (Bambu Lab, one nozzle): the start G-code loads the first group's filament, so the calibration line is in
  its color and no change is wasted. Filaments of different kinds start with Orca's pick, one change more.
- **Where to put the parts**: draws where the parts would have to stand for every group to print in one go, moving as few as
  it can, and lists the way (*32 mm left, 40 mm back*). Drag them in Orca; the tab follows. A plate full of low parts is
  sorted into rows, color by color. If it finds no room, it says which group to leave for another plate.
- **The bar under the plate** shows what prints when, from left to right: in the filaments' own colors when grouped by color,
  otherwise in the *Cut planes* colors; after a slice these are the file's own steps. Point at a piece to see its heights. The numbers at the parts are the
  filaments' as in Orca (*Color*), or each group's place in the order.
- **Colors inside a group** (*Shape*, *Manual*) print one after the other too, as far as the head clears.
- **Last slice**: each group's print time, grams and flushed filament, beside what Orca's order takes.
- **The head and the gantry are checked** with your measured head and the gantry of Orca's printer profile. A group prints
  in one go when they clear it; otherwise the groups **take turns in steps as tall as the head clears**, still with
  far fewer filament changes. The tab says which, and why. Room between the parts helps (stock A1: about 60 mm); parts
  taller than the gantry's height (A1: 25 mm) need rows of their own, front to back.
- **Low parts can fill the plate**: only the nozzle's tip gets beside them. Stock A1: up to 4.4 mm high, 6 mm apart (from the
  edge of a brim) is enough for each group to print in one go. *Nozzle length* on the *Print head* tab sets how high.
- **Tilted, conical, spherical and conformal layers, cut planes**: they come down beside what already stands higher, so the
  steeper they are, the more room the parts need. Too close, and the groups take turns in small steps; the tab says so.
- **Travels go round finished parts**, never over them; if there is no way round, above everything printed, with a note.
- **What it needs**: Print sequence *By layer*, *Label objects* on, no pause or custom G-code of your own at a layer, no draft
  shield.
- **Prime tower**: on Bambu Lab printers it is left out, and each filament change purges all its colors need out the back (or into the
  chute): 72 mm of filament or more. You can turn the tower off to use its place; turn it on again for prints without *By group*, Orca
  purges next to nothing without it. More purge: *Flushing volumes* in Orca. Other printers change filament on it (Snapmaker U1, Prusa
  XL, one-nozzle printers with a filament box): they get a **small tower** on the same spot, one layer per change, raised only
  where the parts beside it grow taller. A part in several filaments still prints as Orca sliced it there.
- **Supports and rafts** print in their own part's filament (with Orca's *Support filament* at *Default*; Orca itself uses
  whatever is loaded, which costs changes in every layer). A filament you choose for them stays.
- **Tall, thin parts** (over 40 mm and 5 times as high as their foot) shouldn't stand finished while the bed still moves under
  them (A1, Enders): the tab warns, and *Best order* prints them last.
- Timelapse pictures are left out: there is no layer of the whole plate to take them at.
- Orca's side panel and the suggested file name keep Orca's own time and filament changes; the message after slicing, the file and the
  printer have the real ones.
- Checked on G-code of real OrcaSlicer 2.5.3 to 2.5.5 (A1, P1S, H2S, Snapmaker U1, Prusa XL, Voron): watch the first print.

### By group or Orca's By object?

Orca can already print one part after the other: *Print sequence → By object*. By group takes that idea further, for plates with
several colors.

| | Orca's *By layer* | Orca's *By object* | *By group* |
|---|---|---|---|
| **Prints** | every part, layer by layer | one part from bottom to top, then the next | all parts of a group layer by layer, then the next group |
| **Order** | set by the layers | the object list, sorted by you | the fewest filament changes, found by itself; or your own |
| **Room between parts** (A1) | any | 73 mm; less if every part is under 4.76 mm high | about 60 mm to print each group in one go; less if the parts are low |
| **Parts too close** | no problem | Orca doesn't slice | the groups take turns, in steps as tall as the head clears |
| **Small parts** | cool while the others print | each prints alone: little time to cool | cool while the rest of their group prints |
| **All first layers first** | yes | – | *Print all first layers first* |
| **Pause to take parts off** | – | – | *Pause after each group* |
| **Where parts should stand** | – | Orca's *Arrange* spreads them out | *Where to put the parts* moves as few as it can |

Two plates in real OrcaSlicer 2.5.4, A1, parts 8 mm high:

| Filament changes | *By layer* | *By object* | *By group* |
|---|---|---|---|
| The eight parts in the picture above, three colors | 80 | not sliced: "too close to others" | 2 |
| Four parts in the corners, two colors, mixed in the list | 40 | 3 (1 with the list sorted by color) | 1 |

- **Take *By object*** when each part should be finished before the next one starts (if a print fails, the finished parts are good), or
  for one color with much room.
- **Take *By group*** for several colors, for more parts on the plate, and for small parts.
- Only one of them at a time: the *By group* tab has a check box for each, and *By object* there is Orca's own *Print sequence*.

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
- **Linux:** if a part comes out flat and slicing is suddenly much slower, Orca didn't finish loading the plugin (seen in a
  nightly of December 2026: its installer step can hang at the start). Close Orca and open it again.

</details>

## Checking the result

- **Bambu Lab printer profiles**: Orca's own preview shows the non-planar result (its statistics and filament
  change count are those of the flat plan).
- **Other printers**: Orca's own preview shows the flat plan. Use the [Non-planar preview](#non-planar-preview) tab, or open
  the exported file in [`viewer/gcode-viewer.html`](viewer/gcode-viewer.html) (download it and open it in a browser; works offline).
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
- Orca's preview adds up the print time from its flat layers. The plugin's message after slicing gives the real one, and
  the file and the printer's countdown follow it (an overhang printed as arcs can take an hour where Orca says 15 min).
- No part fan? Thick tilted layers sag on overhangs: print them slower.
- Strength: curved layers improve the surface and save support, not strength ([a 2025 study](https://link.springer.com/article/10.1007/s40964-025-01329-5) found planar domes
  16–24 % stiffer).
- Nozzle tip: a sharper tip (0.6 mm flat instead of 1 mm) cut surface defects most in [a 2024 Cambridge study](https://doi.org/10.1017/pds.2024.175); set
  *Nozzle tip diameter* to yours.

## Source

The plugin file is the package in [`source/`](source/) bundled into one file, with every module kept as readable
text inside it. To build it yourself (Python 3.12+, nothing else needed):

```
cd source
python3 build_plugin.py        # writes source/dist/nonplanar_orca_plugin.py
```

The result is the same file, byte for byte, as `nonplanar_orca_plugin.py` here.

## Helping

- **Your language:** the plugin's windows follow OrcaSlicer's language, and show English where nobody has translated them yet. One
  file per language: [how to translate](source/nonplanar_orca/lang/README.md).
- **Your print head:** numbers measured on a real printer are better than the ones from drawings:
  [issue 4](https://github.com/AnteDfff5/non-planar-orca-slicer-plugin/issues/4).

Who helps is named in the Credits and in the plugin.

## Reporting a problem

Open an issue with: the exported G-code, screenshots of the plugin's message and of the Preview, photos of the
print with light from the side, the plugin's settings (a screenshot of each tab) and Orca's log (*Help → Show
Configuration Folder → log*, the newest `python_*.log`).

## Credits

The code is our own; a line-by-line comparison with PancakeSlicer and Unlayered Slicer (both AGPL-3.0) found none of theirs.
Many of the ideas are other people's:

| What | Whose idea |
|---|---|
| Curved tops | [Ahlers and others](https://tams-www.informatik.uni-hamburg.de/publications/2019/case_ahlers_2019.pdf), University of Hamburg; fich-l's OrcaSlicer-Nonplanar |
| Cut planes with tilted layers above them, the print head as one clearance angle per side, tip lift on slopes | [Unlayered Slicer](https://github.com/Unlayered3D/Unlayered-Slicer) |
| Curved bottoms, catenary bridges, waves, curved overhangs, Conformal's morph into each top; the head shapes of many printers | [PancakeSlicer](https://github.com/ZimengXiong/PancakeSlicer) by Zimeng Xiong |
| Arc overhangs | [Steven McCulloch](https://github.com/stmcculloch/arc-overhang) |
| Slow, little cooled layers above arcs, start points set back | [Nicolai Wachenschwan](https://github.com/nicolai-wachenschwan/arc-overhang-prusaslicer-integration), [CNC Kitchen](https://github.com/CNCKitchen/arc-overhang) |
| Wave overhangs | [Janis A. Andersons](https://waveoverhangs.com/); in slicers by Steven McCulloch and [Dennis Klappe](https://github.com/dennisklappe/OrcaSlicer-WaveOverhangs) |
| Conical, spherical and helical layers | the [RotBot paper](https://www.mdpi.com/2076-3417/11/18/8760), [Rene K. Mueller](https://xyzdims.com/tag/tilted-slicing/), Yigit and Lazoglu |
| Z contouring | [Song, Ray, Sokolov and Lefebvre](https://arxiv.org/abs/1609.03032); [adob's BambuStudio-ZAA](https://github.com/adob/BambuStudio-ZAA), now in OrcaSlicer |
| Single wall, By object, the section icons and colors of the windows | [OrcaSlicer](https://github.com/OrcaSlicer/OrcaSlicer) (AGPL-3.0) |

And from people who use the plugin:

| Who | What |
|---|---|
| [Augustuluss](https://github.com/Augustuluss) | The windows in other languages ([issue 5](https://github.com/AnteDfff5/non-planar-orca-slicer-plugin/issues/5)) and print heads measured by users ([issue 4](https://github.com/AnteDfff5/non-planar-orca-slicer-plugin/issues/4)) |
| [Renato](https://github.com/renatodg45-spec) | The first report of a print with Klipper, on a CoreXY of their own ([issue 6](https://github.com/AnteDfff5/non-planar-orca-slicer-plugin/issues/6)) |
| [gmorenz](https://github.com/gmorenz) | Tried it on macOS and told us that it works ([issue 1](https://github.com/AnteDfff5/non-planar-orca-slicer-plugin/issues/1)) |

Did we use an idea of yours and not say so? Open an issue, please.

## Authors

**AnteDfff5**, with Claude as co-author.

## License

GNU Affero General Public License v3.0 or later (see [LICENSE](LICENSE)).
