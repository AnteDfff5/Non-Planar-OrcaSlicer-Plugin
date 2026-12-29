# Test kit

Twenty-six small parts: seven features, safest to boldest, a slope ladder for checking your clearance numbers,
three parts for the extras under **Flat + extras** (see *The extras* below), and two more test
prints, the upside-down L and the wavy plate. New since 0.1.0 (all printed on the A1): the bell (`14-bell.stl`, spherical
layers), the cup (`15-cup.stl`, helical walls) and the closing ring (`16-closing-ring.stl`, conical inward), plus three
vases (`17`-`19`, *The vases* below) and seven overhang parts (`20`-`26`, *The Overhangs mode* below).
Every test below was sliced in real OrcaSlicer (nightly, *Bambu Lab A1 0.4
nozzle*, *0.20mm Standard @BBL A1*) with the settings given and the clearance
numbers below, and the G-code checked. No head collision was reported.

The parts are built in code (in the development repository).

## Your clearance numbers

Measured on an A1, with two different heads: use the column for yours. Measure yours as below and use your
own numbers if they're smaller.

**The tests below assume the modified head** (part fan, ducts and silicone sock removed, the 45° numbers). With
the stock head only test 1 and the extras E1–E5 work: the head check keeps the rest flat or warns.

| Setting (Print head) | **Modified A1**: part fan, ducts and silicone sock removed | **Stock A1**: fan, ducts and sock fitted |
|---|---|---|
| +X side (right) | 45° | 10° or less |
| −X side (left) | 45° | 10° or less |
| +Y side (back) | 38° | 8° or less |
| −Y side (front) | 45° | 10° or less |
| Hotend envelope radius | 60 mm | 60 mm |
| Nozzle length below the heater | 4.8 mm (Bambu: 4.76) | 4.8 mm |
| Gantry height above nozzle | 25 mm (Bambu's value) | 25 mm |
| Warn above tilt (Advanced) | 25° | 25° |
| Max print height (Advanced) | 250 mm | 250 mm |

With the fan and sock removed the check allows slopes of about 44° to the sides and front, 37° to the back
and 31° on the diagonals; with the stock head about 9° to the sides and front, 7° to the back and 5.5° on the
diagonals (gentle curved tops only).

### Measuring them

You need about 10 minutes, with the printer off and the nozzle cold, plus a
ruler or calipers. A phone with a level app is optional.

1. **Nozzle length below the heater**: from the nozzle tip up to the bottom of the silicone sock.
2. **Side angles**: on each side (right, left, back, front), find the lowest part that sticks out: the sock edge, a cover, a screw head, a cable clip. Measure
   - **out**: horizontal distance from the centre of the nozzle tip to the outer edge of that part;
   - **up**: height of the bottom of that part above the nozzle tip.

   The angle is tan⁻¹(up ÷ out). For example, 6.5 up and 9 out gives 35.8°.
   Check two or three parts per side, near and far, and use the **smallest**
   angle, rounded down. With a level app instead: put one end of a straight
   ruler on the nozzle tip, tilt it up towards that side until it touches the
   head, and read the ruler's angle from horizontal.
3. **Gantry height**: from the nozzle tip up to the underside of the X gantry (the beam the toolhead runs on).
4. **Envelope radius**: the distance from the nozzle tip to the farthest point of the toolhead. 60 mm is fine.

Enter them under **Print head** (open *One angle per side* for the four sides) and save. The line under
the fields shows what the check will use: about 1.5° under each angle (1° safety plus the model's steps),
and less on the diagonals, where the pyramid's corners reach furthest.

### Checking them on the printer: `08-slope-ladder.stl`

Four ramps at 25°, 30°, 35° and 40°, each rising towards +X (right), 25 mm apart.

1. Layers tab: **Curved tops**, *Steepest top shell* `40`. Slice.
2. The plugin curves only the ramps the head can follow in that direction; the steeper ones stay planar
   (stair steps). Check the Preview.
3. Print it and look at the curved ramp, and the side and top of every ramp,
   for scuffs or a shiny, smeared strip where the hotend touched.
4. That tests the head's right side. To test the others, rotate the part
   on the plate about Z before slicing:
   - 180° tests the left side;
   - +90° tests the back;
   - −90° tests the front.

Clean ramps mean the numbers are safe. Scuffs on a ramp the plugin curved mean
an angle is too large: lower that side's angle and tell me.

## Once, before the first test

1. Install the latest `nonplanar_orca_plugin.py` (Plugins → Install local plugin).
   Installing over an older version leaves it *Inactive*: tick it again in the
   Plugins dialog. On the first slice Orca asks whether the plugin may use
   *open* (it reads and rewrites the G-code): answer **Yes**. It may ask a few
   times after an update.
2. Printer *Bambu Lab A1 0.4 nozzle*, process *0.20mm Standard @BBL A1*, slicing pipeline plugin *Non-planar*.
3. Press **Space**, run **Non-planar settings** (it docks beside the plate), and open **Print head**.
   - Open *One angle per side* and enter the four angles from the column for **your** head (modified or stock).
   - *Envelope radius* `60`, *Nozzle length* `4.8`, *Gantry height* `25`, *Head check* **Warn**.
   - **Advanced** tab: *Warn above tilt* `25` (above about 30° the A1 nozzle's flat tip gets close to the
     material; 25° leaves a margin), *Max print height* `250`.
   - Save.
4. With no part-cooling fan, PLA overhangs and small layers need time to cool.
   In the filament settings (Cooling), turn on *slow printing down for better
   layer cooling* with a layer time of about 12 s. PETG copes better without a fan.
5. Import each file **without rotating it**: the directions below assume the orientation it loads in.

Bambu profiles show the non-planar result in Orca's **Preview** right after slicing.
Look at it before every print.

Settings saved in the docked **Non-planar settings** panel and planes saved in
the **Cut planes** tool go into the process preset, so **Slice plate** lights
up and slices again. Settings saved in **Plugins → Config** don't make Orca
slice again; after those, change any Orca setting and back.

## The tests

| # | File | Settings | What it shows |
|---|---|---|---|
| 1 | `07-wave-coaster.stl` | Layers tab: **Flat + extras**. Extras: **Waves** → *Top shells*, *Ripple*, height `0.4`, wavelength `12`. | Ripples in the top surface, only half a layer high, so very little can go wrong. |
| 2 | `01-ramp-15deg.stl` | Layers: **Curved tops** (defaults: 3 shells, up to 25°). | A 15° slope printed smooth instead of in stair steps. |
| 3 | `02-dome.stl` | Layers: **Curved tops** (defaults). Where the head clears less than the dome's slope (on the diagonals), the plugin says *curved up to N deg instead* and lowers the limit by itself. | A smooth dome; the top shell is one spiral. |
| 4 | `06-mushroom.stl` | Layers: **Conical**, *Layer slope* `15`, *Outward (mushroom)*, *Layers start at* `1`. | The 40° cap printed on cone-shaped layers, so it overhangs only 25°. |
| 5 | `03-bracket-45deg.stl` | Mode doesn't matter. **Cut planes tool** (Space → "Cut planes", then OK): pick the object, **Add plane**: height `8`, tilt `20`, dial pointing at the arm (0°, +X). Under *Move the plane's centre* set X to `−3` so the plane passes through the inner corner. The panel should say the layers are *1.59× thicker*, with no red warning. Save, slice. Orca warns about a "floating cantilever": that's its planar check, ignore it. | A 45° overhang (an L with a sloped underside) printed on 20° tilted layers. |
| 6 | `05-leaning-column.stl` | **Cut planes tool**: **Find leaning branches** (it places a 25° plane at about 8 mm). Save, slice. | Automatic cut for a column leaning 30°. |
| 7 | `04-y-branches.stl` | **Cut planes tool**: **Add plane**: height `11`, tilt `0`. Two parts appear. Set both to **Follow its lean** (25°, limited by the max tilt). Save, slice. | Two branches leaning apart, each printed along its own lean. |
| 8 | `12-upside-down-l.stl` (30 × 15 × 30 mm, arm towards +X, underside at 15 mm) | Layers: **Tilted layers**. **Cut planes tool**: **Add plane**, *Move Z* `12`, *φ* `+20` (tilting towards the arm). **Support** on (*Normal* or *Tree*). Optional: *Support/raft interface* filament 2 and the prime tower on. | The arm on tilted layers over flat support; with filament 2, one filament change pair, primed on the tower. |
| 9 | `13-wavy-plate.stl` (50 mm round, waves up to 2.5 mm, about 38°) | Layers: **Conformal**, *Steepest layer slope* `25`. | Layers morph into the wavy top; where it is steeper than 25° they end in steps, and the plugin says so. |
| 10 | `16-closing-ring.stl` (50 mm round, 40 mm high: a 20 mm cylinder, then a ring whose 3 mm wall closes in 55° from 26 mm up) | Layers: **Conical**, *Layer slope* `20`, *Outward (mushroom)* **off** (inward), the rest default. No support. | A negative overhang: the inside of the ring faces down into the hollow, 55° from vertical. The bowl-shaped layers ramp in while the cylinder prints and lean the full 20° from about 25 mm, so the inside overhangs only 35° to them. The cylinder's top, the hollow's floor, comes out in steps (it is flat, the layers are bowls); you see it only through the opening. Without the cylinder the cones would reach 20° only above the overhang, and the plugin says so. |

For tests 5–7, objects with saved planes print in segments whatever mode is
chosen in the Layers tab. If the part is turned on the plate after you place
the planes (Arrange may do it), the planes turn with it. The directions in the
table are for the part as it loads.

## The extras (Flat + extras)

Layers tab: **Flat + extras**, then turn on one extra at a time in the *Extras* cards below the mode cards and
press **Save**. Each file below shows one extra; leave the others off so you can tell what changed. These parts
are new and haven't been sliced in real Orca yet.

| # | File | Orca settings | Extras settings | What to look for |
|---|---|---|---|---|
| E1 | `07-wave-coaster.stl` (60 × 60 × 3 mm) | as it is | **Waves**: *Where* `Top shells`, *Pattern* `Ripple`, *Height* `0.1`, *Wavelength* `12` | A rippled top surface; the waves stay within half a layer. |
| E2 | `10-wave-block.stl` (40 × 40 × 20 mm block) | *Sparse infill density* 15 % or more | **Waves**: *Where* `Sparse infill`, *Pattern* `Waves`, *Height* `0.1`, *Wavelength* `20` | In Preview (*Line type*, only *Sparse infill* shown) the infill lines go up and down a little, so layers lock into each other. The outside looks normal. |
| E3 | `10-wave-block.stl` again | as it is | **Waves**: *Where* `Whole object`, *Pattern* `Waves`, *Height* `1`, *Wavelength* `30`, *Layers start at* `2` | Every layer above 2 mm waves, including the top; the sides show the waves as a wavy layer pattern. |
| E4 | `09-vault-curved-bottom.stl` (60 × 20 × 14 mm: two legs and a slab whose underside arches up 1.5 mm, about 8° at the legs) | **Support** on (*Normal* or *Tree*), threshold 30° | **Curved bottoms**: *Curved bottom shells* `Automatic` (or `2`), *Steepest bottom shell* `10` | Under the arch, the first layers on the support follow its curve instead of flat stair steps: one curved piece on one curved interface layer (the plugin's note: "one curved piece"); the legs' and slab's layers next to and over it print right after it, flat. Look at the underside after removing the support: smooth, not stepped, and no seam across it. |
| E5 | `11-bridge-span.stl` (two pillars, a 30 mm bridge 12 mm up) | **Support off** | **Catenary bridges**: on, *Sag* `0.0125`, *Shortest bridge* `4` | The bridge lines dip slightly in the middle (about 0.4 mm over 30 mm) instead of being flat, anchored on the pillars; the layer above gets a little more plastic over the dip. |
| E6 | `15-cup.stl` (50 mm round, 40 mm high, 1.6 mm wall on a 1.6 mm bottom) | *Sparse infill density* 0 %, *Wall loops* 2, *Seam position* Aligned | Mode **Helical**, *Walls that spiral* `All walls (hollow parts)` | No seam line outside or inside: the outer walls and the outline's inner wall rise continuously, one layer per loop. The hole's inner wall, which runs the other way round right beside them, stays flat; the plugin says how many loops. The bottom and the last 1 mm of the rim (the bottom and top shell layers) stay flat. |

## The vases

Three hollow vases, one for each way the plugin changes a round part. They are new: sliced on the stand-in and
in real Orca 2.5.3 (A1), no digs or ploughs beyond Orca's own start line; printed on the A1. **Support off** for
all three.

| # | File | Orca settings | Plugin settings | What to look for |
|---|---|---|---|---|
| V1 | `17-vase-bulb.stl` (62 mm belly, 80 mm high, 1.6 mm wall, rim flaring out a little) | *Sparse infill density* 0 %, *Wall loops* 2, *Seam position* Aligned | Layers: **Helical**, *Walls that spiral*: **All walls** | No seam line outside or in; every slope is gentle, so the layers stay flat. A few wall loops stay flat (about 2 % of the wall moves): the plugin says how many. |
| V2 | `18-vase-bottle.stl` (52 mm body, a shoulder that closes in 55° from vertical to a 20 mm neck, 71 mm high, 3 mm wall) | defaults | Layers: **Conical**, *Layer slope* `20`, *Outward (mushroom)* **off** | The shoulder prints without support on layers that lean in with it. The plugin warns that the head hits from 13 mm up with the **stock** A1 head; enter your own (fan removed) on the Print head tab first. |
| V3 | `19-vase-scallop.stl` (tulip vase, 5 scallops round a 4 mm rim, up to about 20° slope) | defaults | Layers: **Curved tops** (defaults) | Each scallop's rim printed as one smooth curved top instead of steps. Also in **Helical** (*Single wall*): all five scallops print, from 54 mm up in flat layers with a lift between them. |

## The Overhangs mode

Layers tab: **Overhangs**, **Support off** (with Support on, Orca's support holds the overhangs and the plugin
leaves them alone). Each part is a post with a 3 mm flange on top, so the flange's first layer hangs over air and
the plugin prints it itself, slowly, line after line, in the same layer. Run each part twice, **Arcs** then
**Waves**, and compare the underside. The plugin turns the part fan to full for the hanging lines (*Part fan*,
100 %) and back to Orca's after them, travels between them at 40 mm/s, and prints the layers up to 3 mm over them at
most 10 mm/s with the fan at 10 %, so they don't curl as they cool. If lines droop, lower *Speed* (2 mm/s by
default; 4-5 is worth trying once 2 works). With no part fan (the A1 with its fan removed), the lines cool only with
time: try *Speed* 1-1.5. A preset saved before 15 Dec keeps *Layers above: part fan* at Orca's (-1): set it to 10.
Printed so far: O4 (the hook) with arcs, before the fan and the layers above changed. With *Flow of hanging lines*
Layer the lines did not stick to each other; with Round (the standard now) they held, but the edge loop stood off
them along the L's inner edge (fixed since: R101) and the free end curled. The
others are sliced on the stand-in and in real Orca 2.5.3, and printed on the A1.

| # | File | Overhang | Arcs start points | What to look for |
|---|---|---|---|---|
| O1 | `20-overhang-round-cap.stl` (post 12 mm round, cap 32 mm round) | a ring 10 mm wide all round | 8 | Arcs: circles round the points, joining where they meet; a small new arc in each cusp between them. Waves: concentric rings. |
| O2 | `21-overhang-long-shelf.stl` (wall 50 × 6 mm, shelf 12 mm out along one side) | a bar 50 mm long, 12 mm out | 9 | The long edge needs several start points; a single one would have to reach 25 mm sideways. Small arcs fill the pockets between the big ones. |
| O3 | `22-overhang-flag.stl` (post 10 mm square, triangular flag 22 mm out) | a triangle narrowing to a point | 2 | Arcs from the middle of the flag's base, then a second start point on their front for the tip; the point itself may be thin. |
| O4 | `23-overhang-hook.stl` (post 10 mm square, an arm 20 mm out, then a hook 20 mm along) | an L | 3 | Arcs from the base, then new start points on the front in the elbow and up the hook. |
| O5 | `24-overhang-collar.stl` (tube 14 mm round, bore 8 mm, flange 44 mm round) | a ring 15 mm wide round a tube | 22 (23 on the stand-in) | Start points spread round the tube; the bore stays open. |

**The Curved layers style** (*Overhangs*, style **Curved layers**, **Support off**). It bends only the skin under overhangs flatter
than flat layers print: more than about 45° from upright on 0.2 mm layers. The leaning column (05, 35°) and the mushroom (06, 40°)
print in flat layers already, so it changes nothing on them (it says so). The level flanges above (O1-O5, held at one side) get the
full bend (40°; a level span held at two sides is a bridge, left to Orca). These two have a *sloped* underside, the case it is
for: the skin under it is printed in layers bent down to the free edge, so each line rests on about half of the one before. Part fan on full; *Curved layers: speed*
(Overhangs page) is 10 mm/s by default, lower it if they droop. Sliced on the stand-in and in real Orca 2.5.3, and printed on the A1.

| # | File | Overhang | What the plugin says (stand-in) | What to look for |
|---|---|---|---|---|
| C1 | `25-overhang-curved-cap.stl` (stem 12 mm round, cap flaring 65° from upright out to 36 mm round, 4 mm of cap on top, 17.6 mm high) | a cone-shaped underside rising 25° from level, 12 mm wide all round | 1 shallow overhang, lean up to 28° | The underside as one smooth skin, each ring resting on the one inside it; compare with mode **Off** and support off (Orca's flat layers hang each ring on air). |
| C2 | `26-overhang-curved-shelf.stl` (post 10 mm, shelf 12 mm out and 15 mm deep, underside rising 20°, 17.4 mm high) | a sloped underside, 12 mm out along 15 mm | 1 shallow overhang, lean up to 32° | The same on a straight edge; the corners show where the skin meets the flat layers beside it. Try rise 12° and 30° too (a builder argument in `tests/parts.py`, not a kit file). |

**Arc settings to try** (Overhangs page, Arcs style; part O2, the long shelf; start points in real Orca 2.5.3, printed on the A1):
*Arcs: small arcs (%)* 0 / 100 / 250 gives 3 / 9 / 61 start points; *Arcs: size (mm)* 8 at 100 % gives 12 (automatic: 9).
Print the same shelf three times with one setting changed to compare how the lines set and how the layers over them look. 100 % and
automatic size are the standard until a print shows better (also try *Arcs: start inside the edge* 3 and, with the Waves style on the flag O3, *denser lines at sharp corners* 3); *Line spacing* 0 is 0.37 mm with the A1's 0.42 mm walls (0.28-0.30 denser, up to 0.40 faster: the hanging bead is 0.44 mm across, and lines further apart than that no longer touch).

For E4 and E5, a print matters more than the Preview: send a photo of the underside of the arch and of the
bridge, with light from the side.

## What to send back

For each test:

1. **Preview screenshot.** In Orca's Preview, a side view of the part with the
   layer slider in the middle of the non-planar part. Colour by *Line type*.
2. **The plugin's message.** Orca shows it as a notification after slicing, e.g.
   *non-planar: 2970 moves remapped…*. A screenshot is fine.
3. **Photos of the print.**
   - The non-planar surface with light from the side, so steps or ripples show.
   - For tests 4–7, the underside of the overhang.
4. **Anything odd.** Nozzle scuffs, gouges, stringing, or a part knocked loose.
   Also any error text from Orca.

For the clearance check, also send:
- your measured numbers;
- a front and a side photo of the toolhead with a ruler held next to the nozzle tip;
- a screenshot of the Print head tab.

## While printing

- Watch the first non-planar layers of each new test (for tests 5–7, the layers
  just above the cut). Be ready to pause or stop on the printer.
- A tilted layer starts and ends higher than flat layers. If the nozzle drags
  over the part, stop and send a photo.
- The A1 moves the bed in Y. Keep the plate clear of other objects around the test part.
