# Changelog

## After 0.1.6 (2 Jan 2027)

In the plugin file of this page; the version number is still 0.1.6.

- **The plugin's windows can be shown in OrcaSlicer's language.** One file per language, English where a text isn't translated yet.
  The list of texts is ready: [how to translate](source/nonplanar_orca/lang/README.md). No language is in it yet, and the messages
  after slicing stay English for now. (Idea: Augustuluss, who offered Spanish.)
- **Print heads can be measured by users.** Such numbers go before the ones from drawings and photos, and the window names who measured
  them. None yet. (Idea and rules: Augustuluss.)
- Fixed: in a narrow window the last tabs (*Print head*, *Advanced*) were out of sight; they now go into a second row (R178).
- **Credits:** the README says which idea came from whom, and the *Advanced* tab names them.

## 0.1.6 (29 Dec 2026)

**29 Dec 2026**, checked by slicing in real OrcaSlicer 2.5.3 to 2.5.5 and on a stand-in for it:

- **New: By group** (prototype, its own tab): prints the plate group after group, by color, by shape or in groups you make. Eight parts
  in three colors take 2 filament changes instead of 80. It works with every mode and with the mode Off.
  - The head and the gantry are checked: groups too close together take turns in steps as tall as the head clears. Travels go
    round finished parts.
  - It finds the best order itself, shows the plate in 3D and what prints when, says where to put the parts so each group
    prints in one go, and lists each group's time, grams and flushed filament.
  - *Pause after each group*, *Print all first layers first* and *By object (Orca's own)*.
  - Bambu Lab printers: the prime tower is left out, each change purges all its two colors need out the back. Printers that change
    filament at the prime tower (Snapmaker U1, Prusa XL, one-nozzle printers) get a small one.
- **New look**, in Orca's own style: a search box (Ctrl+F), a dot and a reset arrow on every changed setting, *as Orca* and
  *automatic* beside 0 and -1, a colored outline on the modes other objects use, a warning where a mode is steeper than your head
  clears, cut planes as a list.
- **New: Non-planar preview**, a tab in Orca's top bar: the bent layers right after slicing, on every printer (Orca's own *Preview*
  shows them only on Bambu Lab's). Layer slider, colors by line type or filament, print time and warnings. It only reads Orca's
  sliced file, so Orca asks for one more permission when the plugin loads: answer Yes.
- **New: the head of your printer.** The *Print head* tab starts with numbers for the printer picked in Orca and says where they come
  from: 106 of Orca's 475 printers have data on their head, the rest get an estimate from their profile. Until now every printer
  got the A1's. Numbers you change are kept for each printer; numbers saved before still count.
- **New: print time and filament used are the real ones** (R139, R165, R173) in the G-code, the printer's countdown and the message after
  slicing. They were Orca's, from before the plugin's step: a part with arc overhangs said 15 min and took an hour. Orca's own
  side panel still shows its flat ones.
- **New: parts that share a name** have settings and cut planes each (R149): "clip #1", "clip #2", with their X and Y.
- **Better curved tops** (R134, R135, R136): the visible shell prints with Orca's *Top surface* acceleration, thick pieces keep to the
  filament's flow limit, and the walls under the shells stand on solid infill, not on sparse infill.

Fixed, any printer:

- **Copied and pasted parts** (R148): the copy of a part in tilted, conical, conformal, spherical or wavy layers came out wrong (a dome
  5.8 mm tall instead of 8.1).
- **One cut plane through the part's top** (R145): the flat layers beside the cut could be printed in the air above the part. If the
  preview shows lines over a part with one plane, update.
- **Cut planes of 30 to 45 deg with thin layers** (R144): the first two layers over the cut were up to 0.5 mm too high.
- **Helical, Single wall, on a rim that splits** (R125: scallops, crowns, notches): only one of its points printed, with a line across
  the opening. Every point prints now. Also: a tiny step in Orca's wall no longer breaks the outline (R126).
- **Helical, woven walls, on parts with two branches** of the same size (R146): lines were drawn through the air between them.
- **A part you delete and import again** follows Global (R127, R128, R129); it kept the old part's mode and cut planes, as did a part with
  the same name on another plate. *Use them* brings the old settings back.
- **Orca's *Flow ratio* and *Top surface flow ratio*** now count for curved tops and bottoms, arcs, waves and the plugin's support (R133).
- **The filament's flow limit** also holds for lines the plugin makes thicker: over curved bridges, in waves, in Helical walls (R138).
- **Curved tops on a square or many-sided sloped top** (R155) printed the top's rings round instead of along its sides.
- **Bodies that touch along an edge** (R142): some bent layers came out empty or with a hole filled in.
- **Curved bottoms, arcs and waves** (R141): a wall line could be drawn straight across the area left out for them (fuzzy walls).
- Several cut planes that meet: a corner printed twice, or the slice stopped with a geometry error (both very rare, R143). A
  rectangular cut plane turns with its object (R140). A tiny travel 0.17 mm into the last tilted layer (R132).
- **The window**: a number past its limit was saved by its first digits (200 became 20), 12,5 became 125, changes could get lost after a
  save Orca refused, a click right after using a box could do nothing (R150, R151, R152). *Restore defaults* keeps the parts'
  own settings and asks once more (R131). The Cut planes view shows large flat faces right (R153).
- Slicing is faster (R137), and on Windows the file keeps Orca's line ends and is about 3 % smaller (R130).

Fixed, some printers:

- **X1 and P1** (R177): the filament changes the plugin adds itself (cut planes, support interface) pushed their extra purge out over
  the back edge of the plate; now into the chute, as Orca does.
- **Several filaments on one nozzle, *Single extruder multi material* off, *Ooze prevention* on** (R174): the nozzle could be sent to 50 °C
  for the layers over an arc. Bambu Lab printers were never affected.

**Before 29 Dec 2026:**

- **Fixed** (R117): *Part fan* and *Layers above: part fan* (Overhangs) took only -1, 4, 9... and turned red on
  0, 50 or 100; they now take any whole percent.
- **Fixed** (R118): when the layers over an overhang reached the part's top, the part fan kept running after
  the print (Orca's fan-off at the end was held back). Checked in real Orca with several fan percentages.
- **Fixed** (R119): toolchangers (Snapmaker U1) and the H2D changed nozzles near the flat layer's height, under the
  top of a tilted part: the head could hit it. It now goes over everything printed before each tool change.
- **Fixed** (R120): *Layers above: nozzle cooler by* follows every nozzle of a toolchanger and leaves a parked
  nozzle's standby temperature alone; on the H2D, Orca's pre-heating is no longer taken for the print's temperature.

Several nozzles and filaments (22 Dec 2026), sliced in real OrcaSlicer 2.5.3 for the Snapmaker U1, Prusa XL, RatRig
IDEX, H2D and A1, not yet printed on the printers with several nozzles:

- **Curved tops in the right filament** (R121): the *Top surface* filament, and a two-colour top in both colours.
- **Tool changes on toolchangers** (R122: Snapmaker U1, Prusa XL, IDEX): support and support interface print in their
  own filament with tilted layers, as on Bambu printers; the plugin adds the changes Orca's plan lacks.
- **Each nozzle's own values** (R123): retraction, lift, speeds, flow limit and line widths of the nozzle and
  filament that print, also with 0.4 + 0.6 mm nozzles in one printer.
- **Fixed** (R124, any printer): after holding back a step down, the final G-code check lost track of the nozzle's
  height and could let a travel pass 0.2 mm through the print.

Polish (16 Dec 2026), stand-in checks (woven walls also in real Orca 2.5.3):

- **Woven walls**: *Spiral starts at* -1 now starts right above the bottom shells (the vase's flat floor). The
  seam is hidden like a scarf seam: where the path leaves or reaches the outer wall it stays on the outer wall's
  own spiral for the first or last third of the lane change and eases down over the rest, so the outer face is
  one unbroken spiral. *Lane change* is 6 mm by default (was 3; real Orca: 4 vs 12 mm give different G-code).
  Slicing is about 4 times faster (a bulb vase: 64 s to 16 s for the weave).
- **Overhangs**: the overhang's layer and the layers above print 20 C cooler (*Layers above: nozzle cooler by*,
  M104 down and Orca's temperature back after them; the wave-overhang authors print PLA hanging lines at
  170-180 C), and the hanging lines keep Orca's part fan (*Part fan* -1, was 100: printed arcs warped less).
- **Smaller vase files**: the walls' arcs become lines that stray at most 0.0125 mm (Orca's arc fitting), not
  every 0.5 mm: a woven bulb vase 477k G-code lines to 206k.
- **Woven walls: scarf seam** (on by default) can be turned off: the lane changes then cross straight.
- **Arcs leave no hole at their first start point** (R116): the first circle is half a spacing out (was 1.5).
- **Conical**: *Layer slope* 0 (standard) is what the print head clears, as Spherical's steepest slope.
- **Uniform setting names**: every bent mode has *Layers start at (mm)*; Conical *Layer slope*, Tilted *Layer
  slope without planes*, Spherical and Conformal *Steepest layer slope*; Spherical's *Outward (mushroom, bell)*
  like Conical's *Outward*; Curved tops *Curved top shells*, *Steepest / Flattest top shell*, *Edge loops* (as
  Overhangs); Curved bottoms *Steepest bottom shell*; Overhangs *Smallest area* (as Curved tops and bottoms);
  Helical *Spiral starts at* / *Spiral stops below the top*; Contouring *(x height)* as *Thickest layer*.
  Saved presets keep their values (the keys did not change).

New, checked on the stand-in, by slicing in real OrcaSlicer 2.5.3 and printed on a Bambu Lab A1:

- **Spherical layers**, a new mode: dome-shaped layers (Dome) for overhangs growing outwards, bowl-shaped (Bowl)
  for domes closing over a cavity. The sphere fits the part's top by default; beyond the steepest slope (by
  default what the print head clears) the layers carry on as a cone.
- **Curved bottoms as whole pieces**: each curved underside is one curved piece when the nozzle reaches all of it
  under the heater block (the test kit's vault: 1 piece, was 11 strips), else as few as the head needs (an 8 deg,
  60 mm underside: 2). The part's layers over and beside a piece wait for it and are printed flat and solid
  right after it, so nothing printed before is in the nozzle's way. Each stretch of Orca's lines left out
  costs one travel and one retraction (real Orca, vault: 2246 retractions, Orca alone 2024; the strips: 2648).
  *Curved pieces: Bands* keeps the strips.
- **Curved support interface** (with curved bottoms): one curved layer of support interface under each piece,
  printed with it, in Orca's support interface filament; Orca's support layers under it (1-6) bend up to it.
  The gap to the part can be 0 for a PETG interface. Where two pieces meet, the lower one prints the interface
  along the seam.
- **Overhangs**, a new mode: wide overhangs print with no support. Where a layer reaches out over air further than a
  line width, the plugin takes that overhang out of Orca's layer and prints it itself in the same layer, slowly,
  line after line, each hanging on the one before. **Waves** follow the supported edge; **Arcs** grow as circles
  from start points on it (see below). An edge loop finishes the free edge, and Orca bridges the next layer over them. Settings:
  style, speed (2 mm/s), wider than, smallest area, spacing, line width, edge loops; `np:overhangs arc` per
  object. With Support on, Orca's support holds the overhangs instead (the plugin says so). Real Orca 2.5.3, a
  T shelf and a round cap: Orca prints the post, the plugin the overhang, Orca bridges the next layer. (Ideas:
  Steven McCulloch's arc overhangs, Janis A. Andersons' wave overhangs; our own code.)
  A third style, **Curved**, for shallow undersides (a flared cap, a shelf at 20 deg): the bottom skin under the
  overhang is printed in layers bent down to the free edge by up to *bend* (40 deg), so each line rests on about
  half of the one before it (the stand-in's 65 deg mushroom: bend 26 deg, 50 % contact). The lines are printed
  by height, before the layer that follows them, the line that hangs at *curved speed* (10 mm/s), the rest three
  times as fast. A steep underside (an umbrella: the rise along the edge is too fast for any bend), a level span
  held at two or more sides (a bridge) and one that prints flat anyway are left to Orca, with a note.
  `np:overhangs curved`. Real OrcaSlicer 2.5.3, the 65 deg mushroom without support: 959 mm of filament (Orca
  alone 930), 756 retractions (737), no dips into the print; the cap's underside is one sloped sheet where Orca
  leaves its rim in the air. (Idea: PancakeSlicer's curved overhangs, which bend the layers
  under an overhang down and away from it; our own code.)
  **Arcs start from as many points as the overhang's shape needs**: a round or squarish shelf is one start point
  in the middle of its supported edge, a long thin bar several along it, a ring round a post a few spread round it
  (each the edge point that adds the most area within one reach; *Arcs: longest reach*, 0: 1.5 x how far the
  overhang goes out, 4-12 mm). Where the edge cannot reach (the far arm of an L, a long triangle's tip, a ring's
  wide rim), the front grows for one reach and then **new start points form on it**, one generation after
  another; the earlier front stands still while they grow, and what is left at the end is filled by the whole
  front growing on, arcs round the corners it turns at. Every line still hangs on one printed before it (a test
  checks that, for an L, a 40 mm L, a ring and a bar). The slice message says how many start points. Test kit
  files 20-24 (round cap, long shelf, flag, hook, collar). Sliced in real Orca 2.5.3 and printed on the A1
  (the idea is Steven McCulloch's, shown in PrusaSlicer's arc overhangs; own code).
  **Arcs: a small new arc in every pocket the big ones leave** (R98). Where two circles meet in a cusp, at a
  corner or in the mouth of a spike, the front used to grow on as pieces of the big circles (fan-shaped bits). Now,
  when no deep nuclei are worth starting, small start points form on the standing front beside each pocket, round
  after round with smaller pockets, and each grows its own rings as a small full arc, as in the star in the
  PrusaSlicer arc-overhang picture. Crumbs thinner than 1.2 x spacing are left to the front growing on. A
  50 x 12 mm shelf goes from 3 to 9 start points, the 44 mm collar from 4 to 22 (real Orca 2.5.3, A1; the
  stand-in 23). Every line still hangs on one printed before it.
  **Arc size and density to test with** (R98), now among the main Overhangs rows: *Arcs: size (mm)* (the largest
  arc; 0: automatic, 4-12 mm; up to 40), *Arcs: small arcs (%)* (how many small arcs fill the pockets: 100 standard,
  0 none, 250 smaller pockets get one too and each reaches less) and *Line spacing (mm)* (the lines' own density;
  0: 0.875 x the line width = 0.35 on a 0.4 mm nozzle). Defaults are unchanged: the research gave one measured
  value, the 0.35 mm spacing (waveoverhangs.com; 0.28-0.30 denser, 0.40-0.50 faster), which is already the
  default; for arc size it only said that fewer start points printed a better surface and suggested up to 40 mm,
  with no number to adopt, so the size stays automatic until prints show better.
  **More to test, all off by default** (R99): *Arcs: start inside the edge (mm)* moves the first start points into
  the printed side so the first arcs leave the edge long and shallow, not as small circles (the arc-overhang forks'
  ArcCenterOffset; try 2-6). *Waves: denser lines at sharp corners (mm)* puts a line halfway between two lines,
  within that distance of a corner under 90 deg (the wave-overhang authors use 3). *Flow of hanging lines*: Layer
  (a bead at the layer's height, 0.075 mm3/mm at 0.2 mm layers) or Round (a round bead 1.1 x the nozzle across:
  0.15 mm3/mm on 0.4, 0.34 on 0.6, the wave-overhang authors' figures), about twice the plastic. A print showed
  Round holds and Layer does not: Round is the standard now (R102, under Fixed).
  A note now also says when non-planar layers are thinner across than about 0.1 mm (a quarter of a fine nozzle).
  **Layers above the arcs and waves print slower** (R98): the 2 layers over the overhang print at 60 % speed (the
  overhang warps most as it cools, and the next layers drag on it), optionally with their own part fan. Rows
  under Overhangs: *Layers above: slowed* (0-10), *speed (%)*, *part fan (%)* (-1: Orca's). Only paths at least
  half over the arcs or waves are slowed; the fan is set on the first line of those layers and Orca's own after
  them. The nozzle temperature is left to the filament profile (the plugin does not know it). Printed on the A1.
  **What the arc-overhang programs do, ours now too** (read: Steven McCulloch's arc-overhang and its CNC Kitchen
  fork, the PrusaSlicer arc port, McCulloch's PrusaSlicer wave-overhang fork; ideas only, no code): the hanging lines
  print with the **part fan at full** (*Part fan*, 100 %; Orca's fan again after them; real Orca on the A1 printed
  them at its own 79 %); a **short line takes at least 3 s** (*Short lines*, down to 0.5 mm/s), so a tiny arc cools
  before the next hangs on it; the **layers up to 3 mm over the overhang** (was 2 layers) print over it **at most
  10 mm/s** with the **part fan at 10 %** (*Layers above: height, at most, part fan*; the port: 3 mm, 3-10 mm/s,
  10 %). *Layers above: slowed* (a layer count) is replaced by the height. Printed on the A1.
  Then: the **travels between the hanging lines at 40 mm/s** (*Travel between lines*; the wave fork 40, the arc
  port 30: a fast one drags a line still soft); a line with one end at the free outline **starts at its held end**
  (the wave fork's "Smart" order; on the hook 16 of 34 such arcs began in the air); and arcs that start on the front
  the first ones grew to **start 2 mm back inside them** (*Arcs: later start points set back*; the arc port's
  ArcCenterOffset), so they leave it long and shallow: lines under 1.5 mm on the hook 11 -> 3, the collar 29 -> 7.
  **Changed after a print** (16 Dec 2026): *Arcs: later start points set back* is 0 by default: every arc starts as a point, on the edge or on the front;
  more sets the later ones back as before. *Layers above: part fan* is -1 (Orca's) by default: the arcs bent more
  the further from the part with the port's 10 % than with Orca's fan (60-80 % on the A1's PLA). A saved
  preset keeps the values it holds.
  **Test parts for the Curved layers style** (kit files 25 and 26): a 65 deg mushroom (an underside rising 25 deg
  from level, all round) and a shelf with a 20 deg underside. The kit had none; its flanges are level, which this
  style leaves to Orca. Stand-in tests (the files are the builders' parts; each plans curved layers) and real Orca
  2.5.3 slices; printed on the A1. The Curved layers picture on the Overhangs page now shows the leaning column's shape to scale (kit 05),
  one line per layer, flat then bending down to the underside.
- **Helical**, a new mode (a vase on its card): flat layers whose outer wall, or every wall of a hollow part
  (0 % infill), rises one layer along each loop: no seam line. Needs Orca's seam position Aligned. Curved
  bottoms, top-shell and infill waves and bridges set under Flat + extras work with it too; `np:helical walls=all`
  per object.
  **Single wall (as Orca's Spiral vase)**, a Helical setting: the plugin does what Orca's Spiral vase does, with Orca's settings left as they are. Above
  the bottom shells only the outline's outer wall prints, one loop rising one layer, each going on from where the
  last ended: no seam, retraction, wipe or lift between layers, no timelapse or clumping check in them; the first
  loop fades in and a flat loop ends it at the top (Orca's starting and finishing flow ratios, and Smooth spiral, are
  read); each layer is slowed for Orca's layer time and the part fan follows it, as Orca's cooling does for one
  loop. The object must print alone in its layers (one object, or By object), as with Orca's own; beside another one
  it prints with Helical and says why. Real Orca 2.5.3, kit 17 with the A1's standard settings (2 walls, 15 %
  infill, 5 top shells), against Orca's own Spiral vase: per layer the same loop length (within 0.05 mm), plastic
  (within 0.1 %), speed (F1200 to F2359) and fan (S201, S204); no retraction. (After OrcaSlicer's SpiralVase.cpp,
  GCode.cpp and CoolingBuffer.cpp, AGPL-3.0: read, not copied.)
  **Single wall is Helical's standard now, with a width of its own**:
  *Single wall: width (mm)* (0: Orca's outer wall width) prints a wider, stiffer wall without changing Orca's
  setting; it grows inward, so the outside stays where Orca puts it, with the plastic for the wider bead and its
  speed held to the filament's flow limit. A note says when it is over twice the nozzle or under three quarters of
  it. A preset saved earlier keeps its own Single wall value. Printed on the A1.
  **Woven walls**, Helical with Single wall off: every wall is a spiral of its own, and the nozzle
  steps through them, from the outer wall in to the innermost on one layer and back out on the next. It changes
  walls beside the seam, easing across over *Woven walls: lane change* (4 mm) and going down a layer, so the outer
  wall never stops (no retraction, travel or lift on it). Infill, holes and other islands print flat, as Orca
  sliced them, right after the innermost wall; on a hollow vase the walls round the hole are woven too, the
  innermost facing the hole. The first woven layer fades in; a flat pass levels the top. Layers it can't weave
  (one wall with infill, something between the walls) print as Orca sliced them, with a note; beside other
  objects only the outer wall spirals, as before (seam Aligned). Stand-in (cups, a box, two towers, the bulb and
  scallop vases): no digs, plastic within 0.03 % of Orca's, no wall passes a wall higher than itself; the infill's
  ends, which reach into the innermost wall, stand up to 0.16 mm above the next wall's turn on the outward layers.
  Real OrcaSlicer 2.5.3, the kit cup (A1): 197 layers woven (two walls in the bottom, four above it: the cup's two
  and the two round its hole), plastic within 0.03 % of Orca alone, 76 retractions (Orca alone 662); the outer wall
  stops only where the bottom becomes the wall (one layer prints flat there); no dips into the print but Bambu's
  start line (Orca alone the same).
  Gap fill between two walls (a thin ring where the walls round a hole stand a little more than a wall from the
  outline's) goes into those two walls, half each, and walls up to 2.25 widths apart with only gap fill between
  weave as neighbours, so those layers weave too (R114; a bulb vase had three bands printed as Orca
  sliced them, with its seam). Real Orca 2.5.3, the bulb with two classic walls: 1.8-79.8 mm one run of four woven
  walls (was three runs and bands printed flat), plastic +0.05 % of Orca alone, retractions 934 -> 40.
- **Z contouring** of the plugin's own layers (tilted, conical, spherical, conformal): top-surface points move to
  the real top within their layer; walls go down to the real top, their edge on steep slopes too; a nozzle tip
  check keeps the nozzle's flat tip out of the line beside it. Off by default.
- Conical and spherical layers say when they reach their angle only above an overhang, and how to get there
  sooner.
- **Conformal with the head check on Avoid** keeps the layers clear of the print head (it did nothing in
  conformal mode): the layers are checked as planned; where the head would hit the print they rise no faster
  than the measured head clears around that spot (near the nozzle as steep as *Steepest layer slope*, further out
  only as the heater block and fan allow) and are planned again, up to 4 times. The rest is followed as before
  (stand-in, stock A1 head: the test kit's dome untouched, the closing ring held over 64 % of its top; no hits
  left on the kit). Idea from PancakeSlicer's head envelopes and collision repair; our own code.
- **Looks like Orca**: the settings page and the Cut planes tool use Orca's colours (light and dark), tabs, section
  titles with Orca's icons, value boxes with the unit inside, combos, check boxes and buttons. A setting's
  explanation shows on hover, as in Orca. The pictures are unchanged.

Fixed:

- Curved layers: on a part flat layers already print (the leaning column, the mushroom: 35 and 40 deg from upright)
  the note now says so, with the part's steepest overhang and where curving starts (about 45 deg on 0.2 mm layers);
  it said only that no underside "rises too slowly" (R107).
- Curved layers: each overhang left to Orca now says why, with its numbers and what to change (falls away by how
  much and the lean it would need, too level for the lean set, held at two sides, thinner than 4 layers, smaller than
  *Smallest overhang*). An overhang floating over air was reported as "smaller than 2 mm2" (R108).
- Curved layers: when one overhang was left to Orca, every other one was planned and printed twice (R109).
- Helical and Orca's Spiral vase: with Spiral vase on, the plugin leaves the object to Orca (it went through Orca's
  G-code and said it made the walls helical). On a part one wall thick Helical says Orca's Spiral vase prints it
  without the retraction and lift at each layer change that Helical keeps (R110). It now points to Helical's Single
  wall.
- Orca's Plugins > Config dialog showed a setting the stored config did not have yet as off, though the plugin
  used its default (Single wall, on by default, showed unticked). Missing settings show their defaults now (R112).
- Single wall (as Orca's Spiral vase): two objects with one name printed By object got every loop twice (R113).
- Single wall (as Orca's Spiral vase): over a band with no layers (a bulb vase shrunk to a quarter: 8 to 12 mm,
  Orca alone too) the loop climbed the 4 mm in one turn, plastic in the air; it rises straight up first, as Orca's
  vase mode does (R111).
- Curved layers: the lines along a curved cap's rim had two notches (two short bits printed a layer later) and were
  not quite round. They are whole round rings now: the rim is traced to the part's real outline and the bend is
  measured from the real edge the overhang starts from (R106).
- Settings page and Cut planes tool: the dropdowns lost their arrow in Orca 2.5.4; Orca's own sheet for plugin pages
  won over the page's. The pages switch it off (it also made the toggle boxes 18 x 15, R103) (R105).
- Curved layers: the hanging lines along a curved cap's rim were lumpy (pieces under 2 mm, height steps of 0.2 mm,
  uneven plastic). The distance to the supported edge is now straight and the same all round, the lines are smoothed
  and the thin dashes dropped (R104).
- Settings page: the toggle boxes on the Layers and Advanced tabs were drawn 18 px wide and 15 px tall in Orca
  2.5.4 on Windows. Each sits in its own cell now, as the Cut planes tool's do, with its size held both ways (R103).
- Arcs and waves: the lines did not stick to each other in a print of the hook (kit O4). The layer-height bead
  (0.074 mm3/mm) hangs about 0.31 mm across, narrower than the 0.37 mm spacing; *Flow of hanging lines* Round
  (0.15 mm3/mm, 0.44 mm across) held. Round is the standard now, and a note says when the hanging lines are not
  wider than their spacing (Layer flow, or a wide *Line spacing*) (R102).
- Arcs and waves: the edge loop stood off the lines it hangs from. The lines stopped a whole spacing inside it, so
  a round bead touched them by 0.07 mm, and on a shelf or a cap the last wave could be one and a half spacings
  off; printed last, the loop pulled away along the hook's inner edge. The lines now reach half a spacing into it,
  and waves parallel to the edge are spaced evenly so the last one is a spacing from it (stand-in: the loop misses
  the lines on 4 % of its length on the hook, 0 % on a shelf and a cap, from 22-100 %) (R101).
- Curved layers: Orca's outer wall and solid infill next to the curved skin were cut into dozens of crumbs under
  2 mm per layer (white start and stop marks in the preview), and the skin's first ring round the stem came out as
  33 dashes. The skin's edge is now a smooth line and its first ring a whole line (R100).

- The settings window's "Last slice" shows only the objects of the last slice, not every object sliced since Orca
  started (R96).
- The toggle boxes are exact squares at every screen scale (whole device pixels, on the pixel grid, square corners),
  and the plates in the mode cards are all one length (R97).
- The final travel check looked at points 0.1 mm apart on a 0.2 mm map: a ramp down a steep step across a wall
  (0.39 mm of height in 0.48 mm) went 0.2 mm into the wall and passed. It looks every 0.05 mm now (stand-in, plane
  fuzz seed 1037; a 2 s check on a 135 000-line file costs no more than before) (R94).
- Curved overhangs: a travel across the gap Orca's infill line leaves in the skin went through the skin's own lines
  (up to 0.17 mm); it goes over them now (R93).
- The Overhangs page greys out the rows the chosen style doesn't use (speed, spacing, wider than, edge loops under
  Curved; bend, skin, curved speed under Waves and Arcs) (R95).

- Cut planes: a plane's tilt carries on up its part until another plane changes it. A plane above a smaller one
  was held inside the smaller one's shape (the upside-down L's overhang block printed flat), a plane that stopped
  where it met another still stopped planes above it past that line ("ghost planes", in the view too), and a
  branch a sized plane cuts right through went back to flat where it leaned past the shape. Real Orca, the L
  with three planes: the overhang block was flat in 145 layers, now tilted in all 130 (R92).

- Conformal: each top is followed on its own level, and flat tops stay exactly flat. One lift map for the whole
  part bent a flat top beside a rounded edge, a step or a hole, and pulled a tall top off its level beside a low
  one (stand-in, test kit: the Y's tops 2.9 mm out of level, the leaning column's 4.3, the cup's rim 0.5, the
  closing ring's 1.1; now level) (R91).

- Orca's own Z contouring in the plugin's layers: its moves are printed at their layer (a conformal top was
  0.03 mm over the layer below).
- An export that stopped with "IndexError: tuple index out of range" (tilted layers with supports, a travel after
  left-out support or after the printer's own block).
- Travels after Bambu's timelapse block, and Bambu's spiral lifts, no longer pass through printed plastic.
- "Support prints with nothing under it" no longer counts Orca's interface bridging its own base lines, nor
  the plugin's own support pieces above a cut that stand on the piece printed just before them.
- Automatic curved bottom shells use the *Steepest underside* setting (they used 10 deg always).
- Spherical layers' default slope comes from the whole print head.
- Bambu's park travel (timelapse, end G-code) no longer passes 0.1-0.2 mm into the print after a lift Orca
  wrote with no X or Y.
- Tilted layers thicker than the layer height are reported from 1.1x (only past 1.6x before), with the layer
  height to set: a hub user's Calicat printed at 0.32 mm layers set to 0.2 mm with no word about it.
- The head note says when it uses the stock A1 head nobody measured, and when layers lean past what the
  head clears it says the head hits and how far it clears.
- *Curved support interface* is greyed out, with a note, while *Curved bottom shells* is Off: it only bends the
  support under curved bottom shells, and it read `Auto` while doing nothing.
- The first tilted layer over a cut plane follows the flat base's steps under it: less plastic where a step's tip
  is close under the nozzle, more over its corner, and the nozzle stays clear of the tips; the second layer
  follows what the first left. It had one plastic per
  mm everywhere and ran along the tips (real Orca, test-kit bracket: 15 % of the layer within 0.05 mm of them,
  now 2 samples of 5400).
- A part whose triangles share no vertices (some programs write 3MFs so) lost the top of its tilted part: a cut
  plane's face came out empty and the tilted layers weren't fitted to Orca's layer count. Such meshes are
  welded as they are read (R79).
- Parts cut by Orca's own cut tool (their cut faces lie a fraction of a micron off the plane) lost part of a
  cut plane's face: their tilted layers started too low and left a hole up to 1.7 mm at the face's high
  edge, and with a filament per part one internal bridge there printed in the upper part's filament (R80).
- A bridge Orca writes thicker than its layer is printed in its own layer where a tilted part starts
  (it took the flat base's height there) (R80).
- One mesh holding bodies that overlap (two boxes in one STL, legs running into a slab) left the overlap empty
  in the plugin's layers: it is filled now, as Orca does (R81).
- The 0.2 mm nozzle (0.1 mm first layer): the final check no longer lifts every first-layer travel 0.6 mm as if
  it dragged on the plate (real Orca: 4-57 per test-kit part) (R82); the flat-tip warning comes at the same lean
  as on a 0.4 mm nozzle (it came only from 31 deg) (R83).
- Automatic cut planes, and planes split into parts in the Cut planes tool, cover all of the part the plane passes
  through beside a branch: the Y's trunk, wider than its branches, kept a 0.5 mm strip over each plane in the flat
  layers, printed to the trunk's top before the tilted layers started right beside it (stand-in, 0.2 mm nozzle:
  lines 2.1 mm deep through plastic) (R84).
- The Cut planes tool's 3D view showed the colours of a plane's two parts swapped whenever the second part
  started lower: the filament went on the right part, the view painted the other one (R85).
- Supports printed flat with cut planes: no more sudden jumps of a dozen support heights in one layer. Trees
  that merge under a wide top go up together, and on Orca's *Default* support filament each piece is printed
  with the filament loaded where it goes (with a part above a plane in another filament it took the base's
  filament and piled into the base's last layer). Real Orca, the L in two colours: at most 2 heights a layer,
  was 26 (R86).
- Curved bottoms with 1 shell: the bottom layer was stepped (0.1 to 0.3 mm thick in 0.2 mm steps), because that
  shell also met Orca's flat layers. It is now one uniform curved layer, with a thin filler above it taking the
  steps; *Curved pieces: Bands* (was *Thin bands*) cuts strips as the old curved bottoms did (the vault: 11, was
  23 with 1 shell). The note warns when the head splits a *Whole* piece. Real Orca, the vault: steepest move of
  the bottom layer 7 deg on a 10 deg underside, was 34 deg (R87).
- The G-code rewrite is faster with the same output, byte for byte (R90). See *Faster* below.

Changed:

- **Tilted layers: Find leaning branches is off by default.** Without cut planes the whole part tilts by *Tilt
  without planes*, and the plugin says so and how to get planes on leaning branches (tick *Find leaning branches*
  under Tilted, More, or place planes on the Cut planes tab). A saved preset keeps its old setting: untick it once.
- Supports printed flat with cut planes work as in the 13 Dec build again: the per-spot
  rule (R88) and the waiting part (R89) are taken back.
- **Faster** (R90): the G-code rewrite of the upside-down L (two cut planes, tree supports, four
  filaments) takes about 19 s in real OrcaSlicer 2.5.3 on our machine, was 28-30 s (Orca itself: about 4 s). Short paths and travels are worked out in plain Python instead of many small numpy calls, and
  paths are cut up in one pass instead of one at a time. Every output is the same as before.
- *Cut planes*: an undo arrow (↶, or Ctrl+Z) goes back to the planes before your last change, one change at a
  time (a drag or a slider pulled counts as one).
- *Cut planes*: a part set to a filament shows in that filament's colour in the 3D view (its square and the
  legend too); parts without one keep their colours.
- *Cut planes*: planes no longer go through each other: where two meet, each stops at the line where they meet
  (each keeps the side its centre is on), in the 3D view and when slicing. Past that line neither cuts.
- *Cut planes*, under a plane's *More*: its **shape** and **size**. *Standard* (as before) reaches across the whole
  object; a *Rectangle* (width along X, length along Y) or a *Circle* (diameter) cuts only inside it, around the
  plane's centre. Sized planes meet another only where their shapes reach the line between them.
- *Cut planes*, under *More*: **Intersectable** (off unless ticked): that plane goes on through the others and
  cuts as planes did before.
- *Cut planes*: the how-to line is under the 3D view, not over the model.
- The settings window: the *Cut planes* tab comes before *Print head*; the last slice shows only the file name,
  with *Show more* / *Show less* for the rest.

- The mode cards have new icons: outlines in the manner of Orca's toolbar icons, a section through a part for each
  mode with its layers, the bent ones in teal (the pictures under the cards are as before).
- *Cut planes*: the 3D view shows the X, Y and Z axes in Orca's colours (red, green, blue): at the plate's corner
  as in Orca's 3D view, and labelled in the view's corner, turning with it, so a symmetric part's orientation shows.
- *Cut planes*: a part's filament is picked from Orca's filament squares (the filament's colour with its number,
  as in Orca's Filament panel) and its name beside it ("PLA Basic", "Generic PETG"), instead of bare numbers.
- The extras' pictures (Curved bottoms, Waves, Catenary bridges) and the cut plane picture in the Cut planes
  explanation are drawn like the mode cards: outlines and layer lines, the plugin's layers in teal. They still
  follow the settings.
- *Cut planes*: φ and θ beside their sliders are in the colours of the rings that turn them in the 3D view (φ
  green, θ red).
- Tabs: the bar under the chosen tab as Orca 2.5.3 draws it (3 px, rounded ends, a little wider than the word, on
  the grey line).
- Section icons (drawn in Orca's icon style): Cut planes a box cut by a slanted dashed plane, Curved
  bottoms a vault whose shells follow the arch, Waves three waves in a frame.
- The Conical card's cones are tents, highest on the axis, as Outward (the default, for mushrooms) prints them; they
  were drawn upside down.
- *Cut planes*: double-click a face of the part to lay the selected plane on it (a new plane if there is none);
  *Select face* still does it with one click. A double-click off the part turns the view back to 3D.
- *Cut planes*: each part above a plane has a box; untick it to keep that part flat (the old *Flat layers* build
  direction). A part kept flat shows grey, and its layers wait for the plane's cut parts just enough that they
  never stand above the tilted layer printed with them (it ran up to 3.6 mm ahead of a wide tilted branch).
- *Cut planes*: with two filaments or more, each part above a plane has a **Filament** list (default *as in
  Orca*). The part prints in that filament wherever the object has a region of it: add a modifier in that
  filament to the object (any shape; Orca's API can't add one), or the plugin says what to add and prints the
  part as Orca has it. A note counts the layers that print in two filaments (one filament change each).
- The mode cards' pictures stand on one level: in each row the plates line up (a card with one line of text
  used to centre its picture lower). *Flat + extras* shows a plain bridge.

## 0.1.0 (first release)

A rewrite of an earlier non-planar plugin, for stock OrcaSlicer 2.5+.

- Modes: Curved tops, Tilted layers (cut planes from the Cut planes tool, `np:cut` modifiers or automatic cuts
  on leaning branches), Conical, Conformal, and Flat + extras (waves, curved bottoms, catenary bridges).
- Every mode is checked against the print head's measured clearance (one angle per side, envelope radius,
  nozzle length, gantry height): warn, or keep curved tops and bottoms flat where the head would touch.
- Curved shells (Curved tops, and Conformal with *Finish with curved top shells*) are the top of Orca's top
  skin: the flat or conformal layers under them keep only the rest of it, solid (at least one layer, a bridge
  over the infill), then sparse infill. On slopes the shells lie a full layer apart across the surface, with
  the plastic for that. Each shell is its own layer in Orca's preview.
- Conformal: *Finish with curved top shells* makes a top steeper than the layers may lean one continuous
  curved surface instead of steps.
- Supports with cut planes are planned on the part's real shape and printed flat, each piece just before the
  tilted layers reach it; tree supports are re-sliced; columns under support that would start in the air.
- A support interface in another filament on Bambu printers (AMS): one filament change pair of Orca's, purged
  and primed on the prime tower (or into the chute when the tower can't take it).
- Travels: lifted over everything printed higher, retracted when lifted; a final check over the whole file
  keeps every travel and step-down out of printed plastic and lifts over the printer's own moves (Bambu's
  nozzle checks, timelapse, macros).
- Plastic per mm follows the bead area of each new layer thickness; moves over the filament's maximum
  volumetric speed are slowed.
- Settings page and Cut planes tool docked beside the plate; settings stored in the process preset.
- Checked in real OrcaSlicer 2.5.1 (Bambu A1, A1 mini, P1S, X1 Carbon, H2S, P2S, H2D, a generic Klipper
  printer) and 2.5.3 (A1, Prusa MK4S, Voron 2.4, Creality K1C). Printed on an A1; the curved-shell changes
  above are checked by slicing only so far. 59 bugs were found and fixed on the way.
