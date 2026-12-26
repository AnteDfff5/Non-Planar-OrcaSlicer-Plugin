# Continuous Solid Spiral

This experimental **Curved tops → Top pattern** option is for one solid, flat-bottomed insert with
a single gentle dome, such as a smooth eye or a decorative panel. It keeps the lower layers and
replaces the walls, solid fill and finish above them. Leave the ordinary **Spiral** pattern selected
if you only want to change the top shells. The default pattern is unchanged.

## Try it in the preview

1. Use **OrcaSlicer 2.5.4** with the stock **Bambu Lab X1 Carbon 0.4 nozzle** and **Bambu PLA Basic**
   presets and Textured PEI. Place one closed mesh, flat side down, near the middle of one empty plate.
   Use one instance, one volume and one filament. Start with a small insert. Leave support, raft, brim,
   skirt, prime tower, ironing, spiral vase, modifiers, cut planes, extra effects and custom scripts off.
2. Choose a 0.20 mm first layer and a constant layer height from 0.08 to 0.20 mm. Use solid bottom
   layers through the straight rim. For a 2 mm rim at 0.12 mm layers, 20 bottom layers suffice.
   Keep object labels, relative E and wipe enabled. Use the stock 0.8 mm retraction at 30 mm/s.
   The current export checks 1.75 mm filament, 0.98 flow ratio and 205–220 °C nozzle settings
   with stock machine and material scripts. Choose one of the two bed setups below.
3. In **Process → Others → Slicing pipeline plugin**, choose **Non-planar**. Open **Non-planar settings**.
   Enter your measured head on the **Print head** tab, including nozzle and gantry height, and select **Avoid**.
   The stock A1 example is rejected. Choose **Curved tops → Top pattern → Continuous Solid Spiral**.
   Enter the measured diameter of the flat face around the nozzle opening, over 0.4 and at most 1.4 mm.
   Save and slice again after changing the part or head.
4. Export the sliced plate locally. Check the notification and the *Solid spiral profile* comment in
   the plate G-code. Inspect the complete preview, including the first rising wall, the descending
   return and the last revolution. The GUI and 3MF metadata may retain the planar estimate.
   A failure to generate this pattern stops the operation. Read the error before trying another slice.

**Do not start a print on the strength of the preview.** Review any warnings and verify physical clearance first.
Supervise any trial and stop if the nozzle rubs, the part lifts or plastic builds up.

## What has been tested

OrcaSlicer 2.5.4 on Linux exported several inserts. One X1 Carbon owner printed an oval
(28 × 21 mm) and a rounded triangle (25 × 24 mm) using this build. Both jobs included
34 turns in the final spiral. The tester heard no scraping and felt a small bump at the
center of the oval. Both samples show a center mark in the photographs. Its cause remains
open. These two prints do not establish clearance on another machine.

The host can retain the time, material and layer estimates from the planar slice in the
3MF metadata. For the test jobs a separate packaging step synchronized those estimates
with the final G-code. The plugin itself does not perform this step.

## Textured PEI and the PLA Basic advisory

In the filament preset set both the initial and remaining **Textured PEI** layers to the same
temperature. Keep the original PLA Basic softening threshold at 45 °C. Leave chamber heating off.

- **44 °C with compatible build plate glue** was tested in Orca for these inserts. Use a clean plate,
  ventilate the enclosure and watch the first layer. Stop if the edges loosen. The lower bed target
  depends on the glue preparation in the [PLA Basic data sheet, page 1](https://store.bblcdn.com/s1/default/58b85d0f3db94878854a28fdb8a0006e/Bambu_PLA_Basic_Technical_Data_Sheet.pdf).
- **55 °C** preserves the original trial setup. Orca flags 1000C001 because the requested bed
  temperature reaches or exceeds the preset's 45 °C warning threshold. Vent the enclosure for
  PLA and review the advisory before proceeding. Do not raise or disable the threshold to silence it.

Orca generates different fan commands for these settings. Slice afresh after changing temperature.
The adapter checks the preset, heater commands and bed shutdown. It preserves the stock fan logic.
See OrcaSlicer's [warning check](https://github.com/OrcaSlicer/OrcaSlicer/blob/v2.5.4/src/libslic3r/GCode/GCodeProcessor.cpp#L8453-L8466)
and [softening temperature setting](https://github.com/OrcaSlicer/OrcaSlicer/blob/v2.5.4/src/libslic3r/PrintConfig.cpp#L3634-L3640).

## Scope and limits

The input must be upright with a flat underside, a nearly vertical rim over 0.8 mm high, and a nearly
convex outline. Both XY dimensions must be 12–48 mm, with aspect ratio below 1.64. Height must be
over 0.95 and under 12 mm. These are initial filters. More checks cover the seat, surface, wall
spacing, solid support and nozzle. Avoid holes, recesses, voids, locating features, text, multiple peaks,
overhangs and sharp corners. Small features can escape the sampled tests. Use an ordinary slice for
parts whose hidden features matter.

The planner samples the height field at 0.062 mm, follows 512 radial profiles and picks a crown with
a 99.9th percentile slope below 12.9°. It can redistribute up to 0.205 mm of wall inset or raise the
join on compact caps to support the finish. The seating contour stays fixed. Internal passes include
level paths. The top follows an inward spiral, with less extrusion at the center. A single short
descent connects the inner supports to the start of that spiral.

The clearance check treats the tip as a disk of at least 0.60 mm radius. It uses the entered diameter
when larger, the plugin's nozzle cone below the heater, and a conservative bound spanning all XY at
the lower of the measured nozzle and gantry heights. The top of the printed material must stay
at least 0.10 mm below that bound during descent. The last 1 mm of extrusion is treated as fresh.
The trial permits up to 0.115 mm of modeled contact there, rejects positive overlap with older beads,
limits the steepest descent to 0.15 mm/mm and the total drop to 0.90 mm. These are experimental
thresholds. Pressure, swelling, warping, exact hardware geometry and controller behavior are not
simulated. A seam or a change in sheen can remain.

## Developer checks

From the repository root, use Python 3.12+, NumPy 1.26+ and Shapely 2.0+.

```sh
PYTHONPATH=source python3 -m unittest discover -s source/tests -v
python3 source/build_plugin.py
python3 source/build_plugin.py --check
cmp source/dist/nonplanar_orca_plugin.py nonplanar_orca_plugin.py
```

The tests build synthetic inserts and use synthetic head dimensions. The planner has no Orca host
dependency. The X1 Carbon G-code adapter is separate because its wipe, cancellation labels, progress
commands and shutdown are machine-specific. Adding another printer needs a separate review and
real host exports. A source build must be used with its matching generated single-file plugin.
