# 12 cm Halbach RF coil: variable-pitch solenoid of 14 AWG on a printed former

72 mT Halbach, B0 along x, bore along z → proton frequency **3.0656 MHz**. A solenoid along the bore
gives B1 along z, which is already perpendicular to B0, so no birdcage or saddle is needed.

Magnet frame as in `designs/12cm`: **x = B0, z = bore**, theta measured from +x toward +y. Lengths in mm.

The imaging volume is a **120 mm sphere that touches the former's inner wall** (ID 120). So nothing can go
inside the bore, and the edge of the sphere at the coil's midplane is only 4.1 mm from the turns.

## The design (18 turns, hand-windable)

The coil is wound by hand from 14 AWG that is not perfectly straight (it has kinks) and glued in segments as it
goes. So, as for the Z gradient coil: **grooves twice the wire's width, 1 mm of plastic between grooves, every bend
at least 8 mm radius (0.3 in = 7.62 is the tightest that winds), no corners, and the wire never passes under wire
that is already wound.**

| | |
|---|---|
| Former | ID 120, OD 130, printed; fits inside the Z gradient former (ID 132) |
| Wire | **14 AWG heavy build magnet wire**, the same as the gradient coils: 1.628 bare, 1.732 max over the enamel (NEMA MW1000) |
| Groove | on the outside, wire flush: **3.46 wide (2 × wire)**, 1.73 deep, 3.27 of plastic under it; turn (centre) radius 64.13 |
| Turns | 18, ring centres at z = ±73.73, ±69.26, ±64.80, ±60.33, ±55.87, ±51.41, ±31.35, ±17.17, ±5.10 (`turns.csv`) |
| Pitch | 6 turns at the **4.46 minimum** (groove + 1.0 wall) at each end; 20.1, 14.2, 12.1, 10.2 towards the middle |
| Length | 149.2 over the wire; port at z +83.7, lowest point (the U turn into the return) z −90.8 |
| Bends | ≥ 7.9 mm everywhere in 3D (8 mm geodesic on the former); jogs 46.5 mm long |
| Wire length | 7.24 m coil + 0.21 m return |
| Return | the same wire, in a slot directly under the turns beside the seam (theta 92°), laid first |
| L | 25.9 µH |
| R at f0 | coil 0.78 Ω (DC 0.06 Ω); + 0.25 Ω for capacitors of Q 2000 → **1.03 Ω** |
| Q | 641 for the coil alone, **≈ 490 with the capacitors**; sample, gradient coils and magnet not included |
| B1 | 94.9 µT per A at the centre (perpendicular to B0); 152 µT per √W for the coil alone, **132 µT per √W with the capacitors** |
| Tuning | 104 pF around the loop, in **3 equal shares of 312 pF**: **C1, C2 in the winding (2 non-magnetic case 1111 C0G side by side, in parallel: 220 + 91 pF Knowles Syfer)**, and the port's tune/match network; 166 V peak per A peak across each |

Against the previous (not windable) design, 2.53 pitch and 0.8 walls: L 28.4 → 25.9 µH, R with caps 1.18 → 1.03 Ω,
Q with caps 463 → 486, **B1 per √W with caps 123 → 132 µT** (+7 %, about +7 % SNR). The wider pitch cuts the
proximity loss between neighbouring turns by more than the shorter coil loses in L.
The coil is 9 mm longer, so the two end clusters move out to ±73.7 to keep the same uniformity.

B1 (the field perpendicular to B0) of the real wire path, including the jogs and the return:

- **97.6 % of the 120 mm sphere's volume is within ±5 % of the centre value, and 99.9 % is within ±10 %.**
- Worst case over a sphere, `(max−min)/(max+min)`:

| Sphere diameter | 80 | 100 | 110 | 116 | 120 |
|---|---|---|---|---|---|
| spread | 0.70 % | 2.4 % | 4.1 % | 7.1 % | 13 % |

The worst points are in a thin shell against the wall, between turns. There each turn's own field
dominates, and moving turns can't fix that. For RF this matters much less than for gradients. A B1 that is
10 % off turns a 90° pulse into 99°, which loses about 1.2 % of the signal.

## 14 AWG instead of litz

At 3.07 MHz the current only flows in the outer 38 µm of a solid wire (the skin depth). The field of the
neighbouring turns crowds it further (proximity effect), so 14 AWG has **13× its DC resistance** here (15× at the old
2.53 pitch). The old 18-turn coil in 1000 × 48 AWG litz had 0.35 Ω; the table below is for that old pitch, and the
wider pitch here narrows the gap a little.

At 3 MHz the noise comes mostly from the coil, so SNR goes as B1 per √W. The losses outside the winding
are the same for either wire, so they narrow the gap:

| Capacitor Q | 14 AWG SNR vs litz |
|---|---|
| ideal | 61 % |
| 5000 | 66 % |
| **2000 (assumed here)** | **71 %** |
| 1000 | 76 % |

Losses from the sample and from coupling to the gradient coils and magnet narrow it further. Expect about
70–80 % of the litz SNR in practice. High-Q C0G parts (e.g. Murata GQM, Johanson high-Q) are the cheapest
way to win back some Q. The cap Q is the `cap_Q` input in `rf_12cm_spec.m`.

## Why 18 turns

`candidates.txt` optimises the turn positions (over the 120 mm sphere, at the 4.46 pitch) for 14–22 turns with
the outermost turn centre at most 69, 75 or 80 from the middle, and evaluates the real windable paths
(Q and B1 per √W given as coil only / with Q 2000 capacitors):

| Turns | Length | Wire | Q | B1 per √W | worst over 110 / 120 mm | volume of 120 mm sphere within ±5 % / ±10 % |
|---|---|---|---|---|---|---|
| 14 | 133 | 5.8 m | 563 / 439 | 141 / 125 µT | 6.4 / 19 % | 91 / 99.6 % |
| 16 | 132 | 6.6 m | 625 / 476 | 152 / 133 µT | 7.8 / 16 % | 85 / 98.2 % |
| 18 (ends at ±69) | 140 | 7.4 m | 662 / 498 | 159 / 138 µT | 6.8 / 12 % | 90 / 100 % |
| **18** | **149** | **7.5 m** | **641 / 486** | **152 / 132 µT** | **4.1 / 13 %** | **98 / 99.9 %** |
| 20 | 152 | 8.3 m | 690 / 513 | 158 / 136 µT | 4.2 / 10 % | 97 / 100 % |
| 22 | 152 | 9.1 m | 739 / 539 | 173 / 148 µT | 5.2 / 9 % | 98 / 100 % |

18 turns over 149 mm gives the old design's uniformity for the least wire. With the ends held at ±69 (the old
length) the wider pitch fits fewer turns in each end cluster and the 110 mm sphere gets worse (6.8 %).
Other choices: `N=20; z_max=0.075; export_rf_solenoid`.

The turns cannot be evenly spaced. The optimum puts 6 turns at the minimum pitch at each end, which
replaces the field a longer coil would add, and spreads the rest out in the middle.

## How it's wound

See `figures/unrolled.png` (the former unrolled at true scale, centred on the seam) and `figures/B1_maps.png`
(B1 in the x-z and y-z planes, with the wire drawn to scale).

1. **Return first.** A solenoid's two ends are at opposite ends of the coil, so one has to come back. It runs
   directly under the turns, in a slot along **theta 92.2°** (just past the seam at 90°, inside the jog window),
   centre at r 62.35, 2.65 below the OD. The slot floor is 3.51 below the OD, which leaves **1.49 of plastic**
   inside. Start at the port (z +83.7): the return goes straight down the slot to z −82.3, then turns in a U of
   8.6 mm radius below the coil (lowest point z −90.8) and comes up, rising to the surface (cosine in depth) along
   the U, into the groove of the last ring at theta 69°. Glue it in. It surfaces again just above the first jog.
2. **Rings and jogs, from the −z end up.** Each turn is a ring at constant z, flush in its groove. The step to the
   next turn is a 46.5 mm (41.5°) **jog**, raised-cosine in z and centred on the seam, long enough that the largest
   step (20 mm) keeps an 8 mm bend radius. All **17 jogs cross over the return**, enamel touching it, and nothing
   ever goes under a wire already in place. Neighbouring grooves are at least 4.43 apart square to the wire,
   jogs included (4.46 between rings). Winding from the −z end, the coil runs clockwise seen from +z; at the top the
   last ring turns up into the port with an 8 mm arc (the wire start, theta 103.6°, z +83.7).
   The return and a jog over it differ by at most a few hundred volts during a pulse; heavy-build enamel is rated in kV.
   Near theta = 90° the return's near field points along B0, which does nothing in RF, and under the seam it
   cancels the jogs' axial current.
3. **Port** at the +z end, z 83.7, between the return (theta 92.2°) and the wire start (theta 103.6°),
   12.8 mm apart. The tune/match board connects here.
4. **Capacitors in the winding** (`caps.csv`): just two, both on middle turns where there is plenty of room.
   **C1** is at theta 151°, z +31.4; **C2** at theta 62°, z −31.4. These are the outermost of the widely spaced middle
   turns, 14–20 from their neighbours. Each is two **non-magnetic case 1111** C0G parts (2.79 × 2.79 × 2.0 mm)
   **side by side**, **in line with the wire**: the wire is cut, and the caps sit between its two ends. The pocket is
   7.0 wide (across the wire) × 8 long (along it) × 2.3 deep below the design surface (mri_cad `rf.cap_pocket_*`), so a
   2.2 mm (max) part's top is 0.1 under the wire's top and the wire centre meets the end terminations 1.43 above the
   floor; 2.7 of plastic is left under the pocket and about 9 beside it. Each cut wire end runs up to the end
   terminations and is butt-soldered across both caps. They must be non-magnetic: they sit about 5 mm from the sample,
   where an ordinary nickel-barrier MLCC is of order 500 ppm of B0 locally (mri_cad `rf/match/README.md`).
   The loop splits into 3 chunks (port→C1 2.48 m, C1→C2 2.33 m, C2→port 2.64 m incl. the return), equal to ±6 %.

## Capacitors and voltages

The loop needs 104 pF in series in total. It is split in 3 equal shares so the three points see about the same
voltage: C1, C2 and the port network (tune + match, about 312 pF equivalent). 312 pF is the value for an unloaded
coil in free space. Each site is built as **Knowles Syfer 111121K00221GQTAF9LM (220 pF) + 111121K00910GQTAF9LM
(91 pF)**, 1 kV C0G, ±2 %, non-magnetic (copper barrier, tin plated), case 1111: 311 pF, 0.35 % under the design
(about +3.6 kHz, taken up by the match board's coarse bank). `caps.csv`'s `C_each_design_pF` is the design value
(half the site's 312 pF), not the parts, which are unequal. Put the trimming on the match board, and tune on the bench. The gradient coils 1 mm outside the former (there is no RF shield) will lower L and
shift the tuning.

Voltage across each cap: 166 V peak per A peak. The two caps side by side share the current, half each.
A 100 µs hard 90° pulse needs 58.7 µT rotating, 117 µT linear, so 1.24 A peak, about **205 V per cap** and
0.8 W of loss in the coil and caps. A 50 µs pulse needs about 410 V. Use caps rated **1 kV**.

**2 caps instead of 3:** easier to build (no caps in the tight end clusters, nothing stacked), one fewer pair of solder
joints, and the same total cap loss (the caps' reactances always add up to ωL). The cost is about a third more
voltage per cap and along the winding. Setting `num_breaks = 4` in `rf_12cm_spec.m` gives a 3-cap version.

## How B1 is computed

The wire centreline is cut into straight pieces about 1.1 mm long (1° of arc). The field is summed with the
exact finite-segment Biot-Savart formula (`biot_savart.m`). This is quasi-static, which is valid because the
wavelength (98 m) is far longer than the 7.5 m of wire and the caps keep the current nearly uniform.
B1 is `√(By² + Bz²)`; Bx is along B0 and does nothing in RF.
The turn positions are optimised with exact ring fields (elliptic integrals, `loop_field_rz.m`).

Resistance: `wire_ac_resistance.m`, exact Bessel solutions for a round wire, for its own current (skin) and in
the transverse field of all the other turns along the whole loop (proximity). Capacitor loss: the caps'
reactances add up to ωL, so they add ωL / `cap_Q`.

## Not modelled

Sample loss, coupling to the gradient coils and magnet, and solder joints. All of these add to R and lower Q.

## Files

| File | What it is |
|---|---|
| `wire_path.csv` | Wire centreline, one row per point from the port around the coil (`part`: lead / ring / jog), then the return (`return`, from the end of the last ring round the U turn and up to the port), with depth below the OD |
| `turns.csv` | Ring z positions |
| `caps.csv` | Positions and design values of C1 and C2 (`C_each_design_pF`: half the site value; the parts are 220 + 91 pF) |
| `design_summary.txt` | Everything above, as numbers |
| `figures/unrolled.png`, `figures/B1_maps.png` | Unrolled former; B1 deviation maps in the x-z and y-z planes |
| `candidates.txt` | Windable candidates: turn count and length, real paths |
| `sweep.txt` | Older turn-count/length sweep at the 2.53 pitch (ring model) |
| `rf_solenoid_N18.mat` | Full result: path, return, caps, field, L, R |

Code: `Examples/export_rf_solenoid.m` (optimises the turns and builds the windable path). Sub-functions:
`rf_12cm_spec.m` (all inputs: wire, cap count and stacking, cap Q, return type), `optimize_solenoid_turns.m` (fmincon minimax over the
sphere, exact ring fields from `loop_field_rz.m`), `build_rf_windable_path.m` (the hand-windable path; the older
`build_rf_solenoid_path.m` has sharp lead corners and 2.53 pitch), `evaluate_rf_solenoid.m`.
The litz version (1000 × 48 AWG, foil return) is in commit e2b7881.
