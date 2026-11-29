# 12 cm Halbach RF coil: variable-pitch solenoid of 14 AWG on a printed former

72 mT Halbach, B0 along x, bore along z → proton frequency **3.0656 MHz**. A solenoid along the bore
gives B1 along z, which is already perpendicular to B0, so no birdcage or saddle is needed.

Magnet frame as in `designs/12cm`: **x = B0, z = bore**, theta measured from +x toward +y. Lengths in mm.

The imaging volume is a **120 mm sphere that touches the former's inner wall** (ID 120). So nothing can go
inside the bore, and the edge of the sphere at the coil's midplane is only 4.1 mm from the turns.

## The design (18 turns)

| | |
|---|---|
| Former | ID 120, OD 130, printed; fits inside the Z gradient former (ID 132) |
| Wire | **14 AWG heavy build magnet wire**, the same as the gradient coils: 1.628 bare, 1.732 max over the enamel (NEMA MW1000) |
| Groove | on the outside, wire flush: 1.73 deep, ~1.8 wide, 3.27 of plastic under it; turn (centre) radius 64.13 |
| Turns | 18, ring centres at z = ±69.02, ±66.49, ±63.96, ±61.43, ±58.89, ±56.36, ±30.36, ±17.02, ±5.09 (`turns.csv`) |
| Pitch | 6 turns at the 2.53 minimum (0.8 plastic between grooves) at each end; 26.0, 13.3, 11.9, 10.2 towards the middle |
| Length | 139.8 over the wire, leads to ±73.0 |
| Wire length | 7.26 m coil + 0.18 m return |
| Return | the same wire, in a slot directly under the turns at theta = 90° (the seam) |
| L | 28.4 µH |
| R at f0 | coil 0.91 Ω (DC 0.06 Ω); + 0.27 Ω for capacitors of Q 2000 → **1.18 Ω** |
| Q | 600 for the coil alone, **≈ 460 with the capacitors**; sample, gradient coils and magnet not included |
| B1 | 94.7 µT per A at the centre (perpendicular to B0); 140 µT per √W for the coil alone, **123 µT per √W with the capacitors** |
| Tuning | 95 pF around the loop, in **3 equal shares of 284 pF**: **C1, C2 in the winding (2 × ~142 pF 1206 C0G side by side, in parallel)**, and the port's tune/match network; 183 V peak per A peak across each |

B1 (the field perpendicular to B0) of the real wire path, including the jogs and the return:

- **96.9 % of the 120 mm sphere's volume is within ±5 % of the centre value, and 99.8 % is within ±10 %.**
- Worst case over a sphere, `(max−min)/(max+min)`:

| Sphere diameter | 80 | 100 | 110 | 116 | 120 |
|---|---|---|---|---|---|
| spread | 0.75 % | 2.3 % | 4.0 % | 6.8 % | 14 % |

The worst points are in a thin shell against the wall, between turns. There each turn's own field
dominates, and moving turns can't fix that. For RF this matters much less than for gradients. A B1 that is
10 % off turns a 90° pulse into 99°, which loses about 1.2 % of the signal.

## 14 AWG instead of litz

At 3.07 MHz the current only flows in the outer 38 µm of a solid wire (the skin depth). The field of the
neighbouring turns crowds it further (proximity effect), so 14 AWG has **15× its DC resistance** here.
The same 18-turn coil in 1000 × 48 AWG litz had 0.35 Ω.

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

`sweep.txt` gives the optimum turn positions, optimised over the 120 mm sphere, for 4–30 turns and lengths of 100–160 mm.
`candidates.txt` evaluates the real paths (Q and B1 per √W given as coil only / with Q 2000 capacitors):

| Turns | Length | Wire | Q | B1 per √W | worst over 110 / 120 mm | volume of 120 mm sphere within ±5 % / ±10 % |
|---|---|---|---|---|---|---|
| 12 | 130 | 4.9 m | 468 / 380 | 122 / 110 µT | 7.2 / 22 % | 92 / 98.6 % |
| 16 | 130 | 6.5 m | 572 / 445 | 141 / 124 µT | 6.0 / 15 % | 92 / 99.8 % |
| **18** | **140** | **7.3 m** | **602 / 463** | **140 / 123 µT** | **4.0 / 14 %** | **97 / 99.8 %** |
| 22 | 143 | 8.9 m | 687 / 511 | 154 / 133 µT | 4.2 / 9 % | 96 / 100 % |
| 28 | 157 | 11.3 m | 775 / 559 | 162 / 138 µT | 2.8 / 5.7 % | 100 / 100 % |

18 turns gave the best uniformity for the wire it uses. Other turn counts: `N=22; export_rf_solenoid`.

The turns cannot be evenly spaced. The optimum puts 6 turns at the minimum pitch at each end, which
replaces the field a longer coil would add, and spreads the rest out in the middle.

## How it's wound

See `figures/unrolled.png` (the former unrolled at true scale, centred on the seam) and `figures/B1_maps.png`
(B1 in the x-z and y-z planes, with the wire drawn to scale).

1. **Return first.** A solenoid's two ends are at opposite ends of the coil, so one has to come back. The 14 AWG
   wire is thin enough to run directly under the turns. It lies in a slot along **theta = 90°** (the seam), with its
   centre at r 62.35, 2.65 below the OD. The slot floor is 3.51 below the OD, which leaves **1.49 of plastic**
   inside. The slot is open from the outside, so the wire is laid in before winding. Its path: from the bottom
   lead (theta 75°, z −73.0) along z = −73.0 to theta 90°, axially up to z +73.0, along z = +73.0 to theta 99.6°,
   then up to the port.
2. **Rings and jogs.** Each turn is a ring at constant z, flush in its groove. The step to the next turn happens in
   a 30° "jog" (34 mm of arc), raised-cosine in z and centred on the seam. So all **17 jogs cross over the return**,
   enamel touching it, just like the gradient-coil crossings. The grooves elsewhere are plain circles. Neighbouring
   grooves are at least 2.53 apart everywhere, jogs included. Winding goes counter-clockwise seen from +z, from the
   +z end (wire start at theta 105°, z 73.0) to the −z end (wire end at theta 75°, z −73.0).
   The return and a jog over it differ by at most a few hundred volts during a pulse; heavy-build enamel is rated in kV.
   Theta = 90° is where the return's near field points along B0, which does nothing in RF. Under the seam it also
   cancels the jogs' axial current.
3. **Port** at the +z end, z 73.0, between the wire start (theta 105°) and the return coming up (theta 99.6°),
   6 mm apart. The tune/match board connects here.
4. **Capacitors in the winding** (`caps.csv`): just two, both on middle turns where there is plenty of room.
   **C1** is at theta 147°, z +30.4; **C2** at theta 68°, z −30.4. These are the outermost of the widely spaced middle
   turns, 13–26 from their neighbours. Each is two 1206 **side by side**, **in line with the wire**: the wire is cut,
   and the caps sit between its two ends, at the wire's own height. The pocket is 4.0 wide (across the wire) × 8 long
   (along it) and as deep as the groove (1.78), so the caps sit on the same floor as the wire, which leaves 3.2 of
   plastic. The two caps lie parallel to the wire, one beside the other, and each cut wire end runs up to the end
   terminals and is butt-soldered across both of them. The pocket's edge is more than 10 from the next groove.
   The loop splits into 3 chunks (port→C1 2.48 m, C1→C2 2.34 m, C2→port 2.62 m incl. the return), equal to ±6 %.
   Exact thirds would put the caps inside the tight end clusters; the middle turns closest to them were used instead.

## Capacitors and voltages

The loop needs 95 pF in series in total. It is split in 3 equal shares so the three points see about the same
voltage: C1, C2 and the port network (tune + match, about 284 pF equivalent). 284 pF is the value for an unloaded
coil in free space. Use for example **2 × 140 pF** (or 150 + 130) C0G/NP0 1206 per cap, put the trimming on the match
board, and tune on the bench. The gradient coils 1 mm outside the former (there is no RF shield) will lower L and
shift the tuning.

Voltage across each cap: 183 V peak per A peak. The two caps side by side share the current, half each.
A 100 µs hard 90° pulse needs 58.7 µT rotating, 117 µT linear, so 1.24 A peak, about **230 V per cap** and
0.9 W of loss in the coil and caps. A 50 µs pulse needs about 450 V. Use caps rated **1 kV**.

**2 caps instead of 3:** easier to build (no caps in the tight end clusters, nothing stacked), one fewer pair of solder
joints, and the same total cap loss (the caps' reactances always add up to ωL). The cost is about a third more
voltage per cap and along the winding. That adds roughly 1 % to the loss through the PETG and enamel (the
turn-to-turn fields, the largest part, don't depend on the caps). It also couples a little more electric field into the
sample and the gradient coils, so the tuning shifts a bit more with the load. Setting `num_breaks = 4` and
`caps_stacked = true` in `rf_12cm_spec.m` gives the 3-cap version (C1 and C3 stacked in the end clusters, 137 V per A).

## How B1 is computed

The wire centreline is cut into straight pieces about 1.1 mm long (1° of arc). The field is summed with the
exact finite-segment Biot-Savart formula (`biot_savart.m`). This is quasi-static, which is valid because the
wavelength (98 m) is far longer than the 7.4 m of wire and the caps keep the current nearly uniform.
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
| `wire_path.csv` | Wire centreline, one row per point from the port around the coil (`part`: lead / ring / jog), then the return (`return`), with depth below the OD |
| `turns.csv` | Ring z positions |
| `caps.csv` | Positions and values of C1 and C2 |
| `design_summary.txt` | Everything above, as numbers |
| `figures/unrolled.png`, `figures/B1_maps.png` | Unrolled former; B1 deviation maps in the x-z and y-z planes |
| `sweep.txt`, `candidates.txt` | Turn-count/length sweep (ring model), real-path candidates |
| `rf_solenoid_N18.mat` | Full result: path, return, caps, field, L, R |

Code: `Examples/rf_solenoid_sweep.m`, `rf_solenoid_candidates.m`, `export_rf_solenoid.m`. Sub-functions:
`rf_12cm_spec.m` (all inputs: wire, cap count and stacking, cap Q, return type), `optimize_solenoid_turns.m` (fmincon minimax over the
sphere, exact ring fields from `loop_field_rz.m`), `build_rf_solenoid_path.m`, `evaluate_rf_solenoid.m`.
The litz version (1000 × 48 AWG, foil return) is in commit e2b7881.
