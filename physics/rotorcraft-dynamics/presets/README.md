# Presets of published rotors

This directory compares the program's blade with two published rotors, HART-II and HART-I, item by item. It is the
evidence for the Set up tab's presets. `hart_reference.py` reads DLR's data, checks it against itself, fits the
program's blade element to DLR's airfoil table, and writes `hart_reference.json` and `hart_reference.txt`.

The Python scripts named below, which read DLR's data, modelled the blade independently, reproduced the program's
blade element from a run's records, computed the prescribed wake's table, compared the runs with the measurements and
built the page's versions, were removed on 2026-12-05. Git history keeps them: commit f074e38 is the last that holds
them. Each item below keeps its script's name as the history of how its record was made, and the records stay
(`hart_*.txt`, `hart_*.json`, `hart_*.jsonl`, the figures). The published measurements and computations that
`hart_baseline_comparison.py` held as tables, read from the papers' tables and figures, are in
`hart_baseline_published.txt`.

The first argument is the extracted directory of DLR's
[rotor definition data](https://www.dlr.de/en/site/hart-ii/workshop-data-overview/rotor-definition)
([zip](https://www.dlr.de/en/site/hart-ii/workshop-data-overview/rotor-definition/rotor_definition_data.zip/@@download/file)).
The second is AFDD's spreadsheet of the same zip, `hart2_blade_input_rel2.xls`, converted to CSV by LibreOffice.
DLR's files are not committed. `hart_reference.json` transcribes their values, each with its file.

## Sources

- DLR's `properties`, `structprop-hart2`, `structprop-hart1`, `NACA23012.C81`, `n23012.f` (its DATA statements, read
  and not compiled) and `root_geometry.eps` (van der Wall, 3 July 2007).
- AFDD's spreadsheet, sheet `bld_inp`. Its log records three changes: digitized from MBB's documentation (2002), "fixed
  pre-twist, adjust root stiffness to match frequencies" (2003), and "remove the radii of gyration" (2008).
- Lim et al., [HART-II: Prediction of Blade-Vortex Interaction Loading](https://rotorcraft.arc.nasa.gov/Publications/files/Lim_ERF03.pdf),
  29th European Rotorcraft Forum, 2003, paper 18. It gives the test, the shake test of torsion and CAMRAD II's
  frequencies.
- Kumar, Viswamurthy and Ganguli,
  [Correlation of helicopter rotor aeroelastic response with HART-II wind tunnel test data](https://dspace-erf.nlr.nl/server/api/core/bitstreams/da1a87b2-2a17-40da-be2c-cb58aefcef6b/content).
  Its Table 4 gives DLR's finite element frequencies at 109.0 rad/s.
- Kalow et al., [Manufacturing of a next generation active twist helicopter rotor blade](https://elib.dlr.de/224495/1/AHS_2018_Kalow_Final.pdf),
  AHS 74th Annual Forum, 2018. It describes the STAR rotor's hub.
- DLR's [blade motion data](https://www.dlr.de/en/site/hart-ii/workshop-data-overview/blade-motion)
  ([zip](https://www.dlr.de/en/site/hart-ii/workshop-data-overview/blade-motion/blade_motion_data.zip/@@download/file))
  and [rotor trim data](https://www.dlr.de/en/site/hart-ii/workshop-data-overview/rotor-trim)
  ([zip](https://www.dlr.de/en/site/hart-ii/workshop-data-overview/rotor-trim/rotor_trim_data.zip/@@download/file))
  of the HART-II workshop: each blade's measured motion (`Blade_Motion_Measured`), AFDD's computed motion and the trim
  file `BL-trim`. They are not committed; `hart_baseline_comparison.py` reads `Blade_Motion_Measured` as its fourth
  argument.

## HART-II against the program

The program's values are its defaults (`--describe`, cbfa49e). "Preset" means that a page preset can set the value
today. "Program" means that the program needs a change, which waits on the user's word. The beam of stations (below,
2026-12-02) closes the rows of the attachment, the root region, the section, the mass moments, the offsets of the
centre of mass and the structural pretwist.

| Item | Literature | Source | Program today | Remedy |
|---|---|---|---|---|
| Blades | 4 | properties | 4, fixed | same |
| Radius | 2.0 m | properties | `tip` 2.0 | same |
| Root cut-out, where the airfoil begins | 0.44 m | properties, root_geometry | `root` 0.44, fixed | same |
| Chord | 0.121 m | properties | `chord` 0.121 | same |
| Linear twist and its zero | −8°/R, zero at 1.5 m | properties | `twist` −8, zero at 0.75 R | same |
| Sense of rotation | counter-clockwise viewed from above | properties | +`speed` about +z, z up | same |
| Speed | 109.0 rad/s; AFDD 109.0132 (1041 rpm) | properties, AFDD | `speed` 109.12 | preset |
| Lift slope | 6.9146 per rad | NACA23012.C81, Mach 0.4808, −4° to 8°; n23012.f gives 6.8978 | `lift_slope` 5.73 | preset |
| Drag polar | 0.01017, −0.00252, 0.2509 | the same fit | NACA 0012's 0.0081, −0.0216, 0.4 | preset |
| Zero-lift angle | −1.10° | the same fit | none: the lift is a α | program |
| Air density | not stated in the sources read | | 1.225, fixed | open |
| Precone | 2.5° | properties | none | program |
| Where the blade is attached | bolt at 0.15 m; pitch bearing at 0.075 m, control stiffness 400 N m/rad, pitch arm 0.063 m | properties, AFDD, Lim et al. | clamped at 0.44 m | program |
| Root region, 0 to 0.44 m | its own stiffness and mass at 9 stations; a strap of 44 × 16 mm at 0.198 m and 68 × 14.52 mm at 0.39 m | structprop-hart2, root_geometry | absent | program |
| Section outboard of 0.44 m | m 0.95 kg/m, EA 1.17e7 N, EI_flap 250, EI_lag 5200, GJ 160 N m² | structprop-hart2 | 6.05, 1.694e8, 5647, 206,682, 7783 | program |
| Mass moments outboard | edgewise 0.00073, flapwise 0.000017, polar 0.000747 kg m | structprop-hart2 | 0.0074, 0.00020, 0.0076 | program |
| Offsets outboard | CG 5.5 mm aft of the elastic axis; tension axis 0.3 mm ahead of it; elastic axis 5.35 mm ahead of the quarter chord | structprop-hart2 | all zero | program |
| Structural pretwist | 4.24° to 0.44 m, then −8 (r/R − 0.75) to −2.0° | structprop-hart2, AFDD | an untwisted beam | program |
| Blade mass and Lock number | 2.24 kg; 8.06 (DLR) or 5.25 (AFDD) | properties, AFDD | 9.438 kg from 0.44 m; 0.851 | follow from the section |

**A rectangle cannot be HART-II's section.** Matching EA, EI_flap and EI_lag needs a section of 73.0 by 16.0 mm with
E = 1.001e10 Pa. Matching GJ then needs ν = 1.693, beyond the isotropic limit of 0.5. The polar mass moment would
still be 0.000443 kg m, against 0.000747.

**The program's blade vibrates far from HART-II's frequencies.** The program's uniform blade of 2 cm at 109.12 rad/s
(`fan_reference/term_stiffness_fractions.txt`) has these frequencies, against DLR's finite element values at 109.0 rad/s:

| Mode | DLR | Program | Ratio |
|---|---|---|---|
| lag 1 | 0.782 | 2.5709 | 3.29 |
| flap 1 | 1.125 | 1.3160 | 1.17 |
| flap 2 | 2.835 | 3.9110 | 1.38 |
| torsion 1 | 3.845 | 9.6585 | 2.51 |
| lag 2 | 4.592 | 15.4774 | 3.37 |
| flap 3 | 5.168 | 8.6563 | 1.67 |

All values are per revolution. HART-II's blade is soft in-plane, with lag 1 below one per revolution. The program's
blade is stiff in-plane.

**The published torsion targets disagree by 5 per cent.** DLR's finite elements give 3.845. CAMRAD II with the
control stiffness of 400 N m/rad gives flap 1.11, lag 0.78 and torsion 3.65 (Lim et al., AFDD). The torsion measured
by the shake test, then calculated with rotation, is 3.62 to 3.77 for the four blades. The sources read do not state
whether DLR's model has the control stiffness. Kumar et al. label DLR's values "Experimental result" in their figures,
whereas their text states that DLR computed them.

## The data, checked against itself

- **The tables agree.** AFDD's tables equal DLR's `structprop-hart2` at all 11 stations: the offsets, the four
  stiffnesses, the mass and its three moments. AFDD's twist table follows 4.2° to 0.44 m and −8 (r/R − 0.75) beyond.
- **The scalars differ in three places.** The speed is 109.0132 rad/s in AFDD's sheet and 109.0 in DLR's file. The
  Lock number is 5.25 against 8.06. The tab is 5.0 by 1.0 mm against 5.4 by 0.8 mm. Lim et al. state a 5.4 mm tab.
- **One interpretation of the mass table comes closest to DLR's blade mass.** The stepwise table, each station's value
  to the next, integrated from the pitch bearing gives 2.2266 kg against DLR's 2.24 kg. Linear interpolation gives
  2.1388 kg.
- **The Lock number fits AFDD's value.** The mass table, sea-level air and a lift slope of 5.73 give 5.33, near
  AFDD's 5.25. No interpretation tried reproduces DLR's 8.06.
- **DLR's radii of gyration do not reproduce its mass moments.** Outboard, m km_e² is 3.32e-6 against a flapwise
  moment of 1.7e-5. AFDD removed these radii in 2008. The presets use the mass moments.
- **HART-I's KP2 column is 10.3 times smaller than its ITHETA column implies.** The presets use ITHETA.
- **The two airfoil sources agree in lift at the preset's Mach number.** At Mach 0.4808, n23012.f ("wind tunnel data
  uncorrected") gives a slope of 6.8978 per rad against the C81 table's 6.9146, within 0.24 per cent, and a zero-lift
  angle of −1.117° against −1.103°. Their d2 differ by 4.5 per cent. At Mach 0 their slopes differ by 4 per cent (6.2364
  against 5.9934). The C81 table's header states no correction, so DLR's files do not say which source is corrected.
- **The root region is tuned.** AFDD adjusted its stiffness to match frequencies in 2003. Its values are therefore
  not measurements.

## Other published rotors

The program can represent a rotor with four blades (its solidity is 4c/(πR)), cantilevered blades, hover, and a public
structure and airfoil.

- **HART-I passes, with HART-II's limits.** It is DLR's earlier test of a Mach-scaled Bo-105 model rotor of the same
  radius and chord, in the same zip. Its outboard
  section has EI_flap 225, EI_lag 6900 and GJ 115 N m². Its blade from the pitch bearing weighs 2.2176 kg by the
  file's stated cells. NASA/CR-2012-216039 (Jung and Lau) measured HART I's blades in the laboratory. That report
  has not been read here.
- **STAR fails: its hub is articulated.** Kalow et al. write that the blades "are arranged in an articulated hub". Its
  Table 1 gives one value per property, not a distribution along the span.
- **Caradonna and Tung's rotor (NASA TM 81232, 1981) fails: it has two blades.**
- **UH-60A fails: its hub is articulated.** These two are standard facts, not checked against a document in this work.
- **The full-scale Bo-105 is not included.** No tabulated structure was found. Scaling HART-II by DLR's factors (2.456
  in radius, 2.231 in chord) would be derived data, not published data.

## What an exact preset needs

The section is the root cause. Every structural row above follows from one restriction. The program integrates
the section's integrals for one solid rectangle of one isotropic material, from the chord, the thickness, the density,
the modulus and Poisson's ratio. The general rule integrates the section's
density and stiffness against 1, y, z, y², z² and yz, which gives m, the offsets, the mass moments, EA, EI_flap and
EI_lag. GJ comes from the section's warping problem. The beam's Lagrangian would read these moments as fields of the
span, whatever produced them: the rectangle's closed form (the default, unchanged), a published table (HART-II,
HART-I), or a section analysis. The other changes follow:

1. **The section's constants as fields of the span**, with the offsets coupling flap, lag and torsion. The written beam
   reads, beyond m, EA, EI_flap, EI_lag and GJ, the three mass moments, a tension-torsion constant (`polar`), a
   fourth-order constant of the twist (`quartic`) and a warping constant (`warping`). They fall into three groups:
   - **Published by DLR:** m, EA, EI_flap, EI_lag, GJ, the three mass moments, and the offsets of the CG, the tension
     axis and the elastic axis.
   - **Derived exactly from published values:** the tension-torsion constant. Its integral of E (y² + z²) about the
     tension axis equals EI_flap + EI_lag, 5450 N m² outboard. It stiffens torsion under the blade's tension, so torsion
     1 depends on it.
   - **Not published, so each needs a stated default:** the fourth-order constant, the integral of E (y² + z²)², and
     the warping constant E Γ.
2. **The structural root separate from the aerodynamic root:** the beam from the hub, where DLR's tables begin, with
   the root region's constants; its torsion restrained at the pitch bearing (0.075 m) by the control stiffness, a law
   there; and the blade element from 0.44 m.
3. **Precone and structural pretwist** in each blade's rest placement.
4. **A zero-lift angle** in the blade element.
5. **Each new entry defaults to today's behaviour**, so that the recorded sweep and pages v49 and v50 reproduce byte for
   byte.

**Where the change goes depends on the laws.**
- **The generated beam needs only physics/.** It keeps its material as scalars in `physics/body/elastic_hypotheses.f90`.
  Its law reads the axial and the shear moduli alone, (E/2) e11² + 2G (e12² + e13²), integrated over the section, so
  material fields over the section can extend it there.
- **The written beam needs src/.** Its constants are computed from the chord and the thickness in
  `src/operation_elasticity.f90`, so the change would touch src/.
- **A HART-II preset that sets `laws = generated` stays out of src/.** The new entries, the root, precone and the
  zero-lift angle belong in `rotorcraft_dynamics.f90`. Either path needs an install.

**The acceptance test:** the fan plot at 109.0 rad/s against DLR's six frequencies, and against CAMRAD II's three with
the control stiffness. A run with tabulated constants has no section geometry for stress points, so it would report no
von Mises stress or failure index.

**Status, 2026-12-02.** The beam of stations (the next section) closes item 1 with DLR's constants and the exact
tension-torsion constant. It leaves out the fourth-order and the warping constants, since its torsion is of the second
order, and the tension axis's offset of 0.3 mm. It also closes item 2, apart from the blade element's start at 0.44 m,
and the pretwist of item 3. Commit 0ba7b08 closes that start, the precone of item 3 and item 4. Both meet item 5, and
both are changes of the written beam, in the program installed on 2026-12-02 at 10:06:05 EST.

## The beam of stations

`section = stations` gives a beam of the written laws the constants of a built section, tabulated along the span, in
place of the solid rectangle. It is the closure the section above calls for. The beam's Lagrangian reads the
section's constants as fields of the span, whatever produced them. The default table is HART-II's `structprop-hart2`,
so a HART-II blade needs `section = stations` and `root = 0`.

- **The entries.** `stations` is a table, a row a station: the radius, the mass per unit length, EA, EI_flap, EI_lag,
  GJ, the flapwise and the edgewise mass moments about the elastic axis, the offset of the centre of mass toward the
  leading edge, and the pretwist in degrees. `bearing` is the radius of the pitch bearing, 0.075 m.
  `control_stiffness` is the pitch control's stiffness there, 400 N m/rad; 0 means a rigid control. `root` now
  reaches down to 0, the shaft's axis.
- **The strain energy.** Each constant is linear between the stations. The curvatures turn with the pretwist θ:
  κ_f = w″ cos θ − v″ sin θ and κ_l = v″ cos θ + w″ sin θ. The energy is
  (1/2)[EA ε² + EA k_A² ε (φ′² + 2θ_p′φ′) + EI_f κ_f² + EI_l κ_l² + GJ φ′²], with ε = u′ + (v′² + w′²)/2 and θ_p
  the stations' pretwist alone. The term in θ_p′φ′, the tension's moment that untwists a pretwisted blade, came
  later (the item on the tension's untwisting, in the last section). The tension-torsion constant EA k_A² = EI_f +
  EI_l is exact from DLR's values. The torsion is of the second order, so the twist's slope is free at the root.
- **The kinetic energy.** The mass is placed at the centre of mass, at the offset e along the chord turned by θ + φ.
  The moments about the centre of mass are the polar moment minus m e², the flapwise moment, and the edgewise moment
  minus m e². With m e² they return DLR's moments about the elastic axis. The polar moment is the sum of the flapwise
  and the edgewise moments, as in DLR's table at every station.
- **The arm and the control.** The arm inside the bearing belongs to the hub and does not pitch. It has no moments of
  inertia about the span, and its centre of mass lies on the axis. The control is the energy k φ²/2 at the bearing,
  spread over the element that ends there, a quarter of the points' greatest spacing. GJ follows the table across the
  bearing, so the C1 basis meets no kink. A soft segment of GJ in its place converged slowly, because a C1 basis does
  not resolve the kink of φ′ at its ends.
- **The points.** The mesh has a point at every station, at the bearing and at the start of the spring's element.
  The shelf's `body_mesh` takes a finite-element beam's points at listed places for this. Between them the points
  are even, at most (tip − root)/(span_points − 1) apart.
- **The limits.** A beam of stations is a finite-element beam of the written laws, with `strips = 1` and
  `study = physics`. The stations state no fibres of the section, so a run reports no stress and no failure index,
  and writes no stress record. The tension axis's offset of 0.3 mm from the elastic axis is not modelled.

**The defaults reproduce the previous program's records.** Two setups ran on the previous program and on this one:
the written beam by finite elements, and the generated beam by isogeometric analysis, each at 109.12 rad/s over one
revolution of 40 steps. Their full records (66 records each) and free-vibration records are equal record by record. The
only difference is the setup record's new entry, `section = rectangle`. The logs agree line by line apart from their
timings.

**Verification: the program agrees with an independent model within 0.18 per cent.** `hart_beam_model.py` is a
linear model of the same blade, written for this comparison. Its first section uses the program's points, spring and
arm. The program's frequencies come from its free-vibration record at 109.0 rad/s, 33 span points (37 points), and two
revolutions of 320 steps, through `fan_reference/extract_natural_frequencies.py` (setup `hart2_in_vacuo_setup.txt`,
record `hart_program_modes.txt`). The differences, program over model, in per cent:

| Configuration | lag 1 | flap 1 | flap 2 | torsion 1 | lag 2 | flap 3 | flap 4 |
|---|---|---|---|---|---|---|---|
| Mass moments (default) | +0.115 | +0.056 | +0.063 | +0.177 | +0.016 | +0.038 | +0.033 |
| Radii of gyration | +0.115 | +0.056 | +0.059 | +0.182 | +0.016 | +0.039 | +0.033 |
| No offset of the centre of mass | +0.116 | +0.056 | +0.049 | +0.002 | +0.020 | +0.038 | +0.032 |
| Rigid control | +0.115 | +0.057 | +0.052 | +0.147 | +0.015 | +0.039 | +0.033 |

The model linearizes about the straight blade under its tension. The program linearizes about its deformed
equilibrium, with a stretch of 2.1 mm and a lead of 8.4 mm at the tip. Without the offset, torsion agrees within
0.002 per cent.

**Validation against the published frequencies,** per revolution at 109.0 rad/s, the program's difference from each
source in brackets:

| Mode | Program, mass moments | Program, radii | DLR | UMARC/I | CAMRAD II, 400 N m/rad |
|---|---|---|---|---|---|
| lag 1 | 0.7824 | 0.7824 | 0.782 (+0.05%) | 0.783 (−0.08%) | 0.78 (+0.30%) |
| flap 1 | 1.1054 | 1.1054 | 1.125 (−1.74%) | 1.112 (−0.59%) | 1.11 (−0.42%) |
| flap 2 | 2.7481 | 2.7574 | 2.835 (−3.06%) | 2.843 (−3.34%) | not published |
| torsion 1 | 3.4502 | 3.6735 | 3.845 (−10.27%; radii −4.46%) | 3.844 (−10.25%) | 3.65 (−5.48%; radii +0.64%) |
| lag 2 | 4.5772 | 4.5773 | 4.592 (−0.32%) | 4.584 (−0.15%) | not published |
| flap 3 | 5.0174 | 5.0184 | 5.168 (−2.91%) | 5.189 (−3.31%) | not published |

- **Lag matches every source within 0.3 per cent.** Flap 1 matches CAMRAD II and UMARC/I within 0.6 per cent.
- **DLR's radii of gyration reproduce CAMRAD II's three frequencies within 0.7 per cent.** With the radii, the
  control stiffness that gives CAMRAD II's torsion of 3.65 is 389 N m/rad, against the published 400. With the mass
  moments it would be 611 N m/rad. The radii's polar moment outboard is 12 per cent below the mass moments'
  (0.000654 against 0.000747 kg m). AFDD removed the radii in 2008, after CAMRAD II's runs of 2003.
- **Flap 2 and flap 3 are 3 per cent below DLR and UMARC/I, and flap 1 is 1.7 per cent below DLR.** DLR's flap modes
  behave as if the blade were clamped in flap at the bearing. Clamped there, with each station's value up to the next
  station, the model gives DLR's flap 1, 2 and 3 within 0.16 per cent. DLR's lag modes behave as if the arm
  flexed from the shaft's axis: clamped at the bearing, lag 1 is 4.5 to 6.4 per cent high. The published data do not
  state a hub that is stiff in flap and soft in lag, so the program does not assume one.
- **DLR's torsion follows from neither inertia with the published control stiffness.** It needs 1049 N m/rad with
  the mass moments, or 555 with the radii. The sources read do not state DLR's control stiffness.
- **The default is DLR's table as published:** the mass moments, linear between the stations. Choosing the radii or a
  control stiffness from the frequencies would tune the model to one source. The radii are a setup away, as the
  `stations` rows with m km_e² and m km_z² for the flapwise and edgewise moments.

## Precone, the angle of zero lift and the air on the beam of stations

The second change completes HART-II's settings. `precone` rises every blade's span out of the hub's plane, and
`zero_lift` gives the blade element a cambered section. The blade element now loads a beam of either laws, so a
beam of stations bears the air.

- **Precone.** In degrees, 0 by default; HART-II's is 2.5. A flexible blade's axes turn about its chord: the span
  e1 = cos β e_r + sin β e_z, the normal e3 = −sin β e_r + cos β e_z, the chord unchanged (`blade_axes`). A rigid
  blade's centre of mass and moments of inertia turn with the same axes, and so do the scene's boxes and marks.
- **The angle of zero lift.** In degrees, 0 by default; HART-II's NACA 23012 gives −1.10 from DLR's C81 table at
  Mach 0.48. The lift is a(α − α0), and θ − α0 replaces θ in the inflow.
- **The blade element under the written laws.** It loads a beam of either laws. The airfoil begins at the caps'
  outer face, 0.44 m, HART-II's root cut-out, so a beam of stations from the shaft bears no load of the air inside
  it. The step at 0.44 m falls on a station. Under the written laws `lift_coefficient` has no effect, as before.
- **The root.** A root inside 0.44 m is refused unless a beam of stations takes in the arm from the hub.
- **A rigid blade in a run of stations** takes the stations' mass and moments rather than the rectangle's. They are
  integrated from the root to the tip by Simpson's rule on each piece, exact for linear tables, and the arm inside
  the bearing has no moment about the span. The offset of the centre of mass across the chord is left out. HART-II's
  rigid blade weighs 2.41405 kg, its centre of mass 0.8166 m from the shaft along its span.

**The defaults reproduce the previous program's records.** Three setups ran on the first build and on this one: the
written and the generated beams of the first build's regression, and the generated beam with the blade element and
the cap's pitch. Their records agree record by record and their logs line by line, apart from the new setup
entries. HART-II in vacuo at 109.0 rad/s (`hart2_in_vacuo_setup.txt`) changes only through its rigid blades, which
now weigh HART-II's 2.414 kg rather than the rectangle's 12.1 kg. The flexible blade's fields agree within 2e-8 of
their largest values, and its frequencies within 4.5e-4 per cent.

**The written beam bears the generated beam's loads.** The rectangle at 109.12 rad/s with a pitch of 8° and the
cap's pitch gives the generated beam's thrust, 886.4565962729001 N, to every digit. Its power, 13127.38447016975 W,
differs in the last digit.

**HART-II in hover matches an independent quadrature to every printed digit.** The setup `hart2_hover_setup.txt`
runs at 109.0 rad/s with a collective of 5° at 0.75 R, the setting's pitch, DLR's airfoil fit, the angle of zero lift
and the precone. The program gives 677.5914713773781 N and 10508.494280607498 W per blade, and
`hart_hover_check.py` gives 677.591471 N and 10508.494281 W. A collective of 5.7745° gives the test's
C_T/σ = 0.0571 (Lim et al. 2003) in hover: 804.45 N per blade, 3217.8 N for the rotor; 5.77° gives 803.70 N. The
test flew at μ = 0.15 in descent, which the program does not model.

**Precone lowers the frequencies by about 0.1 per cent.** At 2.5° (`hart2_precone_setup.txt`) the centrifugal load
bends the blade back toward the hub's plane. The tip droops 76.467 mm below the coned axis, and a static solve of the
reference model's terms gives 76.404 mm (`hart_precone_static.py`). The drooped tip is 10.9 mm above the hub's
plane, a cone of 0.31°. The frequencies per revolution at 109.0 rad/s:

| Mode | Mass moments, precone 0 | Mass moments, 2.5° | Change | Radii, precone 0 | Radii, 2.5° | Change |
|---|---|---|---|---|---|---|
| lag 1 | 0.7824 | 0.7814 | −0.121% | 0.7824 | 0.7815 | −0.112% |
| flap 1 | 1.1054 | 1.1040 | −0.129% | 1.1054 | 1.1040 | −0.129% |
| flap 2 | 2.7481 | 2.7449 | −0.118% | 2.7574 | 2.7540 | −0.122% |
| torsion 1 | 3.4502 | 3.4498 | −0.010% | 3.6735 | 3.6733 | −0.006% |
| lag 2 | 4.5772 | 4.5763 | −0.020% | 4.5773 | 4.5751 | −0.046% |
| flap 3 | 5.0174 | 5.0111 | −0.126% | 5.0184 | 5.0119 | −0.128% |
| flap 4 | 7.7472 | 7.7372 | −0.130% | 7.7480 | 7.7380 | −0.130% |

The size of the change matches the centrifugal tension, which falls with cos²β because each point turns at the
radius x cos β. The reference model linearizes about the straight blade, so it does not check the change itself.

**The fan.** The program and the reference model ran at six speeds, 0.2, 0.4, 0.6, 0.8, 1.0 and 1.1 of 109.0 rad/s,
on `hart2_in_vacuo_setup.txt` at each speed. They agree within 0.218 per cent, at the highest speed, and within
0.011 per cent at 21.8 rad/s. `hart_fan_reference.py` gives the model's frequencies, `hart_fan_table.py`
compares them with each run's extraction (`hart_fan.txt`, `hart_fan.json`), and `hart_fan_plot.py` draws
`hart_fan.png`.

**Validation with the precone,** per revolution at 109.0 rad/s, the program's difference from each source in
brackets:

| Mode | DLR's table (mass moments) | CAMRAD II's inputs (radii) | DLR | UMARC/I | CAMRAD II, 400 N m/rad |
|---|---|---|---|---|---|
| lag 1 | 0.7814 | 0.7815 | 0.782 (−0.07%) | 0.783 (−0.20%) | 0.78 (+0.18%; radii +0.19%) |
| flap 1 | 1.1040 | 1.1040 | 1.125 (−1.87%) | 1.112 (−0.72%) | 1.11 (−0.54%) |
| flap 2 | 2.7449 | 2.7540 | 2.835 (−3.18%) | 2.843 (−3.45%) | not published |
| torsion 1 | 3.4498 | 3.6733 | 3.845 (−10.28%; radii −4.47%) | 3.844 (−10.25%) | 3.65 (−5.48%; radii +0.64%) |
| lag 2 | 4.5763 | 4.5751 | 4.592 (−0.34%) | 4.584 (−0.17%) | not published |
| flap 3 | 5.0111 | 5.0119 | 5.168 (−3.04%) | 5.189 (−3.43%) | not published |

- **CAMRAD II's inputs reproduce CAMRAD II's three published frequencies within 0.64 per cent.** The setup
  `hart2_camrad_setup.txt` has DLR's radii of gyration, the 400 N m/rad of the control and the precone of 2.5°. The
  measured torsion of the four blades, 3.62 to 3.77 per revolution with rotation (Lim et al. 2003, Table 2),
  brackets its 3.673.
- **DLR's table as published stays the default.** Its torsion, 3.450, lies 4.7 per cent below the least measured
  blade. Lag, flap 1 and lag 2 do not depend on the choice.
- **The gaps against DLR and UMARC/I in flap 2 and flap 3 remain,** 3 per cent, for the reason given in the first
  build's findings.

## The presets and page v51

- **The install.** The program installed on 2026-12-02 at 10:06:05 EST is the build of 0ba7b08; the previous program
  is backed up as `programs/rotorcraft_dynamics.pre_hart_stations_2026-12-02` beside the service. Its history
  includes 1bdfaf0 (the twist) and cbfa49e (`second_variation` and the stiffness fractions of the terms), whose installs had
  waited, so they are installed with it as well. A short run through the service reproduced a local run of the same
  build record for record, 66 of 66.
- **The presets.** `hart2_rotor_setup.txt` (DLR's table) and `hart2_rotor_radii_setup.txt` (CAMRAD II's inputs) are
  the setups the service wrote for runs 20261202-102818-f8ea78 and 20261202-103344-878521, from the values the page
  sends. They differ only in the stations' flapwise and edgewise columns. Each states four beams of stations by finite
  elements under the written laws, 33 span points, the bearing at 0.075 m with 400 N m/rad, the root at 0 and the tip
  at 2 m, a precone of 2.5°, 109 rad/s, hover with gravity 0, one revolution of 80 steps of BDF(2) from the
  equilibrium, and the blade element at a collective of 5.7745° with the setting's pitch, a twist of −8° and DLR's fit
  (6.9146 per rad, α0 = −1.1°, the drag 0.01017, −0.00252, 0.2509). The monitors were off at v51 (the next section
  turns them on); every other entry is at its default.
- **Hover at the test's thrust.** Each of the four beams bears 804.45106205455693 N and needs 12490.293879636534 W in
  both presets, since the blade element reads the planform and not the section: 3217.8 N and 49.96 kW for the rotor.
- **The record of the checks.** `hart_checks.py` writes `hart_checks.txt`: the output of `hart_hover_check.py` and
  `hart_precone_static.py`, and the lines of the service's runs that page v51 quotes. It asserts that each run
  finished and that each preset's `setup.txt` equals the committed file byte for byte.

- **The air did not yet reach the hub at v51.** With the monitors on (run 20261202-102335-a534f2), the airframe's
  vertical force averages 1.6e-6 N and the drivers' power 1.053 W, whereas the blades bear 3218 N and need 49.96 kW.
  Without the blade element (run 20261202-104032-573def) the same rotor gives −2.1e-6 N and 1.055 W. The shaft's vertical force
  changes from −8.68 N to 191.08 N while the airframe's does not, so that change stays inside the mechanism, and the
  shaft's torque is 0.0097 N m against the 458 N m that the blades' power implies. Since 7d65427 (2026-11-30) the
  blade element writes the lift and the drag as work on each blade's displacements relative to its cap, so the cap's
  equations, and with them the hub, the shaft and the drivers, receive neither. Every run of the blade element shared
  the defect. The next section closes it. The acceptance numbers named here at v51, the airframe's 3218 N, the
  drivers' 49.96 kW and the shaft's 458 N m, omitted the precone's cosine and the deformed arm; the next section
  replaces them.
- **The model about the deformed equilibrium.** `hart_equilibrium_model.py` states every term of the program's beam of
  stations with exact derivatives, solves for the deformed equilibrium by Newton's method and linearizes about it,
  with the program's 37 points and 4 Gauss points a segment (`hart_equilibrium_model.txt`). At 109.0 rad/s it agrees
  with the program within 0.0006 per cent in every frequency at precone 0 and within 0.011 per cent at 2.5°, and with
  its static state within 4.5e-7 of the largest value in every field. It accounts for the reference model's
  difference: the stretch gives 0.115 per cent in lag 1 and the deflections 0.170 per cent in torsion 1. It found one
  term the reference model omits: the hub turns about its centre of mass, 22.7 micrometres off the shaft's axis,
  which moves the frequencies by at most 0.00024 per cent. The runs it reads are not committed.

- **Page v51,** version 60 of the rotorcraft page (`fan_reference/build_page_v51.py`), places the two presets beside
  Reset Setup, gives the stations a table, and adds the HART-II tab, which reads its numbers from the files of this
  directory.

## The hub's loads and page v52

- **The closure.** The blade element's lift and load on the lag, and the pressure that `lift_coefficient` generates,
  are a load on each beam's placement (`multibody_dynamics`, `elastic`, its argument `load`): a force per unit span
  along the beam's axes, at its elastic axis, that turns with the cap. Its work on a virtual motion of the point, of
  the cap and the beam together, joins the variation with the force frozen, by the principle of Lagrange and
  d'Alembert, since a follower force is not the derivative of a scalar. The beam's rows gain l · ∂(X + d)/∂f, the
  derivative of the former work term, and the cap's rows gain the integral of F · ∂p/∂q. The load's force and power
  join neither the frame's force nor the drivers' power, which remain those of the joints to the frame and of the
  drivers. Commit 7d65427 had written the air as work on the blade's displacements relative to its cap, so that the
  cap, the hub, the shaft and the drivers received none; I made that error.
- **The prediction.** `hart_hub_prediction.py` predicts the monitors from the records of run 20261202-102335-a534f2,
  made before the closure: each blade's loads at the quadrature nodes and its deformation there. The frame's vertical
  force is −cos 2.5° times the beams' thrust, −3214.741612 N. The air's torque about the shaft's axis is
  459.177207 N m: 457.923152 from the load on the lag at the coned radius, 0.548526 from the stretch, 0.066221 from the
  flap deflection and 0.639308 from the lift's moment through the lag deflection. The run before the closure monitored
  0.009663 N m of torque without the air, so the shaft's torque predicted is 459.186870 N m, and the drivers' power
  50051.37 W at 109 rad/s.
- **The monitors against the prediction.** Service run 20261202-115011-69b139, DLR's preset with the monitors on,
  gives the frame's vertical force −3214.742 N against the predicted −3214.741612 N, the shaft's torque 459.1868 N m
  against 459.186870 N m, and the drivers' power 50051.37 W against 50051.37 W. The shaft bears −2999.637 N of the
  vertical force and the servos at 90° and 270° −107.554 N and −107.553 N, which with the servo at 180°, 0.002 N, sum
  to the frame's force. Service run 20261202-115147-348ce6, CAMRAD II's inputs, gives the same frame's force, torque
  and power to their printed digits, with −2998.420 N on the shaft and −108.163 N and −108.162 N on the servos.
- **What the closure leaves unchanged.** Each beam's fields agree with the run before the closure within 5e-14 of
  their largest values, and each beam's thrust, 804.4510620545569 N, and power, 12490.293879636534 W, are identical to
  every printed digit. The rotor without the blade element and the default setup print the same log line for line.
  With `blade_pitch = cap` the monitors equal those of the setting's pitch, whereas before the closure the work of the
  lift on the cap's pitch put −218 N on each pitch link. A kick of 1e-4 changes no field by more than 5.5e-14
  relative, so the frequencies are unchanged. Four isogeometric beams under the generated laws with
  `lift_coefficient = 0.5` and gravity monitor a hover frame force of 6291.765 N, against 10948.16 N before the
  closure: the difference, 4656.395 N, is the four blades' generated lift, 4656.394 N, which ½ ρ (Ω r)² c times the
  coefficient gives over 0.44 to 2 m. These runs are local, of the same build, and are not committed.
- **The acceptance numbers corrected.** I named wrong numbers in the v51 section, the airframe's 3218 N, the drivers'
  49.96 kW and the shaft's 458 N m: they omitted the precone's cosine and the deformed arm. The predicted numbers
  above replace them. The beams' power, Ω times the integral of the load on the lag times the radius
  along the coned span, is 49961.18 W, whereas the drivers' torque takes the arm from the shaft's axis, the coned
  radius times cos 2.5° plus the deformation; the drivers' 50051.37 W exceed the beams' power by 0.18 per cent for
  that reason.
- **The install.** The program installed on 2026-12-02 at 11:49:28 EST is this build; the previous program is backed
  up as `programs/rotorcraft_dynamics.pre_hub_loads_2026-12-02` beside the service. Service run
  20261202-115011-69b139 reproduces a local run of the same build and setup byte for byte in its records, and line
  for line in its log apart from the timing.
- **The presets.** `hart2_rotor_setup.txt` and `hart2_rotor_radii_setup.txt` are the setups the service wrote for runs
  20261202-115011-69b139 and 20261202-115147-348ce6, from the values the page sends, with the monitors on.
  `hart_checks.py` asserts that each equals the committed file byte for byte, and records their monitors, the
  prediction and the runs before the closure.
- **The load turns with the cap's pitch.** The blade element resolves its lift and its load on the lag in axes that
  do not pitch, normal to the coned span and along the rotation, whereas the closure applies them
  along the cap's axes, which pitch with the cap. With the cap pitched by θ, the lift acquires sin θ of itself in the
  plane of rotation, against the rotation, and the load on the lag sin θ of itself along the flap. HART-II's presets
  do not see it: their caps pitch by less than 1e-6°, since the setting's pitch is the blade element's alone. Were
  the swashplate to give the preset's 5.7745° as the cap's pitch, 10.06 per cent of the lift, 323.8 N, would act in
  the plane, with a torque of 468.6 N m about the shaft against the rotor's 459.2 N m; the last line of
  `hart_hub_prediction.py` prints this measure. Forward flight takes its cyclic pitch from the swashplate, so this
  defect is closed before it.
- **The section's speed at a precone.** The blade element takes the section's speed as Ω times the radius along the
  coned span, whereas the section's distance from the shaft's axis is that radius times cos b; at 2.5° its dynamic
  pressure is 0.19 per cent high. The preset's collective of 5.7745° gives the test's C_T/σ for the beams' thrust,
  which the shaft receives times cos 2.5°.
- **Before the closure, and unchanged by it.** The defects of the principle of virtual work, on the rates (mean
  −1.218e4 W) and on the accelerations (mean 3.337e6 W/s), and the airframe's in-plane force of ±18.36 N once a
  revolution predate the closure; it changes them by less than 0.5 per cent.
- **Page v52,** version 61 of the rotorcraft page (`fan_reference/build_page_v52.py`, from the live page of v51),
  states the closure in the HART-II tab's overview, Section 5 and what the study suggests, with the monitors beside
  the prediction, the acceptance numbers corrected and the load's turning with the cap's pitch as the defect that
  remains. The presets' notes and values name the monitors, and the caption of the blade element in Set up states
  what the monitors receive and when the load turns with the caps. The recorded run of the blade element in Results is
  service run 20261202-120704-5eb684 of the same setup by this program, its records as the service's `run_results`
  gives them (`fan_reference/service_results.py`): its thrust and power are those of the run it replaces to every
  digit, and its shaft bears 117.3611 N m against 0.0096 N m before. Its fields differ from the old run's by the
  programs installed between, the twist's correction among them; the program before the closure gives the same fields
  within 7.4e-12 relative.

## The kinematic blade element and page v53

- **The element.** The blade element now reads the velocity of the air relative to each section: the inflow λΩR down
  the shaft less the rate of the section's point on the elastic axis. The mechanism's total time derivative
  (`mechanism % rate_of`, on the frame that `part_frame` builds from the cap pulled back onto the beam's manifold)
  gives that rate from the cap's motion, the beam's deformation and their rates. Resolved on the cap's axes, the
  velocity gives U_T toward the leading edge and U_P down through the section. The inflow angle is the arctangent of
  U_P/U_T, by its series to the fifth power, and the angle of attack the setting's pitch less that angle; the cap's
  own pitch enters through its axes. The lift, ½ ρ U² c a (α − α_0), acts across the relative velocity and the drag
  along it, which give (L′U_T − D′U_P)/U up the flap and (L′U_P + D′U_T)/U on the lag. The beams' thrust is the
  integral of the force along the shaft, and their power Ω times the moment of the force about the shaft.
- **What it closes.** By its statement the load no longer turns with the cap's pitch, since the lift lies across the
  relative velocity whatever the cap's pitch; the steady test, caps pitched by the push rods and not moving, waits for
  a steady swashplate. The section's speed is that of its point, the coned radius times cos b plus the
  deformation, so the precone's excess of 0.19 per cent in the dynamic pressure is gone. The air damps the beam's
  flap and lag, since the loads read their rates.
- **The twist waits.** The beam's own twist enters neither the angle of attack nor the inflow. DLR's preset twists
  the tip by 2.24°, from the propeller moment, without the air's moment about the elastic axis; in the angle of
  attack alone it would raise the force along the shaft by 44 per cent. It joins the angle of attack together with
  that moment. An earlier version of this item also named the trapeze effect of the stations' pretwist, a term the
  energy then lacked (the item on the tension's untwisting, in the last section).
- **The prediction.** `hart_kinematic_prediction.py` states the kinematic element at the deformation a run records.
  From service run 20261202-115011-69b139 of DLR's preset by the program before it, the force along the shaft becomes
  3242.647478 N against 3214.741612 N, +0.8681 per cent, and the air's torque about the shaft 461.893585 N m against
  459.177207 N m, +0.5916 per cent. A local run of the same setup by the new program monitors the airframe's force
  −3242.666189 N, +0.8686 per cent, and the shaft's torque 461.900858 N m, +0.5910 per cent; the differences from the
  prediction, 0.019 N and 0.0024 N m, are the second-order change of the deformation under the new loads.
- **The run against itself.** In that run the beams' thrust, 3242.666260 N, equals the force along the shaft that
  `hart_hub_prediction.py` integrates from the run's own loads and deformation to every printed digit; their power,
  50346.1377 W, is the drivers' power so predicted, 50346.1411 W, within 7e-8 relative; and the shaft's torque exceeds
  the air's moment by 0.0097 N m, the torque without the air as before.
- **The deformation's contribution.** At the recorded deformation, setting the stretch to zero lowers the force along the
  shaft by 0.40 per cent, the lag deflection by 0.27 per cent and the flap deflection by 0.05 per cent; the rigid
  blade, all three zero, gives 3219.240936 N, 0.72 per cent less. Small changes of the inflow angle weigh, since the
  angle of attack less the angle of zero lift is 2 to 4 degrees: the lag deflection of −5.3 mm at the tip lowers U_P
  through the precone by 0.1 per cent and raises the lift near the tip by 0.2 per cent.
- **Hover against the independent quadrature.** `hart_hover_check.py` now also integrates the kinematic element on the
  rigid blade coned by 2.5°: at the preset's 5.7745°, 804.810234 N along the shaft per blade, which is the rigid case
  of `hart_kinematic_prediction.py`, 3219.240936 N for four blades, to every printed digit. At 5° it gives 677.449429 N
  and the program's beam 682.503029 N; zeroing the stretch lowers the force by 0.41 per cent, the lag deflection by
  0.20 per cent and the flap deflection by 0.13 per cent. The small-angle theory of hover, the element before, gives
  677.591471 N, 0.02 per cent above the exact element on the rigid blade. The preset's collective of 5.7745° was the
  small-angle theory's for the test's C_T/σ; on the beam the kinematic element gives 3242.67 N at it, 0.77 per cent
  above 3217.80 N, and forward flight's trim sets its own collective.
- **What the element leaves unchanged.** The rotor without the blade element, under `lift_coefficient` with the written
  laws, with isogeometric beams under the generated laws, and with rigid blades, prints the same fields and monitors
  to every digit. With `blade_pitch = cap` and the caps unpitched, the monitors equal those of the setting's pitch
  within 6e-8 relative, as before. With Newton's full method the old and new programs converge in four iterates a
  step, the last from about 2.6 to 1.2e-5, so that the jacobian includes the loads' dependence on the rates.
- **A pitched cap in motion.** With `blade_pitch = cap` and the collective at `rod_scale = 0.1`, the caps pitch from 0
  to 1.784° in a revolution. The thrust rises from 3241 N to 5659 N and the shaft's torque from 461.7 N m to
  744.2 N m, both without overshoot. The element before overshot to 5749 N and fell to 5479 N, its flap undamped, and
  its torque reached 1101.8 N m with the load turned by the cap. A steady pitch of the caps separates the turning
  from the dynamics; it waits for a steady swashplate.
- **The install.** The program of c416ba4 was installed in the service on 2026-12-02 at 13:03:34 EST, the old one
  backed up as `programs/rotorcraft_dynamics.pre_kinematic_2026-12-02`, with no service run active. The service's runs
  of the two presets (20261202-130430-f1592a and 20261202-130656-32d576) and of the hover of one beam
  (20261202-130353-a40ade) reproduce local runs of the same build and setups byte for byte in their records. Service
  run 20261202-130912-40d3c8 repeats the setup of the recorded run of the blade element, 20261202-120704-5eb684, byte
  for byte; run 20261202-130819-cd2c23 was sent with a station mistyped and is not cited. `hart_checks.py` records
  these runs, the prediction from run 20261202-115011-69b139 and the check of run f1592a against its own loads.
- **Page v53.** Version 62 of the page, built by `fan_reference/build_page_v53.py` from the live page of version 61.
  Set up records the new program's declaration, whose meanings of `aerodynamics`, `blade_pitch` and `pitch` are
  restated. The page's own evaluation of the blade element is now the program's element on the undeformed beam coned
  by the precone, with the program's series of the arctangent: 804.810169 N a blade at the presets' collective,
  against 804.810234 N from `hart_hover_check.py` with the exact arctangent. A run's thrust and power exceed it by the
  deformation's contribution, 0.72 per cent of the rotor's thrust at DLR's preset and 0.071 per cent for the recorded run,
  which the Functions view, Figure 5 of Set up and the verification table now name instead of a check of code
  against code. Results draws the load up the flap and names the inflow angle φ. The loads check read
  `window.rotorAero`, which the top-level `const` never defines, so it printed nothing before v53; it now states why
  it does not check a record point by point. The HART-II tab states the prediction, the run against its own loads, the
  dynamics of a pitched cap with its steady test pending, the twist that waits and the presets' collective. The page
  rendered in headless Chrome without script errors for each recorded run and for a test copy with a run of the
  element before, and the read-back equals the built page byte for byte inside the service's wrapper.

## Forward flight and a steady swashplate

- **The free stream.** With `advance_ratio` μ > 0 the free stream blows along +x at μΩR, so that a blade is aft at
  azimuth 0 and advancing at 90°, HART-II's convention, and the shaft tilts aft by `shaft_angle` α_s: on the hub's
  axes the stream is μΩR (cos α_s, 0, sin α_s), up through the disc in descent. The blade element subtracts the
  section's rate from the stream less the induced inflow, as in hover. The hub turns counter-clockwise about +z, so
  that U_T = Ωr + μΩR sin ψ on a blade at azimuth ψ.
- **The inflow.** `inflow = uniform` states Glauert's momentum theory over the disc at the thrust `inflow_thrust`,
  λ_i = C_T / (2 √(μ_x² + λ²)) with λ = λ_i − μ_z, solved by Newton's method; `inflow = linear` multiplies it by
  Drees's 1 + k_x x/R + k_y y/R at the section's point in the hub's plane, k_x = (4/3)(1 − cos χ − 1.8 μ_x²)/sin χ,
  k_y = −2μ_x, χ = arctan(μ_x/λ) the skew of the wake, so that the inflow is larger downstream, at ψ = 0, and smaller
  on the advancing side. At HART-II's μ = 0.15, α_s = 4.5° and 3300 N: C_T = 4.510815e-3, λ = 3.309986e-3,
  λ_i = 1.507885e-2, χ = 88.732°, k_x = 1.25047, k_y = −0.29908. In hover the inflow of each annulus remains the
  default, and the program refuses it in forward flight.
- **Compressibility.** With `sound_speed` the lift slope rises with the section's Mach number by Prandtl and Glauert,
  a √(1 − M_a²)/√(1 − M²), M_a = `slope_mach`, the Mach number at which `lift_slope` is stated: 0.4808, 0.75 times
  the hover tip Mach number 0.641, for the preset's 6.9146 per rad.
- **The arctangent, halved twice.** Forward flight takes U_T to small values on the retreating side, where the series
  to the fifth power fails (an error of 4.6 rad at a ratio of 2). The element now halves the ratio twice,
  t/(1 + √(1 + t²)), and takes four times the series of the quarter angle: within 1.7e-7 rad up to 0.5, 6.9e-6 rad up
  to 1, 8.0e-5 rad at 2 and 6.5e-4 rad at 10. On DLR's preset in hover, one revolution of 80 steps, the fields agree
  with service run 20261202-130430-f1592a within 3.7e-7 of their largest values; the beams' thrust is 3242.666517 N
  against 3242.666260 N and the shaft's torque 461.900879 N m against 461.900858 N m.
- **The element reproduced in forward flight.** `hart_forward_flight_check.py` states the element at every recorded
  instant from the beams' deformation and its rates, the march's own differences, with the exact arctangent, and
  compares the least, mean and greatest of each load with the record. On a run of DLR's preset at μ = 0.15,
  α_s = 4.5°, `inflow = linear` at 3300 N, `sound_speed` 340.1 m/s and a collective of 3.40° at 0.75R in the setting,
  DLR's 3.80° taken then as at 0.70R (the item against the published trims corrects its radius), three revolutions of
  80 steps, the lift, drag, load up the flap and load on the lag agree within 2.0e-5 to 5.5e-5 of their largest values
  and the angle of attack within 1.7e-4 (`hart_forward_flight_check.txt`).
- **That run is not an operating point.** The free stream starts as a step, so the first lag mode is excited: the tip's lag
  deflection averages 5.1, 5.4 and 1.5 mm over the three revolutions. The airframe's force along z averages −4583 N
  over the third revolution, while the inflow was solved for 3300 N, at no cyclic pitch. The blade element theory of
  forward flight on a rigid blade without flapping, (σa/2)[(θ − α_0)(1/3 + μ²/2) − λ/2] with the root cut out at 0.44 m
  and the twist, gives 4851 N at the same collective, slope and inflow. The trim of forward flight sets the collective
  and the cyclic pitch.
- **A steady swashplate.** `travel_driver(a, d, s, s′, s″)` moves the centre of a by d s(t) for a profile of time
  stated with its rate and acceleration as fields, as `hinge_driver` states its angle. With `rod_motion = rise` the
  push rods rise to the scenario's amplitudes over `onset` revolutions by the smoothstep of degree 7, whose rate and
  acceleration vanish at both ends, and stay there. On rigid blades without the air or gravity, the custom scenario's
  rods risen by 10 mm each over one revolution and still for another: the energy less its first value and the drivers'
  work differ by −10.16, −2.498 and −0.619 J at 180, 360 and 720 steps a revolution, ratios 4.07 and 4.04, falling at
  the second order, while the drivers' work converges, −6.78787, −6.78772 and −6.78768 J. In the hold the caps pitch
  by 3.56988° within 1.2e-5°, each pitch link bears −344.03 N, and the servos at 90° and 270° bear 691.35 N each and
  the servo at 180° none, the statics of three rods at 90°, 180° and 270° under a centred load.
- **The torque without the air.** In still hover with rigid blades, without the air or gravity, the shaft's torque is
  9.85e-3 N m and the drivers' power 1.07 W, the same to every printed digit from the program of c416ba4; the hold
  above gains 0.061 J a revolution from it. Its source is untraced; it is the 0.0097 N m of the hover runs.
- **The onset of forward flight.** With `onset` > 0 the free stream, the cyclic pitch and the induced inflow rise
  together by the smoothstep of degree 7 over `onset` revolutions, the inflow from hover's √(C_T/2) over the disc, so
  that the march begins from hover's equilibrium and no step excites the first lag mode, damped by 0.85 per cent at
  0.785 per revolution. The rise's spectrum sets its length: of the forced response at a frequency 0.215 per
  revolution from that mode's, the 1/rev forcing's, a rise of 8 revolutions leaves 0.135 in free vibration, 16 leave 2.9e-3
  and 20 leave 5.8e-4; of a change of the mean load, 8 revolutions leave 2.6e-4.
- **The cyclic pitch of the setting.** `cyclic_cosine` and `cyclic_sine` add θ_1c cos ψ + θ_1s sin ψ to the setting's
  pitch, ψ = Ωt from the blade's azimuth at the start, aft at 0, HART-II's convention: θ = θ_0 + θ_1c cos ψ +
  θ_1s sin ψ, ψ = 0 with blade 1 aft over the sting, measured as 3.80°, 1.92° and −1.34° in the baseline case, the
  collective at 0.75R in DLR's trim file and at 0.70R in Biedron and Lee-Rausch's Table 1 (the item against the
  published trims).
- **Checks of the onset and the cyclic pitch.** DLR's preset in hover writes the same records as before them, byte for
  byte after the setup, whose entries gain `cyclic_cosine`, `cyclic_sine` and `onset`. A run at μ = 0.15 with DLR's
  cyclic pitch, rising over one revolution of two, is reproduced by `hart_forward_flight_check.py` within 2.0e-5 to
  1.3e-4 of the loads' largest values, and the recorded pitch to 1.4e-15.
- **The hub's moments.** The mechanism sums the moment of every joint to the frame about the ground's origin: about a
  body's centre E Q/2, Q the reaction's generalized force on the Euler parameters and E = [−ε, ηI + ε^×], and the
  moment of the force at the centre. The monitors `airframe moment x, y, z` take it about the hub's centre, where the
  shaft's axis meets the plane of the caps, 0.9 m up. In hover its z equals the shaft's torque, mean 461.9009 N m to
  every printed digit. On the still rotor with rigid blades and the hub's centre moved onto the axis, the moment
  turning with the hub is (8.76352, 1.70801) N m, which Ω²(−I_yz, I_xz) of the table's bodies gives at the default
  109.12 rad/s to every printed digit. The table's hub has its centre 2.24e-5 m off the axis and turns about it, so
  that the bodies it bears whirl about the hub's axis: a force of 18.4 N and a moment of 9.1 N m turn with the hub on
  DLR's preset, means over a revolution 0.04 N m, a property of the mechanism's tabulated hub and not of HART-II.
- **The air's moment against the airframe's.** Over a period of a periodic motion the bodies' angular momentum
  returns, so that the airframe's mean moment is minus the air's. Over the second revolution of the run above, one
  revolution after a rise of one, the sums are 90, −58 and 22 N m about x, y and z, the flap and lag still moving
  from the rise; the check is for the periodic state the trim reaches.
- **Not yet installed.** The service runs the program of c416ba4. The next sections state the beam's own twist in the
  blade element, the table of its moment coefficient, and the trims with their comparisons; the steady test of
  `blade_pitch = cap` against the setting remains.

## The beam's twist in the blade element

- **The entries.** `elastic_twist = yes` puts the beam's twist φ, nose up, into the angle of attack, α = θ + φ − φ_i,
  and into the annulus's pitch, so that the annulus's momentum and its blade element read one pitch. The air's moment
  about the elastic axis, m = ½ρU²c²C_m − eL′ per unit span, nose up, loads the twist: `pitching_moment` is C_m about
  the quarter chord and `axis_lead` is e, the elastic axis's lead of the quarter chord. For HART-II C_m is −0.0078, a
  line through DLR's C81 table at Mach 0.4808 from −4° to 8°, within 0.0046 of it, and e is 0.00535 m outboard
  (structprop-hart2). The twist needs the beam of stations and the written laws. `elastic_twist = no`, the default,
  leaves φ out of the loads as before.
- **The moment on the beam and on its cap.** A beam's load in `elastic` may now have a fourth component, a moment m
  about its span. It does the work m δφ on the twist, and its couple m e_s does work on the cap's turning, m e_s ·
  ∂ω/∂v, so that the moment reaches the control spring, the cap, its pitch link and the hub.
- **Unchanged without it.** With `elastic_twist = no` the records after the setup line equal the earlier program's
  byte for byte, in hover (DLR's preset) and in forward flight (the run of the section above).
- **The element reproduced.** In forward flight `hart_forward_flight_check.py` reproduces the twisted element at every
  instant to 1.2e-4 of each quantity's largest value, as it reproduces the element without the twist (1.3e-4). In
  hover `hart_kinematic_prediction.py` reproduces it to 4.6e-5, and the thrust to 0.0005 N.
- **The couple on the cap's turning.** The couple about the coned span axis has a part m sin b about the shaft. In the
  twisted hover the formulas give the drivers' torque as 361.8170 N m, 0.9774 N m of it from the couple, against the
  monitor's 361.8267 N m. The gap, 0.0097 N m, is the torque without the air of the section above, so that the
  couple's work is right to 1e-4 of its size; without the couple the gap would be 0.987 N m, and with its sign
  changed 1.96 N m.
- **What the twist does in hover.** At DLR's preset, 5.77° at 0.75R, the tip twists 1.23° nose down in place of
  2.25° nose up. The air's moment about each elastic axis is −5.60 N m, of which the control spring bears −2.36 N m.
  The thrust falls from 3242.7 N to 2526.0 N, and the shaft's torque from 461.90 N m to 361.83 N m.
- **The air's couple in the moment balance.** `hart_forward_flight_check.py` adds the couple m e_s of each beam to
  the air's moment about the hub's centre. Over the second revolution of a twisted run like the one above the sums are
  −1.0, 0.9 and −2.8 N m about x, y and z; as before, the check is for the periodic state the trim reaches.
- **What the twist leaves out.** By default C_m is a constant, whereas the table's C_m changes with α and Mach, and at
  Mach 0.7 it falls to −0.078 at 8°; `moment_coefficient = table` reads the table (next section). The section's pitch
  rate does not enter U_P, so the pitch damping of the three-quarter chord is absent, and the aerodynamics are
  quasi-steady, without a wake.

## The moment coefficient's table

- **The entries.** `moment_coefficient = table` replaces the constant `pitching_moment` by `moment_table`, C_m(α, M)
  about the quarter chord at the section's angle of attack and its Mach number M = U/a, a the `sound_speed`, which
  must then be positive. A row of the table is an angle in degrees, the angles ascending, then C_m at the Mach numbers
  0, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7 and 0.8. C_m is linear in the angle between the rows and in the Mach number between
  the columns, and constant beyond them, so that above Mach 0.8 the column of 0.8 applies. Both entries apply with
  `elastic_twist = yes`, and the constant remains the default.
- **DLR's table by default.** The default is DLR's NACA 23012 (`NACA23012.C81` of the HART-II rotor definition): its
  rows from −4° to 16°, a degree apart, and the row of −16°, the file's next row below −4°. The program's 22 rows equal
  the file's to every digit, by `hart_reference.py`'s reader. Between −16° and −4° the file has no rows, so that C_m
  there is a straight line, at Mach 0.4 from −0.0075 at −4° to 0.105 at −16°.
- **The table as positive parts.** The library's `max(c, a)` is c plus the positive part of a − c, whose derivative is
  the step. It accepts a field of the state, whereas the step `heaviside` takes the coordinates and the design alone.
  Along the angle each column is its first value plus, at each row, the change of its slope there times the ramp
  max(0, α − α_i); along the Mach number the fill of each interval, (max(0, M − M_j) − max(0, M − M_{j+1})) /
  (M_{j+1} − M_j), rises from 0 to 1 across it; and C_m = g_1(α) + Σ_j (g_{j+1}(α) − g_j(α)) fill_j(M). This equals
  the bilinear interpolation clipped to the table's edges, to 3.6e-16 over 200000 points from −25° to 25° and Mach 0
  to 1. The expression stores each shared subexpression once, so that the 22 ramps and the 8 fills are formed once.
- **The moment in the record.** With the twist, the record of the loads gains the air's moment about the elastic axis,
  `moment` in N m/m, which `hart_forward_flight_check.py` reproduces at every node with the clipped bilinear
  interpolation, a form independent of the program's. Its series gains C_m at 0.87R as a fifth column, which
  `hart_baseline_comparison.py` reads in place of the constant. `hart_kinematic_prediction.py` refuses a run of the
  table.
- **Unchanged without it.** Without the twist the records equal the earlier program's (c7aceb5) byte for byte, setup
  lines included, in hover (DLR's preset) and in forward flight (the run of `ff_twist1` without the twist). With the
  twist and the constant (`ff_twist1`) they differ only in the setup's `moment_coefficient` and the loads' `moment`,
  and are equal without them.
- **The table reproduced.** In the march of `ff_twist1` with the table (`ff_cm_table` in
  `hart_forward_flight_check.txt`), the check reproduces the moment's least and mean at every node within 4.1e-5 of
  their largest values, as it reproduces the constant's moment (5.6e-5) and the other loads (at most 1.2e-4). The
  moment's greatest agrees within 6.1e-4, at one point: the tip of the beam at 90°, at the end of the rise, Mach 0.73
  and α −2.1°. There the moment, +0.64 N m/m, is the difference of +4.01 from the lift and −3.37 from C_m, and the
  table's dC_m/dM is 0.117, so that a Mach number 1.2e-5 of itself apart, the level of α's and the lift's differences
  at that node, accounts for it.
- **The cost.** The four marches side by side, `ff_twist1` takes 246.0 s with the table and 226.7 s with the
  constant, with 902 and 899 Newton steps and 170 and 168 factorisations: 8.5 per cent more time, and the table's
  kinks add almost no Newton work.
- **Where the table is coarse.** Above Mach 0.7, the outer 6 per cent of the advancing side, C_m rests on the straight
  line across the transonic interval from 0.7 to 0.8, where it changes steeply (at 0°, from −0.0043 to −0.0217).
  Below −4° it rests on the line to the row of −16°.

## The trim and HART-II's baseline case

- **The trim as laws.** The program trims itself. `trim = yes` frees the collective at 0.75R and the cyclic pitch,
  `pitch`, `cyc_cos` and `cyc_sin` in degrees, as the design's coordinates, and states the airframe's trim as laws on
  the design in the rotor's Lagrangian: the window means of the thrust and of the moments about x and y, each less
  its target (`trim_thrust`, `trim_moment_x`, `trim_moment_y`), each paired with its multiplier. The window runs from
  `trim_from` to `trim_to` revolutions, by default the last one; a value at most zero counts back from the march's
  end. The design iteration seeks the controls by Newton's steps on the laws' Jacobian within one run of the
  program, with `inflow = vortices` and the blade element; its controls are not yet checked against the record of
  the vortices' trim below (`hart_vortices_trim_log.jsonl`). The scripts that ran the trims below, `hart_trim.py` and
  `hart_wake_trim.py`, are removed; the history of the repository keeps them, and their logs stay as the records.
- **The trim.** `hart_trim.py` marches the preset at the baseline's μ = 0.15, the shaft at its effective 4.5° and the
  linear inflow of 3300 N, with `onset` over 8 revolutions and 3 after it at 80 steps a revolution. It chooses the
  collective at 0.75R and the setting's cyclic pitch so that the thrust over the last revolution is 3300 N and the
  airframe's moments about x and y vanish, within 3 N and 3 N m. Its first Jacobian is by differences of 0.5°, the
  four marches side by side, and Broyden's rule updates it. Its logs are `hart_trim_log.jsonl` and
  `hart_trim_twist_log.jsonl`.
- **Without the twist.** From θ75 2.29°, θ1c 1.92° and θ1s −1.34°, one step reaches θ75 2.4007° (θ70 2.8007°), θ1c
  1.2969° and θ1s −1.6445°, with 3301.02 N, moments of 0.08 and −0.02 N m and a shaft torque of 173.72 N m.
- **With the twist.** With `elastic_twist = yes`, C_m −0.0078 and the axis's lead 0.00535 m, from θ75 3.77°, θ1c
  1.06° and θ1s −0.60°, one step reaches θ75 3.7443° (θ70 4.1443°), θ1c 1.0791° and θ1s −0.4671°, with 3299.90 N,
  moments of 0.03 and 0.00 N m and a torque of 175.05 N m. The trim ran the build before the annulus read the twist;
  forward flight's linear inflow does not read the annulus, and the committed program writes that build's records of
  the twisted run `ff_twist1` byte for byte, its setup line included.
- **With the table.** With `moment_coefficient = table` as well, the twisted trim's controls give 3156.16 N, the table
  twisting the blade further nose down. One step from them reaches θ75 3.8569° (θ70 4.2569°), θ1c 1.0694° and θ1s
  −0.5351°, with 3299.41 N, moments of −0.06 and −0.10 N m and a torque of 174.99 N m. Its log is
  `hart_trim_table_log.jsonl`.
- **Against the published trims.** Biedron and Lee-Rausch (2008) give DLR's measured controls, 3.80°, 1.92° and
  −1.34°, FUN3D/CAMRAD II's 3.47°, 1.77° and −0.97°, and OVERFLOW-2/CAMRAD II's 3.31°, 1.53° and −0.95°, with the
  collective "measured relative to r/R = 0.70". DLR's trim file of the test (`BL-trim` of the rotor trim data,
  Sources) states "Theta_75 3.8deg collective control at r/R=0.75", and AFDD's file of the computed motion in DLR's
  blade motion data defines the pretwist as zero at 75 per cent of the span. The program's collective is at 0.75R, so
  that its θ75 compares with the measured 3.80° directly, and the computed controls compare with it as Biedron and
  Lee-Rausch compare them. Earlier versions of these items compared θ70, 0.40° above θ75 on the pretwist of −8°/R,
  with the measured collective, and so overstated each trimmed collective against the measurement by 0.40°, and each
  tip's pitch by as much (5c74077, dfcbf8a); the items below are corrected in place. The twist raises the collective
  by 1.34° and θ1s by 1.18°, against a mean tip twist of −1.52° and a sine part of its first harmonic of −1.15°.
- **Where the root pitch is measured.** The sources do not say whether DLR's control angles include the control
  system's compliance, the spring of 400 N m/rad at the bearing. Over the comparison run's last revolution the twist
  at the bearing has a mean of −0.437° and a first harmonic of +0.055° cos ψ − 0.369° sin ψ; with it the controls read
  θ75 3.31°, θ1c 1.13° and θ1s −0.84°. Lim et al. state that the reference blade and the blade opposite it carried
  blade root pitch potentiometers, and Kumar et al. write that "the elastic torsion of the blade can be extracted by
  subtracting the commanded pitch at the blade root and the built-in pre-twist". Neither states whether the published
  controls, or the pitch that the torsion subtracts, come from those potentiometers.
- **The moment targets.** Sa et al. (2012) trim to a rolling moment of 20 N m, advancing side down, and a pitching
  moment of −20 N m. The airframe's monitors give the frame's moment on the rotor, so that in the body's axes the
  rotor's rolling moment is the monitor about x and its pitching moment minus the monitor about y, a mapping derived
  here, whose signs the wake's trims later confirm (the item on the flap and the moment targets in the next
  section). By the twisted trim's Jacobian those targets move the controls by +0.013°, −0.075° and −0.114°, at most
  0.11°.
- **The comparison run.** At the twisted trim's controls, 11 revolutions at 65 steps record every instant. Its last
  revolution gives 3300.23 N, moments of −0.27 and +0.48 N m and a torque of 175.07 N m, within 0.33 N and 0.48 N m
  of the trim's march at 80 steps. `hart_forward_flight_check.py` reproduces its element within 1.3e-4
  (`hart_forward_flight_check.txt`). The run of the table's trim (`cm_trimmed`) gives 3299.73 N, moments of −0.43 and
  +0.36 N m and a torque of 175.00 N m, and the check reproduces its element within 1.2e-4.
- **The moment balance.** The air's and the airframe's moments about z sum to +0.077, +0.059 and −0.025 N m over
  revolutions 9, 10 and 11. About x and y they sum to +0.84, +2.40 and +3.47 N m and to −0.62, −0.90 and +1.11 N m,
  while the beams' couples within the air's moment are constant at about +0.2 and −2.9 N m. The march has not
  reached a period in the hub's plane, so those sums do not yet test the couples' part there; the trimmed moments
  are uncertain by these few N m, about 0.02° of cyclic.
- **The tip's deformation.** `hart_baseline_comparison.py` (record `hart_baseline_comparison.txt`) sets the run's last
  revolution beside DLR's measurements and beside the codes of Arun Kumar et al. (2008), all read from their figures
  and approximate. The tip flap has a mean of −16.6 mm against −12.1 mm measured, and a first harmonic of 17.1 mm at
  280° against 16.0 mm at 281°; the codes' means span −7.8 mm (UMARC/I) to −17.8 mm (S4) and their first harmonics
  10.4 to 17.7 mm. The tip's elastic torsion has a mean of −1.52°, or −1.08° relative to the bearing, against −0.60°
  measured and −0.63° (UMARC/I), −0.74° (CAMRAD II), −1.07° (HOST) and −2.29° (S4). Its first harmonic is 1.16° (0.79°
  relative to the bearing) against 0.24° measured and 0.15° to 0.50° by the codes, and its trough lies near ψ 100°,
  whereas the measurement and every code trough near ψ 170° to 180°. The tip leads by 3.5 mm against about 37 mm
  lagged back measured; Sa et al. note a constant offset of about a third of the chord between every code and the
  measurement. This item first read the measurement as 37 mm forward, from a figure that plots lead positive (the item
  on the tip's lag).
- **The airloads at 0.87R.** M²c_n has a mean of 0.077 against about 0.090 measured. Its least, 0.036 at ψ 89°,
  falls where the measurement is about 0.100, and its part of 1 to 10 per revolution runs from −0.041 at ψ 89° to
  +0.026 at ψ 349°, against −0.034 at 160° and +0.029 at 250° measured, a third harmonic of the wake that linear
  inflow lacks. M²c_m by the constant C_m has a mean of −0.00246 against about −0.0026, but its least, −0.0033, lies
  at ψ 89°, where the dynamic pressure peaks, whereas the measured least, about −0.0040, lies near ψ 190°. DLR's C81
  table at the run's own angle of attack and Mach number gives a mean of −0.00264 and a least of −0.00325 at ψ 26°,
  to the first order and at this station alone.
- **A reading, tested and refuted.** The reading was that the constant C_m, following the dynamic pressure, twists
  the advancing blade nose down, so that the angle of attack and the normal force fall there and θ1s compensates.
  At the advancing tip, Mach 0.74, the table's C_m lies between its columns of 0.7 and 0.8: −0.0032 at −3° and
  −0.0060 at −2°, the angles the tip reaches there, against the constant's −0.0078, but −0.0109 at 0°.
- **What the table changes.** `hart_baseline_comparison_table.txt` records the run of the table's trim. Against the
  constant's run, the tip's mean twist moves from −1.52° to −1.64° (measured −0.60°), its first harmonic from 1.16°
  to 1.09° (measured 0.24°) and its second from 0.34° to 0.27° (measured 0.71°); the trough remains near ψ 100°. The
  tip flap's mean and first harmonic change by less than 1 per cent and M²c_n's mean by 0.3 per cent. M²c_m's mean
  moves from −0.00246 to −0.00263, against about −0.0026 measured, and its least from ψ 89° to ψ 25°, whereas the
  measured least lies near ψ 190°. The constant C_m is therefore not the cause of the trough. The next section adds
  the beam's missing pitch, the torsion's balance, the wake and the unsteady air.

## The beam's pitch, the wake and the unsteady air

- **The even inflow.** With `inflow = uniform`, Glauert's mean over the whole disc in place of Drees's linear
  inflow, one step from the table's trim reaches θ75 3.8397°, θ1c −0.0360° and θ1s −0.2912°, with 3301.84 N and
  moments of 0.10 and 0.08 N m. Its comparison run at 65 steps gives 3302.16 N, moments of −0.27 and +0.50 N m and a
  torque of 173.08 N m. The tip's twist has a mean of −1.637°, a first harmonic of 1.098° at 279° and a second of
  0.243° at 34°, its trough at ψ 105°, against −1.64°, 1.09° and 0.27° with the linear inflow. The tip flap's mean
  is −16.68 mm and its first harmonic 17.70 mm at 280°. The inflow's distribution over the disc moves the cyclic
  pitch by more than a degree and the twist by less than 0.03°. This run precedes the beam's pitch below.
- **The beam's missing pitch.** With `blade_pitch = setting` the setting's collective and cyclic pitch entered the
  element's angle of attack alone. The beam of stations stayed at its pretwist, so that its section's angle, which
  turns the bending's axes, the centre of mass's offset and the moments of inertia, lacked the collective of about
  4° and the cyclic pitch. Its rotary energy therefore lacked the propeller moment of the pitched blade, about
  −(I_e − I_f) Ω² sin θ cos θ per unit span, of the order of 1 N m nose down over the blade at θ75 4°. The section's
  angle now gains the setting's pitch (`setting_pitch`), rising linearly across the element of the control's spring,
  which ends at the bearing, so that the hub's arm does not pitch and the angle is continuous along the span.
- **The cyclic pitch's rise.** The beam's laws differentiate the section's angle twice in time. The smoothstep of
  `rise_of` switches to its rest by a step in time, whose derivative the library refuses ("the derivative of a step
  along a variable its argument reads is a measure, not a function"), so that the cyclic pitch now rises by
  1 − exp(−(2.2 t/T)⁴) over the onset's T, within 7e-11 of 1 at T, with smooth rates that vanish at the start. The
  free stream and the inflow keep the smoothstep. `hart_forward_flight_check.py` mirrors the rise.
- **The pitched beam's trim.** At the table's trimmed controls the pitched beam gives 2805.88 N, 494 N less, and
  moments of 2.14 and 51.92 N m. One step of `hart_trim.py`, by a Jacobian of differences of 0.5°, reaches θ75
  4.2604° (θ70 4.6604°), θ1c 1.0393° and θ1s −0.5039°, with 3299.72 N and moments of 0.00 and −0.10 N m
  (`hart_trim_pitched_log.jsonl`). Its comparison run at 64 steps (`hart_baseline_comparison_pitched.txt`) gives
  3300.09 N, moments of −0.46 and +0.36 N m and a torque of 175.04 N m. The tip's mean twist moves from −1.64° to
  −2.07°, against −0.60° measured; relative to the bearing, whose mean twist is −0.62°, it is −1.46°. Its first
  harmonic is 1.11° at 279° (0.74° relative to the bearing), its second 0.28° at 26°, and its trough lies at ψ 107°.
  The tip flap's mean is −16.50 mm and its first harmonic 17.75 mm at 278°. M²c_n has a mean of 0.0761 and its least,
  0.0368, at ψ 95.6°, where the measurement is about 0.100.
- **The torsion's balance.** A diagnostic outside the repository rebuilds, from that run's record, the torque GJφ′
  along a beam over the last revolution and its parts (`hart_torsion_balance_pitched.txt`). They are the air's
  moment outboard, rebuilt as the check rebuilds it; the centre of mass's offset, −m d cos θ (ẅ + Ω² x (sin β_p +
  w′ cos β_p)), d the offset toward the leading edge; and the section's inertia, −(I_f + I_e)(θ̈_c + φ̈) −
  Ω²(I_e − I_f) sin θ cos θ, whose second term is the propeller moment. At the root the torque has a mean of
  −4.27 N m and a first harmonic of 2.56 N m, most nose down at ψ 99°. The air gives −6.93 N m, −4.42 N m of it the
  lift's −eL and the rest C_m's, and 1.42 N m at 95°. The offset gives +3.69 N m and 1.12 N m at 103°, the section's
  inertia −1.06 N m and 0.04 N m. The torque less the air's, +2.67 N m and 1.15 N m at 105°, equals the two
  estimates' sum within 0.04 N m. The air's first harmonic and the offset's therefore add, both most nose down near
  ψ 100°, whereas the offset's mean opposes the air's.
- **The offset's sign, from DLR's file.** The header of DLR's `structprop-hart2` states "x-CG: offset +ve toward
  leading edge from Elastic Axis (EA)" and "x-EA: offset +ve toward leading edge from quarter chord". Its x-CG of
  −0.0055 m outboard of 0.44 m therefore places the centre of mass 5.5 mm behind the elastic axis, and its x-EA of
  0.00535 m the elastic axis 5.35 mm ahead of the quarter chord, as the program's `offset` column and `axis_lead`
  read them. The offset's part of the twist is DLR's data, not an error of sign.
- **The prescribed wake.** `hart_wake.py` computes the inflow of the blades' own wake from a march's lift.
  Kutta and Joukowski's Γ = L'/(ρU) at the nodes, the four blades averaged at each azimuth, sets the bound
  circulation of 36 panels from the cut-out to the tip, closer toward the tip. A vortex trails from each panel's
  boundary of the inner panel's circulation less the outer's, and its points move as Beddoes's prescribed wake states
  (Beddoes 1985; Leishman 2006, sec. 10.6): aft with the stream and down at λ0(1 + E x − E|y|³) over the disc and
  2λ0(1 − E|y|³) behind it, E = χ/2, from the lifting line's height, the precone's and the tip's flap scaled by r/R.
  Each vortex is straight between ages a step apart over 6 revolutions, its core Vatistas's of n = 2, its radius
  growing with the age as Bhagwat and Leishman state it. The other blades' bound vortices induce too. The inflow at
  each panel's middle and 360 azimuths, a degree apart, gives the mean and the harmonics to the sixth, averaged over
  each pair of neighbouring panels: the 18 rows of the program's `wake_inflow`. The shed vortices are left to the
  unsteady air, as DLR's S4 leaves them.
- **The cores.** A vortex's core at release is the larger of 5 per cent of the chord and the spacing of the trailed
  vortices at its boundary, 2.7 cm at the tip and 5.3 cm at the cut-out. Each vortex represents the sheet's vorticity
  over that width, so that nearer than it its speed is the cut's and not the sheet's (Krasny 1986). With cores of 5
  per cent of the chord, about 6 mm, a vortex passing a lifting line within millimetres induced up to 18 times the
  mean inflow there; with the spacing's cores, up to 7 times. A single point of the lifting line still overstates
  such a passage, which the chord of 121 mm averages, and the unsteady terms have no response to a gust.
- **Six harmonics.** A march of 64 steps a revolution resolves the sixth harmonic by about ten steps a period. With
  the harmonics to the tenth, 6.4 steps a period, the first wake marches damped the Newton steps of 256 and 269 of
  their 304 blocks after the 400th instant and took 32 and 31 minutes; with the sixth and the relaxed table, the
  second damped 3 and 16 of their first 170 blocks after it. Both changes acted at once, so that the contribution of each is
  not measured. The table has no inflow above the sixth harmonic, and the airloads above it are not compared. The
  harmonics are the inflow's own: Lanczos's σ would smooth the Gibbs oscillation at a vortex's passage but lower the second
  harmonic by 13 and the third by 28 per cent.
- **The wake against momentum theory.** With a uniform circulation of 3300 N, the wake's mean inflow between 0.3R
  and 0.9R is 1.022 times the momentum inflow of the annulus the blades sweep in hover, over a wake of 40
  revolutions, and 0.961 times it at μ 0.15 and the shaft at 4.5° (`hart_wake.py --momentum`, record
  `hart_wake_momentum.txt`). There the inflow's part in cos ψ, over r/R, is 0.0159, against Drees's k_x λ_i of
  0.0189.
- **The table in the program.** `inflow = wake` reads `wake_inflow`, a row a radius: the radius, the mean and the
  coefficients of cos nψ and sin nψ for n of 1 to 20, each linear in the radius between the rows and constant beyond
  them (`along_rows`, the stations' ramps). The inflow rises from hover's with the free stream, as the linear
  inflow does. `hart_forward_flight_check.py` reproduces the element with the table.
- **The unsteady air.** `unsteady = quasi_steady` adds Theodorsen's terms of the pitch rate with his lift deficiency
  C(k) = 1, θ̇ the rate of the setting's pitch and the beam's twist: the angle of attack at three quarters of the
  chord, α + (c/2 + e)θ̇/U, e the elastic axis's lead of the quarter chord, which the lift, the drag and C_m read; and
  the apparent mass's lift πρ(c/2)²Uθ̇ there, whose moment about the elastic axis, −(c/2 + e) times it, damps the
  twist. The terms of the plunge's and the pitch's accelerations are left out: HART-II's apparent mass is 1.5 per
  cent of the section's mass and its apparent polar moment 3 per cent of the section's.
- **The element reproduced.** In a march of two revolutions at 64 steps with a table of 36 rows to the twentieth
  harmonic, the unsteady terms and the pitched beam (`test_wake`), the check reproduces every load at every node
  within 1.45e-4 of its largest value, the moment's greatest the widest and the lift, the flap and the drag within
  5e-5. In the 18 marches of the two wake trims it reproduces every load within 1.43e-4, except the moment's
  greatest in the second march of the wake alone, 4.72e-4, whose least and mean agree within 4.1e-5. The checks of
  `test_wake`, of the pitched baseline, of the unsteady terms alone, of that second march and of both trims' march 8
  are appended to `hart_forward_flight_check.txt`.
- **The unsteady air alone.** At the controls of one Newton step from the pitched trim with the unsteady terms,
  θ75 4.2290°, θ1c 0.8689° and θ1s −0.7497°, Drees's inflow gives 3298.59 N and moments of −7.21 and +4.10 N m
  (`hart_baseline_comparison_unsteady.txt`). The tip's twist has a mean of −2.037°, a first harmonic of 0.944° at
  300° and a second of 0.215° at 94°, against −2.074°, 1.110° at 279° and 0.275° at 26° without the terms; relative
  to the bearing its first harmonic is 0.624° at 302°. The tip flap's first harmonic is 16.22 mm at 283°, against
  17.75 mm at 278° without them and about 16.0 mm at 281° measured. The terms therefore lower the twist's first
  harmonic by 15 per cent and move it by 21° toward the measured 303°, and they leave its mean.
- **The wake's trim.** `hart_wake_trim.py` marches, computes the wake's table from the march's lift and steps the
  controls by Newton's rule with the linear inflow's Jacobian, in turn, until the trim, the table and the tip's twist
  settle. Each march is of 11 revolutions at 64 steps, so that the check writes its series. Each table after the
  first is the last one plus half the change. A panel's own trailed vortices close a loop of the lifting line whose
  gain at the tip pair of panels is 1.21 (a semi-infinite vortex of the spacing's core at the pair's inner edge and
  at the tip, the lift's slope 2π), so that a full step multiplies the tip's error by about −1.2 and half a step by
  about −0.1. In bcd8b61 the relaxation did not apply, because the radii read back from the setup, written to 4
  decimals, failed a comparison of 1e-5; the script now compares them within 1 mm and stops when they differ.
  `most=M` lets a trim continue past its default of 9 marches, and `moments=MX,MY` sets the target of the monitors'
  moments, by default zero. `scale_table=yes` scales the table that the wake computes from each march by 3300 N over
  the march's thrust before the relaxation, since the induced inflow at μ 0.15 is about proportional to the thrust, so
  that the next march's table belongs to the thrust that the controls' step aims at; at the trim the factor is 1 (the
  item on the trims with the term, below).
- **The two trims.** Both start at the pitched trim's controls with Drees's inflow (march 0); march 1 reads the
  wake of march 0's lift. March 1's log line records the change of the table before the relaxation, which bcd8b61 did
  not apply; both trims were stopped in march 2, its table recomputed with the relaxation, and resumed with
  `start_march = 2`. With the unsteady terms (`hart_wake_unsteady_trim_log.jsonl`) the thrust and the moments go from
  3404.2 N, +250.2 and −187.3 N m at march 1 to 3387.7 N, +14.3 and +23.0 N m at march 3, and lie within 41 N and
  8.7 N m of the target from march 5 to march 8, which gives 3276.3 N, +5.4 and +4.9 N m. At march 8 the table
  changes by 6.2e-4 and the tip's twist by 0.020°. The wake alone (`hart_wake_trim_log.jsonl`) oscillates more in
  the thrust, from 3581.8 N at march 1 to 3248.4 N, +13.9 and −0.5 N m at march 8, the table changing by 1.5e-3 and
  the twist by 0.061°. Neither reaches the tolerances of 3 N, 3 N m, 2e-4 and 0.02° in 9 marches: the table's mean
  inflow follows the thrust, by about 5.6e-6 a newton over marches 2 to 4, and the next march's thrust follows the
  table's mean, so that the fixed Jacobian's step corrects a thrust the next table changes again. The comparison
  below is of each trim's march 8, its latest iterate. March 9 gives 3308.8 N, −0.6 and −2.3 N m with the unsteady
  terms, its table changing by 4.2e-4, and 3321.6 N, −5.5 and +0.2 N m with the wake alone, 1.2e-3. A march takes
  about 15 minutes beside another, and its check and wake 1.6 more.
- **Against HART-II.** `hart_baseline_comparison_wake_unsteady.txt` and `hart_baseline_comparison_wake.txt` record the
  two march 8s, and `hart_baseline_wake.png` (`hart_baseline_plot.py`) draws the tip's twist, the tip's flap and M²c_n
  at 0.87R of the four runs beside DLR's measurements. With the wake and the unsteady air the controls are θ75 4.40°,
  θ1c 1.74° and θ1s −0.77°, or 3.81°, 1.77° and −0.94° with the bearing's twist, against 3.80°, 1.92° and −1.34°
  measured and FUN3D/CAMRAD II's 3.47°, 1.77° and −0.97°.
- **The tip's twist.** With the wake and the unsteady air its mean is −1.99° (−1.40° relative to the bearing), its
  first harmonic 0.46° at 288° (0.29° at 292°) and its second 0.81° at 202° (0.55° at 204°), against −0.60°, 0.24°
  at 303° and 0.71° at 189° measured. Its least, −2.89° at ψ 191°, and its greatest, −0.62° at ψ 282°, fall near
  the measured −1.60° at ψ 170° and +0.40° at ψ 275°. The second harmonic was 0.28° at 26° with Drees's inflow, and
  the four codes of Arun Kumar et al. give 0.10° to 0.24° at 159° to 193°. At the 24 azimuths of the measured
  points, its mean difference removed, the twist differs from the measurement by 0.32° (root mean square), against
  0.96° with Drees's inflow, 0.75° with the unsteady terms alone, 0.56° with the wake alone, and 0.39° to 0.58° for
  the four codes, whose curves are read at the same azimuths. The mean difference itself remains −1.39°,
  against −1.47° with Drees's inflow and −0.03° (UMARC/I), −0.14° (CAMRAD II), −0.46° (HOST) and −1.69° (S4).
- **The tip's flap.** With the wake and the unsteady air its mean is −15.8 mm and its first harmonic 11.4 mm at
  257°, against −12.1 mm and 16.0 mm at 281° measured and 17.7 mm at 278° with Drees's inflow; CAMRAD II, S4 and
  HOST give 10.4 to 11.5 mm at 264° to 287°, UMARC/I 17.7 mm. At the measured azimuths it differs by 6.6 mm (root
  mean square), against 5.4 mm with Drees's inflow and 3.4 to 7.5 mm for the codes. The wake lowers the flap's
  first harmonic, as it does in three of the four codes. Between marches 6 and 8 that harmonic moves between 9.5
  and 11.8 mm with the moments' residuals, so that it is uncertain by about 2 mm.
- **The flap and the moment targets.** The trims aim at zero moments, whereas Sa et al. trim to a rolling moment of
  20 N m, advancing side down, and a pitching moment of −20 N m, the monitors' +20 and +20 N m by the item on the
  moment targets. Over marches 2 to 8 of both trims the flap's first harmonic follows the moments: its part in cos ψ
  by 0.159 mm a newton metre about y and its part in sin ψ by −0.177 mm a newton metre about x, by least squares
  with each trim's own constant and the thrust, within 0.20 and 0.12 mm at the 14 marches. The signs agree with that
  mapping, since a tip lower on the advancing side pulls the hub's advancing side down and a tip higher aft pulls
  its nose down. By the fit, the published moments would move march 8's first harmonic, 11.4 mm at 257°, to
  13.9 mm at 270°, against 16.0 mm at 281° measured; at zero moments and 3300 N it is 10.8 mm at 252°. From march 10
  both trims aim at the published moments (`moments=20,20`), and the two runs with Drees's inflow are repeated at
  one Newton step toward them.
- **The normal force at 0.87R.** With the wake and the unsteady air M²c_n has a mean of 0.0795 against about 0.090
  measured. At the 12 azimuths of the measured points it gives 0.102, 0.103 and 0.107 at ψ 75°, 90° and 110°
  (measured 0.100, 0.100 and 0.098), 0.046 and 0.049 at 160° and 180° (0.058 and 0.062), and 0.125, 0.114 and
  0.098 at 240°, 255° and 270° (0.110, 0.120 and 0.112), within 0.016 at every point. Its root mean square
  difference there is 0.0098, against 0.037 with Drees's inflow, 0.033 with the unsteady terms alone and 0.015 with
  the wake alone. These 12 points have none between ψ 0° and 75°, where the run dips to 0.010 at ψ 28°. Sa et
  al.'s part of 1 to 10 per revolution (Fig. 5(a), `LOW_PASS_87`) has 13 points, three of them at ψ 15°, 30° and
  50°, where the run's part is −0.045, −0.069 and −0.024 against −0.013, −0.011 and −0.017 measured: most likely a
  vortex's passage, which the lifting line overstates (the next item). At the 13 points the part differs by 0.020
  (root mean square), against 0.026 with Drees's inflow, 0.022 with the unsteady terms alone and 0.019 with the wake
  alone; without the three points, by 0.009 against 0.027. M²c_m has a mean of −0.00256
  against about −0.0026, its least −0.00316 at ψ 152° against about −0.0040 near 190°.
- **At the published moments.** From march 10 both trims aim at the monitors' 20 and 20 N m. With the wake and the
  unsteady air the trim settles at march 12, within every tolerance: 3297.8 N, +20.5 and +19.2 N m, the table changing
  by 1.6e-4 and the tip's twist by 0.001°. The wake alone settles at march 14: 3298.3 N, +20.4 and +19.7 N m, the
  table changing by 1.3e-4 and the twist by 0.002°. Drees's inflow, at one Newton step toward the moments, gives
  3300.3 N, +20.3 and +20.1 N m, and with the unsteady terms 3298.1 N, +17.1 and +22.9 N m. The four comparisons are
  `hart_baseline_comparison_*_moments.txt`, and `hart_baseline_moments.png` draws them beside DLR's measurements. The
  check reproduces the element of every march of these runs within 1.37e-4.
- **The flap at the published moments.** With the wake and the unsteady air the tip flap's first harmonic is 13.5 mm
  at 269°, near the 13.9 mm at 270° that the fit of the moments predicted, against 16.0 mm at 281° measured. At the
  measured azimuths the flap differs by 4.6 mm (root mean square), against 6.6 mm at zero moments and 3.4 to 7.5 mm
  for the codes. Drees's inflow at the same moments gives 21.5 mm at 285° and 6.6 mm, so that at the test's trim the
  wake fits the flap better than Drees's inflow, whereas at zero moments Drees's inflow fit it better, 5.4 against
  6.6 mm. The wake alone gives 14.3 mm at 266° and 4.5 mm. The flap's crest remains low: 0.8 mm at ψ 276° against 8 mm
  measured at ψ 273° and 288°.
- **The rest at the published moments.** The twist and the normal force change little. With the wake and the unsteady
  air the tip's twist has a mean of −1.99°, a first harmonic of 0.47° at 291° and a second of 0.82° at 201°; its mean
  difference from the measurement removed, it differs by 0.32° (root mean square), and the mean difference is −1.38°.
  M²c_n differs by 0.0096 at the 12 points and its part of 1 to 10 per revolution by 0.020 at the 13, against 0.037
  and 0.026 with Drees's inflow. With the bearing's twist the controls read θ75 3.84°, θ1c 1.72° and θ1s −1.03°,
  against 3.80°, 1.92° and −1.34° measured and FUN3D/CAMRAD II's 3.47°, 1.77° and −0.97°.
- **The tension's untwisting.** A fibre at (y, z) from the axis of a blade pretwisted by θ_p stretches by
  (y² + z²)(θ_p′φ′ + φ′²/2) when the beam twists by φ (Hodges and Dowell 1974, NASA TN D-7818), and the energy had the
  second term alone. The first, integrated with the modulus over the section, is EA k_A² ε θ_p′φ′: the tension's
  moment that untwists a pretwisted blade. `beam_section` gains the pretwist, which `stated_section` sets to the
  stations' pretwist alone, since the setting's pitch, which rises across the control's spring, turns the whole blade
  and twists no fibre, and `sectioned_beam` differentiates it along the span. The stations' ramps are therefore the
  library's positive parts max(0, x − x_j), whose derivative is the step: as (x − x_j) H(x − x_j) the library refused
  to differentiate them, since a step's derivative is a measure. Over a revolution of Drees's inflow and one of the
  wake and the unsteady air, the records with the positive parts equal those with the steps byte for byte. With the
  centrifugal tension alone, T k_A² is 10.0 N m² at 0.44 m against GJ of 160 N m², and the pretwist falls by 4.0° a
  metre outboard of it, so that the tip should twist by about +0.23° nose up. Each of the four runs at the published
  moments, marched again with the term at its own controls (`hart_trapeze_twins.txt`), twists the tip by 0.27° more:
  0.26° relative to the bearing and 0.02° at the bearing. The force along the shaft rises from about 3300 N to about
  3562 N, so that the trims lower the collective (the next item).
- **The trims with the term.** Both wake trims continue from those marches toward the published moments
  (`hart_wake_unsteady_trapeze_trim_log.jsonl` and `hart_wake_trapeze_trim_log.jsonl`). With the wake and the unsteady
  air the thrust swings from 3560.2 N at march 13 to 3195.7, 3395.2 and 3255.7 N at marches 14 to 16, and with the
  wake alone from 3562.0 N at march 15 to 3193.2, 3395.1 and 3259.2 N at marches 16 to 18, the moments' residuals
  changing sign at each march. Each march reads the table computed from the march before it, relaxed, so that the
  table belongs to the earlier march's thrust, whereas the fixed Jacobian's step treats the table as unchanged. Both
  trims were stopped after marches 16 and 18 and resumed with `scale_table=yes` (5266227), its factors between 0.991
  and 1.014. With the wake and the unsteady air the trim settles at march 20, within every tolerance: 3301.3 N, +19.4
  and +19.8 N m, the table changing by 1.97e-4 and the tip's twist by 0.001°. The wake alone settles at march 23:
  3301.7 N, +19.9 and +19.7 N m, 1.44e-4 and 0.001°. The first scaled marches still give 3331.4 and 3327.8 N, and the
  residuals without the scaling were already shrinking, to about 0.4 of their size over two marches, so that these
  trims do not show how much of the settling the scaling gives. The check reproduces the element of both settled
  marches within 1.31e-4.
- **Against HART-II with the term.** `hart_baseline_comparison_wake_unsteady_trapeze.txt` and
  `hart_baseline_comparison_wake_trapeze.txt` record the two settled marches, and `hart_baseline_trapeze.png` draws
  the tip's twist, the tip's flap and M²c_n at 0.87R of both beside march 12 of the wake and the unsteady air without
  the term and DLR's measurements. With the wake and the unsteady air the controls are θ75 4.24°, θ1c 1.69° and θ1s
  −0.87°, or 3.65°, 1.73° and −1.03° with the bearing's twist, against 4.44°, 1.68° and −0.86° (3.84°, 1.72° and
  −1.03°) without the term and 3.80°, 1.92° and −1.34° measured. The tip's twist has a mean of −1.74° (−1.16° relative
  to the bearing), a first harmonic of 0.46° at 290° and a second of 0.81° at 202°, against −1.99° (−1.40°) without
  the term and −0.60°, 0.24° at 303° and 0.71° at 189° measured. At the 24 measured azimuths its mean difference is
  −1.14°, against −1.38° without the term, and about that mean it differs by 0.33° (root mean square), against 0.32°.
  The wake alone gives a mean of −1.78° (−1.18°), a mean difference of −1.18° against −1.42° at march 14, and 0.56°
  about it. The tip's flap differs by 4.5 mm with the wake and the unsteady air and by 4.3 mm with the wake alone,
  against 4.6 and 4.5 mm without the term, its first harmonic 13.1 mm at 269° and 14.0 mm at 266° against 16.0 mm at
  281° measured. M²c_n differs by 0.0088 and 0.0134 at the 12 points, against 0.0096 and 0.0144 without the term, and
  its part of 1 to 10 per revolution by 0.0195 and 0.0177 at the 13, against 0.0197 and 0.0181.
- **The measured twist, twice.** Biedron and Lee-Rausch (2008, Fig. 21(a)) plot DLR's tip torsion of the baseline with
  the blades' spread as error bars, about 0.3° to 0.4° at many azimuths. Its line, digitized from the figure's pixels
  every 15° (`TIP_TORSION_BIEDRON`, to about 0.05°), has a mean of −0.98°, its least −1.96° at ψ 169° and its greatest
  −0.12° at ψ 273°, against −0.60°, −1.60° at ψ 170° and +0.40° at ψ 275° in Kumar et al.'s Fig. 13, from which
  `TIP_TORSION` is read; the first harmonics agree, 0.27° at 304° and 0.24° at 303°. The two figures differ by 0.38°
  in the mean, about the blades' spread, because they plot different blades: Kumar et al.'s points are blade 1's and
  Biedron and Lee-Rausch's line the four blades' mean (the item on DLR's files). Their FUN3D/CAMRAD II curve,
  digitized the same way, has a mean of −1.26°. Against Biedron and Lee-Rausch's line, at its 24 azimuths, the wake
  and the unsteady air give a mean difference of −0.76° with the term and −1.01° without it, and 0.31° (root mean
  square) about it in both; the wake alone gives −0.80° and −1.05°, and 0.56°. `hart_baseline_trapeze.png` draws both
  measured sets.
- **DLR's files of the measurement.** DLR's blade motion data of the HART-II workshop (Sources) give each blade's
  measured tip torsion, tip flap and tip lag (`tors_tip.BL`, `flap_tip.BL`, `lag_tip.BL`) at 22 or 23 azimuths of a
  revolution, and each at 18 radii from 0.229R to 0.996R (`tors.BL`, `flap.BL`, `lag.BL`). Kumar et al.'s figures are
  blade 1's: `TIP_TORSION` differs from its file by 0.026° and `TIP_FLAP_MM` by 0.43 mm (root mean square). Biedron
  and Lee-Rausch's line is the four blades' mean, within 0.016°, as their text states. Over the azimuths each blade
  measures, the four blades' tip torsion has means of −0.59°, −1.16°, −1.09° and −0.99°, and their tip flap −12.05,
  −21.46, −21.27 and −15.83 mm; the standard deviation over the four blades, averaged over the azimuths, is 0.25° and
  4.4 mm. Biedron and Lee-Rausch write that "the two uninstrumented blades tended to track closely with each other,
  while the instrumented blades typically tracked differently from the uninstrumented blades, and differently from
  each other". The program's four blades are alike, so that their mean compares with the four blades' mean, whereas
  blade 1 is the blade farthest nose up and highest. Given the files' directory as its fourth argument,
  `hart_baseline_comparison.py` scores the tip's twist, from the hub and relative to the bearing, the tip's flap and
  the tip's lag against the four blades' mean and against each blade, and the two records of the item against HART-II
  with the term end with these scores.
- **The tip's pitch.** The collective at 0.75R and the tip's mean twist, added, give the tip's mean pitch plus the
  pretwist's fall of 2.0° from 0.75R to the tip, a sum that does not depend on where the root pitch is read, provided
  that DLR's controls and DLR's torsion share their root pitch. With the wake and the unsteady air the sum is 2.49°
  with the term and 2.45° without it, and with the wake alone 2.48° and 2.44°. The term lowers the collective by 0.20°
  and raises the twist by 0.24°, so that the tip's pitch rises by 0.04°, 0.18 times the twist's change in both trims:
  since the trims return the thrust, a change of the twist outboard of the bearing moves mostly the split between the
  collective and the twist, and a uniform rotation outboard of the bearing, as the bearing's own twist is, the
  collective absorbs whole. Against Kumar et al.'s measured mean, 3.80° − 0.60° = 3.20°, the tip's pitch is 0.71° low
  (0.72° with the wake alone), and the twist differs by −1.14° against a collective 0.44° high in the controls'
  reference, or by −0.56° against a collective 0.15° low relative to the bearing. Against Biedron and Lee-Rausch's,
  3.80° − 0.98° = 2.82°, the tip's pitch is 0.33° low (0.34°), and the twist differs by −0.76° or by −0.18° (the item
  on the measured twist, twice). Between the two measured means and the two references of the root pitch (the item on
  where the root pitch is measured), the twist's difference ranges from −0.18° to −1.14°. This item first added the
  collective at 0.70R, 0.40° above θ75 (5c74077, dfcbf8a), and so found the tip's pitch 0.31° low against Kumar et
  al.'s mean and 0.07° high against Biedron and Lee-Rausch's, with a collective 0.84° high, or 0.25° high relative to
  the bearing; DLR's trim file places the measured collective at 0.75R (the item against the published trims).
- **What the model lacks.** The lifting line has one point a section, and the unsteady terms have neither Küssner's
  response to a gust nor Theodorsen's lift deficiency (C(k) = 1), so that a vortex's passage loads the section at once
  and in full: the blade-vortex interaction's peaks are overstated. The shed wake and Leishman and Beddoes's states of
  attached and separated flow are absent; the program has no first-order states in time for them. The table has no
  inflow above the sixth harmonic, the wake's geometry is prescribed rather than free, and the four blades share one
  circulation at each azimuth. The published airloads are read from figures by eye, to about 0.003 in M²c_n; so are
  the tip's twist and flap, to about 0.1° and 2 mm, unless the comparison is given DLR's files (the item on DLR's
  files).

## The bending's axes turned by the twist

- **The ledger of the cubic terms.** `beam_ledger.f90` generates a rectangle's strain energy from its placement and
  compares it with the energies written by hand. `elastic_hypothesis` integrates Green's strain of the whole placement
  over the section of an untwisted rectangle, chord 0.121 m and thickness 0.02 m. The written energies are the beam of
  stations given the rectangle's constants and the rectangle itself (`elastic_beam`). The third partials of each
  energy in the jet at rest are the coefficients of its cubic terms. Before ea3aff7, eight coefficients differed in
  both written beams, among them that of φ v_xx w_xx: generated 2.01035450e5 N m², EI_l − EI_f, and written 0. After
  it, that coefficient agrees in both and seven differ. The ledger's reach is the strain energy's cubic terms on an
  untwisted rectangle; couplings through the pretwist are outside it.
- **The missing term.** The stations turned their bending curvatures by the section's angle alone and the rectangle
  not at all, whereas the kinetic energy turns the section by the angle and the twist. The energy therefore lacked the
  partial of the bending's energy in the twist, (EI_l − EI_f) κ_f κ_l (Hodges and Dowell 1974), which twists a blade
  bent in flap and in lag at once. Both beams now turn their curvatures by the twist as well. A diagnostic outside the
  repository integrates the term's moment −(EI_l − EI_f) κ_f κ_l over the record of march 20 of the wake and the
  unsteady air: +0.25 N m outboard of the bearing, +0.32 N m of it outboard of 0.44 m, where the flap curvature
  reaches −0.015 and the lag curvature +0.006 per metre, and −0.08 N m inboard of 0.44 m. The mean curvatures give
  +0.24 N m of the +0.25 N m, and their oscillation the rest. Statically, through the bearing's spring and the GJ
  outboard of it, the moment twists the tip by +0.16° nose up, +0.12° of it relative to the bearing. `blade_on_hub`,
  whose blade bends in flap alone, prints the same displacements and reactions as its header records.
- **The seven other terms.** None moves the tip's twist by more than 0.002°. The tension's strain, T/EA from the
  stations at 109.0 rad/s, is 1.9e-4 at the hub, 1.8e-3 at most, at 0.44 m, and 1.1e-3 on average outboard of the
  bearing. (GJ_strip/2) w_x v_xx φ_x changes the tip's twist by +0.002° on march 20, and u_x φ_x², whose coefficient
  is GJ_strip, by +0.0015°. u_x v_xx², u_x w_xx² and u_x³ raise the bending and axial stiffnesses by 3 u_x, 0.33 per
  cent on average outboard of the bearing and 0.55 per cent at most. u_x φ_xx² and v_xx w_xx φ_xx multiply the warping
  constant, which the stations do not state. The strain energy's cubic terms therefore leave no part of the twist's
  gap beyond the one term.
- **The twins.** `hart_bendtwist_twins.txt` sets each settled wake march beside its twin with the term, at the same
  controls and the same table. With the wake and the unsteady air the tip's twist has a mean of −1.567° against
  −1.744°, +0.177°, of which +0.129° is relative to the bearing and +0.048° the bearing's own; the static estimate is
  within 11 per cent of it. Its first harmonic falls from 0.46° to 0.32° and its second from 0.81° to 0.46°. The wake
  alone gives +0.179° (+0.130° relative to the bearing), the first harmonic falling from 0.79° to 0.63° and the second
  from 0.87° to 0.44°. The force along the shaft rises by 207 N in both, to 3507.8 and 3509.4 N, and the tip's flap
  rises from −14.8 to −9.3 mm, so that the trims lower the collective.
- **The tip's lag.** DLR's `lag.BL` gives each blade's elastic lag along the span in mm, "Lag positive", and
  `lag_tip.BL` the same at 0.996R in 100 y/R. `hart_blade_measurements.py` (records
  `hart_blade_measurements_wake_unsteady_trapeze.txt` and `hart_blade_measurements_wake_trapeze.txt`) states each
  blade's mean and first two harmonics. The four blades lag back by 35.4 to 39.2 mm on average, with first harmonics
  of 8.6 to 10.2 mm at 195° to 198°. AFDD's motion file of the baseline, OVERFLOW-2 and CAMRAD II with +Y toward the
  leading edge, gives 8.6 mm at 194° and a lead of 6.8 mm (a diagnostic outside the repository). On march 20 the
  model's tip leads by 3.7 mm, with a first harmonic of 7.5 mm at 219°. Against the four blades' mean it differs by
  −41.4 mm on average, a third of the chord, the offset that Sa et al. note between every code and the measurement,
  and by 2.7 mm (root mean square) about that mean (`hart_baseline_comparison.py`, which now scores `lag_tip.BL`).
  Blade 1's root lag moments, taken as positive back like the files' deflection, have first harmonics of 33.8 and
  30.1 N m at 188° at 0.14R and 0.17R, against the model's 31.0 and 27.4 N m at 214°; their means, −5.8 and −10.3 N m
  against +16.8 and +10.5 N m, include a zeroing that the file does not state. Kumar et al.'s Fig. 12 plots the lag
  with the opposite sign, lead positive, so that the item on the tip's deformation first read the measurement as 37 mm
  forward. The comparison script now quotes the figure as 37 mm lagged back. Its earlier records print −37 mm:
  `hart_baseline_comparison.txt` and those ending `_table`, `_pitched`, `_pitched_moments`, `_unsteady`,
  `_unsteady_moments`, `_wake`, `_wake_moments`, `_wake_unsteady` and `_wake_unsteady_moments`, whose runs' records
  are gone. The two records of the item against HART-II with the term are made again with the correction.
- **The retrims.** Both wake trims continue from the twins toward the published moments, with `scale_table=yes`
  (`hart_wake_unsteady_bendtwist_trim_log.jsonl` and `hart_wake_bendtwist_trim_log.jsonl`). With the wake and the
  unsteady air the thrust falls from 3507.8 N at march 21 to 3337.5, 3320.4, 3300.8, 3303.7 and 3301.2 N at marches 22
  to 26, and the trim settles at march 27 within every tolerance: 3299.4 N, +20.6 and +20.0 N m, the table changing by
  6.1e-5 and the tip's twist by 0.001°. The wake alone, from its twin at march 24, settles at march 30: 3299.8 N,
  +20.7 and +19.8 N m, 9.3e-5 and 0.002°. The check reproduces the element of both settled marches within 1.23e-4.
- **Against HART-II with the bending's term.** `hart_baseline_comparison_wake_unsteady_bendtwist.txt` and
  `hart_baseline_comparison_wake_bendtwist.txt` record the two settled marches, and `hart_baseline_bendtwist.png`
  draws them beside the settled marches without the term, with blade 1's measured points and the four blades' mean;
  its twist is the tip's from the hub, as in the earlier figures. With the wake and the unsteady air the controls are
  θ75 4.03°, θ1c 1.60° and θ1s −0.97°, or 3.49°, 1.66° and −1.07° with the bearing's twist, against 4.24°, 1.69° and
  −0.87° (3.65°, 1.73° and −1.03°) without the term and 3.80°, 1.92° and −1.34° measured. The tip's twist has a mean
  of −1.57° (−1.03° relative to the bearing), a first harmonic of 0.34° at 304° and a second of 0.49° at 197°, against
  −1.74° (−1.16°), 0.46° at 290° and 0.81° at 202° without the term. At blade 1's 24 measured azimuths its mean
  difference is −0.97°, against −1.14° without the term, and 0.27° about it, against 0.33°. Against the four blades'
  mean it differs by −0.59° on average from the hub and by −0.05° relative to the bearing, against −0.74° and −0.17°
  without the term, and about those means by 0.18° and 0.22° (root mean square), against 0.30° and 0.19°. The wake
  alone gives θ75 4.06°, θ1c 1.67° and θ1s −0.80° (3.50°, 1.67° and −1.00°), against 4.26°, 1.72° and −0.72° (3.66°,
  1.69° and −0.98°); against blade 1 a mean difference of −1.00°, against −1.18°, with 0.41° about it, against 0.56°;
  and against the four blades' mean −0.61° and −0.07°, against −0.77° and −0.19°, with 0.37° and 0.31° about them,
  against 0.55° and 0.35°. The tip's flap differs from blade 1's points by 4.1 and 4.2 mm (root mean square), against
  4.5 and 4.3 mm without the term, its first harmonic 13.2 mm at 269° and 13.8 mm at 266°, nearly unchanged; from the
  four blades' mean it differs by +3.6 and +3.7 mm on average, against +3.2 mm, and by 4.9 and 5.2 mm about that,
  against 5.2 and 5.3 mm. M²c_n differs by 0.0075 and 0.0096 at the 12 points, against 0.0088 and 0.0134 without the
  term, and its part of 1 to 10 per revolution by 0.0181 and 0.0175 at the 13, against 0.0195 and 0.0177. The tip's
  lag has a first harmonic of 7.8 and 8.0 mm at 230° and 231°, against 7.5 and 7.7 mm at 219° and 218° without the
  term, and differs from the four blades' mean by 3.7 and 3.8 mm about the offset, against 2.7 and 2.6 mm: the term
  moves the lag's phase 11° and 13° further from the blades' 195° to 198°.
- **The tip's pitch with the bending's term.** The collective at 0.75R and the tip's mean twist, added, give 2.46°
  with the wake and the unsteady air and 2.45° with the wake alone, against 2.49° and 2.48° without the term. The term
  raises the tip's mean twist by 0.17° and 0.18° and lowers the collective by 0.21° and 0.20°, so that the tip's pitch
  falls by 0.03° and 0.02°; it stays 0.74° and 0.75° below Kumar et al.'s measured mean and 0.36° and 0.37° below
  Biedron and Lee-Rausch's. The rule of the item on the tip's pitch, a rise of the pitch by 0.18 times the twist's
  change, therefore does not hold for this term, which moves the split between the collective and the twist and leaves
  their sum. The term also lowers the twist's first harmonic and halves its second, whereas the rule's argument
  concerns the mean twist alone; the records do not show which part of the change sets the collective's larger fall.
  With the wake and the unsteady air the collective is 0.23° above DLR's 3.80° from the hub and 0.31° below it
  relative to the bearing.
- **The twist along the span.** Relative to the bearing, march 27's twist less the four blades' average is −0.33° at
  0.229R, −0.48° at 0.274R, −0.33° at 0.409R and −0.10° at 0.590R, and within 0.07° from 0.635R to the tip, against
  −0.33°, −0.48°, −0.36°, −0.18° and −0.10° to −0.19° on march 20 (the records
  `hart_blade_measurements_wake_unsteady_bendtwist.txt` and `hart_blade_measurements_wake_unsteady_trapeze.txt`). From
  the hub it is −0.79° to −0.94° inboard of 0.41R and −0.52° to −0.60° from 0.635R to the tip. At the tip the four
  blades straddle the model: relative to the bearing the model less each blade is −0.42°, +0.12°, +0.06° and −0.06°
  for blades 1 to 4. From 0.409R to the tip the model accumulates −0.52° of twist and the blades −0.49°, −1.01°,
  −0.59° and −0.86°, so that blades 1 and 3 accumulate within 0.09° of the model and blades 2 and 4 0.49° and 0.30°
  more. At 0.229R the blades' mean twist is +0.20°, +0.22°, −0.12° and +0.34°, whereas the model is 0.17° nose down
  from the bearing there. Relative to the bearing, the twist's gap therefore lies inboard of 0.41R.
- **The torsion's oscillation.** At the tip the twist's first and second harmonics are 0.34° and 0.49° from the hub
  and 0.23° and 0.34° relative to the bearing with the bending's term, against 0.46° and 0.81°, and 0.29° and 0.55°,
  without it; the four blades have 0.19° to 0.31° and 0.45° to 0.73°. At 0.635R the term gives 0.33° and 0.45°, or
  0.21° and 0.29°, against the blades' 0.14° to 0.27° and 0.38° to 0.49°, and at 0.409R 0.26° and 0.35°, or 0.14° and
  0.19°, against 0.06° to 0.16° and 0.23° to 0.39°. With the term the first harmonic falls within the blades' range
  relative to the bearing and the second from the hub; without it both fall within the range relative to the bearing,
  or nearly: the first harmonic is 0.28° and 0.19° at 0.635R and 0.409R, against at most 0.27° and 0.16°. The
  oscillation therefore does not settle where DLR's root pitch is read. The term moves the phases toward the blades':
  at the tip the first harmonic's from 290° to 304°, against the blades' 296° to 314°, and the second's from 202° to
  197°, against 187° to 194°.
- **Blade 1's gauges with the bending's term.** The torsion moment at 0.33R has a mean of −2.36 N m with the term,
  against −2.69 N m without it and −2.90 N m measured, a first harmonic of 0.69 N m at 296°, against 0.91 N m at 285°
  and 1.22 N m at 312°, and a second of 0.95 N m at 194°, against 1.50 N m at 199° and 0.67 N m at 189°: the term
  moves the second harmonic and the first harmonic's phase toward the gauge, and the mean and the first harmonic's
  size away from it. The lag gauges' first harmonics, 31.9 and 28.2 N m at 227°, move 13° further from the measured
  188° than without the term (214°). The flap gauges' harmonics agree with the model's in phase within 45°, with the
  term as without it, and their means include the zeroing.
- **The term in DLR's deflections.** The sixth part of `hart_blade_measurements.py` computes the term's moment from
  the mean curvatures of DLR's `flap.BL` and `lag.BL` and from the beams' at the same 18 radii, each fitted by one
  polynomial along the span, so that a constant or linear offset of a reference drops out. From 0.229R to the tip
  DLR's four blades give +0.25 to +0.55 N m by the polynomial's degree from 3 to 6, against +0.32 to +0.43 N m for
  march 20's beams, whose fits of degree 5 and 6 return the quadrature's +0.32 N m, and +0.28 to +0.38 N m for march
  27's, whose flap curvature is smaller. On march 20 the lag curvature of degree 4 agrees with the beams' within
  0.0008 per metre from 0.41R to 0.9R, +0.0036 to +0.0064 against +0.0041 to +0.0062 per metre, despite the lag's
  offset of 41 mm, which is therefore nearly linear along the span. The flap curvature is larger in the test outboard
  of 0.6R, −0.0207 against −0.0129 per metre at 0.905R, as its mean flap is, −13.8 against −11.8 mm there. The test's
  blades are therefore bent so that the term twists them nose up, by a moment of the model's size or somewhat more.
- **The test's conditions.** DLR's trim file gives 17.3 °C, 1.2055 kg/m³, 341.7 m/s, 109.12 rad/s and μ 0.1508,
  against the runs' 1.225 kg/m³, 340.1 m/s, 109.0 rad/s and 0.15. The density and the speed together raise the runs'
  dynamic pressure by 1.39 per cent: about 46 N of thrust at the trimmed controls, or 0.04° of collective at the
  pitched trim's 1220 N a degree (`hart_trim_pitched_log.jsonl`). The speed, the sound speed and the advance ratio are
  setup entries, whereas the air's density is a constant of the program, of `hart_forward_flight_check.py` and of
  `hart_wake.py`, so that the test's density needs a setup entry first.
- **Where the twist's gap is.** The structural calculus generated one missing term of the beam's energy, and the
  ledger leaves no other cubic term of the strain energy above 0.002° at the tip. With the term, retrimmed, the tip's
  twist relative to the bearing is within 0.07° of the four blades' mean on average, and 0.59° and 0.61° below it from
  the hub. The tip's twist from the hub, M²c_n at 0.87R and the tip's flap against blade 1 fit the measurement better;
  the flap's mean against the four blades and the lag's phase fit it less well. The tip's pitch, which does not depend
  on where the root pitch is read, stays 0.36° to 0.75° below the two measured means: the term moved the split between
  the collective and the twist, not their sum. Relative to the bearing, the model's twist is 0.33° to 0.48° below the
  blades' average inboard of 0.41R and within 0.07° of it outboard of 0.6R, and at 0.229R three of the four blades are
  nose up by 0.20° to 0.34°, where the model is 0.17° nose down. What remains is then of two kinds: the root's twist
  inboard of 0.41R, whose reference in DLR's torsion the sources read here do not state, and the tip's pitch as a
  whole, which the thrust sets by the balance of the lift against the inflow: the model reaches the measured thrust
  with 0.36° to 0.75° less pitch at the tip. The test's conditions account for 0.04° of it.

## The wake as laws

`inflow = vortices` states the prescribed wake of `hart_wake.py` as laws of the rotor's Lagrangian, each paired with
its multiplier, so that the inflow belongs to the march's own lift and no table is computed between marches.

- **The statement.** On each blade the bound circulation Γ per unit of span is an unknown with Kutta and Joukowski's
  law ρUΓ = L′; of time alone, each panel's circulation is the integral of the panel's tent times Γ, and the inflow at
  each panel's middle is an unknown. On the wake's sheet, a manifold of the march's time and of the wake's age, the
  four blades' circulations travel along the age at the rotor's speed and equal the panels' circulations at the blades
  and at the start; each station's inflow is Biot and Savart's integral over the sheet of the trailed vortices
  (Vatistas's core) on Beddoes's prescribed geometry, with the other blades' bound vortices. The section's inflow is
  linear in the radius between the panels' middles and rises from hover's over the onset, as the table's does
  (`rotor_wake.f90`, `rotorcraft_dynamics.f90`).
- **The check.** `rotor_wake_inflow` gives four blades a known circulation in HART-II's flight and compares the laws'
  inflow with its closed form by Simpson's rule: within 0.16, 0.24 and 1.9 per cent of the largest inflow at 2, 4 and
  8 panels, with two revolutions of age and 64 steps a revolution.
- **The rise.** Without the rise the first revolution of a march at march 27's trimmed controls averaged 2651 N of
  thrust, against −525 N with the table's inflow, which rises from hover's, and the lag mode vibrated at about 0.77 per
  revolution: a fit of a mean, four harmonics and one oscillation over each two revolutions gives 69 N m in the shaft
  torque over revolutions 2 and 3 and 79 to 83 N m over 8 to 11. With the rise the first revolution averages −524 N,
  and the fit's oscillation is at most 2.1 N m over revolutions 7 to 11, falling to 1.0, against at most 2.2 with the
  table.
- **At the table's controls.** The wake's laws give 3376.2 N of thrust, airframe moments of +17.6 and +14.2 N m and
  179.0 N m of shaft torque over the last revolution, against the table's 3299.4 N, +20.6, +20.0 and 176.6 N m;
  56630cc, between the two programs, moves the thrust by 9.4e-6 of itself. The tip's mean elastic torsion is 0.03°
  above the table's and its 2/rev 0.005° below; the tip's 1/rev flap is 14.75 mm against 13.18 mm and the test's 15.97
  mm; M²c_n at 0.87R averages 0.0831 against 0.0825. The march is untrimmed. `hart_forward_flight_check.py` reproduces
  the angle of attack within 1.2e-4 of its largest and the drag within 4.2e-4; the lift and the flap's load differ by
  up to 5.9e-3 and the lag's by 9.0e-3, the lift's largest at the nodes beside the last two panels' middles, 1.79 and
  1.94 m, where the inflow turns from one linear piece to the next and the loads, projected on the blade's basis,
  smooth the turn. Both marches' hub moment about y changes by 9 to 12 N m between their last two revolutions, the
  table's from +29.2 to +20.0 N m, so that a trim matches the eleventh revolution of its march, not a repeating one.
- **Trimmed.** From march 27's controls `hart_wake_trim.py` with inflow=vortices settles at its march 2
  (`hart_vortices_trim_log.jsonl`): 3300.5 N and +19.2 and +20.3 N m with θ75 3.928°, θ1c 1.566° and θ1s −0.972°,
  against the table's 4.028°, 1.605° and −0.968°, so that the collective is 0.10° lower and the tip's pitch, θ75 plus
  the tip's mean twist, which is 0.03° higher, 0.07° further below the measured means. Beside the table's settled
  march (`hart_baseline_comparison_vortices.txt` and `hart_baseline_comparison_wake_unsteady_bendtwist.txt`) the tip's
  1/rev flap is 15.04 mm at 274° against 13.18 mm at 269° and the test's 15.97 mm at 281°, and its mean −13.50 mm
  against −14.33 mm and the test's −12.08 mm; the tip's torsion has a mean of −1.538° against −1.570° and a 2/rev of
  0.487° against 0.494°; M²c_n at 0.87R averages 0.0804 against 0.0825 and about 0.09. The wake's laws have 8 panels
  and 2 revolutions of age, the table 36 and 6. From revolution 10 to 11 the flap's 1/rev moves by 1.0 mm, against 0.7
  mm on march 27, the torsion's mean and 2/rev by 0.001° and 0.005°, and M²c_n by 0.0002.
- **The cost.** A march of 11 revolutions at 64 steps takes 3429 to 3981 s with the wake's laws, against 875 s with
  the table (march 27), in about as many Newton steps, 3924 against 4114, so that the cost is in each step.
- **The shed vortices** are written but not committed. With a core of 5 per cent of the chord their inflow's error
  against the closed form falls from 3.0 to 1.4 per cent of the largest when the step halves, at first order; with the
  panel's width as the other blades' core it falls from 0.61 to 0.13 per cent, at second order. The core is then a
  choice of model made for the grid's resolution, not a result of the check, and HART-II's blade-vortex interaction is
  sensitive to exactly that choice.
