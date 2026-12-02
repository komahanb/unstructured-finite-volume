# Presets of published rotors

This directory compares the program's blade with two published rotors, HART-II and HART-I, item by item. It is the
evidence for the Set up tab's presets. `hart_reference.py` reads DLR's data, checks it against itself, fits the
program's blade element to DLR's airfoil table, and writes `hart_reference.json` and `hart_reference.txt`.

    python3 -I hart_reference.py <Rotor_Definition> <bld_inp.csv> > hart_reference.txt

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

## HART-II against the program

The program's values are its defaults (`--describe`, cbfa49e). "Preset" means that a page preset can set the value
today. "Program" means that the program needs a change, which waits on the user's word.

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

**The program's blade rings far from HART-II's.** The program's uniform blade of 2 cm at 109.12 rad/s
(`fan_reference/term_shares.txt`) has these frequencies, against DLR's finite element values at 109.0 rad/s:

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
